"""Conservation and temporal handoff tests (no OGGM or CWatM execution)."""
import unittest
import datetime as dt
import tempfile
from pathlib import Path
from unittest.mock import patch
import numpy as np
from karakoram import ensemble_projection as ep
from karakoram.common import atomic_json,sha,write_csv

class EnsembleProjectionTests(unittest.TestCase):
    block=(2099,2100)
    rho=900.
    def monthly(self,q,block=None):
        block=block or self.block
        return np.array([q[sl].sum(axis=0) for sl in ep.month_slices(block)]).reshape(block[1]-block[0]+1,12,3)

    def test_calendar_months(self):
        block=(2091,2100); sl=ep.month_slices(block)
        self.assertEqual(len(sl),120); self.assertEqual(sl[-1].stop,len(ep.ef.dates(*block)))
        self.assertEqual(sl[-11].stop-sl[-11].start,28)
        self.assertEqual(sum(x.stop-x.start for x in sl),3652)

    def test_finite_stock_cap_and_extinction(self):
        raw=np.zeros((730,3)); raw[:,0]=1.; raw[:,1]=2.
        q,mo,a,v,info=ep.finite_stock(raw,10.,10.,self.rho,self.block)
        self.assertAlmostEqual(q[:,0].sum(),9.); self.assertEqual(q[:,1].sum(),730.)
        np.testing.assert_array_equal(a,[10,0,0]); np.testing.assert_array_equal(v,[10,0,0]); self.assertEqual(info['extinction_year'],2100)
        self.assertAlmostEqual(info['unmet_potential_melt_m3'],356.); self.assertEqual(ep.series_gate(q,mo,a,v,self.block,self.rho),0.)

    def test_finite_stock_new_snow_no_artificial_melt(self):
        raw=np.zeros((730,3)); raw[0,0]=100.; raw[1,2]=7.; raw[2,0]=2.; raw[365,0]=3.
        q,mo,a,v,info=ep.finite_stock(raw,10.,10.,self.rho,self.block)
        np.testing.assert_allclose(v,[10,5/0.9,2/0.9]); np.testing.assert_array_equal(a,[10,10,10]); self.assertEqual(info['unmet_potential_melt_m3'],91.)
        self.assertLess(ep.series_gate(q,mo,a,v,self.block,self.rho),1e-9)

    def test_finite_stock_rejects_nonphysical_input(self):
        raw=np.zeros((730,3)); raw[0,0]=-1.
        with self.assertRaisesRegex(RuntimeError,'Invalid potential'): ep.finite_stock(raw,10.,10.,self.rho,self.block)
        with self.assertRaisesRegex(RuntimeError,'Invalid fixed initial stock'): ep.finite_stock(np.zeros_like(raw),1.,0.,self.rho,self.block)

    def test_extinction_preserves_prefix_and_conserves(self):
        q=np.zeros((730,3)); q[0]=9,2,0; q[365]=0,1,18
        a=np.array([10.,0.,20.]); v=np.array([10.,0.,20.]); mo=self.monthly(q)
        with self.assertRaisesRegex(RuntimeError,'Runoff/regrowth'): ep.series_gate(q,mo,a,v,self.block,self.rho)
        z,m,b,w,meta=ep.truncate_extinction(q,mo,a,v,self.block,self.rho)
        np.testing.assert_array_equal(z[:365],q[:365]); self.assertFalse(z[365:].any()); np.testing.assert_array_equal(b,[10,0,0]); np.testing.assert_array_equal(w,[10,0,0]); self.assertEqual(meta['extinction_year'],2100); self.assertEqual(ep.series_gate(z,m,b,w,self.block,self.rho),0.)

    def test_extinction_raw_mass_must_close(self):
        q=np.zeros((730,3)); mo=self.monthly(q); a=v=np.array([10.,0.,0.])
        with self.assertRaisesRegex(RuntimeError,'mass balance'): ep.truncate_extinction(q,mo,a,v,self.block,self.rho)

    def test_extinction_at_terminal_boundary(self):
        q=np.zeros((730,3)); q[-1,0]=9.; a=v=np.array([10.,10.,0.]); mo=self.monthly(q)
        z,m,b,w,extra=ep.truncate_extinction(q,mo,a,v,self.block,self.rho)
        np.testing.assert_array_equal(z,q); self.assertFalse(extra); self.assertEqual(ep.series_gate(z,m,b,w,self.block,self.rho),0.)

    def test_schedule_applies_first_once_excludes_terminal(self):
        prev=np.array([.1,.2]); cover=np.array([[.2,.2],[.2,.2],[.4,.2]])
        self.assertEqual(ep.schedule_for(prev,cover,self.block),{'2099-01-01':[.2,.2]})
        self.assertEqual(ep.schedule_for(cover[0],cover,self.block),{})

    def test_cache_provenance(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td); (p/'series.npz').write_bytes(b'payload'); ip={'predecessor':'a','forcing':'b'}
            atomic_json(p/'report.json',dict(status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',inputs=ip,outputs={'series.npz':sha(p/'series.npz')}))
            self.assertIsNotNone(ep.cached(p,ip))
            with self.assertRaisesRegex(RuntimeError,'checkpoint differs'): ep.cached(p,dict(ip,predecessor='c'))
            (p/'series.npz').write_bytes(b'changed')
            with self.assertRaisesRegex(RuntimeError,'checksum differs'): ep.cached(p,ip)

    def test_legacy_checkpoint_scope(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td); (p/'series.npz').write_bytes(b'payload')
            ip=dict(implementation=ep.PRE_HASSANABAD_FIX,model='GFDL-ESM4',scenario='ssp370',period=[2031,2040],gid='RGI60-14.05447',forcing='f',historical_maps='h',predecessor='p')
            def receipt(inputs):
                atomic_json(p/'report.json',dict(status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',inputs=inputs,outputs={'series.npz':sha(p/'series.npz')}))
            receipt(ip); expected=dict(ip,implementation='new')
            self.assertIsNotNone(ep.cached(p,expected))
            for k,v in [('gid',ep.tr.GID),('period',[2041,2050]),('scenario','ssp126'),('model','MRI-ESM2-0'),('implementation','unknown')]:
                bad=dict(ip,**{k:v}); receipt(bad)
                with self.assertRaisesRegex(RuntimeError,'checkpoint differs'): ep.cached(p,dict(bad,implementation='new'))
            receipt(ip)
            with self.assertRaisesRegex(RuntimeError,'checkpoint differs'): ep.cached(p,dict(expected,forcing='changed'))
            (p/'series.npz').write_bytes(b'changed')
            with self.assertRaisesRegex(RuntimeError,'checksum differs'): ep.cached(p,expected)

    def test_hydro_area_gate_reported_late_century_discrepancies(self):
        a=[57562.09823496592,20027.41422407267,155377.46073773972,0.]
        h=[57562.12705604431,20027.414224072578,155377.48943431632,0.]
        notes=ep.hydro_area_gate(a,h,[2091,2092,2097,2100])
        self.assertEqual([n['year'] for n in notes],[2091,2097])
        self.assertAlmostEqual(notes[0]['abs_difference_m2'],.028821078391047195)
        for a,h in [(57562.,57562.051),(100.,100.03),(0.,.001),(1.,float('nan')),(1.,-1.)]:
            with self.assertRaises(RuntimeError): ep.hydro_area_gate([a],[h],[2100])
        self.assertEqual(ep.hydro_area_gate([100.,0.],[100.,0.],[2099,2100]),[])

    def test_reconstructed_area_gate_bounded_and_logged(self):
        # Use the measured hydro comparison as a synthetic reconstruction
        # discrepancy; the actual failed bin values are not in the archive.
        for scalar in (False,True):
            notes=[]
            for y,a,h in [(2091,57562.09823496592,57562.12705604431),
                          (2097,155377.46073773972,155377.48943431632)]:
                ep.reconstructed_area_gate(a,h,y,'Block bin area differs',notes,scalar=scalar)
            self.assertEqual([n['year'] for n in notes],[2091,2097])
            self.assertAlmostEqual(notes[0]['abs_difference_m2'],.028821078391047195)
            ep.reconstructed_area_gate(100.,100.,2101,'Terminal area',notes,scalar=scalar)
            ep.reconstructed_area_gate(0.,0.,2101,'Terminal area',notes,scalar=scalar)
            self.assertEqual(len(notes),2)
            for a,h in [(57562.,57562.051),(100.,100.03),(0.,.001),(.001,0.),(1.,float('nan')),(1.,-1.)]:
                with self.assertRaisesRegex(RuntimeError,'year'):
                    ep.reconstructed_area_gate(a,h,2100,'Block bin area differs',notes,scalar=scalar)
            self.assertEqual(len(notes),2)

    def test_pre_bin_checkpoint_scope(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td); (p/'series.npz').write_bytes(b'payload')
            old=dict(implementation=ep.PRE_BIN_FIX,model='GFDL-ESM4',scenario='ssp126',period=[2091,2100],gid='RGI60-14.01101',forcing='f',historical_maps='h',predecessor='p')
            new=dict(old,implementation='new')
            atomic_json(p/'report.json',dict(status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',inputs=old,outputs={'series.npz':sha(p/'series.npz')}))
            self.assertIsNotNone(ep.cached(p,new))
            self.assertEqual(ep.reviewed_plan(p,new),old)
            for k,v in [('forcing','changed'),('predecessor','changed'),('scenario','ssp585'),('model','MRI-ESM2-0'),('period',[2081,2090])]:
                with self.assertRaisesRegex(RuntimeError,'checkpoint differs'): ep.cached(p,dict(new,**{k:v}))
                with self.assertRaisesRegex(RuntimeError,'plan differs'): ep.reviewed_plan(p,dict(new,**{k:v}))
            self.assertFalse(ep.pre_bin_glacier_inputs(dict(old,scenario='ssp370')))
            (p/'series.npz').write_bytes(b'changed')
            with self.assertRaisesRegex(RuntimeError,'checksum differs'): ep.cached(p,new)

    def test_pre_area_checkpoint_reuse_and_input_identity(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td); (p/'series.npz').write_bytes(b'payload')
            old=dict(implementation=ep.PRE_AREA_FIX,model='GFDL-ESM4',scenario='ssp126',period=[2091,2100],gid='RGI60-14.01101',forcing='f',historical_maps='h',predecessor='p')
            new=dict(old,implementation='new')
            atomic_json(p/'report.json',dict(status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',inputs=old,outputs={'series.npz':sha(p/'series.npz')}))
            self.assertIsNotNone(ep.cached(p,new))
            for k,v in [('forcing','changed'),('predecessor','changed'),('scenario','ssp585')]:
                with self.assertRaisesRegex(RuntimeError,'checkpoint differs'): ep.cached(p,dict(new,**{k:v}))
            self.assertFalse(ep.pre_area_glacier_inputs(dict(old,scenario='ssp585')))
            self.assertFalse(ep.pre_area_glacier_inputs(dict(old,implementation='unknown')))
            self.assertEqual(ep.reviewed_plan(p,new),old)
            with self.assertRaisesRegex(RuntimeError,'plan differs'): ep.reviewed_plan(p,dict(new,forcing='changed'))
            (p/'report.json').unlink()
            self.assertEqual(ep.reviewed_plan(p,new),new)

    def test_hassanabad_historical_source_receipt(self):
        with tempfile.TemporaryDirectory() as td:
            p=Path(td); hashes={n:'a'*64 for n in ('mb_calib.json','climate_historical.nc','model_flowlines.pkl','model_geometry_spinup_historical.nc','model_diagnostics_spinup_historical.nc')}
            atomic_json(p/'report.json',dict(rgi_id=ep.tr.GID,status='TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED',source_archive_level=4,source_sha256=hashes))
            digest=sha(p/'report.json'); old=dict(source='authenticated Hassanabad pilot',source_report=digest); prov=dict(glacier_pilot=digest)
            with patch.object(ep.tr,'OUT',p):
                self.assertEqual(ep.historical_source_hashes(ep.tr.GID,old,prov),hashes)
                self.assertEqual(ep.historical_source_hashes('RGI60-14.05447',{'source_sha256':hashes},{}),hashes)
                with self.assertRaisesRegex(RuntimeError,'source receipt differs'): ep.historical_source_hashes(ep.tr.GID,old,dict(glacier_pilot='bad'))
                (p/'report.json').write_text('{}')
                with self.assertRaisesRegex(RuntimeError,'source receipt differs'): ep.historical_source_hashes(ep.tr.GID,old,prov)

    def test_transition_ledger_exact_noop_and_real_transition(self):
        p=dict(area=[1e8,1e8],cover=[.1,1e-20],schedule={'2071-01-01':[.2,2e-20]})
        r=dict(date='2071-01-01',index=0,cell_area_m2=1e8,new_glacier_fraction=.2,residual_m3=0,soil_residual_deficit_m3=0,groundwater_exchange_m3=0)
        prior,audit=ep.transition_ledger(p,[r]); np.testing.assert_array_equal(prior,[.2,2e-20])
        self.assertEqual(audit['status'],'PASSED'); self.assertEqual(audit['exact_area_noops'],1)
        self.assertEqual(audit['scheduled_fraction_changes'],2)
        _,audit=ep.transition_ledger(p,[]); self.assertEqual(audit['status'],'BLOCKED'); self.assertEqual(len(audit['unexplained_missing']),1)
        for rows in ([r,r],[dict(r,residual_m3=.01001)],[dict(r,groundwater_exchange_m3=-1)],[dict(r,soil_residual_deficit_m3=-1)],[dict(r,new_glacier_fraction=.21)],[dict(r,index=2)]):
            self.assertEqual(ep.transition_ledger(p,rows)[1]['status'],'BLOCKED')

    def test_transition_ledger_multiplication_noop_requires_runtime_area(self):
        # Choose adjacent distinct non-glacier fractions which round to the
        # same land area with the logged runtime cell area.
        area=1e8; old=None
        for c in np.linspace(.01,.4,1000):
            c=float(c); new=float(np.nextafter(c,1.))
            while 1-c==1-new: new=float(np.nextafter(new,1.))
            if area*(1-c)==area*(1-new): old=c; break
        self.assertIsNotNone(old)
        p=dict(area=[area],cover=[.5],schedule={'2071-01-01':[old],'2072-01-01':[new]})
        r=dict(date='2071-01-01',index=0,cell_area_m2=area,new_glacier_fraction=old,residual_m3=0,soil_residual_deficit_m3=0,groundwater_exchange_m3=0)
        self.assertEqual(ep.transition_ledger(p,[r])[1]['status'],'PASSED')
        p=dict(area=[area],cover=[old],schedule={'2072-01-01':[new]})
        self.assertEqual(ep.transition_ledger(p,[])[1]['status'],'BLOCKED')

    def test_reviewed_plan_preserves_original_identity_only(self):
        with tempfile.TemporaryDirectory() as td:
            out=Path(td); p=dict(implementation='new',model=ep.PREFIX[0],scenario=ep.PREFIX[1],period=list(ep.RECOVERY_BLOCK),forcing='x')
            old=dict(p,implementation=ep.PRE_TRANSITION_FIX)
            atomic_json(out/'coverage.json',dict(plan=old)); digest=sha(out/'coverage.json')
            with patch.object(ep,'RECOVERY_HASHES',{'coverage.json':digest}):
                self.assertEqual(ep.reviewed_plan(out,p),old)
                self.assertEqual(ep.reviewed_plan(out,dict(p,scenario='ssp126'))['implementation'],'new')
                with self.assertRaisesRegex(RuntimeError,'plan differs'): ep.reviewed_plan(out,dict(p,forcing='changed'))
                (out/'coverage.json').write_text('{}')
                self.assertEqual(ep.reviewed_plan(out,p),p)
        for block in (*ep.REVIEWED_BLOCKS,ep.RECOVERY_BLOCK):
            ip=dict(implementation=ep.PRE_TRANSITION_FIX,model=ep.PREFIX[0],scenario=ep.PREFIX[1],period=list(block))
            self.assertTrue(ep.pre_transition_glacier_inputs(ip)); self.assertFalse(ep.pre_transition_glacier_inputs(dict(ip,scenario='ssp126')))
        self.assertFalse(ep.pre_transition_glacier_inputs(dict(ip,period=[2081,2090])))

    def test_boundary_uses_last_simulated_cover_not_terminal_geometry(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); h=root/'handoff'; h.mkdir(); p=root/'prior'; (p/'cwatm').mkdir(parents=True); (p/'maps').mkdir(); (p/'individual').mkdir()
            cells=np.array([[1,2],[3,4]]); base=np.array([.15,.2]); prior=np.array([.1,.25]); target=np.array([.08,.24]); area=np.array([1e6,2e6]); np.savez(h/'initial_cover.npz',cells=cells,original_cover=base,previous_cover=base,target_cover=base,area=area)
            np.savez(p/'maps/area.npz',cells=cells,base=base,area=area,cover=np.stack([base,prior,target])); atomic_json(p/'maps/report.json',dict(outputs={'area.npz':sha(p/'maps/area.npz')}))
            run=p/'cwatm'; (run/'initial_20981231.nc').write_bytes(b'native'); np.savez(run/'state_2098-12-31.npz',fracGlacierCover=prior); atomic_json(run/'run_receipt.json',dict(outputs={n:sha(run/n) for n in ('initial_20981231.nc','state_2098-12-31.npz')}))
            prev=dict(kind='block',folder='prior',maps=sha(p/'maps/report.json'),run_receipt=sha(run/'run_receipt.json'))
            with patch.object(ep,'ROOT',root),patch.object(ep.ff,'OUT',h):
                spec,c,b,old,new,a=ep.predecessor_hydro(prev,self.block)
                np.testing.assert_array_equal(old,prior); np.testing.assert_array_equal(new,target); self.assertEqual(spec['native'],'prior/cwatm/initial_20981231.nc')

if __name__=='__main__': unittest.main()
