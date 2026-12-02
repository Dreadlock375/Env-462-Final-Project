import unittest
from types import SimpleNamespace
import numpy as np
from karakoram.dynamic_coupling import remap_depth, bounded_soil, remap_state, cell_stores, allocation_arrays, fixed_cache_compatible, PRE_DRY_IMPLEMENTATION, PRE_FLUX_IMPLEMENTATION, replacement_flux
from karakoram import diagnostics as d


def state():
    a=np.array([1000.,2000.,1500.]); cover=np.array([.4,.2,.1]); mix=np.zeros((6,3));mix[0]=.3;mix[1]=.6;mix[4]=.1
    v=SimpleNamespace(cellArea=a,fracGlacierCover=cover,areaGlacier=a*cover,fracVegCover=mix,numberSnowLayersFloat=2.,SnowCoverS=[np.full(3,.1),np.full(3,.2)],SnowCover=np.full(3,.15),interceptStor=np.full((6,3),.002),runoff_conc=np.full((4,3),.01),gridcell_storage=np.full(3,.04),storGroundwater=np.full(3,.25),channelStorage=np.array([1.,2.,3.]),readAvlStorGroundwater=np.full(3,.24999))
    v.sum_interceptStor=(mix*v.interceptStor).sum(axis=0)
    for i in (1,2,3):
        w=np.full((4,3),.08); setattr(v,'w'+str(i),w); setattr(v,'wres'+str(i),[np.full(3,.04) for _ in range(4)]);setattr(v,'ws'+str(i),[np.full(3,.1) for _ in range(4)]);setattr(v,'sum_w'+str(i),(mix[:4]*w).sum(axis=0))
    v.sum_soil=v.sum_w1+v.sum_w2+v.sum_w3;v.totalSto=v.SnowCover+v.sum_interceptStor+v.sum_soil
    return v

class DynamicCouplingTests(unittest.TestCase):
    def test_depth_volume_and_unchanged(self):
        old=np.array([60.,80.,0.]);new=np.array([80.,40.,0.]); x=np.array([[.1,.2,.3],[.2,.3,.4]])
        y=remap_depth(x,old,new);np.testing.assert_allclose(x*old,y*new);np.testing.assert_array_equal(x[:,2],y[:,2])
    def test_zero_land_transition_rejected(self):
        with self.assertRaises(RuntimeError):remap_depth(np.array([1.]),np.array([1.]),np.array([0.]))
    def test_soil_capacity_and_exchange(self):
        old=np.array([80.,40.]);new=np.array([40.,80.]); x=np.array([[.08,.06]])
        y,ex,deficit=bounded_soil(x,np.full_like(x,.04),np.full_like(x,.1),np.ones_like(x),old,new)
        np.testing.assert_allclose(y,[[.1,.03]]);np.testing.assert_allclose(x[0]*old,y[0]*new+ex)
        self.assertGreater(ex[0],0);self.assertEqual(ex[1],0); np.testing.assert_allclose(deficit,[0,.8])
    def test_runtime_state_retreat_and_advance(self):
        v=state();a,l=d.areas(v);before=cell_stores(v,a,l);mix=v.fracVegCover.copy()
        for target in (np.array([.2,.5,.1]),np.array([.6,.1,.1])):
            records=remap_state(v,target); self.assertEqual(len(records),2); self.assertTrue(all(abs(r['residual_m3'])<1e-8 for r in records))
            a,l=d.areas(v);after=cell_stores(v,a,l)
            np.testing.assert_allclose(sum(before[k] for k in ('land','groundwater','concentration','channel')),sum(after[k] for k in ('land','groundwater','concentration','channel')),atol=1e-8)
            np.testing.assert_array_equal(v.fracVegCover,mix);np.testing.assert_array_equal(before['channel'],after['channel']);self.assertEqual(before['land'][2],after['land'][2])
    def test_noop_preserves_exact_values(self):
        v=state(); a,l=d.areas(v); before=cell_stores(v,a,l);self.assertEqual(remap_state(v,v.fracGlacierCover.copy()),[])
        for k,x in before.items():np.testing.assert_array_equal(x,cell_stores(v,a,l)[k])
    def test_dry_retreat_without_groundwater(self):
        v=state();v.storGroundwater[:]=0
        for i in (1,2,3):getattr(v,'w'+str(i))[:]=.04;setattr(v,'sum_w'+str(i),(v.fracVegCover[:4]*getattr(v,'w'+str(i))).sum(axis=0))
        v.sum_soil=v.sum_w1+v.sum_w2+v.sum_w3;v.totalSto=v.SnowCover+v.sum_interceptStor+v.sum_soil
        a,l=d.areas(v);before=cell_stores(v,a,l)
        records=remap_state(v,np.array([0.,.2,.1])); self.assertEqual(len(records),1)
        self.assertGreater(records[0]['soil_residual_deficit_m3'],0)
        self.assertEqual(records[0]['groundwater_exchange_m3'],0)
        self.assertEqual(v.storGroundwater[0],0)
        np.testing.assert_allclose(v.w1[:2,0],.024)
        a,l=d.areas(v);after=cell_stores(v,a,l)
        np.testing.assert_allclose(sum(before[k] for k in ('land','groundwater','concentration','channel')),sum(after[k] for k in ('land','groundwater','concentration','channel')),atol=1e-8)

    def test_fixed_cache_only_exact_previous_implementation(self):
        plan={'schedule':{},'flux_delta':{}}
        expected={'implementation':'new','pilot':'p','production_run':'r'}
        old=dict(expected,implementation=PRE_DRY_IMPLEMENTATION)
        self.assertTrue(fixed_cache_compatible('fixed',plan,old,expected))
        self.assertFalse(fixed_cache_compatible('stress',plan,old,expected))
        self.assertFalse(fixed_cache_compatible('fixed',dict(plan,schedule={'2005':[]}),old,expected))
        self.assertFalse(fixed_cache_compatible('fixed',plan,dict(old,pilot='changed'),expected))

    def test_float32_rain_roundoff(self):
        fixed=274.5370925417396
        encoded=float(np.float32(fixed))
        self.assertLess(encoded-fixed,0)
        target,correction=replacement_flux(encoded,fixed,0.,'2006-10-16 rain')
        self.assertEqual(target,0.)
        self.assertEqual(correction,fixed-encoded)
        target,correction=replacement_flux(encoded,fixed,1.)
        self.assertEqual(target,1.)
        self.assertGreater(correction,0.)
    def test_background_and_mismatch(self):
        self.assertEqual(replacement_flux(15.,10.,3.),(8.,0.))
        for args in ((9.,10.,0.),(0.,1.,5.),(10.,-1.,0.),(10.,1.,float('nan'))):
            with self.assertRaises(RuntimeError): replacement_flux(*args)
        fixed=274.5370925417396
        encoded=float(np.nextafter(np.float32(fixed),np.float32(-np.inf)))
        with self.assertRaises(RuntimeError): replacement_flux(encoded,fixed,0.)
    def test_stress_cache_only_unchanged_flux(self):
        plan={'schedule':{'2005':[.1]},'flux_delta':{}}
        expected={'implementation':'new','pilot':'p','production_run':'r'}
        old=dict(expected,implementation=PRE_FLUX_IMPLEMENTATION)
        self.assertTrue(fixed_cache_compatible('stress',plan,old,expected))
        self.assertFalse(fixed_cache_compatible('stress',dict(plan,flux_delta={'2005':[1,1]}),old,expected))
        self.assertFalse(fixed_cache_compatible('stress',plan,dict(old,implementation=PRE_DRY_IMPLEMENTATION),expected))
        self.assertTrue(fixed_cache_compatible('fixed',dict(plan,schedule={}),old,expected))
        self.assertFalse(fixed_cache_compatible('hassanabad',plan,old,expected))

    def test_spatial_allocation_simulation_years(self):
        index={(642,i):i for i in range(6)}
        rows=[dict(year=y,row=642,col=i,static_overlap_m2=10,provisional_dynamic_area_m2=11)
              for y in range(2005,2020) for i in range(6)]
        static,annual=allocation_arrays(rows,index,np.full(6,100.))
        self.assertEqual(set(annual),set(range(2005,2020)))
        np.testing.assert_array_equal(static,np.full(6,10.))
        np.testing.assert_array_equal(annual[2019],np.full(6,11.))
        for bad in (rows[:-1],rows+[rows[0]],rows+[dict(rows[-1],year=2020)],
                    rows[:-1]+[dict(rows[-1],static_overlap_m2=12)]):
            with self.assertRaises(RuntimeError):allocation_arrays(bad,index,np.full(6,100.))
