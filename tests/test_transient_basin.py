import unittest
from unittest.mock import patch
import numpy as np
from karakoram import transient_basin as b

class TransientBasinTests(unittest.TestCase):
    def test_month_slices(self):
        self.assertEqual(len(b.MONTH_SLICES),180)
        self.assertEqual(b.MONTH_SLICES[-1].stop,b.N)
        self.assertEqual(sum(s.stop-s.start for s in b.MONTH_SLICES),5478)
        self.assertEqual(b.MONTH_SLICES[37].stop-b.MONTH_SLICES[37].start,29)
    def test_monthly_validation(self):
        daily=np.ones((b.N,3)); monthly=np.array([daily[s].sum(axis=0) for s in b.MONTH_SLICES]).reshape(15,12,3)
        area=np.ones(16); volume=area.copy(); b.check_series(daily,monthly,area,volume)
        monthly[0,0,0]+=1
        with self.assertRaises(RuntimeError): b.check_series(daily,monthly,area,volume)
    def test_capacity_gate(self):
        area=np.array([10.,20.,30.,40.]); base=np.array([.2,1.,.5,1.]); a=np.array([[2.,20.,31.,35.]])
        cover,invalid=b.fractions(a,area,base)
        np.testing.assert_array_equal(invalid,[[0,2],[0,3]])
        self.assertEqual(cover[0,2],31/30)
        _,invalid=b.fractions(np.array([[10.,20.,0.,40.]]),area,base)
        np.testing.assert_array_equal(invalid,[[0,0]])
    def test_l4_archive(self):
        url,path=b.archive_location('RGI60-14.05')
        self.assertTrue(url.endswith('/RGI62/b_080/L4/RGI60-14/RGI60-14.05.tar'))
        self.assertTrue(str(path).endswith('/download_cache/'+url.split('://')[1]))
    def test_runtime_launcher(self):
        cmd=b.basin_command(b.RUN)
        self.assertIn('from karakoram.transient_basin import runtime',cmd[-2])
        self.assertEqual(cmd[-1],str(b.RUN/'settings.ini'))
    def test_actual_pilot_series(self):
        # Uses a local installed pilot if present, otherwise this integration test is skipped.
        if not (b.tr.OUT/'report.json').is_file(): self.skipTest('local transient pilot not installed')
        import tempfile
        from pathlib import Path
        with tempfile.TemporaryDirectory() as tmp, patch.object(b,'CASES',Path(tmp)):
            b.reuse_pilot({'test':True})
            self.assertIsNotNone(b.cached(b.tr.GID,{'test':True}))

    def test_recovery_provenance(self):
        current={'implementation':b.sha(b.Path(b.__file__)),'fixed':'abc'}
        previous=dict(current,implementation=b.PRE_RECOVERY_IMPL)
        self.assertTrue(b.compatible_provenance(b.tr.GID,previous,current))
        self.assertFalse(b.compatible_provenance(b.tr.GID,dict(previous,fixed='changed'),current))
        self.assertFalse(b.compatible_provenance(next(iter(b.RECOVERY_IDS)),previous,current))
        self.assertFalse(b.compatible_provenance(b.tr.GID,dict(previous,implementation='unknown'),current))

    def test_recovery_archive_geometry(self):
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import MagicMock
        with tempfile.TemporaryDirectory() as tmp:
            root=b.Path(tmp)
            gd=SimpleNamespace(get_filepath=lambda k,filesuffix='':str(root/(k+filesuffix)))
            (root/'diagnostics').write_text('{"inversion_glen_a":2e-24,"inversion_fs":0}')
            (root/'model_geometry_historical').touch()
            (root/'model_diagnostics_historical').touch()
            fm=MagicMock(years=[2005],area_m2=12.,volume_m3=100.)
            xr=MagicMock(); xr.open_dataset.return_value.__enter__.return_value.attrs={'glen_a':3e-24,'fs':0.}
            cfg=SimpleNamespace(PARAMS={'glen_a':1e-24,'fs':0.})
            files={}
            init,a,v,d,report=b.recovery_initialization(gd,cfg,None,lambda p:fm,xr,files)
            self.assertEqual(init['init_model_filesuffix'],'_historical')
            self.assertEqual(d['glen_a'],3e-24)
            self.assertEqual((a,v),(12.,100.))
            self.assertEqual(report['method'],'archive_geometry_recovery')
            fm.run_until.assert_called_once_with(2005)

    def test_recovery_forward_only(self):
        import tempfile
        from types import SimpleNamespace
        from unittest.mock import MagicMock
        with tempfile.TemporaryDirectory() as tmp:
            root=b.Path(tmp)
            fls=[SimpleNamespace(area_m2=12.,volume_m3=100.)]
            gd=SimpleNamespace(get_filepath=lambda k,filesuffix='':str(root/(k+filesuffix)),rgi_date=2002,read_pickle=lambda k:fls)
            (root/'diagnostics').write_text('{"inversion_glen_a":2e-24,"inversion_fs":0}')
            fm=MagicMock(years=[2005],area_m2=11.,volume_m3=90.)
            tasks=MagicMock(); cfg=SimpleNamespace(PARAMS={'glen_a':1e-24,'fs':0.})
            init,a,v,d,report=b.recovery_initialization(gd,cfg,tasks,lambda p:fm,None,{})
            self.assertEqual((a,v),(11.,90.))
            self.assertEqual(tasks.run_from_climate_data.call_args.kwargs['ys'],2003)
            self.assertEqual(tasks.run_from_climate_data.call_args.kwargs['ye'],2005)
            self.assertEqual(report['method'],'inventory_geometry_forward_reconstruction')
            gd.rgi_date=2006
            with self.assertRaisesRegex(RuntimeError,'postdates'):
                b.recovery_initialization(gd,cfg,tasks,lambda p:fm,None,{})

    def test_post_recovery_cache_compatibility(self):
        current={'implementation':b.sha(b.Path(b.__file__)),'fixed':'abc'}
        for gid in b.RECOVERY_IDS:
            self.assertTrue(b.compatible_provenance(gid,dict(current,implementation=b.RECOVERY_IMPL),current))
            self.assertFalse(b.compatible_provenance(gid,dict(current,implementation=b.RECOVERY_IMPL,fixed='changed'),current))

    def test_fixed_fallback_allowlist(self):
        gid='RGI60-14.02154'; other='RGI60-14.08070'
        with patch.object(b,'cached',return_value=None):
            self.assertEqual(b.fallback_members({gid:{},other:{}},{}),{gid})
        with patch.object(b,'cached',return_value={'complete':True}):
            self.assertEqual(b.fallback_members({gid:{}},{}),set())
        with self.assertRaisesRegex(RuntimeError,'Unapproved'):
            b.fixed_fallback(other,{}, {})

    def test_fixed_fallback_authentication(self):
        import tempfile
        gid='RGI60-14.02154'
        with tempfile.TemporaryDirectory() as tmp:
            root=b.Path(tmp); folder=root/'fixed'/gid; folder.mkdir(parents=True)
            (folder/'daily.csv').write_text('test daily data')
            (folder/'report.json').write_text('{}')
            q=np.ones((b.N,2))
            entry=dict(rgi_id=gid,status='COMPUTED',source_directory='fixed/'+gid,daily_sha256=b.sha(folder/'daily.csv'),report_sha256=b.sha(folder/'report.json'),melt_m3=b.N,rain_m3=b.N)
            manifest=dict(rgi_id=gid,daily_sha256=entry['daily_sha256'],overlap_fraction=.5,scaled_melt_m3=b.N*.5,scaled_rain_m3=b.N*.5)
            with patch.object(b,'ROOT',root),patch.object(b.inventory,'OUTPUT',root/'fixed'),patch.object(b.coupling,'read_daily',return_value=q):
                np.testing.assert_array_equal(b.fixed_fallback(gid,entry,manifest),q)
                with self.assertRaisesRegex(RuntimeError,'totals differ'):
                    b.fixed_fallback(gid,entry,dict(manifest,scaled_rain_m3=0))
                (folder/'daily.csv').write_text('changed')
                with self.assertRaisesRegex(RuntimeError,'source changed'):
                    b.fixed_fallback(gid,entry,manifest)
