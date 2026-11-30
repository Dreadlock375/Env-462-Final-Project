import datetime as dt
import tempfile
from pathlib import Path
import unittest
import numpy as np
from karakoram import fine_historical as f, hydrology as h

class FineHistoricalTests(unittest.TestCase):
    def test_remap_constant_and_nested_partition(self):
        src=np.array([0.125,0.375]); dst=np.arange(6)/12+1/24
        wx=f.overlap_weights(src,dst)
        np.testing.assert_allclose(wx.sum(axis=1),1)
        np.testing.assert_allclose(wx.sum(axis=0),3)
        np.testing.assert_allclose(wx@np.array([5.,7.]),[5,5,5,7,7,7])
        wy=f.overlap_weights(src[::-1]+30,dst[::-1]+30,True)
        np.testing.assert_allclose(wy@np.ones(2),1)
    def test_incomplete_climate_coverage(self):
        with self.assertRaisesRegex(RuntimeError,'not fully covered'):
            f.overlap_weights([.125,.375],[-.125,-.0416666667,.0416666666])
    def test_no_masked_or_nonfinite_input(self):
        for x in (np.array([np.nan]),np.ma.array([1.],mask=[True])):
            with self.assertRaises(RuntimeError): f.numeric(x)
    def test_settings_isolation_and_pilot(self):
        text=f.settings(f.RESULTS/'pilot',dt.date(2006,7,31),h.FROZEN,2010,True)
        for name in ('ldd.nc','dzRel_5min_detrended.nc','chanmanning.nc','chanlength.nc','chanheight.nc','forest_ksat1'):
            if name=='forest_ksat1': continue
            self.assertIn(name,text)
        self.assertIn(str(f.ROUTING/'ldd.nc'),text)
        self.assertIn(str(f.STATIC/'soil/ksat1_5min.nc'),text)
        self.assertIn('fixLandcoverYear = 2010',text)
        self.assertIn('OUT_MAP_Daily = GlacierMelt, GlacierRain, fracGlacierCover, runoff, runoff_m3',text)
        self.assertNotIn('/spatial/30min/',text)
        self.assertNotIn('/cwatm_050deg',text)
        self.assertNotIn('OUT_MAP_Daily',f.settings(f.RESULTS/'calibrated',h.LAST,h.FROZEN,2010))
        self.assertIn('/spatial/30min/',h.settings(f.ROOT/'results/test',h.LAST,h.FROZEN))
    def test_stage_atomicity_and_resume(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)/'stage'; inputs={'digest':'test'}
            with self.assertRaises(ValueError):
                with f.staging(root) as p:
                    (p/'file').write_text('partial')
                    raise ValueError('stop')
            self.assertFalse(root.exists())
            with f.staging(root) as p:
                (p/'file').write_text('complete'); f.finish(p,inputs,status='OK')
            self.assertEqual(f.checkpoint(root,inputs)['status'],'OK')
            with self.assertRaises(RuntimeError): f.checkpoint(root,{'digest':'changed'})
            (root/'file').write_text('changed')
            with self.assertRaises(RuntimeError): f.checkpoint(root,inputs)

if __name__=='__main__': unittest.main()
