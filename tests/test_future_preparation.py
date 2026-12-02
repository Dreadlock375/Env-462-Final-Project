import unittest
import numpy as np
from karakoram import future_preparation as f

class FuturePreparationTests(unittest.TestCase):
    def test_geometry_changes(self):
        a=np.tile(np.array([[10.],[20.]]),(1,16)); a[:,1:]+=np.array([[5.],[-3.]])
        annual, top=f.geometry_summary(['a','b'],a,a*2)
        self.assertAlmostEqual(annual[0]['net_area_change_km2'],2e-6)
        self.assertAlmostEqual(annual[0]['gross_gain_km2'],5e-6)
        self.assertAlmostEqual(annual[0]['gross_loss_km2'],3e-6)
        self.assertEqual(top[0]['rgi_id'],'a')
        self.assertEqual(annual[1]['net_area_change_km2'],0)
    def test_bad_geometry(self):
        with self.assertRaises(RuntimeError): f.geometry_summary(['a'],np.ones((1,15)),np.ones((1,15)))
        with self.assertRaises(RuntimeError): f.geometry_summary(['a'],np.ones((1,16))*-1,np.ones((1,16)))
    def test_plan(self):
        p=f.request_plan(); self.assertEqual(len(p['requests']),4)
        for r in p['requests'].values():
            self.assertEqual(len(r['paths']),9); self.assertEqual(len(set(r['paths'])),9)
            self.assertEqual(r['operations'][0]['operation'],'cutout_bbox')
            self.assertEqual(r['operations'][0]['bbox'],[70.5,84.,29.,39.])
        self.assertEqual(p['reference_period'],[2005,2019]); self.assertEqual(p['status'],'REQUEST_PLAN_NOT_YET_FORCING')
