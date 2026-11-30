"""Synthetic tests for the isolated 5-minute drainage correction."""
import unittest
import numpy as np
from karakoram.basin import cut_drainage_edge

class Routing5Tests(unittest.TestCase):
    def setUp(self):
        self.ldd=np.array([[2,2,2],[6,6,2],[6,6,5]],dtype=float)
        self.area=np.ones((3,3))
        self.lat=np.array([2.,1.,0.]);self.lon=np.array([0.,1.,2.])

    def test_cut_removes_only_upstream_tributary(self):
        before=self.ldd.copy()
        edited,original,remain=cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(2,2),(1,0),(1,1))
        self.assertEqual(original.sum(),9)
        self.assertEqual(remain.sum(),7)
        self.assertFalse(remain[0,0]);self.assertFalse(remain[1,0])
        self.assertEqual(edited[1,0],5)
        np.testing.assert_array_equal(self.ldd,before)
        self.assertEqual(np.count_nonzero(edited!=before),1)

    def test_wrong_target_rejected(self):
        with self.assertRaisesRegex(RuntimeError,'Unexpected source drainage edge'):
            cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(2,2),(1,0),(1,2))

    def test_outlet_cut_rejected(self):
        with self.assertRaises(RuntimeError):
            cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(1,0),(1,0),(1,1))
