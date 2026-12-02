import unittest
import numpy as np
from karakoram import future_climate as c, future_terminal as t, future_restart as r

class FutureInitializationTests(unittest.TestCase):
    def inputs(self):
        # Two reference years and one future year.
        months=np.tile(np.arange(1,13),3)
        hist=np.arange(36)<24
        raw=np.arange(1.,37.)[:,None,None]
        return raw,months,hist
    def test_additive(self):
        raw,months,hist=self.inputs(); era=raw[hist]+4
        result,_=c.adjust(raw,era,months,hist,'add')
        np.testing.assert_allclose(result,raw+4)
        np.testing.assert_allclose(result[24:]-result[:12],raw[24:]-raw[:12])
    def test_ratio(self):
        raw,months,hist=self.inputs(); era=raw[hist]*2
        result,_=c.adjust(raw,era,months,hist,'ratio')
        np.testing.assert_allclose(result,raw*2)
    def test_zero_reference(self):
        raw,months,hist=self.inputs(); raw[hist]=0
        with self.assertRaises(RuntimeError): c.adjust(raw,np.ones_like(raw[hist]),months,hist,'ratio')
        adjusted,_=c.adjust(raw,raw[hist],months,hist,'ratio')
        np.testing.assert_array_equal(adjusted,raw)
    def test_regression(self):
        x={k:np.ones(2) for k in ('daily','monthly','area','volume')}
        t.regression(x,x)
        with self.assertRaises(RuntimeError): t.regression(x,dict(x,volume=np.zeros(2)))
    def test_split_plan(self):
        plan=dict(cover=[0.],schedule={'2005-01-01':[.1],'2018-01-01':[.2],'2019-01-01':[.3]},release_base={'melt':[1,2,3],'rain':[4,5,6]},flux_delta={})
        split=r.split_plan(plan,2)
        self.assertEqual(split['cover'],[.2]); self.assertEqual(split['schedule'],{'2019-01-01':[.3]}); self.assertEqual(split['release_base'],{'melt':[3],'rain':[6]})
        self.assertEqual(plan['cover'],[0.])
    def test_daily_regression(self):
        a=[dict(date='2019-01-01',outlet_m3=10.)]
        self.assertTrue(r.compare_rows(a,a,1e-6,.05)[0]['passed'])
        self.assertFalse(r.compare_rows(a,[dict(date='2019-01-01',outlet_m3=11.)],1e-6,.05)[0]['passed'])
