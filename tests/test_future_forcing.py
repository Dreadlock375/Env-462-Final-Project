import datetime as dt
import unittest
import numpy as np
from karakoram import future_forcing as f, future_glacier_pilot as gp

class FutureForcingTests(unittest.TestCase):
    def test_reference_distribution(self):
        raw=np.array([[0.,2.],[1.,0.],[3.,1.],[0.,4.]])
        obs=np.array([[0.,9.],[5.,0.],[9.,3.],[1.,4.]])
        x,r=f.rank_adjust(raw,obs,raw,np.array([.5,.5]))
        np.testing.assert_allclose(x.mean(0),obs.mean(0))
        np.testing.assert_allclose(np.sort(x,axis=0),np.sort(obs,axis=0))
        np.testing.assert_allclose(r['ratio'],1)
        self.assertEqual(x[2,0],9.)

    def test_dry_reference_regularization(self):
        raw=np.array([[.00001,2.],[.00002,3.],[.00003,4.]])
        obs=np.array([[0.,2.],[4.,3.],[2.,4.]])
        target=np.array([[0.,3.],[.2,4.],[.4,5.]])
        w=np.array([.1,.9]); x,r=f.rank_adjust(raw,obs,target,w)
        self.assertLess(r['ratio'][0],10.)
        np.testing.assert_allclose(x.mean(0),r['desired'])
        self.assertGreater(r['ratio'][0],1.)
        self.assertTrue(np.isfinite(x).all())

    def test_dry_observation_flag(self):
        a=np.ones((3,2)); o=np.array([[0.,1.],[0.,2.],[0.,3.]])
        x,r=f.rank_adjust(a,o,a*2,np.array([.5,.5]))
        self.assertTrue(r['unsupported'][0]); self.assertFalse(r['unsupported'][1]); self.assertTrue((x[:,0]==0).all())
        np.testing.assert_allclose(r['ratio'],2.)

    def test_invalid_inputs(self):
        with self.assertRaises(RuntimeError): f.rank_adjust(np.ones((2,2))*-1,np.ones((2,2)),np.ones((2,2)),np.array([.5,.5]))
        with self.assertRaises(RuntimeError): f.rank_adjust(np.zeros((2,2)),np.ones((2,2)),np.ones((2,2)),np.array([.5,.5]))

    def test_tie_order_and_holdout_shape(self):
        a=np.array([[0.,1.],[1.,2.],[2.,3.]])
        o=np.array([[0.,2.],[1.,3.],[2.,4.]])
        t=np.array([[0.,4.],[0.,0.],[1.,2.],[1.,3.]])
        out,r=f.rank_adjust(a,o,t,np.array([.5,.5]))
        self.assertEqual(out.shape,t.shape); self.assertGreaterEqual(out[0,0],out[1,0]); self.assertGreaterEqual(out[3,0],out[2,0])
        np.testing.assert_allclose(out.mean(0),r['desired'])

    def test_mean_candidate_undefined(self):
        a=np.array([[0.,1.],[0.,2.]]); o=np.ones_like(a); x,bad=f.mean_candidate(a,o,a)
        self.assertTrue(bad[0]); self.assertTrue(np.isnan(x[:,0]).all()); self.assertFalse(bad[1]); self.assertAlmostEqual(x[:,1].mean(),1.)

    def test_annual_extremes(self):
        days=[dt.date(2020,1,1)+dt.timedelta(days=i) for i in range(366)]
        p=np.ones(366); p[1:4]=3; result=f.annual_extremes(days,p)[0]
        self.assertEqual(result['rx1day_mm'],3); self.assertEqual(result['rx5day_mm'],11); self.assertEqual(result['total_mm'],372)

    def test_glacier_month_units(self):
        days=f.FUTURE; rows=gp.month_rows(days,np.ones(len(days))*2,np.ones(len(days))*3)
        t,temp,pr=gp.monthly_values(rows); self.assertEqual(len(t),132); self.assertEqual(pr[1],87); self.assertEqual(pr[13],84); self.assertEqual(temp[0],2)
        with self.assertRaises(RuntimeError): gp.month_rows(days[:-1],np.ones(len(days)-1),np.ones(len(days)-1))

    def test_future_series(self):
        a=np.ones((len(f.FUTURE),3)); rows=gp.month_rows(f.FUTURE,np.ones(len(a)),np.ones(len(a)))
        monthly=np.array([[len(z)]*3 for z in rows.values()]).reshape(11,12,3)
        gp.check_series(a,monthly,np.ones(12),np.ones(12)); monthly[0,0,0]+=1
        with self.assertRaises(RuntimeError): gp.check_series(a,monthly)

    def test_native_weights(self):
        lat=np.array([1.,0.]); lon=np.array([0.,1.]); g=dict(lat=lat,lon=lon,y=np.array([0,1]),x=np.array([1,0]),area=np.array([3.,1.]))
        np.testing.assert_allclose(f.native_weights(lat,lon,g),[0,.75,.25,0])
