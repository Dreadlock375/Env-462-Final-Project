"""Calendar and numerical regressions for the long-horizon forcing adapter."""
import unittest
import numpy as np
from karakoram import ensemble_forcing as ef, future_climate as fc, future_forcing as ff

class EnsembleForcingTests(unittest.TestCase):
    def setUp(self):
        rng=np.random.default_rng(410)
        self.r=rng.uniform(1,5,(36,2,3)); self.o=rng.uniform(.1,8,(36,2,3)); self.t=rng.uniform(1,10,(24,2,3))
        self.rm=np.tile(np.arange(1,13),3); self.tm=np.tile(np.arange(1,13),2)
        self.w=np.ones(6)/6

    def test_calendar(self):
        days=[d for a,b in ef.BLOCKS for d in ef.dates(a,b)]
        self.assertEqual(days,ef.dates(2020,2100)); self.assertEqual(len(days),29585)
        self.assertEqual(len(ef.dates(2100,2100)),365)
        self.assertEqual(len(ef.dates(2020,2030)),4018)

    def test_additive_exact_pilot_math(self):
        self.compare_mean('add')

    def test_ratio_exact_pilot_math(self):
        self.compare_mean('ratio')

    def compare_mean(self,mode):
        all_raw=np.concatenate((self.r,self.t)); months=np.concatenate((self.rm,self.tm)); hist=np.arange(len(all_raw))<len(self.r)
        expected,_=fc.adjust(all_raw,self.o,months,hist,mode)
        actual,_=ef.mean_adjust(self.r,self.o,self.t,self.rm,self.tm,mode)
        np.testing.assert_array_equal(actual,expected[len(self.r):])

    def test_rank_exact_pilot_math(self):
        z,_=ef.precip_adjust(self.r,self.o,self.t,self.rm,self.tm,self.w)
        result=np.empty_like(self.t)
        for m in range(1,13):
            r=self.r[self.rm==m].reshape(-1,6)*86400; o=self.o[self.rm==m].reshape(-1,6)*86400; t=self.t[self.tm==m].reshape(-1,6)*86400
            expected,_=ff.rank_adjust(r,o,t,self.w)
            result[self.tm==m]=expected.reshape(-1,2,3)/86400
        np.testing.assert_array_equal(z,result)

    def test_block_change_not_pooled(self):
        r=np.full_like(self.r,1/86400); o=2*r; t=np.full_like(self.t,1/86400)
        a,_=ef.precip_adjust(r,o,t,self.rm,self.tm,self.w); b,_=ef.precip_adjust(r,o,3*t,self.rm,self.tm,self.w)
        np.testing.assert_allclose(b,3*a,rtol=1e-12)

    def test_unsupported_dry_active_pixel(self):
        o=self.o.copy(); o[:,0,0]=0
        with self.assertRaisesRegex(RuntimeError,'dry ERA5 reference'):
            ef.precip_adjust(self.r,o,self.t,self.rm,self.tm,self.w)

    def test_unidentifiable_ratio(self):
        r=self.r.copy(); r[:,0,0]=0
        with self.assertRaisesRegex(RuntimeError,'zero GCM reference'):
            ef.mean_adjust(r,self.o,self.t,self.rm,self.tm,'ratio')

    def test_negative_non_temperature(self):
        with self.assertRaisesRegex(RuntimeError,'Negative output'):
            ef.check_output('pr',np.array([-1.]))
        with self.assertRaisesRegex(RuntimeError,'Invalid humidity'):
            ef.check_output('huss',np.array([1.]))

    def test_scope_isolated(self):
        base,out=ef.paths('GFDL-ESM4','ssp370')
        self.assertIn('ensemble',base.parts); self.assertIn('ensemble',out.parts)
        self.assertNotEqual(base,ff.BASE)
        self.assertNotEqual(ef.paths('GFDL-ESM4','ssp126'),(base,out))

if __name__=='__main__': unittest.main()
