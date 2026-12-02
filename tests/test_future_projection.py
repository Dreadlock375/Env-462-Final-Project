import unittest
import numpy as np
from karakoram import future_projection as p
from karakoram import terrain

class FutureProjectionTests(unittest.TestCase):
    def monthly(self,q):
        return np.array([[q[[d.year==y and d.month==m for d in p.DAYS]].sum(axis=0) for m in range(1,13)] for y in range(2020,2031)])

    def test_finite_ice(self):
        q=np.zeros((p.N,3)); q[:,0]=2; q[:,2]=1
        v,minimum=p.finite_stock(q,10000,900)
        self.assertAlmostEqual(v[-1],(9000-p.N)/.9)
        self.assertEqual(minimum,9000-p.N)
        self.assertLess(p.check_flux(q,self.monthly(q),np.full(12,1000.),v,'fixed_finite_proxy',900),1e-6)
        with self.assertRaises(RuntimeError): p.finite_stock(q,100,900)

    def test_no_regrowth(self):
        q=np.zeros((p.N,3)); a=np.zeros(12); v=a.copy()
        self.assertEqual(p.check_flux(q,self.monthly(q),a,v,'extinct_no_regrowth',900),0)
        a[-1]=1; v[-1]=1
        with self.assertRaises(RuntimeError): p.check_flux(q,self.monthly(q),a,v,'dynamic',900)

    def test_zero_area_flux_rejected(self):
        q=np.zeros((p.N,3)); q[0,1]=1; a=np.zeros(12)
        with self.assertRaises(RuntimeError): p.check_flux(q,self.monthly(q),a,a,'extinct_no_regrowth',900)

    def test_humidity(self):
        t=np.array([270.,280.]); pressure=np.array([70000.,80000.]); q=np.array([.02,.001],dtype='f4').astype(float)
        z=p.cap_humidity(q,t,pressure)
        self.assertLess(z[0],q[0]); self.assertEqual(z[1],q[1]); self.assertTrue((pressure*z/(.622+.378*z)<=terrain.saturation(t)).all())
        np.testing.assert_array_equal(p.cap_humidity(z,t,pressure),z)

    def test_schedule(self):
        prev=np.array([.2,.3]); cover=np.repeat([[.3,.2]],12,axis=0); cover[2:]=[.4,.1]; cover[-1]=[.5,.05]
        self.assertEqual(p.schedule_for(prev,cover),{'2020-01-01':[.3,.2],'2022-01-01':[.4,.1]})
        self.assertEqual(p.schedule_for(cover[0],cover),{'2022-01-01':[.4,.1]})

    def test_recovery_membership(self):
        self.assertEqual(len(p.EXTINCTION_RECOVERY_IDS),42)
        self.assertEqual(len(p.DOMAIN_RECOVERY_IDS),11)
        self.assertEqual(len(p.RECOVERY_IDS),53)

    def test_extinction_policy_preserves_prefix(self):
        q=np.zeros((p.N,3)); a=np.zeros(12); v=np.zeros(12)
        a[0]=100; v[0]=100; q[0,0]=90
        # Regrowth after two ice-free years, followed by rain and melt.
        a[3:]=100; v[3:]=20; i=next(i for i,d in enumerate(p.DAYS) if d.year==2022)
        q[i,2]=18; q[i+1,1]=2
        mo=self.monthly(q)
        with self.assertRaises(RuntimeError): p.check_flux(q,mo,a,v,'dynamic',900)
        q2,m2,a2,v2,r=p.irreversible_extinction(q,mo,a,v,900)
        self.assertEqual(r['extinction_year'],2021)
        np.testing.assert_array_equal(q2[:366],q[:366]); self.assertEqual(q2[366:].sum(),0)
        self.assertEqual(r['raw_post_extinction_flux_m3'],[0,2,18]); self.assertEqual(v2[-1],0)
        self.assertEqual(a2[-1],0); self.assertEqual(v[-1],20)
        self.assertEqual(p.check_flux(q2,m2,a2,v2,'dynamic_extinction_policy',900),0)

    def test_extinction_does_not_hide_mass_error(self):
        q=np.zeros((p.N,3)); a=np.zeros(12); v=np.zeros(12); a[0]=100; v[0]=100
        with self.assertRaises(RuntimeError): p.irreversible_extinction(q,self.monthly(q),a,v,900)

    def test_domain_fixed_mass_gate(self):
        q=np.zeros((p.N,3)); q[:,2]=1
        v,_=p.finite_stock(q,1000,900)
        self.assertLess(p.check_flux(q,self.monthly(q),np.full(12,100),v,'domain_fixed_2020',900),1e-6)
        with self.assertRaises(RuntimeError): p.check_flux(q,self.monthly(q),np.arange(1,13),v,'domain_fixed_2020',900)

    def test_previous_checkpoint_compatibility(self):
        gid='RGI60-14.99999'; new=dict(gid=gid,source='verified',provenance=dict(implementation='new',fine='same'))
        old=dict(new,provenance=dict(new['provenance'],implementation=p.PREVIOUS_IMPLEMENTATION))
        self.assertTrue(p.compatible_checkpoint(gid,old,new)); self.assertTrue(p.compatible_checkpoint(gid,new,new))
        self.assertFalse(p.compatible_checkpoint(gid,dict(old,source='changed'),new))
        self.assertFalse(p.compatible_checkpoint(gid,dict(old,provenance=dict(old['provenance'],fine='changed')),new))
        self.assertFalse(p.compatible_checkpoint(next(iter(p.RECOVERY_IDS)),old,new))
