import unittest
import numpy as np
from karakoram.transient import allocate, mass_gate

class TransientTests(unittest.TestCase):
    def test_leap_month_conservation(self):
        x, mode=allocate(1000.,np.arange(29),np.ones(29))
        self.assertEqual(mode,'weighted'); self.assertAlmostEqual(x.sum(),1000.); self.assertEqual(x[0],0.)
    def test_fallback_disclosed(self):
        for fallback,mode in [(np.ones(31),'precipitation_fallback'),(np.zeros(31),'uniform_fallback')]:
            x,m=allocate(31.,np.zeros(31),fallback); self.assertEqual(m,mode); np.testing.assert_allclose(x,1.)
    def test_zero_and_negative(self):
        x,m=allocate(0.,np.zeros(30),np.zeros(30)); self.assertEqual(m,'zero'); self.assertEqual(x.sum(),0.)
        with self.assertRaises(RuntimeError): allocate(-1.,np.ones(30),np.ones(30))
        with self.assertRaises(RuntimeError): allocate(1.,np.full(30,np.nan),np.ones(30))
    def test_ice_balance(self):
        self.assertEqual(mass_gate(1000.,1900.,100.,99.,900.,-900.),0.)
        with self.assertRaises(RuntimeError): mass_gate(1000.,1800.,100.,99.,900.,-900.)
        with self.assertRaises(RuntimeError): mass_gate(1000.,1900.,100.,99.,900.,-800.)
