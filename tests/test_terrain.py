import unittest
import numpy as np
from pathlib import Path
from karakoram import terrain as t

class TerrainTests(unittest.TestCase):
    def test_zero_height_identity(self):
        a,rh=t.adjust(270.,265.,275.,65000.,.002,0.)
        for key,value in [('tas',270.),('tasmin',265.),('tasmax',275.),('ps',65000.),('huss',.002)]:
            self.assertAlmostEqual(float(a[key]),value)

    def test_direction_and_relative_humidity(self):
        a,rh=t.adjust(275.,270.,280.,65000.,.003,np.array([-1000.,1000.]))
        np.testing.assert_allclose(a['tas'],[281.5,268.5]); self.assertGreater(a['ps'][0],65000); self.assertLess(a['ps'][1],65000)
        ee=a['ps']*a['huss']/(.622+.378*a['huss'])
        np.testing.assert_allclose(ee/t.saturation(a['tas']),rh)
        np.testing.assert_allclose(a['tasmax']-a['tasmin'],10.)

    def test_invalid(self):
        with self.assertRaises(RuntimeError): t.adjust(275.,270.,280.,65000.,-0.001,0.)

    def test_settings_only_five_fields_changed(self):
        from datetime import date
        folder=t.OUT/'test'; year=2010; params=t.diag.CASES['D3_5min_p60'][1]
        original=t.fine.settings(folder,date(2006,1,7),params,year)
        new=t.corrected_settings(folder,date(2006,1,7),params,year)
        for v in t.FIELDS:
            self.assertNotIn(str(t.path(t.fine.METEO,v)),new)
            self.assertIn(str(t.path(t.FORCING,v)),new)
            new=new.replace(str(t.path(t.FORCING,v)),str(t.path(t.fine.METEO,v)))
        self.assertEqual(original,new)
