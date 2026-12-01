import unittest
from datetime import date
import numpy as np
from karakoram import snow,terrain,hydrology

class SnowTests(unittest.TestCase):
    def test_only_one_parameter_changes(self):
        base={**snow.BASE,**snow.SNOW_BASE}
        for changes in snow.CASES.values():
            self.assertEqual({k:v for k,v in snow.parameters(changes).items() if v!=base[k]},changes)
        with self.assertRaises(RuntimeError): snow.parameters({'SnowMeltCoef':'0.006','TempMelt':'0.0'})
    def test_settings_preserve_other_fields(self):
        folder=snow.OUT/'test'; end=hydrology.CALIBRATION_END; year=2010
        original=terrain.corrected_settings(folder,end,{**snow.BASE,**snow.SNOW_BASE},year)
        for changes in snow.CASES.values():
            changed=terrain.corrected_settings(folder,end,snow.parameters(changes),year)
            key=next(iter(changes))
            self.assertEqual(hydrology.replace_setting(changed,key,snow.SNOW_BASE[key]),original)
    def test_unchanged_inputs(self):
        r=dict(date='2005-01-01',area_m2=10.,non_glacier_area_m2=8.,glacier_melt=20.,glacier_rain=5.,precipitation=30.,temperature_C=1.)
        snow.check_against_control([r],[r])
        with self.assertRaises(RuntimeError): snow.check_against_control([{**r,'precipitation':31.}],[r])
    def test_monthly_volume_bias(self):
        dates=[date(2006,4,1),date(2006,5,1),date(2006,6,1),date(2006,7,1)]
        self.assertAlmostEqual(snow.monthly_bias(np.array([5.,10.,20.,50.]),np.array([10.,20.,40.,50.]),dates,{4,5,6}),-50.)
    def test_balance_absolute_residual_gate(self):
        row=dict(date='2006-01-01',area_m2=1.,non_glacier_area_m2=1.,precipitation=10000.,glacier_melt=0.,glacier_rain=0.,catchment_residual=0.,outlet_m3=1.,routing_residual=0.,routing_in=1.)
        self.assertEqual(snow.balance_checks([row])['daily_abs_residual_pct_input'],0.)
        with self.assertRaises(RuntimeError): snow.balance_checks([{**row,'catchment_residual':20.},{**row,'catchment_residual':-20.}])
