import datetime as dt
from pathlib import Path
import unittest
from unittest.mock import patch
import numpy as np
from karakoram import final_validation as v, refinement as r, hydrology as h

class FinalValidationTests(unittest.TestCase):
    def test_frozen_candidate_settings(self):
        self.assertEqual(v.CANDIDATE,'L_C5_p725')
        self.assertEqual(v.PARAMS,r.params('0.005','-1.0','0.725'))
        text=v.settings(Path('/test'),2010)
        for line in ('StepStart = 01/01/2001','SpinUp = 01/01/2006','StepEnd = 31/12/2019'):
            self.assertIn(line,text)
        for name,(path,_,_) in r.replay_sources().items():
            self.assertIn(str(v.REPLAY/name),text);self.assertNotIn(str(path),text)
        self.assertNotEqual(v.REPLAY,r.REPLAY)
    def test_replay_end_restored_on_failure(self):
        original=r.END
        with self.assertRaises(ValueError):
            with v.full_replay_end():
                self.assertEqual(r.END,h.LAST)
                raise ValueError('test')
        self.assertEqual(r.END,original)
    def test_prefix_checks(self):
        a=[dict(date='2001-01-01',outlet_end_m3s=10.,snow_storage_end_m3=100.)]
        self.assertEqual(v.compare_prefix(a+[dict(date='2001-01-02')],a)['outlet_end_m3s'],0.)
        for key,value in [('outlet_end_m3s',11.),('snow_storage_end_m3',101.),('date','2001-01-02')]:
            with self.assertRaises(RuntimeError): v.compare_prefix([{**a[0],key:value}],a)
        with self.assertRaises(RuntimeError): v.compare_prefix([],a)
    def test_metrics_for_validation_dates(self):
        dates=[dt.date(2013,1,1)+dt.timedelta(days=i) for i in range(365)]
        obs=np.arange(1.,366.)
        m=v.period_metrics(obs,obs,dates)
        self.assertAlmostEqual(m['nse'],1.);self.assertAlmostEqual(m['kge'],1.)
        self.assertEqual(m['annual_peaks'][0]['year'],2013)
        self.assertAlmostEqual(m['april_june_bias_pct'],0.)
    def test_observation_reference_verification(self):
        with patch.object(h,'observations',return_value=np.ones(5113)), patch.object(h,'verify_reference_observations',side_effect=RuntimeError('mismatch')):
            with self.assertRaisesRegex(RuntimeError,'mismatch'): v.observed_series()
