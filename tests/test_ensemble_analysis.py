import unittest
from pathlib import Path
import tempfile
import numpy as np
import pandas as pd
from karakoram.ensemble_analysis import change, events, peak_water, historical, unchanged
from karakoram.common import sha, atomic_json

class EnsembleAnalysisTest(unittest.TestCase):
    def test_change(self):
        self.assertAlmostEqual(change(100,80),-20)
        with self.assertRaises(RuntimeError): change(0,1)
    def test_events(self):
        d=pd.DataFrame({'date':pd.date_range('2020-01-01',periods=9),'daily_mean_m3s':[11,10,10,12,10,10,10,13,10]})
        r=events(d,10)
        self.assertEqual(len(r),2); self.assertEqual(r[0]['span_days'],4)
        self.assertEqual(r[0]['exceedance_days'],2); self.assertEqual(events(d,13),[])
    def test_input_checksum(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); (p/'input.csv').write_text('x\n'); r={'outputs':{'input.csv':sha(p/'input.csv')}}; atomic_json(p/'report.json',r); h=sha(p/'report.json'); unchanged(p,r,h)
            (p/'input.csv').write_text('changed\n')
            with self.assertRaises(RuntimeError): unchanged(p,r,h)
    def test_historical(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'history.csv'; self.assertEqual(historical(p),(None,None))
            d=pd.DataFrame({'date':pd.date_range('2006-01-01','2019-12-31'),'observed_m3s':1.,'transient_daily_mean_m3s':2.,'transient_end_of_day_m3s':3.}); d.to_csv(p,index=False)
            h,digest=historical(p); self.assertEqual(len(h),5113); self.assertEqual(digest,sha(p))
            d.iloc[:-1].to_csv(p,index=False)
            with self.assertRaises(RuntimeError): historical(p)
    def test_peak_water(self):
        years=np.arange(2020,2101)
        y,p,edge=peak_water(years,10000-(years-2060)**2)
        self.assertEqual(y,2060); self.assertFalse(edge)
        y,p,edge=peak_water(years,years)
        self.assertEqual(y,2095); self.assertTrue(edge)

if __name__=='__main__': unittest.main()
