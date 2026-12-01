"""Conservation-ledger tests independent of the full CWatM runtime."""
from datetime import date, datetime
from types import SimpleNamespace
import unittest
import numpy as np
from karakoram import diagnostics as d

class DiagnosticsTests(unittest.TestCase):
    def fixture(self):
        # Two 100 m2 cells; the second is 50% glacier. Land weights = 100,50.
        v=SimpleNamespace(cellArea=np.array([100.,100.]),fracGlacierCover=np.array([0.,.5]))
        for name in set(d.LAND_FLUX.values())|set(d.LAND_STORE.values()): setattr(v,name,np.zeros(2))
        v.Precipitation=np.array([.1,.1]);v.Rain=v.Precipitation.copy()
        v.totalET=np.array([.02,.02]);v.sum_directRunoff=np.array([.04,.04]);v.baseflow=np.array([.01,.01]);v.sum_interflow=np.array([.01,.01]);v.runoff=np.array([.05,.05])
        v.GlacierMelt=np.array([0.,2.]);v.GlacierRain=np.array([0.,1.]);v.runoff_m3=np.array([5.,5.5]);v.EvapoChannel=np.array([.005,.005]);v.channelStorage=np.array([0.,1.5]);v.lddCompress=np.array([6,5]);v.avgdischarge=np.array([0.,8./d.SEC]);v.discharge=np.array([0.,9./d.SEC]);v.SnowFraction=np.array([0.,.5]);v.Tavg=np.array([2.,4.])
        a,l=d.areas(v);before={k:0. for k in (*d.LAND_STORE,'channel')};after=dict(before,land=3.,concentration=1.5,channel=1.5)
        return v,a,l,before,after
    def test_runtime_calendar_date_normalization(self):
        # cftime datetime is not a subclass of datetime.datetime. A calendar
        # object with the same date fields must still match the project date.
        calendar_day = SimpleNamespace(year=2005, month=1, day=1)
        for value in (date(2005,1,1), datetime(2005,1,1), calendar_day):
            self.assertEqual(d.runtime_day(value,0), date(2005,1,1))
            self.assertEqual(d.runtime_day(value,0).isoformat(), '2005-01-01')
        with self.assertRaisesRegex(RuntimeError,'Unexpected runtime date'):
            d.runtime_day(calendar_day,1)
        with self.assertRaisesRegex(RuntimeError,'Unexpected runtime date'):
            d.runtime_day(calendar_day,len(d.DAYS))
    def test_weighted_water_balance(self):
        v,a,l,b,e=self.fixture();r=d.budget(v,a,l,b,e,date(2005,1,1))
        self.assertAlmostEqual(r['precipitation'],15.);self.assertAlmostEqual(r['glacier_melt'],2.);self.assertAlmostEqual(r['channel_et'],1.);self.assertAlmostEqual(r['outlet_m3'],8.)
        for k in d.RESIDUALS: self.assertAlmostEqual(r[k],0.,msg=k)
        self.assertAlmostEqual(r['snow_cover_fraction'],1/6)
    def test_nonclosure_retained(self):
        v,a,l,b,e=self.fixture();v.avgdischarge[1]=7./d.SEC
        r=d.budget(v,a,l,b,e,date(2005,1,1));self.assertAlmostEqual(r['routing_residual'],1.);self.assertAlmostEqual(r['catchment_residual'],1.)
    def test_aggregation_and_dates(self):
        v,a,l,b,e=self.fixture();r=d.budget(v,a,l,b,e,date(2005,1,1));r2=dict(r,date='2005-01-02',land_storage_start_m3=3.,land_storage_end_m3=6.)
        x=d.aggregate([r,r2],'test');self.assertAlmostEqual(x['precipitation'],30.);self.assertEqual(x['land_storage_end_m3'],6.);self.assertEqual(x['land_storage_start_m3'],0.);self.assertAlmostEqual(x['outlet_mean_m3s'],8./d.SEC)
        self.assertEqual(len(d.validate_rows([r,r2],[date(2005,1,1),date(2005,1,2)])),2)
        with self.assertRaisesRegex(RuntimeError,'date coverage'):d.validate_rows([r,r2],[date(2005,1,2),date(2005,1,3)])
    def test_reject_bad_fields_and_multiple_outlets(self):
        v,a,l,b,e=self.fixture();v.Precipitation=np.array([np.nan,0.])
        with self.assertRaisesRegex(RuntimeError,'Invalid runtime field'):d.budget(v,a,l,b,e,date(2005,1,1))
        v,a,l,b,e=self.fixture();v.lddCompress[:]=5
        with self.assertRaisesRegex(RuntimeError,'single drainage outlet'):d.budget(v,a,l,b,e,date(2005,1,1))
    def test_cases_only_precipitation_changes_on_fine_grid(self):
        _,a=d.CASES['D2_5min_p70'];_,b=d.CASES['D3_5min_p60'];self.assertEqual(set(a),set(b));self.assertEqual([k for k in a if a[k]!=b[k]],['precipitation_coversion'])
