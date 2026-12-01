import datetime as dt
from pathlib import Path
import tempfile
import unittest
import numpy as np
from karakoram import refinement as r, snow

class RefinementTests(unittest.TestCase):
    def test_replay_calendar(self):
        self.assertEqual(r.replay_source(dt.date(2004,2,29)),dt.date(2008,2,29))
        self.assertEqual(r.replay_source(dt.date(2005,1,1)),dt.date(2005,1,1))
        pre=r.dates_between(r.START,dt.date(2004,12,31))
        self.assertEqual([r.replay_source(d) for d in pre],r.dates_between(dt.date(2005,1,1),dt.date(2008,12,31)))
    def test_settings(self):
        p=r.params('0.005','-0.5','0.725')
        self.assertAlmostEqual(float(p['precipitation_coversion']),62.64)
        text=r.settings(Path('/test'),p,2010,True)
        self.assertIn('StepStart = 01/01/2001',text)
        self.assertIn('SpinUp = 01/01/2006',text)
        for name,(path,_,_) in r.replay_sources().items():
            self.assertIn(str(r.REPLAY/name),text);self.assertNotIn(str(path),text)
        self.assertIn('StepEnd = 31/12/2012',text)
        self.assertEqual(p['TempSnow'],snow.SNOW_BASE['TempSnow'])
    def test_precip_control(self):
        base=[dict(date=str(d),precipitation=70.,temperature_C=3.) for d in r.dates_between(dt.date(2005,1,1),r.END)]
        expected=r.expected_rows(base,r.params('0.005','0','0.750'),True)
        self.assertEqual(expected[0]['date'],'2001-01-01');self.assertAlmostEqual(expected[0]['precipitation'],75.)
        self.assertEqual(expected[0]['temperature_C'],3.)
        self.assertEqual(expected[-1]['date'],'2012-12-31')
    def test_scaled_precipitation_rounding_guard(self):
        ref=dict(date='2005-01-01',area_m2=10.,non_glacier_area_m2=8.,glacier_melt=20.,glacier_rain=5.,precipitation=100000000.,temperature_C=1.)
        r.check_inputs([{**ref,'precipitation':100000010.}],[ref])
        with self.assertRaises(RuntimeError): r.check_inputs([{**ref,'precipitation':101000000.}],[ref])
        with self.assertRaises(RuntimeError): r.check_inputs([{**ref,'glacier_melt':21.}],[ref])
    def test_pareto(self):
        a=dict(nse=.82,kge=.87,bias_pct=-5,april_june_bias_pct=-20,july_august_bias_pct=10,annual_peak_abs_relative_error_pct=10,annual_peak_mean_abs_timing_error_days=10)
        b={**a,'nse':.70};c={**a,'nse':.85,'bias_pct':-15}
        self.assertEqual(r.shortlist({k:{'end_of_day':v} for k,v in [('a',a),('b',b),('c',c)]}),['a','c'])
        self.assertEqual(r.violations(a),0)
    def test_netcdf_replay(self):
        try: from netCDF4 import Dataset
        except ImportError: self.skipTest('netCDF4 unavailable')
        with tempfile.TemporaryDirectory() as folder:
            src=Path(folder)/'source.nc';dest=Path(folder)/'replay.nc'
            with Dataset(src,'w') as ds:
                for key,size in [('time',len(r.DAYS)),('lat',1),('lon',1)]: ds.createDimension(key,size)
                t=ds.createVariable('time','f8',('time',));t.units='days since 2005-01-01';t.calendar='standard';t[:]=np.arange(len(r.DAYS))
                for k in ('lat','lon'): ds.createVariable(k,'f8',(k,))[:]=1.
                ds.createVariable('test','f4',('time','lat','lon'))[:,0,0]=np.arange(len(r.DAYS))
            r.replay_file(src,dest,'test',False)
            with Dataset(dest) as ds:
                self.assertEqual(len(ds['time']),len(r.dates_between(r.START,r.END)))
                self.assertEqual(float(ds['test'][1461,0,0]),0.)
                self.assertEqual(float(ds['test'][-1,0,0]),float(len(r.dates_between(dt.date(2005,1,1),r.END))-1))
