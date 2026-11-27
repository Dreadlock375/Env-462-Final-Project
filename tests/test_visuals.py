"""Small offline checks for plotting calculations and output creation."""
import datetime as dt
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from karakoram import visuals as v

class VisualTests(unittest.TestCase):
    def test_date_series(self):
        rows=[{'date':'2006-01-02','q':'4'},{'date':'2006-01-01','q':'2'}]
        dates,q=v.date_series(rows,['q'])
        self.assertEqual(dates[0],dt.date(2006,1,1))
        np.testing.assert_array_equal(q['q'],[2,4])
        with self.assertRaises(ValueError): v.date_series(rows+rows,['q'])
        with self.assertRaises(ValueError): v.date_series([{'date':'2006-01-01','q':'-1'}],['q'])

    def test_aggregations(self):
        d=np.array([dt.date(2006,1,1),dt.date(2006,1,2),dt.date(2007,2,1)],dtype=object)
        q=np.array([2.,4.,6.]); self.assertEqual(v.monthly(d,q)[0],3)
        self.assertTrue(np.isnan(v.monthly(d,q)[2]))
        self.assertEqual(v.yearly(d,q)[0],[2006,2007])
        np.testing.assert_array_equal(v.yearly(d,q)[1],[4,6])
        np.testing.assert_array_equal(v.yearly(d,q,'sum')[1],[6,6])
        x,y=v.duration(q); np.testing.assert_array_equal(x,[25,50,75]); np.testing.assert_array_equal(y,[6,4,2])

    def test_figures(self):
        with tempfile.TemporaryDirectory(dir=v.ROOT) as folder:
            with patch.object(v,'OUT',Path(folder)):
                f=v.Figures('test',('png','pdf')); fig,ax=v.plt.subplots(); ax.plot([1,2],[2,4]); f.save(fig,'example')
                for ext in ('png','pdf'): self.assertGreater((Path(folder)/'test'/('example.'+ext)).stat().st_size,100)
                self.assertEqual(len(f.files),2)

    def test_grid_geometry(self):
        rows=[dict(row='110',col='505',longitude='72.75',latitude='34.75',cell_area_km2='2530')]
        self.assertEqual(v.grid_geometry(rows),{(110,505):(72.75,34.75,2530.)})

    def test_netcdf_daily(self):
        try:
            from netCDF4 import Dataset
        except ImportError: self.skipTest('netCDF4 unavailable')
        with tempfile.TemporaryDirectory() as folder:
            p=Path(folder)/'forcing.nc'
            with Dataset(p,'w') as nc:
                for k,n in [('time',2),('lat',2),('lon',2)]: nc.createDimension(k,n)
                t=nc.createVariable('time','f8',('time',)); t.units='days since 2005-01-01'; t[:]=[0,1]
                x=nc.createVariable('melt','f4',('time','lat','lon')); x.units='m3 day-1'; x[:]=[[[1,2],[3,4]],[[2,4],[6,8]]]
            d,q=v.grid_daily(p,'melt'); self.assertEqual(d[1],dt.date(2005,1,2)); np.testing.assert_array_equal(q,[10,20])
