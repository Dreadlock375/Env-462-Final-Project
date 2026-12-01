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

    def test_resolution_paths_and_cell_geometry(self):
        fine=v.Figures('basin',('png',),'5min')
        coarse=v.Figures('basin',('png',),'30min')
        self.assertEqual(fine.evaluation,v.ROOT/'results/5min/production')
        self.assertEqual(fine.routing,v.ROOT/'data/processed/5min/routing')
        self.assertEqual(fine.out,v.ROOT/'results/5min/production/figures')
        self.assertEqual(coarse.evaluation,v.HYDROLOGY/'calibrated')
        self.assertNotEqual(fine.out,coarse.out)
        for f in (fine,coarse):
            fig,ax=v.plt.subplots()
            try:
                v.plot_map(f,ax,{(1,2):(73.,35.,70.)})
                vertices=ax.collections[0].get_paths()[0].vertices
                self.assertAlmostEqual(np.ptp(vertices[:,0]),f.spacing)
                self.assertAlmostEqual(np.ptp(vertices[:,1]),f.spacing)
                np.testing.assert_allclose(ax.collections[1].get_offsets()[0],f.outlet)
            finally: v.plt.close(fig)

    def test_fine_annual_climate_weighted(self):
        a=v.annual_climate({'2008-01':dict(days=31,precipitation_mm=20,temperature_mean_C=-10),
                            '2008-02':dict(days=29,precipitation_mm=30,temperature_mean_C=2)})['2008']
        self.assertEqual(a['precipitation_mm'],50)
        self.assertAlmostEqual(a['temperature_mean_C'],(-310+58)/60)

    def test_fine_stage_checksum(self):
        with tempfile.TemporaryDirectory(dir=v.ROOT) as folder:
            p=Path(folder)/'cells.csv'; p.write_text('example')
            report=Path(folder)/'report.json'
            v.atomic_json(report,{'outputs':{p.name:v.sha(p)}})
            f=v.Figures('basin',('png',),'5min')
            self.assertEqual(f.verified_source(p,report),p)
            p.write_text('different')
            with self.assertRaisesRegex(ValueError,'checksum differs'):
                f.verified_source(p,report)

    def test_fine_routing_directions(self):
        import sys
        from types import SimpleNamespace
        from unittest.mock import MagicMock
        a=MagicMock(); a.dimensions=('lat','lon'); a.__getitem__.return_value=np.array([[2,1],[6,5]])
        dataset=MagicMock(); dataset.__enter__.return_value={'ldd':a,'lat':np.array([35.,35.-1/12]),'lon':np.array([73.,73.+1/12])}
        cells={(0,0):(73.,35.,70.),(0,1):(73.+1/12,35.,70.),(1,0):(73.,35.-1/12,70.),(1,1):(73.+1/12,35.-1/12,70.)}
        # Do not roll back unrelated modules imported while the mock is active.
        missing = object()
        previous = sys.modules.get('netCDF4', missing)
        sys.modules['netCDF4'] = SimpleNamespace(Dataset=lambda _:dataset)
        try:
            self.assertEqual(dict(v.fine_routes('dummy.nc',cells)),{(0,0):(1,0),(0,1):(1,0),(1,0):(1,1)})
            a.__getitem__.return_value=np.array([[2,0],[6,5]])
            with self.assertRaisesRegex(ValueError,'Invalid active LDD'):
                list(v.fine_routes('dummy.nc',cells))
        finally:
            if previous is missing:
                sys.modules.pop('netCDF4', None)
            else:
                sys.modules['netCDF4'] = previous

    def test_fine_group_output_does_not_touch_release_manifest(self):
        with tempfile.TemporaryDirectory() as folder, patch.object(v,'ROOT',Path(folder)):
            f=v.Figures('hydrology',('png',),'5min')
            f.out.mkdir(parents=True); legacy=f.out/'figure_manifest.json'; legacy.write_text('legacy')
            fig,ax=v.plt.subplots(); ax.plot([1,2],[2,4]); f.save(fig,'example')
            self.assertEqual(legacy.read_text(),'legacy')
            self.assertEqual(f.files,['results/5min/production/figures/hydrology/example.png'])
            self.assertGreater((Path(folder)/f.files[0]).stat().st_size,100)
