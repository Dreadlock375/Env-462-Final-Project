"""Independent input-audit checks without local climate/spatial datasets."""
import importlib.util
from pathlib import Path
import tempfile
import unittest
import numpy as np
from karakoram import input_audit as a, fine_historical as fine


class InputAuditTests(unittest.TestCase):
    def test_aligned_conservation_partial_mask(self):
        slat=[1.5,.5]; slon=[.5,1.5]
        lat=[1.75,1.25,.75,.25];lon=[.25,.75,1.25,1.75]
        y=np.array([0,0,2,3]);x=np.array([0,3,1,2])
        wy,wx,sa,ta=a.geometry(slat,slon,lat,lon,y,x)
        pr=np.array([[1.,2.],[3.,8.]])
        mapped=wy@pr@wx.T
        np.testing.assert_allclose(mapped[y,x],[1,2,3,8])
        self.assertAlmostEqual(float((pr*sa).sum()/1e9),float((mapped[y,x]*ta[y,x]).sum()/1e9),places=10)

    def test_misaligned_independent_vs_producer(self):
        slat=np.arange(35.5,33.99,-.25); slon=np.arange(74,75.51,.25)
        lat=np.arange(35.35,34.19,-1/12);lon=np.arange(74.11,75.34,1/12)
        y=np.array([0,2,5,8]);x=np.array([1,3,6,9])
        wy,wx,sa,ta=a.geometry(slat,slon,lat,lon,y,x)
        np.testing.assert_allclose(wy,fine.overlap_weights(slat,lat,True),atol=1e-11)
        np.testing.assert_allclose(wx,fine.overlap_weights(slon,lon),atol=1e-11)
        pr=np.arange(len(slat)*len(slon),dtype=float).reshape(len(slat),len(slon))
        self.assertAlmostEqual(float((pr*sa).sum()/1e9),float(((wy@pr@wx.T)[y,x]*ta[y,x]).sum()/1e9),places=9)

    def test_incomplete_source_coverage(self):
        with self.assertRaisesRegex(RuntimeError,'Incomplete native grid coverage'):
            a.intersections([0.,1.],[0.,1.,2.])

    def test_coordinate_matching_and_masked_statistics(self):
        np.testing.assert_array_equal(a.match_indices([3.,2.,1.],[1.,3.]),[2,0])
        with self.assertRaisesRegex(RuntimeError,'do not match'):
            a.match_indices([1.,2.],[1.1])
        s=a.stats(np.ma.array([1.,100.,3.],mask=[False,True,False]),[1.,3.,2.])
        self.assertEqual(s['missing_cells'],1)
        self.assertAlmostEqual(s['valid_area_fraction'],.5)
        self.assertAlmostEqual(s['area_weighted_mean'],7/3)
        self.assertIsNone(a.stats(np.ma.masked_all(2),[1.,1.])['median'])

    @unittest.skipUnless(importlib.util.find_spec('netCDF4'),'netCDF4 unavailable')
    def test_static_netcdf_reordered_dimensions_and_mask(self):
        from netCDF4 import Dataset
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'map.nc'
            with Dataset(p,'w') as ds:
                for name,values in [('latitude',[3.,2.,1.]),('longitude',[1.,2.,3.]),('level',[5.,10.])]:
                    ds.createDimension(name,len(values));ds.createVariable(name,'f8',(name,))[:]=values
                v=ds.createVariable('map','f4',('longitude','level','latitude'),fill_value=-9999.)
                data=np.arange(18,dtype=float).reshape(3,2,3);data[0,0,2]=-9999.;v[:]=data
            [(name,raw,meta)]=a.map_fields(p,[1.,3.],[3.,1.])
            self.assertEqual(name,'map');self.assertEqual(raw.shape,(2,2,2));self.assertEqual(meta['dimensions'],['level'])
            self.assertEqual(raw[0,0,0],data[2,0,2]);self.assertTrue(raw.mask[0,0,1])


if __name__=='__main__': unittest.main()
