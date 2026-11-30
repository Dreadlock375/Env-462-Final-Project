"""Synthetic tests for the isolated 5-minute drainage correction."""
import unittest
import numpy as np
from karakoram.basin import cut_drainage_edge

class Routing5Tests(unittest.TestCase):
    def setUp(self):
        self.ldd=np.array([[2,2,2],[6,6,2],[6,6,5]],dtype=float)
        self.area=np.ones((3,3))
        self.lat=np.array([2.,1.,0.]);self.lon=np.array([0.,1.,2.])

    def test_cut_removes_only_upstream_tributary(self):
        before=self.ldd.copy()
        edited,original,remain=cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(2,2),(1,0),(1,1))
        self.assertEqual(original.sum(),9)
        self.assertEqual(remain.sum(),7)
        self.assertFalse(remain[0,0]);self.assertFalse(remain[1,0])
        self.assertEqual(edited[1,0],5)
        np.testing.assert_array_equal(self.ldd,before)
        self.assertEqual(np.count_nonzero(edited!=before),1)

    def test_wrong_target_rejected(self):
        with self.assertRaisesRegex(RuntimeError,'Unexpected source drainage edge'):
            cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(2,2),(1,0),(1,2))

    def test_outlet_cut_rejected(self):
        with self.assertRaises(RuntimeError):
            cut_drainage_edge(self.ldd,self.area,self.lat,self.lon,(1,0),(1,0),(1,1))

class FineInventoryTests(unittest.TestCase):
    def test_indexed_intersections_match_full_scan(self):
        import geopandas as gpd
        from shapely.geometry import box
        from karakoram.basin import fine_cell_polygons, examine_glaciers, verify_candidate_tables
        lat=np.array([35.,35.-1/12]); lon=np.array([75.,75.+1/12])
        mask=np.array([[True,True],[False,True]])
        cells=fine_cell_polygons(mask,lat,lon)
        self.assertEqual(len(cells),3)
        self.assertAlmostEqual(cells[0][2].area,1/144)
        gdf=gpd.GeoDataFrame({'RGIId':['RGI60-14.00001','RGI60-14.00002'],'Area':[10.,20.]},geometry=[box(74.99,34.99,75.07,35.02),box(74.99,34.90,75.07,35.02)],crs=4326)
        a,b,_=examine_glaciers(gdf,'14',cells)
        c,d,_=examine_glaciers(gdf,'14',cells,indexed=True)
        self.assertEqual((a,b),(c,d))
        screen,_=verify_candidate_tables(c,d,mask)
        self.assertEqual(len(screen),2)

    def test_wrong_spacing_rejected(self):
        from karakoram.basin import fine_cell_polygons
        with self.assertRaisesRegex(RuntimeError,'Unexpected fine spacing'):
            fine_cell_polygons(np.ones((2,2),bool),np.array([35.,34.5]),np.array([75.,75.5]))
