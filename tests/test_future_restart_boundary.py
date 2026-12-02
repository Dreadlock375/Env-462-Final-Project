"""Regression checks for the corrected dynamic restart boundary."""
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace
import numpy as np
from karakoram import future_restart as r


class BoundaryTests(unittest.TestCase):
    def setUp(self):
        self.temp=tempfile.TemporaryDirectory(); self.addCleanup(self.temp.cleanup)
        self.path=Path(self.temp.name)/'state.npz'
        self.original=np.array([.1,.2]); self.previous=np.array([.3,.15])
        self.saved={k:np.array([.02,.03]) for k in r.FIELDS}
        self.saved['fracGlacierCover']=self.previous.copy()
        self.saved['runoff_conc']=np.array([[.001,.002],[.003,.004]])
        np.savez(self.path,**self.saved)
        self.var=SimpleNamespace(**{k:v.copy() for k,v in self.saved.items()})
        self.var.fracGlacierCover=self.original.copy()
        self.var.cellArea=np.array([100.,200.]); self.var.areaGlacier=self.original*self.var.cellArea
        self.var.fracVegCover=np.array([[.3,.4],[.7,.6]])
        self.var.gridcell_storage=np.array([.004,.006])

    def test_boundary(self):
        mix=self.var.fracVegCover.copy()
        info=r.restore_boundary(self.var,self.path,self.original,self.previous)
        for k in r.FIELDS: np.testing.assert_array_equal(getattr(self.var,k),self.saved[k])
        np.testing.assert_array_equal(self.var.fracVegCover,mix)
        np.testing.assert_array_equal(self.var.areaGlacier,self.previous*self.var.cellArea)
        self.assertAlmostEqual(info['concentration_correction_m3'],.016*70+.024*170)

    def test_native_primitive_mismatch_rejected_before_mutation(self):
        self.var.w3[0]+=.001
        with self.assertRaisesRegex(RuntimeError,'Native boundary state differs: w3'):
            r.restore_boundary(self.var,self.path,self.original,self.previous)
        np.testing.assert_array_equal(self.var.fracGlacierCover,self.original)
        np.testing.assert_array_equal(self.var.gridcell_storage,[.004,.006])

    def test_wrong_original_map_rejected(self):
        self.var.fracGlacierCover=self.previous.copy()
        with self.assertRaisesRegex(RuntimeError,'original land-cover normalization'):
            r.restore_boundary(self.var,self.path,self.original,self.previous)

    def test_wrong_previous_cover_rejected(self):
        with self.assertRaisesRegex(RuntimeError,'snapshot cover differs'):
            r.restore_boundary(self.var,self.path,self.original,np.array([.4,.15]))

    def test_nonfinite_snapshot_rejected(self):
        self.saved['gridcell_storage'][0]=np.nan; np.savez(self.path,**self.saved)
        with self.assertRaisesRegex(RuntimeError,'Invalid native restart field gridcell_storage'):
            r.restore_boundary(self.var,self.path,self.original,self.previous)
