"""Regression tests for orchestration and retained-source evidence."""
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import numpy as np
from karakoram import rebuild as r, ensemble_diagnostic_collect as collect, ensemble_analysis as analysis
from karakoram.common import sha

class RebuildTests(unittest.TestCase):
    def test_order_and_arguments(self):
        commands=[a for _,_,_,a in r.plan('3',50)]
        self.assertEqual(commands[0],('rebuild-source',))
        self.assertLess(commands.index(('ensemble-acquire','--fetch')),commands.index(('future-initialize','climate')))
        self.assertEqual(commands[-1],('ensemble-run','--compact','--budget-gb','50','--jobs','3','--fail-fast'))
        with self.assertRaises(RuntimeError): r.plan('auto',5)

    def test_completed_production_refuses_rebuild(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); p=root/r.PRODUCTION.relative_to(r.ROOT)/'report.json'; p.parent.mkdir(parents=True); p.write_text(json.dumps({'status':r.COMPLETE}))
            with patch.object(r,'command') as run:
                with self.assertRaises(RuntimeError): r.rebuild(root=root)
                run.assert_not_called()

    def test_matching_source_and_tamper_rejection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); p=root/'production'; p.mkdir(); code=root/'karakoram'; code.mkdir(); hashes={}
            for key,stem in analysis.SOURCE_KEYS.items():
                path=code/(stem+'.py');path.write_text(stem);hashes[key]=sha(path)
            (p/'report.json').write_text(json.dumps({'source_sha256':hashes}))
            with r.source_evidence(p,root) as (folder,label): self.assertEqual(folder,code)
            (code/'ensemble_run.py').write_text('tampered')
            with patch.object(r.subprocess,'check_output',return_value=b'wrong'):
                with self.assertRaises(RuntimeError):
                    with r.source_evidence(p,root): pass

    def test_uncompacted_geometry_and_tampered_series(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); folder=root/'block'; case=folder/'individual/RGI60-13.00001';case.mkdir(parents=True)
            np.savez(case/'series.npz',area=[3.,2.],volume=[10.,8.]); report={'rgi_id':case.name,'kind':'dynamic','status':'ENSEMBLE_GLACIER_BLOCK_COMPLETE','end_area_m2':2.,'end_volume_m3':8.,'outputs':{'series.npz':sha(case/'series.npz')}}
            (case/'report.json').write_text(json.dumps(report)); inv=folder/'inventory.csv';inv.write_text('rgi_id,kind,report_sha256\n'+case.name+',dynamic,'+sha(case/'report.json')+'\n'); block={'folder':'block','inventory':sha(inv),'kind':'block','period':[2020,2020]}
            with np.load(io.BytesIO(collect.annual_from_local(root,block,{case.name}))) as data:
                np.testing.assert_array_equal(data['years'],[2020,2021]);np.testing.assert_array_equal(data['area_m2'],[[3.,2.]])
            (case/'series.npz').write_bytes(b'tampered')
            with self.assertRaises(RuntimeError): collect.annual_from_local(root,block,{case.name})
