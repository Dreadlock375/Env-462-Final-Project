import tempfile
import unittest
from pathlib import Path
from karakoram.common import atomic_json, sha
from karakoram.ensemble_report import verified, linked

class EnsembleReportTest(unittest.TestCase):
    def test_manifest_and_tamper(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); f=p/'sample.csv'; f.write_text('x\n1\n'); atomic_json(p/'report.json',{'status':'OK','outputs':{f.name:sha(f)}})
            self.assertEqual(verified(p,'OK')['status'],'OK')
            f.write_text('x\n2\n')
            with self.assertRaises(RuntimeError): verified(p,'OK')
    def test_linked_receipts(self):
        a={'production_report_sha256':'p','members':15,'historical_available':True}; d={'production_report_sha256':'p','analysis_report_sha256':'a'}
        linked(a,d,'p','a')
        with self.assertRaises(RuntimeError): linked(a,d,'p','b')
        with self.assertRaises(RuntimeError): linked(a,d,'q','a')
        a['historical_available']=False
        with self.assertRaises(RuntimeError): linked(a,d,'p','a')
    def test_manifest_path_escape(self):
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp); child=p/'input'; child.mkdir(); f=p/'external'; f.write_text('private'); atomic_json(child/'report.json',{'status':'OK','outputs':{'../external':sha(f)}})
            with self.assertRaises(RuntimeError): verified(child,'OK')
