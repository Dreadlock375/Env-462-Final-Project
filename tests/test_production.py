"""Release contract and independent production/cache checks."""
import datetime as dt
import hashlib
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch, MagicMock
import numpy as np
from karakoram import production as p, final_validation as v, refinement as r, hydrology as h
from karakoram.common import sha, atomic_json


class ProductionTests(unittest.TestCase):
    def test_settings_match_validated_candidate(self):
        folder=Path('/test')
        self.assertEqual(p.settings(folder,2010),v.settings(folder,2010))
        self.assertEqual(p.PARAMS,v.PARAMS)
        self.assertEqual(p.REFERENCE['version'],'0.2.5')
        self.assertEqual(len(r.dates_between(r.START,h.LAST)),6939)
        self.assertEqual(len(h.dates_through(h.LAST)),5113)

    def test_series_digest_exact_and_ordered(self):
        a=np.array([1.,2.,3.],dtype='<f8')
        self.assertEqual(p.series_digest(a),hashlib.sha256(a.tobytes()).hexdigest())
        self.assertNotEqual(p.series_digest(a),p.series_digest(a[::-1]))
        with self.assertRaises(RuntimeError): p.series_digest([1.,np.nan])

    def test_authenticated_replay_reuse_and_tamper_detection(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);src=root/'input.nc';src.write_bytes(b'input');replay=root/'replay';replay.mkdir()
            dest=replay/'input.nc';dest.write_bytes(b'replay');outputs={dest.name:sha(dest)}
            atomic_json(replay/'report.json',{'outputs':outputs})
            ref=dict(replay_report_sha256=sha(replay/'report.json'),replay_source_sha256={src.name:sha(src)},replay_output_sha256=outputs)
            with patch.object(p,'REPLAY',replay),patch.object(p,'REFERENCE',ref),patch.object(r,'replay_sources',return_value={src.name:(src,'test',False)}),patch.object(p.fine,'fingerprint',return_value='fixture-implementation'),patch.object(r,'replay_file') as encode:
                self.assertEqual(p.prepare_replay(),ref['replay_report_sha256']);encode.assert_not_called()
                dest.write_bytes(b'changed')
                with self.assertRaisesRegex(RuntimeError,'checksum differs'): p.prepare_replay()
                dest.write_bytes(b'replay');src.write_bytes(b'changed')
                with self.assertRaisesRegex(RuntimeError,'source inputs changed'): p.prepare_replay()

    def test_fresh_replay_requires_no_experimental_reports(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);src=root/'input.nc';src.write_bytes(b'input');replay=root/'replay'
            def encoder(source,dest,var,annual):
                self.assertEqual(r.END,h.LAST);dest.write_bytes(source.read_bytes())
            with patch.object(p,'REPLAY',replay),patch.object(r,'replay_sources',return_value={src.name:(src,'test',False)}),patch.object(p.fine,'fingerprint',return_value='fixture-implementation'),patch.object(r,'replay_file',side_effect=encoder) as encode:
                digest=p.prepare_replay();self.assertEqual(digest,sha(replay/'report.json'))
                self.assertEqual(p.prepare_replay(),digest);self.assertEqual(encode.call_count,1)
                self.assertEqual(r.END,h.CALIBRATION_END)

    def test_runtime_volume_checks_on_small_netcdf(self):
        try: from netCDF4 import Dataset
        except ImportError: self.skipTest('netCDF4 unavailable')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);sources={}; day=dt.date(2001,1,1)
            for v,val in [('pr',.01),('tas',273.15),('melt_on_glacier',3.),('liq_prcp_on_glacier',4.),('on_area',.25)]:
                path=root/(v+'.nc');sources[path.name]=(path,v,v=='on_area')
                with Dataset(path,'w') as ds:
                    for k in ('time','lat','lon'): ds.createDimension(k,1)
                    t=ds.createVariable('time','f8',('time',));t.units='days since 2001-01-01';t[:]=0
                    for k in ('lat','lon'): ds.createVariable(k,'f8',(k,))[:]=1.
                    ds.createVariable(v,'f8',('time','lat','lon'))[:]=val
            grid=dict(y=np.array([0]),x=np.array([0]),ij=np.array([[0,0]]),area=np.array([100.]),lat=np.array([1.]),lon=np.array([1.]))
            rows=[dict(precipitation=.01*75*62.64,temperature_C=0.,glacier_melt=3.,glacier_rain=4.,non_glacier_area_m2=75.)]
            with patch.object(p,'REPLAY',root),patch.object(r,'replay_sources',return_value=sources),patch.object(r,'dates_between',return_value=[day]):
                self.assertLess(max(p.verify_runtime_inputs(rows,grid,2001).values()),1e-9)
                with self.assertRaisesRegex(RuntimeError,'Runtime input differs'): p.verify_runtime_inputs([{**rows[0],'glacier_melt':9.}],grid,2001)
