"""Invariant acquisition tests; no CDS account or network needed."""
import json
import os
from pathlib import Path
import sys
import tempfile
import types
import unittest
from unittest.mock import patch
import numpy as np
from karakoram import acquire_climate as ac

class StaticAcquisition(unittest.TestCase):
    def test_credentials_missing(self):
        with tempfile.TemporaryDirectory() as tmp, patch.dict(os.environ, {'CDSAPI_RC':str(Path(tmp)/'missing')}):
            with self.assertRaisesRegex(SystemExit,'Missing/incomplete CDS credentials'):
                ac.credentials()

    def test_credentials_explicit(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'.cdsapirc'; path.write_text('url: https://example.invalid/api\nkey: test-token\n')
            with patch.dict(os.environ,{'CDSAPI_RC':str(path)}):
                self.assertEqual(ac.credentials()['key'],'test-token')

    def test_download_reuse_and_corruption(self):
        # Mock only remote retrieval; real NetCDF validation, hashing and cache checks.
        try: import xarray as xr
        except ImportError: self.skipTest('xarray unavailable')
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); target=root/'static'/'geo.nc'; calls=[]
            def retrieve(dataset,request,path):
                calls.append(dataset)
                ds=xr.Dataset({'z':(('valid_time','latitude','longitude'),np.full((1,len(ac.LAT),len(ac.LON)),40000.),{'units':'m**2 s**-2'})},coords={'valid_time':[np.datetime64('2005-01-01')],'latitude':ac.LAT,'longitude':ac.LON})
                ds.to_netcdf(path)
            fake=types.SimpleNamespace(Client=lambda **kwargs: types.SimpleNamespace(retrieve=retrieve))
            # Restore only the mocked module. Rolling back all of sys.modules
            # can unload libraries imported by xarray/NetCDF during this test.
            missing = object()
            previous = sys.modules.get('cdsapi', missing)
            sys.modules['cdsapi'] = fake
            try:
                with patch.object(ac,'ROOT',root), patch.object(ac,'STATIC',target), patch.object(ac,'credentials',return_value={'url':'test','key':'test'}):
                    ac.acquire_static(); ac.acquire_static()
                    self.assertEqual(len(calls),1)
                    self.assertEqual(json.loads(target.with_suffix('.request.json').read_text())['sha256'],ac.sha(target))
                    target.write_bytes(b'corrupt')
                    with self.assertRaisesRegex(RuntimeError,'provenance mismatch'):
                        ac.acquire_static()
                    self.assertEqual(len(calls),1)
            finally:
                if previous is missing:
                    sys.modules.pop('cdsapi', None)
                else:
                    sys.modules['cdsapi'] = previous

if __name__=='__main__': unittest.main()
