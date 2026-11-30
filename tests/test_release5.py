"""Small fixtures test the static acquisition gates without network or large maps."""
import tempfile
from pathlib import Path
import zipfile
from unittest import TestCase
from unittest.mock import patch
from types import SimpleNamespace
from karakoram import setup_inputs as s
from karakoram.common import sha

class FineReleaseTests(TestCase):
    def test_fine_inventory_and_runtime_hash(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); p=root/'ldd.nc';p.write_bytes(b'123')
            manifest=dict(files_bytes={'ldd.nc':3},runtime_sha256={'ldd.nc':sha(p)})
            s.verify_static5(root,manifest)
            p.write_bytes(b'456')
            with self.assertRaisesRegex(RuntimeError,'checksum mismatch'):s.verify_static5(root,manifest)
            p.write_bytes(b'123');(root/'extra').write_bytes(b'0')
            with self.assertRaisesRegex(RuntimeError,'inventory mismatch'):s.verify_static5(root,manifest)
    def test_fine_archive_extract_flat_or_nested(self):
        for prefix in ('','cwatm_input_5min/'):
            with self.subTest(prefix=prefix),tempfile.TemporaryDirectory() as tmp:
                root=Path(tmp); z=root/'data.zip'; dest=root/'5min'
                with zipfile.ZipFile(z,'w') as f:f.writestr(prefix+'routing/ldd.nc',b'ldd');f.writestr(prefix+'a.txt',b'abc')
                m=dict(archive_sha256=sha(z),files_bytes={'routing/ldd.nc':3,'a.txt':3},runtime_sha256={'routing/ldd.nc':__import__('hashlib').sha256(b'ldd').hexdigest()})
                with patch.object(s.shutil,'disk_usage',return_value=SimpleNamespace(free=10*2**30)):
                    s.extract_static5(z,dest,m)
                self.assertEqual((dest/'a.txt').read_bytes(),b'abc')
    def test_fine_archive_rejects_unsafe_members(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); z=root/'data.zip'; dest=root/'5min'
            with zipfile.ZipFile(z,'w') as f:f.writestr('routing/ldd.nc',b'ldd');f.writestr('../escape',b'abc')
            m=dict(archive_sha256=sha(z),files_bytes={'routing/ldd.nc':3},runtime_sha256={})
            with patch.object(s.shutil,'disk_usage',return_value=SimpleNamespace(free=10*2**30)):
                with self.assertRaisesRegex(RuntimeError,'Unsafe ZIP member'):s.extract_static5(z,dest,m)
            self.assertFalse(dest.exists());self.assertFalse((root/'escape').exists())
    def test_local_fine_acquisition_no_network(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp); dest=root/'data/cwatm/spatial/5min';dest.mkdir(parents=True);(dest/'x').write_bytes(b'abc')
            (root/'config').mkdir();s.atomic_json(root/'config/spatial_5min_manifest.json',dict(archive_name='cwatm_input_5min.zip',files_bytes={'x':3},runtime_sha256={'x':sha(dest/'x')}))
            with patch.object(s,'ROOT',root),patch.object(s.subprocess,'run') as network:
                s.acquire_static5();network.assert_not_called()
    def test_manifest_covers_reviewed_runtime_maps(self):
        m=s.read_json(s.ROOT/'config/spatial_5min_manifest.json')
        self.assertEqual(len(m['files_bytes']),143);self.assertEqual(len(m['runtime_sha256']),59)
        self.assertTrue(set(m['runtime_sha256'])<=set(m['files_bytes']))
        self.assertRegex(m['archive_sha256'],r'^[0-9a-f]{64}$')
