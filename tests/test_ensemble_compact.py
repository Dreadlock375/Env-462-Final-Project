import csv
import hashlib
import io
import json
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch
import zipfile
import numpy as np
from karakoram import ensemble_compact as c, ensemble_run as er

class CompactTests(unittest.TestCase):
    def test_budget_is_persistent_and_decimal(self):
        with tempfile.TemporaryDirectory() as d, patch.object(er,'ROOT',Path(d)),patch.object(er,'OUT',Path(d)/'out'),patch.object(c.shutil,'disk_usage',return_value=SimpleNamespace(free=87*c.GB)) as disk:
            r=c.budget(50*c.GB); self.assertEqual(c.remaining(r),50*c.GB)
            disk.return_value.free=43*c.GB; self.assertEqual(c.remaining(r),6*c.GB); c.guard(r)
            disk.return_value.free=42*c.GB
            with self.assertRaisesRegex(RuntimeError,'guard reached'): c.guard(r)
            self.assertEqual(c.budget(50*c.GB),r)
            with self.assertRaisesRegex(RuntimeError,'differs'): c.budget(60*c.GB)

    def test_member_archive_and_idempotent_prune(self):
        pair=('MRI-ESM2-0','ssp126')
        with tempfile.TemporaryDirectory() as d, patch.object(er,'ROOT',Path(d)),patch.object(er,'OUT',Path(d)/'out'),patch.object(c,'GLACIERS',1),patch.object(c,'guard'):
            root=Path(d); (root/'archives').mkdir(); base,res,marker,archive=c.paths(pair); base.mkdir(parents=True); out=res/'projection'; out.mkdir(parents=True)
            key='2020_2030'; folder=out/key; gid='RGI60-14.00001'; case=folder/'individual'/gid; case.mkdir(parents=True)
            a=np.linspace(10,5,12); v=np.linspace(30,20,12); mo=np.ones((11,12,3)); np.savez_compressed(case/'series.npz',area=a,volume=v,monthly=mo,daily=np.zeros((1,3))); (case/'model_geometry.nc').write_bytes(b'geometry')
            er.atomic_json(case/'report.json',dict(rgi_id=gid,status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',kind='dynamic',end_area_m2=float(a[-1]),end_volume_m3=float(v[-1]),outputs={n:er.sha(case/n) for n in ('series.npz','model_geometry.nc')}))
            inv=folder/'inventory.csv'; inv.write_text('rgi_id,kind,report_sha256\n'+gid+',dynamic,'+er.sha(case/'report.json')+'\n')
            block=dict(kind='block',period=[2020,2030],folder=c.ROOT_relative(folder),inventory=er.sha(inv)); fr={}
            for kind in ('native','fine'):
                q=base/key/kind; q.mkdir(parents=True); (q/'climate.nc').write_bytes(b'forcing'); er.atomic_json(q/'report.json',dict(files={'pr':'climate.nc'},outputs={'climate.nc':er.sha(q/'climate.nc')})); fr[kind+'_sha256']=er.sha(q/'report.json')
            maps=folder/'maps'; maps.mkdir(); (maps/'melt.nc').write_bytes(b'flux'); er.atomic_json(maps/'report.json',dict(outputs={'melt.nc':er.sha(maps/'melt.nc')})); block['maps']=er.sha(maps/'report.json')
            er.atomic_json(out/'report.json',dict(blocks=[block])); er.atomic_json(res/'forcing_report.json',dict(blocks=[fr])); record=dict(local_audit='all_individual_checkpoints',report_sha256=er.sha(out/'report.json'),forcing_sha256=er.sha(res/'forcing_report.json'),archive_sha256='test')
            rec=c.make_archive(None,pair,record,{}); self.assertTrue(marker.exists()); self.assertTrue(case.exists()); self.assertEqual(er.sha(archive),rec['archive_sha256']); c.verify_archive(archive,rec['manifest'])
            with zipfile.ZipFile(archive) as z, np.load(io.BytesIO(z.read(key+'/annual_glaciers.npz')),allow_pickle=False) as x:
                np.testing.assert_array_equal(x['area_m2'][0],a); np.testing.assert_array_equal(x['volume_m3'][0],v); np.testing.assert_array_equal(x['annual_flux_m3'][0],mo.sum(axis=1))
            # Modified payload and unrecognized file must not be removed.
            f=case/'unexpected'; f.write_text('keep')
            with self.assertRaisesRegex(RuntimeError,'Unknown/changed'): c.finish_prune(pair,rec,archive)
            self.assertEqual(f.read_text(),'keep'); f.unlink(); c.finish_prune(pair,rec,archive); c.finish_prune(pair,rec,archive)
            self.assertFalse(case.exists()); self.assertFalse((maps/'melt.nc').exists()); self.assertTrue((maps/'report.json').exists()); self.assertTrue(inv.exists()); self.assertTrue(archive.exists())
            with zipfile.ZipFile(archive,'a') as z: z.writestr('unexpected','test')
            with self.assertRaisesRegex(RuntimeError,'entries differ'): c.verify_archive(archive,rec['manifest'])

    def test_frozen_member_and_symlink_protection(self):
        with tempfile.TemporaryDirectory() as d,patch.object(er,'ROOT',Path(d)):
            with self.assertRaisesRegex(RuntimeError,'Frozen pilot'): c.make_archive(None,er.PREFIX,{}, {})
            root=Path(d); (root/'actual').mkdir(); (root/'link').symlink_to(root/'actual',target_is_directory=True)
            with self.assertRaisesRegex(RuntimeError,'symlinks'): c.safe(root/'link'/'file',root)

if __name__=='__main__': unittest.main()
