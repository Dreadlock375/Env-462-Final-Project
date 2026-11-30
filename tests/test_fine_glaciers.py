import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch
from karakoram import fine_glaciers as f, glaciers, setup_inputs

class FineProductionTests(unittest.TestCase):
    def test_physical_identity_not_grid_membership(self):
        job=dict(rgi_id='RGI60-14.00001',rgi_region='14',rgi_area_km2='1.0',rgi_centre_lat='35',rgi_centre_lon='76',release_grid_row='1',polygon_overlap_besham_km2='0.5')
        self.assertTrue(f.same_glacier(job,dict(job,release_grid_row='99',polygon_overlap_besham_km2='0.9')))
        self.assertFalse(f.same_glacier(job,dict(job,rgi_area_km2='2.0')))

    def test_scoped_output_restored_even_on_failure(self):
        original=glaciers.OUT
        with self.assertRaises(ValueError):
            with f.fine_output():
                self.assertEqual(glaciers.OUT,f.OUTPUT.relative_to(f.ROOT))
                raise ValueError('fixture')
        self.assertEqual(glaciers.OUT,original)

    def test_cold_plan_without_coarse_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            root=Path(directory); jobs=[{'rgi_id':'RGI60-14.00001'}]
            with patch.object(f,'OUTPUT',root/'fine'),patch.object(f,'GLACIERS',root/'coarse'),patch.object(f,'read_jobs',side_effect=AssertionError('Coarse worklist not needed')):
                self.assertEqual(f.plan(jobs,{}),([],jobs))

    def test_only_pending_archive_groups(self):
        with tempfile.TemporaryDirectory() as directory:
            with patch.object(setup_inputs,'ROOT',Path(directory)):
                a=setup_inputs.glacier_archives(False,[{'rgi_id':'RGI60-14.00001'},{'rgi_id':'RGI60-14.00002'},{'rgi_id':'RGI60-13.52000'}])
                self.assertEqual({p.name for p in a.values()},{'RGI60-14.00.tar','RGI60-13.52.tar'})

    def test_reuse_report_source_hashes(self):
        p={'driver_sha256':'x'}; r={'production_runner_sha256':'x','model_source_sha256':{k:'a'*64 for k in glaciers.INPUTS}}
        with patch.object(glaciers,'verify_existing',return_value=r):
            self.assertEqual(f.verified(Path('unused'),{},p),r)
            r['model_source_sha256'].pop(glaciers.INPUTS[0])
            with self.assertRaisesRegex(RuntimeError,'source hashes'):f.verified(Path('unused'),{},p)

    def test_archive_missing(self):
        import io, tarfile
        gid='RGI60-14.02087'
        with tempfile.TemporaryDirectory() as d:
            outer=Path(d)/'bundle.tar'; raw=io.BytesIO()
            with tarfile.open(fileobj=raw,mode='w:gz') as inner:
                for name in ('mb_calib.json','climate_historical.nc'):
                    m=tarfile.TarInfo(gid+'/'+name); m.size=1
                    inner.addfile(m,io.BytesIO(b'x'))
            data=raw.getvalue()
            with tarfile.open(outer,'w') as bundle:
                m=tarfile.TarInfo(gid[:11]+'/'+gid+'.tar.gz'); m.size=len(data)
                bundle.addfile(m,io.BytesIO(data))
            self.assertEqual(f.archive_missing(outer,gid),['model_flowlines.pkl'])
            with self.assertRaises(RuntimeError): f.archive_missing(outer,'RGI60-14.99999')

    def test_omission_rejects_unknown(self):
        r=dict(phase='production',not_processed_in_selection=0,completed=9999,expected_glaciers=10000,
               coverage_percent=99.99,unrepresented_overlap_km2=.1,
               blocked_entries=[dict(rgi_id='RGI60-14.99999',error_class='RuntimeError',error='Incomplete ERA5 glacier directory',overlap_km2=.1)])
        with self.assertRaisesRegex(RuntimeError,'Unapproved failure'): f.approve_known_omissions(r)

if __name__=='__main__':unittest.main()
