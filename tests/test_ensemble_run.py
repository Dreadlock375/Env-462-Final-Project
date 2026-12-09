"""Offline tests for the production orchestrator (no OGGM/CWatM runtime)."""
import csv
import datetime as dt
import io
import json
from pathlib import Path
import tempfile
import unittest
from types import SimpleNamespace
from unittest.mock import patch, MagicMock
import zipfile
from karakoram import ensemble_run as er


def tables():
    byyear={y:[] for y in range(2020,2101)}; day=dt.date(2020,1,1)
    daily=[]
    for i in range(er.DAYS):
        d=day+dt.timedelta(days=i); s=str(d); byyear[d.year].append(s); daily.append(dict(date=s,end_of_day_m3s=2.,daily_mean_m3s=1.))
    annual=[dict(year=y,mean_discharge_m3s=1.,peak_end_m3s=2.,peak_end_date=ds[0],peak_daily_mean_m3s=1.,peak_daily_mean_date=ds[0],precipitation_m3=100.,glacier_melt_m3=10.,glacier_rain_m3=1.,snow_storage_end_m3=1.,minimum_august_snow_storage_m3=1.,catchment_residual_pct=.0) for y,ds in byyear.items()]
    geom=[dict(year=y,basin_area_m2=10.,transient_ice_volume_m3=2.,fixed_inventory_proxy_volume_m3=3.,fixed_domain_stock_equivalent_volume_m3=4.,combined_dynamic_and_proxy_stock_m3=9.) for y in range(2020,2102)]
    boundaries=[dict(year=b[0],previous_dynamic_m3=2.,next_dynamic_m3=2.,dynamic_reclassification_m3=0.,previous_fixed_domain_m3=4.,next_fixed_domain_m3=4.) for b in er.BLOCKS[1:]]
    return dict(zip(er.FILES,(daily,annual,geom,boundaries)))


def encode(rows):
    f=io.StringIO(newline=''); w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows); return f.getvalue().encode()


def make_archive(path,model,scenario,impl):
    import hashlib
    def h(b): return hashlib.sha256(b).hexdigest()
    def obj(x): return json.dumps(x).encode()
    content={n:encode(rows) for n,rows in tables().items()}; out={n:h(b) for n,b in content.items()}; blocks=[]
    for period in er.BLOCKS:
        kind='pilot' if (model,scenario)==er.PREFIX and period==er.BLOCKS[0] else 'block'
        key=f'{period[0]}_{period[1]}/'; n=(dt.date(period[1]+1,1,1)-dt.date(period[0],1,1)).days
        payloads={x:b'test\n' for x in ('annual_geometry.csv','glaciers.csv','budget_daily.csv','transitions.csv')}
        receipts={'report.json':obj(dict(status='BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL' if kind=='pilot' else 'ENSEMBLE_COUPLED_BLOCK_COMPLETE_PROVISIONAL',days=n)), 'maps_report.json':obj(dict(outputs={x:h(payloads[x]) for x in ('annual_geometry.csv','glaciers.csv')})), 'run_receipt.json':obj(dict(outputs={x:h(payloads[x]) for x in ('budget_daily.csv','transitions.csv')}))}
        content.update({key+x:b for x,b in {**payloads,**receipts}.items()}); blocks.append(dict(kind=kind,period=period,report=h(receipts['report.json']),maps=h(receipts['maps_report.json']),run_receipt=h(receipts['run_receipt.json'])))
    r=dict(status=er.MEMBER_STATUS,model=model,scenario=scenario,through=2100,days=er.DAYS,implementation=impl,blocks=blocks,outputs=out,balance=dict(days=er.DAYS,catchment_residual_pct_input=0.,daily_abs_residual_pct_input=0.))
    content['report.json']=obj(r)
    with zipfile.ZipFile(path,'w',compression=zipfile.ZIP_DEFLATED) as z:
        for n,b in content.items(): z.writestr(n,b)
    return content


class EnsembleRunTests(unittest.TestCase):
    def test_default_and_filtered_cartesian_selection(self):
        self.assertEqual(len(er.ALL),15); self.assertEqual(len(set(er.ALL)),15); self.assertEqual(er.ALL[0],er.PREFIX)
        self.assertEqual(len(er.select(['all'],['ssp585'])),5)
        self.assertEqual(len(er.select(['MRI-ESM2-0'],['all'])),3)
        self.assertEqual(len(er.select(['MRI-ESM2-0','GFDL-ESM4'],['ssp126','ssp370'])),4)
        self.assertEqual(er.select(['MRI-ESM2-0'],['ssp126']),[('MRI-ESM2-0','ssp126')])

    def test_invalid_selection(self):
        for a,b in [(['all','GFDL-ESM4'],['all']),(['no'],['all']),(['all'],['ssp245']),([],['all'])]:
            with self.assertRaises(RuntimeError): er.select(a,b)

    def test_tables_validate_and_reject_date_stock_peak_errors(self):
        t=tables(); self.assertEqual(er.validate_tables(t.__getitem__)['days'],29585)
        original=t['daily_discharge.csv'][0]['date']; t['daily_discharge.csv'][0]['date']='2020-01-02'
        with self.assertRaisesRegex(RuntimeError,'daily date'): er.validate_tables(t.__getitem__)
        t['daily_discharge.csv'][0]['date']=original; t['annual_geometry.csv'][0]['combined_dynamic_and_proxy_stock_m3']=100
        with self.assertRaisesRegex(RuntimeError,'stock differs'): er.validate_tables(t.__getitem__)
        t['annual_geometry.csv'][0]['combined_dynamic_and_proxy_stock_m3']=9; t['annual_hydrology.csv'][0]['peak_end_date']='2021-01-01'
        with self.assertRaisesRegex(RuntimeError,'peak date'): er.validate_tables(t.__getitem__)

    def test_archive_hashes_and_nonpilot(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'a.zip'; files=make_archive(p,'MRI-ESM2-0','ssp126','x')
            self.assertEqual(er.audit_archive(p,'MRI-ESM2-0','ssp126','x')['archive_files'],61)
            with self.assertRaisesRegex(RuntimeError,'wrong member'): er.audit_archive(p,'MRI-ESM2-0','ssp585','x')
            with self.assertRaisesRegex(RuntimeError,'implementation'): er.audit_archive(p,'MRI-ESM2-0','ssp126','y')
            files['2031_2040/transitions.csv']=b'changed'
            with zipfile.ZipFile(p,'w') as z:
                for n,b in files.items(): z.writestr(n,b)
            with self.assertRaisesRegex(RuntimeError,'checksum differs'): er.audit_archive(p,'MRI-ESM2-0','ssp126','x')

    def test_global_index_includes_unselected_completed_member(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); dest=root/'out'; a=er.PREFIX; b=('MRI-ESM2-0','ssp126'); records={}
            with patch.object(er,'ROOT',root),patch.object(er,'OUT',dest):
                for pair in (a,b):
                    _,folder=er.paths(*pair); folder=folder/'projection'; folder.mkdir(parents=True)
                    for n,rows in tables().items(): (folder/n).write_bytes(encode(rows))
                    er.atomic_json(folder/'report.json',dict(outputs={n:er.sha(folder/n) for n in er.FILES}))
                    records[pair]=dict(model=pair[0],scenario=pair[1],report=str((folder/'report.json').relative_to(root)),report_sha256=er.sha(folder/'report.json'),archive='archive.zip',archive_sha256='hash')
                report=er.publish_index(records,{},[b],{})
                self.assertEqual(report['completed'],2); self.assertEqual(report['row_counts']['daily_discharge.csv'],2*29585)
                with (dest/'member_status.csv').open() as f: rows=list(csv.DictReader(f))
                self.assertEqual(len(rows),15); self.assertEqual(rows[0]['status'],'COMPLETE'); self.assertEqual(rows[0]['selected'],'False')
                with zipfile.ZipFile(root/'archives/5min_ensemble_production_review.zip') as z: self.assertIsNone(z.testzip())
                report=er.publish_index(records,{('MRI-ESM2-0','ssp585'):dict(status='BLOCKED',error='test')},er.ALL,{})
                self.assertEqual(report['status'],'ENSEMBLE_PRODUCTION_INCOMPLETE')

    def test_orchestration_reuse_resume_and_independent_failure(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); source=root/'source.py'; source.write_text('test'); aq=root/'acquisition'; aq.mkdir(); er.atomic_json(aq/'report.json',dict(status='ENSEMBLE_RAW_CLIMATE_COMPLETE',authenticated=145,requested=145,failure=None,failures=[]))
            ep=SimpleNamespace(__file__=str(source),acq=SimpleNamespace(__file__=str(source),MODELS=dict.fromkeys(er.MODELS),SCENARIOS=er.SCENARIOS,OUT=aq),ef=SimpleNamespace(__file__=str(source),BLOCKS=er.BLOCKS),fp=SimpleNamespace(references=lambda:None),tr=SimpleNamespace(local_audit=lambda:None))
            a=er.PREFIX; b=('MRI-ESM2-0','ssp126'); c=('MRI-ESM2-0','ssp585'); seen=[]; snapshots=[]
            def run(model,scenario,through,jobs):
                seen.append((model,scenario)); self.assertEqual(through,2100); self.assertEqual(jobs,'3')
                if (model,scenario)==b: raise RuntimeError('member failure')
            ep.run=run
            def audit(ep,model,scenario,*args): return dict(model=model,scenario=scenario)
            def index(records,states,selected,hashes): snapshots.append((dict(records),dict(states))); return dict(failed=[])
            with patch.object(er,'ROOT',root),patch.object(er,'OUT',root/'out'),patch.object(er,'local_member',side_effect=audit),patch.object(er,'storage'),patch.object(er,'publish_index',side_effect=index):
                for pair in (a,b):
                    _,folder=er.paths(*pair); folder=folder/'projection'; folder.mkdir(parents=True)
                    er.atomic_json(folder/'report.json',dict(status=er.MEMBER_STATUS if pair==a else 'ENSEMBLE_MEMBER_PROJECTION_CHECKPOINT_PROVISIONAL'))
                    if pair==b: er.atomic_json(folder/'failure.json',dict(error='prior interrupted'))
                with self.assertRaisesRegex(RuntimeError,'selection incomplete'): er.execute(ep,[a,b,c],jobs='3')
                self.assertEqual(seen,[b,c]); self.assertIn(a,snapshots[-1][0]); self.assertIn(c,snapshots[-1][0]); self.assertEqual(snapshots[-1][1][b]['status'],'BLOCKED')
                seen.clear(); er.execute(ep,[c],jobs='3'); self.assertEqual(seen,[c]); self.assertIn(a,snapshots[-1][0])

    def test_active_compact_budget_prevents_unbudgeted_production(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d)
            with patch.object(er,'ROOT',root),patch.object(er,'OUT',root/'out'):
                er.atomic_json(er.OUT/'compact_budget.json',dict(limit_bytes=50*10**9))
                with self.assertRaisesRegex(RuntimeError,'Compact budget active; rerun with --compact'):
                    er.execute(None,[er.PREFIX])

    def test_plan_only_does_not_import_models(self):
        with patch('sys.argv',['ensemble-run','--model','all','--scenario','ssp585','--plan']),patch('builtins.print') as output:
            er.main(); self.assertEqual(output.call_count,6)

    def test_storage_does_not_delete_or_move_existing(self):
        with tempfile.TemporaryDirectory() as d:
            root=Path(d); base=root/'data/processed/5min/future/ensemble/gfdl-esm4/ssp370'; base.mkdir(parents=True); marker=base/'keep'; marker.write_text('preserve')
            with patch.object(er,'ROOT',root),patch.object(er.shutil,'disk_usage',return_value=SimpleNamespace(free=100*1024**3)):
                er.storage(*er.PREFIX); self.assertEqual(marker.read_text(),'preserve')
                with self.assertRaisesRegex(RuntimeError,'outside the project'): er.storage(*er.PREFIX,root)

if __name__=='__main__': unittest.main()
