"""Offline orchestration and authenticated indexing of all long-horizon members.

Never changes model equations or existing member receipts. A completed member
is audited read-only; partial members use the existing resume controller.
"""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import io
import json
import math
import os
from pathlib import Path
import shutil
import tempfile
import zipfile
from .common import ROOT, require, sha, read_json, atomic_json

MODELS = ('GFDL-ESM4', 'IPSL-CM6A-LR', 'MPI-ESM1-2-HR', 'MRI-ESM2-0', 'UKESM1-0-LL')
SCENARIOS = ('ssp126', 'ssp370', 'ssp585')
PREFIX = ('GFDL-ESM4', 'ssp370')
BLOCKS = [(2020, 2030)] + [(y, y+9) for y in range(2031, 2100, 10)]
DAYS = (dt.date(2101, 1, 1)-dt.date(2020, 1, 1)).days
MEMBER_STATUS = 'ENSEMBLE_MEMBER_PROJECTION_COMPLETE_PROVISIONAL'
OUT = ROOT/'results/5min/future/ensemble/production'
FILES = ('daily_discharge.csv', 'annual_hydrology.csv', 'annual_geometry.csv', 'boundary_volume_reclassification.csv')
COUNTS = dict(zip(FILES, (DAYS, 81, 82, 7)))
RESERVE = 8 * 1024**3
# Exact preceding projection controller, for the already complete GFDL prefix.
PRE_AREA_FIX = '7771310658fa1b0b736dc8fedf03864f8f18bdbbd141156cdc7624219fdcb7cd'


def select(models, scenarios):
    require(models and scenarios, 'Empty member selection')
    require(set(models)<=set(MODELS)|{'all'} and set(scenarios)<=set(SCENARIOS)|{'all'}, 'Unknown model/scenario')
    require('all' not in models or len(models)==1, 'Do not mix all and specific models')
    require('all' not in scenarios or len(scenarios)==1, 'Do not mix all and specific scenarios')
    m = MODELS if 'all' in models else tuple(x for x in MODELS if x in models)
    s = SCENARIOS if 'all' in scenarios else tuple(x for x in SCENARIOS if x in scenarios)
    pairs = [(x,y) for x in m for y in s]
    if PREFIX in pairs: pairs.remove(PREFIX); pairs.insert(0,PREFIX)
    return pairs


ALL = select(['all'], ['all'])


def paths(model, scenario):
    key=Path(model.lower())/scenario
    return ROOT/'data/processed/5min/future/ensemble'/key, ROOT/'results/5min/future/ensemble'/key


def archive_path(model, scenario):
    return ROOT/'archives'/f'5min_ensemble_projection_{model.lower()}_{scenario}_review.zip'


def stream_hash(stream):
    h=hashlib.sha256()
    for data in iter(lambda:stream.read(1024*1024),b''): h.update(data)
    return h.hexdigest()


def verify_summary(r, model, scenario, implementation):
    require(r['status']==MEMBER_STATUS and (r['model'],r['scenario'])==(model,scenario) and r['through']==2100 and r['days']==DAYS,'Incomplete or wrong member report')
    require(r['implementation']==implementation or ((model,scenario)==PREFIX and r['implementation']==PRE_AREA_FIX),'Member implementation differs; no silent checkpoint migration')
    require([tuple(x['period']) for x in r['blocks']]==BLOCKS,'Member block coverage differs')
    expected=['block']*8
    if (model,scenario)==PREFIX: expected[0]='pilot'
    require([x['kind'] for x in r['blocks']]==expected,'Member initialization kind differs')
    require(set(r['outputs'])==set(FILES),'Incomplete member output manifest')
    bal=r['balance']; require(bal['days']==DAYS and math.isfinite(bal['catchment_residual_pct_input']) and abs(bal['catchment_residual_pct_input'])<.01 and 0<=bal['daily_abs_residual_pct_input']<.05,'Member water balance gate failed')


def validate_tables(open_csv):
    """Read summary tables only, validate calendar, stock ledger and annual Q."""
    daily=list(open_csv(FILES[0])); annual=list(open_csv(FILES[1])); geom=list(open_csv(FILES[2])); reclass=list(open_csv(FILES[3]))
    require([len(x) for x in (daily,annual,geom,reclass)]==list(COUNTS.values()),'Member output row counts differ')
    def number(row,key,nonnegative=True):
        v=float(row[key]); require(math.isfinite(v) and (not nonnegative or v>=0),'Invalid numeric field: '+key); return v
    byyear={y:[] for y in range(2020,2101)}
    for i,row in enumerate(daily):
        day=dt.date(2020,1,1)+dt.timedelta(days=i); require(row['date']==str(day),'Missing/duplicate daily date')
        byyear[day.year].append((number(row,'daily_mean_m3s'),number(row,'end_of_day_m3s'),row['date']))
    require([int(r['year']) for r in annual]==list(byyear),'Annual hydrology calendar differs')
    require([int(r['year']) for r in geom]==list(range(2020,2102)),'Annual geometry calendar differs')
    require([int(r['year']) for r in reclass]==[x[0] for x in BLOCKS[1:]],'Boundary reclassification calendar differs')
    for row in annual:
        samples=byyear[int(row['year'])]; avg=math.fsum(s[0] for s in samples)/len(samples)
        for field,value in [('mean_discharge_m3s',avg),('peak_daily_mean_m3s',max(s[0] for s in samples)),('peak_end_m3s',max(s[1] for s in samples))]:
            require(math.isclose(number(row,field),value,rel_tol=1e-10,abs_tol=1e-7),'Annual discharge summary differs: '+field)
        for field in ('precipitation_m3','glacier_melt_m3','glacier_rain_m3','snow_storage_end_m3','minimum_august_snow_storage_m3'): number(row,field)
        number(row,'catchment_residual_pct',False) # diagnostic; original block/cumulative gates remain authoritative
        for field,col in [('peak_daily_mean_date',0),('peak_end_date',1)]:
            peak=max(s[col] for s in samples)
            require(any(s[2]==row[field] and s[col]==peak for s in samples),'Annual peak date differs: '+field)
    for row in geom:
        number(row,'basin_area_m2'); parts=[number(row,k) for k in ('transient_ice_volume_m3','fixed_inventory_proxy_volume_m3','fixed_domain_stock_equivalent_volume_m3')]
        require(math.isclose(math.fsum(parts),number(row,'combined_dynamic_and_proxy_stock_m3'),rel_tol=1e-12,abs_tol=.05),'Combined ice/proxy stock differs')
    return dict(days=len(daily),annual_hydrology=len(annual),annual_geometry=len(geom),boundary_records=len(reclass))


def audit_archive(path, model, scenario, implementation, expected_report=None):
    """Independently authenticate every archived output against its receipts."""
    with zipfile.ZipFile(path) as z:
        names=z.namelist(); require(len(names)==len(set(names)),'Duplicate archive entries'); seen=set()
        def digest(name):
            with z.open(name) as f: result=stream_hash(f)
            seen.add(name); return result
        def read(name):
            with z.open(name) as f: result=json.load(f)
            seen.add(name); return result
        def match(name,expected): require(digest(name)==expected,'Archived checksum differs: '+name)
        r=read('report.json'); verify_summary(r,model,scenario,implementation)
        report_hash=digest('report.json'); require(expected_report is None or report_hash==expected_report,'Archive/local report differs')
        for name,h in r['outputs'].items(): match(name,h)
        for block in r['blocks']:
            key=f"{block['period'][0]}_{block['period'][1]}/"
            for name,k in [('report.json','report'),('maps_report.json','maps'),('run_receipt.json','run_receipt')]: match(key+name,block[k])
            br=read(key+'report.json'); mr=read(key+'maps_report.json'); rr=read(key+'run_receipt.json')
            require(br['days']==(dt.date(block['period'][1]+1,1,1)-dt.date(block['period'][0],1,1)).days,'Archived block days differ')
            require(br['status']==('BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL' if block['kind']=='pilot' else 'ENSEMBLE_COUPLED_BLOCK_COMPLETE_PROVISIONAL'),'Archived block status differs')
            for name in ('annual_geometry.csv','glaciers.csv'): match(key+name,mr['outputs'][name])
            for name in ('budget_daily.csv','transitions.csv'): match(key+name,rr['outputs'][name])
        require(seen==set(names),'Unexpected or unchecked archive entries')
        def rows(name):
            with z.open(name) as f:
                yield from csv.DictReader(io.TextIOWrapper(f,encoding='utf-8-sig',newline=''))
        counts=validate_tables(rows)
    return dict(report_sha256=report_hash,archive_sha256=sha(path),archive_files=len(names),**counts)


def local_member(ep, model, scenario, refs, deep=False):
    """Use the original controller's immutable receipt checks; never rerun a complete member."""
    _,root=paths(model,scenario); out=root/'projection'; rp=out/'report.json'; before=sha(rp); r=read_json(rp)
    implementation=sha(Path(ep.__file__)); verify_summary(r,model,scenario,implementation)
    require((root/'forcing_report.json').is_file(),'Completed member forcing report missing; no reconstruction authorized')
    ep.prod.authenticate_inputs(out,r['outputs']); fr,forcing_sha=ep.forcing(model,scenario)
    require(forcing_sha==r['forcing'],'Member forcing receipt differs'); mr,_,manifest,prov=refs
    previous=dict(kind='historical',period=[ep.ref.START.year,2019],run_receipt=read_json(ep.restart.OUT/'report.json')['replay'])
    for block,rec,expected in zip(BLOCKS,fr['blocks'],r['blocks']):
        if (model,scenario)==PREFIX and block==BLOCKS[0]:
            actual=ep.pilot_prefix(mr,manifest,prov,fr)
        else:
            _,folder=ep.member_paths(model,scenario,block)
            require((folder/'report.json').is_file(),'Complete member has missing block report')
            # block_run takes its read-only authenticated reuse branch. The same
            # project-wide lock as the original CLI excludes concurrent writers.
            actual=ep.block_run(model,scenario,block,rec,previous,forcing_sha,mr,manifest,prov,'auto')
            if deep:
                inv0=ep.previous_inventory(previous); plan=read_json(folder/'report.json')['inputs']; inv=ep.previous_inventory(actual)
                require(set(inv)==set(manifest),'Glacier inventory membership differs')
                for gid in sorted(manifest):
                    state=ep.previous_glacier(gid,mr,prov,previous,inv0); case=folder/'individual'/gid
                    checkpoint=ep.cached(case,ep.block_inputs(plan,gid,state)); require(checkpoint and sha(case/'report.json')==inv[gid],'Individual checkpoint differs: '+gid)
        require(actual==expected,'Member block chain differs'); previous=actual
    require(sha(rp)==before,'Member report changed during audit')
    ap=archive_path(model,scenario); info=audit_archive(ap,model,scenario,implementation,before)
    return dict(model=model,scenario=scenario,report=str(rp.relative_to(ROOT)),archive=str(ap.relative_to(ROOT)),forcing_sha256=forcing_sha,local_audit='all_individual_checkpoints' if deep else 'forcing_block_maps_hydrology_and_restart_receipts',**info)


def storage(model,scenario,external=None):
    """Optionally place NEW member trees on mounted storage, without moving/deleting data."""
    base,root=paths(model,scenario)
    if external is not None:
        require(external.is_dir(),'Storage root must already exist (mount it first)')
        require(not external.is_relative_to(ROOT),'Storage root must be outside the project')
        require(external.stat().st_dev!=ROOT.stat().st_dev,'Storage root must be on a different mounted filesystem')
        require(shutil.disk_usage(external).free>=RESERVE,'Less than 8 GiB free on external storage')
        key=Path(model.lower())/scenario
        for path,dest in ((base,external/'forcing'/key),(root,external/'results'/key)):
            if path.is_symlink(): require(path.resolve()==dest and dest.is_dir(),'Storage link points elsewhere or mount unavailable')
            elif path.exists(): continue # never move existing member trees
            else:
                require(not dest.exists(),'Unlinked destination exists; inspect before adopting it')
                dest.mkdir(parents=True); path.parent.mkdir(parents=True,exist_ok=True); path.symlink_to(dest,target_is_directory=True)
    for path in (ROOT,base,root):
        require(not path.is_symlink() or path.is_dir(),'Member storage unavailable: '+str(path))
        probe=path
        while not probe.exists(): probe=probe.parent
        require(shutil.disk_usage(probe).free>=RESERVE,'Less than 8 GiB free on '+str(probe))


def publish_index(records, states, selected, source_hashes):
    """Write a complete global index, even when a subset was selected or a member failed."""
    OUT.mkdir(parents=True,exist_ok=True); (ROOT/'archives').mkdir(exist_ok=True)
    ordered=[records[p] for p in ALL if p in records]
    with tempfile.TemporaryDirectory(prefix='.index-',dir=OUT) as tmp:
        stage=Path(tmp); names=['member_status.csv']
        with (stage/names[0]).open('w',newline='') as f:
            fields=('model','scenario','selected','status','report','report_sha256','archive','archive_sha256','error'); w=csv.DictWriter(f,fieldnames=fields); w.writeheader()
            for p in ALL:
                rec=records.get(p,{}); state=states.get(p,{}); w.writerow(dict(model=p[0],scenario=p[1],selected=p in selected,status='COMPLETE' if rec else state.get('status','PENDING'),report=rec.get('report',''),report_sha256=rec.get('report_sha256',''),archive=rec.get('archive',''),archive_sha256=rec.get('archive_sha256',''),error=state.get('error','')))
        counts={}
        if ordered:
            for name in FILES:
                target=stage/name; writer=None; count=0; headers=None
                with target.open('w',newline='') as f:
                    for rec in ordered:
                        report=ROOT/rec['report']; require(sha(report)==rec['report_sha256'],'Member changed during indexing'); r=read_json(report); path=report.parent/name; require(sha(path)==r['outputs'][name],'Member table changed during indexing')
                        with path.open(newline='',encoding='utf-8-sig') as src:
                            reader=csv.DictReader(src); require(reader.fieldnames and not {'model','scenario'}&set(reader.fieldnames),'Unexpected member table schema')
                            if writer is None:
                                headers=reader.fieldnames; writer=csv.DictWriter(f,fieldnames=['model','scenario',*headers]); writer.writeheader()
                            require(reader.fieldnames==headers,'Member table schema differs'); n=0
                            for row in reader: writer.writerow(dict(model=rec['model'],scenario=rec['scenario'],**row)); n+=1
                            require(n==COUNTS[name],'Member table row count differs'); count+=n
                require(count==len(ordered)*COUNTS[name],'Ensemble table row count differs'); counts[name]=count; names.append(name)
        failed=[dict(model=p[0],scenario=p[1],**s) for p,s in states.items() if s['status']=='BLOCKED']
        status='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL' if len(ordered)==15 and not failed else ('ENSEMBLE_SELECTION_COMPLETE_PROVISIONAL' if all(p in records for p in selected) and not failed else 'ENSEMBLE_PRODUCTION_INCOMPLETE')
        report=dict(status=status,expected=15,completed=len(ordered),selected=[list(p) for p in selected],selected_completed=sum(p in records for p in selected),failed=failed,period=[2020,2100],source_sha256=source_hashes,members=ordered,row_counts=counts,outputs={n:sha(stage/n) for n in names},limitations=['Completed members only; incomplete members are excluded, never zero-filled.','No physical model changes; existing provisional climate, geometry and snow limitations apply.','Archive checks cover included files; local audit scope reported for each member. Compact members were fully audited before pruning; deleted payloads require regeneration for direct checks.'])
        atomic_json(stage/'report.json',report)
        # Publish the report last, and the ZIP atomically. A power interruption
        # cannot authorize mixed generations because table hashes are recorded.
        fd,tmpzip=tempfile.mkstemp(prefix='.ensemble-review-',suffix='.zip',dir=ROOT/'archives'); os.close(fd)
        try:
            with zipfile.ZipFile(tmpzip,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
                for n in ['report.json',*names]: z.write(stage/n,n)
            for n in names: os.replace(stage/n,OUT/n)
            for n in set(FILES)-set(names): (OUT/n).unlink(missing_ok=True) # only derived index files
            os.replace(stage/'report.json',OUT/'report.json'); os.replace(tmpzip,ROOT/'archives/5min_ensemble_production_review.zip')
        finally: Path(tmpzip).unlink(missing_ok=True)
    print(f'{status}: {len(ordered)}/15 verified members; report: {OUT}/report.json',flush=True)
    return report


def execute(ep,selected,jobs='auto',index_only=False,fail_fast=False,deep=False,external=None,compact=False,budget_gb=50):
    from . import ensemble_compact as retention
    require(not compact or external is None,'Compact budget mode requires the project filesystem')
    require(compact or index_only or not (OUT/'compact_budget.json').exists(),'Compact budget active; rerun with --compact')
    budget=retention.budget(int(budget_gb*retention.GB)) if compact and not index_only else None
    if compact: fail_fast=True # never accumulate several incomplete member trees
    require(tuple(ep.acq.MODELS)==MODELS and tuple(ep.acq.SCENARIOS)==SCENARIOS and ep.ef.BLOCKS==BLOCKS,'Controller ensemble configuration differs')
    acquisition=ep.acq.OUT/'report.json'; raw=read_json(acquisition); require(raw['status']=='ENSEMBLE_RAW_CLIMATE_COMPLETE' and raw['authenticated']==raw['requested']==145 and not raw['failure'] and not raw.get('failures'),'Full acquisition not verified; use ensemble-acquire --fetch first')
    refs=ep.fp.references(); ep.tr.local_audit()
    source_hashes=dict(orchestration=sha(Path(__file__)),projection=sha(Path(ep.__file__)),forcing=sha(Path(ep.ef.__file__)),acquisition_controller=sha(Path(ep.acq.__file__)),acquisition_report=sha(acquisition),retention=sha(Path(retention.__file__)))
    records={}; states={}; audit_blocked=set(); stop=False
    # Discover *all* previously complete members, irrespective of the filters.
    # Audit failures are explicit; never rerun a member marked complete.
    for pair in ALL:
        _,root=paths(*pair); p=root/'projection/report.json'
        try:
            require(not root.is_symlink() or root.is_dir(),'Member storage unavailable: '+str(root))
            if p.is_file() and read_json(p)['status']==MEMBER_STATUS:
                print('Authenticating existing member:',*pair,flush=True)
                _,_,marker,_=retention.paths(pair)
                if marker.is_file():
                    records[pair]=retention.audit(ep,pair,prune=bool(budget))
                elif budget and pair!=PREFIX and pair in selected:
                    records[pair]=local_member(ep,*pair,refs,True)
                    retention.make_archive(ep,pair,records[pair],budget)
                    records[pair]=retention.audit(ep,pair,prune=True)
                else: records[pair]=local_member(ep,*pair,refs,deep)
            elif (root/'projection/failure.json').is_file():
                states[pair]=dict(status='BLOCKED',error=read_json(root/'projection/failure.json').get('error','Prior failure; resumable'))
            elif p.is_file(): states[pair]=dict(status='PARTIAL')
            elif (root/'failure.json').is_file(): states[pair]=dict(status='BLOCKED',error=read_json(root/'failure.json').get('error','Prior forcing failure; resumable'))
        except Exception as exc:
            records.pop(pair,None); audit_blocked.add(pair); states[pair]=dict(status='BLOCKED',error=f'{type(exc).__name__}: {exc}'); print('Existing member blocked:',*pair,exc,flush=True)
            if fail_fast: stop=True
    publish_index(records,states,selected,source_hashes)
    if not index_only and not stop:
        for i,pair in enumerate(selected,1):
            if pair in records or pair in audit_blocked: continue
            try:
                storage(*pair,external); print(f'Member {i}/{len(selected)}:',*pair,flush=True)
                states[pair]=dict(status='RUNNING'); publish_index(records,states,selected,source_hashes)
                if budget:
                    retention.run_member(pair,jobs,budget)
                    rec=local_member(ep,*pair,refs,True)
                    if pair!=PREFIX:
                        retention.make_archive(ep,pair,rec,budget)
                        rec=retention.audit(ep,pair,prune=True)
                    records[pair]=rec
                else:
                    ep.run(*pair,2100,jobs); records[pair]=local_member(ep,*pair,refs,deep)
                states.pop(pair,None)
            except KeyboardInterrupt:
                states[pair]=dict(status='INTERRUPTED',error='Interrupted by user; member checkpoints retained'); raise
            except Exception as exc:
                states[pair]=dict(status='BLOCKED',error=f'{type(exc).__name__}: {exc}'); print('Member blocked:',*pair,exc,flush=True)
                if fail_fast: break
            finally:
                publish_index(records,states,selected,source_hashes)
            # Do not start additional work if the common disk reserve is exhausted.
            if shutil.disk_usage(ROOT).free<RESERVE: print('Stopping at shared 8 GiB disk reserve',flush=True); break
    report=publish_index(records,states,selected,source_hashes)
    if index_only: require(not audit_blocked,'Existing member authentication failed')
    else: require(all(p in records for p in selected),'Ensemble selection incomplete; inspect member_status.csv and individual blocked archives; rerun same command')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--model',nargs='+',choices=['all',*MODELS],default=['all']); p.add_argument('--scenario',nargs='+',choices=['all',*SCENARIOS],default=['all']); p.add_argument('--jobs',default='auto')
    p.add_argument('--plan',action='store_true',help='List selected members; no models or data access'); p.add_argument('--index-only',action='store_true',help='Authenticate completed members and rebuild global index without running new members')
    p.add_argument('--fail-fast',action='store_true',help='Stop on first blocked member instead of continuing independent members'); p.add_argument('--deep-audit',action='store_true',help='Also rehash all individual block glacier checkpoints')
    p.add_argument('--storage-root',type=Path,help='Existing external directory for new member forcing/results; no moving existing files')
    p.add_argument('--compact',action='store_true',help='Archive fully verified members and remove regenerable payloads; protect original pilot; stop on failure')
    p.add_argument('--budget-gb',type=int,default=50,help='Maximum additional filesystem growth in decimal GB (compact mode, 5 GB guard margin)')
    args=p.parse_args(); selected=select(args.model,args.scenario)
    if args.plan:
        for model,scenario in selected: print(model,scenario)
        print(f'{len(selected)} selected of 15'); return
    from . import ensemble_projection as ep
    lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        execute(ep,selected,args.jobs,args.index_only,args.fail_fast,args.deep_audit,args.storage_root.resolve() if args.storage_root else None,args.compact,args.budget_gb)


if __name__=='__main__': main()
