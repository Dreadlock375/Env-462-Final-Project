"""Reconstruct full historical OGGM geometry, using immutable audited exports."""
from __future__ import annotations
import argparse
from collections import defaultdict
import fcntl
from pathlib import Path
import shutil
import subprocess
import traceback
import numpy as np
from .common import ROOT, require, sha, read_json, atomic_json, write_csv
from . import transient_basin as b, transient as tr, future_preparation as prep, fine_historical as fine, production as prod, glaciers as legacy, parallel, terrain

OUT=ROOT/'results/5min/future/initialization/glaciers'
STATES=OUT/'individual'
WORK=ROOT/'working/future_terminal'


def reference():
    mr=read_json(b.MAPS/'report.json'); rr=read_json(b.RUN/'report.json'); audit=read_json(prep.OUT/'geometry_audit.json')
    require(audit['maps_sha256']==sha(b.MAPS/'report.json') and audit['historical_report_sha256']==sha(b.RUN/'report.json') and rr['status']=='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL','Historical reference differs')
    require(mr['inputs']['provenance']['implementation']==sha(Path(b.__file__)),'Historical exporter differs')
    prod.authenticate_inputs(b.MAPS,mr['outputs']); prod.authenticate_inputs(b.RUN,rr['outputs'])
    return mr, audit


def expected(gid,mr):
    return dict(gid=gid,series=mr['inputs']['series'][gid],maps=sha(b.MAPS/'report.json'),implementation=sha(Path(__file__)))


def existing(gid,mr):
    folder=STATES/gid
    if not folder.exists(): return None
    r=read_json(folder/'report.json'); require(r['inputs']==expected(gid,mr) and r['year']==2020 and r['status']=='TERMINAL_GEOMETRY_VERIFIED' and set(r['outputs'])=={'model_geometry.nc'},'Terminal provenance differs: '+gid); prod.authenticate_inputs(folder,r['outputs']); return r


def regression(original,actual):
    for k in ('daily','monthly','area','volume'):
        require(np.array_equal(original[k],actual[k]),'Exact reconstruction differs: '+k)


def check_geometry(path, area, volume):
    from oggm.core.flowline import FileModel
    fm=FileModel(str(path)); require(2020 in fm.years,'Missing terminal date'); fm.run_until(2020)
    require(np.allclose([fm.area_m2,fm.volume_m3],[area,volume],rtol=1e-8,atol=.01),'Terminal geometry differs')


def retain(gid,mr,path,original,area,volume,source,extra=None):
    check_geometry(path,area,volume)
    with fine.staging(STATES/gid) as stage:
        shutil.copy2(path,stage/'model_geometry.nc')
        fine.finish(stage,expected(gid,mr),status='TERMINAL_GEOMETRY_VERIFIED',year=2020,rgi_id=gid,area_m2=float(area),volume_m3=float(volume),extinct=bool(area==volume==0),source=source,original_source=original['source'],dynamics=original.get('dynamics',(extra or {}).get('dynamics')),calibration=original.get('calibration',(extra or {}).get('calibration',(extra or {}).get('transient_calibration'))))


def worker(group):
    import oggm
    from oggm import cfg,workflow,utils,tasks
    require(oggm.__version__==b.CONFIG['oggm_version'],'OGGM version differs')
    plan=read_json(OUT/'workplan.json'); mr=read_json(b.MAPS/'report.json'); require(plan['maps']==sha(b.MAPS/'report.json'),'Worker map reference differs')
    audit=read_json(prep.OUT/'geometry_audit.json'); prov=mr['inputs']['provenance']; entries={r['rgi_id']:r for r in read_json(fine.PRODUCTION)['entries']}
    require(sha(fine.PRODUCTION)==prov['fixed'],'Fixed glacier production changed')
    cfg.initialize_minimal(logging_level='WARNING'); work=WORK/group; work.mkdir(parents=True,exist_ok=True); cfg.PATHS['working_dir']=str(work)
    for k,val in dict(border=80,rgi_version='62',baseline_climate='ERA5',use_multiprocessing=False,continue_on_error=False,auto_skip_task=False,store_model_geometry=True,has_internet=False).items(): cfg.PARAMS[k]=val
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    climate=legacy.load_climate(); require(climate[3]==prov['native'],'Native climate differs'); saved=b.save; failed=[]; ids=plan['groups'][group]
    for i,gid in enumerate(ids,1):
        if existing(gid,mr): continue
        require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
        try:
            original=b.cached(gid,prov); require(original and original['series_sha256']==mr['inputs']['series'][gid],'Checkpoint differs')
            with np.load(b.CASES/gid/'series.npz',allow_pickle=False) as z: arrays={k:z[k] for k in ('daily','monthly','area','volume')}
            a,v=arrays['area'][-1],arrays['volume'][-1]
            # Reuse only the exact authenticated prior reconstructions.
            pilot=prep.OUT/'terminal_geometry'/gid
            if gid==tr.GID:
                state=audit['pilot_restart']; path=ROOT/state['geometry_path']; require(sha(path)==state['sha256']==read_json(tr.OUT/'report.json')['geometry_sha256'],'Pilot geometry differs')
                retain(gid,mr,path,original,a,v,'retained Hassanabad pilot',read_json(tr.OUT/'report.json'))
            elif pilot.exists():
                r=read_json(pilot/'report.json'); require(r['inputs']['original_series']==original['series_sha256'] and r['inputs']['historical_maps']==plan['maps'] and r['inputs']['implementation']==sha(Path(prep.__file__)) and r['status']=='EXACT_HISTORICAL_RECONSTRUCTION_TERMINAL_GEOMETRY_RETAINED' and all(x==0 for x in r['max_regression_difference'].values()),'Prior reconstruction differs')
                prod.authenticate_inputs(pilot,r['outputs']); retain(gid,mr,pilot/'model_geometry.nc',original,a,v,'retained reconstruction pilot',r)
            else:
                _,archive=b.archive_location(group); require(archive.is_file() and archive.stat().st_size>0,'Cached L4 archive absent')
                source=work/'per_glacier'/gid[:8]/gid[:11]/gid
                def capture(g,p,daily,monthly,area,volume,**metadata):
                    require(g==gid and p==prov,'Unexpected reconstructed glacier'); b.check_series(daily,monthly,area,volume)
                    require(all(metadata.get(k)==original.get(k) for k in ('source_sha256','calibration','dynamics','recovery')),'Source reconstruction differs')
                    regression(arrays,dict(daily=daily,monthly=monthly,area=area,volume=volume))
                    retain(gid,mr,source/('model_geometry'+b.SUFFIX+'.nc'),original,a,v,'exact historical replay')
                b.save=capture
                try: b.glacier(gid,entries[gid],climate,prov,cfg,workflow,utils,tasks)
                finally: b.save=saved
                require(existing(gid,mr),'Terminal capture missing')
            print(group,i,'/',len(ids),gid,'COMPLETE',flush=True)
        except Exception as exc:
            failed.append(dict(rgi_id=gid,error=str(exc),error_class=type(exc).__name__)); traceback.print_exc(); print(group,i,'/',len(ids),gid,'BLOCKED',flush=True)
        atomic_json(OUT/'groups'/(group+'.json'),dict(attempted=i,failures=failed))
        require(len(failed)<10,'Ten reconstruction failures in group; inspect log')


def run(jobs='auto'):
    OUT.mkdir(parents=True,exist_ok=True); (OUT/'groups').mkdir(exist_ok=True); STATES.mkdir(exist_ok=True)
    with (OUT/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        mr,audit=reference(); groups=defaultdict(list); ids=sorted(mr['inputs']['series'])
        for gid in ids:
            if not existing(gid,mr): groups[gid[:11]].append(gid)
        atomic_json(OUT/'workplan.json',dict(maps=sha(b.MAPS/'report.json'),groups=groups))
        print('Terminal states pending:',sum(map(len,groups.values())), '/',len(ids),flush=True)
        def launch(group,ids):
            cmd=['bash',str(ROOT/'run_oggm.sh'),'-m','karakoram.future_terminal','--worker',group]
            with (OUT/'groups'/(group+'.log')).open('a') as log:
                require(subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode==0,'Terminal worker failed: '+group)
        error=None
        try: parallel.run_batch(groups,launch,parallel.plan(jobs,len(groups),worker_mib=1536))
        except Exception as exc: error=str(exc)
        rows=[]
        for gid in ids:
            r=existing(gid,mr)
            rows.append(dict(rgi_id=gid,status=r['status'] if r else 'PENDING_OR_BLOCKED',extinct=r['extinct'] if r else '',geometry_sha256=r['outputs']['model_geometry.nc'] if r else '',area_m2=r['area_m2'] if r else '',volume_m3=r['volume_m3'] if r else '',source=r['source'] if r else ''))
        write_csv(OUT/'inventory.csv',rows); count=sum(r['status']=='TERMINAL_GEOMETRY_VERIFIED' for r in rows)
        atomic_json(OUT/'report.json',dict(status='TRANSIENT_TERMINAL_STATES_COMPLETE' if count==len(ids) else 'TERMINAL_STATES_INCOMPLETE',maps=sha(b.MAPS/'report.json'),completed=count,required=len(ids),fixed_fallback_ids=audit['fixed_fallback_ids'],prior_omissions=audit['prior_omissions'],extinct=sum(r['extinct'] is True for r in rows),inventory_sha256=sha(OUT/'inventory.csv'),worker_error=error))
        terrain.archive(OUT,'5min_future_terminal_review.zip',[(OUT/'report.json','report.json'),(OUT/'inventory.csv','inventory.csv'),*((p,'groups/'+p.name) for p in (OUT/'groups').glob('*.json'))])
        require(count==len(ids) and error is None,'Incomplete terminal state recovery; inspect review archive')
        return OUT/'report.json'


def main():
    p=argparse.ArgumentParser(); p.add_argument('--worker'); p.add_argument('--jobs',default='auto'); args=p.parse_args()
    if args.worker: worker(args.worker)
    else: run(args.jobs)

if __name__=='__main__': main()
