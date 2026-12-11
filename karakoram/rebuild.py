"""Top-level independent rebuild and read-only verification.

Only this module orchestrates stages. Numerical controllers own their own
checkpoints; never use a failed validation as permission to delete outputs.
"""
from __future__ import annotations
import argparse
from contextlib import contextmanager
import fcntl
from pathlib import Path
import subprocess
import tempfile
from .common import ROOT, require, read_json, sha

BASE=ROOT/'results/5min/future/ensemble'
PRODUCTION=BASE/'production'
# Public committed source snapshot supplied for the v0.4.0 production audit.
FROZEN_REVISION='3e4372980be88eb96490c082cf0878b0649808d7'
COMPLETE='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL'
STAGES=(
    ('fixed history','results/5min/production/report.json',('PRODUCTION_REFERENCE_MATCH','PRODUCTION_COMPLETE_REFERENCE_DIFFERS'),('rebuild-source',)),
    ('single glacier transient','results/5min/glaciers/transient/pilot/report.json',('TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED',),('transient','--fetch-prepro')),
    ('coupling regression','results/5min/glaciers/transient/coupling/summary.json',('DYNAMIC_COUPLING_PILOT_COMPLETE_PROVISIONAL',),('transient-coupling',)),
    ('transient history','results/5min/glaciers/transient/basin/cwatm/report.json',('BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL',),('transient-basin','--fetch-prepro')),
    ('CMIP6 acquisition','results/5min/future/ensemble_acquisition/report.json',('ENSEMBLE_RAW_CLIMATE_COMPLETE',),('ensemble-acquire','--fetch')),
    ('future preparation','results/5min/future/preparation/geometry_audit.json',('GEOMETRY_TOTALS_VERIFIED_PHYSICAL_INTERPRETATION_PENDING',),('future-prepare','--audit-only')),
    ('native climate pilot','data/processed/5min/future/gfdl-esm4/ssp370/native_025deg/report.json',('MONTHLY_MEAN_ADJUSTMENT_CANDIDATE_COMPLETE',),('future-initialize','climate')),
    ('terminal glacier geometry','results/5min/future/initialization/glaciers/report.json',('TRANSIENT_TERMINAL_STATES_COMPLETE',),('future-initialize','glaciers')),
    ('hydrological restart','results/5min/future/initialization/cwatm/report.json',('NATIVE_RESTART_REGRESSION_PASSED',),('future-initialize','cwatm')),
    ('pilot forcing and glacier gate','results/5min/future/forcing/glacier_pilot/report.json',('FUTURE_GLACIER_ADAPTER_PILOT_COMPLETE_PROVISIONAL',),('future-forcing','all')),
    ('coupled pilot','results/5min/future/projection/gfdl-esm4/ssp370/report.json',('BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL',),('future-project','all')),
    ('full ensemble','results/5min/future/ensemble/production/report.json',(COMPLETE,),('ensemble-run',)),
)
# Stage markers are discovery only. Downstream scientific controllers authenticate
# their prerequisite receipts; the final verifier checks every consolidated row.


def state(path,root=ROOT):
    p=root/path
    if not p.is_file(): return 'MISSING'
    receipt=read_json(p)
    if path==STAGES[4][1] and receipt['status']=='ENSEMBLE_RAW_CLIMATE_COMPLETE':
        if receipt.get('requested')!=145 or receipt.get('authenticated')!=145 or len(receipt.get('records',[]))!=145:
            return 'PARTIAL_SELECTION'
    return receipt['status']


def command(args,root=ROOT):
    print('+ bash workflow.sh '+' '.join(args),flush=True)
    subprocess.run(['bash',str(root/'workflow.sh'),*args],cwd=root,check=True)


def plan(jobs='auto',budget_gb=50):
    require(budget_gb>5,'Compact budget must exceed 5 GB')
    result=[]
    for name,path,ok,args in STAGES:
        if args[0] in ('transient-coupling','transient-basin','future-project') or args==('future-initialize','glaciers'):
            args=(*args,'--jobs',jobs)
        if args[0]=='ensemble-run': args=(*args,'--compact','--budget-gb',str(budget_gb),'--jobs',jobs,'--fail-fast')
        result.append((name,path,ok,args))
    return result


def rebuild(jobs='auto',budget_gb=50,root=ROOT):
    require(state(PRODUCTION.relative_to(ROOT)/'report.json',root)!=COMPLETE,'Full production already complete. Use verify/analyze; never rebuild the frozen ensemble.')
    # A new controller revision is not a migration of historical state. Fail early
    # for old pilot/checkpoint receipts instead of writing new derived maps.
    old=root/'results/5min/glaciers/transient/coupling/summary.json'
    if old.is_file():
        case=read_json(old).get('cases',{}).get('hassanabad')
        if case:
            require(case['provenance']['implementation']==sha(root/'karakoram/dynamic_coupling.py'),'Existing coupling belongs to an older source revision. Preserve it; use a separate fresh clone for new production.')
    for name,path,ok,args in plan(jobs,budget_gb):
        if state(path,root) in ok:
            print('Existing stage marker; downstream checks still required:',name,flush=True)
        else:
            command(args,root)
            require(state(path,root) in ok,'Stage did not produce a passing receipt: '+name)
        if name=='fixed history': command(('test',),root)
    command(('verify',),root)
    command(('analyze',),root)
    command(('figures','all'),root)


@contextmanager
def source_evidence(production=PRODUCTION,root=ROOT):
    """Read old source bytes from a specific Git object, never bypass hashes."""
    from .ensemble_analysis import SOURCE_KEYS
    r=read_json(production/'report.json'); wanted=r['source_sha256']; current=root/'karakoram'
    def matches(folder): return all((folder/(stem+'.py')).is_file() and sha(folder/(stem+'.py'))==wanted[key] for key,stem in SOURCE_KEYS.items())
    if matches(current):
        yield current,'current controller source'; return
    # Use only the captured public revision; a missing revision or any mismatch
    # is an error, not a reason to replace the original receipt's hashes.
    archives=root/'archives'; archives.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='.source-evidence-',dir=archives) as tmp:
        folder=Path(tmp)
        for stem in SOURCE_KEYS.values():
            name=stem+'.py'
            try: content=subprocess.check_output(['git','-C',str(root),'show',f'{FROZEN_REVISION}:karakoram/{name}'])
            except subprocess.CalledProcessError as exc: raise RuntimeError('Frozen source revision unavailable; obtain the full Git history, or verify from the original release checkout') from exc
            (folder/name).write_bytes(content)
        require(matches(folder),'Production controller hashes do not match current or captured v0.4.0 source')
        yield folder,'captured v0.4.0 Git source (consolidated audit only)'


def verify(retained=False):
    from .ensemble_analysis import audit, unchanged
    with source_evidence() as (source,label):
        r,h,*_=audit(PRODUCTION,source)
        if retained:
            for m in r['members']:
                for field in ('report','archive','compact_archive'):
                    if field not in m: continue
                    p=(ROOT/m[field]).resolve()
                    # Member storage may explicitly be mounted outside ROOT; this
                    # compact workflow uses project-local evidence only.
                    require(p.is_relative_to(ROOT) and sha(p)==m[field+'_sha256'],'Retained member file differs: '+str(p))
        unchanged(PRODUCTION,r,h)
    print('CONSOLIDATED_ENSEMBLE_VERIFIED:',label,flush=True)
    print('Verified 15 member tables and controller hashes'+('; member receipts and archive bytes' if retained else '')+'. No raw input or individual checkpoint deep audit.',flush=True)
    return r


def analyze(archive=None):
    from . import ensemble_analysis as a, ensemble_diagnostics as d, ensemble_report as report
    with source_evidence() as (source,label):
        print('Analysis source evidence:',label,flush=True)
        af=a.run(source_dir=source)
    df=d.run(af,archive=archive)
    return report.run(af,df)


def main():
    p=argparse.ArgumentParser(description=__doc__); sub=p.add_subparsers(dest='action',required=True)
    r=sub.add_parser('rebuild'); r.add_argument('--jobs',default='auto'); r.add_argument('--budget-gb',type=int,default=50); r.add_argument('--plan',action='store_true')
    sub.add_parser('status'); v=sub.add_parser('verify'); v.add_argument('--retained',action='store_true'); a=sub.add_parser('analyze'); a.add_argument('--diagnostics-archive',type=Path)
    args=p.parse_args()
    if args.action=='status':
        for name,path,ok,_ in STAGES: print(f'{name:30} {state(path)}')
    elif args.action=='rebuild':
        if args.plan:
            for name,_,_,cmd in plan(args.jobs,args.budget_gb):
                print('bash workflow.sh '+' '.join(cmd))
                if name=='fixed history': print('bash workflow.sh test')
            print('bash workflow.sh verify\nbash workflow.sh analyze\nbash workflow.sh figures all'); return
        lock=ROOT/'archives/.rebuild.lock'; lock.parent.mkdir(exist_ok=True)
        with lock.open('a') as f:
            fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB); rebuild(args.jobs,args.budget_gb)
    elif args.action=='verify': verify(args.retained)
    elif args.action=='analyze': analyze(args.diagnostics_archive)

if __name__=='__main__': main()
