"""CWatM native-state replay and split-run regression; no future dates run."""
from __future__ import annotations
import datetime as dt
import fcntl
from pathlib import Path
import subprocess
import sys
import numpy as np
from .common import ROOT, require, sha, read_json, atomic_json, read_csv, write_csv
from . import transient_basin as b, future_preparation as prep, diagnostics as d, dynamic_coupling as dyn, refinement as ref, hydrology as hydro, production as prod, fine_historical as fine, coupling, snow, parallel, terrain

OUT=ROOT/'results/5min/future/initialization/cwatm'
START=ref.START
SPLIT=dt.date(2019,1,1)
END=hydro.LAST
PRE_CORRECTION_IMPLEMENTATION='ef4cbedad5ef3717059e0326599c692bc587682876c79f85f84a58c918caf057'
SPLIT_CASE='split_corrected'
FIELDS=('fracGlacierCover','SnowCoverS','SnowCover','FrostIndex','interceptStor','w1','w2','w3','sum_soil','totalSto','storGroundwater','runoff_conc','gridcell_storage','channelStorage','discharge','riverbedExchange')


def split_plan(plan, offset):
    previous=dict(plan); cover=plan['cover']; schedule={}
    for date,target in sorted(plan['schedule'].items()):
        if date<str(SPLIT): cover=target
        else: schedule[date]=target
    previous.update(cover=cover,schedule=schedule,release_base={k:v[offset:] for k,v in plan['release_base'].items()})
    require(not plan['flux_delta'],'Unexpected historical replacement')
    return previous


def restore_boundary(var, path, original_cover, previous_cover):
    """Restore the two adapter-specific boundary fields before any daily remap.

    Native initialization must use the original static glacier map to reproduce
    the fixed land-cover mixture and its dependent parameters. Native primitive
    storages must already match the authenticated end-of-day snapshot. The
    concentration ledger is a separate state, not the sum of the native queue
    at this point in CWatM's daily execution sequence.
    """
    original_cover=np.asarray(original_cover,float); previous_cover=np.asarray(previous_cover,float)
    require(np.array_equal(var.fracGlacierCover,original_cover),'Initial map must retain original land-cover normalization')
    require(original_cover.shape==previous_cover.shape==np.asarray(var.cellArea).shape and np.isfinite(previous_cover).all() and ((previous_cover>=0)&(previous_cover<=1)).all(),'Invalid restart cover')
    with np.load(path,allow_pickle=False) as z:
        require(set(z.files)==set(FIELDS),'Boundary snapshot schema differs')
        require(np.array_equal(z['fracGlacierCover'],previous_cover),'Boundary snapshot cover differs from plan')
        diagnostics={}
        for k in FIELDS:
            actual=np.asarray(getattr(var,k),dtype=float); expected=z[k]
            require(actual.shape==expected.shape and np.isfinite(actual).all() and np.isfinite(expected).all(),'Invalid native restart field '+k)
            diagnostics[k]=float(np.max(abs(actual-expected)))
            if k not in ('fracGlacierCover','gridcell_storage'):
                # Same comparison as the existing state gate, with no relaxation.
                atol=.01 if k in ('channelStorage','riverbedExchange') else 1e-7
                require(np.allclose(actual,expected,rtol=1e-6,atol=atol),'Native boundary state differs: '+k)
        # Do not adjust soil, groundwater, snow, channel or the saved queue.
        # Changing the cover here only restores its existing normalization area;
        # saved depths are already on that area. The next daily adapter step
        # conservatively performs the 2019 transition exactly once.
        var.fracGlacierCover=previous_cover.copy()
        var.areaGlacier=np.asarray(var.cellArea)*previous_cover
        concentration_correction=float(np.sum((z['gridcell_storage']-np.asarray(var.gridcell_storage))*np.asarray(var.cellArea)*(1-previous_cover)))
        var.gridcell_storage=z['gridcell_storage'].copy()
        return dict(method='original_land_mix_and_exact_concentration_ledger',before_max_abs=diagnostics,
                    concentration_correction_m3=concentration_correction,
                    restored_fields=['fracGlacierCover','areaGlacier','gridcell_storage'])


def snapshot(var,folder,day):
    values={}
    for k in FIELDS:
        a=np.asarray(getattr(var,k),dtype=float); require(np.isfinite(a).all(),'Invalid restart state '+k); values[k]=a
    np.savez_compressed(folder/('state_'+str(day)+'.npz'),**values)


def runtime():
    sys.path.insert(0,str(ROOT/'cwatm/source'))
    from cwatm.cwatm_dynamic import CWATModel_dyn
    from cwatm.cwatm_initial import CWATModel_ini
    from cwatm.management_modules.data_handling import dateVar
    folder=Path(sys.argv[1]).resolve().parent; split=folder.name==SPLIT_CASE; original_init=CWATModel_ini.__init__; original=CWATModel_dyn.dynamic; original_maps=b.map_arrays; original_remap=dyn.remap_state
    if split:
        # Compute full forcing before changing the adapter's date origin.
        plan=read_json(folder/'plan.json'); full=original_maps(b.MAPS,np.array(plan['cells'])); offset=(SPLIT-START).days
        b.map_arrays=lambda folder,cells:{k:v[offset:] for k,v in full.items()}; ref.START=SPLIT
        # Restore after native initialization but BEFORE the adapter computes its
        # first water-budget stocks. Keeping the original cover file during native
        # initialization is essential: CWatM derives fracVegCover from that file.
        replay=OUT/'replay'; receipt=read_json(replay/'run_receipt.json')
        boundary=replay/'state_2018-12-31.npz'; historical_plan=read_json(replay/'plan.json')
        require(sha(boundary)==receipt['outputs'][boundary.name] and sha(replay/'plan.json')==receipt['outputs']['plan.json'],'Unauthenticated restart boundary')
        def initialized(model,*args,**kwargs):
            original_init(model,*args,**kwargs)
            result=restore_boundary(model.var,boundary,historical_plan['cover'],plan['cover'])
            atomic_json(folder/'boundary_correction.json',dict(**result,snapshot_sha256=sha(boundary)))
        CWATModel_ini.__init__=initialized
        captured=False
        def capture_before_transition(var,target):
            nonlocal captured
            if not captured:
                snapshot(var,folder,SPLIT-dt.timedelta(days=1)); captured=True
            return original_remap(var,target)
        dyn.remap_state=capture_before_transition
    def wrapped(model,*args,**kwargs):
        original(model,*args,**kwargs)
        value=dateVar['currDate']; day=dt.date(value.year,value.month,value.day)
        if day in (SPLIT-dt.timedelta(days=1),END): snapshot(model.var,folder,day)
    CWATModel_dyn.dynamic=wrapped
    try: b.runtime()
    finally: CWATModel_ini.__init__=original_init; CWATModel_dyn.dynamic=original; b.map_arrays=original_maps; dyn.remap_state=original_remap; ref.START=START


def compare_rows(expected,actual,rtol,atol):
    require(len(expected)==len(actual) and [r['date'] for r in expected]==[r['date'] for r in actual],'Regression dates differ')
    result=[]
    for k in expected[0]:
        if k=='date': continue
        a=np.array([r[k] for r in expected]); z=np.array([r[k] for r in actual]); diff=abs(a-z)
        # Residuals are cancellation of large quantities: permit 1 m3 absolute
        # for native warm start; the independent water-balance gate also applies.
        tolerance=max(atol,1.) if 'residual' in k and rtol>1e-10 else atol
        passed=np.allclose(a,z,rtol=rtol,atol=tolerance)
        result.append(dict(variable=k,max_abs=float(diff.max()),max_normalized=float((diff/(tolerance+rtol*abs(a))).max()),passed=bool(passed)))
    return result


def compare_states(a,b):
    result=[]
    with np.load(a,allow_pickle=False) as x,np.load(b,allow_pickle=False) as y:
        require(set(x.files)==set(y.files)==set(FIELDS),'Snapshot schema differs')
        for k in FIELDS:
            q,z=x[k],y[k]; require(q.shape==z.shape,'State shape differs: '+k)
            atol=.01 if k in ('channelStorage','riverbedExchange') else 1e-7
            rtol=1e-6
            result.append(dict(variable=k,max_abs=float(abs(q-z).max()),passed=bool(np.allclose(q,z,rtol=rtol,atol=atol))))
    return result


def run_case(name,settings,plan,inputs):
    folder=OUT/name; report=folder/'run_receipt.json'
    if report.exists():
        r=read_json(report); require(r['inputs']==inputs and (folder/'settings.ini').read_text()==settings and read_json(folder/'plan.json')==plan,'Replay checkpoint differs'); prod.authenticate_inputs(folder,r['outputs']); return folder
    if folder.exists():
        failed=OUT/(name+'.failed'); require(not failed.exists(),'Preserve or move previous failed folder: '+str(failed)); folder.rename(failed)
    folder.mkdir(parents=True); (folder/'settings.ini').write_text(settings); atomic_json(folder/'plan.json',plan)
    cmd=b.basin_command(folder); cmd[-2]=cmd[-2].replace('karakoram.transient_basin','karakoram.future_restart')
    print('Running',name,folder/'run.log',flush=True)
    with (folder/'run.log').open('w') as log: rc=subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode
    require(rc==0,'CWatM restart experiment failed: '+str(folder/'run.log'))
    names=['settings.ini','plan.json','budget_daily.csv','transitions.csv','discharge_daily.csv','state_2019-12-31.npz']
    names+=['state_2018-12-31.npz']
    if name=='replay': names+=['initial_20181231.nc','initial_20191231.nc']
    else: names+=['boundary_correction.json']
    atomic_json(report,dict(inputs=inputs,outputs={n:sha(folder/n) for n in names})); return folder


def run():
    OUT.mkdir(parents=True,exist_ok=True); lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        mr=read_json(b.MAPS/'report.json'); rr=read_json(b.RUN/'report.json'); audit=read_json(prep.OUT/'geometry_audit.json')
        require(audit['historical_report_sha256']==sha(b.RUN/'report.json') and audit['maps_sha256']==sha(b.MAPS/'report.json') and rr['status']=='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL','Historical reference changed')
        require(rr['provenance']['implementation']==sha(Path(b.__file__)),'Historical implementation differs'); prod.authenticate_inputs(b.MAPS,mr['outputs']); prod.authenticate_inputs(b.RUN,rr['outputs'])
        # Reuse the exact verified setup, and authenticate frozen inputs again.
        dyn.inputs(); plan=read_json(b.RUN/'plan.json'); original=(b.RUN/'settings.ini').read_text(); days=ref.dates_between(START,END); offset=(SPLIT-START).days
        inputs=dict(historical=sha(b.RUN/'report.json'),maps=sha(b.MAPS/'report.json'),implementation=sha(Path(__file__)))
        def settings(folder,changes):
            text=original.replace(str(b.RUN),str(folder))
            require(text!=original,'Historical output path was not replaced')
            for k,v in changes.items(): text=hydro.replace_setting(text,k,v)
            return text
        replay=OUT/'replay'; text=settings(replay,dict(save_initial='True',StepInit='31/12/2018 31/12/2019',initSave=replay/'initial'))
        # The replay branch is unchanged; permit ONLY the exact known earlier
        # implementation hash, with all receipt checks and full ledger regression.
        replay_inputs=inputs
        if (replay/'run_receipt.json').is_file():
            previous=read_json(replay/'run_receipt.json')['inputs']
            if previous==dict(inputs,implementation=PRE_CORRECTION_IMPLEMENTATION):
                replay_inputs=previous
                print('Reusing authenticated original historical replay',flush=True)
        replay=run_case('replay',text,plan,replay_inputs)
        historical=d.validate_rows(read_csv(b.RUN/'budget_daily.csv'),days); rows=d.validate_rows(read_csv(replay/'budget_daily.csv'),days); balance=snow.balance_checks(rows)
        reg=compare_rows(historical,rows,1e-10,.01); write_csv(OUT/'replay_regression.csv',reg)
        require(all(x['passed'] for x in reg),'State-saving replay does not reproduce original run')
        # Keep original glacier map in the settings to reproduce the historical
        # fixed land-cover mixture. The initialization hook restores the previous
        # year's dynamic cover and exact ledger from the authenticated checkpoint.
        sp=split_plan(plan,offset); require(str(SPLIT) in sp['schedule'],'Missing split-date area transition')
        split=OUT/SPLIT_CASE; text=settings(split,dict(StepStart='01/01/2019',SpinUp='01/01/2019',load_initial='True',initLoad=replay/'initial_20181231.nc',save_initial='False'))
        split=run_case(SPLIT_CASE,text,sp,dict(**inputs,replay=sha(replay/'run_receipt.json'),boundary=sha(replay/'state_2018-12-31.npz')))
        tail=d.validate_rows(read_csv(split/'budget_daily.csv'),days[offset:]); bal=snow.balance_checks(tail)
        stats=compare_rows(rows[offset:],tail,1e-6,.05); write_csv(OUT/'split_regression.csv',stats)
        state=[]
        for day in ('2018-12-31','2019-12-31'):
            state.extend(dict(date=day,**x) for x in compare_states(replay/('state_'+day+'.npz'),split/('state_'+day+'.npz')))
        write_csv(OUT/'state_regression.csv',state)
        passed=all(x['passed'] for x in stats+state)
        atomic_json(OUT/'report.json',dict(status='NATIVE_RESTART_REGRESSION_PASSED' if passed else 'NATIVE_RESTART_REGRESSION_FAILED',inputs=inputs,replay_balance=balance,split_balance=bal,replay=sha(replay/'run_receipt.json'),split=sha(split/'run_receipt.json'),terminal_state_sha256=sha(replay/'initial_20191231.nc'),terminal_boundary_sha256=sha(replay/'state_2019-12-31.npz'),boundary_correction=read_json(split/'boundary_correction.json'),terminal_cover=plan['schedule'][max(plan['schedule'])],notes=['2019 split checks daily ledger and initial and terminal cell states using native restart plus authenticated adapter boundary correction.','Terminal state has 2019 geometry; apply 2020 area transition exactly once.','No future simulation authorized.']))
        terrain.archive(OUT,'5min_future_restart_review.zip',[(OUT/n,n) for n in ('report.json','replay_regression.csv','split_regression.csv','state_regression.csv')]+[(x/'run_receipt.json',x.name+'/run_receipt.json') for x in (replay,split)]+[(split/'boundary_correction.json',split.name+'/boundary_correction.json')])
        require(passed,'Native restart regression failed; inspect review archive')
        return OUT/'report.json'

def main():
    try: run()
    except Exception as exc:
        OUT.mkdir(parents=True,exist_ok=True)
        atomic_json(OUT/'failure.json',dict(status='RESTART_GATE_BLOCKED',error=str(exc),error_class=type(exc).__name__))
        files=[(OUT/'failure.json','failure.json')]
        current=(OUT/'report.json').is_file() and read_json(OUT/'report.json').get('inputs',{}).get('implementation')==sha(Path(__file__))
        for name in ('report.json','replay_regression.csv','split_regression.csv','state_regression.csv'):
            if current and (OUT/name).is_file(): files.append((OUT/name,name))
        for case in ('replay',SPLIT_CASE):
            for name in ('run_receipt.json','run.log','boundary_correction.json'):
                path=OUT/case/name
                if path.is_file(): files.append((path,case+'/'+name))
        terrain.archive(OUT,'5min_future_restart_blocked.zip',files)
        raise

if __name__=='__main__': main()
