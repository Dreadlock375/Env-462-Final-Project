"""5-minute, terrain-forced one-at-a-time snow parameter screening.

Only calibration-period candidates are run. The authenticated T2 trajectory is
reused as a control, and no validation-period candidate scores are calculated.
Independent CWatM subprocesses share immutable forcing, not mutable model state.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np
from . import diagnostics as diag, terrain, hydrology as hydro, parallel
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, atomic_json, read_csv, write_csv

OUT = ROOT/'results/diagnostics/snow'
CONTROL = 'T2_5min_p70'
CONTROL_ORIGINAL = 'D2_5min_p70'
BASE = dict(diag.CASES[CONTROL_ORIGINAL][1])
# Explicitly state the three baseline snow parameters, including the original
# template values; use a one-parameter-at-a-time screening design.
SNOW_BASE = dict(SnowMeltCoef='0.004', TempMelt='1.0', TempSnow='1.0')
CASES = {
    'S1_melt005': {'SnowMeltCoef':'0.005'},
    'S2_melt006': {'SnowMeltCoef':'0.006'},
    'S3_threshold0': {'TempMelt':'0.0'},
    'S4_threshold_minus1': {'TempMelt':'-1.0'},
    'S5_snow0': {'TempSnow':'0.0'},
    'S6_snow2': {'TempSnow':'2.0'},
}
PILOT_CASES = ('S1_melt005','S3_threshold0')


def parameters(changes):
    require(len(changes)==1 and set(changes)<=set(SNOW_BASE),'Expected one snow parameter change')
    require(all(changes[k]!=SNOW_BASE[k] for k in changes),'Case does not change baseline')
    return {**BASE,**SNOW_BASE,**changes}


def check_against_control(rows, control):
    require(len(rows)<=len(control),'Incomplete control')
    for row,ref in zip(rows,control):
        require(row['date']==ref['date'],'Control date mismatch')
        for k in ('area_m2','non_glacier_area_m2','glacier_melt','glacier_rain','precipitation','temperature_C'):
            require(np.isclose(row[k],ref[k],rtol=1e-10,atol=.01),'Frozen input differs: '+k+' '+row['date'])


def balance_checks(rows):
    result=diag.aggregate(rows,'all_days')
    total=result['precipitation']+result['glacier_melt']+result['glacier_rain']
    require(total>0,'No water input')
    abs_pct=100*result['daily_abs_catchment_residual_m3']/total
    require(abs(result['catchment_residual_pct_input'])<.01,'Signed catchment balance residual exceeds 0.01%')
    require(abs_pct<.05,'Sum of absolute daily catchment residuals exceeds 0.05% of inputs')
    result['daily_abs_residual_pct_input']=abs_pct
    return result


def verify_rows(folder,days,area,control):
    rows=diag.validate_rows(read_csv(folder/'budget_daily.csv'),days,area)
    check_against_control(rows,control)
    eval_rows=[r for r in rows if r['date']>=str(hydro.FIRST)]
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(days[-1]))
    require(np.allclose(q,[r['outlet_end_m3s'] for r in eval_rows],rtol=1e-5,atol=.05),'Reported end-of-day discharge mismatch')
    return rows,balance_checks(rows)


def run(name,changes,folder,end,year,shared,area,control):
    """Run or reuse one isolated candidate. No global module state is changed."""
    params=parameters(changes)
    text=terrain.corrected_settings(folder,end,params,year)
    days=[d for d in DAYS if d<=end]
    inputs=dict(shared=shared,parameters=params,changed=changes,end=str(end))
    # The outer diagnostic lock is held throughout; all workers have distinct folders.
    if (folder/'report.json').is_file():
        report=read_json(folder/'report.json')
        require(report['inputs']==inputs and (folder/'settings.ini').read_text()==text,'Snow checkpoint provenance differs: '+name)
        require(set(report['outputs'])=={'settings.ini','budget_daily.csv','discharge_daily.csv'},'Incomplete output manifest: '+name)
        for f,digest in report['outputs'].items(): require(sha(folder/f)==digest,'Snow output changed: '+name+'/'+f)
        rows,_=verify_rows(folder,days,area,control)
        print('Verified cached snow case:',name,flush=True)
        return rows
    failed=folder.with_name(folder.name+'.failed')
    if folder.exists():
        if failed.exists(): shutil.rmtree(failed)
        folder.rename(failed)
    folder.mkdir(parents=True); (folder/'settings.ini').write_text(text)
    print('Running',name,'log:',folder/'run.log',flush=True)
    start=time.monotonic()
    with (folder/'run.log').open('w') as log:
        proc=subprocess.run(['bash',str(ROOT/'run_cwatm.sh'),'--diagnostic',str(folder/'settings.ini')],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=parallel.child_env())
    require(proc.returncode==0,'Snow run failed: '+str(folder/'run.log'))
    rows,balance=verify_rows(folder,days,area,control)
    atomic_json(folder/'report.json',dict(inputs=inputs,days=len(rows),elapsed_seconds=time.monotonic()-start,balance=balance,outputs={k:sha(folder/k) for k in ('settings.ini','budget_daily.csv','discharge_daily.csv')}))
    if failed.exists(): shutil.rmtree(failed)
    return rows


def get_control(year,prov,expected):
    folder=terrain.OUT/'historical'/CONTROL
    require((folder/'report.json').is_file(),'Completed T2 control required; run diagnose --terrain first')
    # Existing terrain.run verifies the original report, all output checksums,
    # exact configuration and full date coverage. It must take the cached branch.
    return terrain.run(CONTROL,CONTROL_ORIGINAL,folder,hydro.LAST,year,prov,expected)


def monthly_bias(sim,obs,dates,months):
    mask=np.array([d.month in months for d in dates]); total=float(obs[mask].sum())
    require(total>0,'No observed discharge in requested months')
    return float(100*(sim[mask].sum()/total-1))


def evaluate(rows,dates,obs):
    eval_rows=[r for r in rows if str(hydro.FIRST)<=r['date']<=str(hydro.CALIBRATION_END)]
    require([r['date'] for r in eval_rows]==[str(d) for d in dates],'Calibration date mismatch')
    end=np.array([r['outlet_end_m3s'] for r in eval_rows]); mean=np.array([r['outlet_m3']/diag.SEC for r in eval_rows])
    scores={}
    for name,series in [('end_of_day',end),('daily_mean',mean)]:
        m=hydro.metrics(series,obs,dates)
        m.update(april_june_bias_pct=monthly_bias(series,obs,dates,{4,5,6}),may_bias_pct=monthly_bias(series,obs,dates,{5}),june_bias_pct=monthly_bias(series,obs,dates,{6}),july_august_bias_pct=monthly_bias(series,obs,dates,{7,8}))
        scores[name]=m
    scores['balance']=balance_checks(eval_rows)
    return scores


def report(cases,folder,resources,shared,obs,dates):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    summary={}; monthly=[]; annual=[]; daily=[]
    for name,rows in cases.items():
        summary[name]=evaluate(rows,dates,obs)
        for width,table in ((7,monthly),(4,annual)):
            groups={}
            for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
            table.extend(dict(case=name,**diag.aggregate(group,k)) for k,group in groups.items())
        # Simulated diagnostics only; original WAPDA daily series stays private.
        daily.extend(dict(case=name,**r) for r in rows)
    notes=['Calibration-only screening; no validation-period candidate metrics and no automatic parameter selection.',
           'One-year initialization, terrain lapse rate, precipitation scaling and glacier forcing unchanged.',
           'End-of-day discharge retains historical scoring convention; daily mean shown separately pending WAPDA definition.',
           'Annual and monthly budgets include spin-up; metrics and figures exclude it.',
           'Independent snow-cover and terrain-forcing validation and longer spin-up remain outstanding.']
    atomic_json(folder/'summary.json',dict(status='SNOW_SCREEN_COMPLETE_REVIEW_REQUIRED',control=CONTROL,baseline={**BASE,**SNOW_BASE},changes=CASES,resources=resources,provenance=shared,cases=summary,notes=notes))
    for name,data in [('monthly.csv',monthly),('annual.csv',annual),('daily_simulated.csv',daily)]: write_csv(folder/name,data)
    files=[(folder/f,f) for f in ('summary.json','monthly.csv','annual.csv','daily_simulated.csv')]
    figs=folder/'figures';figs.mkdir(exist_ok=True)
    for key,ylabel in [('outlet_mean_m3s','Daily mean discharge (m³/s)'),('snow_storage_end_m3','Month-end snow water storage (km³)'),('snowmelt','Seasonal snowmelt (km³/month)'),('summer_snowmelt','Additional summer snowmelt (km³/month)'),('snowfall','Snowfall (km³/month)')]:
        fig,ax=plt.subplots(figsize=(9,5))
        for name in cases:
            v=[np.mean([r[key] for r in monthly if r['case']==name and r['period'][:4]>='2006' and int(r['period'][5:])==m]) for m in range(1,13)]
            ax.plot(range(1,13),np.array(v)/(1 if key=='outlet_mean_m3s' else 1e9),label=name,linewidth=2 if name==CONTROL else 1)
        if key=='outlet_mean_m3s': ax.plot(range(1,13),[float(np.mean([q for q,d in zip(obs,dates) if d.month==m])) for m in range(1,13)],'k--',label='Observed')
        ax.set(xlabel='Month',ylabel=ylabel,xticks=range(1,13));ax.grid(alpha=.25);ax.legend(fontsize=8,ncol=2);fig.tight_layout()
        for ext in ('png','pdf'):
            f=figs/(key+'.'+ext);fig.savefig(f,dpi=200);files.append((f,str(f.relative_to(folder))))
        plt.close(fig)
    # Compact comparison table retains all objective trade-offs, not an arbitrary score.
    table=[]
    keys=('nse','kge','bias_pct','april_june_bias_pct','may_bias_pct','june_bias_pct','july_august_bias_pct','annual_peak_abs_relative_error_pct','annual_peak_mean_abs_timing_error_days')
    for name,metrics in summary.items():
        for convention in ('end_of_day','daily_mean'):
            table.append(dict(case=name,discharge_definition=convention,**{k:metrics[convention][k] for k in keys},snow_storage_end_km3=metrics['balance']['snow_storage_end_m3']/1e9))
    write_csv(folder/'scores.csv',table);files.append((folder/'scores.csv','scores.csv'))
    for name in CASES: files.append((folder/name/'report.json',name+'/report.json'))
    return files


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--pilot',action='store_true');p.add_argument('--jobs',default='auto');p.add_argument('--worker-mib',type=int,default=parallel.DEFAULT_WORKER_MIB);args=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        repo=ROOT/'cwatm/source'
        require(subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()==CONFIG['cwatm_revision'],'Unexpected CWatM revision')
        require(not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'CWatM tracked source modified')
        g,year,_,prov=terrain.verify()
        # Do not silently regenerate the completed terrain forcing.
        require((terrain.FORCING/'report.json').is_file(),'Completed terrain forcing required')
        terrain.fine.checkpoint(terrain.FORCING,prov)
        expected={r['date']:float(r['expected_temperature_C']) for r in read_csv(terrain.FORCING/'expected_temperature.csv')}
        full=get_control(year,prov,expected)
        area=float(g['area'].sum())
        require(all(np.isclose(r['area_m2'],area,rtol=1e-5) for r in full),'T2 area mismatch')
        shared=dict(terrain_provenance=prov,forcing_report=sha(terrain.FORCING/'report.json'),control_report=sha(terrain.OUT/'historical'/CONTROL/'report.json'),implementation=sha(Path(__file__)))
        forcing=[(terrain.FORCING/'report.json','forcing/report.json'),(terrain.OUT/'historical'/CONTROL/'report.json','control/report.json')]
        # Two short independent jobs exercise the real concurrent CWatM path.
        pilot=OUT/'pilot';pilot.mkdir(exist_ok=True)
        end=dt.date(2006,1,7); pending_pilot={}
        def pilot_work(name,changes): return run(name,changes,pilot/name,end,year,shared,area,full)
        for name in PILOT_CASES:
            if (pilot/name/'report.json').is_file(): pilot_work(name,CASES[name])
            else: pending_pilot[name]=CASES[name]
        pilot_plan=parallel.plan(args.jobs,len(pending_pilot),args.worker_mib)
        print('Pilot worker plan:',asdict(pilot_plan),flush=True)
        # Preserve the original concurrent launch record when both pilots are cached.
        if pending_pilot:
            start=time.monotonic();parallel.run_batch(pending_pilot,pilot_work,pilot_plan)
            atomic_json(pilot/'resources.json',dict(plan=asdict(pilot_plan),batch_wall_seconds=time.monotonic()-start,case_elapsed_seconds={name:read_json(pilot/name/'report.json')['elapsed_seconds'] for name in PILOT_CASES}))
        if args.pilot:
            files=forcing+[(pilot/name/'report.json',name+'/report.json') for name in PILOT_CASES]
            if (pilot/'resources.json').is_file(): files.append((pilot/'resources.json','resources.json'))
            terrain.archive(pilot,'5min_snow_pilot.zip',files);return
        folder=OUT/'calibration';folder.mkdir(exist_ok=True)
        end=hydro.CALIBRATION_END; control=[r for r in full if r['date']<=str(end)]
        dates=hydro.dates_through(end); all_obs=hydro.observations(hydro.dates_through(hydro.LAST));hydro.verify_reference_observations(all_obs);obs=all_obs[:len(dates)]
        # Authenticate completed cases before dispatch; plan only missing jobs.
        cases={CONTROL:control}; pending={}
        def work(name,changes): return run(name,changes,folder/name,end,year,shared,area,control)
        for name,changes in CASES.items():
            if (folder/name/'report.json').is_file(): cases[name]=work(name,changes)
            else: pending[name]=changes
        resources=parallel.plan(args.jobs,len(pending),args.worker_mib)
        print('Worker plan:',asdict(resources),flush=True)
        start=time.monotonic();cases.update(parallel.run_batch(pending,work,resources))
        cases={name:cases[name] for name in (CONTROL,*CASES)}
        elapsed=time.monotonic()-start
        resource_report={**asdict(resources),'batch_wall_seconds':elapsed,'case_elapsed_seconds':{name:read_json(folder/name/'report.json')['elapsed_seconds'] for name in CASES}}
        terrain.archive(folder,'5min_snow_review.zip',forcing+report(cases,folder,resource_report,shared,obs,dates))

if __name__=='__main__': main()
