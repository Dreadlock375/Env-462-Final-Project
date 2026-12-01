"""Private WAPDA review and frozen 5-minute candidate validation.

No calibration or parameter selection takes place here. The extended run
replays exactly the selected candidate's initialization and checks its entire
pre-2013 trajectory before evaluating the historical holdout. Raw observations
are exported only to ignored local review files; never publish those archives.
"""
from __future__ import annotations
import argparse
from contextlib import contextmanager
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np
from . import refinement as ref, snow, terrain, diagnostics as diag, hydrology as hydro, parallel
from .common import ROOT, CONFIG, DAYS, OBS, require, sha, read_json, read_csv, write_csv, atomic_json

OUT = ROOT/'results/diagnostics/final_validation'
REPLAY = terrain.fine.FINE/'climate_spinup_validation'
CANDIDATE = 'L_C5_p725'
PARAMS = ref.params('0.005','-1.0','0.725')
# Frozen before inspecting the extended validation trajectory. These are the
# checksums of the user's completed, calibration-only refinement review.
REFERENCE = {
    'summary.json':'19f3c7d092f9ac0c704194aca2c731a63af0bd8df218448770099317a5130898',
    'daily_simulated.csv':'b98f94649c505743910240c65ff8ec0be223c059162d4559ebbd7707d773f0f5',
    'scores.csv':'768922e833d8ce8ff20c975b0d090aa497403789935188aa70a31499168c3ddd',
    'cases/'+CANDIDATE+'/report.json':'7dd7629eb9cfbce7dc7a57db7ba1609f16143a3230e3ea4ee4289f1cb38cb250',
}
REPLAY_REFERENCE = '47b4e8607c414a6c50d997dced0521f46960644229ce5a6d01206d38096758f4'
METRICS = ('nse','kge','bias_pct','rmse_m3s','april_june_bias_pct','may_bias_pct',
           'june_bias_pct','july_august_bias_pct','annual_peak_abs_relative_error_pct',
           'annual_peak_mean_abs_timing_error_days')


def period_metrics(s, o, dates):
    m=hydro.metrics(s,o,dates)
    for label,months in [('april_june',{4,5,6}),('may',{5}),('june',{6}),('july_august',{7,8})]:
        m[label+'_bias_pct']=snow.monthly_bias(np.asarray(s),np.asarray(o),dates,months)
    return m


def observed_series():
    dates=hydro.dates_through(hydro.LAST)
    # The existing reference hash authenticates the 5113 daily values actually
    # used by both historical models. Do not distribute unneeded 2020–2024 data.
    obs=hydro.observations(dates); hydro.verify_reference_observations(obs)
    return dates,obs


def review_calibration(dates,obs):
    for name,digest in REFERENCE.items():
        require(sha(ref.OUT/name)==digest,'Frozen refinement review differs: '+name)
    summary=read_json(ref.OUT/'summary.json')
    require(summary['parameters'][CANDIDATE]==PARAMS,'Frozen candidate parameters differ')
    require(sha(ref.REPLAY/'report.json')==REPLAY_REFERENCE,'Frozen initialization differs')
    cal_dates=[d for d in dates if d<=hydro.CALIBRATION_END]; cal_obs=obs[:len(cal_dates)]
    groups={}
    for row in read_csv(ref.OUT/'daily_simulated.csv'):
        groups.setdefault(row['case'],[]).append(row)
    require(set(groups)==set(summary['cases']),'Refinement case set differs')
    scores=[]
    for name,rows in groups.items():
        require([r['date'] for r in rows]==[str(d) for d in cal_dates],'Calibration dates differ: '+name)
        for convention,col in [('end_of_day','outlet_end_m3s'),('daily_mean','outlet_mean_m3s')]:
            m=period_metrics([float(r[col]) for r in rows],cal_obs,cal_dates)
            old=summary['cases'][name][convention]
            require(all(np.isclose(m[k],old[k],rtol=1e-10,atol=1e-9) for k in METRICS),
                    'Independent calibration score differs: '+name+' '+convention)
            scores.append(dict(case=name,discharge_definition=convention,**{k:m[k] for k in METRICS}))
    write_csv(OUT/'calibration_scores_verified.csv',scores)
    write_csv(OUT/'observed_daily.csv',[dict(date=str(d),discharge_m3s=float(q),
              period='calibration' if d<=hydro.CALIBRATION_END else 'validation') for d,q in zip(dates,obs)])
    manifest=dict(status='PRIVATE_OBSERVATION_REVIEW_VERIFIED',station='Indus at Besham Qila',
        units='m3/s',days=len(dates),observation_report_sha256=sha(OBS/'report.json'),
        reference=read_json(ROOT/'reference/observation_fingerprint.json'),
        calibration_review=REFERENCE,observed_daily_sha256=sha(OUT/'observed_daily.csv'),
        verified_case_conventions=len(scores),note='Private WAPDA data; do not commit or attach to public releases. Daily measurement averaging convention remains unconfirmed.')
    atomic_json(OUT/'observation_review.json',manifest)
    print('Verified calibration scores for',len(scores),'case/convention pairs; private observations exported.',flush=True)
    return summary,manifest


@contextmanager
def full_replay_end():
    # The frozen refinement module hard-codes its calibration end. Reuse the
    # tested replay encoder with a scoped endpoint override in this single
    # controller (not in a worker). Preserve its source bytes and old cache.
    original=ref.END
    try:
        ref.END=hydro.LAST
        yield
    finally:
        ref.END=original


def prepare_replay(shared):
    sources=ref.replay_sources()
    inputs=dict(shared=shared,source_sha256={n:sha(p) for n,(p,_,_) in sources.items()},
                previous_replay=REPLAY_REFERENCE,end=str(hydro.LAST),implementation=sha(Path(__file__)))
    if not terrain.fine.checkpoint(REPLAY,inputs):
        with terrain.fine.staging(REPLAY) as stage:
            with full_replay_end():
                for n,(p,v,annual) in sources.items():
                    print('Preparing full historical initialization forcing:',n,flush=True)
                    ref.replay_file(p,stage/n,v,annual)
            terrain.fine.finish(stage,inputs,status='FULL_HISTORICAL_SYNTHETIC_INITIALIZATION_VERIFIED',
                start=str(ref.START),end=str(hydro.LAST),note='2001–2004 replay 2005–2008; actual historical forcing unchanged 2005–2019. Not independent prehistory.')
    return sha(REPLAY/'report.json')


def settings(folder,year):
    text=terrain.corrected_settings(folder,hydro.LAST,PARAMS,year)
    for name,(path,_,_) in ref.replay_sources().items():
        require(str(path) in text,'Missing replay forcing: '+name)
        text=text.replace(str(path),str(REPLAY/name))
    return hydro.replace_setting(text,'StepStart',ref.START.strftime('%d/%m/%Y'))


def command(folder):
    code=('import sys; sys.path.insert(0, sys.argv.pop(1)); '
          'from karakoram import diagnostics as d, refinement as r, hydrology as h; '
          'd.DAYS=r.dates_between(r.START,h.LAST); d.runtime()')
    shell='set -e; export PYTHONPYCACHEPREFIX="$1/runtime/python-cache"; source "$1/miniforge3/etc/profile.d/conda.sh"; conda activate "$1/miniforge3/envs/cwatm_env"; cd "$1/cwatm/source"; exec python -c "$2" "$1" "$3"'
    return ['bash','-c',shell,'validation',str(ROOT),code,str(folder/'settings.ini')]


def compare_prefix(rows,prior):
    require(len(rows)>=len(prior) and prior,'Incomplete calibration trajectory')
    require([r['date'] for r in rows[:len(prior)]]==[r['date'] for r in prior],'Calibration trajectory dates differ')
    maximum={}
    for key in prior[0]:
        if key=='date': continue
        a=np.asarray([r[key] for r in rows[:len(prior)]]); b=np.asarray([r[key] for r in prior])
        maximum[key]=float(np.max(abs(a-b)))
        require(np.allclose(a,b,rtol=1e-10,atol=.01 if key.endswith('_m3') or key in diag.LAND_FLUX or key in ('glacier_melt','glacier_rain','routing_in','channel_et','outlet_m3') else 1e-7),
                'Frozen calibration trajectory differs: '+key)
    return maximum


def verify_prior(shared,control,area,year):
    folder=ref.OUT/'cases'/CANDIDATE
    report=read_json(folder/'report.json')
    require(report['inputs']==dict(shared=shared,parameters=PARAMS,start=str(ref.START),end=str(hydro.CALIBRATION_END),replay_report=REPLAY_REFERENCE),'Frozen candidate provenance differs')
    require((folder/'settings.ini').read_text()==ref.settings(folder,PARAMS,year,True),'Frozen settings differ')
    require(set(report['outputs'])=={'settings.ini','budget_daily.csv','discharge_daily.csv'},'Incomplete frozen output manifest')
    for name,digest in report['outputs'].items(): require(sha(folder/name)==digest,'Frozen candidate output changed: '+name)
    prior,_=ref.check_rows(folder,[r for r in control if r['date']<=str(hydro.CALIBRATION_END)],PARAMS,True,area)
    return prior


def run(year,shared,area,control,prior,replay_hash):
    folder=OUT/'run'; text=settings(folder,year)
    inputs=dict(candidate=CANDIDATE,parameters=PARAMS,shared=shared,replay_report=replay_hash,
                implementation=sha(Path(__file__)),start=str(ref.START),end=str(hydro.LAST))
    names=('settings.ini','budget_daily.csv','discharge_daily.csv')
    if (folder/'report.json').is_file():
        report=read_json(folder/'report.json')
        require(report['inputs']==inputs and (folder/'settings.ini').read_text()==text,'Final validation checkpoint differs')
        require(set(report['outputs'])==set(names),'Incomplete validation checkpoint')
        for name,digest in report['outputs'].items(): require(sha(folder/name)==digest,'Final validation output changed: '+name)
        elapsed=report['elapsed_seconds']
    else:
        failed=folder.with_name('run.failed')
        if folder.exists():
            if failed.exists(): shutil.rmtree(failed)
            folder.rename(failed)
        folder.mkdir(parents=True); (folder/'settings.ini').write_text(text)
        print('Running frozen candidate:',folder/'run.log',flush=True); start=time.monotonic()
        with (folder/'run.log').open('w') as log:
            p=subprocess.run(command(folder),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=parallel.child_env())
        require(p.returncode==0,'Final validation failed: '+str(folder/'run.log'))
        elapsed=time.monotonic()-start
    days=ref.dates_between(ref.START,hydro.LAST)
    rows=diag.validate_rows(read_csv(folder/'budget_daily.csv'),days,area)
    with full_replay_end(): expected=ref.expected_rows(control,PARAMS,True)
    ref.check_inputs(rows,expected)
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(hydro.LAST))
    evaluated=[r for r in rows if r['date']>=str(hydro.FIRST)]
    require(np.allclose(q,[r['outlet_end_m3s'] for r in evaluated],rtol=1e-5,atol=.05),'Reported discharge differs')
    prefix=compare_prefix(rows,prior); balance=snow.balance_checks(rows)
    atomic_json(folder/'report.json',dict(inputs=inputs,outputs={n:sha(folder/n) for n in names},days=len(rows),elapsed_seconds=elapsed,calibration_prefix_max_abs=prefix,balance=balance))
    failed=folder.with_name('run.failed')
    if failed.exists(): shutil.rmtree(failed)
    return rows


def report(rows,dates,obs,manifest,prior_summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    ev=[r for r in rows if r['date']>=str(hydro.FIRST)]
    require([r['date'] for r in ev]==[str(d) for d in dates],'Final evaluation dates differ')
    series={'end_of_day':np.array([r['outlet_end_m3s'] for r in ev]),'daily_mean':np.array([r['outlet_m3']/diag.SEC for r in ev])}
    cal=np.array([d<=hydro.CALIBRATION_END for d in dates]); periods={'calibration':cal,'validation':~cal,'full':np.ones(len(cal),dtype=bool)}
    scores={}; table=[]; peaks=[]; budgets={}; target_results={}
    for period,mask in periods.items():
        ds=[d for d,m in zip(dates,mask) if m]; scores[period]={}
        for convention,s in series.items():
            m=period_metrics(s[mask],obs[mask],ds); scores[period][convention]=m
            table.append(dict(period=period,discharge_definition=convention,**{k:m[k] for k in METRICS}))
            peaks.extend(dict(period=period,discharge_definition=convention,**p) for p in m['annual_peaks'])
            if period=='calibration':
                old=prior_summary['cases'][CANDIDATE][convention]
                require(all(np.isclose(m[k],old[k],rtol=1e-8,atol=1e-6) for k in METRICS),'Calibration metrics changed')
        budgets[period]=snow.balance_checks([r for r,m in zip(ev,mask) if m])
        m=scores[period]['end_of_day']; target_results[period]={k:bool(m[k]>=v if k in ('nse','kge') else abs(m[k])<=v) for k,v in ref.TARGETS.items()}
    write_csv(OUT/'scores.csv',table); write_csv(OUT/'annual_peaks.csv',peaks)
    write_csv(OUT/'daily_paired.csv',[dict(date=str(d),period='calibration' if c else 'validation',observed_m3s=float(o),end_of_day_m3s=float(e),daily_mean_m3s=float(m)) for d,c,o,e,m in zip(dates,cal,obs,series['end_of_day'],series['daily_mean'])])
    for width,name in [(7,'monthly.csv'),(4,'annual.csv')]:
        groups={}
        for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
        write_csv(OUT/name,[diag.aggregate(v,k) for k,v in groups.items()])
    summary=dict(status='FROZEN_CANDIDATE_VALIDATION_COMPLETE_REVIEW_REQUIRED',candidate=CANDIDATE,parameters=PARAMS,
        primary='end_of_day',alternative='daily_mean',scores=scores,targets=ref.TARGETS,target_results=target_results,budgets=budgets,
        run_report_sha256=sha(OUT/'run/report.json'),observation_review_sha256=sha(OUT/'observation_review.json'),notes=[
        'No parameters selected or adjusted using validation results.', '2013–2019 is a temporal holdout for this candidate, but was previously examined for earlier models; not a pristine independent test.',
        'Synthetic 2001–2004 replay of 2005–2008; no genuine pre-2005 forcing.', 'WAPDA daily reporting convention unconfirmed; retain original scoring convention and report daily means separately.',
        'Snow-cover, terrain forcing, glacier routing and transient geometry are not independently validated.', '2020–2024 observations not evaluated because forcing ends in 2019.', 'Private observation data: do not distribute publicly.'])
    atomic_json(OUT/'summary.json',summary)
    figs=OUT/'figures'; figs.mkdir(exist_ok=True); files=[]
    def save(fig,name):
        fig.tight_layout()
        for ext in ('png','pdf'):
            p=figs/(name+'.'+ext); fig.savefig(p,dpi=200); files.append((p,str(p.relative_to(OUT))))
        plt.close(fig)
    for period in ('calibration','validation'):
        mask=periods[period]; ds=[d for d,m in zip(dates,mask) if m]; o=obs[mask]
        fig,ax=plt.subplots(figsize=(12,4)); ax.plot(ds,o,'k',lw=.8,label='Observed'); ax.plot(ds,series['end_of_day'][mask],lw=.8,label='Simulated (end of day)'); ax.set(ylabel='Discharge (m³/s)',title=period.title()); ax.legend(); save(fig,period+'_hydrograph')
        fig,ax=plt.subplots(figsize=(8,4)); months=np.array([d.month for d in ds]); ax.plot(range(1,13),[o[months==i].mean() for i in range(1,13)],'k--',label='Observed')
        for convention,s in series.items(): ax.plot(range(1,13),[s[mask][months==i].mean() for i in range(1,13)],label=convention)
        ax.set(xlabel='Month',ylabel='Discharge (m³/s)',xticks=range(1,13)); ax.legend(); save(fig,period+'_climatology')
    fig,ax=plt.subplots(figsize=(9,4)); p=scores['full']['end_of_day']['annual_peaks']; ax.plot([r['year'] for r in p],[r['observed_m3s'] for r in p],'ko-',label='Observed'); ax.plot([r['year'] for r in p],[r['simulated_m3s'] for r in p],'o-',label='Simulated'); ax.axvline(2012.5,ls='--',color='grey'); ax.set(xlabel='Year',ylabel='Annual maximum (m³/s)'); ax.legend(); save(fig,'annual_peaks')
    files.extend((OUT/f,f) for f in ('summary.json','observation_review.json','observed_daily.csv','calibration_scores_verified.csv','scores.csv','annual_peaks.csv','daily_paired.csv','monthly.csv','annual.csv'))
    files.extend([(ref.OUT/'daily_simulated.csv','refinement/daily_simulated.csv'),(ref.OUT/'summary.json','refinement/summary.json'),(OUT/'run/report.json','run/report.json'),(REPLAY/'report.json','spinup/forcing_report.json')])
    terrain.archive(OUT,'5min_final_validation_review.zip',files)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--observations-only',action='store_true',help='Export private observed values and independently verified refinement scores; no CWatM run')
    args=parser.parse_args(); OUT.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        dates,obs=observed_series(); prior_summary,manifest=review_calibration(dates,obs)
        if args.observations_only:
            terrain.archive(OUT,'5min_refinement_observed_review.zip',[(OUT/f,f) for f in ('observed_daily.csv','observation_review.json','calibration_scores_verified.csv')]); return
        repo=ROOT/'cwatm/source'
        require(subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()==CONFIG['cwatm_revision'],'Unexpected CWatM revision')
        require(not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'CWatM tracked source modified')
        g,year,_,prov=terrain.verify(); terrain.fine.checkpoint(terrain.FORCING,prov)
        expected={r['date']:float(r['expected_temperature_C']) for r in read_csv(terrain.FORCING/'expected_temperature.csv')}
        control=snow.get_control(year,prov,expected); area=float(g['area'].sum())
        snow_shared=dict(terrain_provenance=prov,forcing_report=sha(terrain.FORCING/'report.json'),control_report=sha(terrain.OUT/'historical'/snow.CONTROL/'report.json'),implementation=sha(Path(snow.__file__)))
        shared=dict(snow=snow_shared,s4_report=sha(snow.OUT/'calibration'/ref.S4/'report.json'),scheduler=sha(Path(parallel.__file__)),implementation=sha(Path(ref.__file__)))
        require(shared==prior_summary['provenance'],'Frozen refinement provenance differs')
        prior=verify_prior(shared,control,area,year)
        replay_hash=prepare_replay(shared)
        rows=run(year,shared,area,control,prior,replay_hash)
        report(rows,dates,obs,manifest,prior_summary)

if __name__=='__main__': main()
