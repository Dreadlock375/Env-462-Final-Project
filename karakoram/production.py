"""Frozen v0.2.5 fine-grid historical production, independent of screening runs.

Reuse the tested remap, terrain, replay and diagnostic numerical routines. No
calibration search, legacy hydrology results, or diagnostic case is required.
Keep original experimental inputs/results intact and authenticate every cache.
"""
from __future__ import annotations
import argparse
from contextlib import ExitStack
import hashlib
from pathlib import Path
import fcntl
import shutil
import subprocess
import time
import numpy as np
from .common import ROOT, CONFIG, DAYS, OBS, require, sha, read_json, read_csv, write_csv, atomic_json
from . import fine_historical as fine, terrain, refinement as ref, final_validation as validation
from . import diagnostics as diag, hydrology as hydro, snow, parallel, coupling, acquire_climate as acquire

OUT = ROOT/'results/5min/production'
REPLAY = validation.REPLAY
REFERENCE_PATH = ROOT/'config/production_5min_reference.json'
REFERENCE = read_json(REFERENCE_PATH)
PARAMS = REFERENCE['parameters']
RUN_FILES = ('settings.ini','budget_daily.csv','discharge_daily.csv')
REPORT_FILES = ('daily_paired.csv','scores.csv','annual_peaks.csv','monthly.csv','annual.csv','summary.json')


def series_digest(values):
    a=np.asarray(values,dtype='<f8')
    require(a.ndim==1 and np.isfinite(a).all(),'Invalid daily reference series')
    return hashlib.sha256(a.tobytes()).hexdigest()


def source_provenance(year):
    """Same terrain provenance schema as the validated forcing, without old results."""
    manifest=ROOT/'config/spatial_5min_manifest.json'
    actual=dict(climate=sha(fine.METEO/'report.json'),glacier=sha(fine.MAPS/'report.json'),
                routing=sha(fine.ROUTING/'report.json'),observations=sha(OBS/'report.json'),
                template=sha(ROOT/'config/cwatm.ini.template'),revision=CONFIG['cwatm_revision'],landcover_year=year)
    return dict(frozen=actual,static_manifest=sha(manifest),geopotential=sha(acquire.STATIC),
                geopotential_manifest=sha(acquire.STATIC.with_suffix('.request.json')),native=sha(fine.NATIVE),
                implementation=sha(Path(terrain.__file__)),diagnostics=sha(Path(diag.__file__)),
                runner=sha(ROOT/'run_cwatm.sh'),lapse_K_per_m=terrain.LAPSE)


def authenticate_inputs(folder, expected):
    """Authenticate an exact, complete expected file manifest."""
    for name,digest in expected.items():
        require(Path(name).name==name and sha(folder/name)==digest,'Input/output checksum differs: '+str(folder/name))


def prepare_replay():
    sources=ref.replay_sources()
    source_hashes={n:sha(p) for n,(p,_,_) in sources.items()}
    inputs=dict(source_sha256=source_hashes,implementation=fine.fingerprint(ref.replay_file,ref.replay_source,ref.dates_between),start=str(ref.START),end=str(hydro.LAST))
    if REPLAY.exists():
        report=read_json(REPLAY/'report.json')
        if sha(REPLAY/'report.json')==REFERENCE['replay_report_sha256']:
            require(source_hashes==REFERENCE['replay_source_sha256'],'Validated replay source inputs changed; preserve replay before rebuilding')
            require(report['outputs']==REFERENCE['replay_output_sha256'],'Validated replay manifest differs')
            authenticate_inputs(REPLAY,report['outputs'])
            print('Reusing authenticated validation replay:',REPLAY,flush=True)
        else:
            require(set(report['outputs'])==set(sources),'Incomplete production replay manifest')
            fine.checkpoint(REPLAY,inputs)
    else:
        with fine.staging(REPLAY) as stage, validation.full_replay_end():
            for n,(p,v,annual) in sources.items():
                print('Preparing production replay:',n,flush=True)
                ref.replay_file(p,stage/n,v,annual)
            fine.finish(stage,inputs,status='PRODUCTION_SYNTHETIC_INITIALIZATION_VERIFIED',start=str(ref.START),end=str(hydro.LAST),note='2001–2004 replay 2005–2008, actual 2005–2019 unchanged.')
    return sha(REPLAY/'report.json')


def settings(folder,year):
    require(PARAMS==validation.PARAMS,'Frozen parameter configuration differs')
    text=terrain.corrected_settings(folder,hydro.LAST,PARAMS,year)
    for name,(path,_,_) in ref.replay_sources().items():
        require(str(path) in text,'Missing replay path: '+name)
        text=text.replace(str(path),str(REPLAY/name))
    text=hydro.replace_setting(text,'StepStart',ref.START.strftime('%d/%m/%Y'))
    require('SpinUp = 01/01/2006' in text and 'usemeteodownscaling = False' in text and 'TemperatureLapseRate = 0.0065' in text,'Unexpected initialization or meteorological settings')
    return text


def verify_runtime_inputs(rows,g,year):
    """Independent basin-volume check against actual encoded forcing fields."""
    from netCDF4 import Dataset
    from .glaciers import dates
    sources=ref.replay_sources(); y,x=g['y'],g['x']; area=g['area']
    days=ref.dates_between(ref.START,hydro.LAST)
    require(len(rows)==len(days),'Incomplete runtime inputs')
    with ExitStack() as stack:
        ds={v:stack.enter_context(Dataset(REPLAY/n)) for n,(_,v,_) in sources.items()}
        cover=ds[coupling.VARIABLES['cover']]
        years=[d.year for d in dates(cover['time'])]
        cf=fine.numeric(cover[coupling.VARIABLES['cover']][years.index(year)])[g['ij'][:,0],g['ij'][:,1]]
        require(np.all((cf>=0)&(cf<=1)),'Invalid glacier cover')
        land=area*(1-cf)
        variables={'precipitation':'pr','temperature_C':'tas','glacier_melt':coupling.VARIABLES['melt'],'glacier_rain':coupling.VARIABLES['rain']}
        for v in variables.values():
            require(dates(ds[v]['time'])==days and np.array_equal(ds[v]['lat'][:],g['lat']) and np.array_equal(ds[v]['lon'][:],g['lon']),'Replay grid/date mismatch: '+v)
        maximum={k:0. for k in variables}
        for i in range(0,len(days),fine.CHUNK):
            j=min(i+fine.CHUNK,len(days))
            for k,v in variables.items():
                a=fine.numeric(ds[v][v][i:j])[:,y,x]
                if k=='precipitation': target=(a*land).sum(axis=1)*float(PARAMS['precipitation_coversion'])
                elif k=='temperature_C': target=np.average(a,weights=area,axis=1)-273.15
                else: target=a.sum(axis=1)
                actual=np.array([r[k] for r in rows[i:j]])
                maximum[k]=max(maximum[k],float(np.max(abs(actual-target))))
                require(np.allclose(actual,target,rtol=2e-6 if k=='precipitation' else 1e-10,atol=.001 if k=='temperature_C' else .01),'Runtime input differs from encoded forcing: '+k+' near '+str(days[i]))
        require(np.allclose([r['non_glacier_area_m2'] for r in rows],land.sum(),rtol=1e-7,atol=.01),'Runtime non-glacier area differs')
    return maximum


def run(g,year,provenance,replay_hash):
    folder=OUT/'run'; text=settings(folder,year)
    inputs=dict(parameters=PARAMS,terrain=provenance,terrain_report=sha(terrain.FORCING/'report.json'),replay_report=replay_hash,
                reference=sha(REFERENCE_PATH),implementation=sha(Path(__file__)),
                start=str(ref.START),end=str(hydro.LAST))
    if (folder/'report.json').is_file():
        report=read_json(folder/'report.json')
        require(report['inputs']==inputs and (folder/'settings.ini').read_text()==text,'Production checkpoint differs; preserve it before rerunning')
        require(set(report['outputs'])==set(RUN_FILES),'Incomplete production output manifest')
        authenticate_inputs(folder,report['outputs']); elapsed=report['elapsed_seconds']
    else:
        failed=folder.with_name('run.failed')
        if folder.exists():
            if failed.exists(): shutil.rmtree(failed)
            folder.rename(failed)
        folder.mkdir(parents=True); (folder/'settings.ini').write_text(text)
        print('Running frozen v0.2.5 production:',folder/'run.log',flush=True); start=time.monotonic()
        with (folder/'run.log').open('w') as log:
            proc=subprocess.run(validation.command(folder),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=parallel.child_env())
        require(proc.returncode==0,'Production run failed: '+str(folder/'run.log'))
        elapsed=time.monotonic()-start
    rows=diag.validate_rows(read_csv(folder/'budget_daily.csv'),ref.dates_between(ref.START,hydro.LAST),float(g['area'].sum()))
    require(len(rows)==REFERENCE['simulation_days'],'Unexpected production day count')
    expected=verify_runtime_inputs(rows,g,year)
    evaluation=[r for r in rows if r['date']>=str(hydro.FIRST)]
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(hydro.LAST))
    require(np.allclose(q,[r['outlet_end_m3s'] for r in evaluation],rtol=1e-5,atol=.05),'Reported outlet discharge differs')
    balance=snow.balance_checks(rows)
    atomic_json(folder/'report.json',dict(inputs=inputs,outputs={n:sha(folder/n) for n in RUN_FILES},days=len(rows),elapsed_seconds=elapsed,runtime_max_abs=expected,balance=balance))
    failed=folder.with_name('run.failed')
    if failed.exists(): shutil.rmtree(failed)
    return rows


def evaluate(rows,dates,obs,provenance):
    ev=[r for r in rows if r['date']>=str(hydro.FIRST)]
    require([r['date'] for r in ev]==[str(d) for d in dates] and len(ev)==REFERENCE['days'],'Evaluation dates differ')
    series={'end_of_day':np.array([r['outlet_end_m3s'] for r in ev]),'daily_mean':np.array([r['outlet_m3']/diag.SEC for r in ev])}
    hashes={k+'_m3s':series_digest(v) for k,v in series.items()}
    reference_match=hashes==REFERENCE['daily_series_sha256']
    inputs_match=provenance==REFERENCE['terrain_provenance'] and sha(terrain.FORCING/'report.json')==REFERENCE['terrain_report_sha256'] and read_json(REPLAY/'report.json')['outputs']==REFERENCE['replay_output_sha256']
    cal=np.array([d<=hydro.CALIBRATION_END for d in dates]); periods={'calibration':cal,'validation':~cal,'full':np.ones(len(cal),dtype=bool)}
    scores={}; table=[]; peaks=[]; budgets={}; targets={}; metrics_match=True
    for period,mask in periods.items():
        ds=[d for d,m in zip(dates,mask) if m]; scores[period]={}
        for convention,s in series.items():
            m=validation.period_metrics(s[mask],obs[mask],ds); scores[period][convention]=m
            table.append(dict(period=period,discharge_definition=convention,**{k:m[k] for k in validation.METRICS}))
            peaks.extend(dict(period=period,discharge_definition=convention,**p) for p in m['annual_peaks'])
            metrics_match &= all(np.isclose(m[k],v,rtol=1e-10,atol=1e-8) for k,v in REFERENCE['metrics'][period][convention].items())
        budgets[period]=snow.balance_checks([r for r,m in zip(ev,mask) if m])
        m=scores[period]['end_of_day']; targets[period]={k:bool(m[k]>=v if k in ('nse','kge') else abs(m[k])<=v) for k,v in REFERENCE['targets'].items()}
    write_csv(OUT/'scores.csv',table); write_csv(OUT/'annual_peaks.csv',peaks)
    write_csv(OUT/'daily_paired.csv',[dict(date=str(d),period='calibration' if c else 'validation',observed_m3s=float(o),end_of_day_m3s=float(e),daily_mean_m3s=float(m)) for d,c,o,e,m in zip(dates,cal,obs,series['end_of_day'],series['daily_mean'])])
    for width,name in [(7,'monthly.csv'),(4,'annual.csv')]:
        groups={}
        for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
        write_csv(OUT/name,[diag.aggregate(v,k) for k,v in groups.items()])
    exact=bool(reference_match and inputs_match and metrics_match)
    summary=dict(status='PRODUCTION_REFERENCE_MATCH' if exact else 'PRODUCTION_COMPLETE_REFERENCE_DIFFERS',version=REFERENCE['version'],candidate=REFERENCE['candidate'],parameters=PARAMS,primary='end_of_day',alternative='daily_mean',scores=scores,targets=REFERENCE['targets'],target_results=targets,budgets=budgets,reference_match=dict(daily=reference_match,inputs=inputs_match,metrics=bool(metrics_match)),daily_series_sha256=hashes,raw_output_reference_match={k:sha(OUT/'run'/k)==v for k,v in REFERENCE['simulation_output_sha256'].items()},run_report_sha256=sha(OUT/'run/report.json'),observation_fingerprint=REFERENCE['observation_fingerprint'],notes=REFERENCE['notes'])
    atomic_json(OUT/'summary.json',summary)
    atomic_json(OUT/'report.json',dict(status=summary['status'],outputs={n:sha(OUT/n) for n in REPORT_FILES},run_report_sha256=summary['run_report_sha256']))
    terrain.archive(OUT,'5min_production_review.zip',[(OUT/n,n) for n in (*REPORT_FILES,'report.json','run/report.json')])
    print(summary['status'],flush=True)
    return exact


def verify_release():
    """Local release gate: independently verify the frozen paired series and figures."""
    report=read_json(OUT/'report.json'); summary=read_json(OUT/'summary.json')
    require(set(report['outputs'])==set(REPORT_FILES),'Incomplete production report manifest')
    authenticate_inputs(OUT,report['outputs'])
    require(report['status']==summary['status']=='PRODUCTION_REFERENCE_MATCH' and all(summary['reference_match'].values()),'Production reference has not matched')
    require(summary['version']==REFERENCE['version'] and summary['parameters']==PARAMS,'Production version or parameters differ')
    run_report=read_json(OUT/'run/report.json')
    require(sha(OUT/'run/report.json')==report['run_report_sha256']==summary['run_report_sha256'],'Run report changed')
    require(set(run_report['outputs'])==set(RUN_FILES),'Incomplete production run manifest')
    authenticate_inputs(OUT/'run',run_report['outputs'])
    paired=read_csv(OUT/'daily_paired.csv'); dates,obs=validation.observed_series()
    require([r['date'] for r in paired]==[str(d) for d in dates],'Release dates differ')
    require(np.array_equal(obs,[float(r['observed_m3s']) for r in paired]),'Release observations differ')
    for k,digest in REFERENCE['daily_series_sha256'].items():
        require(series_digest([float(r[k]) for r in paired])==digest,'Release daily reference differs: '+k)
    figures={}; groups=('observations','hydrology','calibration','basin','glaciers','climate')
    for group in groups:
        manifest=OUT/'figures'/group/'figure_manifest.json'; m=read_json(manifest)
        require(m['resolution']=='5min' and m['status'] in ('complete','complete_with_notes') and bool(m['figures']),'Incomplete production figures: '+group)
        require(set(m['figures'])==set(m['output_sha256']),'Incomplete figure checksums: '+group)
        for name,digest in {**m['inputs_sha256'],**m['output_sha256']}.items():
            p=(ROOT/name).resolve()
            require(p.is_relative_to(ROOT) and sha(p)==digest,'Figure dependency changed: '+name)
        require(all((ROOT/name).resolve().is_relative_to(manifest.parent.resolve()) for name in m['figures']),'Figure outside production group')
        if group in ('hydrology','calibration'):
            require(m['inputs_sha256'].get(str((OUT/'summary.json').relative_to(ROOT)))==sha(OUT/'summary.json'),'Figure uses stale model results')
        figures[group]=dict(manifest_sha256=sha(manifest),files=len(m['figures']))
    path=OUT/'release_check.json'
    atomic_json(path,dict(status='V0_2_5_PRODUCTION_RELEASE_CHECK_PASSED',version=REFERENCE['version'],candidate=REFERENCE['candidate'],daily_series_sha256=REFERENCE['daily_series_sha256'],reference_match=summary['reference_match'],run_report_sha256=sha(OUT/'run/report.json'),figure_groups=figures,notes=REFERENCE['notes']))
    terrain.archive(OUT,'5min_production_release_check.zip',[(path,'release_check.json')])
    print('V0_2_5_PRODUCTION_RELEASE_CHECK_PASSED',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);mode=p.add_mutually_exclusive_group();mode.add_argument('--require-reference-match',action='store_true');mode.add_argument('--verify-release',action='store_true');args=p.parse_args()
    if args.verify_release: return verify_release()
    OUT.mkdir(parents=True,exist_ok=True)
    lockpath=ROOT/'results/diagnostics/.diagnostics.lock';lockpath.parent.mkdir(parents=True,exist_ok=True)
    with lockpath.open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        repo=ROOT/'cwatm/source'
        require(subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()==CONFIG['cwatm_revision'],'Unexpected CWatM revision')
        require(not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'CWatM tracked source modified')
        from .setup_inputs import verify_static5
        verify_static5(fine.STATIC,read_json(ROOT/'config/spatial_5min_manifest.json'))
        g=fine.grid();year=fine.landcover_year();dates,obs=validation.observed_series()
        require(fine.checkpoint(fine.METEO,fine.climate_inputs()) is not None,'Fine climate not prepared')
        require(fine.checkpoint(fine.MAPS,fine.glacier_inputs()) is not None,'Fine glacier forcing not prepared')
        acquire.acquire_static(); provenance=source_provenance(year)
        terrain.prepare(g,provenance)
        replay_hash=prepare_replay()
        rows=run(g,year,provenance,replay_hash)
        exact=evaluate(rows,dates,obs,provenance)
        if args.require_reference_match: require(exact,'Production reference differs; inspect private review archive before publishing')

if __name__=='__main__': main()
