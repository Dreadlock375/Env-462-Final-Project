"""Consolidated fine-grid snow, precipitation and initialization screening.

Only 2006–2012 scores drive the screening. The synthetic 2001–2004 replay
is an initialization sensitivity test, not reconstructed historical weather.
Frozen inputs, older reports and their producing modules are never modified.
"""
from __future__ import annotations
import argparse
from dataclasses import asdict
import datetime as dt
from decimal import Decimal
import fcntl
from pathlib import Path
import shutil
import subprocess
import time
import numpy as np
from . import snow, terrain, diagnostics as diag, hydrology as hydro, parallel, coupling
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, read_csv, write_csv, atomic_json

OUT = ROOT/'results/diagnostics/refinement'
REPLAY = terrain.fine.FINE/'climate_spinup_replay'
END = hydro.CALIBRATION_END
START = dt.date(2001,1,1)
S4 = 'S4_threshold_minus1'
P70 = '0.70'
COMBINED = {
    'C1':('0.005','0.0'), 'C2':('0.006','0.0'),
    'C3':('0.005','-0.5'), 'C4':('0.006','-0.5'),
    'C5':('0.005','-1.0'), 'C6':('0.006','-1.0'),
}
P_LEVELS = ('0.675','0.725','0.750')
# These are screening targets, not universal criteria or a final calibration.
TARGETS = dict(nse=.80,kge=.85,bias_pct=5.,april_june_bias_pct=20.,
               july_august_bias_pct=10.,annual_peak_abs_relative_error_pct=10.,
               annual_peak_mean_abs_timing_error_days=10.)


def params(coef,threshold,p=P70):
    return {**snow.BASE,**snow.SNOW_BASE,'SnowMeltCoef':coef,'TempMelt':threshold,
            'precipitation_coversion':str(Decimal('86.4')*Decimal(p))}


def dates_between(start,end):
    return [start+dt.timedelta(days=i) for i in range((end-start).days+1)]


def replay_source(day):
    # 2001–2004 and 2005–2008 have exactly matching leap-day calendars.
    return day.replace(year=day.year+4) if day< DAYS[0] else day


def replay_sources():
    result={}
    for v in ('pr','tas','tasmin','tasmax','ps','huss','sfcwind','rsds','rlds'):
        p=terrain.path(terrain.FORCING if v in terrain.FIELDS else terrain.fine.METEO,v)
        result[p.name]=(p,v,False)
    for key,name in coupling.NAMES.items():
        result[name]=(terrain.fine.MAPS/name,coupling.VARIABLES[key],key=='cover')
    return result


def replay_file(src,dest,var,annual):
    """Copy original encoded values exactly; only dates are changed in replay.

    The daily output ends in 2012; annual fixed coverage retains 2019 to
    preserve the original fixed land-cover lookup year. No temporal averaging.
    """
    from netCDF4 import Dataset,date2num
    from .glaciers import dates
    original=[dt.date(y,1,1) for y in range(2005,2020)] if annual else DAYS
    target=[dt.date(y,1,1) for y in range(2001,2020)] if annual else dates_between(START,END)
    npre=sum(d<DAYS[0] for d in target)
    indices={d:i for i,d in enumerate(original)}
    idx=[indices[replay_source(d)] for d in target]
    require(idx==list(range(npre))+list(range(len(target)-npre)),'Unexpected replay date map')
    with Dataset(src) as a, Dataset(dest,'w',format='NETCDF4') as b:
        require(dates(a['time'])==original,'Unexpected source calendar: '+str(src))
        require(set(a.variables)=={'time','lat','lon',var} and a[var].dimensions==('time','lat','lon'),'Unexpected forcing schema: '+str(src))
        b.setncatts({k:a.getncattr(k) for k in a.ncattrs()})
        b.spinup_replay='2001-2004 copies 2005-2008; original dates unchanged from 2005'
        for k in ('time','lat','lon'):
            b.createDimension(k,len(target) if k=='time' else len(a[k]))
            old=a[k]; new=b.createVariable(k,old.dtype,(k,))
            new.setncatts({x:old.getncattr(x) for x in old.ncattrs() if x!='_FillValue'})
            if k=='time':
                new.units='days since 2001-01-01 00:00:00'
                new[:]=date2num([dt.datetime.combine(d,dt.time()) for d in target],new.units,getattr(new,'calendar','standard'))
            else: new[:]=old[:]
        old=a[var]; chunks=old.chunking(); kwargs={}
        if isinstance(chunks,(list,tuple)): kwargs['chunksizes']=tuple(min(int(c),len(b.dimensions[d])) for c,d in zip(chunks,old.dimensions))
        if '_FillValue' in old.ncattrs(): kwargs['fill_value']=old.getncattr('_FillValue')
        new=b.createVariable(var,old.dtype,old.dimensions,zlib=True,complevel=2,**kwargs)
        new.setncatts({k:old.getncattr(k) for k in old.ncattrs() if k!='_FillValue'})
        old.set_auto_maskandscale(False);new.set_auto_maskandscale(False)
        step=1 if annual else 31
        for offset,count in ((0,npre),(npre,len(target)-npre)):
            for i in range(0,count,step):
                n=min(step,count-i);new[offset+i:offset+i+n]=old[i:i+n]
    # Readback verifies all values, including inactive halo and annual cover.
    with Dataset(src) as a,Dataset(dest) as b:
        require(dates(b['time'])==target,'Replay date readback mismatch')
        require(b[var].dimensions==a[var].dimensions and b[var].dtype==a[var].dtype,'Replay variable schema changed')
        for k in ('lat','lon'): require(np.array_equal(a[k][:],b[k][:]),'Replay grid changed')
        old,new=a[var],b[var];old.set_auto_maskandscale(False);new.set_auto_maskandscale(False)
        for offset,count in ((0,npre),(npre,len(target)-npre)):
            for i in range(0,count,step):
                n=min(step,count-i)
                require(np.array_equal(old[i:i+n],new[offset+i:offset+i+n],equal_nan=True),'Replay changed forcing values: '+var)


def prepare_replay(shared):
    sources=replay_sources()
    inputs=dict(shared=shared,source_sha256={n:sha(p) for n,(p,_,_) in sources.items()},replay='2001–2004 uses 2005–2008; 2005–2012 unchanged')
    if not terrain.fine.checkpoint(REPLAY,inputs):
        with terrain.fine.staging(REPLAY) as stage:
            for n,(p,v,annual) in sources.items():
                print('Preparing synthetic initialization forcing:',n,flush=True)
                replay_file(p,stage/n,v,annual)
            terrain.fine.finish(stage,inputs,status='SYNTHETIC_SPINUP_REPLAY_VERIFIED',start=str(START),end=str(END),note='Sensitivity only; not actual pre-2005 meteorology or transient glacier geometry.')
    return sha(REPLAY/'report.json')


def settings(folder,p,year,long):
    text=terrain.corrected_settings(folder,END,p,year)
    if long:
        for name,(path,_,_) in replay_sources().items():
            require(str(path) in text,'Missing replay input path: '+name)
            text=text.replace(str(path),str(REPLAY/name))
        text=hydro.replace_setting(text,'StepStart',START.strftime('%d/%m/%Y'))
    return text


def expected_rows(control,p,long):
    """The same weather/glacier input; only non-glacier P multiplier differs."""
    by_date={r['date']:r for r in control}
    scale=float(p['precipitation_coversion'])/float(snow.BASE['precipitation_coversion'])
    days=dates_between(START if long else DAYS[0],END)
    return [{**by_date[str(replay_source(d))],'date':str(d),
             'precipitation':by_date[str(replay_source(d))]['precipitation']*scale} for d in days]


def check_inputs(rows, expected):
    require(len(rows)==len(expected),'Runtime input coverage differs')
    for row,ref in zip(rows,expected):
        # Rescaling a float32 forcing field can introduce rounding beyond the
        # exact-input tolerance used by the original snow screening. Allow
        # two parts per million only for scaled P, never for glacier fluxes.
        require(np.isclose(row['precipitation'],ref['precipitation'],rtol=2e-6,atol=.01),
                'Scaled precipitation differs: '+row['date'])
        snow.check_against_control([row],[{**ref,'precipitation':row['precipitation']}])


def check_rows(folder,control,p,long,area):
    days=dates_between(START if long else DAYS[0],END)
    rows=diag.validate_rows(read_csv(folder/'budget_daily.csv'),days,area)
    check_inputs(rows,expected_rows(control,p,long))
    evaluation=[r for r in rows if r['date']>=str(hydro.FIRST)]
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(END))
    require(np.allclose(q,[r['outlet_end_m3s'] for r in evaluation],rtol=1e-5,atol=.05),'Reported discharge differs from diagnostic output')
    return rows,snow.balance_checks(rows)


def command(folder,long):
    if not long: return ['bash',str(ROOT/'run_cwatm.sh'),'--diagnostic',str(folder/'settings.ini')]
    # Activate the same environment as the frozen runner without editing its
    # checksum. Override the date guard only inside this isolated subprocess.
    code=('import sys,datetime as dt; sys.path.insert(0,sys.argv.pop(1)); '
          'from karakoram import diagnostics as d; '
          'from karakoram.refinement import dates_between,START,END; '
          'd.DAYS=dates_between(START,END); d.runtime()')
    shell='set -e; export PYTHONPYCACHEPREFIX="$1/runtime/python-cache"; source "$1/miniforge3/etc/profile.d/conda.sh"; conda activate "$1/miniforge3/envs/cwatm_env"; cd "$1/cwatm/source"; exec python -c "$2" "$1" "$3"'
    return ['bash','-c',shell,'replay',str(ROOT),code,str(folder/'settings.ini')]


def run(name,p,year,shared,area,control,long=False,replay_hash=None):
    folder=OUT/'cases'/name; text=settings(folder,p,year,long)
    inputs=dict(shared=shared,parameters=p,start=str(START if long else DAYS[0]),end=str(END),replay_report=replay_hash if long else None)
    outputs=('settings.ini','budget_daily.csv','discharge_daily.csv')
    if (folder/'report.json').is_file():
        report=read_json(folder/'report.json')
        require(report['inputs']==inputs and (folder/'settings.ini').read_text()==text,'Refinement checkpoint differs: '+name)
        require(set(report['outputs'])==set(outputs),'Incomplete checkpoint: '+name)
        for f,digest in report['outputs'].items(): require(sha(folder/f)==digest,'Output checksum mismatch: '+name+'/'+f)
        rows,_=check_rows(folder,control,p,long,area)
        print('Verified cached refinement case:',name,flush=True); return rows
    failed=folder.with_name(folder.name+'.failed')
    if folder.exists():
        if failed.exists(): shutil.rmtree(failed)
        folder.rename(failed)
    folder.mkdir(parents=True); (folder/'settings.ini').write_text(text)
    print('Running',name,'log:',folder/'run.log',flush=True); start=time.monotonic()
    with (folder/'run.log').open('w') as log:
        proc=subprocess.run(command(folder,long),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=parallel.child_env())
    require(proc.returncode==0,'Refinement run failed: '+str(folder/'run.log'))
    rows,balance=check_rows(folder,control,p,long,area)
    atomic_json(folder/'report.json',dict(inputs=inputs,days=len(rows),elapsed_seconds=time.monotonic()-start,balance=balance,outputs={f:sha(folder/f) for f in outputs}))
    if failed.exists(): shutil.rmtree(failed)
    return rows


def objectives(m):
    # Lower is better, and all directions are explicit. No validation scores.
    return [-m['nse'],-m['kge'],abs(m['bias_pct']),abs(m['april_june_bias_pct']),
            abs(m['july_august_bias_pct']),m['annual_peak_abs_relative_error_pct'],m['annual_peak_mean_abs_timing_error_days']]


def violations(m):
    return sum(max(0.,(TARGETS[k]-m[k])/ (1-TARGETS[k])) if k in ('nse','kge') else max(0.,abs(m[k])/TARGETS[k]-1.) for k in TARGETS)


def shortlist(scores):
    """Pareto front, then deterministic normalized target excess for budget cap."""
    obj={k:objectives(v['end_of_day']) for k,v in scores.items()}
    require(all(np.isfinite(x).all() for x in obj.values()),'Nonfinite screening score')
    front=[k for k,x in obj.items() if not any(j!=k and all(a<=b for a,b in zip(y,x)) and any(a<b for a,b in zip(y,x)) for j,y in obj.items())]
    return sorted(front,key=lambda k:(violations(scores[k]['end_of_day']),-scores[k]['end_of_day']['kge'],k))


def batch(label, tasks, args, worker):
    results={}; pending={}
    for name,value in tasks.items():
        if (OUT/'cases'/name/'report.json').is_file(): results[name]=worker(name,value)
        else: pending[name]=value
    plan=parallel.plan(args.jobs,len(pending),args.worker_mib); print(label,asdict(plan),flush=True)
    start=time.monotonic(); results.update(parallel.run_batch(pending,worker,plan))
    if pending:
        atomic_json(OUT/(label+'_resources.json'),dict(plan=asdict(plan),wall_seconds=time.monotonic()-start,launched=list(pending)))
    return {k:results[k] for k in tasks}


def report(cases,parameters,scores,selection,shared,replay_hash,dates,obs):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    monthly=[]; annual=[]; daily=[]; table=[]; initial=[]
    keys=('nse','kge','bias_pct','april_june_bias_pct','may_bias_pct','june_bias_pct','july_august_bias_pct','annual_peak_abs_relative_error_pct','annual_peak_mean_abs_timing_error_days')
    for name,rows in cases.items():
        for width,items in ((7,monthly),(4,annual)):
            groups={}
            for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
            items.extend(dict(case=name,**diag.aggregate(group,k)) for k,group in groups.items())
        for convention in ('end_of_day','daily_mean'):
            m=scores[name][convention]
            table.append(dict(case=name,spinup_years=5 if name.startswith('L_') else 1,discharge_definition=convention,**parameters[name],**{k:m[k] for k in keys},target_excess=violations(m),snow_storage_end_km3=scores[name]['balance']['snow_storage_end_m3']/1e9))
        r=next(r for r in rows if r['date']==str(hydro.FIRST))
        initial.append(dict(case=name,**{k:v for k,v in r.items() if k.endswith('_storage_start_m3')}))
        for r in rows:
            if r['date']>=str(hydro.FIRST): daily.append(dict(case=name,date=r['date'],outlet_end_m3s=r['outlet_end_m3s'],outlet_mean_m3s=r['outlet_m3']/diag.SEC,snow_storage_end_m3=r['snow_storage_end_m3'],snowmelt_m3=r['snowmelt']+r['summer_snowmelt']))
    atomic_json(OUT/'summary.json',dict(status='REFINEMENT_SCREEN_COMPLETE_REVIEW_REQUIRED',parameters=parameters,cases=scores,selection=selection,targets=TARGETS,provenance=shared,replay_report=replay_hash,notes=['Calibration period only; no candidate evaluated on 2013–2019.','Pareto and normalized target excess are screening aids, not automatic final calibration.','Five-year initialization uses repeated 2005–2008 forcing as 2001–2004; not historical pre-2005 weather.','Independent snow observations, actual prehistory and final validation remain outstanding.']))
    for name,data in [('monthly.csv',monthly),('annual.csv',annual),('scores.csv',table),('initial_storage.csv',initial),('daily_simulated.csv',daily)]: write_csv(OUT/name,data)
    files=[(OUT/f,f) for f in ('summary.json','monthly.csv','annual.csv','scores.csv','initial_storage.csv','daily_simulated.csv')]
    # Show only shortlisted candidates and their spin-up pairs to avoid clutter.
    shown=list(dict.fromkeys([S4,*selection['precipitation_shapes'],*selection['spinup_shortlist'],*['L_'+k for k in selection['spinup_shortlist']]]))
    figs=OUT/'figures';figs.mkdir(exist_ok=True)
    for field,ylabel in [('outlet_mean_m3s','Daily mean discharge (m³/s)'),('snow_storage_end_m3','Month-end snow storage (km³)'),('snowmelt','Snowmelt (km³/month)')]:
        fig,ax=plt.subplots(figsize=(9,5))
        for name in shown:
            vals=[np.mean([r[field]+(r['summer_snowmelt'] if field=='snowmelt' else 0) for r in monthly if r['case']==name and r['period'][:4]>='2006' and int(r['period'][5:])==m]) for m in range(1,13)]
            ax.plot(range(1,13),np.array(vals)/(1 if field=='outlet_mean_m3s' else 1e9),label=name)
        if field=='outlet_mean_m3s': ax.plot(range(1,13),[np.mean([q for q,d in zip(obs,dates) if d.month==m]) for m in range(1,13)],'k--',label='Observed')
        ax.set(xlabel='Month',ylabel=ylabel,xticks=range(1,13));ax.grid(alpha=.25);ax.legend(fontsize=8,ncol=2);fig.tight_layout()
        for ext in ('png','pdf'):
            p=figs/(field+'.'+ext);fig.savefig(p,dpi=200);files.append((p,str(p.relative_to(OUT))))
        plt.close(fig)
    for name in cases:
        p=(snow.OUT/'calibration'/S4/'report.json') if name==S4 else (OUT/'cases'/name/'report.json')
        files.append((p,'cases/'+name+'/report.json'))
    for p in sorted(OUT.glob('*_resources.json')): files.append((p,p.name))
    files.append((REPLAY/'report.json','spinup/forcing_report.json'))
    terrain.archive(OUT,'5min_refinement_review.zip',files)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--jobs',default='auto');parser.add_argument('--worker-mib',type=int,default=parallel.DEFAULT_WORKER_MIB)
    args=parser.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        repo=ROOT/'cwatm/source'
        require(subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()==CONFIG['cwatm_revision'],'Unexpected CWatM revision')
        require(not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'CWatM tracked source modified')
        g,year,_,prov=terrain.verify(); require((terrain.FORCING/'report.json').is_file(),'Terrain forcing required')
        terrain.fine.checkpoint(terrain.FORCING,prov)
        expected={r['date']:float(r['expected_temperature_C']) for r in read_csv(terrain.FORCING/'expected_temperature.csv')}
        full=snow.get_control(year,prov,expected);area=float(g['area'].sum());control=[r for r in full if r['date']<=str(END)]
        snow_shared=dict(terrain_provenance=prov,forcing_report=sha(terrain.FORCING/'report.json'),control_report=sha(terrain.OUT/'historical'/snow.CONTROL/'report.json'),implementation=sha(Path(snow.__file__)))
        s4folder=snow.OUT/'calibration'/S4; require((s4folder/'report.json').is_file(),'Completed S4 required')
        s4=snow.run(S4,snow.CASES[S4],s4folder,END,year,snow_shared,area,control)
        shared=dict(snow=snow_shared,s4_report=sha(s4folder/'report.json'),scheduler=sha(Path(parallel.__file__)),implementation=sha(Path(__file__)))
        dates=hydro.dates_through(END);all_obs=hydro.observations(hydro.dates_through(hydro.LAST));hydro.verify_reference_observations(all_obs);obs=all_obs[:len(dates)]
        cases={S4:s4};parameters={S4:snow.parameters(snow.CASES[S4])}
        def work(name,p): return run(name,p,year,shared,area,control)
        combos={k:params(*v) for k,v in COMBINED.items()};cases.update(batch('combined',combos,args,work));parameters.update(combos)
        scores={k:snow.evaluate(v,dates,obs) for k,v in cases.items()}
        front=shortlist({k:scores[k] for k in combos}); shapes=[S4,front[0]]
        # Keep S4 and one Pareto-screened combined shape; vary only precipitation.
        precipitation={f'{k}_p{p.replace("0.","")}':{**parameters[k],'precipitation_coversion':str(Decimal('86.4')*Decimal(p))} for k in shapes for p in P_LEVELS}
        cases.update(batch('precipitation',precipitation,args,work));parameters.update(precipitation)
        scores={k:snow.evaluate(v,dates,obs) for k,v in cases.items()}
        front_all=shortlist(scores);spin=list(dict.fromkeys([S4,front_all[0]]))
        selection=dict(combined_pareto=front,precipitation_shapes=shapes,one_year_pareto=front_all,spinup_shortlist=spin,rule='Pareto nondominance, then sum normalized target exceedances, descending KGE, stable case ID. S4 retained as mandatory control.')
        atomic_json(OUT/'screening_selection.json',selection)
        replay_hash=prepare_replay(shared)
        extended={'L_'+k:parameters[k] for k in spin}
        def long_work(name,p): return run(name,p,year,shared,area,control,True,replay_hash)
        cases.update(batch('spinup',extended,args,long_work));parameters.update(extended)
        scores={k:snow.evaluate(v,dates,obs) for k,v in cases.items()}
        report(cases,parameters,scores,selection,shared,replay_hash,dates,obs)

if __name__=='__main__': main()
