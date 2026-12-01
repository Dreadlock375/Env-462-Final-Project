"""Read-only historical process diagnostics for the pinned CWatM revision.

The subprocess wraps the dynamic method in memory; no upstream source or frozen
historical settings are edited. Fluxes are aggregated in float64 at runtime,
not exported as large daily spatial stacks. Scope: fixed glacier fractions,
no irrigation, abstraction, external inflow, MODFLOW or water bodies.
"""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import zipfile

import numpy as np
from .common import ROOT, CONFIG, DAYS, OBS, require, sha, read_json, atomic_json, read_csv, write_csv
from . import hydrology as hydro, fine_historical as fine

RESULTS = ROOT / 'results/diagnostics/historical'
ARCHIVE = ROOT / 'archives/historical_diagnostics_review.zip'
CASES = {
    'D1_30min_p70': ('30min', dict(CONFIG['frozen_parameters'])),
    'D2_5min_p70': ('5min', dict(CONFIG['frozen_parameters'])),
    'D3_5min_p60': ('5min', dict(read_json(ROOT/'config/historical_5min_reference.json')['parameters'])),
}
SEC = 86400.
# Signed residuals are retained, never silently removed or fitted away.
# Land-process quantities are depths on normalized non-glacier land; channel
# evaporation is a depth over the full cell; external glacier inputs are m3.
LAND_FLUX = dict(precipitation='Precipitation', snowfall='Snow', rainfall='Rain',
                 snowmelt='SnowMelt', summer_snowmelt='IceMelt', snow_evap='snowEvap',
                 land_et='totalET', direct_runoff='sum_directRunoff', interflow='sum_interflow',
                 baseflow='baseflow', groundwater_recharge='sum_gwRecharge',
                 concentrated_runoff='runoff', leakage_runoff='leakageIntoRunoff')
LAND_STORE = dict(snow='SnowCover', soil='sum_soil', interception='sum_interceptStor',
                  land='totalSto', groundwater='storGroundwater', concentration='gridcell_storage')
RESIDUALS = ('snow_partition_residual','snow_storage_residual','land_groundwater_residual',
             'concentration_residual','coupling_residual','routing_residual','catchment_residual')


def field(v, name, shape):
    raw = np.ma.asarray(getattr(v, name), dtype=np.float64)
    require(not np.ma.getmaskarray(raw).any(), f'Masked runtime field: {name}')
    a = np.asarray(raw)
    # Some inactive components are scalar zeros; broadcasting is explicit.
    require(a.shape in ((), shape) and np.isfinite(a).all(), f'Invalid runtime field: {name} {a.shape}')
    return np.broadcast_to(a, shape)


def integrate(v, name, weights):
    return float(np.sum(field(v, name, weights.shape)*weights, dtype=np.float64))


def areas(v):
    a = np.asarray(v.cellArea, dtype=np.float64).copy()
    require(a.ndim == 1 and np.isfinite(a).all() and (a>0).all(), 'Invalid active cell areas')
    cover = field(v,'fracGlacierCover',a.shape)
    require((cover>=0).all() and (cover<=1).all(), 'Invalid glacier fraction')
    return a, a*(1-cover)


def stores(v, a, land):
    s = {key:integrate(v,var,land) for key,var in LAND_STORE.items()}
    s['channel'] = integrate(v,'channelStorage',np.ones_like(a))
    return s


def budget(v, a, land, before, after, day):
    """Independent land, concentration, glacier coupling and routing ledgers."""
    ones = np.ones_like(a)
    b = {key:integrate(v,var,land) for key,var in LAND_FLUX.items()}
    b.update(glacier_melt=integrate(v,'GlacierMelt',ones), glacier_rain=integrate(v,'GlacierRain',ones),
             routing_in=integrate(v,'runoff_m3',ones), channel_et=integrate(v,'EvapoChannel',a))
    outlet = field(v,'lddCompress',a.shape)==5
    require(outlet.sum()==1, 'Expected a single drainage outlet')
    b['outlet_m3'] = float(field(v,'avgdischarge',a.shape)[outlet][0]*SEC)
    b['outlet_end_m3s'] = float(field(v,'discharge',a.shape)[outlet][0])
    b['snow_cover_fraction'] = integrate(v,'SnowFraction',land)/float(land.sum())
    b['temperature_C'] = integrate(v,'Tavg',a)/float(a.sum())
    for k in before:
        b[k+'_storage_start_m3'] = before[k]
        b[k+'_storage_end_m3'] = after[k]
        b[k+'_storage_change_m3'] = after[k]-before[k]
    delta = lambda k:b[k+'_storage_change_m3']
    generated = b['direct_runoff']+b['interflow']+b['baseflow']+b['leakage_runoff']
    b['generated_runoff'] = generated
    b['snow_partition_residual'] = b['precipitation']-b['snowfall']-b['rainfall']
    b['snow_storage_residual'] = b['snowfall']-b['snowmelt']-b['summer_snowmelt']-b['snow_evap']-delta('snow')
    b['land_groundwater_residual'] = b['precipitation']-b['land_et']-generated-delta('land')-delta('groundwater')
    b['concentration_residual'] = generated-b['concentrated_runoff']-delta('concentration')
    b['coupling_residual'] = b['concentrated_runoff']+b['glacier_melt']+b['glacier_rain']-b['routing_in']
    b['routing_residual'] = b['routing_in']-b['channel_et']-b['outlet_m3']-delta('channel')
    b['catchment_residual'] = sum(b[k] for k in RESIDUALS[2:-1])
    direct = b['precipitation']+b['glacier_melt']+b['glacier_rain']-b['land_et']-b['channel_et']-b['outlet_m3']-sum(delta(k) for k in ('land','groundwater','concentration','channel'))
    require(np.isclose(direct,b['catchment_residual'],rtol=1e-9,atol=1e-4),'Ledger algebra mismatch')
    # Store all extensive terms in m3; separate state/rate/mean columns.
    return dict(date=day.isoformat(),area_m2=float(a.sum()),non_glacier_area_m2=float(land.sum()),**b)


def runtime_day(value, index):
    """Normalize Python and cftime calendar objects to project calendar dates."""
    day = dt.date(value.year, value.month, value.day)
    require(0 <= index < len(DAYS) and day == DAYS[index],
            f'Unexpected runtime date: {value} ({type(value).__name__}); '
            f'expected {DAYS[index] if 0 <= index < len(DAYS) else "end of calendar"}')
    return day


def runtime():
    """Called only in the CWatM environment by run_cwatm.sh --diagnostic."""
    repo = ROOT/'cwatm/source'
    sys.path.insert(0,str(repo))
    from cwatm.cwatm_dynamic import CWATModel_dyn
    from cwatm.management_modules.data_handling import dateVar, checkOption
    from cwatm.run_cwatm import parse_args, main
    original = CWATModel_dyn.dynamic
    settings = Path(sys.argv[1]).resolve()
    target = settings.parent/'budget_daily.csv'
    require(not target.exists(), 'Diagnostic output already exists')
    count=0; writer=None; prior=None; fixed=None
    with target.open('w',newline='') as f:
        def instrumented(model, *args, **kwargs):
            nonlocal count, writer, prior, fixed
            v=model.var
            if count==0:
                for opt in ('includeIrrigation','includeWaterDemand','includeWaterBodies','inflow','usepySnowClim'):
                    require(not checkOption(opt), 'Unsupported diagnostic option: '+opt)
                require(not v.modflow and v.includeGlaciers and not v.dynamicLandcover and checkOption('includeRouting') and checkOption('includeRunoffConcentration'), 'Unsupported model configuration')
            a,land=areas(v)
            before=stores(v,a,land)
            if fixed is None: fixed=(a.copy(),land.copy())
            require(np.array_equal(a,fixed[0]) and np.array_equal(land,fixed[1]),'Changing diagnostic area')
            if prior is not None:
                for k in before: require(np.isclose(before[k],prior[k],rtol=1e-10,atol=.01), 'Storage discontinuity: '+k)
            original(model,*args,**kwargs)
            a2,land2=areas(v)
            require(np.array_equal(a,a2) and np.array_equal(land,land2),'Glacier/cell area changed during step')
            after=stores(v,a,land); prior=after
            day=runtime_day(dateVar['currDate'],count)
            row=budget(v,a,land,before,after,day)
            if writer is None:
                require(len(a) in (67,2325), 'Unexpected number of runtime cells')
                writer=csv.DictWriter(f,fieldnames=list(row));writer.writeheader()
                print('Diagnostic runtime initialized:',len(a),'cells',flush=True)
            writer.writerow(row); count+=1
            if count%31==0: f.flush()
        CWATModel_dyn.dynamic=instrumented
        try:
            ini,args=parse_args(); main(ini,args)
        finally:
            CWATModel_dyn.dynamic=original
    require(count>0,'No diagnostic timesteps captured')


def validate_rows(rows, days, expected_cells_area=None):
    require([r['date'] for r in rows]==[str(d) for d in days], 'Diagnostic date coverage mismatch')
    result=[]
    for row in rows:
        r={k:(v if k=='date' else float(v)) for k,v in row.items()}
        require(all(np.isfinite(v) for k,v in r.items() if k!='date'),'Nonfinite diagnostic output')
        require(r['area_m2']>0 and 0<r['non_glacier_area_m2']<=r['area_m2'],'Invalid diagnostic area')
        if expected_cells_area is not None: require(np.isclose(r['area_m2'],expected_cells_area,rtol=1e-5),'Runtime area mismatch')
        result.append(r)
    return result


def aggregate(rows, label):
    """Fluxes sum, state changes telescope; never sum stock or rate columns."""
    require(bool(rows),'Empty diagnostic period')
    out=dict(period=label,days=len(rows),area_m2=rows[0]['area_m2'],non_glacier_area_m2=rows[0]['non_glacier_area_m2'])
    for k in rows[0]:
        if k in ('date','area_m2','non_glacier_area_m2'): continue
        if k.endswith('_storage_start_m3'): out[k]=rows[0][k]
        elif k.endswith('_storage_end_m3'): out[k]=rows[-1][k]
        elif k in ('outlet_end_m3s','snow_cover_fraction','temperature_C'): out[k]=float(np.mean([r[k] for r in rows]))
        else: out[k]=float(sum(r[k] for r in rows))
    out['outlet_mean_m3s']=out['outlet_m3']/len(rows)/SEC
    inputs=out['precipitation']+out['glacier_melt']+out['glacier_rain']
    out['catchment_residual_pct_input']=100*out['catchment_residual']/inputs if inputs>0 else None
    out['routing_residual_pct_inflow']=100*out['routing_residual']/out['routing_in'] if out['routing_in']>0 else None
    out['daily_abs_catchment_residual_m3']=float(sum(abs(r['catchment_residual']) for r in rows))
    return out


def verify_inputs():
    """Authenticate existing historical inputs without re-running producers."""
    coarse=hydro.inputs()
    from .setup_inputs import verify_static5
    verify_static5(fine.STATIC,read_json(ROOT/'config/spatial_5min_manifest.json'))
    g=fine.grid()
    for folder in (fine.METEO,fine.MAPS):
        report=read_json(folder/'report.json')
        fine.checkpoint(folder,report['inputs'])
    year=fine.landcover_year()
    reference=read_json(ROOT/'config/historical_5min_reference.json')
    prov=reference['provenance']
    actual=dict(climate=sha(fine.METEO/'report.json'),glacier=sha(fine.MAPS/'report.json'),routing=sha(fine.ROUTING/'report.json'),observations=sha(OBS/'report.json'),template=sha(ROOT/'config/cwatm.ini.template'),revision=CONFIG['cwatm_revision'],landcover_year=year)
    require(all(prov[k]==v for k,v in actual.items()),'Fine input provenance differs from frozen reference')
    fine_report=fine.RESULTS/'evaluation/validation_report.json'
    require(sha(fine_report)==reference['validation_report_sha256'],'Fine validation report changed')
    return coarse,actual,year,float(g['area'].sum())


def run_case(name,res,params,provenance,year,end):
    folder=RESULTS/name
    text=hydro.settings(folder,end,params) if res=='30min' else fine.settings(folder,end,params,year)
    ref_folder=(hydro.HYDROLOGY/'calibrated' if res=='30min' else fine.RESULTS/'calibrated')
    if name.startswith('D2'): ref_folder=fine.RESULTS/'calibration/coarse_start'
    ref_end=hydro.CALIBRATION_END if name.startswith('D2') else hydro.LAST
    ref_file=ref_folder/'discharge_daily.csv'
    ref_hash=sha(ref_file)
    require(ref_hash==read_json(ref_folder/'run_report.json')['discharge_sha256'],'Historical reference discharge changed')
    provenance=dict(inputs=provenance,parameters=params,resolution=res,end=str(end),implementation=sha(Path(__file__)),runner=sha(ROOT/'run_cwatm.sh'),reference_discharge=ref_hash)
    days=[d for d in DAYS if d<=end]
    if folder.exists():
        if (folder/'report.json').exists():
            report=read_json(folder/'report.json')
            require(report['provenance']==provenance and (folder/'settings.ini').read_text()==text,'Diagnostic checkpoint changed; move results/diagnostics/historical to archives before a new experiment')
            for k,v in report['outputs'].items(): require(sha(folder/k)==v,'Diagnostic output changed: '+k)
            print('Verified cached case:',name,flush=True)
            return validate_rows(read_csv(folder/'budget_daily.csv'),days)
        # Keep exactly one failed attempt (under ignored results), not a trail of copies.
        failed=folder.with_name(folder.name+'.failed')
        if failed.exists(): shutil.rmtree(failed)
        folder.rename(failed)
    folder.mkdir(parents=True)
    (folder/'settings.ini').write_text(text)
    atomic_json(folder/'provenance.json',provenance)
    print('Running',name,'log:',folder/'run.log',flush=True)
    with (folder/'run.log').open('w') as log:
        proc=subprocess.run(['bash',str(ROOT/'run_cwatm.sh'),'--diagnostic',str(folder/'settings.ini')],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONUNBUFFERED':'1'})
    require(proc.returncode==0,f'Diagnostic run failed: {folder}/run.log')
    rows=validate_rows(read_csv(folder/'budget_daily.csv'),days)
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(end))
    # Historical discharge is not necessarily the substep-average flow used in mass balance.
    eval_rows=[r for r in rows if r['date']>=str(hydro.FIRST)]
    avg=np.array([r['outlet_m3']/SEC for r in eval_rows]); last=np.array([r['outlet_end_m3s'] for r in eval_rows])
    matches={k:bool(np.allclose(q,v,rtol=1e-5,atol=.05)) for k,v in [('substep_mean',avg),('end_of_day',last)]}
    require(any(matches.values()), 'Reported discharge does not match captured outlet')
    ref=hydro.read_discharge(ref_file,hydro.dates_through(ref_end))
    overlap=min(len(q),len(ref))
    require(np.allclose(q[:overlap],ref[:overlap],rtol=1e-8,atol=1e-5),'Instrumented simulation differs from historical reference')
    atomic_json(folder/'report.json',dict(provenance=provenance,days=len(rows),reference_days_compared=overlap,reference_max_abs_m3s=float(np.max(np.abs(q[:overlap]-ref[:overlap]))),reported_discharge_matches=matches,outputs={k:sha(folder/k) for k in ('settings.ini','budget_daily.csv','discharge_daily.csv')}))
    failed=folder.with_name(folder.name+'.failed')
    if failed.exists(): shutil.rmtree(failed)
    return rows


def summarize(cases):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    monthly=[]; annual=[]; summary={}; climatology=[]
    dates=hydro.dates_through(hydro.LAST); obs=hydro.observations(dates)
    obs_by_month={m:float(np.mean([q for d,q in zip(dates,obs) if d.month==m])) for m in range(1,13)}
    for case,rows in cases.items():
        eval_rows=[r for r in rows if r['date']>=str(hydro.FIRST)]
        for width,table in ((7,monthly),(4,annual)):
            groups={}
            for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
            table.extend(dict(case=case,**aggregate(group,key)) for key,group in groups.items())
        summary[case]={name:aggregate(group,name) for name,group in [('spinup_2005',[r for r in rows if r['date'][:4]=='2005']),('calibration_2006_2012',[r for r in eval_rows if r['date'][:4]<='2012']),('validation_2013_2019',[r for r in eval_rows if r['date'][:4]>='2013']),('full_2006_2019',eval_rows)]}
        # Calendar-month climatology: average complete monthly totals in basin mm;
        # stocks are mean month-end values, not summed across noncontiguous years.
        for m in range(1,13):
            group=[r for r in monthly if r['case']==case and r['period'][:4]>='2006' and int(r['period'][5:])==m]
            area=group[0]['area_m2']
            rec=dict(case=case,month=m,observed_m3s=obs_by_month[m],simulated_mean_m3s=sum(r['outlet_m3'] for r in group)/sum(r['days'] for r in group)/SEC,
                     simulated_end_m3s=float(np.average([r['outlet_end_m3s'] for r in group],weights=[r['days'] for r in group])))
            for k in ('precipitation','snowfall','rainfall','snowmelt','summer_snowmelt','glacier_melt','glacier_rain','land_et','channel_et','baseflow','interflow','direct_runoff','groundwater_recharge','catchment_residual','routing_residual','snow_storage_end_m3','groundwater_storage_end_m3','soil_storage_end_m3','channel_storage_end_m3'):
                rec[k+'_mm']=float(np.mean([r[k] for r in group]))/area*1000
            rec['snow_cover_fraction']=float(np.average([r['snow_cover_fraction'] for r in group],weights=[r['days'] for r in group]))
            climatology.append(rec)
    write_csv(RESULTS/'monthly.csv',monthly);write_csv(RESULTS/'annual.csv',annual);write_csv(RESULTS/'climatology.csv',climatology)
    figs=RESULTS/'figures';figs.mkdir(exist_ok=True)
    panels=[('discharge','simulated_mean_m3s','Mean routed discharge (m3/s)'),('snow_storage','snow_storage_end_m3_mm','Snow storage (basin mm)'),('snowmelt','snowmelt_mm','Seasonal snowmelt (basin mm/month)'),('precipitation','precipitation_mm','Non-glacier precipitation (basin mm/month)'),('groundwater','groundwater_storage_end_m3_mm','Groundwater storage (basin mm)'),('baseflow','baseflow_mm','Baseflow (basin mm/month)'),('evapotranspiration','land_et_mm','Land ET (basin mm/month)'),('balance','catchment_residual_mm','Signed balance residual (basin mm/month)')]
    for name,key,ylabel in panels:
        fig,ax=plt.subplots(figsize=(8,4))
        for case in cases:
            rr=[r for r in climatology if r['case']==case];ax.plot(range(1,13),[r[key] for r in rr],label=case)
        if name=='discharge': ax.plot(range(1,13),list(obs_by_month.values()),'k--',label='WAPDA observed')
        ax.set(xlabel='Month',ylabel=ylabel,xticks=range(1,13));ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout()
        for ext in ('png','pdf'): fig.savefig(figs/(name+'.'+ext),dpi=200)
        plt.close(fig)
    report=dict(status='DIAGNOSTIC_RUNS_COMPLETE_BALANCE_NOT_YET_ACCEPTED',cases=summary,notes=['All extensive quantities in m3 unless explicitly marked otherwise. Monthly/annual figures include 2005 spinup; climatology excludes spinup.', 'Land depths scaled by non-glacier area; channel evaporation scaled by total cell area; glacier fluxes are already volumes.', 'SnowMelt and IceMelt are distinct seasonal snow fluxes; neither is OGGM melt. Snow and soil storage are included in land storage, not added again.', 'Outlet volume uses avgdischarge, not necessarily the historical TSS discharge.', 'D1 vs D2 includes different catchment and spatial maps; D2 vs D3 isolates precipitation scaling. Residuals are diagnostic, not a claim of closure.'])
    atomic_json(RESULTS/'summary.json',report)
    ARCHIVE.parent.mkdir(parents=True,exist_ok=True)
    # No raw WAPDA series, settings, logs, NetCDF, credentials or full daily data.
    with tempfile.NamedTemporaryFile(dir=ARCHIVE.parent,prefix='.diagnostics-',suffix='.zip',delete=False) as f: temp=Path(f.name)
    try:
        with zipfile.ZipFile(temp,'w',zipfile.ZIP_DEFLATED) as z:
            for p in [RESULTS/x for x in ('summary.json','monthly.csv','annual.csv','climatology.csv')]+[figs/(name+'.'+ext) for name,_,_ in panels for ext in ('png','pdf')]+[RESULTS/k/'report.json' for k in cases]:z.write(p,p.relative_to(RESULTS))
        os.replace(temp,ARCHIVE)
    finally: temp.unlink(missing_ok=True)
    print('Review archive:',ARCHIVE,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--pilot',action='store_true',help='Run a short D3 integration check through January 2006, isolated from production diagnostics');args=p.parse_args()
    global RESULTS
    if args.pilot: RESULTS=RESULTS.parent/'pilot'
    RESULTS.mkdir(parents=True,exist_ok=True)
    with (RESULTS.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        coarse,fp,year,area=verify_inputs()
        cases={}
        for name,(res,params) in CASES.items():
            if args.pilot and not name.startswith('D3'): continue
            end=dt.date(2006,1,7) if args.pilot else hydro.LAST
            rows=run_case(name,res,params,coarse if res=='30min' else fp,year,end)
            expected=171171e6 if res=='30min' else area
            # The coarse area in project history is rounded to km2.
            require(np.isclose(rows[0]['area_m2'],expected,rtol=1e-5),'Runtime basin area differs from reference')
            cases[name]=rows
        if args.pilot:
            atomic_json(RESULTS/'summary.json',dict(status='DIAGNOSTIC_PILOT_COMPLETE',summary=aggregate(next(iter(cases.values())),'pilot')))
            pilot_archive=ROOT/'archives/historical_diagnostics_pilot.zip'
            pilot_archive.parent.mkdir(parents=True,exist_ok=True)
            partial=pilot_archive.with_suffix('.zip.part')
            try:
                with zipfile.ZipFile(partial,'w',zipfile.ZIP_DEFLATED) as z:
                    for f in (RESULTS/'summary.json',RESULTS/'D3_5min_p60'/'report.json'): z.write(f,f.relative_to(RESULTS))
                os.replace(partial,pilot_archive)
            finally: partial.unlink(missing_ok=True)
            print('Pilot complete:',pilot_archive,flush=True)
        else: summarize(cases)

if __name__=='__main__':main()
