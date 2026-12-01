"""Isolated 5-minute terrain-forcing experiment; never alters frozen inputs.

Daily mean lapse-rate, hydrostatic and constant implied relative-humidity
adjustments are a sensitivity experiment, not validated atmospheric downscaling.
"""
from __future__ import annotations
import argparse
from contextlib import ExitStack
import datetime as dt
import fcntl
import os
from pathlib import Path
import shutil
import subprocess
import zipfile
import numpy as np
from .common import ROOT, CONFIG, DAYS, OBS, require, sha, read_json, atomic_json, read_csv, write_csv
from . import diagnostics as diag, fine_historical as fine, input_audit as audit
from . import hydrology as hydro, prepare_climate as climate, acquire_climate as acquire

FORCING = fine.FINE/'climate_terrain'
OUT = ROOT/'results/diagnostics/terrain'
CONTROL = ROOT/'results/diagnostics/historical'
LAPSE = .0065
FIELDS = ('tas','tasmin','tasmax','ps','huss')
CASES = {'T1_5min_p60': 'D3_5min_p60', 'T2_5min_p70': 'D2_5min_p70'}


def saturation(t):
    """Liquid-water saturation vapour pressure in Pa (Bolton approximation)."""
    c = t-273.15
    return 611.2*np.exp(17.67*c/(c+243.5))


def adjust(t, lo, hi, p, q, dz):
    """Approximate daily thermodynamic consistency; preserve implied RH.

    Uses dry-air hypsometric pressure with layer-average temperature. Daily
    mean q, p and T do not determine the true hourly RH; no clipping of the
    inferred RH, so zero height adjustment is an identity (including when
    daily aggregation yields apparent supersaturation).
    """
    t,lo,hi,p,q,dz = np.broadcast_arrays(t,lo,hi,p,q,dz)
    delta = -LAPSE*dz
    tt = t+delta
    require(np.all((t>180)&(t<340)&(tt>180)&(tt<340)), 'Temperature outside correction domain')
    require(np.all((p>0)&(q>=0)&(q<1)), 'Invalid atmospheric input')
    pp = p*np.exp(-9.80665*dz/(287.05*(t+tt)/2))
    e = p*q/(.622+.378*q)
    rh = e/saturation(t)
    ee = rh*saturation(tt)
    require(np.all((ee>=0)&(ee<pp)), 'Corrected vapour pressure outside physical domain')
    qq = .622*ee/(pp-.378*ee)
    require(np.all(np.isfinite(qq)&(qq>=0)&(qq<1)&np.isfinite(pp)&(pp>0)), 'Invalid corrected pressure or humidity')
    return dict(tas=tt,tasmin=lo+delta,tasmax=hi+delta,ps=pp,huss=qq),rh


def path(folder, v):
    return folder/f'era5_{v}_daily_2005_2019.nc'


def verify():
    """Authenticate frozen fine inputs only; no call to coarse producers."""
    from .setup_inputs import verify_static5
    ref=read_json(ROOT/'config/historical_5min_reference.json')
    manifest=ROOT/'config/spatial_5min_manifest.json'
    verify_static5(fine.STATIC,read_json(manifest))
    g=fine.grid(); year=fine.landcover_year()
    actual=dict(climate=sha(fine.METEO/'report.json'),glacier=sha(fine.MAPS/'report.json'),routing=sha(fine.ROUTING/'report.json'),observations=sha(OBS/'report.json'),template=sha(ROOT/'config/cwatm.ini.template'),revision=CONFIG['cwatm_revision'],landcover_year=year)
    require(all(ref['provenance'][k]==v for k,v in actual.items()),'Fine input provenance differs from frozen reference')
    require(sha(fine.RESULTS/'evaluation/validation_report.json')==ref['validation_report_sha256'],'Frozen evaluation changed')
    fine.checkpoint(fine.METEO,fine.climate_inputs())
    fine.checkpoint(fine.MAPS,read_json(fine.MAPS/'report.json')['inputs'])
    settings,source,_=audit.settings_audit()
    require(float(settings['TemperatureLapseRate'])==LAPSE and settings['usemeteodownscaling'].lower()=='false','Unexpected snow lapse or downscaling setting')
    require(acquire.STATIC.is_file(),'Run acquire-climate --static-only first')
    acquire.acquire_static()
    meta=acquire.STATIC.with_suffix('.request.json')
    provenance=dict(frozen=actual,static_manifest=sha(manifest),geopotential=sha(acquire.STATIC),geopotential_manifest=sha(meta),native=sha(fine.NATIVE),implementation=sha(Path(__file__)),diagnostics=sha(Path(diag.__file__)),runner=sha(ROOT/'run_cwatm.sh'),lapse_K_per_m=LAPSE)
    return g,year,actual,provenance


def prepare(g, provenance):
    from netCDF4 import Dataset
    from .glaciers import dates
    if fine.checkpoint(FORCING,provenance): return
    y,x=g['y'],g['x']; area=g['area']
    with Dataset(fine.NATIVE) as src:
        slat,slon=fine.numeric(src['lat'][:]),fine.numeric(src['lon'][:])
    wy,wx,_,_=audit.geometry(slat,slon,g['lat'],g['lon'],y,x)
    h,_=audit.optional_orography(slat,slon,wy,wx,g)
    require(h is not None,'Missing ERA5 geopotential')
    maps=audit.map_fields(fine.STATIC/'landsurface/topo/dem.nc',g['lat'],g['lon'])
    require(len(maps)==1,'Ambiguous fine DEM')
    dem=fine.numeric(maps[0][1][y,x]); dz=dem-h
    require(dz.shape==area.shape,'Elevation shape mismatch')
    with fine.staging(FORCING) as stage, ExitStack() as stack:
        src={v:stack.enter_context(Dataset(path(fine.METEO,v))) for v in FIELDS}
        dest={v:stack.enter_context(climate.create_nc(path(stage,v),g['lat'],g['lon'],[v])) for v in FIELDS}
        for v,d in src.items():
            require(dates(d['time'])==DAYS and np.array_equal(d['lat'][:],g['lat']) and np.array_equal(d['lon'][:],g['lon']) and d[v].units==climate.META[v][0],'Original forcing coordinates/units: '+v)
            dest[v].spatial_method='5min active cells: terrain sensitivity; inactive halo unchanged'
            dest[v].terrain_lapse_rate_K_per_m=LAPSE
        daily=[]; count=0; ranges={v:[float('inf'),-float('inf')] for v in FIELDS}
        for i in range(0,len(DAYS),fine.CHUNK):
            sl=slice(i,min(i+fine.CHUNK,len(DAYS)))
            raw={v:fine.numeric(d[v][sl]) for v,d in src.items()}
            a={v:raw[v][:,y,x] for v in FIELDS}
            new,rh=adjust(a['tas'],a['tasmin'],a['tasmax'],a['ps'],a['huss'],dz)
            require(np.all(new['tasmin']<=new['tas']+1e-4) and np.all(new['tas']<=new['tasmax']+1e-4),'Corrected temperature ordering')
            count+=int(np.sum(rh>1))
            for v,d in dest.items():
                raw[v][:,y,x]=new[v]
                d['time'][sl]=src[v]['time'][sl];d[v][sl]=raw[v]
                ranges[v]=[min(ranges[v][0],float(new[v].min())),max(ranges[v][1],float(new[v].max()))]
            for k,day in enumerate(DAYS[sl]):
                daily.append(dict(date=str(day),expected_temperature_C=float(np.average(new['tas'][k].astype('f4'),weights=area)-273.15)))
            if i%(fine.CHUNK*12)==0: print('Terrain forcing days:',i,'/',len(DAYS),flush=True)
        stack.close()
        for v in FIELDS:
            with Dataset(path(stage,v)) as d:
                require(dates(d['time'])==DAYS and np.array_equal(d['lat'][:],g['lat']) and np.array_equal(d['lon'][:],g['lon']),'Corrected forcing readback coordinates: '+v)
                for i in range(0,len(DAYS),fine.CHUNK): fine.numeric(d[v][i:i+fine.CHUNK])
        write_csv(stage/'expected_temperature.csv',daily)
        write_csv(stage/'elevation.csv',[dict(row=int(r),col=int(c),area_m2=float(area[k]),dem_m=float(dem[k]),era5_m=float(h[k]),delta_temperature_C=float(-LAPSE*dz[k])) for k,(r,c) in enumerate(g['ij'])])
        fine.finish(stage,provenance,status='TERRAIN_FORCING_EXPERIMENT_PREPARED',ranges=ranges,delta_temperature_C=audit.stats(-LAPSE*dz,area),implied_RH_above_one_cell_days=count,active_cell_days=len(area)*len(DAYS),unchanged_fields=['pr','sfcwind','rsds','rlds'],notes=['Only active cells corrected; inactive rectangular halo unchanged.','Pressure uses dry-air layer mean temperature; q preserves implied liquid-water RH from daily means, not actual hourly RH; values above one are counted, not clipped.','Radiation, wind, precipitation and OGGM glacier fluxes remain frozen. Not independently validated downscaling.'])


def corrected_settings(folder,end,params,year):
    text=fine.settings(folder,end,params,year)
    for v in FIELDS:
        old=str(path(fine.METEO,v)); new=str(path(FORCING,v))
        require(old in text,'Missing forcing path: '+v)
        text=text.replace(old,new)
    return text


def run(name, control, folder, end, year, provenance, expected):
    params=diag.CASES[control][1]; text=corrected_settings(folder,end,params,year)
    inputs=dict(provenance=provenance,forcing_report=sha(FORCING/'report.json'),parameters=params,end=str(end),control=control)
    days=[d for d in DAYS if d<=end]
    if (folder/'report.json').exists():
        report=read_json(folder/'report.json')
        require(report['inputs']==inputs and (folder/'settings.ini').read_text()==text,'Terrain checkpoint differs; preserve previous experiment before rebuilding')
        for file,digest in report['outputs'].items(): require(sha(folder/file)==digest,'Terrain output changed: '+file)
        print('Verified cached terrain case:',name,flush=True)
        return diag.validate_rows(read_csv(folder/'budget_daily.csv'),days)
    failed=folder.with_name(folder.name+'.failed')
    if folder.exists():
        if failed.exists(): shutil.rmtree(failed)
        folder.rename(failed)
    folder.mkdir(parents=True);(folder/'settings.ini').write_text(text)
    print('Running',name,'log:',folder/'run.log',flush=True)
    with (folder/'run.log').open('w') as log:
        p=subprocess.run(['bash',str(ROOT/'run_cwatm.sh'),'--diagnostic',str(folder/'settings.ini')],cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env={**os.environ,'PYTHONUNBUFFERED':'1'})
    require(p.returncode==0,'Terrain run failed: '+str(folder/'run.log'))
    rows=diag.validate_rows(read_csv(folder/'budget_daily.csv'),days)
    actual=np.array([r['temperature_C'] for r in rows]); target=np.array([expected[r['date']] for r in rows])
    err=float(np.max(abs(actual-target)))
    require(err<.001,'Runtime temperature differs from corrected forcing: '+str(err))
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(end))
    eval_rows=[r for r in rows if r['date']>=str(hydro.FIRST)]
    matches={key:bool(np.allclose(q,val,rtol=1e-5,atol=.05)) for key,val in [('end_of_day',[r['outlet_end_m3s'] for r in eval_rows]),('substep_mean',[r['outlet_m3']/diag.SEC for r in eval_rows])]}
    require(any(matches.values()),'Reported discharge mismatch')
    balance=diag.aggregate(rows,'all_days')
    require(abs(balance['catchment_residual_pct_input'])<.01,'Terrain catchment water balance exceeds 0.01% signed residual')
    atomic_json(folder/'report.json',dict(inputs=inputs,days=len(rows),runtime_temperature_max_abs_error_C=err,reported_discharge_matches=matches,balance=balance,outputs={k:sha(folder/k) for k in ('settings.ini','budget_daily.csv','discharge_daily.csv')}))
    if failed.exists(): shutil.rmtree(failed)
    return rows


def controls(actual, year):
    # Use the original unchanged diagnostic module to authenticate the checkpoints.
    # Guard against unintended runs: both existing reports must be present.
    for name in CASES.values(): require((CONTROL/name/'report.json').is_file(),'Missing completed control: '+name)
    require(diag.RESULTS==CONTROL,'Unexpected control location')
    return {name:diag.run_case(name,'5min',diag.CASES[name][1],actual,year,hydro.LAST) for name in CASES.values()}


def archive(folder, name, files):
    target=ROOT/'archives'/name; target.parent.mkdir(exist_ok=True)
    partial=target.with_suffix('.zip.part')
    try:
        with zipfile.ZipFile(partial,'w',zipfile.ZIP_DEFLATED) as z:
            for file,label in files: z.write(file,label)
        os.replace(partial,target)
    finally: partial.unlink(missing_ok=True)
    print('Review archive:',target,flush=True)


def compare(cases, folder):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    days=hydro.dates_through(hydro.LAST); obs=hydro.observations(days); hydro.verify_reference_observations(obs)
    summary={}; monthly=[]; annual=[]
    periods={'calibration':np.array([d<=hydro.CALIBRATION_END for d in days]),'validation':np.array([d>hydro.CALIBRATION_END for d in days]),'full':np.ones(len(days),bool)}
    for name,rows in cases.items():
        rr=[r for r in rows if r['date']>=str(hydro.FIRST)]
        q=np.array([r['outlet_end_m3s'] for r in rr]); mean=np.array([r['outlet_m3']/diag.SEC for r in rr])
        summary[name]={p:dict(end_of_day=hydro.metrics(q[mask],obs[mask],[d for d,b in zip(days,mask) if b]),daily_mean=hydro.metrics(mean[mask],obs[mask],[d for d,b in zip(days,mask) if b]),balance=diag.aggregate([r for r,b in zip(rr,mask) if b],p)) for p,mask in periods.items()}
        for width,table in ((7,monthly),(4,annual)):
            groups={}
            for r in rows: groups.setdefault(r['date'][:width],[]).append(r)
            table.extend(dict(case=name,**diag.aggregate(group,k)) for k,group in groups.items())
    atomic_json(folder/'summary.json',dict(status='TERRAIN_EXPERIMENT_COMPLETE_REVIEW_REQUIRED',cases=summary,notes=['No calibration selection; compare T1/D3 and T2/D2. Holdout is already examined, not fresh independent validation. Daily WAPDA definition not established; both simulated discharge definitions reported.']))
    write_csv(folder/'monthly.csv',monthly);write_csv(folder/'annual.csv',annual)
    files=[(folder/f,f) for f in ('summary.json','monthly.csv','annual.csv')]
    figdir=folder/'figures';figdir.mkdir(exist_ok=True)
    for field,label in [('outlet_mean_m3s','Mean discharge (m³/s)'),('snow_storage_end_m3','Snow storage (km³)'),('snowmelt','Seasonal snowmelt (km³/month)'),('land_et','Land ET (km³/month)')]:
        fig,ax=plt.subplots(figsize=(8,4))
        for name in cases:
            v=[np.mean([r[field] for r in monthly if r['case']==name and r['period'][:4]>='2006' and int(r['period'][5:])==m]) for m in range(1,13)]
            ax.plot(range(1,13),np.array(v)/(1 if field=='outlet_mean_m3s' else 1e9),label=name)
        if field=='outlet_mean_m3s': ax.plot(range(1,13),[np.mean([q for q,d in zip(obs,days) if d.month==m]) for m in range(1,13)],'k--',label='Observed')
        ax.set(xlabel='Month',ylabel=label,xticks=range(1,13));ax.legend(fontsize=8);ax.grid(alpha=.25);fig.tight_layout()
        for ext in ('png','pdf'):
            f=figdir/(field+'.'+ext);fig.savefig(f,dpi=200);files.append((f,str(f.relative_to(folder))))
        plt.close(fig)
    for name in cases:
        f=(folder if name in CASES else CONTROL)/name/'report.json';files.append((f,name+'/report.json'))
    return files


def main():
    p=argparse.ArgumentParser(description=__doc__); mode=p.add_mutually_exclusive_group();mode.add_argument('--pilot',action='store_true');mode.add_argument('--prepare-only',action='store_true');args=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        g,year,actual,prov=verify();prepare(g,prov)
        expected={r['date']:float(r['expected_temperature_C']) for r in read_csv(FORCING/'expected_temperature.csv')}
        forcing_files=[(FORCING/'report.json','forcing/report.json'),(FORCING/'elevation.csv','forcing/elevation.csv')]
        if args.prepare_only:
            archive(OUT,'5min_terrain_forcing.zip',forcing_files);return
        pilot=OUT/'pilot';pilot.mkdir(exist_ok=True)
        end=dt.date(2006,1,7)
        rows=run('T1_5min_p60','D3_5min_p60',pilot/'T1_5min_p60',end,year,prov,expected)
        require(np.isclose(rows[0]['area_m2'],g['area'].sum(),rtol=1e-5),'Pilot basin area mismatch')
        if args.pilot:
            archive(pilot,'5min_terrain_pilot.zip',forcing_files+[(pilot/'T1_5min_p60'/'report.json','pilot/report.json')]);return
        cases=controls(actual,year);folder=OUT/'historical';folder.mkdir(exist_ok=True)
        for name,control in CASES.items():
            rows=run(name,control,folder/name,hydro.LAST,year,prov,expected)
            require(np.isclose(rows[0]['area_m2'],g['area'].sum(),rtol=1e-5),'Terrain basin area mismatch')
            for r,c in zip(rows,cases[control]):
                require(r['date']==c['date'] and all(np.isclose(r[k],c[k],rtol=1e-10,atol=.01) for k in ('glacier_melt','glacier_rain','precipitation')),'Unchanged glacier or precipitation input differs')
            cases[name]=rows
        archive(folder,'5min_terrain_review.zip',forcing_files+compare(cases,folder))

if __name__=='__main__': main()
