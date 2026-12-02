"""Local future OGGM adapter pilot. No basin CWatM simulation is authorized.

Use the original ERA5 reference pixel and calibrated model parameters. The
future climate file has its own suffix and honest source label; do not alter
historical climate, geometry or mass balance calibration files.
"""
from __future__ import annotations
from collections import defaultdict
import datetime as dt
import fcntl
import math
from pathlib import Path
import shutil
import numpy as np
from .common import ROOT, CONFIG, require, sha, read_json, write_csv, atomic_json
from . import future_forcing as ff, future_terminal as term, transient_basin as b, transient as tr
from . import glacier_physics as physics, glaciers as legacy, fine_historical as fine, production as prod, terrain

OUT=ff.OUT/'glacier_pilot'
WORK=ROOT/'working/future_glacier_pilot'
SUFFIX='_gfdl_ssp370_candidate'
INIT='_verified_2020'
YEARS=np.arange(2020,2032)
SOURCE='GFDL-ESM4 ISIMIP3b SSP3-7.0 adjusted to ERA5 (provisional distribution candidate)'


def month_rows(dates, t, p):
    require(list(dates)==ff.FUTURE and len(dates)==len(t)==len(p) and np.isfinite(t).all() and np.isfinite(p).all() and (p>=0).all(),'Invalid glacier daily climate')
    rows=defaultdict(list)
    for d,a,z in zip(dates,t,p): rows[d.year,d.month].append((d,float(a),float(z)))
    require(list(rows)==[(y,m) for y in range(2020,2031) for m in range(1,13)],'Glacier climate months differ')
    return rows


def monthly_values(rows):
    times=[]; t=[]; p=[]
    for (y,m),rs in rows.items():
        times.append(dt.datetime(y,m,1)); t.append(float(np.mean([r[1] for r in rs]))); p.append(math.fsum(r[2] for r in rs))
    return times,np.array(t),np.array(p)


def prepare_climate(gd, historical, native):
    from netCDF4 import Dataset
    # Historical calibration is checked against the original, unsuffixed ERA5
    # file by OGGM 1.6.3. The future suffix is independently read back.
    with Dataset(historical) as ds:
        require(ds.climate_source.strip().upper()=='ERA5','Unexpected original climate')
        h=float(ds.ref_hgt); x=float(ds.ref_pix_lon)%360; y=float(ds.ref_pix_lat)
    with Dataset(native) as ds:
        lat,lon=fine.numeric(ds['lat'][:]),fine.numeric(ds['lon'][:]); dates=legacy.dates(ds['time']); require(dates==ff.fc.DATES,'Native climate dates differ')
        i,j=legacy.exact_index(lat,y),legacy.exact_index(lon,x); offset=len(dates)-len(ff.FUTURE)
        require(ds['tas'].units=='K' and ds['pr'].units=='kg m-2 s-1','Unexpected native units')
        rows=month_rows(dates[offset:],fine.numeric(ds['tas'][offset:,i,j])-273.15,fine.numeric(ds['pr'][offset:,i,j])*86400)
    times,t,p=monthly_values(rows)
    gd.write_monthly_climate_file(times,p,t,h,x,y,source=SOURCE,filesuffix=SUFFIX,calendar='proleptic_gregorian')
    target=Path(gd.get_filepath('climate_historical',filesuffix=SUFFIX))
    with Dataset(target) as ds:
        require(legacy.dates(ds['time'])==[z.date() for z in times] and ds.climate_source==SOURCE and ds.ref_hgt==h and ds.ref_pix_lon==x and ds.ref_pix_lat==y,'Future OGGM climate metadata differs')
        require(np.allclose(fine.numeric(ds['temp'][:]),t,rtol=1e-7,atol=1e-5) and np.allclose(fine.numeric(ds['prcp'][:]),p,rtol=1e-7,atol=1e-5),'Future monthly climate encoding differs')
    return rows,target,dict(latitude=y,longitude=x,elevation_m=h)


def check_series(daily,monthly,area=None,volume=None):
    require(daily.shape==(len(ff.FUTURE),3) and monthly.shape==(11,12,3),'Future flux shape differs')
    require(all(np.isfinite(x).all() and (x>=0).all() for x in (daily,monthly)),'Invalid future flux')
    i=0
    for y in range(2020,2031):
        for m in range(1,13):
            n=(dt.date(y+(m==12),m%12+1,1)-dt.date(y,m,1)).days
            require(np.allclose(daily[i:i+n].sum(axis=0),monthly[y-2020,m-1],rtol=1e-11,atol=1e-6),'Future monthly flux closure differs'); i+=n
    require(i==len(daily),'Future daily coverage differs')
    if area is not None:
        require(area.shape==volume.shape==(12,) and all(np.isfinite(x).all() and (x>=0).all() for x in (area,volume)) and np.all((area>0)==(volume>0)),'Invalid future geometry')


def dynamic(gd, rows, state, receipt, cfg, tasks, utils):
    import xarray as xr
    from oggm.core.flowline import FileModel
    from oggm.core.massbalance import MonthlyTIModel
    init=Path(gd.get_filepath('model_geometry',filesuffix=INIT)); shutil.copy2(state,init); require(sha(init)==receipt['outputs']['model_geometry.nc'],'Terminal geometry copy differs')
    dynamics=receipt['dynamics']; require(set(dynamics)=={'glen_a','fs'} and dynamics['glen_a']>0 and dynamics['fs']>=0,'Missing or invalid historical dynamics')
    require(not gd.is_tidewater and not gd.is_lake_terminating and not receipt['extinct'],'Unsupported pilot glacier type')
    tasks.run_with_hydro(gd,run_task=tasks.run_from_climate_data,ys=2020,ye=2031,output_filesuffix=SUFFIX,climate_input_filesuffix=SUFFIX,init_model_filesuffix=INIT,init_model_yr=2020,store_monthly_hydro=True,store_model_geometry=True,store_monthly_step=False,**dynamics)
    diag=Path(gd.get_filepath('model_diagnostics',filesuffix=SUFFIX)); geom=Path(gd.get_filepath('model_geometry',filesuffix=SUFFIX))
    with xr.open_dataset(diag,decode_times=False) as ds:
        require(np.array_equal(ds.time.values,YEARS) and np.array_equal(ds.calendar_month_2d.values,np.arange(1,13)),'Future geometry calendar differs')
        a=np.asarray(ds.area_m2.values,float); v=np.asarray(ds.volume_m3.values,float)
        require(np.allclose([a[0],v[0]],[receipt['area_m2'],receipt['volume_m3']],rtol=1e-8,atol=.01) and np.allclose(a[:-1],ds.on_area.values[:-1],rtol=1e-8,atol=.01),'2020 starting geometry differs')
        monthly=np.stack([np.asarray(ds[k+'_monthly'].values[:-1],float) for k in tr.FLUXES],axis=-1)/1000
        mb=np.asarray(ds.model_mb.values[:-1],float)
        if 'calving_m3' in ds: require(np.allclose(ds.calving_m3.values,0,rtol=0,atol=1e-9),'Calving not supported')
    fmod=FileModel(str(geom)); model=MonthlyTIModel(gd,input_filesuffix=SUFFIX,bias=0); rho=float(cfg.PARAMS['ice_density']); daily=[]; mass=[]; fallback=np.zeros(3)
    for i,y in enumerate(range(2020,2031)):
        fmod.run_until(y); h=np.concatenate([np.asarray(f.surface_h,float) for f in fmod.fls]); ar=np.concatenate([np.asarray(f.bin_area_m2,float) for f in fmod.fls]); require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all() and math.isclose(ar.sum(),a[i],rel_tol=1e-8,abs_tol=.01),'Future bin area differs')
        mass.append(tr.mass_gate(monthly[i,:,2].sum()*1000,monthly[i,:,0].sum()*1000,v[i],v[i+1],rho,mb[i]))
        for j in range(12):
            field=physics.climate_month(model,y,j+1,rows[y,j+1],h,utils.date_to_floatyear); w=[field['pdd']@ar,field['rain']@ar,field['snow']@ar]; fb=(field['rain']+field['snow'])@ar; cols=[]
            for k in range(3):
                z,method=tr.allocate(float(monthly[i,j,k]),w[k],fb); cols.append(z)
                if method not in ('zero','weighted'): fallback[k]+=monthly[i,j,k]
            daily.extend(np.column_stack(cols))
    daily=np.asarray(daily); check_series(daily,monthly,a,v); require(sha(init)==receipt['outputs']['model_geometry.nc'],'Initial geometry changed')
    return daily,monthly,a,v,dict(max_mass_residual_kg=float(max(map(abs,mass))),allocation_fallback_m3=fallback.tolist(),ice_density_kg_m3=rho,geometry_sha256=sha(geom),diagnostics_sha256=sha(diag)),geom,diag


def fixed(gd, rows, original, utils):
    from oggm.core.massbalance import MonthlyTIModel
    h,ar=physics.glacier_bin_geometry(gd.read_pickle('model_flowlines'))
    require(np.isclose(ar.sum(),float(original['glacier_area_m2']),rtol=1e-8,atol=.01),'Fixed historical modeled area differs')
    model=MonthlyTIModel(gd,input_filesuffix=SUFFIX); daily=[]; monthly=[]
    for y,m in rows:
        f=physics.climate_month(model,y,m,rows[y,m],h,utils.date_to_floatyear)
        melt,rain,snow,_=physics.split_daily_month(f,ar)
        a=np.column_stack([z@ar/1000 for z in (melt,rain,snow)]); daily.extend(a); monthly.append(a.sum(axis=0))
    daily=np.asarray(daily); monthly=np.asarray(monthly).reshape(11,12,3); check_series(daily,monthly)
    return daily,monthly,dict(modeled_area_m2=float(ar.sum()),net_snow_minus_melt_m3=float(daily[:,2].sum()-daily[:,0].sum()),limitations=['Climate-driven fixed geometry diagnostic only; no finite ice inventory or annual volume trajectory.','Monthly melt/rain/snow constrained to original fixed-geometry OGGM model.','Not approved for long-term or basin-wide future flux until finite ice treatment is resolved.'])


def run():
    import oggm
    from oggm import cfg,workflow,utils,tasks
    require(oggm.__version__==CONFIG['oggm_version'],'OGGM version differs')
    mr,_=term.reference(); c=read_json(ff.CANDIDATE/'report.json'); require(c['status']=='PRECIPITATION_DISTRIBUTION_CANDIDATE_PREPARED_NOT_ACCEPTED','Invalid candidate'); prod.authenticate_inputs(ff.CANDIDATE,c['outputs']); native=ff.CANDIDATE/ff.NATIVE_NAME
    report=read_json(ff.OUT/'handoff.json'); require(report['status']=='2020_HANDOFF_CAPACITY_PASSED_NOT_PROJECTION_READY','2020 handoff incomplete'); prod.authenticate_inputs(ff.OUT,report['outputs'])
    require(report['terminal_report']==sha(term.OUT/'report.json') and report['restart_report']==sha(ff.restart.OUT/'report.json'),'Handoff references differ')
    require(sha(fine.PRODUCTION)==mr['inputs']['provenance']['fixed'],'Fixed reference differs')
    entries={e['rgi_id']:e for e in read_json(fine.PRODUCTION)['entries']}; historical=read_json(tr.OUT/'report.json'); require(sha(tr.OUT/'report.json')==mr['inputs']['provenance']['glacier_pilot'],'Hassanabad reference differs')
    state=term.existing(tr.GID,mr); require(state and state['calibration']==historical['transient_calibration'] and state['dynamics']==historical['dynamics'],'Hassanabad terminal parameters differ')
    cfg.initialize_minimal(logging_level='WARNING'); WORK.mkdir(parents=True,exist_ok=True); cfg.PATHS['working_dir']=str(WORK)
    for k,val in dict(border=80,rgi_version='62',baseline_climate='ERA5',use_multiprocessing=False,continue_on_error=False,auto_skip_task=False,store_model_geometry=True,has_internet=False).items(): cfg.PARAMS[k]=val
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    statuses=[]
    for gid in [tr.GID,*sorted(b.FIXED_FALLBACK_IDS)]:
        kind='dynamic' if gid==tr.GID else 'fixed_diagnostic'; folder=OUT/gid; source=WORK/'per_glacier'/gid[:8]/gid[:11]/gid
        fixed_r=None
        if kind=='dynamic': expected=historical['source_sha256']; state_sha=state['outputs']['model_geometry.nc']; level=4
        else:
            entry=entries[gid]; rpath=ROOT/entry['source_directory']/'report.json'; require(sha(rpath)==entry['report_sha256'],'Fixed glacier report differs'); fixed_r=read_json(rpath); expected=fixed_r['model_source_sha256']; state_sha=None; level=3
        inputs=dict(candidate=sha(ff.CANDIDATE/'report.json'),handoff=sha(ff.OUT/'handoff.json'),implementation=sha(Path(__file__)),source_hashes=expected,terminal_geometry=state_sha)
        if fine.checkpoint(folder,inputs):
            statuses.append(dict(rgi_id=gid,kind=kind,status=read_json(folder/'report.json')['status'])); continue
        require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
        try:
            # Reuse only a copy of the original pilot glacier directory; never
            # write a future climate file into a historical glacier directory.
            if source.exists(): shutil.rmtree(source)
            if kind=='dynamic':
                old=tr.WORK/'per_glacier'/gid[:8]/gid[:11]/gid
                if old.is_dir(): shutil.copytree(old,source)
            if source.exists(): gd=utils.GlacierDirectory(gid,base_dir=str(WORK/'per_glacier'))
            else:
                _,archive=b.archive_location(gid[:11]); archive=Path(str(archive).replace('/L4/','/L3/')) if level==3 else archive
                require(archive.is_file() and archive.stat().st_size>0,'Local OGGM archive missing: '+str(archive))
                gd,=workflow.init_glacier_directories([gid],from_prepro_level=level,prepro_base_url=CONFIG['era5_archive'],prepro_border=80,prepro_rgi_version='62')
            require(Path(gd.dir).resolve()==source.resolve() and all(sha(source/n)==digest for n,digest in expected.items()),'Original OGGM source differs')
            cal=read_json(source/'mb_calib.json'); require(cal['rgi_id']==gid and cal['baseline_climate_source']=='ERA5' and all(cfg.PARAMS[k]==v for k,v in cal['mb_global_params'].items()),'Calibration configuration differs')
            require(cal==(state['calibration'] if kind=='dynamic' else fixed_r['calibration']),'Calibration differs')
            rows,climate,location=prepare_climate(gd,source/'climate_historical.nc',native)
            with fine.staging(folder) as stage:
                shutil.copy2(climate,stage/'climate_future.nc')
                if kind=='dynamic':
                    daily,monthly,a,v,extra,geom,diag=dynamic(gd,rows,term.STATES/gid/'model_geometry.nc',state,cfg,tasks,utils)
                    shutil.copy2(geom,stage/'model_geometry.nc'); shutil.copy2(diag,stage/'model_diagnostics.nc')
                    write_csv(stage/'annual_geometry.csv',[dict(year=int(y),area_m2=float(x),volume_m3=float(z)) for y,x,z in zip(YEARS,a,v)])
                    np.savez_compressed(stage/'series.npz',daily=daily,monthly=monthly,area=a,volume=v)
                    status='DYNAMIC_CONTINUATION_PILOT_COMPLETE_PROVISIONAL'
                else:
                    daily,monthly,extra=fixed(gd,rows,fixed_r,utils); np.savez_compressed(stage/'series.npz',daily=daily,monthly=monthly); status='FIXED_FUTURE_FLUX_DIAGNOSTIC_ONLY'
                write_csv(stage/'daily.csv',[dict(date=str(d),melt_m3=float(row[0]),rain_m3=float(row[1]),snowfall_m3=float(row[2])) for d,row in zip(ff.FUTURE,daily)])
                require(all(sha(source/n)==digest for n,digest in expected.items()),'Original source modified')
                fine.finish(stage,inputs,status=status,rgi_id=gid,reference_pixel=location,calibration=cal,**extra)
            statuses.append(dict(rgi_id=gid,kind=kind,status=status)); print(gid,status,flush=True)
        except Exception as exc:
            statuses.append(dict(rgi_id=gid,kind=kind,status='BLOCKED',error=str(exc))); print(gid,'BLOCKED',str(exc),flush=True)
    atomic_json(OUT/'report.json',dict(status='FUTURE_GLACIER_ADAPTER_PILOT_COMPLETE_PROVISIONAL' if all(x['status']!='BLOCKED' for x in statuses) else 'FUTURE_GLACIER_ADAPTER_PILOT_BLOCKED',glaciers=statuses,limitations=['Single dynamic continuation pilot, not basin-wide future glacier export.','Seven terminally extinct glaciers have zero ice area/flux in handoff policy; no regrowth provisionally.','Four fixed-geometry diagnostic fluxes do not authorize future basin-wide coupling.']))
    files=[(OUT/'report.json','report.json')]
    for gid in [tr.GID,*sorted(b.FIXED_FALLBACK_IDS)]:
        for name in ('report.json','daily.csv','annual_geometry.csv'):
            path=OUT/gid/name
            if path.is_file(): files.append((path,gid+'/'+name))
    terrain.archive(OUT,'5min_future_glacier_pilot_review.zip',files)
    require(all(x['status']!='BLOCKED' for x in statuses),'Future glacier pilot blocked; see review archive')


def main():
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB); run()

if __name__=='__main__': main()
