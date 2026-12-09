"""Offline long-horizon forcing; one member at a time, immutable v0.3.0.

A block is a checkpoint, not a hydrological or glacier restart boundary.
This controller prepares forcing only. It never runs or initializes a model.
"""
from __future__ import annotations
import argparse
from contextlib import ExitStack
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import numpy as np
from .common import ROOT, DAYS, require, sha, read_json, write_csv, atomic_json
from . import ensemble_acquisition as acq, future_preparation as prep
from . import future_forcing as ff, future_projection as pilot
from . import fine_historical as fine, production as prod, prepare_climate as pc
from . import glaciers as legacy, terrain, input_audit as audit, acquire_climate as acquire

BLOCKS = [(2020, 2030)] + [(y, y+9) for y in range(2031,2100,10)]
NATIVE = 'daily_native.nc'
VARIABLES = tuple(prep.VARIABLES)
RESERVE = 8 * 1024**3


def dates(a,b):
    start=dt.date(a,1,1); stop=dt.date(b+1,1,1)
    return [start+dt.timedelta(days=i) for i in range((stop-start).days)]


def paths(model,scenario):
    key=Path(model.lower())/scenario
    return ROOT/'data/processed/5min/future/ensemble'/key, ROOT/'results/5min/future/ensemble'/key


def source_batches(model,scenario):
    """Bind actual local source files to the completed acquisition report."""
    path=acq.OUT/'report.json'; r=read_json(path)
    require(r['status']=='ENSEMBLE_RAW_CLIMATE_COMPLETE' and r['requested']==r['authenticated']==145 and not r['failure'] and not r.get('failures'), 'Full acquisition report incomplete')
    records={x['folder']:x for x in r['records']}
    require(len(records)==145, 'Acquisition record count differs')
    selected=list(acq.batches([model],[scenario])); result=[]; grid=None
    for b in selected:
        folder=acq.BASE/b['relative_folder']; rec=records[b['relative_folder']]; rp=folder/'receipt.json'
        require(rec['model']==model and rec['key']==b['key'] and sha(rp)==rec['receipt_sha256'], 'Acquisition receipt identity differs: '+str(rp))
        receipt=read_json(rp); info=acq.check_receipt(folder,b,receipt)
        xy=(info['grid_lat'],info['grid_lon'])
        require(grid is None or grid==xy,'Coordinate order differs'); grid=xy
        require(info['bytes']==rec['bytes'],'Acquisition byte count differs')
        result.append(dict(batch=b,folder=folder,receipt=receipt,digest=rec['receipt_sha256']))
        print('Authenticated source:',model,b['key'],flush=True)
    return result,sha(path)


def read_raw(sources,v,a,b,lat,lon):
    from netCDF4 import Dataset
    out=[]; actual=[]; first,last=dt.date(a,1,1),dt.date(b,12,31)
    for item in sources:
        batch=item['batch']
        if batch['end']<a or batch['start']>b: continue
        path=item['folder']/item['receipt']['validation'][v]['file']
        with Dataset(path) as ds:
            keys=[k for k in ds.variables if k.lower()==v]; require(len(keys)==1,'Ambiguous climate variable')
            k=keys[0]; require(ds[k].units==pc.META[v][0],'Unexpected raw units '+v)
            dd=legacy.dates(ds['time']); take=[i for i,d in enumerate(dd) if first<=d<=last]
            require(take and take==list(range(take[0],take[-1]+1)),'Noncontiguous source calendar')
            actual.extend(dd[i] for i in take)
            wy=fine.overlap_weights(fine.numeric(ds['lat'][:]),lat,True); wx=fine.overlap_weights(fine.numeric(ds['lon'][:]),lon)
            out.append(wy @ fine.numeric(ds[k][take[0]:take[-1]+1]) @ wx.T)
    require(actual==dates(a,b),'Source date coverage differs '+v)
    return np.concatenate(out,axis=0)


def mean_adjust(ref,obs,target,ref_month,target_month,mode):
    """Same calendar-month correction as v0.3.0; no pooled future-period fit."""
    ref,obs,target=map(np.asarray,(ref,obs,target)); require(ref.shape==obs.shape and target.shape[1:]==ref.shape[1:],'Climate shape mismatch')
    require(mode in ('add','ratio') and all(np.isfinite(x).all() for x in (ref,obs,target)),'Invalid climate input')
    out=np.empty_like(target,dtype=float); stats=[]
    for m in range(1,13):
        r=ref[ref_month==m]; o=obs[ref_month==m]; t=target[target_month==m]
        require(min(len(r),len(t))>0,'Incomplete monthly climate')
        base=r.mean(axis=0); observed=o.mean(axis=0)
        if mode=='add':
            factor=observed-base; corrected=r+factor; z=t+factor
        else:
            require(all((x>=0).all() for x in (r,o,t)),'Negative ratio input')
            require(not np.any((base<=0)&(observed>0)),'Positive ERA5 mean with zero GCM reference mean')
            factor=np.divide(observed,base,out=np.ones_like(base),where=base>0); corrected=r*factor; z=t*factor
        require(np.allclose(corrected.mean(axis=0),observed,rtol=1e-10,atol=1e-10),'Reference mean closure differs')
        out[target_month==m]=z
        stats.append(dict(month=m,method=mode,reference_era_mean=float(observed.mean()),reference_gcm_mean=float(base.mean()),raw_target_mean=float(t.mean()),adjusted_target_mean=float(z.mean()),correction_min=float(factor.min()),correction_max=float(factor.max()),unsupported_active_pixels=0))
    require(np.isfinite(out).all(),'Nonfinite adjusted climate')
    return out,stats


def precip_adjust(ref,obs,target,rm,tm,w):
    shape=target.shape; r=ref.reshape(len(ref),-1)*86400; o=obs.reshape(len(obs),-1)*86400; t=target.reshape(len(target),-1)*86400
    result=np.empty_like(t); stats=[]
    for m in range(1,13):
        rr=r[rm==m]; oo=o[rm==m]; tt=t[tm==m]
        z,info=ff.rank_adjust(rr,oo,tt,w)
        unsupported=int(np.count_nonzero(info['unsupported']&(w>0)))
        require(unsupported==0,'Future wet climate with dry ERA5 reference in active pixels; no unsupported precipitation introduced')
        result[tm==m]=z
        stats.append(dict(month=m,method='rank_regularized_block',reference_era_mean=float(oo.mean()),reference_gcm_mean=float(rr.mean()),raw_target_mean=float(tt.mean()),adjusted_target_mean=float(z.mean()),correction_min=float(info['ratio'].min()),correction_max=float(info['ratio'].max()),unsupported_active_pixels=unsupported))
    return result.reshape(shape)/86400,stats


def reserve(days,shape,nvars):
    # Conservative uncompressed payload plus metadata/temporary headroom.
    need=int(days*np.prod(shape)*nvars*4*1.1)+64*1024**2
    require(shutil.disk_usage(ROOT).free>=RESERVE+need,f'Insufficient disk for block: need {need/1024**3:.2f} GiB plus 8 GiB reserve')


def check_output(v,z):
    require(np.isfinite(z).all(),'Nonfinite output '+v)
    if v not in ('tas','tasmin','tasmax'): require((z>=0).all(),'Negative output '+v)
    if v=='huss': require((z<1).all(),'Invalid humidity')
    if v=='ps': require((z>0).all(),'Invalid pressure')


def compare_prefix(stage,model,scenario,block,kind,dd,names):
    """Exact encoded-value regression for the verified pilot; never overwrite it."""
    if (model,scenario,block)!=('GFDL-ESM4','ssp370',(2020,2030)): return []
    from netCDF4 import Dataset
    rows=[]
    frozen=read_json(pilot.OUT/'report.json'); require(frozen['status']=='BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL','Frozen pilot projection not complete')
    require(frozen['inputs']['provenance']['candidate']==sha(ff.CANDIDATE/'report.json') and frozen['inputs']['provenance']['fine']==sha(ff.FINE/'report.json') and frozen['inputs']['humidity']==sha(pilot.HUMID/'report.json'),'Frozen pilot forcing receipts differ')
    if kind=='native':
        folder=ff.CANDIDATE; old=read_json(folder/'report.json'); prod.authenticate_inputs(folder,old['outputs']); reference={v:folder/ff.NATIVE_NAME for v in names}; offset=len(DAYS)
    else:
        folder=ff.FINE; old=read_json(folder/'report.json'); prod.authenticate_inputs(folder,old['outputs']); hr=read_json(pilot.HUMID/'report.json'); prod.authenticate_inputs(pilot.HUMID,hr['outputs']); reference={v:(pilot.HUMID if v=='huss' else folder)/old['files'][v] for v in names}; offset=0
    for v,n in names.items():
        with Dataset(stage/n) as a,Dataset(reference[v]) as b:
            require(legacy.dates(a['time'])==dd and legacy.dates(b['time'])[offset:]==dd,'Pilot comparison dates differ')
            require(np.array_equal(a['lat'][:],b['lat'][:]) and np.array_equal(a['lon'][:],b['lon'][:]),'Pilot comparison grid differs')
            count=0; maximum=0.
            for i in range(0,len(dd),fine.CHUNK):
                j=min(i+fine.CHUNK,len(dd)); x=fine.numeric(a[v][i:j]); y=fine.numeric(b[v][offset+i:offset+j]); count+=int((x!=y).sum()); maximum=max(maximum,float(np.abs(x-y).max()))
            rows.append(dict(variable=v,different_values=count,maximum_absolute_difference=maximum))
            print('Pilot prefix',kind,v,'different values:',count,flush=True)
    if any(r['different_values'] for r in rows):
        _,out=paths(model,scenario); out.mkdir(parents=True,exist_ok=True); write_csv(out/f'{kind}_pilot_regression_failed.csv',rows)
        raise RuntimeError('2020–2030 encoded pilot regression differs; preserve previous release and investigate')
    _,out=paths(model,scenario); (out/f'{kind}_pilot_regression_failed.csv').unlink(missing_ok=True)
    return rows


def native_block(folder,sources,inputs,model,scenario,block,g):
    from netCDF4 import Dataset,date2num
    cached=fine.checkpoint(folder,inputs)
    if cached: return cached
    a,b=block; dd=dates(a,b); rm=np.array([d.month for d in DAYS]); tm=np.array([d.month for d in dd]); summaries=[]
    with Dataset(fine.NATIVE) as era:
        require(legacy.dates(era['time'])==DAYS,'ERA5 reference calendar differs')
        lat,lon=fine.numeric(era['lat'][:]),fine.numeric(era['lon'][:]); w=ff.native_weights(lat,lon,g); reserve(len(dd),(len(lat),len(lon)),len(VARIABLES))
        def read(v):
            require(era[v].units==pc.META[v][0],'ERA5 units differ '+v)
            return (read_raw(sources,v,2005,2019,lat,lon),fine.numeric(era[v][:]),read_raw(sources,v,a,b,lat,lon))
        with fine.staging(folder) as stage:
            with pc.create_nc(stage/NATIVE,lat,lon,VARIABLES) as dest:
                dest.source=f'{model} ISIMIP3b {scenario}; adjusted to ERA5 reference 2005–2019'
                dest.history='Monthly mean adjustment, temperature ranges; precipitation rank resampling with regularized block change; provisional'
                dest.spatial_method='Spherical overlap remap to native ERA5 grid'
                dest['time'][:]=date2num([dt.datetime.combine(d,dt.time()) for d in dd],dest['time'].units,dest['time'].calendar)
                def emit(v,z,s):
                    check_output(v,z)
                    for i in range(0,len(dd),fine.CHUNK): dest[v][i:min(i+fine.CHUNK,len(dd))]=z[i:min(i+fine.CHUNK,len(dd))]
                    summaries.extend(dict(variable=v,**r) for r in s); print('Native',a,b,v,flush=True)
                rt,ot,tt=read('tas'); center,s=mean_adjust(rt,ot,tt,rm,tm,'add'); emit('tas',center,s)
                for v,sign in [('tasmin',-1),('tasmax',1)]:
                    r,o,t=read(v); rr,oo,zz=sign*(r-rt),sign*(o-ot),sign*(t-tt)
                    require(min(rr.min(),oo.min(),zz.min())>=-1e-4,'Raw temperature ordering differs')
                    del r,o,t
                    z,s=mean_adjust(np.maximum(rr,0),np.maximum(oo,0),np.maximum(zz,0),rm,tm,'ratio'); emit(v,center+sign*z,s); del rr,oo,zz,z
                del rt,ot,tt,center
                for v in VARIABLES:
                    if v in ('tas','tasmin','tasmax'): continue
                    r,o,t=read(v)
                    if v=='pr':
                        z,s=precip_adjust(r,o,t,rm,tm,w)
                        # Document annual changes and extremes without interpreting GCM dates as observations.
                        ex=[]
                        for label,x in [('raw',t),('adjusted',z)]: ex.extend(dict(method=label,**row) for row in ff.annual_extremes(dd,x.reshape(len(dd),-1)@w*86400))
                        write_csv(stage/'annual_precipitation.csv',ex)
                    else: z,s=mean_adjust(r,o,t,rm,tm,'ratio')
                    emit(v,z,s); del r,o,t,z
            with Dataset(stage/NATIVE) as ds:
                require(legacy.dates(ds['time'])==dd,'Native output calendar differs')
                for i in range(0,len(dd),fine.CHUNK):
                    x={v:fine.numeric(ds[v][i:i+fine.CHUNK]) for v in VARIABLES}
                    for v,z in x.items(): check_output(v,z)
                    require((x['tasmin']<=x['tas']).all() and (x['tas']<=x['tasmax']).all(),'Encoded temperature order differs')
            write_csv(stage/'monthly_adjustment.csv',summaries)
            reg=compare_prefix(stage,model,scenario,block,'native',dd,{v:NATIVE for v in VARIABLES})
            if reg: write_csv(stage/'pilot_regression.csv',reg)
            fine.finish(stage,inputs,status='ENSEMBLE_NATIVE_BLOCK_PREPARED_PROVISIONAL',model=model,scenario=scenario,period=list(block),days=len(dd),files={v:NATIVE for v in VARIABLES},pilot_exact=bool(reg),precipitation_prior_mm_day=ff.PRIOR,limitations=['Decadal rank resampling preserves regularized monthly mean changes, not quantile trends or spatial storm dependence. Block edges may introduce discontinuities.','Other variables monthly mean corrected as in v0.3.0; no multivariate correction.'])
    return read_json(folder/'report.json')


def fine_block(folder,native,inputs,model,scenario,block,g):
    from netCDF4 import Dataset
    cached=fine.checkpoint(folder,inputs)
    if cached: return cached
    dd=dates(*block); y,x=g['y'],g['x']; reserve(len(dd),(len(g['lat']),len(g['lon'])),len(VARIABLES))
    with Dataset(native/NATIVE) as src,fine.staging(folder) as stage,ExitStack() as stack:
        lat,lon=fine.numeric(src['lat'][:]),fine.numeric(src['lon'][:]); require(legacy.dates(src['time'])==dd,'Native dates differ')
        wy=fine.overlap_weights(lat,g['lat'],True); wx=fine.overlap_weights(lon,g['lon']); h,_=audit.optional_orography(lat,lon,wy,wx,g); require(h is not None,'Missing elevation')
        maps=audit.map_fields(fine.STATIC/'landsurface/topo/dem.nc',g['lat'],g['lon']); require(len(maps)==1,'Ambiguous DEM'); dz=fine.numeric(maps[0][1][y,x])-h
        names={v:f'{v}_daily_{block[0]}_{block[1]}.nc' for v in VARIABLES}; dest={v:stack.enter_context(pc.create_nc(stage/n,g['lat'],g['lon'],[v])) for v,n in names.items()}
        for v,d in dest.items():
            d.source=f'{model} {scenario} adjusted to ERA5'; d.history='5min overlap remap, historical terrain correction, encoded active-cell humidity cap'; d.spatial_method='spherical rectangular overlap; active-cell terrain correction'; require(d['time'].units==src['time'].units and d['time'].calendar==src['time'].calendar,'Time encoding differs')
        daily=[]; count=0; maximum=0.; ranges={v:[float('inf'),-float('inf')] for v in VARIABLES}
        for i in range(0,len(dd),fine.CHUNK):
            sl=slice(i,min(i+fine.CHUNK,len(dd))); z={v:wy @ fine.numeric(src[v][sl]) @ wx.T for v in VARIABLES}; active={v:z[v][:,y,x] for v in terrain.FIELDS}
            new,_=terrain.adjust(active['tas'],active['tasmin'],active['tasmax'],active['ps'],active['huss'],dz)
            for v,value in new.items(): z[v][:,y,x]=value
            # Match the pilot: humidity safeguard operates on the stored f4 T/P/q.
            z={v:val.astype('f4') for v,val in z.items()}; old=z['huss'][:,y,x].astype(float); q=pilot.cap_humidity(old,z['tas'][:,y,x].astype(float),z['ps'][:,y,x].astype(float)); count+=int((q<old).sum()); maximum=max(maximum,float((old-q).max())); z['huss'][:,y,x]=q
            require((z['tasmin']<=z['tas']).all() and (z['tas']<=z['tasmax']).all(),'Encoded fine temperature order differs')
            for v,d in dest.items():
                check_output(v,z[v]); d['time'][sl]=src['time'][sl]; d[v][sl]=z[v]; active=z[v][:,y,x]; ranges[v]=[min(ranges[v][0],float(active.min())),max(ranges[v][1],float(active.max()))]
            for k,day in enumerate(dd[sl]): daily.append(dict(date=str(day),precip_mm=float(np.average(z['pr'][k,y,x],weights=g['area'])*86400),temperature_C=float(np.average(z['tas'][k,y,x],weights=g['area'])-273.15)))
            if i%(12*fine.CHUNK)==0: print('Fine forcing',block,i,'/',len(dd),flush=True)
        stack.close()
        for v,n in names.items():
            with Dataset(stage/n) as ds:
                require(legacy.dates(ds['time'])==dd and np.array_equal(ds['lat'][:],g['lat']) and np.array_equal(ds['lon'][:],g['lon']) and ds[v].units==pc.META[v][0],'Fine output grid/calendar/units differ')
                for i in range(0,len(dd),fine.CHUNK): check_output(v,fine.numeric(ds[v][i:i+fine.CHUNK]))
        write_csv(stage/'basin_daily.csv',daily)
        reg=compare_prefix(stage,model,scenario,block,'fine',dd,names)
        if reg: write_csv(stage/'pilot_regression.csv',reg)
        fine.finish(stage,inputs,status='ENSEMBLE_FINE_BLOCK_PREPARED_PROVISIONAL',model=model,scenario=scenario,period=list(block),days=len(dd),files=names,ranges=ranges,humidity_corrected_cell_days=count,maximum_humidity_reduction=maximum,pilot_exact=bool(reg),limitations=['Frozen historical terrain correction, daily mean RH capped at saturation; no subdaily validation.'])
    return read_json(folder/'report.json')


def run(model,scenario,stage):
    from .setup_inputs import verify_static5
    base,out=paths(model,scenario); out.mkdir(parents=True,exist_ok=True); base.mkdir(parents=True,exist_ok=True)
    records=[]; review=[]; completed_days=[]
    suffix='_native' if stage=='native' else ''
    report_path=out/f'forcing{suffix}_report.json'
    try:
        sources,acquisition=source_batches(model,scenario); g=fine.grid(); native_hash=fine.climate_inputs()['native']; static=ROOT/'config/spatial_5min_manifest.json'; verify_static5(fine.STATIC,read_json(static)); provenance=prod.REFERENCE['terrain_provenance']; require(sha(acquire.STATIC)==provenance['geopotential'] and sha(static)==provenance['static_manifest'],'Frozen terrain inputs differ')
        common=dict(model=model,scenario=scenario,acquisition=acquisition,receipts={s['batch']['key']:s['digest'] for s in sources},era5=native_hash,routing=sha(fine.ROUTING/'report.json'),implementation=sha(Path(__file__)),rank_implementation=sha(Path(ff.__file__)),mean_implementation=sha(Path(ff.fc.__file__)),terrain_implementation=sha(Path(terrain.__file__)),humidity_implementation=sha(Path(pilot.__file__)),prior_mm_day=ff.PRIOR)
        for block in BLOCKS:
            label=f'{block[0]}_{block[1]}'; native=base/label/'native'; meteo=base/label/'fine'; ip=dict(**common,period=list(block))
            nr=native_block(native,sources,ip,model,scenario,block,g); record=dict(period=list(block),days=nr['days'],native_report=str((native/'report.json').relative_to(ROOT)),native_sha256=sha(native/'report.json'),native_pilot_exact=nr['pilot_exact'])
            for name in ('report.json','monthly_adjustment.csv','annual_precipitation.csv','pilot_regression.csv'):
                if (native/name).is_file(): review.append((native/name,f'{label}/native/{name}'))
            if stage!='native':
                fr=fine_block(meteo,native,dict(**ip,native=record['native_sha256'],static=sha(static),geopotential=sha(acquire.STATIC)),model,scenario,block,g)
                record.update(fine_report=str((meteo/'report.json').relative_to(ROOT)),fine_sha256=sha(meteo/'report.json'),fine_pilot_exact=fr['pilot_exact'])
                for name in ('report.json','basin_daily.csv','pilot_regression.csv'):
                    if (meteo/name).is_file(): review.append((meteo/name,f'{label}/fine/{name}'))
            records.append(record); completed_days.extend(dates(*block)); atomic_json(out/'progress.json',dict(blocks=records,completed_days=len(completed_days),stage=stage)); print('Completed forcing block',label,flush=True)
        require(completed_days==dates(2020,2100),'Long-horizon calendar differs')
        atomic_json(report_path,dict(status='ENSEMBLE_NATIVE_FORCING_COMPLETE_PROVISIONAL' if stage=='native' else 'ENSEMBLE_MEMBER_FORCING_COMPLETE_PROVISIONAL',inputs=common,blocks=records,days=len(completed_days),stage=stage,limitations=['Forcing only; continuous OGGM/CWatM production through 2100 is not yet authorized.','Independent snow validation deferred; precipitation and geometry scientific limitations remain.']))
        (out/'failure.json').unlink(missing_ok=True)
        terrain.archive(out,f'5min_ensemble_forcing_{model.lower()}_{scenario}{suffix}_review.zip',[(report_path,'report.json'),*review]); print(read_json(report_path)['status'],flush=True)
    except Exception as exc:
        atomic_json(out/'failure.json',dict(error=str(exc),error_class=type(exc).__name__,completed_blocks=records,stage=stage)); terrain.archive(out,f'5min_ensemble_forcing_{model.lower()}_{scenario}{suffix}_blocked.zip',[(out/'failure.json','failure.json'),*review,*[(p,p.name) for p in out.glob('*_pilot_regression_failed.csv')]]); raise


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--model',choices=acq.MODELS,default='GFDL-ESM4'); p.add_argument('--scenario',choices=acq.SCENARIOS,default='ssp370'); p.add_argument('--stage',choices=('native','all'),default='all'); args=p.parse_args()
    _,out=paths(args.model,args.scenario); out.mkdir(parents=True,exist_ok=True)
    with (out/'.forcing.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB); run(args.model,args.scenario,args.stage)

if __name__=='__main__': main()
