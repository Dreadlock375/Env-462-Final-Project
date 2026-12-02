"""Offline ERA5-grid monthly mean adjustment of the acquired GCM pilot.

This preserves additive temperature and multiplicative precipitation changes,
not quantiles, extremes or wet-day frequencies. It is a candidate input only.
"""
from __future__ import annotations
import datetime as dt
from pathlib import Path
import numpy as np
from .common import ROOT, DAYS, require, sha, read_json, write_csv
from . import future_preparation as p, fine_historical as fine, production as prod, glaciers as legacy, prepare_climate as pc

OUT=ROOT/'data/processed/5min/future/gfdl-esm4/ssp370/native_025deg'
DATES=[dt.date(2005,1,1)+dt.timedelta(days=i) for i in range((dt.date(2031,1,1)-dt.date(2005,1,1)).days)]


def adjust(raw, era, months, refmask, mode):
    """One fixed correction per calendar month/pixel; fail unidentifiable ratios."""
    result=np.empty_like(raw,dtype=float); stats=[]
    for m in range(1,13):
        take=months==m; hist=take&refmask; obs=era[months[refmask]==m].mean(axis=0); base=raw[hist].mean(axis=0)
        require(np.isfinite(obs).all() and np.isfinite(base).all(),'Invalid reference climate')
        if mode=='add':
            factor=obs-base; result[take]=raw[take]+factor
        else:
            require((raw[take]>=0).all() and (obs>=0).all(),'Negative ratio input')
            require(not np.any((base<=0)&(obs>0)),'Positive ERA5 mean with zero GCM reference mean')
            # A zero/zero reference leaves projected values unchanged; a zero
            # ERA5 mean with positive GCM mean removes all future precipitation.
            factor=np.divide(obs,base,out=np.ones_like(obs),where=base>0)
            result[take]=raw[take]*factor
        require(np.allclose(result[hist].mean(axis=0),obs,rtol=1e-10,atol=1e-10),'Reference mean closure failed')
        require(np.isfinite(result[take]).all(),'Nonfinite adjusted climate')
        stats.append((m,obs,base,factor,result[hist].mean(axis=0)))
    return result,stats


def run():
    from netCDF4 import Dataset,date2num
    source=p.request_plan(); receipts={}; files={}
    for key,payload in source['requests'].items():
        folder=p.RAW/key; receipt=folder/'receipt.json'; r=read_json(receipt)
        require(r['request']==payload,'Climate request differs: '+key); prod.authenticate_inputs(folder,r['files'])
        require(p.validate_cutout(folder,r['files'],key)==r['validation'],'Climate receipt differs: '+key)
        receipts[key]=sha(receipt); files[key]={v:folder/r['validation'][v]['file'] for v in p.VARIABLES}
    native=fine.climate_inputs()['native']; require(sha(fine.NATIVE)==native,'Native ERA5 changed')
    inputs=dict(receipts=receipts,native=native,implementation=sha(Path(__file__)))
    if fine.checkpoint(OUT,inputs): return OUT/'report.json'
    months=np.array([d.month for d in DATES]); refmask=np.array([d.year<=2019 for d in DATES]); future=np.array([d.year>=2020 for d in DATES]); require(list(np.array(DATES)[refmask])==list(DAYS),'Reference dates differ')
    with Dataset(fine.NATIVE) as era,fine.staging(OUT) as stage:
        lat,lon=fine.numeric(era['lat'][:]),fine.numeric(era['lon'][:]); require(legacy.dates(era['time'])==DAYS,'ERA5 dates differ')
        def read_raw(v):
            result=[]; dates=[]; grid=None
            for paths in files.values():
                with Dataset(paths[v]) as ds:
                    k=next(k for k in ds.variables if k.lower()==v); require(ds[k].units==pc.META[v][0],'GCM units differ: '+v)
                    y,x=fine.numeric(ds['lat'][:]),fine.numeric(ds['lon'][:]);
                    if grid is None: grid=(y,x)
                    require(np.array_equal(grid[0],y) and np.array_equal(grid[1],x),'GCM grid differs between periods')
                    dsdates=legacy.dates(ds['time']); idx=np.array([d.year>=2005 for d in dsdates]); dates.extend(d for d in dsdates if d.year>=2005)
                    wy=fine.overlap_weights(y,lat,True); wx=fine.overlap_weights(x,lon)
                    result.append(wy @ fine.numeric(ds[k][idx]) @ wx.T)
            require(dates==DATES,'Combined GCM calendar differs'); return np.concatenate(result,axis=0)
        def read_era(v):
            require(era[v].units==pc.META[v][0],'ERA5 units differ: '+v); return fine.numeric(era[v][:])
        rows=[]
        with pc.create_nc(stage/'adjusted_daily_2005_2030.nc',lat,lon,p.VARIABLES) as dest:
            dest.source='GFDL-ESM4 ISIMIP3b SSP3-7.0; regional overlap remap and monthly mean correction to ERA5'
            dest.history='Candidate mean adjustment; 2005-2019 reference; no quantile or wet-day adjustment; no terrain correction'
            dest['time'][:]=date2num([dt.datetime.combine(d,dt.time()) for d in DATES],dest['time'].units,dest['time'].calendar)
            def process(v,raw,obs,mode,center=None):
                result,stats=adjust(raw,obs,months,refmask,mode)
                for m,e,g,f,a in stats:
                    mask=(months==m)&future; q=raw[mask].mean(axis=0); adj=result[mask].mean(axis=0)
                    predicted=(q-g) if mode=='add' else q*f
                    actual=(adj-a) if mode=='add' else adj
                    require(np.allclose(actual,predicted,rtol=1e-9,atol=1e-9),'Projected change not preserved')
                    rows.append(dict(variable=v,month=m,method=mode,era_reference_mean=float(e.mean()),gcm_reference_mean=float(g.mean()),adjusted_reference_mean=float(a.mean()),gcm_future_mean=float(q.mean()),adjusted_future_mean=float(adj.mean()),correction_min=float(f.min()),correction_max=float(f.max()),zero_reference_pixels=int((g==0).sum())))
                if center is not None: result=center-result if v=='tasmin' else center+result
                require(np.isfinite(result).all(),'Invalid output '+v)
                if v not in ('tas','tasmin','tasmax'): require((result>=0).all(),'Negative output '+v)
                if v=='huss': require((result<1).all(),'Invalid humidity')
                if v=='ps': require((result>0).all(),'Invalid pressure')
                dest[v][:]=result
                print('Adjusted',v,flush=True); return result
            raw_t,era_t=read_raw('tas'),read_era('tas'); center=process('tas',raw_t,era_t,'add')
            for v,sign in [('tasmin',-1),('tasmax',1)]:
                raw,obs=sign*(read_raw(v)-raw_t),sign*(read_era(v)-era_t)
                require(raw.min()>=-1e-4 and obs.min()>=-1e-4,'Temperature ordering differs')
                process(v,np.maximum(raw,0),np.maximum(obs,0),'ratio',center)
            del raw_t,era_t,center
            for v in p.VARIABLES:
                if v not in ('tas','tasmin','tasmax'): process(v,read_raw(v),read_era(v),'ratio')
        with Dataset(stage/'adjusted_daily_2005_2030.nc') as ds:
            require(legacy.dates(ds['time'])==DATES,'Adjusted calendar differs')
            for i in range(0,len(DATES),31):
                x={v:fine.numeric(ds[v][i:i+31]) for v in p.VARIABLES}; require((x['tasmin']<=x['tas']).all() and (x['tas']<=x['tasmax']).all(),'Encoded temperature ordering differs')
        write_csv(stage/'monthly_adjustment.csv',rows)
        fine.finish(stage,inputs,status='MONTHLY_MEAN_ADJUSTMENT_CANDIDATE_COMPLETE',reference=[2005,2019],future=[2020,2030],days=len(DATES),grid_shape=[len(lat),len(lon)],limitations=['Not quantile adjustment; wet-day frequency and extremes not corrected.','Temperature ranges adjusted separately to preserve ordering.','No 5-minute terrain adjustment yet.','No independent out-of-sample or extreme-event validation.','Zero/zero ratio reference uses factor one; zero ERA5 with positive GCM mean uses factor zero.'])
    return OUT/'report.json'


def main():
    import fcntl
    from . import terrain
    OUT.parent.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.climate_adjustment.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run()
        terrain.archive(OUT,'5min_future_climate_review.zip',[(OUT/n,n) for n in ('report.json','monthly_adjustment.csv')])
        print('MONTHLY_MEAN_ADJUSTMENT_CANDIDATE_COMPLETE',flush=True)

if __name__=='__main__': main()
