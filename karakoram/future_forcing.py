"""Offline projection forcing candidate and authenticated 2020 handoff.

This does not authorize a basin-wide projection. Historical files are read-only.
The precipitation experiment preserves regularized monthly mean changes, not
quantile trends; ranks use GCM dates, never the dates of observed events.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from contextlib import ExitStack
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import numpy as np
from .common import ROOT, DAYS, require, sha, read_json, read_csv, write_csv, atomic_json
from . import future_climate as fc, future_preparation as prep, future_terminal as term, future_restart as restart
from . import fine_historical as fine, production as prod, prepare_climate as pc, glaciers as legacy
from . import terrain, input_audit as audit, acquire_climate as acquire, transient_basin as b, fine_glaciers as inv

BASE=fc.OUT.parent
CANDIDATE=BASE/'distribution_candidate_025deg'
FINE=BASE/'distribution_candidate_5min'
OUT=ROOT/'results/5min/future/forcing'
START=dt.date(2020,1,1)
END=dt.date(2030,12,31)
FUTURE=[d for d in fc.DATES if d>=START]
PRIOR=.1  # mm/day: shrink noisy dry-cell monthly mean ratios towards basin ratio
WET=1.0  # mm/day (ETCCDI wet-day definition)
NATIVE_NAME='candidate_daily_2005_2030.nc'


def rank_adjust(raw_ref, obs_ref, target, weights, prior=PRIOR):
    """Rank-resample reference observations and impose a regularized mean change.

    Inputs are mm/day, shape (time, flattened grid). Local ranks retain GCM
    ordering except ties, which use regional daily precipitation as a secondary
    key. This can change spatial storm dependence and is not classical QDM.
    """
    a,o,t=[np.asarray(x,dtype=float) for x in (raw_ref,obs_ref,target)]
    w=np.asarray(weights,float)
    require(a.ndim==o.ndim==t.ndim==2 and a.shape==o.shape and a.shape[1]==t.shape[1]==len(w) and min(len(a),len(t))>0,'Invalid distribution dimensions')
    require(all(np.isfinite(x).all() and (x>=0).all() for x in (a,o,t,w)) and np.isclose(w.sum(),1) and np.isfinite(prior) and prior>0,'Invalid precipitation inputs')
    base=a.mean(axis=0); change=t.mean(axis=0); observed=o.mean(axis=0)
    pooled_base=float(base@w); pooled_target=float(change@w)
    require(pooled_base>0 or pooled_target==0,'Unidentifiable regional precipitation change')
    pool=pooled_target/pooled_base if pooled_base>0 else 1.
    ratio=(change+prior*pool)/(base+prior)
    desired=observed*ratio
    # A fully dry observed reference cannot identify a future wet distribution.
    # Never silently introduce a positive climate mean for that cell.
    unsupported=(observed==0)&(change>0)
    q=(np.arange(len(t))+.5)/len(t); qr=(np.arange(len(o))+.5)/len(o)
    regional=t@w; out=np.empty_like(t)
    for j in range(t.shape[1]):
        z=np.interp(q,qr,np.sort(o[:,j])); m=z.mean()
        require(m>0 or desired[j]==0,'Observed precipitation distribution has no support')
        z=z*(desired[j]/m) if m>0 else z
        idx=np.lexsort((np.arange(len(t)),regional,t[:,j])); out[idx,j]=z
    require(np.isfinite(out).all() and (out>=0).all() and np.allclose(out.mean(axis=0),desired,rtol=1e-10,atol=1e-10),'Candidate mean closure fails')
    return out,dict(pooled_ratio=pool,ratio=ratio,desired=desired,base=base,observed=observed,unsupported=unsupported)


def mean_candidate(a,o,t):
    base=a.mean(axis=0); obs=o.mean(axis=0)
    # In an independent training fold, zero GCM reference with positive ERA5
    # precipitation is unidentifiable; mark it, not a spurious finite ratio.
    bad=(base==0)&(obs>0)
    factor=np.divide(obs,base,out=np.ones_like(base),where=base>0)
    result=t*factor; result[:,bad]=np.nan
    return result,bad


def stats(a):
    return dict(mean=float(np.mean(a)),wet_fraction=float(np.mean(a>=WET)),p95=float(np.quantile(a,.95)),p99=float(np.quantile(a,.99)),maximum=float(np.max(a)))


def annual_extremes(dates, x):
    result=[]; x=np.asarray(x,float)
    for y in sorted({d.year for d in dates}):
        z=x[np.array([d.year==y for d in dates])]
        require(len(z) in (365,366),'Incomplete year for extremes')
        result.append(dict(year=y,rx1day_mm=float(z.max()),rx5day_mm=float(np.convolve(z,np.ones(5),mode='valid').max()),total_mm=float(z.sum()),wet_days=int((z>=WET).sum())))
    return result


def native_weights(lat,lon,g):
    wy=fine.overlap_weights(lat,g['lat'],True); wx=fine.overlap_weights(lon,g['lon'])
    # Exact area-weighted projection of the 2325 active fine cells onto the
    # native reference pixels. This is not a rectangular-domain average.
    w=wy[g['y']].T @ ((g['area']/g['area'].sum())[:,None]*wx[g['x']])
    require(np.isclose(w.sum(),1) and (w>=0).all(),'Invalid native basin weights')
    return w.ravel()


def raw_variable(lat,lon,old,variable):
    from netCDF4 import Dataset
    plan=prep.request_plan(); output=[]; dates=[]
    for key,payload in plan['requests'].items():
        folder=prep.RAW/key; r=read_json(folder/'receipt.json')
        require(r['request']==payload and sha(folder/'receipt.json')==old['inputs']['receipts'][key],'ISIMIP receipt differs')
        prod.authenticate_inputs(folder,r['files'])
        with Dataset(folder/r['validation'][variable]['file']) as ds:
            var=next(k for k in ds.variables if k.lower()==variable); require(ds[var].units==pc.META[variable][0],'Wrong GCM units: '+variable)
            dd=legacy.dates(ds['time']); keep=np.array([d.year>=2005 for d in dd]); dates.extend(d for d in dd if d.year>=2005)
            wy=fine.overlap_weights(fine.numeric(ds['lat'][:]),lat,True); wx=fine.overlap_weights(fine.numeric(ds['lon'][:]),lon)
            output.append(wy @ fine.numeric(ds[var][keep]) @ wx.T)
    require(dates==fc.DATES,'Raw climate dates differ'); return np.concatenate(output)


def build_native():
    from netCDF4 import Dataset
    require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
    old=read_json(fc.OUT/'report.json'); require(old['status']=='MONTHLY_MEAN_ADJUSTMENT_CANDIDATE_COMPLETE' and old['inputs']['implementation']==sha(Path(fc.__file__)),'Initial climate incomplete or implementation differs')
    prod.authenticate_inputs(fc.OUT,old['outputs']); require(fine.climate_inputs()['native']==old['inputs']['native'],'ERA5 reference differs')
    inputs=dict(mean_report=sha(fc.OUT/'report.json'),implementation=sha(Path(__file__)),native=sha(fine.NATIVE),routing=sha(fine.ROUTING/'report.json'),prior_mm_day=PRIOR)
    if fine.checkpoint(CANDIDATE,inputs): return
    g=fine.grid(); dates=fc.DATES; years=np.array([d.year for d in dates]); months=np.array([d.month for d in dates]); hist=years<=2019; fit=years<=2012; hold=hist&~fit; fut=~hist
    with Dataset(fine.NATIVE) as e, Dataset(fc.OUT/'adjusted_daily_2005_2030.nc') as original:
        lat,lon=fine.numeric(e['lat'][:]),fine.numeric(e['lon'][:]); require(legacy.dates(e['time'])==DAYS and legacy.dates(original['time'])==dates,'Reference dates differ')
        require(np.array_equal(original['lat'][:],lat) and np.array_equal(original['lon'][:],lon),'Candidate grids differ')
        w=native_weights(lat,lon,g); raw=(raw_variable(lat,lon,old,'pr')*86400).reshape(len(dates),-1); obs=(fine.numeric(e['pr'][:])*86400).reshape(len(DAYS),-1)
        require((raw>=0).all() and (obs>=0).all(),'Negative source precipitation')
        old_pr=(fine.numeric(original['pr'][:])*86400).reshape(len(dates),-1)
        corrected=np.empty_like(raw); hold_mean=np.empty_like(raw[hold]); hold_rank=np.empty_like(hold_mean); records=[]; pixels=[]
        hm=months[hist]; hdm=months[hold]
        for m in range(1,13):
            h=hist&(months==m); training=fit&(months==m); evaluation=hold&(months==m); f=fut&(months==m)
            r,o=raw[h],obs[hm==m]; train_o=obs[(years[hist]<=2012)&(hm==m)]
            base,bad=mean_candidate(raw[training],train_o,raw[evaluation]); rank,report=rank_adjust(raw[training],train_o,raw[evaluation],w)
            hold_mean[hdm==m]=base; hold_rank[hdm==m]=rank
            corrected[h],_=rank_adjust(r,o,r,w); corrected[f],rr=rank_adjust(r,o,raw[f],w)
            require(np.allclose(corrected[h].mean(axis=0),o.mean(axis=0),rtol=1e-10,atol=1e-10),'Full reference mean closure failed')
            # Per-pixel diagnostics for dry-reference inflation and upper tails.
            original_ratio=np.divide(o.mean(axis=0),r.mean(axis=0),out=np.full(r.shape[1],np.nan),where=r.mean(axis=0)>0)
            observed=obs[(years[hist]>=2013)&(hm==m)]
            e99=np.quantile(observed,.99,axis=0); raw99=np.quantile(raw[evaluation],.99,axis=0); rank99=np.quantile(rank,.99,axis=0); mean99=np.quantile(base,.99,axis=0)
            for j in range(len(w)):
                i,k=divmod(j,len(lon)); pixels.append(dict(month=m,lat=float(lat[i]),lon=float(lon[k]),basin_weight=float(w[j]),gcm_ref_mean_mm_day=float(rr['base'][j]),era_ref_mean_mm_day=float(rr['observed'][j]),original_mean_multiplier=float(original_ratio[j]) if np.isfinite(original_ratio[j]) else '',candidate_future_change_ratio=float(rr['ratio'][j]),candidate_future_mean_mm_day=float(rr['desired'][j]),raw_future_p99_mm_day=float(np.quantile(raw[f,j],.99)),old_future_p99_mm_day=float(np.quantile(old_pr[f,j],.99)),candidate_future_p99_mm_day=float(np.quantile(corrected[f,j],.99)),unsupported_observed_dry=bool(rr['unsupported'][j]),holdout_era_p99_mm_day=float(e99[j]),holdout_raw_p99_mm_day=float(raw99[j]),holdout_mean_p99_mm_day=float(mean99[j]) if np.isfinite(mean99[j]) else '',holdout_rank_p99_mm_day=float(rank99[j]),holdout_era_wet_fraction=float((observed[:,j]>=WET).mean()),holdout_raw_wet_fraction=float((raw[evaluation,j]>=WET).mean()),holdout_mean_wet_fraction=float((base[:,j]>=WET).mean()) if not bad[j] else '',holdout_rank_wet_fraction=float((rank[:,j]>=WET).mean())))
            active=w>0
            for name,z in [('era5',observed),('raw',raw[evaluation]),('mean_training',base),('rank_training',rank)]:
                valid=bool(np.isfinite(z[:,active]).all()); rec=dict(month=m,method=name,valid_basin=valid,unsupported_active_pixels=int(bad[active].sum()) if name=='mean_training' else 0)
                rec.update(stats(z[:,active]@w[active]) if valid else {k:'' for k in stats(np.zeros(2))}); records.append(rec)
            print('Precipitation audit month',m,'/ 12',flush=True)
        with fine.staging(CANDIDATE) as stage:
            write_csv(stage/'holdout_monthly.csv',records); write_csv(stage/'pixel_diagnostics.csv',pixels)
            # Temperature holdout fit excludes 2013–2019. Diagnose the original
            # large offsets at their actual locations instead of assuming that
            # rectangular halo extrema apply to basin cells.
            raw_t=raw_variable(lat,lon,old,'tas').reshape(len(dates),-1)-273.15
            obs_t=fine.numeric(e['tas'][:]).reshape(len(DAYS),-1)-273.15
            temp=[]
            for m in range(1,13):
                h=hist&(months==m); train=fit&(months==m); ev=hold&(months==m)
                t_obs=obs_t[(years[hist]>=2013)&(hm==m)]
                t_fit=obs_t[(years[hist]<=2012)&(hm==m)]
                full_offset=obs_t[hm==m].mean(axis=0)-raw_t[h].mean(axis=0)
                adjusted=raw_t[ev]+t_fit.mean(axis=0)-raw_t[train].mean(axis=0)
                for j in range(len(w)):
                    i,k=divmod(j,len(lon)); temp.append(dict(month=m,lat=float(lat[i]),lon=float(lon[k]),basin_weight=float(w[j]),full_reference_offset_C=float(full_offset[j]),holdout_era_mean_C=float(t_obs[:,j].mean()),holdout_raw_mean_C=float(raw_t[ev,j].mean()),holdout_adjusted_mean_C=float(adjusted[:,j].mean()),holdout_era_p01_C=float(np.quantile(t_obs[:,j],.01)),holdout_adjusted_p01_C=float(np.quantile(adjusted[:,j],.01)),holdout_era_p99_C=float(np.quantile(t_obs[:,j],.99)),holdout_adjusted_p99_C=float(np.quantile(adjusted[:,j],.99))))
            write_csv(stage/'temperature_diagnostics.csv',temp)
            del raw_t,obs_t
            active=w>0; ex=[]
            for name,z,dd in [('era5',obs[years[hist]>=2013],[d for d in DAYS if d.year>=2013]),('raw_holdout',raw[hold],[d for d in dates if 2013<=d.year<=2019]),('mean_holdout',hold_mean,[d for d in dates if 2013<=d.year<=2019]),('rank_holdout',hold_rank,[d for d in dates if 2013<=d.year<=2019]),('raw_future',raw[fut],FUTURE),('mean_future',old_pr[fut],FUTURE),('rank_future',corrected[fut],FUTURE)]:
                if np.isfinite(z[:,active]).all(): ex.extend(dict(method=name,**row) for row in annual_extremes(dd,z[:,active]@w[active]))
            write_csv(stage/'basin_annual_extremes.csv',ex)
            # No changes to the other eight adjusted variables. Copy in chunks
            # and explicitly label the new file as a candidate, not ERA5.
            with pc.create_nc(stage/NATIVE_NAME,lat,lon,prep.VARIABLES) as dest:
                dest.source='GFDL-ESM4 ISIMIP3b SSP3-7.0, ERA5-reference distribution candidate'
                dest.history='Precipitation: monthly rank resampling with regularized mean-change ratio; other variables: previous mean adjustment'
                dest.spatial_method='0.25 degree overlap remap; not validated regional downscaling'
                for i in range(0,len(dates),fine.CHUNK):
                    sl=slice(i,min(i+fine.CHUNK,len(dates))); dest['time'][sl]=original['time'][sl]
                    for v in prep.VARIABLES:
                        dest[v][sl]=(corrected[sl].reshape(-1,len(lat),len(lon))/86400 if v=='pr' else fine.numeric(original[v][sl]))
            with Dataset(stage/NATIVE_NAME) as ds:
                require(legacy.dates(ds['time'])==dates and np.array_equal(ds['lat'][:],lat) and np.array_equal(ds['lon'][:],lon),'Candidate coordinate readback differs')
                for i in range(0,len(dates),fine.CHUNK):
                    sl=slice(i,min(i+fine.CHUNK,len(dates))); require(np.array_equal(fine.numeric(ds['pr'][sl]),(corrected[sl].reshape(-1,len(lat),len(lon))/86400).astype('f4')),'Candidate encoding differs')
                    for v in prep.VARIABLES:
                        if v!='pr': require(np.array_equal(fine.numeric(ds[v][sl]),fine.numeric(original[v][sl])),'Non-precipitation candidate differs: '+v)
            fine.finish(stage,inputs,status='PRECIPITATION_DISTRIBUTION_CANDIDATE_PREPARED_NOT_ACCEPTED',fit=[2005,2012],holdout=[2013,2019],refit=[2005,2019],future=[2020,2030],prior_mm_day=PRIOR,wet_threshold_mm_day=WET,unsupported_dry_active_pixel_months=sum(r['unsupported_observed_dry'] and r['basin_weight']>0 for r in pixels),limitations=['Rank-based candidate, not QDM; does not preserve future quantile changes, only regularized monthly mean changes.','Basin precipitation ratios regularize low local denominators; sensitivity to prior is untested.','GCM ranks within calendar months; ties use regional daily intensity. Local wet frequency and storm dependence can change.','Other eight variables retain initial monthly correction; no multivariate bias adjustment.','Holdout compares distributions, not matching weather dates. ERA5 is a reference reanalysis, not independent ground truth.','No flood projection authorized.'])


def build_fine():
    from netCDF4 import Dataset
    from .setup_inputs import verify_static5
    r=read_json(CANDIDATE/'report.json'); prod.authenticate_inputs(CANDIDATE,r['outputs']); require(r['status']=='PRECIPITATION_DISTRIBUTION_CANDIDATE_PREPARED_NOT_ACCEPTED','Wrong candidate status')
    manifest=ROOT/'config/spatial_5min_manifest.json'; verify_static5(fine.STATIC,read_json(manifest)); require(acquire.STATIC.is_file(),'Missing cached ERA5 geopotential')
    # Authenticate static field against the already frozen production receipt.
    prov=prod.REFERENCE['terrain_provenance']; require(sha(acquire.STATIC)==prov['geopotential'] and sha(manifest)==prov['static_manifest'],'Static reference changed')
    inputs=dict(candidate=sha(CANDIDATE/'report.json'),static=sha(manifest),geopotential=sha(acquire.STATIC),routing=sha(fine.ROUTING/'report.json'),implementation=sha(Path(__file__)))
    if fine.checkpoint(FINE,inputs): return
    g=fine.grid(); y,x=g['y'],g['x']; offset=len(DAYS)
    require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
    with Dataset(CANDIDATE/NATIVE_NAME) as src, fine.staging(FINE) as stage, ExitStack() as stack:
        lat,lon=fine.numeric(src['lat'][:]),fine.numeric(src['lon'][:]); require(legacy.dates(src['time'])==fc.DATES,'Candidate dates differ')
        wy=fine.overlap_weights(lat,g['lat'],True); wx=fine.overlap_weights(lon,g['lon']); h,_=audit.optional_orography(lat,lon,wy,wx,g); require(h is not None,'Missing elevation')
        maps=audit.map_fields(fine.STATIC/'landsurface/topo/dem.nc',g['lat'],g['lon']); require(len(maps)==1,'Ambiguous DEM'); dz=fine.numeric(maps[0][1][y,x])-h
        names={v:f'gfdl-esm4_ssp370_{v}_daily_2020_2030.nc' for v in prep.VARIABLES}; dest={v:stack.enter_context(pc.create_nc(stage/n,g['lat'],g['lon'],[v])) for v,n in names.items()}
        for v,d in dest.items():
            d.source='GFDL-ESM4 SSP3-7.0 candidate adjusted to ERA5'; d.history='5min overlap remap; historical terrain adapter on active cells'; d.spatial_method='spherical cell overlap; active-cell terrain correction for T, pressure, humidity'
            require(src[v].units==pc.META[v][0] and d['time'].units==src['time'].units and d['time'].calendar==src['time'].calendar,'Unit or time metadata mismatch')
        daily=[]; ranges={v:[float('inf'),-float('inf')] for v in names}; supersaturated=0
        for i in range(0,len(FUTURE),fine.CHUNK):
            sl=slice(i,min(i+fine.CHUNK,len(FUTURE))); source=slice(offset+sl.start,offset+sl.stop)
            z={v:wy @ fine.numeric(src[v][source]) @ wx.T for v in names}; a={v:z[v][:,y,x] for v in terrain.FIELDS}
            new,rh=terrain.adjust(a['tas'],a['tasmin'],a['tasmax'],a['ps'],a['huss'],dz); supersaturated+=int((rh>1).sum())
            for v in new: z[v][:,y,x]=new[v]
            require((z['tasmin']<=z['tas']+1e-4).all() and (z['tas']<=z['tasmax']+1e-4).all(),'Temperature order differs')
            for v,d in dest.items():
                q=z[v]; require(np.isfinite(q).all() and (v in ('tasmin','tas','tasmax') or (q>=0).all()),'Invalid future meteorology '+v)
                d['time'][sl]=src['time'][source]; d[v][sl]=q
                ranges[v]=[min(ranges[v][0],float(q[:,y,x].min())),max(ranges[v][1],float(q[:,y,x].max()))]
            for k,day in enumerate(FUTURE[sl]): daily.append(dict(date=str(day),precip_mm=float(np.average(z['pr'][k,y,x].astype('f4'),weights=g['area'])*86400),temperature_C=float(np.average(z['tas'][k,y,x].astype('f4'),weights=g['area'])-273.15)))
            if i%(fine.CHUNK*12)==0: print('5min forcing days:',i,'/',len(FUTURE),flush=True)
        stack.close()
        for v,n in names.items():
            with Dataset(stage/n) as ds:
                require(legacy.dates(ds['time'])==FUTURE and np.array_equal(ds['lat'][:],g['lat']) and np.array_equal(ds['lon'][:],g['lon']) and ds[v].units==pc.META[v][0],'Fine forcing readback differs: '+v)
                for i in range(0,len(FUTURE),fine.CHUNK): fine.numeric(ds[v][i:i+fine.CHUNK])
        write_csv(stage/'basin_daily.csv',daily)
        fine.finish(stage,inputs,status='FINE_PROJECTION_FORCING_CANDIDATE_PREPARED',days=len(FUTURE),files=names,ranges=ranges,implied_RH_above_one_cell_days=supersaturated,limitations=['Same terrain correction as frozen historical CWatM, not newly validated.','No CWatM execution or extreme-event acceptance.'])


def handoff():
    """Authenticate restart states and calculate the 2020 area transition."""
    mr,_=term.reference(); tr=read_json(term.OUT/'report.json'); rr=read_json(restart.OUT/'report.json'); replay=restart.OUT/'replay'; receipt=read_json(replay/'run_receipt.json')
    require(tr['status']=='TRANSIENT_TERMINAL_STATES_COMPLETE' and tr['maps']==sha(b.MAPS/'report.json') and tr['completed']==tr['required']==len(mr['inputs']['series']) and tr['inventory_sha256']==sha(term.OUT/'inventory.csv'),'Terminal inventory differs')
    require(rr['status']=='NATIVE_RESTART_REGRESSION_PASSED' and rr['inputs']['implementation']==sha(Path(restart.__file__)) and rr['inputs']['historical']==sha(b.RUN/'report.json') and rr['inputs']['maps']==sha(b.MAPS/'report.json') and rr['replay']==sha(replay/'run_receipt.json'),'Restart report differs')
    prod.authenticate_inputs(replay,receipt['outputs']); split=restart.OUT/restart.SPLIT_CASE; require(rr['split']==sha(split/'run_receipt.json'),'Corrected split receipt differs'); prod.authenticate_inputs(split,read_json(split/'run_receipt.json')['outputs']); require(rr['terminal_state_sha256']==sha(replay/'initial_20191231.nc') and rr['terminal_boundary_sha256']==sha(replay/'state_2019-12-31.npz'),'Terminal restart differs')
    entries={r['rgi_id']:r for r in read_csv(term.OUT/'inventory.csv')}; require(set(entries)==set(mr['inputs']['series']),'Terminal ID mismatch')
    manifest={r['rgi_id']:r for r in read_csv(fine.MAPS/'manifest.csv')}; require(sha(fine.MAPS/'manifest.csv')==mr['inputs']['provenance']['manifest'] and set(manifest)==set(entries)|set(tr['fixed_fallback_ids']),'Historical membership differs')
    overlap_report=read_json(inv.FINE/'report.json'); require(sha(inv.FINE/'report.json')==mr['inputs']['provenance']['inventory'] and sha(inv.FINE/'overlap.csv')==overlap_report['outputs']['overlap.csv'],'Overlap inventory differs')
    with np.load(b.MAPS/'area.npz',allow_pickle=False) as z: cells,base,cover,area=[z[k] for k in ('cells','base','cover','area')]
    prev=np.asarray(rr['terminal_cover']); require(np.array_equal(prev,cover[-1]),'2019 cover differs')
    with np.load(replay/'state_2019-12-31.npz',allow_pickle=False) as z: require(np.array_equal(z['fracGlacierCover'],prev),'Restart cover differs')
    idx={tuple(x):i for i,x in enumerate(cells)}; ov=defaultdict(list)
    for r in read_csv(inv.FINE/'overlap.csv'):
        gid=r['rgi_id']
        if gid in manifest: ov[gid].append((float(r['glacier_polygon_area_in_cell_m2']),idx[(int(r['grid_row']),int(r['grid_col']))]))
    require(set(ov)==set(manifest),'Missing represented overlaps'); allocation=np.zeros(len(cells)); policies=[]
    for gid,m in sorted(manifest.items()):
        weights=ov[gid]; total=sum(z for z,_ in weights); frac=float(m['overlap_fraction']); require(total>0 and all(z>0 for z,_ in weights) and 0<frac<=1 and np.isclose(total/1e6,float(m['overlap_km2']),rtol=2e-6,atol=3e-5),'Invalid overlap')
        if gid in entries:
            r=entries[gid]; require(r['status']=='TERMINAL_GEOMETRY_VERIFIED','Unverified glacier'); a=float(r['area_m2'])*frac; v=float(r['volume_m3']); require(np.isfinite([a,v]).all() and a>=0 and v>=0 and (a==0)==(v==0),'Invalid terminal area/volume')
            policy='extinct_no_ice_flux_no_regrowth_provisional' if a==0 else 'continue_authenticated_2020_geometry'
            for z,i in weights: allocation[i]+=a*z/total
        else:
            a=total; v=''; policy='fixed_area_climate_driven_flux_required_not_historical_replay'
            for z,i in weights: allocation[i]+=z
        policies.append(dict(rgi_id=gid,policy=policy,basin_area_2020_m2=a,terminal_volume_m3=v,geometry_sha256=entries[gid]['geometry_sha256'] if gid in entries else ''))
    terminal_row=read_csv(b.MAPS/'annual_geometry.csv')[-1]; require(int(terminal_row['year'])==2020 and np.isclose(allocation.sum(),float(terminal_row['basin_area_m2']),rtol=1e-11,atol=.05),'2020 area differs from historical geometry')
    target,invalid=b.fractions(allocation[None,:],area,base); target=target[0]; require(np.isclose(allocation.sum(),sum(r['basin_area_2020_m2'] for r in policies),rtol=1e-11,atol=.05),'2020 area closure differs')
    write_csv(OUT/'glacier_policy.csv',policies); write_csv(OUT/'initial_transition.csv',[dict(row=int(r),col=int(c),previous_fraction=float(prev[i]),target_fraction=float(target[i]),cell_area_m2=float(area[i]),valid=bool(not ((target[i]>=1 or base[i]==1) and target[i]!=base[i]))) for i,(r,c) in enumerate(cells)])
    np.savez_compressed(OUT/'initial_cover.npz',cells=cells,original_cover=base,previous_cover=prev,target_cover=target,area=area)
    report=dict(status='2020_HANDOFF_CAPACITY_PASSED_NOT_PROJECTION_READY' if not len(invalid) else '2020_HANDOFF_CAPACITY_BLOCKED',terminal_report=sha(term.OUT/'report.json'),restart_report=sha(restart.OUT/'report.json'),native_restart=rr['terminal_state_sha256'],boundary=rr['terminal_boundary_sha256'],previous_area_m2=float(prev@area),target_area_m2=float(target@area),max_fraction=float(target.max()),invalid_cells=int(len(invalid)),transition_cells=int((target!=prev).sum()),transient_alive=sum(r['policy']=='continue_authenticated_2020_geometry' for r in policies),extinct=sum(r['policy'].startswith('extinct') for r in policies),fixed_fallbacks=tr['fixed_fallback_ids'],prior_omissions=tr['prior_omissions'],outputs={n:sha(OUT/n) for n in ('glacier_policy.csv','initial_transition.csv','initial_cover.npz')},notes=['Use original static cover for native initialization; restore 2019 cover and runoff ledger before applying 2020 transition once.','Extinct glaciers: zero ice flux and area; no regrowth provisional, precipitation belongs to CWatM land.','Fixed fallback requires new climate-driven flux and no inferred transient volume. No historical replay or silently omitted flux.','All individual terminal geometry hashes must be rechecked at execution. No future run authorized.'])
    atomic_json(OUT/'handoff.json',report); require(not len(invalid),'2020 cell capacity gate failed')


def main():
    p=argparse.ArgumentParser(); p.add_argument('stage',choices=('all','climate','fine','handoff'),default='all',nargs='?'); args=p.parse_args(); OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        (OUT/'failure.json').unlink(missing_ok=True)
        try:
            if args.stage in ('all','climate'): build_native()
            if args.stage in ('all','fine'): build_fine()
            if args.stage in ('all','handoff'): handoff()
        except Exception as exc:
            atomic_json(OUT/'failure.json',dict(stage=args.stage,error=str(exc),error_class=type(exc).__name__))
            raise
        finally:
            files=[(OUT/'failure.json','failure.json')] if (OUT/'failure.json').is_file() else []
            for folder,prefix,names in ((CANDIDATE,'native',('report.json','holdout_monthly.csv','pixel_diagnostics.csv','temperature_diagnostics.csv','basin_annual_extremes.csv')),(FINE,'fine',('report.json','basin_daily.csv')),(OUT,'handoff',('handoff.json','glacier_policy.csv','initial_transition.csv'))):
                files.extend((folder/n,prefix+'/'+n) for n in names if (folder/n).is_file())
            if files: terrain.archive(OUT,'5min_future_forcing_review.zip',files)
    print('FUTURE_FORCING_PREPARATION_COMPLETE_NOT_PROJECTION_READY' if args.stage=='all' else 'FUTURE_FORCING_STAGE_COMPLETE '+args.stage,flush=True)

if __name__=='__main__': main()
