"""Read-only historical geometry audit and regional climate acquisition pilot.

No future simulations are authorized by this command. Geometry totals are not
restart states. Historical inputs and provenance remain unchanged.
"""
from __future__ import annotations
import argparse
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import time
import zipfile
import numpy as np
from .common import ROOT, require, sha, read_json, read_csv, write_csv, atomic_json
from . import transient_basin as b, transient as tr, production as prod, fine_historical as fine, terrain, glaciers as legacy

OUT=ROOT/'results/5min/future/preparation'
RAW=ROOT/'data/climate/isimip3b/gfdl-esm4/ssp370/regional'
MODELS=['GFDL-ESM4','IPSL-CM6A-LR','MPI-ESM1-2-HR','MRI-ESM2-0','UKESM1-0-LL']
SCENARIOS=['ssp126','ssp370','ssp585']
VARIABLES=('pr','tas','tasmin','tasmax','huss','ps','sfcwind','rsds','rlds')
PERIODS=(('historical',2001,2010),('historical',2011,2014),('ssp370',2015,2020),('ssp370',2021,2030))
API='https://files.isimip.org/api/v2'


def geometry_summary(ids, area, volume):
    require(area.shape==volume.shape==(len(ids),16) and np.isfinite(area).all() and np.isfinite(volume).all() and (area>=0).all() and (volume>=0).all(),'Invalid annual geometry')
    delta=np.diff(area,axis=1); dv=np.diff(volume,axis=1); annual=[]; top=[]
    for i in range(15):
        z=delta[:,i]; order=np.argsort(-np.abs(z),kind='stable'); net=float(z.sum())
        annual.append(dict(year_start=2005+i,year_end=2006+i,net_area_change_km2=net/1e6,gross_gain_km2=float(z[z>0].sum()/1e6),gross_loss_km2=float(-z[z<0].sum()/1e6),net_ice_volume_change_km3=float(dv[:,i].sum()/1e9),growing=int((z>0).sum()),shrinking=int((z<0).sum()),top10_absolute_change_km2=float(abs(z[order[:10]]).sum()/1e6)))
        for j in order[:50]:
            top.append(dict(year_start=2005+i,year_end=2006+i,rgi_id=ids[j],area_start_m2=float(area[j,i]),area_end_m2=float(area[j,i+1]),area_change_m2=float(z[j]),volume_change_m3=float(dv[j,i])))
    return annual,top


def audit():
    mr=read_json(b.MAPS/'report.json'); rr=read_json(b.RUN/'report.json'); cov=read_json(b.OUT/'coverage.json')
    require(rr['status']=='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL' and rr['provenance']['maps']==sha(b.MAPS/'report.json'),'Historical coupling reference differs')
    prod.authenticate_inputs(b.MAPS,mr['outputs']); prod.authenticate_inputs(b.RUN,rr['outputs'])
    require(mr['inputs']['provenance']['implementation']==sha(Path(b.__file__)),'Historical implementation differs')
    require(not cov['pending_or_blocked'] and cov['complete']+len(cov['fixed_fallback_ids'])==cov['represented'],'Incomplete historical coverage')
    rows={r['rgi_id']:r for r in read_csv(b.MAPS/'glaciers.csv')}; hashes=mr['inputs']['series']; ids=sorted(hashes)
    require(set(rows)==set(ids)|set(cov['fixed_fallback_ids']) and len(ids)==cov['complete'],'Membership mismatch')
    aa=[]; vv=[]; trajectories=[]; recovery=[]
    for n,gid in enumerate(ids,1):
        r=b.cached(gid,mr['inputs']['provenance']); require(r and r['series_sha256']==hashes[gid],'Historical checkpoint differs: '+gid)
        with np.load(b.CASES/gid/'series.npz',allow_pickle=False) as z:
            a,v=np.asarray(z['area'],float),np.asarray(z['volume'],float)
        f=float(rows[gid]['overlap_fraction']); require(0<f<=1,'Invalid overlap fraction')
        require(np.allclose([a[0],a[-1],v[0],v[-1]],[float(rows[gid][k]) for k in ('area_2005_m2','area_2020_m2','volume_2005_m3','volume_2020_m3')],rtol=1e-12,atol=.01),'Endpoint mismatch')
        aa.append(a*f); vv.append(v*f)
        trajectories.append(dict(rgi_id=gid,overlap_fraction=f,**{f'area_{y}_m2':float(a[i]) for i,y in enumerate(range(2005,2021))},**{f'volume_{y}_m3':float(v[i]) for i,y in enumerate(range(2005,2021))}))
        recovery.append(dict(rgi_id=gid,source=r['source'],series_sha256=hashes[gid],terminal_area_m2=float(a[-1]),terminal_volume_m3=float(v[-1]),restart_status='retained_pilot_requires_check' if gid==tr.GID else 'reconstruction_required'))
        if n%1000==0: print('Geometry audit',n,'/',len(ids),flush=True)
    a,v=np.asarray(aa),np.asarray(vv); annual,top=geometry_summary(ids,a,v)
    totals=read_csv(b.MAPS/'annual_geometry.csv'); require([int(r['year']) for r in totals]==list(range(2005,2021)),'Annual dates differ')
    fixed=sum(float(rows[k]['basin_fixed_overlap_m2']) for k in cov['fixed_fallback_ids'])
    require(np.allclose(a.sum(axis=0)+fixed,[float(r['basin_area_m2']) for r in totals],rtol=1e-11,atol=.05) and np.allclose(v.sum(axis=0),[float(r['basin_transient_only_ice_volume_m3']) for r in totals],rtol=1e-11,atol=.05),'Independent geometry totals differ')
    write_csv(OUT/'annual_changes.csv',annual); write_csv(OUT/'largest_changes.csv',top); write_csv(OUT/'glacier_trajectories.csv',trajectories); write_csv(OUT/'restart_inventory.csv',recovery)
    # Existing pilot geometry is the only explicitly retained full flowline trajectory.
    import oggm
    from oggm import cfg
    from oggm.core.flowline import FileModel
    require(oggm.__version__==b.CONFIG['oggm_version'],'OGGM version differs')
    cfg.initialize_minimal(logging_level='WARNING')
    pilot=read_json(tr.OUT/'report.json'); p=tr.WORK/'per_glacier'/tr.GID[:8]/tr.GID[:11]/tr.GID/('model_geometry'+tr.SUFFIX+'.nc')
    state=dict(status='MISSING',geometry_path=str(p.relative_to(ROOT)))
    if p.is_file():
        require(sha(p)==pilot['geometry_sha256'],'Pilot geometry hash differs')
        fm=FileModel(str(p)); require(2020 in fm.years,'Pilot terminal year missing'); fm.run_until(2020)
        i=ids.index(tr.GID); f=float(rows[tr.GID]['overlap_fraction'])
        require(np.allclose([fm.area_m2,fm.volume_m3],[a[i,-1]/f,v[i,-1]/f],rtol=1e-8,atol=.01),'Pilot terminal geometry differs')
        state.update(status='AUTHENTICATED_PILOT_TERMINAL_GEOMETRY',sha256=sha(p),year=2020,area_m2=float(fm.area_m2),volume_m3=float(fm.volume_m3))
    settings=(b.RUN/'settings.ini').read_text(); initial={line.split('=',1)[0].strip():line.split('=',1)[1].strip() for line in settings.splitlines() if '=' in line and line.split('=',1)[0].strip() in ('load_initial','save_initial','initSave','StepInit','initLoad')}
    atomic_json(OUT/'geometry_audit.json',dict(status='GEOMETRY_TOTALS_VERIFIED_PHYSICAL_INTERPRETATION_PENDING',historical_report_sha256=sha(b.RUN/'report.json'),maps_sha256=sha(b.MAPS/'report.json'),transient_count=len(ids),fixed_fallback_ids=cov['fixed_fallback_ids'],prior_omissions=cov['original_omissions'],pilot_restart=state,hydrology_restart_settings=initial,hydrology_restart_status='NOT_VERIFIED_REQUIRES_REPLAY_AND_SPLIT_RUN_TEST',basin_restart_status='NOT_READY',limitations=['Area and volume totals are not full flowline states.','Interannual changes are diagnostic, not independently observed.','Four fixed fallback glaciers require a future-specific policy.','Historical land snow accumulation remains unvalidated.']))



def reconstruct_pilot():
    """Recreate one deleted trajectory, in isolation, and preserve its full geometry.

    Reuse the exact historical exporter in this single process. Intercept its
    final save before it removes its isolated extracted directory; never write
    into the authenticated historical checkpoint tree.
    """
    import oggm
    from oggm import cfg, workflow, utils, tasks
    from oggm.core.flowline import FileModel
    require(oggm.__version__==b.CONFIG['oggm_version'],'OGGM version differs')
    mr=read_json(b.MAPS/'report.json'); prov=mr['inputs']['provenance']
    ranked=[r for r in read_csv(OUT/'largest_changes.csv') if int(r['year_start'])==2009 and float(r['area_change_m2'])>0 and r['rgi_id'] not in b.RECOVERY_IDS|{tr.GID}]
    require(bool(ranked),'No standard L4 positive area contributor in top 50')
    gid=max(ranked,key=lambda r:float(r['area_change_m2']))['rgi_id']; original=b.cached(gid,prov)
    require(original['source']=='L4 archive','Unexpected reconstruction source')
    require(original['series_sha256']==mr['inputs']['series'][gid],'Checkpoint not in historical manifest')
    folder=OUT/'terminal_geometry'/gid; expected=dict(gid=gid,original_series=original['series_sha256'],historical_maps=sha(b.MAPS/'report.json'),implementation=sha(Path(__file__)))
    if folder.exists():
        r=read_json(folder/'report.json'); require(r['inputs']==expected,'Terminal pilot provenance changed'); prod.authenticate_inputs(folder,r['outputs']); print('Reusing terminal geometry:',gid,flush=True); return folder/'report.json'
    _,archive=b.archive_location(gid[:11]); require(archive.is_file() and archive.stat().st_size>0,'L4 archive missing for '+gid+'; restore cached archive first')
    require(shutil.disk_usage(ROOT).free>=8*1024**3,'Less than 8 GiB free')
    entries={r['rgi_id']:r for r in read_json(fine.PRODUCTION)['entries']}; climate=legacy.load_climate(); require(climate[3]==prov['native'],'Native climate differs')
    cfg.initialize_minimal(logging_level='WARNING'); work=ROOT/'working/future_terminal_pilot'; work.mkdir(parents=True,exist_ok=True); cfg.PATHS['working_dir']=str(work)
    for k,val in dict(border=80,rgi_version='62',baseline_climate='ERA5',use_multiprocessing=False,continue_on_error=False,auto_skip_task=False,store_model_geometry=True,has_internet=False).items(): cfg.PARAMS[k]=val
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    source=work/'per_glacier'/gid[:8]/gid[:11]/gid; saved=b.save
    with fine.staging(folder) as stage:
        def capture(g,p,daily,monthly,area,volume,**metadata):
            require(g==gid and p==prov,'Unexpected reconstructed glacier')
            b.check_series(daily,monthly,area,volume)
            require(metadata['source_sha256']==original['source_sha256'] and metadata['calibration']==original['calibration'] and metadata['dynamics']==original['dynamics'],'Reconstruction source differs')
            maxima={}
            with np.load(b.CASES/gid/'series.npz',allow_pickle=False) as z:
                for k,value in dict(daily=daily,monthly=monthly,area=area,volume=volume).items():
                    require(np.array_equal(z[k],value),'Exact reconstruction regression failed: '+k)
                    maxima[k]=float(np.max(abs(z[k]-value)))
            geom=source/('model_geometry'+b.SUFFIX+'.nc'); fm=FileModel(str(geom)); require(2020 in fm.years,'Missing terminal geometry'); fm.run_until(2020)
            require(np.allclose([fm.area_m2,fm.volume_m3],[area[-1],volume[-1]],rtol=1e-8,atol=.01),'Reconstructed terminal geometry differs')
            shutil.copy2(geom,stage/'model_geometry.nc')
            fine.finish(stage,expected,status='EXACT_HISTORICAL_RECONSTRUCTION_TERMINAL_GEOMETRY_RETAINED',rgi_id=gid,year=2020,area_m2=float(area[-1]),volume_m3=float(volume[-1]),max_regression_difference=maxima,dynamics=metadata['dynamics'],calibration=metadata['calibration'])
        b.save=capture
        try:
            print('Reconstructing one deleted glacier geometry:',gid,flush=True)
            b.glacier(gid,entries[gid],climate,prov,cfg,workflow,utils,tasks)
            require((stage/'report.json').is_file(),'Terminal capture missing')
        finally: b.save=saved
    return folder/'report.json'


def request_plan():
    # Cover the entire existing ERA5 reference domain, plus a one-degree halo.
    # Glacier reference pixels may lie outside the active hydrological cells.
    bbox=[70.5,84.,29.,39.]
    requests={}
    for scenario,y0,y1 in PERIODS:
        paths=[]
        for v in VARIABLES:
            paths.append(f'ISIMIP3b/InputData/climate/atmosphere/bias-adjusted/global/daily/{scenario}/GFDL-ESM4/gfdl-esm4_r1i1p1f1_w5e5_{scenario}_{v}_global_daily_{y0}_{y1}.nc')
        requests[f'{scenario}_{y0}_{y1}']=dict(paths=paths,operations=[dict(operation='cutout_bbox',bbox=bbox)])
    return dict(model='GFDL-ESM4',member='r1i1p1f1',scenario='ssp370',models=MODELS,scenarios=SCENARIOS,variables=VARIABLES,bbox_west_east_south_north=bbox,reference_period=[2005,2019],pilot_period=[2020,2030],requests=requests,source='ISIMIP3b W5E5 bias-adjusted',status='REQUEST_PLAN_NOT_YET_FORCING',notes=['Source paths follow repository naming convention; live service availability is not established until requested.','GCM historical ends 2014; SSP segment begins 2015.','Compare distributions, not same-date weather.','Do not use raw W5E5-adjusted GCM data as ERA5-adjusted model input.'])



def validate_cutout(folder, filenames, key):
    """Check date coverage, coordinate layout and numeric fields before receipt.

    Report native units without converting or asserting ERA5 compatibility.
    """
    from netCDF4 import Dataset
    scenario,start,end=key.split('_'); start,end=int(start),int(end)
    first,last=dt.date(start,1,1),dt.date(end,12,31)
    dates=[first+dt.timedelta(days=i) for i in range((last-first).days+1)]
    found={}; grid=None
    for name in filenames:
        with Dataset(folder/name) as ds:
            candidates=[k for k in ds.variables if k.lower() in VARIABLES]
            require(len(candidates)==1,'Ambiguous cutout variable: '+name); var=candidates[0]; k=var.lower()
            require(k not in found and ds[var].dimensions==('time','lat','lon') and legacy.dates(ds['time'])==dates,'Cutout schema/date mismatch: '+name)
            lat,lon=fine.numeric(ds['lat'][:]),fine.numeric(ds['lon'][:]); require(lat.ndim==lon.ndim==1 and len(lat)>1 and len(lon)>1 and np.allclose(abs(np.diff(lat)),.5) and np.allclose(abs(np.diff(lon)),.5),'Invalid ISIMIP grid')
            require(lat.min()<=30. and lat.max()>=38. and lon.min()<=71.5 and lon.max()>=83.,'Cutout does not cover historical reference domain')
            if grid is None: grid=(lat,lon)
            require(np.array_equal(grid[0],lat) and np.array_equal(grid[1],lon),'Inconsistent cutout grids')
            units=getattr(ds[var],'units',''); require(bool(units),'Missing units: '+name)
            lo,hi=float('inf'),-float('inf'); missing=0
            for j in range(0,len(dates),31):
                arr=np.ma.asarray(ds[var][j:j+31]); good=arr.compressed(); missing+=int(arr.size-good.size)
                require(good.size>0 and np.isfinite(good).all(),'Invalid cutout values: '+name)
                lo=min(lo,float(good.min())); hi=max(hi,float(good.max()))
            # Missing values are reported, not filled. A later active-cell and
            # glacier reference-pixel check is mandatory before forcing export.
            found[k]=dict(file=name,units=units,days=len(dates),minimum=lo,maximum=hi,masked_values=missing,grid_shape=[len(lat),len(lon)])
    require(set(found)==set(VARIABLES),'Incomplete cutout variables')
    return found


def download(plan):
    import requests
    RAW.mkdir(parents=True,exist_ok=True)
    for key,payload in plan['requests'].items():
        dest=RAW/key; dest.mkdir(exist_ok=True); receipt=dest/'receipt.json'
        if receipt.exists():
            r=read_json(receipt); require(r['request']==payload,'Climate request changed'); prod.authenticate_inputs(dest,r['files']); require(validate_cutout(dest,r['files'],key)==r['validation'],'Cached climate schema differs'); print('Reusing',key,flush=True); continue
        require(shutil.disk_usage(ROOT).free>=8*1024**3,'Less than 8 GiB free')
        session=requests.Session(); response=session.post(API,json=payload,timeout=60); response.raise_for_status(); job=response.json(); atomic_json(dest/'job.json',dict(request=payload,response=job))
        for _ in range(360):
            status=job['status']; print(key,status,job.get('meta',{}),flush=True)
            if status=='finished': break
            require(status in ('queued','started','deferred','scheduled'),'ISIMIP cutout failed: '+str(job)); time.sleep(15)
            require(job['job_url'].startswith(API+'/'),'Unexpected job URL'); response=session.get(job['job_url'],timeout=60); response.raise_for_status(); job=response.json()
        require(job['status']=='finished','Cutout not complete; rerun to query the same request')
        url=job['file_url']; require(url.startswith('https://files.isimip.org/'),'Unexpected download URL'); archive=dest/'cutout.zip.part'
        with session.get(url,stream=True,timeout=(30,120)) as response:
            response.raise_for_status()
            with archive.open('wb') as f:
                for chunk in response.iter_content(1024*1024): f.write(chunk)
        files={}
        with zipfile.ZipFile(archive) as z:
            members=[m for m in z.infolist() if not m.is_dir() and m.filename.endswith('.nc')]; require(len(members)==len(VARIABLES),'Unexpected cutout file count')
            for m in members:
                name=Path(m.filename).name; require(name not in files,'Duplicate cutout filename'); require(m.file_size<1024**3,'Unexpectedly large regional file')
                with z.open(m) as src,(dest/name).open('wb') as out: shutil.copyfileobj(src,out)
                files[name]=sha(dest/name)
        validation=validate_cutout(dest,files,key)
        atomic_json(receipt,dict(request=payload,job=job,files=files,validation=validation)); archive.unlink()


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--fetch-climate',action='store_true'); p.add_argument('--climate-only',action='store_true',help='Only prepare/fetch climate cutout; do not repeat geometry audit'); p.add_argument('--audit-only',action='store_true',help='Skip terminal reconstruction pilot'); args=p.parse_args()
    OUT.mkdir(parents=True,exist_ok=True)
    with (OUT/'.lock').open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        plan=request_plan(); atomic_json(OUT/'climate_request.json',plan)
        if not args.climate_only: audit()
        files=[(OUT/n,n) for n in ('geometry_audit.json','annual_changes.csv','largest_changes.csv','glacier_trajectories.csv','restart_inventory.csv','climate_request.json') if (OUT/n).is_file()]
        terrain.archive(OUT,'5min_future_preparation_review.zip',files)
        if not args.climate_only and not args.audit_only:
            report=reconstruct_pilot(); files.append((report,'terminal_reconstruction/report.json')); terrain.archive(OUT,'5min_future_preparation_review.zip',files)
        elif args.climate_only:
            for report in sorted((OUT/'terminal_geometry').glob('*/report.json')): files.append((report,'terminal_reconstruction/'+report.parent.name+'/report.json'))
        if args.fetch_climate: download(plan)
        files.extend((p,'climate/'+p.parent.name+'/receipt.json') for p in RAW.glob('*/receipt.json'))
        terrain.archive(OUT,'5min_future_preparation_review.zip',files)
        print('FUTURE_PREPARATION_AUDIT_COMPLETE_NOT_PROJECTION_READY',flush=True)

if __name__=='__main__': main()
