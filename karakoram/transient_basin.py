"""Resumable basin-wide historical transient OGGM export and CWatM test.

Only the already represented historical glaciers are eligible. New failures
block coupling except for four explicitly approved historical fixed-geometry
fallbacks; no silent omissions or cell-area clipping.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
import datetime as dt
import fcntl
import math
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
from urllib.parse import urlsplit
import numpy as np
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, read_csv, write_csv, atomic_json
from . import transient as tr, glaciers as legacy, glacier_physics as physics
from . import fine_glaciers as inventory, fine_historical as fine, coupling, parallel, terrain
from . import dynamic_coupling as dyn, production as prod, diagnostics as d, refinement as ref, hydrology as hydro, snow

OUT=ROOT/'results/5min/glaciers/transient/basin'
WORK=ROOT/'working/transient_basin'
MAPS=ROOT/'data/processed/5min/glacier_forcing_transient'
CASES=OUT/'individual'
GROUPS=OUT/'groups'
RUN=OUT/'cwatm'
YEARS=range(2005,2020)
N=len(DAYS)
MONTH_SLICES=[]
for _y in YEARS:
    for _m in range(1,13):
        _start=dt.date(_y,_m,1)
        _end=dt.date(_y+(_m==12),_m%12+1,1)
        MONTH_SLICES.append(slice((_start-DAYS[0]).days,(_end-DAYS[0]).days))
SUFFIX='_transient_basin'
PRE_RECOVERY_IMPL='97f1a9f7ff2da9d45c8018560b5c6ab93cac88b49ce8ea9044ce23e83ceffba6'
RECOVERY_IMPL='f1a52cf393baf5b7b7c6231e9d52e351dd7d2ba3aaf34952e7ba11c3ddc4415f'
FIXED_FALLBACK_IDS=frozenset('RGI60-14.'+x for x in ('02154','02671','09521','09797'))
RECOVERY_IDS=frozenset('RGI60-14.'+x for x in ('02154','02671','08070','08871','09521','09797','11187','14212'))
PILOT_IMPL='9104535809a2f1532bc89adcc62830be94aeacd43d09912fbb042ceed9c98ed1'


def inputs():
    jobs={j['rgi_id']:j for j in inventory.fine_jobs()}
    r=read_json(fine.PRODUCTION); entries={e['rgi_id']:e for e in r['entries']}
    require(r['status'] in ('FINE_GLACIER_PRODUCTION_COMPLETE_PROVISIONAL','FINE_GLACIER_PRODUCTION_ACCEPTED_OMISSIONS_PROVISIONAL') and len(entries)==len(r['entries'])==len(jobs) and entries.keys()==jobs.keys() and r['not_processed_in_selection']==0,'Unaccepted fixed glacier inventory')
    bad={k for k,e in entries.items() if e['status']=='BLOCKED'}
    require(bad=={e['rgi_id'] for e in r.get('accepted_omissions',[])} and bad<=inventory.KNOWN_OMISSIONS.keys(),'Unapproved historical omissions')
    m=read_json(fine.MAPS/'report.json'); require(sha(fine.MAPS/'report.json')==prod.REFERENCE['terrain_provenance']['frozen']['glacier'],'Original forcing changed')
    require(sha(fine.MAPS/'manifest.csv')==m['outputs']['manifest.csv'],'Original forcing manifest changed')
    rows=read_csv(fine.MAPS/'manifest.csv'); manifest={e['rgi_id']:e for e in rows}
    require(len(rows)==len(manifest)==r['completed'] and manifest.keys()==jobs.keys()-bad,'Historical transfer membership differs')
    p=read_json(dyn.OUT/'summary.json'); require(p['status']=='DYNAMIC_COUPLING_PILOT_COMPLETE_PROVISIONAL' and set(p['cases'])=={'fixed','stress','hassanabad'},'Complete dynamic coupling pilot first')
    for k,v in p['cases'].items():
        require(v['status']=='PASSED' and v==read_json(dyn.OUT/k/'report.json'),'Pilot case differs: '+k)
        prod.authenticate_inputs(dyn.OUT/k,v['outputs'])
    require(p['cases']['hassanabad']['provenance']['implementation']==PILOT_IMPL==sha(Path(dyn.__file__)),'Coupling implementation differs from reviewed pilot')
    t=read_json(tr.OUT/'report.json'); prod.authenticate_inputs(tr.OUT,t['output_sha256'])
    require(t['implementation_sha256']==sha(Path(tr.__file__)) and t['reference_sha256']==sha(fine.PRODUCTION),'Transient pilot source differs')
    provenance=dict(implementation=sha(Path(__file__)),pilot=sha(dyn.OUT/'summary.json'),glacier_pilot=sha(tr.OUT/'report.json'),fixed=sha(fine.PRODUCTION),inventory=sha(inventory.FINE/'report.json'),manifest=sha(fine.MAPS/'manifest.csv'),native=fine.climate_inputs()['native'],oggm=CONFIG['oggm_version'],archive=CONFIG['era5_archive'],adapter=PILOT_IMPL)
    return jobs,entries,manifest,bad,provenance


def compatible_provenance(gid, recorded, expected):
    if recorded==expected: return True
    # Only the reviewed pre-recovery implementation is eligible; all input hashes must match.
    if expected.get('implementation')!=sha(Path(__file__)): return False
    if recorded==dict(expected,implementation=RECOVERY_IMPL): return True
    return gid not in RECOVERY_IDS and recorded==dict(expected,implementation=PRE_RECOVERY_IMPL)


def cached(gid, provenance):
    folder=CASES/gid
    if not folder.exists(): return None
    r=read_json(folder/'report.json')
    require(r['rgi_id']==gid and compatible_provenance(gid,r['provenance'],provenance) and sha(folder/'series.npz')==r['series_sha256'],'Transient cache changed: '+gid)
    return r


def check_series(daily,monthly,area,volume):
    require(daily.shape==(N,3) and monthly.shape==(15,12,3) and area.shape==volume.shape==(16,), 'Invalid transient series shape')
    require(all(np.isfinite(x).all() and (x>=0).all() for x in (daily,monthly,area,volume)), 'Invalid transient series values')
    for sl,expected in zip(MONTH_SLICES,monthly.reshape(180,3)):
        require(np.allclose(daily[sl].sum(axis=0),expected,rtol=1e-11,atol=1e-6),'Monthly daily closure differs')
    require(np.all((area>0)==(volume>0)),'Inconsistent area/volume extinction')


def save(gid, provenance, daily, monthly, area, volume, **metadata):
    check_series(daily,monthly,area,volume)
    rho=float(metadata['ice_density_kg_m3']); require(math.isfinite(rho) and rho>0,'Invalid ice density')
    for i in range(15):
        tr.mass_gate(monthly[i,:,2].sum()*1000,monthly[i,:,0].sum()*1000,volume[i],volume[i+1],rho,(volume[i+1]-volume[i])*rho)
    with fine.staging(CASES/gid) as folder:
        np.savez_compressed(folder/'series.npz',daily=daily,monthly=monthly,area=area,volume=volume)
        atomic_json(folder/'report.json',dict(rgi_id=gid,provenance=provenance,series_sha256=sha(folder/'series.npz'),**metadata))


def reuse_pilot(provenance):
    if cached(tr.GID,provenance): return
    r=read_json(tr.OUT/'report.json'); rows=read_csv(tr.OUT/'daily.csv'); months=read_csv(tr.OUT/'monthly.csv'); annual=read_csv(tr.OUT/'annual.csv')
    require([x['date'] for x in rows]==[str(x) for x in DAYS] and [(int(x['year']),int(x['month'])) for x in months]==[(y,m) for y in YEARS for m in range(1,13)] and [int(x['year']) for x in annual]==list(YEARS),'Pilot dates differ')
    daily=np.array([[float(x['dynamic_'+k+'_m3']) for k in ('melt','rain','snowfall')] for x in rows]); monthly=np.array([[float(x[k+'_m3']) for k in tr.FLUXES] for x in months]).reshape(15,12,3)
    area=np.array([float(x['area_start_m2']) for x in annual]+[float(annual[-1]['area_end_m2'])]); volume=np.array([float(x['volume_start_m3']) for x in annual]+[float(annual[-1]['volume_end_m3'])])
    fallback=[sum(float(x[k+'_m3']) for x in months if x[w+'_weights'] not in ('zero','weighted')) for k,w in zip(tr.FLUXES,('melt','rain','snow'))]
    save(tr.GID,provenance,daily,monthly,area,volume,source='authenticated Hassanabad pilot',source_report=sha(tr.OUT/'report.json'),max_mass_residual_kg=max(abs(float(x['ice_mass_residual_kg'])) for x in annual),fallback_m3=fallback,ice_density_kg_m3=r['ice_density_kg_m3'])


def archive_location(group):
    url=CONFIG['era5_archive'].rstrip('/')+'/RGI62/b_080/L4/'+group[:8]+'/'+group+'.tar'
    u=urlsplit(url)
    return url,ROOT/'.runtime-home/OGGM/download_cache'/u.netloc/u.path.lstrip('/')


def recovery_initialization(gd, cfg, tasks, FileModel, xr, files):
    """Only called for the eight documented incomplete archive members."""
    diagfile=Path(gd.get_filepath('diagnostics'))
    require(diagfile.is_file(),'Missing inversion diagnostics for recovery')
    diag=read_json(diagfile); files['inversion_diagnostics']=diagfile
    errors=[]
    # Prefer a complete pair with archived dynamical parameters over geometry alone.
    candidates=[(tr.SOURCE_SUFFIX,True),('_historical',True),
                (tr.SOURCE_SUFFIX,False),('_historical',False)]
    def inversion_dynamics():
        d={k:float(diag.get('inversion_'+k,cfg.PARAMS[k])) for k in ('glen_a','fs')}
        src={k:('inversion diagnostics' if 'inversion_'+k in diag else 'OGGM configuration default') for k in d}
        require(np.isfinite(list(d.values())).all() and d['glen_a']>0 and d['fs']>=0,'Invalid recovery dynamics')
        return d,src
    for suffix,paired in candidates:
        geom=Path(gd.get_filepath('model_geometry',filesuffix=suffix))
        diagpath=Path(gd.get_filepath('model_diagnostics',filesuffix=suffix))
        if not geom.is_file() or paired != diagpath.is_file(): continue
        try:
            fm=FileModel(str(geom)); require(2005 in fm.years,'Missing 2005 geometry'); fm.run_until(2005)
            require(np.isfinite([fm.area_m2,fm.volume_m3]).all() and fm.area_m2>0 and fm.volume_m3>0,'Invalid 2005 geometry')
            if paired:
                with xr.open_dataset(diagpath,decode_times=False) as ds: dynamics={k:float(ds.attrs[k]) for k in ('glen_a','fs')}
                require(np.isfinite(list(dynamics.values())).all() and dynamics['glen_a']>0 and dynamics['fs']>=0,'Invalid archived dynamics')
                sources={k:diagpath.name for k in dynamics}
            else: dynamics,sources=inversion_dynamics()
        except Exception as exc:
            errors.append(f'{suffix}: {type(exc).__name__}: {exc}'); continue
        files['model_geometry']=geom
        if paired: files['model_diagnostics']=diagpath
        return dict(init_model_filesuffix=suffix,init_model_yr=2005),float(fm.area_m2),float(fm.volume_m3),dynamics,dict(method='archive_geometry_recovery',geometry=geom.name,dynamics_source=sources,rejected_candidates=errors)
    # Reconstruct forward from the inventory-year geometry, never backdate it.
    rgi_year=int(getattr(gd.rgi_date,'year',gd.rgi_date)); first=rgi_year+1
    require(first<=2005,'No valid 2005 geometry and inventory geometry postdates 2005: '+str(errors))
    dynamics,sources=inversion_dynamics()
    fls=gd.read_pickle('model_flowlines')
    a0=sum(float(f.area_m2) for f in fls); v0=sum(float(f.volume_m3) for f in fls)
    require(np.isfinite([a0,v0]).all() and a0>0 and v0>0,'Invalid inventory geometry')
    if first<2005:
        suffix='_transient_recovery_init'
        tasks.run_from_climate_data(gd,ys=first,ye=2005,output_filesuffix=suffix,store_model_geometry=True,store_monthly_step=False,**dynamics)
        geom=Path(gd.get_filepath('model_geometry',filesuffix=suffix)); fm=FileModel(str(geom))
        require(2005 in fm.years,'Local reconstruction missing 2005 geometry'); fm.run_until(2005)
        a0,v0=float(fm.area_m2),float(fm.volume_m3)
        require(np.isfinite([a0,v0]).all() and a0>0 and v0>0,'Invalid reconstructed 2005 geometry')
        files['reconstructed_geometry']=geom
        init=dict(init_model_filesuffix=suffix,init_model_yr=2005)
    else: init=dict(init_model_fls=fls)
    return init,a0,v0,dynamics,dict(method='inventory_geometry_forward_reconstruction',inventory_year=rgi_year,initial_year=first,dynamics_source=sources,rejected_candidates=errors)


def glacier(gid, entry, climate, provenance, cfg, workflow, utils, tasks):
    import xarray as xr
    from oggm.core.flowline import FileModel
    from oggm.core.massbalance import MonthlyTIModel
    source=Path(cfg.PATHS['working_dir'])/'per_glacier'/gid[:8]/gid[:11]/gid
    if source.exists(): shutil.rmtree(source)  # only our isolated, incomplete extraction
    gd,=workflow.init_glacier_directories([gid],from_prepro_level=4,prepro_base_url=CONFIG['era5_archive'],prepro_border=80,prepro_rgi_version='62')
    require(Path(gd.dir).resolve()==source.resolve(),'Unexpected L4 source path')
    files={k:Path(gd.get_filepath(k)) for k in ('mb_calib','climate_historical','model_flowlines')}
    require(all(p.is_file() for p in files.values()),'L4 base source missing')
    base_hashes={p.name:sha(p) for p in files.values()}
    fixed_dir=ROOT/entry['source_directory']; require(fixed_dir in (inventory.OUTPUT/gid,ROOT/legacy.OUT/gid),'Unexpected fixed glacier source')
    fixed=fixed_dir/'report.json'; require(sha(fixed)==entry['report_sha256'],'Fixed source report differs')
    require(base_hashes['climate_historical.nc']==read_json(fixed)['model_source_sha256']['climate_historical.nc'],'L4 climate differs from fixed ERA5 source')
    cal=read_json(files['mb_calib']); require(cal['rgi_id']==gid and cal['baseline_climate_source']=='ERA5','Wrong calibration')
    by_month, climate_ref=legacy.reference(files['climate_historical'],climate); legacy.climate_gate(climate_ref)
    require(not gd.is_tidewater and not gd.is_lake_terminating,'Unsupported calving glacier')
    recovery=None
    if gid in RECOVERY_IDS:
        init,a0,v0,dynamics,recovery=recovery_initialization(gd,cfg,tasks,FileModel,xr,files)
        print(gid,'RECOVERY',recovery,flush=True)
    else:
        files.update({k:Path(gd.get_filepath(k,filesuffix=tr.SOURCE_SUFFIX)) for k in ('model_geometry','model_diagnostics')})
        require(all(p.is_file() for p in files.values()),'L4 spinup source missing')
        with xr.open_dataset(files['model_diagnostics'],decode_times=False) as ds: dynamics={k:float(ds.attrs[k]) for k in ('glen_a','fs')}
        fm=FileModel(str(files['model_geometry'])); require(2005 in fm.years,'Missing 2005 geometry'); fm.run_until(2005)
        a0,v0=float(fm.area_m2),float(fm.volume_m3)
        init=dict(init_model_filesuffix=tr.SOURCE_SUFFIX,init_model_yr=2005)
    require(np.isfinite(list(dynamics.values())).all() and dynamics['glen_a']>0 and dynamics['fs']>=0,'Invalid spinup dynamics')
    require(a0>0 and v0>0,'Unsupported initial ice')
    hashes={p.name:sha(p) for p in files.values()}
    require(all(hashes[k]==v for k,v in base_hashes.items()),'Recovery changed base source')
    tasks.run_with_hydro(gd,run_task=tasks.run_from_climate_data,ys=2005,ye=2020,output_filesuffix=SUFFIX,store_monthly_hydro=True,store_model_geometry=True,store_monthly_step=False,**init,**dynamics)
    with xr.open_dataset(gd.get_filepath('model_diagnostics',filesuffix=SUFFIX),decode_times=False) as ds:
        require(np.array_equal(ds.time.values,tr.YEARS) and np.array_equal(ds.calendar_month_2d.values,np.arange(1,13)),'Invalid annual/monthly coordinates')
        a=np.asarray(ds.area_m2.values,float); v=np.asarray(ds.volume_m3.values,float)
        require(np.allclose(a[:-1],ds.on_area.values[:-1],rtol=1e-8,atol=.01) and math.isclose(a[0],a0,rel_tol=1e-8) and math.isclose(v[0],v0,rel_tol=1e-8),'Geometry/flux area differs')
        monthly=np.stack([np.asarray(ds[k+'_monthly'].values[:-1],float) for k in tr.FLUXES],axis=-1)/1000
        mb=np.asarray(ds.model_mb.values[:-1],float); residual=np.asarray(ds.residual_mb_monthly.values[:-1],float)
        require(np.isfinite(residual).all(),'Invalid OGGM residual correction')
        if 'calving_m3' in ds: require(np.allclose(ds.calving_m3.values,0,rtol=0,atol=1e-9),'Calving not supported')
    fmod=FileModel(gd.get_filepath('model_geometry',filesuffix=SUFFIX)); model=MonthlyTIModel(gd,bias=0)
    rho=float(cfg.PARAMS['ice_density']); daily=[]; mass=[]; fallback=np.zeros(3)
    for i,y in enumerate(YEARS):
        fmod.run_until(y); h=np.concatenate([np.asarray(f.surface_h,float) for f in fmod.fls]); ar=np.concatenate([np.asarray(f.bin_area_m2,float) for f in fmod.fls])
        require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all() and math.isclose(float(ar.sum()),a[i],rel_tol=1e-8,abs_tol=.01),'Invalid evolving geometry')
        mass.append(tr.mass_gate(monthly[i,:,2].sum()*1000,monthly[i,:,0].sum()*1000,v[i],v[i+1],rho,mb[i]))
        for j in range(12):
            field=physics.climate_month(model,y,j+1,by_month[y,j+1],h,utils.date_to_floatyear)
            w=[field['pdd']@ar,field['rain']@ar,field['snow']@ar]; fb=(field['rain']+field['snow'])@ar; columns=[]
            for k in range(3):
                x,method=tr.allocate(float(monthly[i,j,k]),w[k],fb); columns.append(x)
                if method not in ('zero','weighted'): fallback[k]+=monthly[i,j,k]
            daily.extend(np.column_stack(columns))
    require(hashes=={p.name:sha(p) for p in files.values()},'L4 source changed')
    save(gid,provenance,np.asarray(daily),monthly,a,v,source='L4 archive' if recovery is None else 'L4 recovery provisional',recovery=recovery,source_sha256=hashes,dynamics=dynamics,calibration=cal,ice_density_kg_m3=rho,max_mass_residual_kg=float(max(map(abs,mass))),fallback_m3=fallback.tolist())
    # Retain the archive, not the large extracted geometry. Published arrays and hashes are sufficient for the export.
    shutil.rmtree(source)


def worker(group, fetch):
    import oggm
    from oggm import cfg,workflow,utils,tasks
    require(oggm.__version__==CONFIG['oggm_version'],'Wrong OGGM version')
    plan=read_json(OUT/'workplan.json'); provenance=plan['provenance']; ids=plan['groups'][group]
    require(provenance['implementation']==sha(Path(__file__)) and provenance['fixed']==sha(fine.PRODUCTION),'Worker inputs changed')
    entries={e['rgi_id']:e for e in read_json(fine.PRODUCTION)['entries']}
    pending=[gid for gid in ids if not cached(gid,provenance)]
    if not pending: return
    climate=legacy.load_climate(); require(climate[3]==provenance['native'],'Worker climate differs')
    (WORK/group).mkdir(parents=True,exist_ok=True)
    cfg.initialize_minimal(logging_level='WARNING'); cfg.PATHS['working_dir']=str(WORK/group)
    cfg.PARAMS['border']=80; cfg.PARAMS['rgi_version']='62'; cfg.PARAMS['baseline_climate']='ERA5'; cfg.PARAMS['use_multiprocessing']=False; cfg.PARAMS['continue_on_error']=False; cfg.PARAMS['auto_skip_task']=False; cfg.PARAMS['store_model_geometry']=True
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    url,path=archive_location(group); cfg.PARAMS['has_internet']=bool(fetch)
    with (WORK/'.download.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX)
        require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
        if not path.is_file() or not path.stat().st_size:
            require(fetch,'L4 archive missing; rerun with --fetch-prepro: '+group)
            print('Acquiring',url,flush=True); actual=utils.file_downloader(url)
            require(actual and Path(actual).resolve()==path.resolve() and path.stat().st_size>0,'Archive acquisition failed: '+group)
    cfg.PARAMS['has_internet']=False
    consecutive=0; failures=[]
    for i,gid in enumerate(pending,1):
        require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free; stopping safely')
        try:
            glacier(gid,entries[gid],climate,provenance,cfg,workflow,utils,tasks); consecutive=0
        except Exception as e:
            failures.append(dict(rgi_id=gid,error=str(e),error_class=type(e).__name__)); traceback.print_exc(); consecutive+=1
        print(group,i,'/',len(pending),gid,'BLOCKED' if consecutive else 'COMPLETE',flush=True)
        atomic_json(GROUPS/(group+'.json'),dict(failures=failures,attempted=i,pending=len(pending)))
        require(consecutive<10,'Ten consecutive glacier failures; inspect group log')


def fixed_fallback(gid, entry, manifest_row):
    """Read only the previously authenticated historical liquid-water export."""
    require(gid in FIXED_FALLBACK_IDS and entry['rgi_id']==manifest_row['rgi_id']==gid,
            'Unapproved fixed fallback')
    require(entry['status'] in ('REUSED_30MIN','REUSED_5MIN','COMPUTED'),'Invalid fixed source status')
    folder=ROOT/entry['source_directory']
    require(folder in (inventory.OUTPUT/gid,ROOT/legacy.OUT/gid),'Unexpected fixed glacier source')
    require(sha(folder/'daily.csv')==entry['daily_sha256']==manifest_row['daily_sha256']
            and sha(folder/'report.json')==entry['report_sha256'],'Fixed fallback source changed: '+gid)
    q=coupling.read_daily(folder/'daily.csv')
    require(q.shape==(N,2) and np.isfinite(q).all() and (q>=0).all(),'Invalid fixed fallback flux')
    f=float(manifest_row['overlap_fraction'])
    require(0<f<=1 and coupling.close(q.sum(axis=0),[entry['melt_m3'],entry['rain_m3']])
            and coupling.close(q.sum(axis=0)*f,[float(manifest_row['scaled_melt_m3']),float(manifest_row['scaled_rain_m3'])]),
            'Fixed fallback totals differ: '+gid)
    return q


def fallback_members(manifest,prov):
    """Keep valid transient results even for allowlisted glaciers."""
    return {gid for gid in FIXED_FALLBACK_IDS & manifest.keys() if not cached(gid,prov)}


def export(args):
    jobs,entries,manifest,bad,prov=inputs(); reuse_pilot(prov)
    fallbacks=fallback_members(manifest,prov)
    for gid in sorted(fallbacks): fixed_fallback(gid,entries[gid],manifest[gid])
    print("Explicit historical fixed fallback:",sorted(fallbacks),flush=True)
    groups=defaultdict(list)
    for gid in sorted(manifest):
        if gid not in fallbacks and not cached(gid,prov): groups[gid[:11]].append(gid)
    atomic_json(OUT/'workplan.json',dict(provenance=prov,groups=groups))
    print('Transient inventory:',len(manifest),'represented;',len(bad),'existing omissions;',sum(map(len,groups.values())),'pending across',len(groups),'archive groups',flush=True)
    if groups:
        def run_group(group, ids):
            cmd=['bash',str(ROOT/'run_oggm.sh'),'-m','karakoram.transient_basin','--worker',group]
            if args.fetch_prepro: cmd.append('--fetch-prepro')
            with (GROUPS/(group+'.log')).open('a') as log:
                rc=subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode
            require(rc==0,'Group failed; inspect '+str(GROUPS/(group+'.log')))
        resource=parallel.plan(args.jobs,len(groups),worker_mib=1536)
        print('Group workers:',resource.workers,flush=True)
        try: parallel.run_batch(groups,run_group,resource)
        finally: coverage(jobs,manifest,bad,prov)
    else: coverage(jobs,manifest,bad,prov)
    require(all(gid in fallbacks or cached(gid,prov) for gid in manifest),'New blocked glaciers; inspect coverage report and group logs. No coupling performed.')
    aggregate(jobs,manifest,prov)


def coverage(jobs,manifest,bad,prov):
    done=[k for k in sorted(manifest) if cached(k,prov)]; missing=sorted(set(manifest)-set(done))
    fallback=sorted(set(missing)&FIXED_FALLBACK_IDS); missing=sorted(set(missing)-set(fallback))
    total=sum(float(j['polygon_overlap_besham_km2']) for j in jobs.values()); covered=sum(float(jobs[k]['polygon_overlap_besham_km2']) for k in done)
    fixed_area=sum(float(jobs[k]['polygon_overlap_besham_km2']) for k in fallback)
    recovered={k:cached(k,prov).get('recovery') for k in done if k in RECOVERY_IDS}
    report=dict(recovered=recovered,status=('TRANSIENT_EXPORT_INCOMPLETE' if missing else ('MIXED_EXPORT_COMPLETE_PROVISIONAL' if fallback else 'TRANSIENT_EXPORT_COMPLETE')),inventory=len(jobs),complete=len(done),fixed_fallback_ids=fallback,fixed_fallback_overlap_km2=fixed_area,represented=len(done)+len(fallback),represented_coverage_percent=100*(covered+fixed_area)/total,original_omissions=sorted(bad),pending_or_blocked=missing,coverage_percent=100*covered/total,covered_overlap_km2=covered,total_overlap_km2=total,provenance=prov)
    atomic_json(OUT/'coverage.json',report)
    files=[(OUT/'coverage.json','coverage.json')]+[(p,'groups/'+p.name) for p in GROUPS.glob('*.json')]
    terrain.archive(OUT,'5min_transient_basin_coverage.zip',files)
    print(report['status'],len(done),'transient +',len(fallback),'fixed /',len(manifest),flush=True)


def fractions(allocated, area, base):
    """No silent clipping or moving ice beyond its original overlap cells."""
    require(np.isfinite(allocated).all() and (allocated>=0).all(),'Invalid allocated area')
    target=allocated/area
    return target, np.argwhere(((target>=1)|(base[None,:]==1))&(target!=base[None,:]))


def aggregate(jobs,manifest,prov):
    from netCDF4 import Dataset
    g=fine.grid(); order=np.lexsort((g['ij'][:,1],g['ij'][:,0])); cells=g['ij'][order]; area=g['area'][order]; idx={tuple(x):i for i,x in enumerate(cells)}; y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']
    ov=defaultdict(list)
    for row in read_csv(inventory.FINE/'overlap.csv'):
        ov[row['rgi_id']].append((float(row['glacier_polygon_area_in_cell_m2']),idx[(int(row['grid_row']),int(row['grid_col']))]))
    require(set(ov)==set(jobs),'Overlap membership differs')
    with Dataset(prod.REPLAY/coupling.NAMES['cover']) as ds:
        yr=fine.landcover_year(); t=[z.year for z in legacy.dates(ds['time'])]; base=fine.numeric(ds['on_area'][t.index(yr)])[cells[:,0],cells[:,1]]
    fallbacks=fallback_members(manifest,prov)
    entries={e['rgi_id']:e for e in read_json(fine.PRODUCTION)['entries']}
    fixed={gid:fixed_fallback(gid,entries[gid],manifest[gid]) for gid in sorted(fallbacks)}
    inputs=dict(provenance=prov,series={gid:cached(gid,prov)['series_sha256'] for gid in sorted(manifest) if gid not in fallbacks},fixed_fallback={gid:dict(daily=entries[gid]['daily_sha256'],report=entries[gid]['report_sha256']) for gid in sorted(fallbacks)},replay=sha(prod.REPLAY/'report.json'))
    if fine.checkpoint(MAPS,inputs): return
    flux=np.zeros((N,len(cells),2)); allocated=np.zeros((15,len(cells))); totals=np.zeros((16,2)); annual=[]; fallback=np.zeros(3)
    for n,(gid,m) in enumerate(sorted(manifest.items()),1):
        if n%500==0: print("Transient basin aggregation:",n,"/",len(manifest),flush=True)
        fraction=float(m['overlap_fraction']); require(0<fraction<=1,'Invalid basin fraction')
        release=idx[(int(m['release_row']),int(m['release_col']))]; weights=ov[gid]; overlap=math.fsum(z for z,_ in weights)
        require(math.isclose(overlap/1e6,float(m['overlap_km2']),rel_tol=2e-6,abs_tol=3e-5) and all(z>0 for z,_ in weights),'Invalid overlap')
        if gid in fixed:
            q=fixed[gid]
            flux[:,release]+=q*fraction
            # Exactly reproduce original per-cell polygon overlap (not RGI area).
            for z,i in weights: allocated[:,i]+=z
            totals[:,0]+=overlap
            annual.append(dict(rgi_id=gid,initialization_source='v0.2.5 fixed historical fallback',recovery_method='OGGM domain boundary violation',overlap_fraction=fraction,area_2005_m2='',area_2020_m2='',volume_2005_m3='',volume_2020_m3='',basin_melt_m3=float(q[:,0].sum()*fraction),basin_rain_m3=float(q[:,1].sum()*fraction),max_mass_residual_kg='',basin_fixed_overlap_m2=overlap))
            continue
        r=cached(gid,prov)
        with np.load(CASES/gid/'series.npz',allow_pickle=False) as data:
            q,mo,a,v=[data[k] for k in ('daily','monthly','area','volume')]
        check_series(q,mo,a,v)
        flux[:,release]+=q[:,:2]*fraction
        for z,i in weights: allocated[:,i]+=a[:-1]*fraction*z/overlap
        totals[:,0]+=a*fraction; totals[:,1]+=v*fraction
        fallback+=np.asarray(r['fallback_m3'])*fraction
        annual.append(dict(rgi_id=gid,initialization_source=r['source'],recovery_method=(r.get('recovery') or {}).get('method',''),overlap_fraction=fraction,area_2005_m2=float(a[0]),area_2020_m2=float(a[-1]),volume_2005_m3=float(v[0]),volume_2020_m3=float(v[-1]),basin_melt_m3=float(q[:,0].sum()*fraction),basin_rain_m3=float(q[:,1].sum()*fraction),max_mass_residual_kg=r['max_mass_residual_kg'],basin_fixed_overlap_m2=0.))
    require(np.allclose(allocated.sum(axis=1),totals[:-1,0],rtol=1e-11,atol=.01) and np.allclose(flux.sum(axis=(0,1)),[sum(r['basin_melt_m3'] for r in annual),sum(r['basin_rain_m3'] for r in annual)],rtol=1e-11,atol=.01),'Basin area or flux closure fails')
    cover,invalid=fractions(allocated,area,base)
    atomic_json(OUT/'area_gate.json',dict(invalid=[dict(year=2005+int(j),row=int(cells[i,0]),col=int(cells[i,1]),fraction=float(cover[j,i]),base=float(base[i])) for j,i in invalid],maximum_fraction=float(cover.max())))
    if len(invalid):
        terrain.archive(OUT,'5min_transient_basin_area_gate.zip',[(OUT/'area_gate.json','area_gate.json'),(OUT/'coverage.json','coverage.json')])
        raise RuntimeError('Cell capacity/zero-land transition gate failed; inspect area_gate.json. No clipping or CWatM run.')
    days=ref.dates_between(ref.START,hydro.LAST); pre=len(days)-N
    with fine.staging(MAPS) as stage:
        for k,key in enumerate(('melt','rain')):
            name=coupling.NAMES[key]; var=coupling.VARIABLES[key]
            with Dataset(prod.REPLAY/name) as src, Dataset(stage/name,'w',format='NETCDF4') as dst:
                require(legacy.dates(src['time'])==days and np.array_equal(src['lat'][:],g['lat']) and np.array_equal(src['lon'][:],g['lon']),'Replay grid/date differs')
                for coord in ('time','lat','lon'):
                    sv=src[coord]; dst.createDimension(coord,len(sv)); dv=dst.createVariable(coord,'f8',(coord,)); dv.setncatts({a:sv.getncattr(a) for a in sv.ncattrs() if a!='_FillValue'}); dv[:]=sv[:]
                dv=dst.createVariable(var,'f4',('time','lat','lon'),zlib=True,complevel=3,chunksizes=(31,len(g['lat']),len(g['lon']))); dv.units='m3 day-1'
                for j in range(0,len(days),31):
                    end=min(j+31,len(days)); frame=np.zeros((end-j,len(g['lat']),len(g['lon'])),'f4')
                    if j<pre: frame[:min(end,pre)-j]=src[var][j:min(end,pre)]
                    if end>pre: frame[max(0,pre-j):,y,x]=flux[max(j,pre)-pre:end-pre,:,k]
                    dv[j:end]=frame
            with Dataset(stage/name) as ds:
                for j in range(0,N,31):
                    require(np.array_equal(fine.numeric(ds[var][pre+j:pre+min(j+31,N)])[:,y,x],flux[j:j+31,:,k].astype('f4')),'Encoded flux readback differs')
        np.savez_compressed(stage/'area.npz',cells=cells,base=base,cover=cover,area=area)
        write_csv(stage/'glaciers.csv',annual); write_csv(stage/'annual_geometry.csv',[dict(year=y,basin_area_m2=float(a),basin_transient_only_ice_volume_m3=float(v)) for y,(a,v) in zip(range(2005,2021),totals)])
        fine.finish(stage,inputs,status='TRANSIENT_BASIN_MAPS_COMPLETE_PROVISIONAL',represented=len(manifest),transient_count=len(manifest)-len(fixed),fixed_fallback_ids=sorted(fixed),fixed_fallback_overlap_m2=sum(r['basin_fixed_overlap_m2'] for r in annual),fallback_m3=fallback.tolist(),historical_flux_m3=flux.sum(axis=(0,1)).tolist(),limitations=['Static polygon-overlap weights and provisional release cells','2001–2004 unchanged fixed forcing','Only historically represented glaciers; no new omissions','Off-glacier runoff excluded','Four documented domain-boundary failures may use authenticated historical fixed forcing; their ice volumes are excluded from transient volume totals. No new omissions.'])
    print('TRANSIENT_BASIN_MAPS_COMPLETE_PROVISIONAL',flush=True)


def map_arrays(folder, cells):
    from netCDF4 import Dataset
    g=fine.grid(); y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']; days=ref.dates_between(ref.START,hydro.LAST); result={}
    for key in ('melt','rain'):
        with Dataset(folder/coupling.NAMES[key]) as ds:
            require(legacy.dates(ds['time'])==days,'Flux dates differ')
            result[key]=np.concatenate([fine.numeric(ds[coupling.VARIABLES[key]][i:i+31])[:,y,x] for i in range(0,len(days),31)])
    return result


def runtime():
    """Use the tested adapter, additionally verifying every compressed flux cell."""
    sys.path.insert(0,str(ROOT/'cwatm/source'))
    from cwatm.hydrological_modules.readmeteo import readmeteo
    folder=Path(sys.argv[1]).resolve().parent; plan=read_json(folder/'plan.json')
    expected=map_arrays(MAPS,np.array(plan['cells'])); original=readmeteo.dynamic; count=0
    def checked(self,*a,**kw):
        nonlocal count
        original(self,*a,**kw)
        for k,name in [('melt','GlacierMelt'),('rain','GlacierRain')]:
            require(np.allclose(d.field(self.var,name,expected[k][count].shape),expected[k][count],rtol=1e-10,atol=.01),'Basin runtime flux differs: '+k+' day '+str(count))
        count+=1
    readmeteo.dynamic=checked
    try: dyn.runtime()
    finally: readmeteo.dynamic=original
    require(count==len(expected['melt']),'Basin runtime flux coverage incomplete')


def basin_command(folder):
    cmd=dyn.command(folder)
    require('from karakoram.dynamic_coupling import runtime' in cmd[-2],'Unexpected dynamic runtime launcher')
    cmd[-2]=cmd[-2].replace('karakoram.dynamic_coupling','karakoram.transient_basin')
    return cmd


def coupled():
    from netCDF4 import Dataset
    from . import final_validation as val
    jobs,entries,manifest,bad,prov=inputs(); mr=read_json(MAPS/'report.json'); require(mr['status']=='TRANSIENT_BASIN_MAPS_COMPLETE_PROVISIONAL' and mr['inputs']['provenance']==prov,'Basin maps not authenticated'); prod.authenticate_inputs(MAPS,mr['outputs'])
    require(mr['inputs']['replay']==sha(prod.REPLAY/'report.json'),'Replay changed')
    # Authenticate frozen production inputs and regression using the tested pilot controller.
    _,baseline,year,_=dyn.inputs()
    with np.load(MAPS/'area.npz',allow_pickle=False) as z: cells,base,cover,area=[z[k] for k in ('cells','base','cover','area')]
    expected=map_arrays(MAPS,cells); days=ref.dates_between(ref.START,hydro.LAST); schedule={}; prev=base
    for y,target in zip(YEARS,cover):
        if not np.array_equal(prev,target): schedule[f'{y}-01-01']=target.tolist()
        prev=target
    plan=dict(cover=base.tolist(),cells=cells.tolist(),area=area.tolist(),end=str(hydro.LAST),schedule=schedule,release_index=0,release_base={k:a[:,0].tolist() for k,a in expected.items()},flux_delta={})
    settings=prod.settings(RUN,year)
    for key in ('melt','rain'):
        name=coupling.NAMES[key]; require(str(prod.REPLAY/name) in settings,'Missing glacier path'); settings=settings.replace(str(prod.REPLAY/name),str(MAPS/name))
    provenance=dict(maps=sha(MAPS/'report.json'),pilot=prov['pilot'],production=sha(prod.OUT/'report.json'),implementation=prov['implementation'])
    if (RUN/'report.json').exists():
        r=read_json(RUN/'report.json'); require(r['provenance']==provenance and read_json(RUN/'plan.json')==plan and (RUN/'settings.ini').read_text()==settings,'Cached coupling differs'); prod.authenticate_inputs(RUN,r['outputs'])
    else:
        if RUN.exists():
            failed=RUN.with_name('cwatm.failed'); shutil.rmtree(failed,ignore_errors=True); RUN.rename(failed)
        RUN.mkdir(); atomic_json(RUN/'plan.json',plan); (RUN/'settings.ini').write_text(settings)
        cmd=basin_command(RUN)
        print('Running basin-wide CWatM:',RUN/'run.log',flush=True)
        with (RUN/'run.log').open('w') as log: rc=subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode
        require(rc==0,'Basin coupling failed; inspect '+str(RUN/'run.log'))
    rows=d.validate_rows(read_csv(RUN/'budget_daily.csv'),days,float(area.sum())); transitions=read_csv(RUN/'transitions.csv')
    require(all(abs(float(r['residual_m3']))<=.01 and float(r['soil_residual_deficit_m3'])>=0 and float(r['groundwater_exchange_m3'])>=0 for r in transitions),'Storage transition closure failed')
    wanted=set(); prev=base
    for day,target in schedule.items():
        target=np.array(target); wanted.update((day,int(i)) for i in np.flatnonzero(target!=prev)); prev=target
    require(len(transitions)==len(wanted) and {(r['date'],int(r['index'])) for r in transitions}==wanted,'Incomplete annual transitions')
    g=fine.grid(); yy=cells[:,0]-g['r0']; xx=cells[:,1]-g['c0']; land=area*(1-base)
    pr=next(prod.REPLAY/n for n,(_,v,_) in ref.replay_sources().items() if v=='pr')
    with Dataset(pr) as ds:
        for j in range(0,len(days),31):
            block=fine.numeric(ds['pr'][j:j+31])[:,yy,xx]
            for k,b in enumerate(block):
                i=j+k; row=rows[i]; day=str(days[i])
                if day in schedule: land=area*(1-np.array(schedule[day]))
                require(np.isclose(row['non_glacier_area_m2'],land.sum(),rtol=1e-7,atol=.05) and np.isclose(row['precipitation'],np.dot(b,land)*float(prod.PARAMS['precipitation_coversion']),rtol=2e-6,atol=.05),'Runtime non-glacier forcing differs')
                require(np.allclose([row['glacier_melt'],row['glacier_rain']],[expected[k][i].sum() for k in ('melt','rain')],rtol=1e-10,atol=.01),'Runtime basin flux differs')
    balance=snow.balance_checks(rows); ev=[r for r in rows if r['date']>=str(hydro.FIRST)]; dates,obs=val.observed_series(); fixed=[r for r in baseline if r['date']>=str(hydro.FIRST)]
    q=hydro.read_discharge(RUN/'discharge_daily.csv',dates); require(np.allclose(q,[r['outlet_end_m3s'] for r in ev],rtol=1e-5,atol=.05),'Discharge output differs')
    paired=[]; scores=[]; cal=np.array([x<=hydro.CALIBRATION_END for x in dates]); series={}
    for case,rs in [('fixed',fixed),('transient',ev)]:
        series[case]={'end_of_day':np.array([r['outlet_end_m3s'] for r in rs]),'daily_mean':np.array([r['outlet_m3']/d.SEC for r in rs])}
        for period,mask in [('calibration',cal),('validation',~cal),('full',np.ones(len(cal),bool))]:
            for name,a in series[case].items():
                metrics=val.period_metrics(a[mask],obs[mask],[x for x,m in zip(dates,mask) if m]); scores.append(dict(case=case,period=period,discharge_definition=name,**{k:metrics[k] for k in val.METRICS}))
    for i,day in enumerate(dates): paired.append(dict(date=str(day),observed_m3s=float(obs[i]),**{case+'_'+name+'_m3s':float(a[i]) for case,s in series.items() for name,a in s.items()}))
    write_csv(OUT/'comparison_daily.csv',paired); write_csv(OUT/'comparison_scores.csv',scores)
    atomic_json(RUN/'report.json',dict(status='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL',provenance=provenance,outputs={n:sha(RUN/n) for n in dyn.FILES},balance=balance,fixed_fallback_ids=mr['fixed_fallback_ids'],transition_cells=len(transitions),max_transition_residual_m3=max([abs(float(r['residual_m3'])) for r in transitions] or [0.])))
    terrain.archive(OUT,'5min_transient_basin_review.zip',[(OUT/n,n) for n in ('coverage.json','area_gate.json','comparison_daily.csv','comparison_scores.csv')]+[(MAPS/n,'forcing/'+n) for n in ('report.json','glaciers.csv','annual_geometry.csv')]+[(RUN/n,'cwatm/'+n) for n in ('report.json','budget_daily.csv','transitions.csv')]); print('BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--jobs',default='auto'); p.add_argument('--fetch-prepro',action='store_true'); p.add_argument('--worker'); p.add_argument('--couple',action='store_true'); args=p.parse_args()
    for path in (OUT,CASES,GROUPS,WORK): path.mkdir(parents=True,exist_ok=True)
    if args.worker: worker(args.worker,args.fetch_prepro); return
    lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        if args.couple: coupled()
        else: export(args)

if __name__=='__main__': main()
