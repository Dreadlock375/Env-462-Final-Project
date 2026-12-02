"""Provisional GFDL-ESM4 SSP3-7.0 basin projection; immutable historical states."""
from __future__ import annotations
import argparse
from collections import defaultdict
from contextlib import ExitStack
import datetime as dt
import fcntl
import math
from pathlib import Path
import shutil
import subprocess
import sys
import traceback
import numpy as np
from .common import ROOT, CONFIG, require, sha, read_json, read_csv, write_csv, atomic_json
from . import future_forcing as ff, future_glacier_pilot as pilot, future_terminal as term, future_restart as restart
from . import transient_basin as b, transient as tr, fine_historical as fine, fine_glaciers as inv, glaciers as legacy
from . import production as prod, parallel, terrain, coupling, refinement as ref, hydrology as hydro, dynamic_coupling as dyn, diagnostics as d, snow

OUT=ROOT/'results/5min/future/projection/gfdl-esm4/ssp370'
CASES=OUT/'individual'; GROUPS=OUT/'groups'; RUN=OUT/'cwatm'; WORK=ROOT/'working/future_projection'
MAPS=ff.BASE/'projection_glacier_forcing'; HUMID=ff.BASE/'projection_humidity'
DAYS=ff.FUTURE; YEARS=pilot.YEARS; N=len(DAYS)

# Exact prior implementation authenticated by the uploaded coverage receipt.
PREVIOUS_IMPLEMENTATION = "665a6affe5780fcbfd2b919f739d983596b6f19e952ea4fef6c7ddf947e01aa6"
DOMAIN_RECOVERY_IDS = frozenset({
    'RGI60-14.06818',
    'RGI60-14.07609',
    'RGI60-14.07743',
    'RGI60-14.08853',
    'RGI60-14.08903',
    'RGI60-14.09547',
    'RGI60-14.17091',
    'RGI60-14.17562',
    'RGI60-14.21437',
    'RGI60-14.25772',
    'RGI60-14.25789',
})
EXTINCTION_RECOVERY_IDS = frozenset({
    'RGI60-14.01095',
    'RGI60-14.01158',
    'RGI60-14.01242',
    'RGI60-14.01691',
    'RGI60-14.01952',
    'RGI60-14.02133',
    'RGI60-14.02276',
    'RGI60-14.02461',
    'RGI60-14.02462',
    'RGI60-14.02502',
    'RGI60-14.02676',
    'RGI60-14.02738',
    'RGI60-14.03030',
    'RGI60-14.03168',
    'RGI60-14.03275',
    'RGI60-14.03548',
    'RGI60-14.03737',
    'RGI60-14.03889',
    'RGI60-14.03926',
    'RGI60-14.03985',
    'RGI60-14.04064',
    'RGI60-14.04083',
    'RGI60-14.04443',
    'RGI60-14.04583',
    'RGI60-14.05135',
    'RGI60-14.07984',
    'RGI60-14.08186',
    'RGI60-14.08532',
    'RGI60-14.08573',
    'RGI60-14.11187',
    'RGI60-14.11254',
    'RGI60-14.19283',
    'RGI60-14.19443',
    'RGI60-14.19661',
    'RGI60-14.21338',
    'RGI60-14.21353',
    'RGI60-14.21369',
    'RGI60-14.21479',
    'RGI60-14.21498',
    'RGI60-14.21569',
    'RGI60-14.21739',
    'RGI60-14.21807',
})
RECOVERY_IDS = DOMAIN_RECOVERY_IDS | EXTINCTION_RECOVERY_IDS


def references():
    mr,_=term.reference(); hand=read_json(ff.OUT/'handoff.json'); terminal=read_json(term.OUT/'report.json'); rr=read_json(restart.OUT/'report.json')
    require(hand['status']=='2020_HANDOFF_CAPACITY_PASSED_NOT_PROJECTION_READY' and terminal['status']=='TRANSIENT_TERMINAL_STATES_COMPLETE' and rr['status']=='NATIVE_RESTART_REGRESSION_PASSED','Initialization gates not passed')
    require(hand['terminal_report']==sha(term.OUT/'report.json') and hand['restart_report']==sha(restart.OUT/'report.json') and terminal['maps']==sha(b.MAPS/'report.json') and terminal['inventory_sha256']==sha(term.OUT/'inventory.csv'),'Initialization provenance changed')
    prod.authenticate_inputs(ff.OUT,hand['outputs']); replay=restart.OUT/'replay'; receipt=read_json(replay/'run_receipt.json'); require(rr['replay']==sha(replay/'run_receipt.json') and rr['inputs']['implementation']==sha(Path(restart.__file__)) and rr['inputs']['historical']==sha(b.RUN/'report.json'),'Restart provenance changed'); prod.authenticate_inputs(replay,receipt['outputs'])
    split=restart.OUT/restart.SPLIT_CASE; require(rr['split']==sha(split/'run_receipt.json'),'Corrected split receipt differs'); prod.authenticate_inputs(split,read_json(split/'run_receipt.json')['outputs'])
    require(hand['native_restart']==rr['terminal_state_sha256']==sha(replay/'initial_20191231.nc') and hand['boundary']==rr['terminal_boundary_sha256']==sha(replay/'state_2019-12-31.npz'),'Native terminal state differs')
    cr=read_json(ff.CANDIDATE/'report.json'); fr=read_json(ff.FINE/'report.json'); require(cr['status']=='PRECIPITATION_DISTRIBUTION_CANDIDATE_PREPARED_NOT_ACCEPTED' and fr['status']=='FINE_PROJECTION_FORCING_CANDIDATE_PREPARED' and fr['inputs']['candidate']==sha(ff.CANDIDATE/'report.json') and fr['inputs']['implementation']==cr['inputs']['implementation']==sha(Path(ff.__file__)),'Future climate gate differs'); prod.authenticate_inputs(ff.CANDIDATE,cr['outputs']); prod.authenticate_inputs(ff.FINE,fr['outputs'])
    pr=read_json(pilot.OUT/'report.json'); require(pr['status']=='FUTURE_GLACIER_ADAPTER_PILOT_COMPLETE_PROVISIONAL','Future OGGM pilot incomplete')
    require(sha(fine.PRODUCTION)==mr['inputs']['provenance']['fixed'] and sha(fine.MAPS/'manifest.csv')==mr['inputs']['provenance']['manifest'],'Fixed glacier reference changed')
    manifest={r['rgi_id']:r for r in read_csv(fine.MAPS/'manifest.csv')}; require(set(manifest)==set(mr['inputs']['series'])|set(hand['fixed_fallbacks']) and set(hand['fixed_fallbacks'])==b.FIXED_FALLBACK_IDS,'Unexpected glacier membership')
    prov=dict(historical_maps=sha(b.MAPS/'report.json'),terminal=sha(term.OUT/'report.json'),restart=sha(restart.OUT/'report.json'),handoff=sha(ff.OUT/'handoff.json'),candidate=sha(ff.CANDIDATE/'report.json'),fine=sha(ff.FINE/'report.json'),pilot=sha(pilot.OUT/'report.json'),pilot_implementation=sha(Path(pilot.__file__)),implementation=sha(Path(__file__)))
    return mr,hand,manifest,prov


def check_flux(q,mo,a,v,kind,rho):
    pilot.check_series(q,mo,a,v)
    if kind in ('fixed_finite_proxy','domain_fixed_2020'): require((a==a[0]).all() and (v>0).all(),'Fixed geometry requires positive finite stock throughout')
    else:
        dead=np.flatnonzero(a==0)
        if len(dead):
            i=int(dead[0]); require((a[i:]==0).all() and (v[i:]==0).all() and (mo[i:]==0).all(),'Regrowth or runoff after modeled disappearance is unsupported')
    return max(abs(tr.mass_gate(mo[i,:,2].sum()*1000,mo[i,:,0].sum()*1000,v[i],v[i+1],rho,(v[i+1]-v[i])*rho)) for i in range(11))


def finite_stock(daily, initial_m3, rho):
    """Conservative inventory-volume proxy; stop rather than create ice or fake area."""
    require(np.isfinite(initial_m3) and initial_m3>0 and np.isfinite(rho) and rho>0,'Invalid fixed ice inventory proxy')
    stock=initial_m3*rho/1000+np.cumsum(daily[:,2]-daily[:,0],dtype=float)
    require(np.isfinite(stock).all() and (stock>0).all(),'Fixed fallback exhausts its finite ice/snow proxy; cannot maintain fixed coverage')
    return np.array([initial_m3]+[stock[(dt.date(y,1,1)-DAYS[0]).days-1]*1000/rho for y in range(2021,2032)]),float(stock.min())



def irreversible_extinction(q,mo,a,v,rho):
    """Retain the validated dynamic prefix; transfer subsequent land to CWatM.

    Raw OGGM years, including regrowth, must have closed before intervention.
    No ice mass is removed at the policy boundary: it is already exactly zero.
    The raw continuation is not a valid future restart state after this policy.
    """
    pilot.check_series(q,mo,a,v)
    for i in range(11):
        tr.mass_gate(mo[i,:,2].sum()*1000,mo[i,:,0].sum()*1000,v[i],v[i+1],rho,(v[i+1]-v[i])*rho)
    dead=np.flatnonzero(a==0)
    require(len(dead)>0 and 0<int(dead[0])<12,'No eligible new extinction boundary')
    i=int(dead[0]); require(v[i]==0,'Nonzero stock at extinction boundary')
    offset=(dt.date(int(YEARS[i]),1,1)-DAYS[0]).days
    extra=dict(extinction_year=int(YEARS[i]),raw_post_extinction_flux_m3=q[offset:].sum(axis=0).tolist(),raw_terminal_area_m2=float(a[-1]),raw_terminal_volume_m3=float(v[-1]),raw_post_extinction_area_m2=a[i:].tolist(),raw_post_extinction_volume_m3=v[i:].tolist(),limitation='Irreversible annual extinction policy: subsequent OGGM regrowth and on-glacier flux excluded; precipitation on released area handled by CWatM. No ice removed at zero-stock boundary.')
    q=q.copy(); mo=mo.copy(); a=a.copy(); v=v.copy()
    q[offset:]=0; mo[i:]=0; a[i:]=0; v[i:]=0
    check_flux(q,mo,a,v,'dynamic_extinction_policy',rho)
    return q,mo,a,v,extra


def domain_fixed(gd,rows,state,rho,utils):
    """Compute climate-driven runoff on authenticated 2020 bins, not L3 bins."""
    from oggm.core.flowline import FileModel
    from oggm.core.massbalance import MonthlyTIModel
    source=term.STATES/gd.rgi_id/'model_geometry.nc'
    require(sha(source)==state['outputs']['model_geometry.nc'],'2020 domain fallback source differs')
    fmod=FileModel(str(source)); fmod.run_until(2020)
    h=np.concatenate([np.asarray(f.surface_h,float) for f in fmod.fls]); ar=np.concatenate([np.asarray(f.bin_area_m2,float) for f in fmod.fls])
    require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all() and np.isclose(ar.sum(),state['area_m2'],rtol=1e-8,atol=.01) and np.isclose(sum(f.volume_m3 for f in fmod.fls),state['volume_m3'],rtol=1e-8,atol=.01),'Domain fallback 2020 bins differ')
    model=MonthlyTIModel(gd,input_filesuffix=pilot.SUFFIX,bias=0); daily=[]; monthly=[]
    for y,m in rows:
        field=pilot.physics.climate_month(model,y,m,rows[y,m],h,utils.date_to_floatyear)
        melt,rain,snow,_=pilot.physics.split_daily_month(field,ar)
        a=np.column_stack([z@ar/1000 for z in (melt,rain,snow)]); daily.extend(a); monthly.append(a.sum(axis=0))
    q=np.asarray(daily); mo=np.asarray(monthly).reshape(11,12,3); a=np.full(12,float(state['area_m2'])); v,minimum=finite_stock(q,float(state['volume_m3']),rho)
    return q,mo,a,v,dict(initial_geometry_sha256=sha(source),initial_stock_m3=float(state['volume_m3']),min_water_equivalent_stock_m3=minimum,limitation='Fixed authenticated 2020 geometry after domain failure; finite ice/snow stock, not dynamic ice volume. No extrapolated flowline or disabled boundary checks.')


def compatible_checkpoint(gid,old,new):
    if old==new: return True
    if gid in RECOVERY_IDS: return False
    # Only the exact pre-recovery controller may supply unchanged checkpoints.
    previous=dict(new['provenance'],implementation=PREVIOUS_IMPLEMENTATION)
    return old==dict(new,provenance=previous)


def member_inputs(gid,mr,prov):
    if gid in mr['inputs']['series']:
        r=term.existing(gid,mr); require(r,'Terminal state missing: '+gid); source=sha(term.STATES/gid/'report.json')
    else:
        require(gid in b.FIXED_FALLBACK_IDS,'Unknown member'); r=None; source=mr['inputs']['fixed_fallback'][gid]['report']
    return dict(provenance=prov,gid=gid,source=source),r


def cached(gid,inputs):
    folder=CASES/gid
    if not folder.exists(): return None
    r=read_json(folder/'report.json'); require(compatible_checkpoint(gid,r['inputs'],inputs) and r['status']=='FUTURE_GLACIER_COMPLETE_PROVISIONAL','Projection checkpoint differs: '+gid); prod.authenticate_inputs(folder,r['outputs']); return r


def save(gid,inputs,q,mo,a,v,kind,rho,extra,geom=None):
    residual=check_flux(q,mo,a,v,kind,rho)
    with fine.staging(CASES/gid) as stage:
        np.savez_compressed(stage/'series.npz',daily=q,monthly=mo,area=a,volume=v)
        if geom is not None: shutil.copy2(geom,stage/'model_geometry.nc')
        fine.finish(stage,inputs,status='FUTURE_GLACIER_COMPLETE_PROVISIONAL',rgi_id=gid,kind=kind,ice_density_kg_m3=rho,max_mass_residual_kg=float(residual),details=extra)


def native_fields():
    from netCDF4 import Dataset
    with Dataset(ff.CANDIDATE/ff.NATIVE_NAME) as ds:
        require(legacy.dates(ds['time'])==ff.fc.DATES and ds['tas'].units=='K' and ds['pr'].units=='kg m-2 s-1','Native climate differs')
        return fine.numeric(ds['lat'][:]),fine.numeric(ds['lon'][:]),fine.numeric(ds['tas'][-N:]),fine.numeric(ds['pr'][-N:])


def climate_for(gd,source,fields):
    from netCDF4 import Dataset
    lat,lon,t,p=fields
    with Dataset(source/'climate_historical.nc') as ds:
        require(ds.climate_source.strip().upper()=='ERA5','Original climate not ERA5'); h=float(ds.ref_hgt); x=float(ds.ref_pix_lon)%360; y=float(ds.ref_pix_lat)
    i,j=legacy.exact_index(lat,y),legacy.exact_index(lon,x)
    rows=pilot.month_rows(DAYS,t[:,i,j]-273.15,p[:,i,j]*86400); times,tt,pp=pilot.monthly_values(rows)
    gd.write_monthly_climate_file(times,pp,tt,h,x,y,source=pilot.SOURCE,filesuffix=pilot.SUFFIX,calendar='proleptic_gregorian')
    with Dataset(gd.get_filepath('climate_historical',filesuffix=pilot.SUFFIX)) as ds:
        require(legacy.dates(ds['time'])==[z.date() for z in times] and ds.climate_source==pilot.SOURCE and ds.ref_hgt==h and ds.ref_pix_lon==x and ds.ref_pix_lat==y,'Future climate metadata differs')
        require(np.allclose(fine.numeric(ds['temp'][:]),tt,rtol=1e-7,atol=1e-5) and np.allclose(fine.numeric(ds['prcp'][:]),pp,rtol=1e-7,atol=1e-5),'Monthly climate encoding differs')
    return rows


def worker(group):
    import oggm
    from oggm import cfg,workflow,utils,tasks
    require(oggm.__version__==CONFIG['oggm_version'],'OGGM version differs')
    plan=read_json(OUT/'workplan.json'); mr,hand,manifest,prov=references(); require(plan['provenance']==prov,'Worker provenance differs')
    entries={e['rgi_id']:e for e in read_json(fine.PRODUCTION)['entries']}; work=WORK/group; work.mkdir(parents=True,exist_ok=True)
    cfg.initialize_minimal(logging_level='WARNING'); cfg.PATHS['working_dir']=str(work)
    for k,val in dict(border=80,rgi_version='62',baseline_climate='ERA5',use_multiprocessing=False,continue_on_error=False,auto_skip_task=False,store_model_geometry=True,has_internet=False).items(): cfg.PARAMS[k]=val
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    fields=None; failures=[]; ids=plan['groups'][group]
    for i,gid in enumerate(ids,1):
        inputs,state=member_inputs(gid,mr,prov)
        if cached(gid,inputs): continue
        require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
        source=work/'per_glacier'/gid[:8]/gid[:11]/gid
        try:
            rho=float(cfg.PARAMS['ice_density'])
            if state and state['extinct']:
                save(gid,inputs,np.zeros((N,3)),np.zeros((11,12,3)),np.zeros(12),np.zeros(12),'extinct_no_regrowth',rho,{})
            elif gid==tr.GID:
                folder=pilot.OUT/gid; r=read_json(folder/'report.json'); prod.authenticate_inputs(folder,r['outputs']); hist=read_json(tr.OUT/'report.json')
                require(r['status']=='DYNAMIC_CONTINUATION_PILOT_COMPLETE_PROVISIONAL' and r['inputs']==dict(candidate=prov['candidate'],handoff=prov['handoff'],implementation=prov['pilot_implementation'],source_hashes=hist['source_sha256'],terminal_geometry=state['outputs']['model_geometry.nc']) and r['calibration']==state['calibration'],'Pilot receipt differs')
                with np.load(folder/'series.npz',allow_pickle=False) as z: q,mo,a,v=[z[k] for k in ('daily','monthly','area','volume')]
                require(np.allclose([a[0],v[0]],[state['area_m2'],state['volume_m3']],rtol=1e-8,atol=.01),'Pilot initial geometry differs')
                save(gid,inputs,q,mo,a,v,'dynamic',float(r['ice_density_kg_m3']),dict(reused_pilot=sha(folder/'report.json')),folder/'model_geometry.nc')
            else:
                fixed=state is None; level=3 if fixed else 4; _,archive=b.archive_location(group)
                if fixed: archive=Path(str(archive).replace('/L4/','/L3/'))
                require(archive.is_file() and archive.stat().st_size>0,'Local OGGM archive missing: '+str(archive))
                if source.exists(): shutil.rmtree(source)
                gd,=workflow.init_glacier_directories([gid],from_prepro_level=level,prepro_base_url=CONFIG['era5_archive'],prepro_border=80,prepro_rgi_version='62'); require(Path(gd.dir).resolve()==source.resolve(),'Unexpected extraction path')
                if fixed:
                    e=entries[gid]; path=ROOT/e['source_directory']/'report.json'; require(sha(path)==e['report_sha256']==inputs['source'],'Fixed report differs'); original=read_json(path); hashes=original['model_source_sha256']; cal=original['calibration']
                else:
                    original=b.cached(gid,mr['inputs']['provenance']); require(original and original['series_sha256']==mr['inputs']['series'][gid],'Historical checkpoint differs'); hashes=original['source_sha256']; cal=state['calibration']
                require(all(sha(source/n)==digest for n,digest in hashes.items()),'Original archive source differs')
                require(read_json(source/'mb_calib.json')==cal and all(cfg.PARAMS[k]==v for k,v in cal['mb_global_params'].items()),'Mass balance calibration differs')
                if fields is None: fields=native_fields()
                rows=climate_for(gd,source,fields)
                if fixed:
                    q,mo,extra=pilot.fixed(gd,rows,original,utils); fl=gd.read_pickle('model_flowlines'); initial=math.fsum(float(f.volume_m3) for f in fl); v,minimum=finite_stock(q,initial,rho); a=np.full(12,extra['modeled_area_m2']); kind='fixed_finite_proxy'; geom=None
                    extra=dict(initial_inventory_volume_proxy_m3=initial,min_water_equivalent_stock_m3=minimum,source_hashes=hashes,limitation='Inventory-date L3 inversion volume used as provisional 2020 finite ice/snow stock, not reconstructed 2020 volume; fixed polygon cover. Stop on stock exhaustion.')
                else:
                    try:
                        q,mo,a,v,extra,geom,_=pilot.dynamic(gd,rows,term.STATES/gid/'model_geometry.nc',state,cfg,tasks,utils); kind='dynamic'
                    except RuntimeError as exc:
                        if gid not in DOMAIN_RECOVERY_IDS or not str(exc).startswith('Glacier exceeds domain boundaries, at year:'): raise
                        q,mo,a,v,extra=domain_fixed(gd,rows,state,rho,utils); extra['domain_failure']=str(exc); kind='domain_fixed_2020'; geom=None
                    if kind=='dynamic' and gid in EXTINCTION_RECOVERY_IDS:
                        try: check_flux(q,mo,a,v,kind,rho)
                        except RuntimeError as exc:
                            if str(exc)!='Regrowth or runoff after modeled disappearance is unsupported': raise
                            q,mo,a,v,policy=irreversible_extinction(q,mo,a,v,rho); extra=dict(raw_oggm_diagnostics=extra,**policy); kind='dynamic_extinction_policy'; geom=None
                    extra['source_hashes']=hashes
                require(all(sha(source/n)==digest for n,digest in hashes.items()),'Original archive inputs changed')
                save(gid,inputs,q,mo,a,v,kind,rho,extra,geom)
                shutil.rmtree(source)
            print(group,i,'/',len(ids),gid,'COMPLETE',flush=True)
        except Exception as exc:
            failures.append(dict(rgi_id=gid,error=str(exc),error_class=type(exc).__name__)); traceback.print_exc(); print(group,i,'/',len(ids),gid,'BLOCKED',flush=True)
        atomic_json(GROUPS/(group+'.json'),dict(attempted=i,failures=failures))
        require(not (gid in b.FIXED_FALLBACK_IDS and failures and failures[-1]['rgi_id']==gid),'Finite fallback blocked; inspect group log')
        require(len(failures)<10,'Ten failures in group; inspect log')


def coverage(mr,manifest,prov,error=None):
    rows=[]
    for gid in sorted(manifest):
        inputs,_=member_inputs(gid,mr,prov); r=cached(gid,inputs)
        rows.append(dict(rgi_id=gid,status=r['status'] if r else 'PENDING_OR_BLOCKED',kind=r['kind'] if r else '',report_sha256=sha(CASES/gid/'report.json') if r else ''))
    write_csv(OUT/'inventory.csv',rows); complete=sum(r['status']=='FUTURE_GLACIER_COMPLETE_PROVISIONAL' for r in rows)
    atomic_json(OUT/'coverage.json',dict(status='PROJECTION_GLACIER_EXPORT_COMPLETE' if complete==len(rows) and error is None else 'PROJECTION_GLACIER_EXPORT_INCOMPLETE',completed=complete,required=len(rows),pending=[r['rgi_id'] for r in rows if not r['report_sha256']],inventory_sha256=sha(OUT/'inventory.csv'),kinds={k:sum(r['kind']==k for r in rows) for k in sorted({r['kind'] for r in rows}) if k},provenance=prov,worker_error=error))
    terrain.archive(OUT,'5min_future_projection_coverage.zip',[(OUT/n,n) for n in ('coverage.json','inventory.csv')]+[(p,'groups/'+p.name) for p in GROUPS.glob('*.json')]); print('Future glacier coverage:',complete,'/',len(rows),flush=True)
    require(complete==len(rows) and error is None,'Future export blocked; no coupling authorized')


def export(jobs):
    mr,hand,manifest,prov=references(); groups=defaultdict(list)
    for gid in sorted(manifest):
        inputs,_=member_inputs(gid,mr,prov)
        if not cached(gid,inputs): groups[gid[:11]].append(gid)
    print('Future glaciers pending:',sum(map(len,groups.values())),flush=True)
    # Resolve the four finite-stock approximations before scheduling the bulk.
    first={g:[k for k in ids if k in b.FIXED_FALLBACK_IDS] for g,ids in groups.items()}
    first={g:ids for g,ids in first.items() if ids}
    rest={g:[k for k in ids if k not in b.FIXED_FALLBACK_IDS] for g,ids in groups.items()}
    rest={g:ids for g,ids in rest.items() if ids}
    def launch(group,ids):
        with (GROUPS/(group+'.log')).open('a') as log:
            require(subprocess.run(['bash',str(ROOT/'run_oggm.sh'),'-m','karakoram.future_projection','--worker',group],cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode==0,'Future worker failed: '+group)
    error=None
    try:
        for batch in (first,rest):
            if not batch: continue
            atomic_json(OUT/'workplan.json',dict(provenance=prov,groups=batch))
            parallel.run_batch(batch,launch,parallel.plan(jobs,len(batch),worker_mib=2048))
    except Exception as exc: error=str(exc)
    coverage(mr,manifest,prov,error)


def cap_humidity(q,t,p):
    require(np.isfinite(q).all() and np.isfinite(t).all() and np.isfinite(p).all() and (q>=0).all() and (q<1).all() and (p>0).all(),'Invalid humidity inputs')
    e=terrain.saturation(t); require((e<p).all(),'Saturation pressure exceeds surface pressure')
    # Store a representable float32 value not greater than saturation.
    cap=.622*e/(p-.378*e); c=cap.astype('f4'); c=np.where(c>cap,np.nextafter(c,np.float32(0)),c)
    return np.minimum(q,c)


def humidity(fr):
    from netCDF4 import Dataset
    inputs=dict(fine=sha(ff.FINE/'report.json'),implementation=sha(Path(__file__)))
    if fine.checkpoint(HUMID,inputs): return
    require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
    g=fine.grid(); y,x=g['y'],g['x']; names=fr['files']; count=0; maxdiff=0.
    with fine.staging(HUMID) as stage:
        target=stage/names['huss']; shutil.copy2(ff.FINE/names['huss'],target)
        with Dataset(target,'r+') as q, Dataset(ff.FINE/names['tas']) as t, Dataset(ff.FINE/names['ps']) as p:
            for src in (q,t,p): require(legacy.dates(src['time'])==DAYS and np.array_equal(src['lat'][:],g['lat']) and np.array_equal(src['lon'][:],g['lon']),'Humidity grid differs')
            for i in range(0,N,31):
                sl=slice(i,min(i+31,N)); a=fine.numeric(q['huss'][sl]); old=a[:,y,x].copy(); z=cap_humidity(old,fine.numeric(t['tas'][sl])[:,y,x],fine.numeric(p['ps'][sl])[:,y,x]); count+=int((z<old).sum()); maxdiff=max(maxdiff,float((old-z).max())); a[:,y,x]=z; q['huss'][sl]=a
                require(np.array_equal(fine.numeric(q['huss'][sl])[:,y,x],z.astype('f4')),'Humidity encoding differs')
            q.humidity_safeguard='Active cells: cap inferred daily mean RH at liquid-water saturation; sensitivity approximation, not hourly validation.'
        fine.finish(stage,inputs,status='FUTURE_HUMIDITY_CAPPED_PROVISIONAL',corrected_cell_days=count,maximum_q_reduction_kg_kg=maxdiff)


def aggregation(mr,manifest,prov):
    from netCDF4 import Dataset,date2num
    cov=read_json(OUT/'coverage.json'); require(cov['status']=='PROJECTION_GLACIER_EXPORT_COMPLETE' and cov['provenance']==prov and cov['inventory_sha256']==sha(OUT/'inventory.csv'),'Incomplete future coverage')
    inputs=dict(provenance=prov,coverage=sha(OUT/'coverage.json'))
    if fine.checkpoint(MAPS,inputs): return
    require(shutil.disk_usage(ROOT).free>=legacy.MIN_FREE,'Less than 8 GiB free')
    g=fine.grid()
    with np.load(ff.OUT/'initial_cover.npz',allow_pickle=False) as z: cells,base,prev,target,area=[z[k] for k in ('cells','original_cover','previous_cover','target_cover','area')]
    idx={tuple(c):i for i,c in enumerate(cells)}; y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']; ov=defaultdict(list)
    ir=read_json(inv.FINE/'report.json'); require(sha(inv.FINE/'report.json')==mr['inputs']['provenance']['inventory'] and sha(inv.FINE/'overlap.csv')==ir['outputs']['overlap.csv'],'Overlap inventory differs')
    for r in read_csv(inv.FINE/'overlap.csv'):
        if r['rgi_id'] in manifest: ov[r['rgi_id']].append((float(r['glacier_polygon_area_in_cell_m2']),idx[int(r['grid_row']),int(r['grid_col'])]))
    require(set(ov)==set(manifest),'Overlap membership differs'); flux=np.zeros((N,len(cells),2)); allocated=np.zeros((12,len(cells))); totals=np.zeros((12,4)); annual=[]; inventory={r['rgi_id']:r for r in read_csv(OUT/'inventory.csv')}
    for j,(gid,m) in enumerate(sorted(manifest.items()),1):
        inp,state=member_inputs(gid,mr,prov); r=cached(gid,inp); require(r and sha(CASES/gid/'report.json')==inventory[gid]['report_sha256'],'Future export differs'); f=float(m['overlap_fraction']); weights=ov[gid]; overlap=math.fsum(z for z,i in weights); require(0<f<=1 and all(z>0 for z,i in weights) and np.isclose(overlap/1e6,float(m['overlap_km2']),rtol=2e-6,atol=3e-5),'Invalid overlap')
        with np.load(CASES/gid/'series.npz',allow_pickle=False) as z: q,mo,a,v=[z[k] for k in ('daily','monthly','area','volume')]
        check_flux(q,mo,a,v,r['kind'],r['ice_density_kg_m3']); release=idx[int(m['release_row']),int(m['release_col'])]; flux[:,release]+=q[:,:2]*f
        if state is None:
            require(r['kind']=='fixed_finite_proxy','Missing finite fallback'); basin_area=np.full(12,overlap); totals[:,2]+=v*f
            for z,i in weights: allocated[:,i]+=z
        else:
            require(r['kind'] in ('dynamic','extinct_no_regrowth','dynamic_extinction_policy','domain_fixed_2020') and np.allclose([a[0],v[0]],[state['area_m2'],state['volume_m3']],rtol=1e-8,atol=.01),'Initial geometry differs'); basin_area=a*f; totals[:,3 if r['kind']=='domain_fixed_2020' else 1]+=v*f
            for z,i in weights: allocated[:,i]+=basin_area*z/overlap
        totals[:,0]+=basin_area
        annual.append(dict(rgi_id=gid,kind=r['kind'],area_2020_m2=float(basin_area[0]),area_2031_m2=float(basin_area[-1]),volume_2020_m3=float(v[0]*f),volume_2031_m3=float(v[-1]*f),melt_m3=float(q[:,0].sum()*f),rain_m3=float(q[:,1].sum()*f)))
        if j%500==0: print('Future aggregation:',j,'/',len(manifest),flush=True)
    require(np.allclose(allocated.sum(axis=1),totals[:,0],rtol=1e-11,atol=.05) and np.allclose(flux.sum(axis=(0,1)),[sum(r[k] for r in annual) for k in ('melt_m3','rain_m3')],rtol=1e-11,atol=.05),'Future aggregation closure differs')
    cover,invalid=b.fractions(allocated,area,base); require(np.allclose(cover[0],target,rtol=1e-8,atol=1e-10),'2020 initial area differs'); cover[0]=target
    atomic_json(OUT/'area_gate.json',dict(maximum_fraction=float(cover.max()),invalid=[dict(year=int(YEARS[j]),row=int(cells[i,0]),col=int(cells[i,1]),fraction=float(cover[j,i])) for j,i in invalid])); require(not len(invalid),'Future cell capacity/zero land gate failed; no clipping')
    with fine.staging(MAPS) as stage:
        for k,key in enumerate(('melt','rain')):
            name=coupling.NAMES[key]; var=coupling.VARIABLES[key]
            with Dataset(b.MAPS/name) as src,Dataset(stage/name,'w',format='NETCDF4') as dst:
                for coord in ('time','lat','lon'):
                    sv=src[coord]; dst.createDimension(coord,N if coord=='time' else len(sv)); dv=dst.createVariable(coord,'f8',(coord,)); dv.setncatts({a:sv.getncattr(a) for a in sv.ncattrs() if a!='_FillValue'}); dv[:]=date2num([dt.datetime.combine(day,dt.time()) for day in DAYS],sv.units,calendar=sv.calendar) if coord=='time' else sv[:]
                dv=dst.createVariable(var,'f4',('time','lat','lon'),zlib=True,complevel=3,chunksizes=(31,len(g['lat']),len(g['lon']))); dv.units='m3 day-1'
                for j in range(0,N,31):
                    frame=np.zeros((min(31,N-j),len(g['lat']),len(g['lon'])),'f4'); frame[:,y,x]=flux[j:j+31,:,k]; dv[j:j+31]=frame
            with Dataset(stage/name) as ds:
                require(legacy.dates(ds['time'])==DAYS,'Encoded dates differ')
                for j in range(0,N,31): require(np.array_equal(fine.numeric(ds[var][j:j+31])[:,y,x],flux[j:j+31,:,k].astype('f4')),'Encoded glacier flux differs')
        np.savez_compressed(stage/'area.npz',cells=cells,base=base,previous=prev,cover=cover,area=area)
        write_csv(stage/'glaciers.csv',annual); write_csv(stage/'annual_geometry.csv',[dict(year=int(y),basin_area_m2=float(a),transient_ice_volume_m3=float(v),fixed_inventory_proxy_volume_m3=float(f),fixed_2020_stock_equivalent_volume_m3=float(s)) for y,(a,v,f,s) in zip(YEARS,totals)])
        fine.finish(stage,inputs,status='FUTURE_GLACIER_MAPS_COMPLETE_PROVISIONAL',flux_m3=flux.sum(axis=(0,1)).tolist(),limitations=['Static overlap/release locations. Fixed fallback stocks (L3 inventory proxies and verified 2020 domain fallbacks) reported separately from dynamic volumes. Extinct glaciers do not regrow.'])


def schedule_for(previous,cover):
    require(cover.shape[0]==12,'Future area years differ'); schedule={}; p=previous
    for y,target in zip(YEARS[:-1],cover[:-1]):
        if not np.array_equal(p,target): schedule[f'{y}-01-01']=target.tolist()
        p=target
    require(np.array_equal(np.asarray(schedule.get('2020-01-01',previous)),cover[0]),'Initial area transition differs')
    return schedule


def flux_arrays(cells):
    from netCDF4 import Dataset
    g=fine.grid(); y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']; result={}
    for k in ('melt','rain'):
        with Dataset(MAPS/coupling.NAMES[k]) as ds:
            require(legacy.dates(ds['time'])==DAYS and np.array_equal(ds['lat'][:],g['lat']) and np.array_equal(ds['lon'][:],g['lon']),'Future glacier map grid differs')
            result[k]=np.concatenate([fine.numeric(ds[coupling.VARIABLES[k]][i:i+31])[:,y,x] for i in range(0,N,31)])
    return result


def runtime():
    """Restore verified hydrology before the first conservative annual remap."""
    sys.path.insert(0,str(ROOT/'cwatm/source'))
    from cwatm.cwatm_initial import CWATModel_ini
    from cwatm.cwatm_dynamic import CWATModel_dyn
    from cwatm.management_modules.data_handling import dateVar
    folder=Path(sys.argv[1]).resolve().parent; plan=read_json(folder/'plan.json'); rr=read_json(restart.OUT/'report.json'); replay=restart.OUT/'replay'; boundary=replay/'state_2019-12-31.npz'; historical=read_json(replay/'plan.json')
    require(rr['status']=='NATIVE_RESTART_REGRESSION_PASSED' and sha(boundary)==rr['terminal_boundary_sha256'] and sha(replay/'plan.json')==read_json(replay/'run_receipt.json')['outputs']['plan.json'],'Unverified 2020 boundary')
    orig_init=CWATModel_ini.__init__; orig_step=CWATModel_dyn.dynamic; orig_maps=b.map_arrays; orig_start=ref.START
    expected=flux_arrays(np.array(plan['cells'])); b.map_arrays=lambda folder,cells: expected; ref.START=ff.START
    def initialized(model,*args,**kwargs):
        orig_init(model,*args,**kwargs); result=restart.restore_boundary(model.var,boundary,historical['cover'],plan['cover']); atomic_json(folder/'boundary_correction.json',dict(**result,snapshot_sha256=sha(boundary)))
        restart.snapshot(model.var,folder,ff.START-dt.timedelta(days=1))
    def step(model,*args,**kwargs):
        orig_step(model,*args,**kwargs); z=dateVar['currDate']; day=dt.date(z.year,z.month,z.day)
        if day==ff.END: restart.snapshot(model.var,folder,day)
    CWATModel_ini.__init__=initialized; CWATModel_dyn.dynamic=step
    try: b.runtime()
    finally: CWATModel_ini.__init__=orig_init; CWATModel_dyn.dynamic=orig_step; b.map_arrays=orig_maps; ref.START=orig_start


def projection_settings(fr):
    text=(b.RUN/'settings.ini').read_text().replace(str(b.RUN),str(RUN)); require(str(RUN) in text,'Missing output path')
    for name,(_,v,annual) in ref.replay_sources().items():
        if annual or v not in fr['files']: continue
        old=str(prod.REPLAY/name); new=str((HUMID if v=='huss' else ff.FINE)/fr['files'][v]); require(old in text,'Missing historical climate path '+v); text=text.replace(old,new)
    for k in ('melt','rain'):
        name=coupling.NAMES[k]; old=str(b.MAPS/name); require(old in text,'Missing historical glacier path'); text=text.replace(old,str(MAPS/name))
    replay=restart.OUT/'replay'; changes=dict(StepStart='01/01/2020',SpinUp='01/01/2020',StepEnd='31/12/2030',load_initial='True',initLoad=replay/'initial_20191231.nc',save_initial='True',StepInit='31/12/2030',initSave=RUN/'initial')
    for k,v in changes.items(): text=hydro.replace_setting(text,k,v)
    # The original static glacier cover and fixed ordinary landcover year are
    # intentionally retained for native parameter initialization.
    require(str(prod.REPLAY/coupling.NAMES['cover']) in text,'Original normalization map not retained')
    return text


def coupled():
    from netCDF4 import Dataset
    mr,hand,manifest,prov=references(); fr=read_json(ff.FINE/'report.json'); humidity(fr); aggregation(mr,manifest,prov)
    maps=read_json(MAPS/'report.json'); prod.authenticate_inputs(MAPS,maps['outputs']); hr=read_json(HUMID/'report.json'); prod.authenticate_inputs(HUMID,hr['outputs'])
    # Verify the pinned CWatM revision, spatial assets and original reference.
    tr.local_audit(); from .setup_inputs import verify_static5
    verify_static5(fine.STATIC,read_json(ROOT/'config/spatial_5min_manifest.json'))
    with np.load(MAPS/'area.npz',allow_pickle=False) as z: cells,base,prev,cover,area=[z[k] for k in ('cells','base','previous','cover','area')]
    expected=flux_arrays(cells); schedule=schedule_for(prev,cover); plan=dict(cover=prev.tolist(),cells=cells.tolist(),area=area.tolist(),end=str(ff.END),schedule=schedule,release_index=0,release_base={k:a[:,0].tolist() for k,a in expected.items()},flux_delta={})
    settings=projection_settings(fr); inputs=dict(provenance=prov,maps=sha(MAPS/'report.json'),humidity=sha(HUMID/'report.json'))
    if (RUN/'run_receipt.json').exists():
        r=read_json(RUN/'run_receipt.json'); require(r['inputs']==inputs and (RUN/'settings.ini').read_text()==settings and read_json(RUN/'plan.json')==plan,'Cached future CWatM differs'); prod.authenticate_inputs(RUN,r['outputs'])
    else:
        if RUN.exists():
            failed=RUN.with_name('cwatm.failed.'+dt.datetime.now().strftime('%Y%m%dT%H%M%S%f')); RUN.rename(failed)
        RUN.mkdir(); atomic_json(RUN/'plan.json',plan); (RUN/'settings.ini').write_text(settings)
        cmd=b.basin_command(RUN); cmd[-2]=cmd[-2].replace('karakoram.transient_basin','karakoram.future_projection'); print('Running future CWatM:',RUN/'run.log',flush=True)
        with (RUN/'run.log').open('w') as log: rc=subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode
        require(rc==0,'Future CWatM execution failed; inspect run.log')
        names=['settings.ini','plan.json','budget_daily.csv','transitions.csv','discharge_daily.csv','boundary_correction.json','state_2019-12-31.npz','state_2030-12-31.npz','initial_20301231.nc']; atomic_json(RUN/'run_receipt.json',dict(inputs=inputs,outputs={n:sha(RUN/n) for n in names}))
    checks=restart.compare_states(restart.OUT/'replay'/'state_2019-12-31.npz',RUN/'state_2019-12-31.npz'); write_csv(OUT/'boundary_regression.csv',checks); require(all(x['passed'] for x in checks),'2020 restored boundary differs')
    rows=d.validate_rows(read_csv(RUN/'budget_daily.csv'),DAYS,float(area.sum())); transitions=read_csv(RUN/'transitions.csv'); wanted=set(); p=prev
    for day,target in schedule.items():
        target=np.array(target); wanted.update((day,int(i)) for i in np.flatnonzero(target!=p)); p=target
    require(len(transitions)==len(wanted) and {(r['date'],int(r['index'])) for r in transitions}==wanted and all(abs(float(r['residual_m3']))<=.01 and float(r['soil_residual_deficit_m3'])>=0 and float(r['groundwater_exchange_m3'])>=0 for r in transitions),'Annual storage transition gate failed')
    g=fine.grid(); yy=cells[:,0]-g['r0']; xx=cells[:,1]-g['c0']; land=area*(1-prev)
    with Dataset(ff.FINE/fr['files']['pr']) as ds:
        require(legacy.dates(ds['time'])==DAYS,'Future precipitation dates differ')
        for j in range(0,N,31):
            for k,z in enumerate(fine.numeric(ds['pr'][j:j+31])[:,yy,xx]):
                i=j+k; row=rows[i]; day=str(DAYS[i]); land=area*(1-np.array(schedule[day])) if day in schedule else land
                require(np.isclose(row['non_glacier_area_m2'],land.sum(),rtol=1e-7,atol=.05) and np.isclose(row['precipitation'],np.dot(z,land)*float(prod.PARAMS['precipitation_coversion']),rtol=2e-6,atol=.05),'Future precipitation/land area differs')
                require(np.allclose([row['glacier_melt'],row['glacier_rain']],[expected[k][i].sum() for k in ('melt','rain')],rtol=1e-10,atol=.01),'Future runtime glacier volume differs')
    q=hydro.read_discharge(RUN/'discharge_daily.csv',DAYS); require(np.allclose(q,[r['outlet_end_m3s'] for r in rows],rtol=1e-5,atol=.05),'Future discharge output differs')
    balance=snow.balance_checks(rows); annual=[]
    for y in range(2020,2031):
        rs=[r for r in rows if r['date'].startswith(str(y))]; summary=d.aggregate(rs,str(y)); end=max(rs,key=lambda r:r['outlet_end_m3s']); mean=max(rs,key=lambda r:r['outlet_m3']); annual.append(dict(year=y,mean_discharge_m3s=summary['outlet_mean_m3s'],peak_end_m3s=end['outlet_end_m3s'],peak_end_date=end['date'],peak_daily_mean_m3s=mean['outlet_m3']/d.SEC,peak_daily_mean_date=mean['date'],precipitation_m3=summary['precipitation'],glacier_melt_m3=summary['glacier_melt'],glacier_rain_m3=summary['glacier_rain'],snow_storage_end_m3=summary['snow_storage_end_m3'],catchment_residual_pct=summary['catchment_residual_pct_input']))
    write_csv(OUT/'annual_hydrology.csv',annual); write_csv(OUT/'daily_discharge.csv',[dict(date=r['date'],end_of_day_m3s=r['outlet_end_m3s'],daily_mean_m3s=r['outlet_m3']/d.SEC) for r in rows])
    atomic_json(OUT/'report.json',dict(status='BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL',inputs=inputs,days=N,glaciers=len(manifest),balance=balance,transition_cells=len(transitions),max_transition_residual_m3=max([abs(float(r['residual_m3'])) for r in transitions] or [0.]),outputs={n:sha(OUT/n) for n in ('annual_hydrology.csv','daily_discharge.csv','boundary_regression.csv')},run_receipt=sha(RUN/'run_receipt.json'),limitations=['One free-running GCM/SSP, not a forecast or validated flood-frequency projection.','Precipitation holdout bias and spatial dependence remain uncertain.','Daily inferred humidity capped at saturation; not hourly validation.','Static release and overlap weights, no regrowth, four finite inventory proxies, up to eleven 2020 fixed-domain fallbacks and up to 42 irreversible annual extinction recoveries; ten prior omissions.','Persistent snow accumulation and geometry sensitivity unresolved.']))
    terrain.archive(OUT,'5min_future_projection_review.zip',[(OUT/n,n) for n in ('report.json','coverage.json','area_gate.json','annual_hydrology.csv','daily_discharge.csv','boundary_regression.csv')]+[(MAPS/n,'forcing/'+n) for n in ('report.json','glaciers.csv','annual_geometry.csv')]+[(HUMID/'report.json','humidity/report.json')]+[(RUN/n,'cwatm/'+n) for n in ('run_receipt.json','budget_daily.csv','transitions.csv','boundary_correction.json')]); print('BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL',flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--jobs',default='auto'); p.add_argument('--worker'); p.add_argument('--couple',action='store_true'); args=p.parse_args()
    for path in (OUT,CASES,GROUPS,WORK): path.mkdir(parents=True,exist_ok=True)
    if args.worker: worker(args.worker); return
    lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        (OUT/'failure.json').unlink(missing_ok=True)
        try:
            if args.couple: coupled()
            else: export(args.jobs)
        except Exception as exc:
            atomic_json(OUT/'failure.json',dict(status='FUTURE_PROJECTION_BLOCKED',stage='couple' if args.couple else 'export',error=str(exc),error_class=type(exc).__name__))
            files=[(OUT/n,n) for n in ('failure.json','coverage.json','area_gate.json','boundary_regression.csv') if (OUT/n).is_file()]+[(RUN/n,'cwatm/'+n) for n in ('run.log','boundary_correction.json','run_receipt.json') if (RUN/n).is_file()]
            terrain.archive(OUT,'5min_future_projection_blocked.zip',files); raise

if __name__=='__main__': main()
