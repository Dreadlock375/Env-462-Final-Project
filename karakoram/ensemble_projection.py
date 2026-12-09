"""Checkpointed long-horizon OGGM -> CWatM production (one ensemble member).

The verified v0.3.0 sources, checkpoints and forcing remain read-only. Each
block starts from the preceding physical state, not a new spin-up. The only
fallbacks are explicit no-regrowth and bounded finite-stock approximations.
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
import numpy as np
from .common import ROOT, CONFIG, require, sha, read_json, read_csv, write_csv, atomic_json
from . import ensemble_forcing as ef, ensemble_acquisition as acq
from . import future_projection as fp, future_glacier_pilot as pilot, future_terminal as term
from . import future_restart as restart, future_forcing as ff, transient_basin as b, transient as tr
from . import fine_historical as fine, fine_glaciers as inv, glaciers as legacy
from . import production as prod, parallel, terrain, coupling, refinement as ref, hydrology as hydro, diagnostics as d, snow

PREFIX=('GFDL-ESM4','ssp370')
SUFFIX='_ensemble_block'; INIT='_ensemble_initial'
MAX_DOMAIN_SHARE=.005  # explicit provisional stop gate; not a scientific tolerance
# Only the verified, unaffected 2031-2040 exports from the initial run may
# retain the original implementation identity. Never rewrite their receipts.
PRE_HASSANABAD_FIX='caa738600e6f3ac99a4b256bd3742e2063729274041b517e0e44aed195e2be4c'

# The exact pre-ledger-fix controller and reviewed checkpoints. Reuse only
# the specified member/period; never rewrite original receipts.
PRE_TRANSITION_FIX='eca3228f31ade907d50676fcf37a67fab5a97ccb0a57549164219512447abf29'
# Known predecessor; the new validation rule changes no accepted trajectory.
PRE_AREA_FIX='7771310658fa1b0b736dc8fedf03864f8f18bdbbd141156cdc7624219fdcb7cd'
# Exact controller used for the interrupted final SSP126 block.
PRE_BIN_FIX='d8a542d19fa45384d84b5b1ee657c64506953cf2cfe4f122b0e65d804b9171e9'
RECOVERY_BLOCK=(2071,2080)
REVIEWED_BLOCKS={(2031, 2040): '3706e96574c71c3fb02f0660e168f004101ee1981e7ad91c96952c88e4191fe3', (2041, 2050): 'e153b9bd1fd28e614dd41d2cac4568edd233021cbf21706110a8bf74eaab0f54', (2051, 2060): '6b7e911599ff4ac606dfbe93d2e32ca6cbaccc43fe95d1ddffecf12018911d01', (2061, 2070): '452c7733cf9cd4c766ef9edb7d34e8f1f0a3d893cb5827f5313dff70da7dd5b9'}
RECOVERY_HASHES={'coverage.json': '2f4d67e695bc53c1fba78633c88fa6c35d5c0234bc32c876bca60e6da59e7cdf', 'inventory.csv': '946dcf42618d76910db1a9cdd2277e949e7af4002d9b94331a19a4971e68d9b0', 'area_gate.json': '073e89a65dafff1231d08f76328c8c115d656657ce0f5c46313bf74893b33af4', 'cwatm/run.log': '67e7f04b89fde4ea16c6b96ce00b4d76ec56d57847366fbb1c931db94145341e', 'cwatm/boundary_correction.json': 'd40448f172573e439205a47f2b25edff3d0d5831c5d92a4c92c4d717414ff14f'}


def label(block): return f'{block[0]}_{block[1]}'
def ys(block): return np.arange(block[0],block[1]+2)
def month_slices(block):
    start=dt.date(block[0],1,1)
    return [slice((dt.date(y,m,1)-start).days,(dt.date(y+(m==12),m%12+1,1)-start).days) for y in range(block[0],block[1]+1) for m in range(1,13)]


def series_gate(q,mo,a,v,block,rho,allow_regrowth=False):
    n=block[1]-block[0]+1; dd=ef.dates(*block)
    require(q.shape==(len(dd),3) and mo.shape==(n,12,3) and a.shape==v.shape==(n+1,), 'Block flux/geometry shape differs')
    require(np.isfinite(rho) and rho>0 and all(np.isfinite(z).all() and (z>=0).all() for z in (q,mo,a,v)), 'Invalid block flux/geometry')
    require(np.all((a>0)==(v>0)), 'Area and stock extinction disagree')
    for sl,row in zip(month_slices(block),mo.reshape(-1,3)):
        require(np.allclose(q[sl].sum(axis=0),row,rtol=1e-11,atol=1e-6),'Daily/monthly flux closure differs')
    dead=np.flatnonzero(a==0)
    if len(dead) and not allow_regrowth:
        i=int(dead[0]); require((a[i:]==0).all() and (v[i:]==0).all() and (mo[i:]==0).all(),'Runoff/regrowth after annual extinction')
    return float(max(abs(tr.mass_gate(mo[i,:,2].sum()*1000,mo[i,:,0].sum()*1000,v[i],v[i+1],rho,(v[i+1]-v[i])*rho)) for i in range(n)))


def truncate_extinction(q,mo,a,v,block,rho):
    """Apply the existing irreversible zero-ice annual boundary rule to any ID."""
    series_gate(q,mo,a,v,block,rho,True)
    dead=np.flatnonzero(a==0)
    if not len(dead): return q,mo,a,v,{}
    i=int(dead[0]); require(v[i]==0,'Nonzero stock at extinction')
    offset=(dt.date(block[0]+i,1,1)-dt.date(block[0],1,1)).days
    if not (np.any(q[offset:]) or np.any(a[i:]) or np.any(v[i:])):
        return q,mo,a,v,{}
    extra=dict(extinction_year=block[0]+i,excluded_raw_flux_m3=q[offset:].sum(axis=0).tolist(),raw_terminal_area_m2=float(a[-1]),raw_terminal_volume_m3=float(v[-1]))
    q=q.copy(); mo=mo.copy(); a=a.copy(); v=v.copy()
    q[offset:]=0; mo[i:]=0; a[i:]=0; v[i:]=0
    series_gate(q,mo,a,v,block,rho)
    return q,mo,a,v,extra


def finite_stock(raw,area,volume,rho,block):
    """Water-equivalent snow+ice proxy. Limit potential melt by available stock.

    Coverage remains fixed within each calendar year. Once annual stock is
    zero, that glacier is permanently removed and future climate goes to CWatM.
    No stock is discarded at the handoff. Unmet potential melt is diagnostic.
    """
    dd=ef.dates(*block); n=block[1]-block[0]+1
    require(raw.shape==(len(dd),3) and np.isfinite(raw).all() and (raw>=0).all(),'Invalid potential fixed flux')
    require(np.isfinite([area,volume,rho]).all() and area>=0 and volume>=0 and rho>0 and (area>0)==(volume>0),'Invalid fixed initial stock')
    q=np.zeros_like(raw,dtype=float); a=np.zeros(n+1); v=np.zeros(n+1); a[0]=area; v[0]=volume
    stock=volume*rho/1000; unmet=0.; minimum=stock; extinct=None
    for i,day in enumerate(dd):
        j=day.year-block[0]
        if a[j]>0:
            melt,rain,solid=map(float,raw[i]); available=stock+solid
            actual=min(melt,available); stock=available-actual
            q[i]=actual,rain,solid; unmet+=melt-actual; minimum=min(minimum,stock)
        if (day.month,day.day)==(12,31):
            v[j+1]=stock*1000/rho; a[j+1]=area if stock>0 else 0.
            if stock==0 and extinct is None: extinct=day.year+1
    mo=np.array([q[sl].sum(axis=0) for sl in month_slices(block)]).reshape(n,12,3)
    series_gate(q,mo,a,v,block,rho)
    return q,mo,a,v,dict(unmet_potential_melt_m3=unmet,min_water_equivalent_stock_m3=minimum,extinction_year=extinct)


def schedule_for(previous,cover,block):
    require(cover.shape==(len(ys(block)),len(previous)), 'Block cover shape differs')
    schedule={}; p=previous
    for y,target in zip(ys(block)[:-1],cover[:-1]):
        if not np.array_equal(p,target): schedule[f'{y}-01-01']=target.tolist()
        p=target
    return schedule


def authenticate_report(folder, expected=None):
    path=folder/'report.json'; require(expected is None or sha(path)==expected,'Report fingerprint differs: '+str(path))
    r=read_json(path); prod.authenticate_inputs(folder,r['outputs']); return r


def forcing(model,scenario):
    base,out=ef.paths(model,scenario); path=out/'forcing_report.json'
    if not path.exists():
        out.mkdir(parents=True,exist_ok=True)
        with (out/'.forcing.lock').open('a') as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB); ef.run(model,scenario,'all')
    r=read_json(path); require(r['status']=='ENSEMBLE_MEMBER_FORCING_COMPLETE_PROVISIONAL' and r['days']==29585 and [tuple(x['period']) for x in r['blocks']]==ef.BLOCKS,'Forcing incomplete')
    ip=r['inputs']; require(ip['model']==model and ip['scenario']==scenario and ip['implementation']==sha(Path(ef.__file__)) and ip['acquisition']==sha(acq.OUT/'report.json') and ip['routing']==sha(fine.ROUTING/'report.json'),'Forcing provenance differs')
    for rec in r['blocks']:
        key=label(rec['period'])
        for kind in ('native','fine'):
            folder=base/key/kind; require(ROOT/rec[kind+'_report']==folder/'report.json','Forcing path differs')
            x=authenticate_report(folder,rec[kind+'_sha256']); require(x['period']==rec['period'] and x['days']==rec['days'] and x['inputs']['implementation']==ip['implementation'] and x['model']==model and x['scenario']==scenario,'Forcing block identity differs')
        require(read_json(base/key/'fine/report.json')['inputs']['native']==rec['native_sha256'],'Fine/native provenance differs')
    return r,sha(path)


def member_paths(model,scenario,block):
    base,out=ef.paths(model,scenario); return base/label(block),out/'projection'/label(block)


def prior_paths(previous):
    kind=previous['kind']
    if kind=='historical': return restart.OUT/'replay',None,term.STATES
    if kind=='pilot': return fp.RUN,fp.MAPS,fp.CASES
    require(kind=='block','Unknown predecessor'); p=ROOT/previous['folder']; return p/'cwatm',p/'maps',p/'individual'


def predecessor_hydro(previous,block):
    run,maps,_=prior_paths(previous); rp=run/'run_receipt.json'; require(sha(rp)==previous['run_receipt'],'Prior CWatM receipt differs'); r=read_json(rp); prod.authenticate_inputs(run,r['outputs'])
    year=block[0]-1; native=run/f'initial_{year}1231.nc'; boundary=run/f'state_{year}-12-31.npz'
    require(native.name in r['outputs'] and boundary.name in r['outputs'],'Missing authenticated restart state')
    with np.load(ff.OUT/'initial_cover.npz',allow_pickle=False) as z:
        cells,base,initial,first,area=[z[k] for k in ('cells','original_cover','previous_cover','target_cover','area')]
    if maps is None: prev,target=initial,first
    else:
        authenticate_report(maps,previous['maps']);
        with np.load(maps/'area.npz',allow_pickle=False) as z:
            require(np.array_equal(z['cells'],cells) and np.array_equal(z['base'],base) and np.array_equal(z['area'],area),'Predecessor grid differs'); prev,target=z['cover'][-2:].copy()
    with np.load(boundary,allow_pickle=False) as z: require(np.array_equal(z['fracGlacierCover'],prev),'Terminal CWatM cover differs from last simulated glacier year')
    return dict(native=str(native.relative_to(ROOT)),native_sha256=r['outputs'][native.name],boundary=str(boundary.relative_to(ROOT)),boundary_sha256=r['outputs'][boundary.name]),cells,base,prev,target,area


def previous_inventory(previous):
    if previous['kind']=='historical': return None
    folder=fp.OUT if previous['kind']=='pilot' else ROOT/previous['folder']; path=folder/'inventory.csv'
    require(sha(path)==previous['inventory'],'Predecessor glacier inventory differs')
    rows=read_csv(path); result={r['rgi_id']:r['report_sha256'] for r in rows}; require(len(result)==len(rows) and all(result.values()),'Incomplete predecessor inventory'); return result


def legacy_glacier_inputs(inputs):
    return (inputs.get('implementation')==PRE_HASSANABAD_FIX
            and (inputs.get('model'),inputs.get('scenario'))==PREFIX
            and inputs.get('period')==[2031,2040]
            and isinstance(inputs.get('gid'),str) and inputs['gid']!=tr.GID)


def pre_transition_glacier_inputs(ip):
    return (ip.get('implementation')==PRE_TRANSITION_FIX
            and (ip.get('model'),ip.get('scenario'))==PREFIX
            and tuple(ip.get('period',())) in (*REVIEWED_BLOCKS,RECOVERY_BLOCK))


def pre_area_glacier_inputs(ip):
    # Only members actually run under the preceding controller are eligible.
    return (ip.get('implementation')==PRE_AREA_FIX
            and ip.get('model')=='GFDL-ESM4'
            and ip.get('scenario') in ('ssp126','ssp370')
            and tuple(ip.get('period',())) in ef.BLOCKS)


def pre_bin_glacier_inputs(ip):
    return (ip.get('implementation')==PRE_BIN_FIX
            and (ip.get('model'),ip.get('scenario'))==('GFDL-ESM4','ssp126')
            and tuple(ip.get('period',()))==(2091,2100))


def reconstructed_area_gate(expected, actual, year, context, notes, *, scalar=False):
    """Compare reconstructed area only; never modify geometry or fluxes.

    Retain each caller's original tolerance convention. Any new exception
    must satisfy both the existing hydro-area exception bounds, with positive
    areas on both sides. Log the actual measured values, including on failure.
    """
    a,b=float(expected),float(actual)
    require(np.isfinite([a,b]).all() and a>=0 and b>=0 and (a==0)==(b==0),
            f'{context}: invalid area or extinction mismatch year={year} expected={a!r} actual={b!r}')
    original=(math.isclose(b,a,rel_tol=1e-8,abs_tol=.01) if scalar
              else np.isclose(b,a,rtol=1e-8,atol=.01))
    if original: return
    delta=abs(a-b)
    detail=dict(context=context,year=int(year),geometry_area_m2=a,reconstructed_area_m2=b,
                abs_difference_m2=delta,relative_difference=delta/min(a,b))
    require(delta<=.05 and delta<=1e-6*min(a,b),f'{context}: {detail}')
    notes.append(detail)


def hydro_area_gate(area, hydro_area, years):
    """Keep the original gate; admit only bounded positive-area discrepancies.

    No geometry or flux is altered. Preserve the original check for every
    ordinary year and explicitly report each newly accepted discrepancy.
    """
    a,h=np.asarray(area,float),np.asarray(hydro_area,float)
    require(a.shape==h.shape==(len(years),) and np.isfinite(a).all()
            and np.isfinite(h).all() and (a>=0).all() and (h>=0).all(),
            'Invalid annual hydrology area')
    require(np.array_equal(a==0,h==0),'Annual hydrology area extinction differs')
    delta=np.abs(a-h)
    original=np.isclose(a,h,rtol=1e-8,atol=.01)
    tiny=(a>0)&(h>0)&(delta<=.05)&(delta<=1e-6*np.minimum(a,h))
    bad=np.flatnonzero(~(original|tiny))
    require(not len(bad),'Annual hydrology area differs: '+str([
        (int(years[i]),float(a[i]),float(h[i]),float(delta[i])) for i in bad]))
    return [dict(year=int(years[i]),geometry_area_m2=float(a[i]),hydrology_area_m2=float(h[i]),
                 abs_difference_m2=float(delta[i]),relative_difference=float(delta[i]/a[i]))
            for i in np.flatnonzero(~original)]


def historical_source_hashes(gid,old,provenance):
    """Hassanabad's reused historical export stores a receipt link, not hashes."""
    if gid!=tr.GID:
        return old['source_sha256']
    path=tr.OUT/'report.json'
    require(old['source']=='authenticated Hassanabad pilot'
            and old['source_report']==provenance['glacier_pilot']==sha(path),
            'Historical Hassanabad source receipt differs')
    hist=read_json(path)
    require(hist['rgi_id']==gid and hist['status']=='TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED'
            and hist['source_archive_level']==4,'Invalid historical Hassanabad pilot')
    hashes=hist['source_sha256']
    require(set(hashes)=={'mb_calib.json','climate_historical.nc','model_flowlines.pkl','model_geometry_spinup_historical.nc','model_diagnostics_spinup_historical.nc'},'Incomplete Hassanabad source hashes')
    return hashes


def previous_glacier(gid,mr,prov,previous,inventory):
    """Return prior area/volume, calibrated geometry, and immutable origin of any fixed proxy."""
    kind=previous['kind']; _,_,cases=prior_paths(previous); folder=cases/gid
    if kind=='historical':
        if gid in b.FIXED_FALLBACK_IDS:
            return dict(kind='inventory',source=mr['inputs']['fixed_fallback'][gid]['report'],area=None,volume=None,origin=None)
        r=term.existing(gid,mr); require(r,'Missing 2020 geometry '+gid)
        return dict(kind='dynamic',source=sha(folder/'report.json'),area=r['area_m2'],volume=r['volume_m3'],geom=str((folder/'model_geometry.nc').relative_to(ROOT)),geom_sha=r['outputs']['model_geometry.nc'],origin=None,dynamics=r['dynamics'],calibration=r['calibration'])
    digest=inventory[gid]
    if kind=='pilot':
        inputs,state=fp.member_inputs(gid,mr,prov); r=fp.cached(gid,inputs); require(r and sha(folder/'report.json')==digest,'Pilot checkpoint differs: '+gid)
        with np.load(folder/'series.npz',allow_pickle=False) as z: a,v=float(z['area'][-1]),float(z['volume'][-1]); initial_area=float(z['area'][0])
        k=r['kind']; origin=None; geom=None; geom_sha=None
        if k=='fixed_finite_proxy': k='inventory'
        elif k=='domain_fixed_2020':
            k='domain'; origin=dict(path=str((term.STATES/gid/'model_geometry.nc').relative_to(ROOT)),sha256=state['outputs']['model_geometry.nc'],year=2020,area=initial_area)
        else:
            k='dynamic'
            if a>0: geom=str((folder/'model_geometry.nc').relative_to(ROOT)); geom_sha=r['outputs']['model_geometry.nc']
        return dict(kind=k,source=digest,area=a,volume=v,geom=geom,geom_sha=geom_sha,origin=origin,dynamics=state['dynamics'] if state else None,calibration=state['calibration'] if state else None,rho=r['ice_density_kg_m3'])
    r=authenticate_report(folder,digest); ip=r['inputs']; require(r['status']=='ENSEMBLE_GLACIER_BLOCK_COMPLETE' and r['rgi_id']==gid==ip['gid'] and ip['period']==previous['period'] and (ip['implementation']==sha(Path(__file__)) or legacy_glacier_inputs(ip) or pre_transition_glacier_inputs(ip) or pre_area_glacier_inputs(ip) or pre_bin_glacier_inputs(ip)),'Prior glacier receipt differs')
    with np.load(folder/'series.npz',allow_pickle=False) as z: a,v=float(z['area'][-1]),float(z['volume'][-1])
    require(a==r['end_area_m2'] and v==r['end_volume_m3'],'Prior terminal series differs')
    return dict(kind=r['kind'],source=digest,area=a,volume=v,geom=str((folder/'model_geometry.nc').relative_to(ROOT)) if 'model_geometry.nc' in r['outputs'] else None,geom_sha=r['outputs'].get('model_geometry.nc'),origin=r['origin'],dynamics=r['dynamics'],calibration=r['calibration'],rho=r['ice_density_kg_m3'])


def block_inputs(plan,gid,state): return dict(implementation=plan['implementation'],forcing=plan['native_sha256'],historical_maps=plan['historical_maps'],model=plan['model'],scenario=plan['scenario'],period=plan['period'],gid=gid,predecessor=state['source'])


def cached(folder,inputs):
    if not folder.exists(): return None
    r=authenticate_report(folder); ip=r['inputs']; compatible=ip==inputs or (legacy_glacier_inputs(ip) and ip==dict(inputs,implementation=PRE_HASSANABAD_FIX)) or (pre_area_glacier_inputs(ip) and ip==dict(inputs,implementation=PRE_AREA_FIX)) or (pre_bin_glacier_inputs(ip) and ip==dict(inputs,implementation=PRE_BIN_FIX)); require(r['status']=='ENSEMBLE_GLACIER_BLOCK_COMPLETE' and compatible,'Glacier checkpoint differs: '+str(folder)); return r


def climate_rows(gd,source,fields,block,model,scenario):
    from netCDF4 import Dataset
    lat,lon,t,p=fields
    with Dataset(source/'climate_historical.nc') as ds:
        require(ds.climate_source.strip().upper()=='ERA5','Original climate not ERA5'); h=float(ds.ref_hgt); x=float(ds.ref_pix_lon)%360; y=float(ds.ref_pix_lat)
    i,j=legacy.exact_index(lat,y),legacy.exact_index(lon,x); dd=ef.dates(*block)
    ts=t[:,i,j].astype(float)-273.15; pr=p[:,i,j].astype(float)*86400
    require(len(ts)==len(dd) and np.isfinite(ts).all() and np.isfinite(pr).all() and (pr>=0).all(),'Invalid glacier climate')
    rows=defaultdict(list)
    for day,a,z in zip(dd,ts,pr): rows[day.year,day.month].append((day,float(a),float(z)))
    times,tt,pp=pilot.monthly_values(rows); text=f'{model} {scenario} ISIMIP3b adjusted to ERA5 (provisional block)'
    gd.write_monthly_climate_file(times,pp,tt,h,x,y,source=text,filesuffix=SUFFIX,calendar='proleptic_gregorian')
    with Dataset(gd.get_filepath('climate_historical',filesuffix=SUFFIX)) as ds:
        require(legacy.dates(ds['time'])==[z.date() for z in times] and ds.climate_source==text and ds.ref_hgt==h and ds.ref_pix_lon==x and ds.ref_pix_lat==y,'Monthly climate metadata differs')
        require(np.allclose(fine.numeric(ds['temp'][:]),tt,rtol=1e-7,atol=1e-5) and np.allclose(fine.numeric(ds['prcp'][:]),pp,rtol=1e-7,atol=1e-5),'Monthly climate encoding differs')
    return rows


def load_fields(path,block):
    from netCDF4 import Dataset
    with Dataset(path) as ds:
        require(legacy.dates(ds['time'])==ef.dates(*block) and ds['tas'].units=='K' and ds['pr'].units=='kg m-2 s-1','Native forcing dates/units differ')
        return tuple(fine.numeric(ds[k][:]) for k in ('lat','lon','tas','pr'))


def geometry_bins(path,digest,year,area,notes=None):
    from oggm.core.flowline import FileModel
    require(sha(path)==digest,'Geometry source differs'); fm=FileModel(str(path)); require(year in fm.years,'Missing glacier geometry year'); fm.run_until(year)
    h=np.concatenate([np.asarray(f.surface_h,float) for f in fm.fls]); ar=np.concatenate([np.asarray(f.bin_area_m2,float) for f in fm.fls])
    require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all(),'Invalid reconstructed geometry bins')
    reconstructed_area_gate(area,ar.sum(),year,'Geometry bin area differs',notes if notes is not None else [])
    return h,ar,float(sum(f.volume_m3 for f in fm.fls))


def dynamic(gd,rows,state,block,rho,tasks,utils):
    import xarray as xr
    from oggm.core.flowline import FileModel
    from oggm.core.massbalance import MonthlyTIModel
    first,last=block; source=ROOT/state['geom']; init=Path(gd.get_filepath('model_geometry',filesuffix=INIT))
    bin_notes=[]
    _,_,v0=geometry_bins(source,state['geom_sha'],first,state['area'],bin_notes); require(np.isclose(v0,state['volume'],rtol=1e-8,atol=.01),'Initial volume differs')
    shutil.copy2(source,init); dynamics=state['dynamics']; require(set(dynamics)=={'glen_a','fs'} and dynamics['glen_a']>0 and dynamics['fs']>=0 and not gd.is_tidewater and not gd.is_lake_terminating,'Unsupported dynamics')
    tasks.run_with_hydro(gd,run_task=tasks.run_from_climate_data,ys=first,ye=last+1,output_filesuffix=SUFFIX,climate_input_filesuffix=SUFFIX,init_model_filesuffix=INIT,init_model_yr=first,store_monthly_hydro=True,store_model_geometry=True,store_monthly_step=False,**dynamics)
    diag=Path(gd.get_filepath('model_diagnostics',filesuffix=SUFFIX)); geom=Path(gd.get_filepath('model_geometry',filesuffix=SUFFIX))
    with xr.open_dataset(diag,decode_times=False) as ds:
        require(np.array_equal(ds.time.values,ys(block)) and np.array_equal(ds.calendar_month_2d.values,np.arange(1,13)),'Block geometry calendar differs')
        a=np.asarray(ds.area_m2.values,float); v=np.asarray(ds.volume_m3.values,float); require(np.allclose([a[0],v[0]],[state['area'],state['volume']],rtol=1e-8,atol=.01),'Block initial geometry differs')
        area_notes=hydro_area_gate(a[:-1],ds.on_area.values[:-1],ys(block)[:-1])
        mo=np.stack([np.asarray(ds[k+'_monthly'].values[:-1],float) for k in tr.FLUXES],axis=-1)/1000; mb=np.asarray(ds.model_mb.values[:-1],float)
        if 'calving_m3' in ds: require(np.allclose(ds.calving_m3.values,0,rtol=0,atol=1e-9),'Calving not supported')
    fm=FileModel(str(geom)); model=MonthlyTIModel(gd,input_filesuffix=SUFFIX,bias=0); daily=[]; fallback=np.zeros(3)
    for i,y in enumerate(range(first,last+1)):
        fm.run_until(y); h=np.concatenate([np.asarray(f.surface_h,float) for f in fm.fls]); ar=np.concatenate([np.asarray(f.bin_area_m2,float) for f in fm.fls]); require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all(),'Invalid annual flowline bins')
        reconstructed_area_gate(a[i],ar.sum(),y,'Block bin area differs',bin_notes,scalar=True)
        tr.mass_gate(mo[i,:,2].sum()*1000,mo[i,:,0].sum()*1000,v[i],v[i+1],rho,mb[i])
        for j in range(12):
            field=pilot.physics.climate_month(model,y,j+1,rows[y,j+1],h,utils.date_to_floatyear); w=[field['pdd']@ar,field['rain']@ar,field['snow']@ar]; fb=(field['rain']+field['snow'])@ar; cols=[]
            for k in range(3):
                z,method=tr.allocate(float(mo[i,j,k]),w[k],fb); cols.append(z)
                if method not in ('zero','weighted'): fallback[k]+=mo[i,j,k]
            daily.extend(np.column_stack(cols))
    q,mo,a,v,ext=truncate_extinction(np.asarray(daily),mo,a,v,block,rho)
    require(sha(init)==state['geom_sha'],'Copied starting geometry changed')
    if a[-1]>0:
        fm.run_until(last+1)
        reconstructed_area_gate(a[-1],fm.area_m2,last+1,'Terminal reconstructed area differs',bin_notes)
        require(np.isclose(fm.volume_m3,v[-1],rtol=1e-8,atol=.01),'Terminal volume differs')
    else: geom=None  # never propagate a raw regrowth geometry
    details=dict(extinction_policy=ext,allocation_fallback_m3=fallback.tolist())
    if area_notes: details['hydrology_area_comparison_exceptions']=area_notes
    if bin_notes: details['reconstructed_area_comparison_exceptions']=bin_notes
    return q,mo,a,v,details,geom


def potential_fixed(gd,rows,h,ar,utils,bias):
    from oggm.core.massbalance import MonthlyTIModel
    kw={} if bias is None else {'bias':bias}; model=MonthlyTIModel(gd,input_filesuffix=SUFFIX,**kw); daily=[]
    for y,m in rows:
        field=pilot.physics.climate_month(model,y,m,rows[y,m],h,utils.date_to_floatyear); melt,rain,solid,_=pilot.physics.split_daily_month(field,ar)
        daily.extend(np.column_stack([z@ar/1000 for z in (melt,rain,solid)]))
    return np.asarray(daily)


def worker(model,scenario,block,group):
    import oggm
    from oggm import cfg,workflow,utils,tasks
    require(oggm.__version__==CONFIG['oggm_version'],'OGGM version differs')
    base,out=member_paths(model,scenario,block); plan=read_json(out/'workplan.json'); require(plan['implementation']==sha(Path(__file__)) and plan['period']==list(block),'Worker plan differs')
    mr=read_json(b.MAPS/'report.json'); require(sha(b.MAPS/'report.json')==plan['historical_maps'],'Historical maps changed'); prov=plan['pilot_provenance']; previous=plan['previous']; inventory=previous_inventory(previous)
    entries={e['rgi_id']:e for e in read_json(fine.PRODUCTION)['entries']}; require(sha(fine.PRODUCTION)==mr['inputs']['provenance']['fixed'],'Original inventory changed')
    work=ROOT/'working/ensemble_projection'/model.lower()/scenario/label(block)/group; work.mkdir(parents=True,exist_ok=True); cfg.initialize_minimal(logging_level='WARNING'); cfg.PATHS['working_dir']=str(work)
    for k,val in dict(border=80,rgi_version='62',baseline_climate='ERA5',use_multiprocessing=False,continue_on_error=False,auto_skip_task=False,store_model_geometry=True,has_internet=False).items(): cfg.PARAMS[k]=val
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*tr.FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    fields=None; failures=[]; ids=plan['groups'][group]; n=len(ys(block))-1; nd=len(ef.dates(*block)); rho=float(cfg.PARAMS['ice_density'])
    for i,gid in enumerate(ids,1):
        source=work/'per_glacier'/gid[:8]/gid[:11]/gid; folder=out/'individual'/gid
        try:
            state=previous_glacier(gid,mr,prov,previous,inventory); inputs=block_inputs(plan,gid,state)
            if cached(folder,inputs): continue
            require(state.get('rho',rho)==rho,'Ice density changed'); require(shutil.disk_usage(ROOT).free>=ef.RESERVE,'Less than 8 GiB free')
            kind=state['kind']; origin=state.get('origin'); dynamics=state.get('dynamics'); cal=state.get('calibration'); geom=None; extra={}
            if state['area']==0:
                q=np.zeros((nd,3)); mo=np.zeros((n,12,3)); a=np.zeros(n+1); v=np.zeros(n+1); extra={'prior_extinct':True}
            else:
                fixed=kind=='inventory'; _,archive=b.archive_location(group); level=3 if fixed else 4
                if fixed: archive=Path(str(archive).replace('/L4/','/L3/'))
                require(archive.is_file() and archive.stat().st_size>0,'Local glacier archive missing: '+str(archive))
                if source.exists(): shutil.rmtree(source)
                gd,=workflow.init_glacier_directories([gid],from_prepro_level=level,prepro_base_url=CONFIG['era5_archive'],prepro_border=80,prepro_rgi_version='62'); require(Path(gd.dir).resolve()==source.resolve(),'Unexpected extraction path')
                if fixed:
                    e=entries[gid]; path=ROOT/e['source_directory']/'report.json'; require(sha(path)==e['report_sha256']==mr['inputs']['fixed_fallback'][gid]['report'],'Fixed historical source differs'); old=read_json(path); hashes=old['model_source_sha256']; cal=old['calibration']
                else:
                    old=b.cached(gid,mr['inputs']['provenance']); require(old and old['series_sha256']==mr['inputs']['series'][gid],'Historical checkpoint differs'); hashes=historical_source_hashes(gid,old,mr['inputs']['provenance'])
                require(all(sha(source/k)==h for k,h in hashes.items()) and read_json(source/'mb_calib.json')==cal and all(cfg.PARAMS[k]==v for k,v in cal['mb_global_params'].items()),'Archived source/calibration differs')
                if fields is None:
                    require(sha(base/'native/report.json')==plan['native_sha256'],'Native receipt changed'); authenticate_report(base/'native',plan['native_sha256']); fields=load_fields(base/'native'/ef.NATIVE,block)
                rows=climate_rows(gd,source,fields,block,model,scenario)
                if kind=='dynamic':
                    try: q,mo,a,v,extra,geom=dynamic(gd,rows,state,block,rho,tasks,utils)
                    except RuntimeError as exc:
                        if not str(exc).startswith('Glacier exceeds domain boundaries, at year:'): raise
                        kind='domain'; origin=dict(path=state['geom'],sha256=state['geom_sha'],year=block[0],area=state['area']); extra={'domain_failure':str(exc)}; geom=None
                if kind=='inventory':
                    h,ar=pilot.physics.glacier_bin_geometry(gd.read_pickle('model_flowlines')); arsum=float(ar.sum()); require(np.isclose(arsum,float(old['glacier_area_m2']),rtol=1e-8,atol=.01),'Fixed bins differ')
                    initial=math.fsum(float(f.volume_m3) for f in gd.read_pickle('model_flowlines')) if state['volume'] is None else state['volume']; require(state['area'] is None or np.isclose(state['area'],arsum,rtol=1e-8,atol=.01),'Fixed area changed'); raw=potential_fixed(gd,rows,h,ar,utils,None); q,mo,a,v,detail=finite_stock(raw,arsum,initial,rho,block); extra.update(detail)
                if kind=='domain':
                    require(origin and origin['area']==state['area'],'Domain geometry origin changed'); bin_notes=[]; h,ar,_=geometry_bins(ROOT/origin['path'],origin['sha256'],origin['year'],origin['area'],bin_notes); raw=potential_fixed(gd,rows,h,ar,utils,0); q,mo,a,v,detail=finite_stock(raw,state['area'],state['volume'],rho,block); extra.update(detail)
                    if bin_notes: extra['reconstructed_area_comparison_exceptions']=bin_notes
                require(all(sha(source/k)==h for k,h in hashes.items()),'Historical archive inputs changed')
            residual=series_gate(q,mo,a,v,block,rho)
            if state['area'] is not None: require(np.allclose([a[0],v[0]],[state['area'],state['volume']],rtol=1e-8,atol=.01),'Glacier handoff geometry differs')
            with fine.staging(folder) as stage:
                np.savez_compressed(stage/'series.npz',daily=q,monthly=mo,area=a,volume=v)
                if geom is not None: shutil.copy2(geom,stage/'model_geometry.nc')
                require(kind!='dynamic' or a[-1]==0 or geom is not None,'Surviving dynamic glacier has no restart geometry')
                fine.finish(stage,inputs,status='ENSEMBLE_GLACIER_BLOCK_COMPLETE',rgi_id=gid,kind=kind,origin=origin,dynamics=dynamics,calibration=cal,ice_density_kg_m3=rho,end_area_m2=float(a[-1]),end_volume_m3=float(v[-1]),max_mass_residual_kg=residual,details=extra)
            if source.exists(): shutil.rmtree(source)
            print(group,i,'/',len(ids),gid,'COMPLETE',flush=True)
        except Exception as exc:
            failures.append(dict(rgi_id=gid,error=str(exc),error_class=type(exc).__name__)); traceback.print_exc(); print(group,i,'/',len(ids),gid,'BLOCKED',flush=True)
        atomic_json(out/'groups'/(group+'.json'),dict(attempted=i,failures=failures)); require(len(failures)<10,'Ten failures in group; inspect log')


def export(out,plan,mr,manifest,jobs):
    previous=plan['previous']; inv0=previous_inventory(previous); prov=plan['pilot_provenance']; groups=defaultdict(list); rows=[]
    (out/'individual').mkdir(parents=True,exist_ok=True); (out/'groups').mkdir(exist_ok=True)
    def scan(pending):
        result=[]
        for j,gid in enumerate(sorted(manifest),1):
            state=previous_glacier(gid,mr,prov,previous,inv0); r=cached(out/'individual'/gid,block_inputs(plan,gid,state))
            if pending and not r: groups[gid[:11]].append(gid)
            result.append(dict(rgi_id=gid,status=r['status'] if r else 'PENDING_OR_BLOCKED',kind=r['kind'] if r else '',report_sha256=sha(out/'individual'/gid/'report.json') if r else ''))
            if j%1000==0: print('Authenticated glacier checkpoints',j,'/',len(manifest),flush=True)
        return result
    scan(True); print('Block',label(plan['period']),'pending glaciers:',sum(map(len,groups.values())),flush=True)
    error=None
    # Resolve original fixed proxies first; keep a group assigned to at most one worker.
    first={g:[k for k in ids if k in b.FIXED_FALLBACK_IDS] for g,ids in groups.items()}; rest={g:[k for k in ids if k not in b.FIXED_FALLBACK_IDS] for g,ids in groups.items()}
    def launch(group,ids):
        with (out/'groups'/(group+'.log')).open('a') as log:
            args=['bash',str(ROOT/'run_oggm.sh'),'-m','karakoram.ensemble_projection','--model',plan['model'],'--scenario',plan['scenario'],'--block',label(plan['period']),'--worker',group]
            require(subprocess.run(args,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode==0,'Worker failed: '+group)
    try:
        for batch in (first,rest):
            batch={g:ids for g,ids in batch.items() if ids}
            if not batch: continue
            atomic_json(out/'workplan.json',dict(**plan,groups=batch)); parallel.run_batch(batch,launch,parallel.plan(jobs,len(batch),worker_mib=2048))
    except Exception as exc: error=str(exc)
    rows=scan(False); write_csv(out/'inventory.csv',rows); pending=[r['rgi_id'] for r in rows if not r['report_sha256']]; atomic_json(out/'coverage.json',dict(status='COMPLETE' if not pending and error is None else 'INCOMPLETE',completed=len(rows)-len(pending),required=len(rows),pending=pending,worker_error=error,inventory=sha(out/'inventory.csv'),plan=plan))
    print('Block glacier coverage:',len(rows)-len(pending),'/',len(rows),flush=True); require(not pending and error is None,'Block export incomplete; no coupling authorized')
    return rows


def aggregate(out,plan,mr,manifest,rows,spatial):
    from netCDF4 import Dataset,date2num
    folder=out/'maps'; inputs=dict(plan=plan,inventory=sha(out/'inventory.csv')); cached0=fine.checkpoint(folder,inputs)
    if cached0: return cached0
    block=tuple(plan['period']); days=ef.dates(*block); n=len(days); ny=len(ys(block)); cells,base,prev,target,area=spatial
    g=fine.grid(); idx={tuple(c):i for i,c in enumerate(cells)}; y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']; ov=defaultdict(list)
    ir=read_json(inv.FINE/'report.json'); require(sha(inv.FINE/'report.json')==mr['inputs']['provenance']['inventory'] and sha(inv.FINE/'overlap.csv')==ir['outputs']['overlap.csv'],'Overlap inventory differs')
    for r in read_csv(inv.FINE/'overlap.csv'):
        if r['rgi_id'] in manifest: ov[r['rgi_id']].append((float(r['glacier_polygon_area_in_cell_m2']),idx[int(r['grid_row']),int(r['grid_col'])]))
    require(set(ov)==set(manifest),'Overlap membership differs'); flux=np.zeros((n,len(cells),2)); allocated=np.zeros((ny,len(cells))); totals=np.zeros((ny,4)); summaries=[]; fixed_domain_origin_area=0.; cap_melt=0.
    receipts={r['rgi_id']:r['report_sha256'] for r in rows}; require(set(receipts)==set(manifest),'Inventory differs')
    for j,(gid,m) in enumerate(sorted(manifest.items()),1):
        case=out/'individual'/gid; r=authenticate_report(case,receipts[gid]); f=float(m['overlap_fraction']); weights=ov[gid]; overlap=math.fsum(z for z,i in weights)
        require(0<f<=1 and all(z>0 for z,i in weights) and np.isclose(overlap/1e6,float(m['overlap_km2']),rtol=2e-6,atol=3e-5),'Invalid overlap')
        with np.load(case/'series.npz',allow_pickle=False) as z: q,mo,a,v=[z[k] for k in ('daily','monthly','area','volume')]
        series_gate(q,mo,a,v,block,r['ice_density_kg_m3']); release=idx[int(m['release_row']),int(m['release_col'])]; flux[:,release]+=q[:,:2]*f
        kind=r['kind']; require(kind in ('dynamic','inventory','domain'),'Invalid glacier representation')
        if kind=='inventory': ba=np.where(a>0,overlap,0.); totals[:,2]+=v*f
        else:
            ba=a*f; totals[:,1 if kind=='dynamic' else 3]+=v*f
            if kind=='domain': fixed_domain_origin_area+=r['origin']['area']*f
        for z,i in weights: allocated[:,i]+=ba*z/overlap
        totals[:,0]+=ba; unmet=float(r['details'].get('unmet_potential_melt_m3',0))*f; cap_melt+=unmet
        summaries.append(dict(rgi_id=gid,kind=kind,area_start_m2=float(ba[0]),area_end_m2=float(ba[-1]),volume_start_m3=float(v[0]*f),volume_end_m3=float(v[-1]*f),melt_m3=float(q[:,0].sum()*f),rain_m3=float(q[:,1].sum()*f),unmet_potential_melt_m3=unmet,extinct=bool(a[-1]==0),domain_origin_area_m2=float(r['origin']['area']*f) if kind=='domain' else 0.))
        if j%500==0: print('Aggregated',j,'/',len(manifest),flush=True)
    require(np.allclose(allocated.sum(axis=1),totals[:,0],rtol=1e-11,atol=.05) and np.allclose(flux.sum(axis=(0,1)),[sum(r[k] for r in summaries) for k in ('melt_m3','rain_m3')],rtol=1e-11,atol=.05),'Area/flux aggregation closure differs')
    cover,invalid=b.fractions(allocated,area,base); initial=np.allclose(cover[0],target,rtol=1e-8,atol=1e-10)
    with np.load(ff.OUT/'initial_cover.npz',allow_pickle=False) as z: initial_area=float(np.dot(z['target_cover'],z['area']))
    domain_share=fixed_domain_origin_area/initial_area
    atomic_json(out/'area_gate.json',dict(initial_cover_matches=bool(initial),maximum_fraction=float(cover.max()),domain_origin_area_m2=fixed_domain_origin_area,domain_share=domain_share,maximum_domain_share=MAX_DOMAIN_SHARE,invalid=[dict(year=int(ys(block)[j]),row=int(cells[i,0]),col=int(cells[i,1]),fraction=float(cover[j,i])) for j,i in invalid]))
    require(initial and not len(invalid),'Glacier handoff/cell capacity gate failed; no clipping'); require(domain_share<=MAX_DOMAIN_SHARE,'Domain fallback exceeds 0.5% of initial glacier area; inspect area gate'); cover[0]=target
    # Bound memory/disk for this block only. Keep all prior authenticated files.
    ef.reserve(n,(len(g['lat']),len(g['lon'])),2)
    with fine.staging(folder) as stage:
        for k,key in enumerate(('melt','rain')):
            name=coupling.NAMES[key]; var=coupling.VARIABLES[key]
            with Dataset(b.MAPS/name) as src,Dataset(stage/name,'w',format='NETCDF4') as dst:
                for coord in ('time','lat','lon'):
                    sv=src[coord]; dst.createDimension(coord,n if coord=='time' else len(sv)); dv=dst.createVariable(coord,'f8',(coord,)); dv.setncatts({a:sv.getncattr(a) for a in sv.ncattrs() if a!='_FillValue'}); dv[:]=date2num([dt.datetime.combine(day,dt.time()) for day in days],sv.units,calendar=sv.calendar) if coord=='time' else sv[:]
                dv=dst.createVariable(var,'f4',('time','lat','lon'),zlib=True,complevel=3,chunksizes=(31,len(g['lat']),len(g['lon']))); dv.units='m3 day-1'
                for j in range(0,n,31):
                    end=min(j+31,n); frame=np.zeros((end-j,len(g['lat']),len(g['lon'])),'f4'); frame[:,y,x]=flux[j:end,:,k]; dv[j:end]=frame
            with Dataset(stage/name) as ds:
                require(legacy.dates(ds['time'])==days,'Encoded dates differ')
                for j in range(0,n,31):
                    end=min(j+31,n); require(np.array_equal(fine.numeric(ds[var][j:end])[:,y,x],flux[j:end,:,k].astype('f4')),'Encoded glacier flux differs')
        np.savez_compressed(stage/'area.npz',cells=cells,base=base,previous=prev,cover=cover,area=area)
        write_csv(stage/'glaciers.csv',summaries); write_csv(stage/'annual_geometry.csv',[dict(year=int(yy),basin_area_m2=float(a),transient_ice_volume_m3=float(v),fixed_inventory_proxy_volume_m3=float(f),fixed_domain_stock_equivalent_volume_m3=float(s)) for yy,(a,v,f,s) in zip(ys(block),totals)])
        fine.finish(stage,inputs,status='ENSEMBLE_BLOCK_MAPS_COMPLETE',flux_m3=flux.sum(axis=(0,1)).tolist(),domain_origin_area_m2=fixed_domain_origin_area,domain_share=domain_share,unmet_potential_melt_m3=cap_melt,extinct=sum(r['extinct'] for r in summaries),limitations=['Static overlaps and release locations. Domain fallback area bounded; fixed inventory and domain stocks excluded from dynamic volume. No glacier regrowth.'])
    return read_json(folder/'report.json')


def flux_arrays(folder,cells,days):
    from netCDF4 import Dataset
    g=fine.grid(); y=cells[:,0]-g['r0']; x=cells[:,1]-g['c0']; out={}
    for k in ('melt','rain'):
        with Dataset(folder/coupling.NAMES[k]) as ds:
            require(legacy.dates(ds['time'])==days and np.array_equal(ds['lat'][:],g['lat']) and np.array_equal(ds['lon'][:],g['lon']),'Glacier map grid/dates differ')
            out[k]=np.concatenate([fine.numeric(ds[coupling.VARIABLES[k]][i:min(i+31,len(days))])[:,y,x] for i in range(0,len(days),31)])
    return out


def runtime():
    """CWatM subprocess only: same tested restart adapter, arbitrary block dates."""
    sys.path.insert(0,str(ROOT/'cwatm/source'))
    from cwatm.cwatm_initial import CWATModel_ini
    from cwatm.cwatm_dynamic import CWATModel_dyn
    from cwatm.management_modules.data_handling import dateVar
    folder=Path(sys.argv[1]).resolve().parent; spec=read_json(folder/'restart_spec.json'); p=read_json(folder/'plan.json'); block=tuple(spec['period']); days=ef.dates(*block); boundary=ROOT/spec['boundary']; native=ROOT/spec['native']
    require(sha(boundary)==spec['boundary_sha256'] and sha(native)==spec['native_sha256'],'Restart inputs changed'); maps=ROOT/spec['maps']; require(sha(maps/'report.json')==spec['maps_sha256'],'Run maps receipt changed')
    expected=flux_arrays(maps,np.array(p['cells']),days); oi=CWATModel_ini.__init__; od=CWATModel_dyn.dynamic; om=b.map_arrays; os=ref.START
    b.map_arrays=lambda unused,cells:expected; ref.START=days[0]
    def init(model,*args,**kw):
        oi(model,*args,**kw); info=restart.restore_boundary(model.var,boundary,spec['original_cover'],p['cover']); atomic_json(folder/'boundary_correction.json',dict(**info,snapshot_sha256=sha(boundary))); restart.snapshot(model.var,folder,days[0]-dt.timedelta(days=1))
    def step(model,*args,**kw):
        od(model,*args,**kw); z=dateVar['currDate']; day=dt.date(z.year,z.month,z.day)
        if day==days[-1]: restart.snapshot(model.var,folder,day)
    CWATModel_ini.__init__=init; CWATModel_dyn.dynamic=step
    try: b.runtime()
    finally: CWATModel_ini.__init__=oi; CWATModel_dyn.dynamic=od; b.map_arrays=om; ref.START=os


def settings_for(run,maps,meteo,fr,block,restart_spec):
    text=(b.RUN/'settings.ini').read_text().replace(str(b.RUN),str(run)); require(str(run) in text,'Missing run output path')
    for name,(_,v,annual) in ref.replay_sources().items():
        if annual or v not in fr['files']: continue
        old=str(prod.REPLAY/name); require(old in text,'Missing historical forcing path '+v); text=text.replace(old,str(meteo/fr['files'][v]))
    for k in ('melt','rain'):
        name=coupling.NAMES[k]; old=str(b.MAPS/name); require(old in text,'Missing historical glacier path'); text=text.replace(old,str(maps/name))
    start,end=ef.dates(*block)[0],ef.dates(*block)[-1]; changes=dict(StepStart=start.strftime('%d/%m/%Y'),SpinUp=start.strftime('%d/%m/%Y'),StepEnd=end.strftime('%d/%m/%Y'),load_initial='True',initLoad=ROOT/restart_spec['native'],save_initial='True',StepInit=end.strftime('%d/%m/%Y'),initSave=run/'initial')
    for k,v in changes.items(): text=hydro.replace_setting(text,k,v)
    require(str(prod.REPLAY/coupling.NAMES['cover']) in text,'Original normalization map not retained'); return text


def transition_ledger(p,transitions):
    """Audit scheduled fraction changes against actual storage-area changes.

    Runtime remap_state records a row only where a*(1-cover) changes in
    float64. A nonidentical tiny cover can have an identical land area.
    Missing rows are admissible only for exact representational no-ops;
    no tolerance on area changes is introduced. Where multiplication
    (rather than subtraction) rounds to the same value, use the actual
    runtime cell area logged for that cell, not an assumed area.
    """
    area=np.asarray(p['area'],dtype=np.float64); prior=np.asarray(p['cover'],dtype=np.float64)
    wanted={}; runtime_area={}; actual=set(); invalid=[]
    for day,target in sorted(p['schedule'].items()):
        target=np.asarray(target,dtype=np.float64)
        for i in np.flatnonzero(target!=prior):
            wanted[(day,int(i))]=(float(prior[i]),float(target[i]))
        prior=target
    for r in transitions:
        key=(r['date'],int(r['index'])); i=key[1]
        if key in actual: invalid.append(dict(key=key,reason='duplicate'))
        actual.add(key)
        if key not in wanted or not 0<=i<len(area):
            invalid.append(dict(key=key,reason='unscheduled')); continue
        a=float(r['cell_area_m2']); old,new=wanted[key]
        values=[float(r[k]) for k in ('residual_m3','soil_residual_deficit_m3','groundwater_exchange_m3')]
        if not (np.isfinite([a,*values]).all() and a>0 and np.isclose(a,area[i],rtol=1e-7,atol=.01)
                and abs(values[0])<=.01 and values[1]>=0 and values[2]>=0):
            invalid.append(dict(key=key,reason='invalid area or conservation',values=values)); continue
        if i in runtime_area and runtime_area[i]!=a:
            invalid.append(dict(key=key,reason='runtime cell area changed'))
        runtime_area[i]=a
        if float(r['new_glacier_fraction'])!=new or a*(1-old)==a*(1-new):
            invalid.append(dict(key=key,reason='unexpected recorded transition'))
    noops=[]; missing=[]
    for key in sorted(wanted.keys()-actual):
        i=key[1]; old,new=wanted[key]; a=runtime_area.get(i)
        # Equal factors imply equal land area for every finite cell area.
        # Otherwise equality must be proved using logged runtime area.
        exact=(1-old)==(1-new) or (a is not None and a*(1-old)==a*(1-new))
        item=dict(date=key[0],index=i,old_cover=old,new_cover=new,plan_cell_area_m2=float(area[i]),runtime_cell_area_m2=a,plan_land_difference_m2=float(area[i]*(1-new)-area[i]*(1-old)))
        (noops if exact else missing).append(item)
    audit=dict(status='PASSED' if not invalid and not missing else 'BLOCKED',scheduled_fraction_changes=len(wanted),recorded_storage_transitions=len(transitions),exact_area_noops=len(noops),noops=noops,unexplained_missing=missing,invalid_rows=invalid)
    return prior,audit


def validate_coupling(run,meteo,fr,maps,block,previous,spec):
    from netCDF4 import Dataset
    days=ef.dates(*block); p=read_json(run/'plan.json'); cells=np.array(p['cells']); area=np.array(p['area']); prev=np.array(p['cover']); schedule=p['schedule']; expected=flux_arrays(maps,cells,days)
    start=days[0]-dt.timedelta(days=1); end=days[-1]; checks=restart.compare_states(ROOT/spec['boundary'],run/f'state_{start}.npz'); require(all(x['passed'] for x in checks),'Restored boundary differs')
    rows=d.validate_rows(read_csv(run/'budget_daily.csv'),days,float(area.sum())); transitions=read_csv(run/'transitions.csv')
    prior,audit=transition_ledger(p,transitions); atomic_json(run/'transition_validation.json',audit)
    require(audit['status']=='PASSED','Storage transition gate failed; inspect transition_validation.json')
    print('Storage transition ledger:',audit['recorded_storage_transitions'],'recorded;',audit['exact_area_noops'],'exact land-area no-ops',flush=True)
    with np.load(run/f'state_{end}.npz',allow_pickle=False) as z: require(np.array_equal(z['fracGlacierCover'],prior),'Terminal snapshot cover differs')
    old_run,_,_=prior_paths(previous); old=d.validate_rows(read_csv(old_run/'budget_daily.csv'),ref.dates_between(ref.START,dt.date(2019,12,31)) if previous['kind']=='historical' else ef.dates(*previous['period']))[-1]
    for k in old:
        if k.endswith('_storage_end_m3'):
            name=k.replace('_end_','_start_'); require(np.isclose(old[k],rows[0][name],rtol=1e-6,atol=.05),'Cross-block storage discontinuity: '+k)
    g=fine.grid(); yy=cells[:,0]-g['r0']; xx=cells[:,1]-g['c0']; land=area*(1-prev)
    with Dataset(meteo/fr['files']['pr']) as ds:
        require(legacy.dates(ds['time'])==days,'Precipitation dates differ')
        for j in range(0,len(days),31):
            for k,z in enumerate(fine.numeric(ds['pr'][j:min(j+31,len(days))])[:,yy,xx]):
                i=j+k; row=rows[i]; day=str(days[i]); land=area*(1-np.array(schedule[day])) if day in schedule else land
                require(np.isclose(row['non_glacier_area_m2'],land.sum(),rtol=1e-7,atol=.05) and np.isclose(row['precipitation'],np.dot(z,land)*float(prod.PARAMS['precipitation_coversion']),rtol=2e-6,atol=.05),'Runtime precipitation/land area differs')
                require(np.allclose([row['glacier_melt'],row['glacier_rain']],[expected[key][i].sum() for key in ('melt','rain')],rtol=1e-10,atol=.01),'Runtime glacier volume differs')
    q=hydro.read_discharge(run/'discharge_daily.csv',days); require(np.allclose(q,[r['outlet_end_m3s'] for r in rows],rtol=1e-5,atol=.05),'Runtime discharge differs')
    balance=snow.balance_checks(rows); return rows,transitions,checks,balance


def annual_hydrology(rows):
    byyear=defaultdict(list)
    for r in rows: byyear[int(r['date'][:4])].append(r)
    out=[]
    for year,rs in sorted(byyear.items()):
        s=d.aggregate(rs,str(year)); e=max(rs,key=lambda r:r['outlet_end_m3s']); m=max(rs,key=lambda r:r['outlet_m3']); august=[r['snow_storage_end_m3'] for r in rs if r['date'][5:7]=='08']
        out.append(dict(year=year,mean_discharge_m3s=s['outlet_mean_m3s'],peak_end_m3s=e['outlet_end_m3s'],peak_end_date=e['date'],peak_daily_mean_m3s=m['outlet_m3']/d.SEC,peak_daily_mean_date=m['date'],precipitation_m3=s['precipitation'],glacier_melt_m3=s['glacier_melt'],glacier_rain_m3=s['glacier_rain'],snow_storage_end_m3=s['snow_storage_end_m3'],minimum_august_snow_storage_m3=min(august),catchment_residual_pct=s['catchment_residual_pct_input']))
    return out


def coupled(base,out,plan,fr,spec0,spatial):
    run=out/'cwatm'; maps=out/'maps'; meteo=base/'fine'; block=tuple(plan['period']); days=ef.dates(*block); cells,basecover,prev,target,area=spatial
    mr=authenticate_report(maps); require(mr['inputs']['plan']==plan,'Glacier map provenance differs'); expected=flux_arrays(maps,cells,days)
    with np.load(maps/'area.npz',allow_pickle=False) as z: cover=z['cover']; require(np.array_equal(z['previous'],prev) and np.array_equal(z['cover'][0],target),'Map handoff differs')
    p=dict(cover=prev.tolist(),cells=cells.tolist(),area=area.tolist(),end=str(days[-1]),schedule=schedule_for(prev,cover,block),release_index=0,release_base={k:a[:,0].tolist() for k,a in expected.items()},flux_delta={})
    spec=dict(**spec0,period=list(block),original_cover=basecover.tolist(),maps=str(maps.relative_to(ROOT)),maps_sha256=sha(maps/'report.json'))
    text=settings_for(run,maps,meteo,fr,block,spec); inputs=dict(plan=plan,maps=spec['maps_sha256'],fine=plan['fine_sha256'],restart=spec0)
    rp=run/'run_receipt.json'
    if rp.exists():
        r=read_json(rp); require(r['inputs']==inputs and (run/'settings.ini').read_text()==text and read_json(run/'plan.json')==p and read_json(run/'restart_spec.json')==spec,'CWatM checkpoint differs'); prod.authenticate_inputs(run,r['outputs'])
    elif plan['implementation']==PRE_TRANSITION_FIX and block==RECOVERY_BLOCK and (plan['model'],plan['scenario'])==PREFIX:
        require(all((out/name).is_file() and sha(out/name)==digest for name,digest in RECOVERY_HASHES.items()),'Reviewed recovery inputs/log differ')
        require((run/'settings.ini').read_text()==text and read_json(run/'plan.json')==p and read_json(run/'restart_spec.json')==spec,'Unreceipted recovery run inputs differ')
        from netCDF4 import Dataset
        with Dataset(run/f'initial_{days[-1].year}1231.nc') as ds:
            require(bool(ds.variables),'Empty native terminal state')
        print('Revalidating completed 2071-2080 CWatM outputs without rerun',flush=True)
    else:
        require(shutil.disk_usage(ROOT).free>=ef.RESERVE,'Less than 8 GiB free')
        if run.exists(): run.rename(run.with_name('cwatm.failed.'+dt.datetime.now().strftime('%Y%m%dT%H%M%S%f')))
        run.mkdir(); atomic_json(run/'plan.json',p); atomic_json(run/'restart_spec.json',spec); (run/'settings.ini').write_text(text)
        cmd=b.basin_command(run); cmd[-2]=cmd[-2].replace('karakoram.transient_basin','karakoram.ensemble_projection'); print('Running CWatM:',run/'run.log',flush=True)
        with (run/'run.log').open('w') as log: rc=subprocess.run(cmd,cwd=ROOT,env=parallel.child_env(),stdout=log,stderr=subprocess.STDOUT).returncode
        require(rc==0,'CWatM execution failed; inspect run.log')
    rows,transitions,checks,balance=validate_coupling(run,meteo,fr,maps,block,plan['previous'],spec)
    if not rp.exists():
        names=['settings.ini','restart_spec.json','plan.json','budget_daily.csv','transitions.csv','discharge_daily.csv','boundary_correction.json','transition_validation.json',f'state_{days[0]-dt.timedelta(days=1)}.npz',f'state_{days[-1]}.npz',f'initial_{days[-1].year}1231.nc']; atomic_json(rp,dict(inputs=inputs,verification_implementation=sha(Path(__file__)),outputs={n:sha(run/n) for n in names}))
    write_csv(out/'boundary_regression.csv',checks); write_csv(out/'annual_hydrology.csv',annual_hydrology(rows)); write_csv(out/'daily_discharge.csv',[dict(date=r['date'],end_of_day_m3s=r['outlet_end_m3s'],daily_mean_m3s=r['outlet_m3']/d.SEC) for r in rows])
    return dict(balance=balance,transition_cells=len(transitions),max_transition_residual_m3=max([abs(float(r['residual_m3'])) for r in transitions] or [0.]),boundary_checks=len(checks),exact_area_noops=read_json(run/'transition_validation.json')['exact_area_noops'])


def pilot_prefix(mr,manifest,prov,forcing_report):
    rec=forcing_report['blocks'][0]; require(rec['native_pilot_exact'] and rec['fine_pilot_exact'],'Pilot forcing regression not exact')
    r=authenticate_report(fp.OUT); require(r['status']=='BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL' and r['inputs']['provenance']==prov and r['run_receipt']==sha(fp.RUN/'run_receipt.json'),'Frozen projection receipt differs')
    maps=authenticate_report(fp.MAPS,r['inputs']['maps']); run=read_json(fp.RUN/'run_receipt.json'); prod.authenticate_inputs(fp.RUN,run['outputs']); require(run['inputs']==r['inputs'],'Frozen projection run inputs differ')
    cov=read_json(fp.OUT/'coverage.json'); require(cov['status']=='PROJECTION_GLACIER_EXPORT_COMPLETE' and cov['completed']==len(manifest) and cov['provenance']==prov and maps['inputs']['coverage']==sha(fp.OUT/'coverage.json') and cov['inventory_sha256']==sha(fp.OUT/'inventory.csv'),'Frozen glacier coverage differs')
    prev=dict(kind='pilot',period=[2020,2030],folder=str(fp.OUT.relative_to(ROOT)),run_receipt=r['run_receipt'],maps=r['inputs']['maps'],inventory=cov['inventory_sha256'],report=sha(fp.OUT/'report.json'))
    inventory=previous_inventory(prev); require(set(inventory)==set(manifest),'Frozen inventory differs')
    for j,gid in enumerate(sorted(manifest),1):
        previous_glacier(gid,mr,prov,prev,inventory)
        if j%1000==0: print('Authenticated v0.3.0 glacier checkpoints',j,'/',len(manifest),flush=True)
    days=ef.dates(2020,2030); rows=d.validate_rows(read_csv(fp.RUN/'budget_daily.csv'),days); snow.balance_checks(rows)
    return prev


def reviewed_plan(out,plan):
    # Completed blocks keep their exact recorded implementation and inputs.
    # An incomplete block uses the new implementation; cached glacier receipts
    # are accepted only with the otherwise identical input dictionary.
    path=out/'report.json'
    if path.is_file():
        old=read_json(path)['inputs']
        if pre_area_glacier_inputs(old):
            require(old==dict(plan,implementation=PRE_AREA_FIX),'Pre-area-fix block plan differs')
            return old
        if pre_bin_glacier_inputs(old):
            require(old==dict(plan,implementation=PRE_BIN_FIX),'Pre-bin-fix block plan differs')
            return old
    if (plan['model'],plan['scenario'])!=PREFIX: return plan
    block=tuple(plan['period']); path=out/'report.json'; cov=out/'coverage.json'
    if block in REVIEWED_BLOCKS and path.is_file() and sha(path)==REVIEWED_BLOCKS[block]:
        return dict(plan,implementation=PRE_TRANSITION_FIX)
    if block==RECOVERY_BLOCK and cov.is_file() and sha(cov)==RECOVERY_HASHES['coverage.json']:
        old=dict(plan,implementation=PRE_TRANSITION_FIX)
        require(read_json(cov)['plan']==old,'Reviewed recovery plan differs')
        if path.exists(): require(read_json(path)['inputs']==old,'Recovered block plan differs')
        return old
    return plan


def recovery_inventory(out,plan,mr,manifest):
    cov=read_json(out/'coverage.json'); require(cov['status']=='COMPLETE' and cov['completed']==cov['required']==len(manifest) and not cov['pending'] and cov['worker_error'] is None,'Reviewed coverage incomplete')
    require(sha(out/'inventory.csv')==cov['inventory']==RECOVERY_HASHES['inventory.csv'],'Reviewed inventory differs')
    rows=read_csv(out/'inventory.csv'); require(len(rows)==len(manifest) and {r['rgi_id'] for r in rows}==set(manifest),'Reviewed inventory membership differs')
    inventory=previous_inventory(plan['previous'])
    for j,r in enumerate(rows,1):
        gid=r['rgi_id']; case=out/'individual'/gid; state=previous_glacier(gid,mr,plan['pilot_provenance'],plan['previous'],inventory)
        report=cached(case,block_inputs(plan,gid,state)); require(report and sha(case/'report.json')==r['report_sha256'] and report['kind']==r['kind'],'Reviewed glacier checkpoint differs: '+gid)
        if j%1000==0: print('Authenticated recovery glaciers',j,'/',len(rows),flush=True)
    return rows


def block_run(model,scenario,block,rec,previous,forcing_sha,mr,manifest,prov,jobs):
    base,out=member_paths(model,scenario,block); out.mkdir(parents=True,exist_ok=True); path=out/'report.json'
    spec,*spatial=predecessor_hydro(previous,block); plan=dict(implementation=sha(Path(__file__)),model=model,scenario=scenario,period=list(block),previous=previous,native_sha256=rec['native_sha256'],fine_sha256=rec['fine_sha256'],forcing=forcing_sha,historical_maps=sha(b.MAPS/'report.json'),pilot_provenance=prov)
    plan=reviewed_plan(out,plan)
    if path.exists():
        r=authenticate_report(out); require(r['status']=='ENSEMBLE_COUPLED_BLOCK_COMPLETE_PROVISIONAL' and r['inputs']==plan,'Completed block differs'); require(r['maps']==sha(out/'maps/report.json') and r['run_receipt']==sha(out/'cwatm/run_receipt.json') and r['inventory']==sha(out/'inventory.csv'),'Completed block receipt differs'); authenticate_report(out/'maps',r['maps']); prod.authenticate_inputs(out/'cwatm',read_json(out/'cwatm/run_receipt.json')['outputs']); print('Reusing completed block',label(block),flush=True)
    else:
        if plan['implementation']==PRE_TRANSITION_FIX:
            require(block==RECOVERY_BLOCK,'Unexpected incomplete reviewed block')
            rows=recovery_inventory(out,plan,mr,manifest)
            require((out/'maps/report.json').is_file(),'Reviewed maps missing')
        else: rows=export(out,plan,mr,manifest,jobs)
        aggregate(out,plan,mr,manifest,rows,spatial); fr=authenticate_report(base/'fine',rec['fine_sha256']); checks=coupled(base,out,plan,fr,spec,spatial)
        files=('coverage.json','inventory.csv','area_gate.json','boundary_regression.csv','annual_hydrology.csv','daily_discharge.csv'); atomic_json(path,dict(status='ENSEMBLE_COUPLED_BLOCK_COMPLETE_PROVISIONAL',inputs=plan,days=len(ef.dates(*block)),maps=sha(out/'maps/report.json'),run_receipt=sha(out/'cwatm/run_receipt.json'),inventory=sha(out/'inventory.csv'),outputs={n:sha(out/n) for n in files},**checks)); print('Completed coupled block',label(block),flush=True)
    r=read_json(path); return dict(kind='block',period=list(block),folder=str(out.relative_to(ROOT)),run_receipt=r['run_receipt'],maps=r['maps'],inventory=r['inventory'],report=sha(path))


def combine(model,scenario,blocks,through,forcing_sha):
    _,out=ef.paths(model,scenario); out=out/'projection'; rows=[]; geom=[]; reclassified=[]; files=[]
    for rec in blocks:
        run,maps,_=prior_paths(rec); folder=ROOT/rec['folder']; require(sha(folder/'report.json')==rec['report'] and sha(run/'run_receipt.json')==rec['run_receipt'] and sha(maps/'report.json')==rec['maps'],'Completed block provenance differs')
        prod.authenticate_inputs(run,read_json(run/'run_receipt.json')['outputs']); authenticate_report(maps,rec['maps']); part=d.validate_rows(read_csv(run/'budget_daily.csv'),ef.dates(*rec['period']))
        rows.extend(part); g=read_csv(maps/'annual_geometry.csv')
        for x in g:
            year=int(x['year']); item=dict(year=year,basin_area_m2=float(x['basin_area_m2']),transient_ice_volume_m3=float(x['transient_ice_volume_m3']),fixed_inventory_proxy_volume_m3=float(x['fixed_inventory_proxy_volume_m3']),fixed_domain_stock_equivalent_volume_m3=float(x.get('fixed_domain_stock_equivalent_volume_m3',x.get('fixed_2020_stock_equivalent_volume_m3'))))
            if geom and year==geom[-1]['year']:
                prior=geom[-1]; require(np.isclose(item['basin_area_m2'],prior['basin_area_m2'],rtol=1e-8,atol=.05) and np.isclose(sum(item[k] for k in list(item)[2:]),sum(prior[k] for k in list(item)[2:]),rtol=1e-8,atol=.05),'Aggregate terminal geometry/stock differs')
                reclassified.append(dict(year=year,previous_dynamic_m3=prior['transient_ice_volume_m3'],next_dynamic_m3=item['transient_ice_volume_m3'],dynamic_reclassification_m3=item['transient_ice_volume_m3']-prior['transient_ice_volume_m3'],previous_fixed_domain_m3=prior['fixed_domain_stock_equivalent_volume_m3'],next_fixed_domain_m3=item['fixed_domain_stock_equivalent_volume_m3'])); geom[-1]=item
            else: geom.append(item)
        key=label(rec['period']); files.extend([(folder/'report.json',key+'/report.json'),(maps/'annual_geometry.csv',key+'/annual_geometry.csv'),(maps/'report.json',key+'/maps_report.json'),(run/'run_receipt.json',key+'/run_receipt.json'),(run/'budget_daily.csv',key+'/budget_daily.csv'),(run/'transitions.csv',key+'/transitions.csv'),(maps/'glaciers.csv',key+'/glaciers.csv')])
    days=ef.dates(2020,through); require([r['date'] for r in rows]==list(map(str,days)) and [g['year'] for g in geom]==list(range(2020,through+2)),'Combined timeline differs'); balance=snow.balance_checks(rows)
    for item in geom: item['combined_dynamic_and_proxy_stock_m3']=sum(item[k] for k in ('transient_ice_volume_m3','fixed_inventory_proxy_volume_m3','fixed_domain_stock_equivalent_volume_m3'))
    write_csv(out/'annual_hydrology.csv',annual_hydrology(rows)); write_csv(out/'annual_geometry.csv',geom); write_csv(out/'daily_discharge.csv',[dict(date=r['date'],end_of_day_m3s=r['outlet_end_m3s'],daily_mean_m3s=r['outlet_m3']/d.SEC) for r in rows])
    names=('annual_hydrology.csv','annual_geometry.csv','daily_discharge.csv')
    if reclassified: write_csv(out/'boundary_volume_reclassification.csv',reclassified); names+=('boundary_volume_reclassification.csv',)
    status='ENSEMBLE_MEMBER_PROJECTION_COMPLETE_PROVISIONAL' if through==2100 else 'ENSEMBLE_MEMBER_PROJECTION_CHECKPOINT_PROVISIONAL'
    atomic_json(out/'report.json',dict(status=status,model=model,scenario=scenario,through=through,days=len(days),forcing=forcing_sha,implementation=sha(Path(__file__)),blocks=blocks,balance=balance,outputs={n:sha(out/n) for n in names},limitations=['Block geometry and hydrological states continuously handed off; OGGM off-glacier hydro bucket is not carried because those fluxes are excluded.','Dynamic domain failures use finite-stock fixed geometry only within the stated cumulative origin area gate. Stocks, unmet melt and volume reclassification at block boundaries separately reported; a change of category is not physical ice loss.','Annual zero-stock extinction is irreversible; no mass discarded at transition.','Existing precipitation bias, persistent snow and static overlap/release assumptions remain provisional. No independent MODIS validation.']))
    terrain.archive(out,f'5min_ensemble_projection_{model.lower()}_{scenario}_review.zip',[(out/n,n) for n in ('report.json',*names)]+files); print(status,flush=True)


def run(model,scenario,through,jobs):
    _,root=ef.paths(model,scenario); out=root/'projection'; out.mkdir(parents=True,exist_ok=True); blocks=[]; active=None
    try:
        existing=read_json(out/'report.json') if (out/'report.json').exists() else {}
        require(existing.get('through',0)<=through,'A longer completed projection exists; do not overwrite its combined summary')
        fr,forcing_sha=forcing(model,scenario); mr,hand,manifest,prov=fp.references(); tr.local_audit(); from .setup_inputs import verify_static5
        verify_static5(fine.STATIC,read_json(ROOT/'config/spatial_5min_manifest.json'))
        previous=dict(kind='historical',period=[ref.START.year,2019],run_receipt=read_json(restart.OUT/'report.json')['replay']); prefix=(model,scenario)==PREFIX
        if prefix:
            previous=pilot_prefix(mr,manifest,prov,fr); blocks.append(previous)
        for block,rec in zip(ef.BLOCKS,fr['blocks']):
            if block[1]>through: break
            if prefix and block==(2020,2030): continue
            active=block; previous=block_run(model,scenario,block,rec,previous,forcing_sha,mr,manifest,prov,jobs); blocks.append(previous); atomic_json(out/'progress.json',dict(completed=blocks,through=through))
            # A durable result after every NEW coupled block; do not regress a
            # previously completed longer summary during cache reauthentication.
            if block[1]>existing.get('through',0): combine(model,scenario,blocks,block[1],forcing_sha)
        if not blocks or blocks[-1]['period'][1]!=through: raise RuntimeError('Requested endpoint not completed')
        if (prefix and through==2030) or existing.get('through',0)==through: combine(model,scenario,blocks,through,forcing_sha)
        (out/'failure.json').unlink(missing_ok=True)
    except Exception as exc:
        atomic_json(out/'failure.json',dict(status='ENSEMBLE_MEMBER_PROJECTION_BLOCKED',model=model,scenario=scenario,active_block=active,error=str(exc),error_class=type(exc).__name__,completed=blocks)); files=[(out/'failure.json','failure.json')]
        if active:
            _,folder=member_paths(model,scenario,active)
            for name in ('coverage.json','inventory.csv','area_gate.json','boundary_regression.csv','cwatm/run.log','cwatm/boundary_correction.json','cwatm/run_receipt.json','cwatm/plan.json','cwatm/transitions.csv','cwatm/transition_validation.json'):
                if (folder/name).is_file(): files.append((folder/name,name))
            files.extend((p,'groups/'+p.name) for p in (folder/'groups').glob('*.json'))
        terrain.archive(out,f'5min_ensemble_projection_{model.lower()}_{scenario}_blocked.zip',files); raise


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--model',choices=acq.MODELS,default=PREFIX[0]); p.add_argument('--scenario',choices=acq.SCENARIOS,default=PREFIX[1]); p.add_argument('--through',type=int,choices=[b[1] for b in ef.BLOCKS],default=2100); p.add_argument('--jobs',default='auto'); p.add_argument('--worker'); p.add_argument('--block',choices=[label(b) for b in ef.BLOCKS]); args=p.parse_args()
    if args.worker:
        require(args.block,'Worker needs a block'); worker(args.model,args.scenario,tuple(map(int,args.block.split('_'))),args.worker); return
    require(not args.block,'--block is internal; use --through'); lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB); run(args.model,args.scenario,args.through,args.jobs)

if __name__=='__main__': main()
