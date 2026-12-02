"""Experimental conservative changing-area adapter for pinned CWatM.

Fixed ordinary land-cover mix; no upstream edits or production mutations.
Only Hassanabad is replaced. No future or basin-wide claim is made.
"""
from __future__ import annotations
import argparse
import csv
import datetime as dt
import fcntl
import shutil
import subprocess
import sys
import time
from pathlib import Path
import numpy as np
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, read_csv, write_csv, atomic_json
from . import diagnostics as d, production as prod, refinement as ref, hydrology as hydro
from . import fine_historical as fine, transient as tr, coupling, terrain, parallel, snow

OUT = ROOT/'results/5min/glaciers/transient/coupling'
STRESS_END = dt.date(2006,12,31)
FILES = ('settings.ini','plan.json','budget_daily.csv','discharge_daily.csv','transitions.csv')
# Exact pre-dry-remap source; fixed case never calls remap_state.
PRE_DRY_IMPLEMENTATION = '1aefa93612b3f5616eb8d000741ef7d43855ce7d9136d658da94331ae878e497'
# Last dry-exposure adapter: fixed/stress never perform a flux replacement.
PRE_FLUX_IMPLEMENTATION = '776d7b7ea90f51c31729ba1cba086b65b2faa797e7b0daa177c34d83f95b25e6'
TRANSITION_FIELDS = ['date','row','col','index','old_glacier_fraction','new_glacier_fraction','cell_area_m2','groundwater_exchange_m3','absolute_layer_exchange_m3','soil_residual_deficit_m3','residual_m3']+[k+'_change_m3' for k in (*d.LAND_STORE,'channel')]


def remap_depth(depth, old_land, new_land):
    """Preserve extensive water in affected cells, leaving all others untouched."""
    old_land, new_land = np.asarray(old_land,float), np.asarray(new_land,float)
    x = np.asarray(depth,float)
    require(old_land.shape == new_land.shape and x.shape[-1:] == old_land.shape, 'Storage shape mismatch')
    require(np.isfinite(x).all() and (x>=-1e-10).all(), 'Invalid water storage')
    changed=old_land!=new_land
    require((old_land[changed]>0).all() and (new_land[changed]>0).all(), 'Zero land area transition unsupported')
    ratio=np.ones_like(old_land); ratio[changed]=old_land[changed]/new_land[changed]
    return x*ratio


def bounded_soil(depth, lower, upper, weights, old_land, new_land):
    """Conserve stored water; cap saturation, never fill to residual moisture.

    Residual moisture limits extractable water in the pinned CWatM soil
    solver, not the minimum admissible actual stock. Dry exposed terrain
    may initially have a deficit; incoming water can replenish it.
    """
    original=np.asarray(depth,float); x=remap_depth(original,old_land,new_land)
    lower,upper,weights=map(lambda a:np.asarray(a,float),(lower,upper,weights))
    require(original.shape==lower.shape==upper.shape==weights.shape, 'Soil array shape mismatch')
    active=(weights>0)&(old_land!=new_land)[None,:]
    require(np.isfinite(lower).all() and np.isfinite(upper).all() and (lower<=upper).all(), 'Invalid soil bounds')
    y=np.where(active,np.minimum(x,upper),x)
    # Inactive classes carry no water; their numerical state need not be remapped.
    y=np.where(weights>0,y,original)
    exchange=np.sum((x-y)*weights,axis=0)*new_land
    deficit=np.sum(np.where(active,np.maximum(lower-y,0)*weights,0),axis=0)*new_land
    return y,exchange,deficit


def cell_stores(v,a,land):
    return {**{k:d.field(v,n,a.shape)*land for k,n in d.LAND_STORE.items()},
            'channel':d.field(v,'channelStorage',a.shape).copy()}


def remap_state(v,target):
    """Conservative dry-exposure hypothesis; excess soil water enters groundwater.

    Below-residual soil moisture is recorded, not filled by forced withdrawal.
    This is a numerical sensitivity experiment, not observed forefield physics.
    """
    a,old=d.areas(v); target=np.asarray(target,float)
    require(target.shape==a.shape and np.isfinite(target).all() and ((target>=0)&(target<=1)).all(),'Invalid target cover')
    new=a*(1-target); changed=old!=new
    if not changed.any(): return []
    before=cell_stores(v,a,old)
    fractions=np.asarray(v.fracVegCover,float).copy()
    require(fractions.shape==(6,len(a)) and np.isfinite(fractions).all() and (fractions>=-1e-9).all() and np.allclose(fractions.sum(axis=0),1,atol=1e-6,rtol=0),'Invalid fixed land-cover mix')
    require(np.all(fractions[2:4]==0),'Irrigation fractions unsupported')
    bands=remap_depth(v.SnowCoverS,old,new)
    interception=remap_depth(v.interceptStor,old,new)
    queue=remap_depth(v.runoff_conc,old,new)
    concentration=remap_depth(v.gridcell_storage,old,new)
    gw=remap_depth(v.storGroundwater,old,new)
    adjusted={}; transfer=np.zeros_like(a); abs_transfer=np.zeros_like(a); deficit=np.zeros_like(a)
    for i in (1,2,3):
        name='w'+str(i)
        z,ex,de=bounded_soil(getattr(v,name),getattr(v,'wres'+str(i)),getattr(v,'ws'+str(i)),fractions[:4],old,new)
        adjusted[name]=z; transfer+=ex; abs_transfer+=abs(ex); deficit+=de
    gw[changed]+=transfer[changed]/new[changed]
    require(np.isfinite(gw).all() and (gw[changed]>=0).all() and (transfer>=0).all(),'Invalid groundwater or saturation transfer')
    # Rebuild aggregate stocks from their actual primitive states, not by scaling
    # totalSto independently. The topwater fraction is zero with irrigation off.
    require(np.all(fractions[2]==0),'Paddy storage unsupported')
    snowcover=bands.sum(axis=0)/float(v.numberSnowLayersFloat)
    sum_intercept=(fractions*interception).sum(axis=0)
    sums={k:(fractions[:4]*z).sum(axis=0) for k,z in adjusted.items()}
    soil=sums['w1']+sums['w2']+sums['w3']
    total=snowcover+sum_intercept+soil
    after_proposed=dict(snow=snowcover*new,soil=soil*new,interception=sum_intercept*new,
                        land=total*new,groundwater=gw*new,concentration=concentration*new,channel=before['channel'])
    keys=('land','groundwater','concentration','channel')
    residual=sum(after_proposed[k]-before[k] for k in keys)
    require(np.allclose(residual[changed],0,rtol=0,atol=.01),'Per-cell transition water balance failed')
    # Commit only after every proposed change has passed. Preserve untouched cells
    # bit-for-bit, including derived aggregates and zero-area classes.
    def put(name,values):
        z=np.asarray(getattr(v,name)).copy(); z[...,changed]=np.asarray(values)[...,changed]; setattr(v,name,z)
    for i in range(len(v.SnowCoverS)):
        v.SnowCoverS[i][changed]=bands[i,changed]
    for name,value in [('interceptStor',interception),('runoff_conc',queue),('gridcell_storage',concentration),('storGroundwater',gw),('SnowCover',snowcover),('sum_interceptStor',sum_intercept),('sum_soil',soil),('totalSto',total),*adjusted.items(),*[(f'sum_{k}',z) for k,z in sums.items()]]:
        put(name,value)
    put('readAvlStorGroundwater',np.maximum(0,gw-1e-5))
    v.fracGlacierCover=target.copy(); v.areaGlacier=a*target
    a2,land2=d.areas(v); require(np.array_equal(a,a2) and np.array_equal(new,land2),'Area update failed')
    after=cell_stores(v,a,new)
    residual=sum(after[k]-before[k] for k in keys)
    require(np.allclose(residual,0,rtol=0,atol=.01),'Committed transition water balance failed')
    require(np.array_equal(fractions,v.fracVegCover),'Ordinary land-cover mix changed')
    return [dict(index=int(i),old_glacier_fraction=float(1-old[i]/a[i]),new_glacier_fraction=float(target[i]),
                 cell_area_m2=float(a[i]),groundwater_exchange_m3=float(transfer[i]),absolute_layer_exchange_m3=float(abs_transfer[i]),
                 soil_residual_deficit_m3=float(deficit[i]),residual_m3=float(residual[i]),**{k+'_change_m3':float(after[k][i]-before[k][i]) for k in before}) for i in np.flatnonzero(changed)]


def replacement_flux(encoded, fixed, transient, label=''):
    """Remove the fixed contribution from a float32 aggregate, then add new flux.

    Monotonic IEEE rounding implies a nonnegative aggregate cannot encode below
    the rounded individual contribution. Only an indistinguishable zero
    background is corrected; materially inconsistent inputs remain fatal.
    Returns (replacement volume, explicit encoding correction in m3).
    """
    encoded,fixed,transient=map(float,(encoded,fixed,transient))
    require(np.isfinite([encoded,fixed,transient]).all() and min(encoded,fixed,transient)>=0,
            'Invalid replacement input: '+label)
    require(encoded==float(np.float32(encoded)), 'Expected float32 aggregate encoding: '+label)
    rounded=float(np.float32(fixed))
    require(np.isfinite(rounded) and encoded>=rounded,
            f'Aggregate smaller than rounded fixed glacier input: {label}; aggregate={encoded:.17g}, fixed={fixed:.17g}, rounded={rounded:.17g}')
    background=encoded-fixed
    correction=0.
    if background<0:
        require(encoded==rounded,'Unexplained negative background: '+label)
        correction=-background; background=0.
    target=background+transient
    require(np.isfinite(target) and target>=0,'Invalid replacement target: '+label)
    return target,correction


def runtime():
    """Subprocess hook. CWatM modules and on-disk files remain unmodified."""
    sys.path.insert(0,str(ROOT/'cwatm/source'))
    from cwatm.cwatm_dynamic import CWATModel_dyn
    from cwatm.hydrological_modules.readmeteo import readmeteo
    from cwatm.management_modules.data_handling import dateVar,checkOption
    from cwatm.run_cwatm import parse_args,main
    import rasterio
    folder=Path(sys.argv[1]).resolve().parent; p=read_json(folder/'plan.json')
    days=ref.dates_between(ref.START,dt.date.fromisoformat(p['end'])); d.DAYS=days
    original=CWATModel_dyn.dynamic; meteo=readmeteo.dynamic
    base=np.array(p['cover'],float); cell_area=np.array(p['area'],float); coords=np.array(p['cells'],int)
    target=base.copy(); count=0; prior=None; fractions=None; writer=None
    schedule={k:np.array(v,float) for k,v in p['schedule'].items()}; release=p['release_index']; deltas=p['flux_delta']
    def read(self,*args,**kwargs):
        meteo(self,*args,**kwargs)
        day=str(days[count]); require(str(d.runtime_day(dateVar['currDate'],count))==day,'Meteo date mismatch')
        for key,k,change in zip(('melt','rain'),('GlacierMelt','GlacierRain'),deltas.get(day,[0.,0.])):
            values=np.asarray(getattr(self.var,k))
            encoded=p['release_base'][key][count]
            require(np.isclose(values[release],encoded,rtol=1e-10,atol=.01),'Runtime release-cell input differs: '+key+' '+day)
            if day in deltas:
                values=values.astype(float,copy=True)
                values[release]=p['flux_target'][day][0 if key=='melt' else 1]
                require(values[release]>=0 and np.isfinite(values).all(),'Negative replacement glacier flux: '+key+' '+day)
                require(np.isclose(values[release],encoded+change,rtol=1e-10,atol=.01),'Replacement input differs')
                setattr(self.var,k,values)
    affected=np.flatnonzero(np.any([x!=base for x in schedule.values()],axis=0)) if schedule else np.array([],dtype=int)
    with (folder/'budget_daily.csv').open('w',newline='') as f, (folder/'transitions.csv').open('w',newline='') as tf:
        tw=csv.DictWriter(tf,fieldnames=TRANSITION_FIELDS); tw.writeheader(); tf.flush()
        def step(model,*args,**kwargs):
            nonlocal count,prior,fractions,writer,target
            v=model.var; day=days[count]; a,land=d.areas(v)
            if count==0:
                for opt in ('includeIrrigation','includeWaterDemand','includeWaterBodies','inflow','usepySnowClim'):
                    require(not checkOption(opt),'Unsupported option: '+opt)
                require(not v.modflow and v.includeGlaciers and not v.dynamicLandcover and checkOption('includeRouting') and checkOption('includeRunoffConcentration'),'Unsupported runtime options')
                require(np.allclose(a,cell_area,rtol=1e-7,atol=.01) and np.array_equal(d.field(v,'fracGlacierCover',a.shape),base),'Initial runtime grid or cover differs')
                with rasterio.open(folder/'basin.tif') as ds:
                    m=ds.read(1,masked=True); rr,cc=np.where((~np.ma.getmaskarray(m))&(m.filled(0)>0)); x,y=ds.xy(rr,cc)
                    actual=np.column_stack((np.rint((90-np.array(y))*12-.5),np.rint((np.array(x)+180)*12-.5))).astype(int)
                require(np.array_equal(actual,coords),'Runtime compressed cell order differs')
                fractions=np.asarray(v.fracVegCover).copy()
            before=d.stores(v,a,land)
            if prior is not None:
                require(all(np.isclose(before[k],prior[k],rtol=1e-10,atol=.01) for k in before),'Storage discontinuity before transition')
            if str(day) in schedule:
                target=schedule[str(day)]
                for row in remap_state(v,target):
                    r,c=coords[row['index']]; tw.writerow(dict(date=str(day),row=int(r),col=int(c),**row))
                tf.flush()
            a,land=d.areas(v); adjusted=d.stores(v,a,land)
            require(abs(sum(adjusted[k]-before[k] for k in ('land','groundwater','concentration','channel')))<=.05,'Basin transition water balance failed')
            original(model,*args,**kwargs)
            if len(affected):
                for i in (1,2,3):
                    w=np.asarray(getattr(v,'w'+str(i)))[:,affected]; active=fractions[:4,affected]>0
                    require(np.isfinite(w[active]).all() and (w[active]>=-1e-10).all(),
                            f'Invalid active soil stock after {day}, layer {i}')
                gw=d.field(v,'storGroundwater',a.shape)[affected]
                require((gw>=-1e-10).all(),f'Negative groundwater after {day}')
            a2,land2=d.areas(v)
            require(np.array_equal(a,a2) and np.array_equal(land,land2) and np.array_equal(d.field(v,'fracGlacierCover',a.shape),target),'Runtime area overwritten')
            require(np.array_equal(fractions,v.fracVegCover),'Ordinary land-cover fractions changed')
            after=d.stores(v,a,land); prior=after
            d.runtime_day(dateVar['currDate'],count)
            row=d.budget(v,a,land,adjusted,after,day)
            # Include transition in true daily storage changes and catchment ledger.
            # Component residuals retain the post-remap process-only convention.
            for k in before:
                row[k+'_storage_start_m3']=before[k]; row[k+'_storage_change_m3']=after[k]-before[k]
            row['catchment_residual']-=sum(adjusted[k]-before[k] for k in ('land','groundwater','concentration','channel'))
            if writer is None:
                writer=csv.DictWriter(f,fieldnames=list(row)); writer.writeheader(); print('Dynamic coupling runtime initialized',len(a),'cells',flush=True)
            writer.writerow(row); count+=1
            if count%31==0: f.flush()
        CWATModel_dyn.dynamic=step; readmeteo.dynamic=read
        try:
            ini,args=parse_args(); main(ini,args)
        finally:
            CWATModel_dyn.dynamic=original; readmeteo.dynamic=meteo
    require(count==len(days),'Incomplete coupling run')


def command(folder):
    code='import sys; sys.path.insert(0, sys.argv.pop(1)); from karakoram.dynamic_coupling import runtime; runtime()'
    shell='set -e; export PYTHONPYCACHEPREFIX="$1/runtime/python-cache"; source "$1/miniforge3/etc/profile.d/conda.sh"; conda activate "$1/miniforge3/envs/cwatm_env"; cd "$1/cwatm/source"; exec python -c "$2" "$1" "$3"'
    return ['bash','-c',shell,'dynamic',str(ROOT),code,str(folder/'settings.ini')]


def allocation_arrays(allocations, index, area):
    """Read start-of-year areas for simulated years only, not terminal geometry.

    The pilot records the 2020 terminal area in annual.csv (2019 area_end_m2).
    It has no 2020 daily forcing or spatial allocation rows.
    """
    static=np.zeros_like(area, dtype=float); annual={}; seen={}; overlaps={}
    years=set(range(DAYS[0].year,DAYS[-1].year+1))
    for row in allocations:
        y=int(row['year']); cell=(int(row['row']),int(row['col']))
        require(y in years and cell in index,'Unexpected allocation year or cell')
        i=index[cell]; ov=float(row['static_overlap_m2']); a=float(row['provisional_dynamic_area_m2'])
        require(np.isfinite([ov,a]).all() and ov>0 and a>=0,'Invalid allocated area')
        require(i not in seen.setdefault(y,set()),'Duplicate allocation cell/year')
        seen[y].add(i)
        require(i not in overlaps or overlaps[i]==ov,'Static overlap changed between years')
        overlaps[i]=ov; static[i]=ov
        annual.setdefault(y,np.zeros_like(static))[i]=a
    require(set(annual)==years and len(overlaps)==6 and all(c==set(overlaps) for c in seen.values()),
            'Incomplete spatial allocation for 2005–2019 (expected six cells per year)')
    return static,annual


def inputs():
    from netCDF4 import Dataset
    from .glaciers import dates
    report=read_json(prod.OUT/'report.json'); summary=read_json(prod.OUT/'summary.json'); run=read_json(prod.OUT/'run/report.json')
    require(report['status']==summary['status']=='PRODUCTION_REFERENCE_MATCH' and all(summary['reference_match'].values()),'Run historical --require-reference-match first')
    require(set(report['outputs'])==set(prod.REPORT_FILES) and set(run['outputs'])==set(prod.RUN_FILES),'Incomplete frozen production manifest')
    prod.authenticate_inputs(prod.OUT,report['outputs']); prod.authenticate_inputs(prod.OUT/'run',run['outputs'])
    require(sha(prod.OUT/'run/report.json')==report['run_report_sha256'],'Production run report changed')
    replay=read_json(prod.REPLAY/'report.json'); require(replay['outputs']==prod.REFERENCE['replay_output_sha256'],'Replay differs from frozen validation')
    prod.authenticate_inputs(prod.REPLAY,replay['outputs'])
    p=read_json(tr.OUT/'report.json'); require(p['status']=='TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED' and p['rgi_id']==tr.GID and p['implementation_sha256']==sha(Path(tr.__file__)),'Missing or changed transient export')
    prod.authenticate_inputs(tr.OUT,p['output_sha256']); audit=tr.local_audit()
    require(audit==read_json(tr.OUT/'cwatm_audit.json'),'Pinned CWatM audit differs')
    require(sha(fine.PRODUCTION)==p['reference_sha256'],'Fixed glacier production report changed')
    entry=p['fixed_entry']; require(sha(ROOT/entry['source_directory']/'daily.csv')==entry['daily_sha256'],'Fixed glacier series changed')
    g=fine.grid(); order=np.lexsort((g['ij'][:,1],g['ij'][:,0])); cells=g['ij'][order]; area=g['area'][order]; index={tuple(x):i for i,x in enumerate(cells)}
    year=fine.landcover_year()
    with Dataset(prod.REPLAY/coupling.NAMES['cover']) as ds:
        ys=[x.year for x in dates(ds['time'])]; cover=fine.numeric(ds['on_area'][ys.index(year)])[cells[:,0],cells[:,1]]
    require(sha(fine.MAPS/'report.json')==prod.REFERENCE['terrain_provenance']['frozen']['glacier'],'Original glacier forcing report changed')
    require(sha(fine.MAPS/'manifest.csv')==read_json(fine.MAPS/'report.json')['outputs']['manifest.csv'],'Original glacier manifest changed')
    manifest,=[r for r in read_csv(fine.MAPS/'manifest.csv') if r['rgi_id']==tr.GID]
    release=(int(manifest['release_row']),int(manifest['release_col'])); require(list(release)==p['release_row_col'],'Release cell differs')
    fraction=float(manifest['overlap_fraction']); require(np.isclose(fraction,p['overlap_fraction'],rtol=0,atol=1e-12),'Overlap fraction differs')
    daily=read_csv(tr.OUT/'daily.csv'); fixed=read_csv(ROOT/entry['source_directory']/'daily.csv')
    require([r['date'] for r in daily]==[r['date'] for r in fixed]==[str(x) for x in DAYS],'Pilot dates differ')
    delta={}; expected={}; targets={}; correction_summary={}
    for row,old in zip(daily,fixed):
        a=np.array([float(old['total_melt_m3']),float(old['rain_m3'])]); b=np.array([float(row['provisional_basin_melt_m3']),float(row['provisional_basin_rain_m3'])])
        require(np.array_equal(a,[float(row['fixed_melt_m3']),float(row['fixed_rain_m3'])]) and (b>=0).all(),'Pilot fixed/dynamic flux mismatch')
        require(np.isfinite(a).all() and (a>=-1e-8).all() and np.isfinite(b).all(),'Invalid individual glacier flux')
    # Authenticate the original encoded release-cell input. Only this cell is altered.
    for j,key in enumerate(('melt','rain')):
        with Dataset(prod.REPLAY/coupling.NAMES[key]) as ds:
            t=dates(ds['time']); require(t==ref.dates_between(ref.START,hydro.LAST),'Replay flux dates differ')
            variable=ds[coupling.VARIABLES[key]]
            require(variable.dtype==np.dtype('float32'),'Unexpected aggregate flux encoding: '+key)
            a=fine.numeric(variable[:,release[0]-g['r0'],release[1]-g['c0']])
        expected[key]=a.tolist()
        npre=len(a)-len(daily); require(npre>=0,'Invalid replay length')
        corrections=[]
        for i,(row,old) in enumerate(zip(daily,fixed)):
            day=row['date']; source=max(0.,float(old['total_melt_m3' if key=='melt' else 'rain_m3']))*fraction
            transient=float(row['provisional_basin_'+key+'_m3']); encoded=float(a[npre+i])
            target,correction=replacement_flux(encoded,source,transient,key+' '+day)
            targets.setdefault(day,[]).append(target); delta.setdefault(day,[]).append(target-encoded)
            if correction: corrections.append(dict(date=day,correction_m3=correction))
        correction_summary[key]=dict(days=len(corrections),total_m3=sum(r['correction_m3'] for r in corrections),maximum_m3=max([r['correction_m3'] for r in corrections] or [0.]),records=corrections)
    print('Release-cell float32 correction:',{k:{n:v for n,v in r.items() if n!='records'} for k,r in correction_summary.items()},flush=True)
    static,annual=allocation_arrays(read_csv(tr.OUT/'area_allocation.csv'),index,area)
    require(np.all(static<=cover*area+10.),'Pilot area exceeds original aggregate cover')
    # Unchanged background glaciers, fixed area weights; preserve base bits in other cells.
    schedule={f'{y}-01-01':(cover+(annual[y]-static)/area).tolist() for y in range(2005,2020)}
    for x in schedule.values(): require(np.all((np.array(x)>=0)&(np.array(x)<=1)),'Pilot area exceeds cell capacity')
    # Synthetic ±25% of Hassanabad original overlap, bounded by available cell land.
    amplitude=np.minimum(.25*static/area,.25*(1-cover)); require(amplitude.sum()>0,'No stress-test area')
    stress={'2005-01-01':(cover-amplitude).tolist(),'2006-01-01':(cover+amplitude).tolist()}
    affected=np.flatnonzero(static>0)
    pr_path,_,_=next((prod.REPLAY/n,v,annual) for n,(_,v,annual) in ref.replay_sources().items() if v=='pr')
    with Dataset(pr_path) as ds:
        require(dates(ds['time'])==ref.dates_between(ref.START,hydro.LAST),'Replay precipitation dates differ')
        precipitation=np.column_stack([fine.numeric(ds['pr'][:,cells[i,0]-g['r0'],cells[i,1]-g['c0']]) for i in affected])*float(prod.PARAMS['precipitation_coversion'])
    shared=dict(cover=cover.tolist(),area=area.tolist(),cells=cells.tolist(),release_index=index[release],release_base=expected)
    plans={ 'fixed':dict(**shared,end=str(hydro.LAST),schedule={},flux_delta={}),
            'stress':dict(**shared,end=str(STRESS_END),schedule=stress,flux_delta={}),
            'hassanabad':dict(**shared,end=str(hydro.LAST),schedule=schedule,flux_delta=delta,flux_target=targets,flux_encoding_correction=correction_summary)}
    baseline=d.validate_rows(read_csv(prod.OUT/'run/budget_daily.csv'),ref.dates_between(ref.START,hydro.LAST))
    ev=[r for r in baseline if r['date']>=str(hydro.FIRST)]
    require({'end_of_day_m3s':prod.series_digest([r['outlet_end_m3s'] for r in ev]),'daily_mean_m3s':prod.series_digest([r['outlet_m3']/d.SEC for r in ev])}==prod.REFERENCE['daily_series_sha256'],'Frozen production daily reference changed')
    from .setup_inputs import verify_static5
    verify_static5(fine.STATIC,read_json(ROOT/'config/spatial_5min_manifest.json'))
    for plan in plans.values():
        target=cover.copy(); p_delta=[]; expected_area=[]
        for i,day in enumerate(ref.dates_between(ref.START,dt.date.fromisoformat(plan['end']))):
            if str(day) in plan['schedule']: target=np.array(plan['schedule'][str(day)])
            p_delta.append(float(np.dot(precipitation[i],(cover-target)[affected]*area[affected])))
            expected_area.append(float(np.dot(1-target,area)))
        plan['precipitation_delta_m3']=p_delta; plan['non_glacier_area_m2']=expected_area
    provenance=dict(production_report=sha(prod.OUT/'report.json'),production_run=sha(prod.OUT/'run/report.json'),replay_report=sha(prod.REPLAY/'report.json'),pilot=sha(tr.OUT/'report.json'),implementation=sha(Path(__file__)),cwatm_revision=CONFIG['cwatm_revision'])
    return plans,baseline,year,provenance


def fixed_cache_compatible(name,plan,recorded,expected):
    """Only known no-replacement implementations can reuse authenticated cases."""
    if plan['flux_delta']: return False
    allowed=(PRE_DRY_IMPLEMENTATION,PRE_FLUX_IMPLEMENTATION) if name=='fixed' and not plan['schedule'] else (PRE_FLUX_IMPLEMENTATION,) if name=='stress' else ()
    return any(recorded==dict(expected,implementation=h) for h in allowed)


def validate_case(name,p,folder,days,baseline,end):
    """Apply the same scientific gates to completed and newly run cases."""
    rows=d.validate_rows(read_csv(folder/'budget_daily.csv'),days); transitions=read_csv(folder/'transitions.csv')
    require(all(abs(float(r['residual_m3']))<=.01 and float(r['soil_residual_deficit_m3'])>=0 and float(r['groundwater_exchange_m3'])>=0 for r in transitions),'Cell transition closure or soil exchange failed')
    q=hydro.read_discharge(folder/'discharge_daily.csv',hydro.dates_through(end))
    ev=[r for r in rows if r['date']>=str(hydro.FIRST)]; require(np.allclose(q,[r['outlet_end_m3s'] for r in ev],rtol=1e-5,atol=.05),'Outlet file mismatch')
    for i,r in enumerate(rows):
        a=baseline[i]; delta=p['flux_delta'].get(r['date'],[0.,0.])
        require(np.isclose(r['precipitation'],a['precipitation']+p['precipitation_delta_m3'][i],rtol=2e-6,atol=.05),'Runtime land precipitation differs')
        require(np.isclose(r['non_glacier_area_m2'],p['non_glacier_area_m2'][i],rtol=1e-7,atol=.05),'Runtime land area differs')
        require(np.allclose([r['glacier_melt'],r['glacier_rain']],[a['glacier_melt']+delta[0],a['glacier_rain']+delta[1]],rtol=1e-10,atol=.01),'Basin glacier replacement volume differs')
    if name=='fixed':
        require(not transitions and all(r==a for r,a in zip(rows,baseline)),'Constant-fraction regression differs from v0.2.5')
    else:
        require(transitions and {r['date'] for r in transitions}==set(p['schedule']),'Missing annual area transition')
        if name=='stress':
            require(all(float(r['new_glacier_fraction'])<float(r['old_glacier_fraction']) for r in transitions if r['date']=='2005-01-01') and all(float(r['new_glacier_fraction'])>float(r['old_glacier_fraction']) for r in transitions if r['date']=='2006-01-01'),'Stress test did not exercise both directions')
    balance=snow.balance_checks(rows)
    return rows,transitions,balance


def run_case(name,p,baseline,year,provenance):
    folder=OUT/name; end=dt.date.fromisoformat(p['end']); days=ref.dates_between(ref.START,end)
    settings=hydro.replace_setting(prod.settings(folder,year),'StepEnd',end.strftime('%d/%m/%Y'))
    if (folder/'report.json').is_file():
        r=read_json(folder/'report.json'); old_fixed=fixed_cache_compatible(name,p,r['provenance'],provenance)
        require((r['provenance']==provenance or old_fixed) and read_json(folder/'plan.json')==p and (folder/'settings.ini').read_text()==settings,'Cached case differs; archive it before rerunning')
        require(r['status']=='PASSED' and r['case']==name and r['days']==len(days) and set(r['outputs'])==set(FILES),'Invalid cached case manifest')
        prod.authenticate_inputs(folder,r['outputs'])
        rows,transitions,balance=validate_case(name,p,folder,days,baseline,end)
        require(r['transition_cells']==len(transitions),'Cached transition count differs')
        print('Reusing verified '+name+' case (original provenance retained)',flush=True)
        return r
    if folder.exists():
        failed=folder.with_name(name+'.failed'); shutil.rmtree(failed,ignore_errors=True); folder.rename(failed)
    folder.mkdir(); atomic_json(folder/'plan.json',p); (folder/'settings.ini').write_text(settings)
    print('Running',name,'log:',folder/'run.log',flush=True); start=time.monotonic()
    with (folder/'run.log').open('w') as log:
        rc=subprocess.run(command(folder),cwd=ROOT,stdout=log,stderr=subprocess.STDOUT,env=parallel.child_env()).returncode
    require(rc==0,'Coupling run failed: '+str(folder/'run.log'))
    rows,transitions,balance=validate_case(name,p,folder,days,baseline,end)
    result=dict(status='PASSED',case=name,days=len(rows),provenance=provenance,outputs={n:sha(folder/n) for n in FILES},transition_cells=len(transitions),maximum_transition_residual_m3=max([abs(float(r['residual_m3'])) for r in transitions] or [0.]),elapsed_seconds=time.monotonic()-start,balance=balance,maximum_transition_soil_residual_deficit_m3=max([float(r['soil_residual_deficit_m3']) for r in transitions] or [0.]))
    if name=='hassanabad': result['flux_encoding_correction']=p['flux_encoding_correction']
    atomic_json(folder/'report.json',result); shutil.rmtree(folder.with_name(name+'.failed'),ignore_errors=True)
    return result


def compare_hassanabad(baseline):
    """Paired daily discharge and both observation-based conventions; private archive."""
    from .final_validation import observed_series, period_metrics, METRICS
    dates,obs=observed_series()
    days=ref.dates_between(ref.START,hydro.LAST)
    actual=d.validate_rows(read_csv(OUT/'hassanabad/budget_daily.csv'),days)
    base=[r for r in baseline if r['date']>=str(hydro.FIRST)]
    rows=[r for r in actual if r['date']>=str(hydro.FIRST)]
    require([r['date'] for r in base]==[r['date'] for r in rows]==[str(x) for x in dates],'Discharge comparison date mismatch')
    series={'fixed':{'end_of_day':np.array([r['outlet_end_m3s'] for r in base]),'daily_mean':np.array([r['outlet_m3']/d.SEC for r in base])},'hassanabad':{'end_of_day':np.array([r['outlet_end_m3s'] for r in rows]),'daily_mean':np.array([r['outlet_m3']/d.SEC for r in rows])}}
    write_csv(OUT/'comparison_daily.csv',[dict(date=str(day),observed_m3s=float(obs[i]),**{case+'_'+k+'_m3s':float(v[i]) for case,conventions in series.items() for k,v in conventions.items()}) for i,day in enumerate(dates)])
    cal=np.array([day<=hydro.CALIBRATION_END for day in dates]); scores=[]
    for period,mask in [('calibration',cal),('validation',~cal),('full',np.ones(len(cal),dtype=bool))]:
        ds=[day for day,keep in zip(dates,mask) if keep]
        for case,conventions in series.items():
            for k,v in conventions.items():
                m=period_metrics(v[mask],obs[mask],ds)
                scores.append(dict(case=case,period=period,discharge_definition=k,**{n:m[n] for n in METRICS}))
    write_csv(OUT/'comparison_scores.csv',scores)
    return [(OUT/n,n) for n in ('comparison_daily.csv','comparison_scores.csv')]


def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--jobs',default='auto'); parser.add_argument('--pilot-only',action='store_true'); args=parser.parse_args()
    OUT.mkdir(parents=True,exist_ok=True); lock=ROOT/'results/diagnostics/.diagnostics.lock'; lock.parent.mkdir(parents=True,exist_ok=True)
    with lock.open('a') as f:
        fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        plans,baseline,year,provenance=inputs()
        worker=lambda n,p:run_case(n,p,baseline,year,provenance)
        reports=parallel.run_batch({k:plans[k] for k in ('fixed','stress')},worker,parallel.plan(args.jobs,2))
        if not args.pilot_only: reports['hassanabad']=worker('hassanabad',plans['hassanabad'])
        status='DYNAMIC_COUPLING_PILOT_COMPLETE_PROVISIONAL' if 'hassanabad' in reports else 'DYNAMIC_COUPLING_STRESS_GATE_COMPLETE'
        atomic_json(OUT/'summary.json',dict(status=status,cases=reports,limitations=['Fixed normalized non-glacier land-cover proportions','Dry-exposure conservative redistribution; saturation excess to local groundwater; below-residual soil storage explicitly recorded; not observed retreat hydrology','Only Hassanabad replaced; synthetic spin-up retains original geometry and flux','Static overlap weights; no terminus verification','No basin-wide or future approval']))
        files=[(OUT/'summary.json','summary.json')]
        if 'hassanabad' in reports: files.extend(compare_hassanabad(baseline))
        for k in reports:
            files.extend((OUT/k/n,k+'/'+n) for n in ('report.json','budget_daily.csv','transitions.csv'))
        terrain.archive(OUT,'5min_dynamic_coupling_review.zip',files); print(status,flush=True)

if __name__=='__main__': main()
