"""Provisional 5-minute historical pipeline; never writes to the 30-minute baseline.

Conservative meteorological remapping, overlap-scaled glacier fluxes, a checked
CWatM pilot, calibration-only parameter selection, holdout evaluation and plots.
Run sequentially to bound memory. All reusable stages authenticate their inputs
and outputs. Scientific limitations are retained in the final report.
"""
from __future__ import annotations
import argparse
from collections import defaultdict
from contextlib import contextmanager, ExitStack
import datetime as dt
import hashlib
import inspect
import math
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path
import numpy as np
from .common import ROOT, CONFIG, CLIMATE, OBS, DAYS, require, sha, read_json, atomic_json, read_csv, write_csv
from . import prepare_climate as climate, hydrology as hydro

FINE = ROOT/'data/processed/5min'
STATIC = ROOT/'data/cwatm/spatial/5min'
ROUTING = FINE/'routing'
BASIN = FINE/'basin'
METEO = FINE/'climate'
MAPS = FINE/'glacier_forcing'
RESULTS = ROOT/'results/5min/hydrology'
PRODUCTION = ROOT/'results/5min/glaciers/historical/production_report.json'
NATIVE = CLIMATE/'native_025deg/era5_daily_2005_2019.nc'
N = len(DAYS)
OUTLET = (660,3034)
CHUNK = 31


def numeric(v):
    a = np.ma.asarray(v)
    require(not np.ma.getmaskarray(a).any() and np.isfinite(a).all(), 'Invalid or masked input')
    return np.asarray(a, dtype=np.float64)


def overlap_weights(src, dst, latitude=False):
    """Spherical area overlap, with explicit source and destination cell widths."""
    src, dst = np.asarray(src,float), np.asarray(dst,float)
    require(len(src)>1 and len(dst)>1, 'Grid must contain at least two coordinates')
    sw, dw = abs(src[1]-src[0]), abs(dst[1]-dst[0])
    require(np.allclose(abs(np.diff(src)),sw,atol=1e-9,rtol=0) and np.allclose(abs(np.diff(dst)),dw,atol=1e-9,rtol=0), 'Nonuniform grid')
    lo = np.maximum(dst[:,None]-dw/2,src[None,:]-sw/2)
    hi = np.minimum(dst[:,None]+dw/2,src[None,:]+sw/2)
    if latitude:
        w = np.where(hi>lo,np.sin(np.deg2rad(hi))-np.sin(np.deg2rad(lo)),0.)
        den = np.sin(np.deg2rad(dst+dw/2))-np.sin(np.deg2rad(dst-dw/2))
    else:
        w = np.maximum(hi-lo,0.)
        den = np.full(len(dst),dw)
    w = w/den[:,None]
    require(np.allclose(w.sum(axis=1),1.,atol=1e-9,rtol=0), 'Fine climate grid not fully covered by native ERA5')
    return w


def grid():
    from netCDF4 import Dataset
    r = read_json(ROUTING/'report.json')
    for path,digest in r['source_sha256'].items():
        require(sha(ROOT/path)==digest, 'Original routing input changed: '+path)
    for name,digest in r['outputs'].items():
        require(sha(ROUTING/name)==digest, 'Routing output changed: '+name)
    require(r['outlet']==list(OUTLET), 'Unexpected outlet')
    cells = read_csv(ROUTING/'cells.csv')
    ij = np.array([(int(x['row']),int(x['col'])) for x in cells])
    area = np.array([float(x['cell_area_km2'])*1e6 for x in cells])
    require(len(cells)==2325 and len(set(map(tuple,ij)))==2325 and (area>0).all() and abs(area.sum()/1e6-r['retained_km2'])<.001, 'Fine cells inconsistent')
    # One-cell halo keeps CWatM glacier reads on the cutcheck=True path.
    r0,c0 = ij.min(axis=0)-1
    r1,c1 = ij.max(axis=0)+2
    with Dataset(ROUTING/'mask.nc') as ds:
        glat,glon=numeric(ds['lat'][:]),numeric(ds['lon'][:])
        raw=numeric(ds['mask'][:]); require(np.isin(raw,[0,1]).all(),'Nonbinary mask')
        full=raw.astype(bool)
    require(full.shape==(1800,4320) and full.sum()==len(ij) and full[ij[:,0],ij[:,1]].all(), 'Mask mismatch')
    lat,lon=glat[r0:r1],glon[c0:c1]
    require(np.allclose(lat[ij[:,0]-r0],[float(x['latitude']) for x in cells],atol=1e-8,rtol=0) and np.allclose(lon[ij[:,1]-c0],[float(x['longitude']) for x in cells],atol=1e-8,rtol=0),'Cell coordinate mismatch')
    return dict(ij=ij,area=area,glat=glat,glon=glon,lat=lat,lon=lon,r0=int(r0),c0=int(c0),y=ij[:,0]-r0,x=ij[:,1]-c0)


def fingerprint(*functions):
    """Scope cache invalidation to relevant stage code, not unrelated plotting edits."""
    return hashlib.sha256('\n'.join(inspect.getsource(f) for f in functions).encode()).hexdigest()


def checkpoint(folder, inputs):
    if not folder.exists(): return None
    report=read_json(folder/'report.json')
    require(report['inputs']==inputs, f'{folder}: inputs changed; archive this derived directory before rebuilding')
    for name,digest in report['outputs'].items():
        require(sha(folder/name)==digest, f'{folder}: output checksum mismatch: {name}')
    print('Verified cached stage:',folder,flush=True)
    return report


@contextmanager
def staging(folder):
    folder.parent.mkdir(parents=True,exist_ok=True)
    stage=Path(tempfile.mkdtemp(prefix='.'+folder.name+'-',dir=folder.parent))
    try:
        yield stage
        require(not folder.exists(), f'Destination appeared: {folder}')
        stage.rename(folder)
    finally:
        if stage.exists(): shutil.rmtree(stage)


def finish(stage, inputs, **report):
    atomic_json(stage/'report.json',dict(inputs=inputs,outputs={p.name:sha(p) for p in stage.iterdir() if p.is_file()},**report))


def climate_inputs():
    expected=read_json(CLIMATE/'conversion_report.json')['output_sha256']['native_025deg/'+NATIVE.name]
    require(sha(NATIVE)==expected,'Native ERA5 checksum mismatch')
    return dict(native=expected,routing=sha(ROUTING/'report.json'),implementation=fingerprint(climate_stage,grid,numeric,overlap_weights,climate.create_nc))


def climate_stage(g):
    from netCDF4 import Dataset
    from .glaciers import dates
    inputs=climate_inputs()
    if checkpoint(METEO,inputs): return
    with staging(METEO) as stage, Dataset(NATIVE) as src, ExitStack() as stack:
        require(dates(src['time'])==DAYS,'Native date mismatch')
        wy=overlap_weights(numeric(src['lat'][:]),g['lat'],True)
        wx=overlap_weights(numeric(src['lon'][:]),g['lon'])
        dest={v:stack.enter_context(climate.create_nc(stage/f'era5_{v}_daily_2005_2019.nc',g['lat'],g['lon'],[v])) for v in climate.META}
        stats={v:[float('inf'),-float('inf')] for v in dest}
        basin_series={'pr':[], 'tas':[]}; area_weights=g['area']/g['area'].sum()
        for i in range(0,N,CHUNK):
            sl=slice(i,min(i+CHUNK,N)); temps={}
            for v,d in dest.items():
                require(src[v].units==climate.META[v][0],f'Native units: {v}')
                a=numeric(src[v][sl]); b=wy @ a @ wx.T
                require(np.isfinite(b).all(),f'Nonfinite remap {v}')
                if v in ('pr','rsds','rlds','sfcwind','huss'): require(b.min()>=0,f'Negative remap {v}')
                if v in ('tasmin','tas','tasmax'): temps[v]=b
                d['time'][sl]=src['time'][sl]
                require(d['time'].units==src['time'].units and d['time'].calendar==src['time'].calendar,'Native time metadata mismatch')
                d[v][sl]=b
                if v in basin_series: basin_series[v].extend((b[:,g['y'],g['x']] @ area_weights).tolist())
                stats[v]=[min(stats[v][0],float(b.min())),max(stats[v][1],float(b.max()))]
            require(np.all(temps['tasmin']<=temps['tas']+1e-4) and np.all(temps['tas']<=temps['tasmax']+1e-4),'Temperature ordering')
            if i% (CHUNK*12)==0: print('Fine climate days:',i, '/',N,flush=True)
        stack.close()
        for v in dest:
            with Dataset(stage/f'era5_{v}_daily_2005_2019.nc') as d:
                require(dates(d['time'])==DAYS and np.array_equal(d['lat'][:],g['lat']) and np.array_equal(d['lon'][:],g['lon']),'Fine climate readback mismatch')
                for i in range(0,N,CHUNK): numeric(d[v][i:i+CHUNK])
        monthly={}
        for date,pr,tas in zip(DAYS,basin_series['pr'],basin_series['tas']):
            m=monthly.setdefault(date.strftime('%Y-%m'),dict(days=0,precipitation_mm=0.,temperature_sum_C=0.))
            m['days']+=1; m['precipitation_mm']+=pr*86400; m['temperature_sum_C']+=tas-273.15
        for m in monthly.values(): m['temperature_mean_C']=m.pop('temperature_sum_C')/m['days']
        finish(stage,inputs,status='FINE_CLIMATE_PREPARED',days=N,shape=[len(g['lat']),len(g['lon'])],ranges=stats,monthly_basin=monthly,method='Spherical overlap weighted daily ERA5 0.25-degree to 5-minute; no added meteorological information or orographic correction')


def glacier_inputs():
    from . import coupling as bridge
    return dict(production=sha(PRODUCTION),inventory=sha(BASIN/'report.json'),routing=sha(ROUTING/'report.json'),climate=sha(METEO/'report.json'),implementation=fingerprint(glacier_stage,grid,numeric,bridge.read_daily,bridge.route_candidate,bridge.close))


def glacier_stage(g):
    from netCDF4 import Dataset
    from . import coupling as bridge, fine_glaciers as fine, glaciers as legacy
    jobs={j['rgi_id']:j for j in fine.fine_jobs()}
    p=read_json(PRODUCTION)
    require(p['status'] in ('FINE_GLACIER_PRODUCTION_COMPLETE_PROVISIONAL','FINE_GLACIER_PRODUCTION_ACCEPTED_OMISSIONS_PROVISIONAL'),'Fine production not accepted')
    require(p['provenance']==fine.fine_provenance(sha(NATIVE)),'Fine production provenance mismatch')
    require(p['controller_sha256']==sha(Path(fine.__file__)),'Fine production controller changed')
    entries={e['rgi_id']:e for e in p['entries']}
    require(len(entries)==len(p['entries'])==len(jobs)==p['expected_glaciers'] and entries.keys()==jobs.keys() and p['not_processed_in_selection']==0,'Production IDs mismatch')
    bad={k for k,e in entries.items() if e['status']=='BLOCKED'}
    require(bad=={e['rgi_id'] for e in p['blocked_entries']}=={e['rgi_id'] for e in p.get('accepted_omissions',[])} and bad<=fine.KNOWN_OMISSIONS.keys(),'Unapproved omissions')
    missing=math.fsum(float(jobs[k]['polygon_overlap_besham_km2']) for k in bad)
    require(missing<=2.401 and p['completed']==len(jobs)-len(bad),'Missing area or count mismatch')
    require(p['coverage_percent']>=99.98,'Glacier coverage below accepted threshold')
    inputs=glacier_inputs()
    if checkpoint(MAPS,inputs): return
    by=defaultdict(list)
    for row in read_csv(BASIN/'overlap.csv'):
        by[row['rgi_id']].append((float(row['glacier_polygon_area_in_cell_m2']),int(row['grid_row']),int(row['grid_col'])))
    require(by.keys()==jobs.keys(),'Overlap membership mismatch')
    idx={tuple(rc):i for i,rc in enumerate(g['ij'])}
    melt=np.zeros((N,len(idx)),dtype='f8'); rain=np.zeros_like(melt)
    cover=np.zeros(len(idx)); scaled=np.zeros(2); manifest=[]
    for i,(gid,j) in enumerate(sorted(jobs.items()),1):
        if gid in bad: continue
        e=entries[gid]
        require(e['status'] in ('REUSED_30MIN','REUSED_5MIN','COMPUTED'),'Unknown production status')
        d=ROOT/e['source_directory']
        require(d in (fine.OUTPUT/gid,legacy.ROOT/legacy.OUT/gid),'Unexpected glacier source path')
        require(sha(d/'daily.csv')==e['daily_sha256'] and sha(d/'report.json')==e['report_sha256'],'Glacier output changed: '+gid)
        values=bridge.read_daily(d/'daily.csv'); totals=values.sum(axis=0)
        require(bridge.close(totals,[e['melt_m3'],e['rain_m3']]),'Glacier totals mismatch '+gid)
        ov=by[gid]; area=math.fsum(a for a,_,_ in ov)
        require(all(a>0 and (r,c) in idx for a,r,c in ov),'Invalid overlap '+gid)
        require(abs(area/1e6-float(j['polygon_overlap_besham_km2']))<=max(3e-5,2e-6*area/1e6),'Overlap mismatch '+gid)
        frac=min(1.,float(j['polygon_overlap_besham_km2'])/float(j['rgi_area_km2']))
        require(0<frac<=1,'Invalid overlap scaling')
        rc=bridge.route_candidate(j,by); k=idx[rc]
        melt[:,k]+=values[:,0]*frac; rain[:,k]+=values[:,1]*frac
        scaled+=totals*frac
        for a,r,c in ov: cover[idx[r,c]]+=a
        manifest.append(dict(rgi_id=gid,release_row=rc[0],release_col=rc[1],release_verified=False,overlap_fraction=frac,overlap_km2=area/1e6,scaled_melt_m3=float(totals[0]*frac),scaled_rain_m3=float(totals[1]*frac),daily_sha256=e['daily_sha256']))
        if i%500==0: print('Fine glacier aggregation:',i,'/',len(jobs),flush=True)
    require(bridge.close(scaled,[melt.sum(),rain.sum()]),'Glacier aggregation volume closure')
    require(np.all(cover<=g['area']*(1+1e-5)), 'Glacier cover exceeds cell area')
    cf=np.minimum(1.,cover/g['area'])
    require(abs(cover.sum()/1e6-p['completed_overlap_km2'])<.05,'Glacier area closure')
    with staging(MAPS) as stage:
        meteo=METEO/'era5_pr_daily_2005_2019.nc'
        with Dataset(meteo) as src:
            for key,a in [('melt',melt),('rain',rain)]:
                with Dataset(stage/bridge.NAMES[key],'w',format='NETCDF4') as dst:
                    for name in ('time','lat','lon'):
                        dst.createDimension(name,len(src[name])); v=dst.createVariable(name,'f8',(name,)); v.setncatts({k:src[name].getncattr(k) for k in src[name].ncattrs() if k!='_FillValue'}); v[:]=src[name][:]
                    v=dst.createVariable(bridge.VARIABLES[key],'f4',('time','lat','lon'),zlib=True,complevel=3,chunksizes=(CHUNK,len(g['lat']),len(g['lon'])))
                    v.units='m3 day-1'
                    for i in range(0,N,CHUNK):
                        block=a[i:i+CHUNK]; frame=np.zeros((len(block),len(g['lat']),len(g['lon'])),dtype='f4'); frame[:,g['y'],g['x']]=block; v[i:i+len(block)]=frame
                with Dataset(stage/bridge.NAMES[key]) as ds:
                    actual=0.
                    for i in range(0,N,CHUNK):
                        b=numeric(ds[bridge.VARIABLES[key]][i:i+CHUNK]); require(b.min()>=0 and np.allclose(b[:,g['y'],g['x']],a[i:i+CHUNK],rtol=1e-7,atol=.01),'Flux readback mismatch'); actual+=b.sum()
                    require(np.isclose(actual,a.sum(),rtol=1e-7,atol=1),'Export volume mismatch')
        # Land-cover reader may use a full grid. One annual frame at a time.
        with Dataset(stage/bridge.NAMES['cover'],'w',format='NETCDF4_CLASSIC') as ds:
            for name,vec in [('lat',g['glat']),('lon',g['glon'])]:
                ds.createDimension(name,len(vec)); v=ds.createVariable(name,'f8',(name,)); v[:]=vec; v.units='degrees_north' if name=='lat' else 'degrees_east'
            ds.createDimension('time',15); t=ds.createVariable('time','f8',('time',)); t.units='days since 2005-01-01 00:00:00'; t.calendar='standard'; t[:]=[(dt.date(y,1,1)-DAYS[0]).days for y in range(2005,2020)]
            v=ds.createVariable('on_area','f4',('time','lat','lon'),zlib=True,complevel=3,chunksizes=(1,180,360)); v.units='1'
            frame=np.zeros((1800,4320),'f4'); frame[g['ij'][:,0],g['ij'][:,1]]=cf
            for i in range(15): v[i]=frame
        with Dataset(stage/bridge.NAMES['cover']) as ds:
            for i in range(15): require(np.array_equal(numeric(ds['on_area'][i]),frame),'Cover readback mismatch')
        write_csv(stage/'manifest.csv',manifest)
        finish(stage,inputs,status='FINE_GLACIER_FORCING_PROVISIONAL',glaciers=len(manifest),missing_overlap_km2=missing,represented_overlap_km2=float(cover.sum()/1e6),exported_m3=dict(zip(('melt','rain'),map(float,scaled))),routing='Largest in-mask polygon overlap, not verified terminus; capped RGI overlap fraction; static glacier cover')


def landcover_year():
    from netCDF4 import Dataset,num2date
    with Dataset(STATIC/'landsurface/fractionLandcover.nc') as ds:
        t=ds['time']; years=[d.year for d in num2date(t[:],t.units,getattr(t,'calendar','standard'))]
    eligible=[y for y in years if 2005<=y<=2018]
    require(eligible,'No historical landcover year in 2005–2018; inspect archive')
    return max(eligible)


def settings(folder,end,params,year,pilot=False):
    text=(ROOT/'config/cwatm.ini.template').read_text().replace('@ROOT@',str(ROOT)).replace('@OUTPUT@',str(folder))
    old=str(ROOT/'data/cwatm/spatial/30min/cwatm_input_30min')
    oldextra=str(ROOT/'data/cwatm/spatial/30min/official_CWatM_Earth_30min')
    text=text.replace(old,str(STATIC)).replace(oldextra,str(STATIC)).replace('_30min.nc','_5min.nc')
    text=text.replace(str(CLIMATE/'cwatm_050deg'),str(METEO)).replace(str(ROOT/'data/processed/glacier_forcing'),str(MAPS))
    updates=dict(MaskMap='72.875 34.9583333333333',Gauges='72.875 34.9583333333333',Ldd=ROUTING/'ldd.nc',CellArea=STATIC/'landsurface/topo/cellarea.nc',relativeElevation=STATIC/'landsurface/topo/dzRel_5min_detrended.nc',fractionLandcover=STATIC/'landsurface/fractionLandcover.nc',fixLandcoverYear=year,StepEnd=end.strftime('%d/%m/%Y'),chanGrad=STATIC/'routing/kinematic/changradient.nc',chanMan=STATIC/'routing/kinematic/chanmanning.nc',chanLength=STATIC/'routing/kinematic/chanlength.nc',chanWidth=STATIC/'routing/kinematic/chanwidth.nc',chanDepth=STATIC/'routing/kinematic/chanheight.nc')
    # Archive has one hydraulic soil set, not distinct forest layers. Explicit choice.
    for name in ('KSat','alpha','lambda','thetas','thetar'):
        for layer in (1,2,3): updates['forest_'+name+str(layer)]=STATIC/f'soil/{name.lower()}{layer}_5min.nc'
    for key,value in {**updates,**params}.items(): text=hydro.replace_setting(text,key,value)
    if pilot: text=text.replace('OUT_TSS_Daily = discharge','OUT_TSS_Daily = discharge\nOUT_MAP_Daily = GlacierMelt, GlacierRain, fracGlacierCover, runoff, runoff_m3')
    require('/spatial/30min/' not in text and '/cwatm_050deg' not in text,'Coarse input leaked into fine configuration')
    require(not pilot or 'OUT_MAP_Daily = GlacierMelt, GlacierRain, fracGlacierCover, runoff, runoff_m3' in text,'Pilot output configuration missing')
    return text


def pilot_check(folder,g,days):
    """Check actual runtime mask, outlet upstream area and imported fluxes."""
    import rasterio
    from netCDF4 import Dataset
    from .glaciers import dates
    expected=set(map(tuple,g['ij']))
    with rasterio.open(folder/'basin.tif') as ds:
        a=ds.read(1,masked=True); rr,cc=np.where((~np.ma.getmaskarray(a)) & (a.filled(0)>0))
        x,y=ds.xy(rr,cc); rows=np.rint((90-np.array(y))*12-.5).astype(int); cols=np.rint((np.array(x)+180)*12-.5).astype(int)
        require(set(zip(rows,cols))==expected,'Runtime basin cells differ from corrected catchment')
    with rasterio.open(folder/'ups.tif') as ds:
        rr,cc=ds.index(72.875,34.9583333333333); area=float(ds.read(1)[rr,cc]); expected_area=g['area'].sum()
        require(np.isclose(area,expected_area,rtol=1e-5,atol=1),'Runtime upstream area mismatch')
    report=dict(cells=len(expected),outlet_upstream_km2=area/1e6)
    # Record and check fields at runtime, not merely the prepared NetCDF maps.
    def runtime_field(name):
        with Dataset(folder/(name+'_daily.nc')) as got:
            require(dates(got['time'])==days,'Pilot field dates differ: '+name)
            lat=numeric(got['lat'][:]); lon=numeric(got['lon'][:])
            yy=np.array([np.argmin(abs(lat-g['glat'][r])) for r,c in g['ij']]); xx=np.array([np.argmin(abs(lon-g['glon'][c])) for r,c in g['ij']])
            require(np.allclose(lat[yy],g['glat'][g['ij'][:,0]],atol=1e-6,rtol=0) and np.allclose(lon[xx],g['glon'][g['ij'][:,1]],atol=1e-6,rtol=0),'Pilot grid mismatch')
            v=got[name] if name in got.variables else got[[k for k in got.variables if got[k].dimensions==('time','lat','lon')][0]]
            return np.concatenate([numeric(v[i:i+CHUNK][:,yy,xx]) for i in range(0,len(days),CHUNK)])
    imported={}
    for name,source,var in [('GlacierMelt','melt_on_glacier_2005_2019.nc','melt_on_glacier'),('GlacierRain','liq_prcp_on_glacier_2005_2019.nc','liq_prcp_on_glacier')]:
        b=runtime_field(name); imported[name]=b
        with Dataset(MAPS/source) as ref:
            start=DAYS.index(days[0]); a=np.concatenate([numeric(ref[var][start+i:start+min(i+CHUNK,len(days))][:,g['y'],g['x']]) for i in range(0,len(days),CHUNK)])
            require(np.allclose(a,b,rtol=1e-5,atol=.1),'Runtime glacier flux mismatch: '+name)
            require(a.sum()>0,'Pilot did not exercise nonzero '+name)
            report[name]=dict(total_m3=float(a.sum()),max_cell_day_difference_m3=float(np.max(abs(a-b))))
    with Dataset(MAPS/'glacier_cover_fraction_2005_2019.nc') as ref:
        cover=numeric(ref['on_area'][0])[g['ij'][:,0],g['ij'][:,1]]
    actual_cover=runtime_field('fracGlacierCover')
    require(np.allclose(actual_cover,cover[None,:],rtol=1e-6,atol=1e-7),'Runtime glacier area fraction mismatch')
    expected_runoff=runtime_field('runoff')*g['area'][None,:]*(1-actual_cover)+imported['GlacierMelt']+imported['GlacierRain']
    runoff=runtime_field('runoff_m3')
    require(np.allclose(runoff,expected_runoff,rtol=2e-5,atol=.5),'Runtime glacier/non-glacier runoff combination mismatch')
    report['runoff_combination']=dict(total_m3=float(runoff.sum()),expected_m3=float(expected_runoff.sum()),max_cell_day_difference_m3=float(np.max(abs(runoff-expected_runoff))))
    report['glacier_cover_max_abs_difference']=float(np.max(abs(actual_cover-cover[None,:])))
    report['limitations']='Checks runtime import and pre-routing runoff-volume accounting, not the full catchment storage/routing water balance.'
    return report


def historical(g):
    repo=ROOT/'cwatm/source'; revision=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
    require(revision==CONFIG['cwatm_revision'] and not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'Unexpected CWatM revision or modified source')
    year=landcover_year()
    # Authenticate all relevant map families, excluding inactive water-demand,
    # future forcing and example initial states. Hash once per invocation.
    static={str(p.relative_to(STATIC)):sha(p) for base in ('soil','landcover','groundwater','routing','landsurface/topo','landsurface/albedo') for p in sorted((STATIC/base).rglob('*.nc'))}
    static['landsurface/fractionLandcover.nc']=sha(STATIC/'landsurface/fractionLandcover.nc')
    prov=dict(resolution='5min',revision=revision,static_sha256=static,climate=sha(METEO/'report.json'),glacier=sha(MAPS/'report.json'),routing=sha(ROUTING/'report.json'),observations=sha(OBS/'report.json'),template=sha(ROOT/'config/cwatm.ini.template'),implementation=fingerprint(historical,settings,pilot_check,landcover_year,hydro.run_case,hydro.metrics),landcover_year=year)
    # Scope existing tested run/cache/metrics functions to the fine branch only.
    hydro.HYDROLOGY=RESULTS
    hydro.settings=lambda folder,end,params: settings(folder,end,params,year,pilot=folder.name=='pilot')
    all_days=hydro.dates_through(hydro.LAST); obs=hydro.observations(all_days)
    hydro.verify_reference_observations(obs)
    end=dt.date(2006,7,31); pilot_days=hydro.dates_through(end)
    hydro.run_case('pilot',end,{},prov)
    check=pilot_check(RESULTS/'pilot',g,pilot_days)
    atomic_json(RESULTS/'pilot'/'runtime_check.json',check)
    print('Pilot passed: runtime basin and glacier flux checks',flush=True)
    # Compact, predefined search. No validation data used for selection.
    candidates={'uncalibrated':{},'coarse_start':dict(hydro.FROZEN),
        'p60_s50_r20':{**hydro.FROZEN,'precipitation_coversion':'51.84'},
        'p80_s50_r20':{**hydro.FROZEN,'precipitation_coversion':'69.12'},
        'p70_s75_r20':{**hydro.FROZEN,'IceMeltCoef':'0.00525'},
        'p70_s50_r10':{**hydro.FROZEN,'manningsN':'1.0'},
        'p70_s50_r15':{**hydro.FROZEN,'manningsN':'1.5'}}
    cal_days=hydro.dates_through(hydro.CALIBRATION_END); cut=len(cal_days)
    scores={}; series={}
    for name,params in candidates.items():
        s=hydro.run_case('calibration/'+name,hydro.CALIBRATION_END,params,prov); series[name]=s; scores[name]=hydro.metrics(s,obs[:cut],cal_days)
        print('Calibration:',name,'NSE',scores[name]['nse'],'peak error',scores[name]['annual_peak_abs_relative_error_pct'],flush=True)
    # Flood-oriented objective consistent with the previous search.
    best=min(candidates,key=lambda k:(scores[k]['annual_peak_abs_relative_error_pct'],-scores[k]['nse']))
    atomic_json(RESULTS/'calibration'/'report.json',dict(selection=best,parameters=candidates[best],cases=scores,candidates=candidates,selection_basis='Minimum calibration-period mean absolute relative annual peak magnitude error; NSE tie-break; compact search, not global optimization'))
    baseline=hydro.run_case('uncalibrated',hydro.LAST,{},prov)
    sim=baseline if best=='uncalibrated' else hydro.run_case('calibrated',hydro.LAST,candidates[best],prov)
    require(np.allclose(sim[:cut],series[best],rtol=1e-8,atol=1e-5),'Calibration prefix mismatch')
    periods={name:dict(uncalibrated=hydro.metrics(baseline[sl],obs[sl],all_days[sl]),calibrated=hydro.metrics(sim[sl],obs[sl],all_days[sl])) for name,sl in [('calibration_2006_2012',slice(0,cut)),('validation_2013_2019',slice(cut,None)),('full_2006_2019',slice(None))]}
    folder=RESULTS/'evaluation'; folder.mkdir(exist_ok=True)
    write_csv(folder/'validation_daily.csv',[dict(date=str(d),period='calibration' if i<cut else 'validation',observed_m3s=float(obs[i]),uncalibrated_m3s=float(baseline[i]),calibrated_m3s=float(sim[i])) for i,d in enumerate(all_days)])
    result=dict(status='FINE_HISTORICAL_EVALUATION_COMPLETE_PROVISIONAL',selection=best,parameters=candidates[best],periods=periods,pilot=check,provenance=prov,limitations=['Fixed glacier geometry and provisional overlap-based release; not verified glacier termini.','ERA5 remains native 0.25-degree information.','Ten source omissions; glacier area coverage does not imply discharge coverage.','Single available fine-grid soil hydraulic set used for forest and nonforest; historical landcover fixed at latest available year no later than 2018.','Calibration is a compact predefined seven-case search, not proof of optimal parameters.','Historical evaluation is not independent validation of future flood peaks.','Pilot checks coupling and pre-routing runoff accounting, not full catchment storage water balance.'])
    atomic_json(folder/'validation_report.json',result)
    return result


def plots():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    folder=RESULTS/'evaluation'; rows=read_csv(folder/'validation_daily.csv'); dates=[dt.date.fromisoformat(x['date']) for x in rows]
    out=ROOT/'results/5min/figures'; out.mkdir(parents=True,exist_ok=True)
    for name,sl in [('historical',slice(None)),('validation',slice(2557,None))]:
        fig,ax=plt.subplots(figsize=(12,4))
        for v,label in [('observed_m3s','Observed'),('uncalibrated_m3s','Uncalibrated'),('calibrated_m3s','Calibrated')]: ax.plot(dates[sl],[float(r[v]) for r in rows[sl]],label=label,lw=.8)
        ax.set(ylabel='Discharge (m³/s)',title='Besham Qila — 5-minute '+name); ax.legend(); fig.tight_layout()
        for ext in ('png','pdf'): fig.savefig(out/f'{name}.{ext}',dpi=180)
        plt.close(fig)
    from . import visuals as v
    from netCDF4 import Dataset
    def save(fig,name):
        fig.tight_layout()
        for ext in ('png','pdf'): fig.savefig(out/f'{name}.{ext}',dpi=180)
        plt.close(fig)
    q={label:np.array([float(r[k]) for r in rows]) for k,label in [('observed_m3s','Observed'),('uncalibrated_m3s','Uncalibrated'),('calibrated_m3s','Calibrated')]}
    fig,ax=plt.subplots(figsize=(9,4)); v.monthplot(ax,dates,q); ax.set_title('Fine-grid monthly mean discharge'); save(fig,'monthly_climatology')
    fig,ax=plt.subplots(figsize=(9,4)); v.yearplot(ax,dates,q); ax.set_title('Annual daily discharge maxima'); save(fig,'annual_maxima')
    fig,ax=plt.subplots(figsize=(8,4))
    for label,values in q.items():
        x,y=v.duration(values); ax.plot(x,y,label=label)
    ax.set(xlabel='Exceedance probability (%)',ylabel='Discharge (m³/s)',title='Flow duration'); ax.legend(); save(fig,'flow_duration')
    report=read_json(folder/'validation_report.json')
    peaks=report['periods']['full_2006_2019']['calibrated']['annual_peaks']
    fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True)
    for ax,key,ylabel in zip(axs,('relative_error_pct','timing_error_days'),('Peak magnitude error (%)','Peak timing error (days)')):
        ax.bar([p['year'] for p in peaks],[p[key] for p in peaks]); ax.axhline(0,color='.4',lw=.8); ax.set_ylabel(ylabel)
    save(fig,'peak_errors')
    g=grid(); fig,ax=plt.subplots(figsize=(10,6)); ax.scatter(g['glon'][g['ij'][:,1]],g['glat'][g['ij'][:,0]],s=4); ax.scatter(72.875,34.9583333333333,marker='x'); ax.set(xlabel='Longitude (°E)',ylabel='Latitude (°N)',title='Corrected 5-minute Besham catchment',aspect='equal'); save(fig,'catchment')
    data=read_json(METEO/'report.json')['monthly_basin']; md=[dt.date.fromisoformat(x+'-01') for x in sorted(data)]; fig,axs=plt.subplots(2,1,figsize=(11,6),sharex=True); axs[0].bar(md,[data[x]['precipitation_mm'] for x in sorted(data)],width=22); axs[0].set_ylabel('Precipitation (mm/month)'); axs[1].plot(md,[data[x]['temperature_mean_C'] for x in sorted(data)]); axs[1].set_ylabel('Mean temperature (°C)'); save(fig,'monthly_climate')
    series={}
    for label,file,var in [('Melt','melt_on_glacier_2005_2019.nc','melt_on_glacier'),('Rainfall','liq_prcp_on_glacier_2005_2019.nc','liq_prcp_on_glacier')]:
        with Dataset(MAPS/file) as ds:
            series[label]=np.concatenate([numeric(ds[var][i:i+CHUNK]).sum(axis=(1,2)) for i in range(0,N,CHUNK)])
    fig,ax=plt.subplots(figsize=(9,4)); v.yearplot(ax,DAYS,series,'Annual input (km³)',operation='sum',scale=1e-9); ax.set_title('Glacier water inputs before routing'); save(fig,'annual_glacier_inputs')
    with Dataset(MAPS/'glacier_cover_fraction_2005_2019.nc') as ds:
        cover=numeric(ds['on_area'][0])[g['ij'][:,0],g['ij'][:,1]]
    fig,ax=plt.subplots(figsize=(10,6)); sc=ax.scatter(g['glon'][g['ij'][:,1]],g['glat'][g['ij'][:,0]],c=100*cover,s=8); fig.colorbar(sc,ax=ax,label='Glacier cover (%)'); ax.set(xlabel='Longitude (°E)',ylabel='Latitude (°N)',title='Represented glacier cover',aspect='equal'); save(fig,'glacier_cover')
    search=read_json(RESULTS/'calibration'/'report.json'); fig,ax=plt.subplots(figsize=(9,5)); names=list(search['cases']); ax.barh(names,[search['cases'][k]['annual_peak_abs_relative_error_pct'] for k in names]); ax.set(xlabel='Mean absolute annual peak magnitude error (%)',title='Calibration-only candidates; selected: '+search['selection']); save(fig,'calibration_candidates')
    atomic_json(out/'figure_manifest.json',dict(resolution='5min',figures={p.name:sha(p) for p in sorted(out.iterdir()) if p.suffix in ('.png','.pdf')},validation_sha256=sha(folder/'validation_report.json')))
    # Compact evidence bundle: no raw observations, climate or glacier series.
    archive=ROOT/'archives/5min_historical_review.zip'; archive.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(archive.with_suffix('.zip.part'),'w',compression=zipfile.ZIP_DEFLATED) as z:
        for path in (ROUTING/'report.json',BASIN/'report.json',METEO/'report.json',MAPS/'report.json',RESULTS/'pilot'/'runtime_check.json',RESULTS/'calibration'/'report.json',folder/'validation_report.json',out/'figure_manifest.json'):
            z.write(path,path.relative_to(ROOT))
    archive.with_suffix('.zip.part').replace(archive)
    print('Fine historical review:',archive,flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('stage',choices=['climate','export','historical','visuals']); args=parser.parse_args()
    g=grid()
    if args.stage=='climate': climate_stage(g)
    elif args.stage=='export': glacier_stage(g)
    elif args.stage=='historical':
        # Recheck derived bytes before the first CWatM run or any resumed run.
        require(checkpoint(METEO,climate_inputs()) is not None,'Fine climate not prepared')
        require(checkpoint(MAPS,glacier_inputs()) is not None,'Fine glacier forcing not prepared')
        historical(g)
    else: plots()

if __name__=='__main__': main()
