"""Read-only audit of the existing 5-minute historical inputs.

Independent spherical intersection calculation; no numerical model execution,
no coarse inputs, no downloads, and no changes to reference products.
"""
from __future__ import annotations
import fcntl
import os
from pathlib import Path
import subprocess
import tempfile
import zipfile

import numpy as np
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, atomic_json, write_csv
from . import fine_historical as fine, prepare_climate as climate

OUT = ROOT/'results/diagnostics/input_audit'
ARCHIVE = ROOT/'archives/5min_input_audit.zip'
OROGRAPHY = ROOT/'data/climate/era5/static/era5_geopotential_025deg.nc'
RADIUS = 6371000.0  # Diagnostic geometric area, not CWatM's supplied cellarea.
SEC = 86400.


def edges(centres):
    """Cell bounds of regular, monotonic centre coordinates (either order)."""
    c = np.asarray(centres, dtype=float)
    require(c.ndim == 1 and len(c)>1 and np.isfinite(c).all(), 'Invalid grid centres')
    d = np.diff(c)
    require((np.all(d>0) or np.all(d<0)) and np.allclose(d,d[0],rtol=0,atol=1e-8), 'Nonregular grid')
    h = abs(d[0])/2
    return c-h, c+h


def intersections(src, dst, latitude=False):
    """Unnormalized angular intersection measure, independently of producer."""
    slo, shi = edges(src); dlo, dhi = edges(dst)
    if latitude:
        require(min(slo.min(),dlo.min())>=-90-1e-8 and max(shi.max(),dhi.max())<=90+1e-8,'Latitude bounds outside Earth')
        metric = lambda x: np.sin(np.deg2rad(np.clip(x,-90,90)))
    else:
        metric = np.deg2rad
    a = np.zeros((len(dst),len(src)))
    for j,(lo,hi) in enumerate(zip(dlo,dhi)):
        for i,(l,h) in enumerate(zip(slo,shi)):
            x,y = max(lo,l),min(hi,h)
            if y>x: a[j,i] = metric(y)-metric(x)
    size = metric(dhi)-metric(dlo)
    require(np.allclose(a.sum(1),size,rtol=1e-9,atol=1e-13),'Incomplete native grid coverage')
    return a,size


def geometry(slat,slon,lat,lon,y,x):
    ay,dy=intersections(slat,lat,True); ax,dx=intersections(slon,lon)
    mask=np.zeros((len(lat),len(lon))); mask[y,x]=1
    # Source-cell area intersected by the exact union of active target cells.
    # This evaluates the source-side integral directly, before remapping.
    source_area=(ay.T @ mask @ ax)*RADIUS**2
    target_area=(dy[:,None]*dx[None,:])*RADIUS**2
    require(np.isclose(source_area.sum(),target_area[y,x].sum(),rtol=1e-10),'Geometric area closure failed')
    return ay/dy[:,None], ax/dx[:,None], source_area, target_area


def match_indices(coords, requested):
    coords=np.asarray(coords,float); requested=np.asarray(requested,float)
    require(coords.ndim==1 and np.isfinite(coords).all(),'Invalid map coordinates')
    # Avoid allocating a global latitude/longitude distance matrix.
    idx=np.array([np.argmin(abs(coords-v)) for v in requested])
    require(np.allclose(coords[idx],requested,rtol=0,atol=1e-4) and len(set(idx))==len(idx),'Map coordinates do not match requested grid')
    return idx


def map_fields(path, lat, lon):
    """Extract a regional window of each spatial variable, including extra axes.

    Return masked arrays (leading dimensions, lat, lon); do not silently replace
    missing values. Coordinate matching works with increasing/decreasing axes.
    """
    from netCDF4 import Dataset
    with Dataset(path) as ds:
        axes=[]
        for names in (('lat','latitude'),('lon','longitude')):
            name=next((n for n in names if n in ds.variables and len(ds[n].dimensions)==1),None)
            require(name is not None,f'No regular lat/lon coordinate in {path.name}')
            axes.append((ds[name].dimensions[0],np.asarray(ds[name][:])))
        (ld,lc),(od,oc)=axes
        iy=match_indices(lc,lat); ix=match_indices(oc,lon)
        sy=slice(int(iy.min()),int(iy.max())+1); sx=slice(int(ix.min()),int(ix.max())+1)
        result=[]
        for name,v in ds.variables.items():
            if ld not in v.dimensions or od not in v.dimensions: continue
            a,b=v.dimensions.index(ld),v.dimensions.index(od)
            index=[slice(None)]*v.ndim;index[a]=sy;index[b]=sx
            raw=np.ma.asarray(v[tuple(index)],dtype=float)
            raw=np.moveaxis(raw,(a,b),(-2,-1))
            raw=np.take(np.take(raw,iy-sy.start,axis=-2),ix-sx.start,axis=-1)
            raw=np.ma.masked_invalid(raw)
            dims=[d for d in v.dimensions if d not in (ld,od)]
            labels={d: [str(x) for x in ds[d][:]] if d in ds.variables and ds[d].dimensions==(d,) and len(ds[d])<=100 else None for d in dims}
            result.append((name,raw,dict(units=getattr(v,'units',''),long_name=getattr(v,'long_name',''),dimensions=dims,coordinates=labels)))
        require(result,f'No spatial variable in {path.name}')
        return result


def stats(values, weights):
    v=np.ma.masked_invalid(np.ma.asarray(values,dtype=float)); w=np.asarray(weights,float)
    require(v.shape==w.shape,'Statistics shape mismatch')
    ok=~np.ma.getmaskarray(v); data=np.asarray(v)[ok]; weight=w[ok]
    out=dict(valid_cells=int(ok.sum()),missing_cells=int((~ok).sum()),valid_area_fraction=float(weight.sum()/w.sum()))
    if len(data):
        q=np.percentile(data,[5,50,95])
        out.update(minimum=float(data.min()),p05=float(q[0]),median=float(q[1]),p95=float(q[2]),maximum=float(data.max()),area_weighted_mean=float(np.average(data,weights=weight)))
    else: out.update({k:None for k in ('minimum','p05','median','p95','maximum','area_weighted_mean')})
    return out


def static_audit(g, manifest):
    rows=[]; fields={}; issues=[]
    for rel in sorted(manifest['runtime_sha256']):
        if not rel.startswith(('landsurface/topo/','soil/','groundwater/')): continue
        try:
            for name,a,meta in map_fields(fine.STATIC/rel,g['lat'],g['lon']):
                active=a[...,g['y'],g['x']]
                if active.ndim==1: fields[(rel,name)]=active
                for ind in np.ndindex(active.shape[:-1]):
                    s=stats(active[ind],g['area'])
                    rows.append(dict(file=rel,variable=name,leading_index=','.join(map(str,ind)),leading_dimensions=';'.join(meta['dimensions']),leading_coordinates=';'.join(str(meta['coordinates'][d][i]) if meta['coordinates'][d] is not None else str(i) for d,i in zip(meta['dimensions'],ind)),units=meta['units'],long_name=meta['long_name'],**s))
                    if s['missing_cells']: issues.append(dict(file=rel,variable=name,index=list(ind),missing_cells=s['missing_cells']))
        except (RuntimeError,ValueError,IndexError,TypeError,OSError) as e:
            issues.append(dict(file=rel,error=str(e)))
    def scalar(rel):
        choices=[a for (p,n),a in fields.items() if p==rel]
        require(len(choices)==1 and not np.ma.getmaskarray(choices[0]).any(),f'Ambiguous or incomplete required map: {rel}')
        return np.asarray(choices[0],float)
    dem=scalar('landsurface/topo/dem.nc'); std=scalar('landsurface/topo/elvstd.nc')
    require((std>=0).all(),'Negative elevation standard deviation')
    cellarea=scalar('landsurface/topo/cellarea.nc')
    require((cellarea>0).all(),'Invalid supplied cell areas')
    return rows,issues,dem,std,cellarea


def settings_audit():
    ref=read_json(ROOT/'config/historical_5min_reference.json'); year=fine.landcover_year()
    text=fine.settings(fine.RESULTS/'calibrated',DAYS[-1],ref['parameters'],year)
    keys=('NumberSnowLayers','GlacierTransportZone','TemperatureLapseRate','SnowFactor','SnowSeasonAdj','TempMelt','TempSnow','SnowMeltCoef','IceMeltCoef','usepySnowClim','ElevationStD','relativeElevation','meteomapssamescale','usemeteodownscaling','precipitation_coversion','TemperatureInKelvin','load_initial','SpinUp','fixLandcoverYear','recessionCoeff_factor','factor_interflow','soildepth_factor','crop_correct')
    values={}
    for line in text.splitlines():
        if '=' in line and not line.lstrip().startswith(('#',';')):
            k,v=map(str.strip,line.split('=',1))
            if k in keys:
                require(k not in values or values[k]==v,f'Ambiguous settings key: {k}')
                values[k]=v.replace(str(ROOT),'@ROOT@')
    require(set(values)==set(keys),'Missing audit settings: '+str(set(keys)-set(values)))
    repo=ROOT/'cwatm/source'
    revision=subprocess.check_output(['git','-C',str(repo),'rev-parse','HEAD'],text=True).strip()
    require(revision==CONFIG['cwatm_revision'],'Unexpected CWatM revision')
    require(not subprocess.check_output(['git','-C',str(repo),'status','--porcelain','--untracked-files=no'],text=True).strip(),'Modified CWatM tracked source')
    p=repo/'cwatm/hydrological_modules/snow_frost.py'
    require(p.is_file(),'Pinned snow module not found')
    # Capture relevant implementation lines and their immediate context for
    # manual interpretation; do not guess snow-layer formulas from names.
    lines=p.read_text().splitlines(); words=('TemperatureLapseRate','ElevationStD','SnowMeltCoef','TempMelt','TempSnow','SnowSeasonAdj','SnowCoverS','IceMelt','deltaT','NumberSnowLayers','GlacierTransportZone','SnowFactor','deltaInvNorm','Tavg','snowMelt','normQuantile')
    keep={i for j,line in enumerate(lines) if any(w in line for w in words) for i in range(max(0,j-1),min(len(lines),j+2))}
    excerpt='\n'.join(f'{i+1:04d}: {lines[i]}' for i in sorted(keep))+'\n'
    return values,dict(revision=revision,snow_source=str(p.relative_to(ROOT)),snow_source_sha256=sha(p),landcover_year=year),excerpt


def optional_orography(slat,slon,wy,wx,g):
    if not OROGRAPHY.is_file():
        return None,dict(status='MISSING_ERA5_SURFACE_GEOPOTENTIAL',expected_path=str(OROGRAPHY.relative_to(ROOT)),note='Existing daily ERA5 contains no geopotential. Fine DEM is not a substitute for actual ERA5 terrain.')
    candidates=[(name,a,meta) for name,a,meta in map_fields(OROGRAPHY,slat,slon) if name.lower() in ('z','geopotential') or 'geopotential'==meta['long_name'].lower()]
    require(len(candidates)==1,'Expected exactly one ERA5 surface geopotential field')
    name,a,meta=candidates[0]; require(a.ndim==2 or (a.ndim==3 and a.shape[0]==1),'Expected a single static geopotential field')
    a=np.squeeze(a); require(a.shape==(len(slat),len(slon)) and not np.ma.getmaskarray(a).any(),'Incomplete ERA5 geopotential')
    unit=meta['units'].lower().replace(' ','').replace('**','^')
    require(unit in ('m^2s^-2','m2s-2','m^2/s^2','m2/s2','m^2s-2','m2s^-2'),'Unrecognized geopotential units: '+meta['units'])
    h=(wy @ np.asarray(a) @ wx.T)/9.80665
    return h[g['y'],g['x']],dict(status='AVAILABLE_USER_SUPPLIED_VERIFY_SOURCE_METADATA',path=str(OROGRAPHY.relative_to(ROOT)),sha256=sha(OROGRAPHY),variable=name,units=meta['units'],conversion='geopotential / 9.80665 m s-2; area-overlap mean before conversion')


def audit_climate(g,dem,std,cover,settings):
    from netCDF4 import Dataset
    from .glaciers import dates
    from contextlib import ExitStack
    y,x=g['y'],g['x']; area=g['area']; land=area*(1-cover)
    bounds=np.array([-np.inf,1000,2000,3000,4000,5000,6000,7000,np.inf]); groups=np.digitize(dem,bounds[1:-1]); threshold=float(settings['TempMelt']); snow_threshold=float(settings['TempSnow'])
    checks=[]; months=[]; cell_sum={k:np.zeros(len(area)) for k in ('temperature','precipitation','pdd','cold','snow_proxy')}; bins={}
    annual={}; evaluation_days=0; evaluated_years=len(set(d.year for d in DAYS if d.year>=2006));
    with Dataset(fine.NATIVE) as src, ExitStack() as stack:
        slat=fine.numeric(src['lat'][:]);slon=fine.numeric(src['lon'][:]);require(dates(src['time'])==DAYS,'Native dates differ')
        wy,wx,sa,ta=geometry(slat,slon,g['lat'],g['lon'],y,x)
        dest={v:stack.enter_context(Dataset(fine.METEO/f'era5_{v}_daily_2005_2019.nc')) for v in climate.META}
        for k,d in dest.items():
            require(dates(d['time'])==DAYS and np.array_equal(d['lat'][:],g['lat']) and np.array_equal(d['lon'][:],g['lon']),'Fine coordinates/dates differ: '+k)
            require(src[k].units==d[k].units==climate.META[k][0],'Units mismatch: '+k)
        h,orog=optional_orography(slat,slon,wy,wx,g)
        accum={k:dict(max_absolute_error=0.,max_scaled_error=0.,outside_roundoff=0,checked_cell_days=0,active_outside_roundoff=0) for k in dest}
        # Relative float32 tolerance with a very small absolute floor, all
        # variables including tiny humidity/precipitation values.
        for i in range(0,len(DAYS),fine.CHUNK):
            j=min(i+fine.CHUNK,len(DAYS)); daily=DAYS[i:j]; vals={}; pr_source=None
            for k,d in dest.items():
                a=fine.numeric(src[k][i:j]); actual=fine.numeric(d[k][i:j]); expected=wy @ a @ wx.T
                err=abs(actual-expected); tol=4*np.finfo('f4').eps*abs(expected)+1e-12
                s=accum[k];s['max_absolute_error']=max(s['max_absolute_error'],float(err.max()));s['max_scaled_error']=max(s['max_scaled_error'],float((err/tol).max()));s['outside_roundoff']+=int((err>tol).sum());s['active_outside_roundoff']+=int((err[:,y,x]>tol[:,y,x]).sum());s['checked_cell_days']+=err.size
                if k=='pr':
                    require((a>=0).all() and (actual>=0).all(),'Negative precipitation')
                    pr_source=np.sum(a*sa,axis=(1,2))*SEC/1000
                if k in ('pr','tas','tasmin','tasmax'): vals[k]=actual[:,y,x]
            require(np.all(vals['tasmin']<=vals['tas']+1e-4) and np.all(vals['tas']<=vals['tasmax']+1e-4),'Fine temperature ordering failed')
            for n,date in enumerate(daily):
                p=vals['pr'][n]*SEC; t=vals['tas'][n]-273.15
                a=annual.setdefault(date.year,dict(source_intersection_m3=0.,fine_geometric_m3=0.,fine_cwatm_area_m3=0.,max_abs_daily_difference_m3=0.,sum_abs_daily_difference_m3=0.,days=0))
                source=float(pr_source[n]); geometric=float(p @ ta[y,x]/1000); model=float(p @ area/1000); delta=geometric-source
                a['source_intersection_m3']+=source;a['fine_geometric_m3']+=geometric;a['fine_cwatm_area_m3']+=model;a['max_abs_daily_difference_m3']=max(a['max_abs_daily_difference_m3'],abs(delta));a['sum_abs_daily_difference_m3']+=abs(delta);a['days']+=1
                if date.year<2006: continue
                evaluation_days+=1
                cell_sum['temperature']+=t;cell_sum['precipitation']+=p;cell_sum['pdd']+=np.maximum(t-threshold,0);cell_sum['cold']+=(t<=snow_threshold);cell_sum['snow_proxy']+=p*(t<=snow_threshold)
                for b in np.unique(groups):
                    use=groups==b; w=land[use]; aw=area[use]; key=(int(b),date.month)
                    z=bins.setdefault(key,np.zeros(7)); z[0]+=1;z[1]+=t[use]@aw;z[2]+=p[use]@aw;z[3]+=np.maximum(t[use]-threshold,0)@w;z[4]+=(t[use]<=snow_threshold)@w;z[5]+=(p[use]*(t[use]<=snow_threshold))@w;z[6]+=w.sum()
            if i%(fine.CHUNK*12)==0: print('Fine input audit: climate days',j,'/',len(DAYS),flush=True)
        checks=[dict(variable=k,units=climate.META[k][0],**s) for k,s in accum.items()]
    for year,a in annual.items():
        a['signed_difference_m3']=a['fine_geometric_m3']-a['source_intersection_m3']; a['relative_difference_pct']=100*a['signed_difference_m3']/a['source_intersection_m3'] if a['source_intersection_m3'] else None
        a['absolute_daily_difference_pct_input']=100*a['sum_abs_daily_difference_m3']/a['source_intersection_m3'] if a['source_intersection_m3'] else None
    def bound(v): return None if not np.isfinite(v) else float(v)
    for (b,m),z in sorted(bins.items()):
        use=groups==b; aw=area[use].sum(); lw=land[use].sum(); nd=z[0]
        months.append(dict(elevation_lower_m=bound(bounds[b]),elevation_upper_m=bound(bounds[b+1]),month=m,days=int(nd),cells=int(use.sum()),area_km2=float(aw/1e6),non_glacier_area_km2=float(lw/1e6),temperature_C=float(z[1]/aw/nd),precipitation_mm_per_calendar_month=float(z[2]/aw/evaluated_years),non_glacier_positive_degree_days_per_month=float(z[3]/lw/evaluated_years) if lw else None,non_glacier_days_at_or_below_snow_threshold_per_month=float(z[4]/lw/evaluated_years) if lw else None,non_glacier_precipitation_on_cold_days_mm_per_month=float(z[5]/lw/evaluated_years) if lw else None))
    cells=[]
    for k in range(len(area)):
        row=dict(row=int(g['ij'][k,0]),col=int(g['ij'][k,1]),latitude=float(g['lat'][y[k]]),longitude=float(g['lon'][x[k]]),area_km2=float(area[k]/1e6),dem_m=float(dem[k]),elevation_std_m=float(std[k]),glacier_fraction=float(cover[k]),temperature_mean_C=float(cell_sum['temperature'][k]/evaluation_days),precipitation_mm_per_year=float(cell_sum['precipitation'][k]/evaluated_years),positive_degree_days_per_year=float(cell_sum['pdd'][k]/evaluated_years),cold_days_per_year=float(cell_sum['cold'][k]/evaluated_years),precipitation_on_cold_days_mm_per_year=float(cell_sum['snow_proxy'][k]/evaluated_years))
        if h is not None:
            row.update(era5_remapped_elevation_m=float(h[k]),fine_minus_era5_elevation_m=float(dem[k]-h[k]),illustrative_lapse_correction_C=float(-float(settings['TemperatureLapseRate'])*(dem[k]-h[k])))
        cells.append(row)
    if h is not None:
        orog['fine_minus_era5_elevation_m']=stats(dem-h,area)
        orog['illustrative_lapse_correction_C']=stats(-float(settings['TemperatureLapseRate'])*(dem-h),area)
    geod=dict(radius_m=RADIUS,geometric_area_m2=float(ta[y,x].sum()),source_intersection_area_m2=float(sa.sum()),cwatm_area_m2=float(area.sum()),cellarea_relative_difference=stats((area-ta[y,x])/ta[y,x],area))
    return checks,[dict(year=k,**v) for k,v in sorted(annual.items())],months,cells,orog,geod


def main():
    from netCDF4 import Dataset
    from .setup_inputs import verify_static5
    from .coupling import NAMES,VARIABLES
    import argparse
    argparse.ArgumentParser(description=__doc__).parse_args()
    OUT.mkdir(parents=True,exist_ok=True); ARCHIVE.parent.mkdir(parents=True,exist_ok=True)
    with (OUT.parent/'.diagnostics.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        manifest=read_json(ROOT/'config/spatial_5min_manifest.json');verify_static5(fine.STATIC,manifest)
        g=fine.grid(); reference=read_json(ROOT/'config/historical_5min_reference.json')['provenance']
        for key,path in [('climate',fine.METEO/'report.json'),('glacier',fine.MAPS/'report.json'),('routing',fine.ROUTING/'report.json'),('template',ROOT/'config/cwatm.ini.template')]:
            require(sha(path)==reference[key],'Frozen reference changed: '+key)
        fine.checkpoint(fine.METEO,fine.climate_inputs())
        # Do not authenticate by calling glacier production or coarse workflows.
        # Authenticate all completed fine export files against their report.
        fine.checkpoint(fine.MAPS,read_json(fine.MAPS/'report.json')['inputs'])
        settings,source,excerpt=settings_audit(); require(source['landcover_year']==reference['landcover_year'],'Historical land-cover year changed')
        maps,issues,dem,std,cellarea=static_audit(g,manifest)
        with Dataset(fine.MAPS/NAMES['cover']) as ds:
            require(np.array_equal(ds['lat'][:],g['glat']) and np.array_equal(ds['lon'][:],g['glon']),'Glacier cover coordinates differ')
            cover=fine.numeric(ds[VARIABLES['cover']][0,g['r0']:g['r0']+len(g['lat']),g['c0']:g['c0']+len(g['lon'])])[g['y'],g['x']]
        require(np.all((cover>=0)&(cover<=1)),'Invalid glacier fraction')
        checks,precip,monthly,cells,orog,geod=audit_climate(g,dem,std,cover,settings)
        report=dict(status='FINE_INPUT_AUDIT_COMPLETE_REVIEW_REQUIRED',remapping_status='WITHIN_FLOAT32_TOLERANCE' if all(r['outside_roundoff']==0 for r in checks) else 'DIFFERENCES_REQUIRE_REVIEW',static_map_issues=issues,settings=settings,source=source,orography=orog,geometry=geod,static_cellarea_vs_routing=stats((cellarea-g['area'])/g['area'],g['area']),provenance=dict(audit_sha256=sha(Path(__file__)),native_sha256=sha(fine.NATIVE),climate_report_sha256=reference['climate'],glacier_report_sha256=reference['glacier'],routing_report_sha256=reference['routing'],static_manifest_sha256=sha(ROOT/'config/spatial_5min_manifest.json'),template_sha256=reference['template']),notes=['Independent source-side precipitation integration uses exact intersections with the same active fine-grid footprint; does not compare different catchments. CWatM-area integration is reported separately.','All nine saved daily fields are compared cellwise across the full fine forcing rectangle including halo.','Elevation-group statistics cover 2006–2019. Cold-day precipitation and positive degree days are mean-temperature proxies, NOT simulated snowfall or snowmelt, and do not include the model elevation bands.','Static map summaries use the actual basin cells; quantiles unweighted, mean area-weighted; missing values retained. Relative elevation layers are identified by their file coordinates, not assumed to be snow bands.','No CWatM or OGGM execution, no downscaling, no parameter changes. Geopotential, if supplied, is not independently source-authenticated.'])
        # Build one fixed-name review product, replacing only audit-owned files.
        with tempfile.TemporaryDirectory(prefix='.input-audit-',dir=OUT) as stage:
            p=Path(stage);atomic_json(p/'summary.json',report)
            for name,rows in [('remapping.csv',checks),('precipitation_conservation.csv',precip),('static_maps.csv',maps),('elevation_monthly.csv',monthly),('cells.csv',cells)]: write_csv(p/name,rows)
            (p/'snow_source_excerpt.txt').write_text(excerpt)
            partial=ARCHIVE.with_suffix('.zip.part')
            try:
                with zipfile.ZipFile(partial,'w',zipfile.ZIP_DEFLATED) as z:
                    for f in sorted(p.iterdir()): z.write(f,f.name)
                for f in p.iterdir(): os.replace(f,OUT/f.name)
                os.replace(partial,ARCHIVE)
            finally: partial.unlink(missing_ok=True)
        print('Fine input audit complete:',ARCHIVE,flush=True)

if __name__=='__main__': main()
