"""Isolated historical transient-geometry and daily on-glacier transfer pilot.

No changes to production forcing, CWatM settings or validated outputs.
"""
from __future__ import annotations
import argparse
import fcntl
import math
import subprocess
import zipfile
from pathlib import Path
import numpy as np
from .common import ROOT, CONFIG, DAYS, require, sha, read_json, read_csv, write_csv, atomic_json
from . import glaciers as legacy, fine_glaciers as fine, glacier_physics as physics

GID = 'RGI60-14.05446'
OUT = ROOT / 'results/5min/glaciers/transient/pilot'
WORK = ROOT / 'working/transient_pilot'
YEARS = np.arange(2005, 2021)
SUFFIX = '_transient_pilot'
SOURCE_SUFFIX = '_spinup_historical'
FLUXES = ('melt_on_glacier', 'liq_prcp_on_glacier', 'snowfall_on_glacier')


def allocate(total, weights, fallback):
    """Distribute a nonnegative monthly volume; disclose zero-weight fallback."""
    w = np.asarray(weights, dtype=float)
    require(w.ndim == 1 and len(w) in (28,29,30,31) and np.isfinite(w).all() and (w >= 0).all(), 'Invalid daily weights')
    require(math.isfinite(total) and total >= 0, 'Negative/nonfinite monthly OGGM flux')
    if total == 0:
        return np.zeros_like(w), 'zero'
    method = 'weighted'
    if w.sum() == 0:
        w = np.asarray(fallback, dtype=float)
        require(w.shape == np.asarray(weights).shape and np.isfinite(w).all() and (w >= 0).all(), 'Invalid fallback')
        method = 'precipitation_fallback'
        if w.sum() == 0:
            w = np.ones_like(w)
            method = 'uniform_fallback'
    values = total * w / w.sum()
    require(math.isclose(math.fsum(values), total, rel_tol=1e-12, abs_tol=1e-6), 'Daily allocation fails closure')
    return values, method


def mass_gate(snow_kg, melt_kg, start_m3, end_m3, density, reported_mb):
    delta = (end_m3 - start_m3) * density
    residual = snow_kg - melt_kg - delta
    tol = max(1., 1e-8 * max(abs(snow_kg), abs(melt_kg), abs(delta), 1.))
    require(all(math.isfinite(x) for x in (delta, residual, reported_mb)) and abs(residual) <= tol and abs(reported_mb-delta) <= tol, 'OGGM annual ice mass balance mismatch')
    return residual


def local_audit():
    repo = ROOT/'cwatm/source'
    def git(*args):
        return subprocess.check_output(['git','-C',str(repo),*args], text=True).strip()
    require(git('rev-parse','HEAD') == CONFIG['cwatm_revision'], 'Wrong CWatM revision')
    require(not git('status','--porcelain','--untracked-files=no'), 'Modified CWatM tracked sources')
    names = ['cwatm/hydrological_modules/'+s+'.py' for s in ('landcoverType','readmeteo','snow_frost','runoff_concentration')] + ['cwatm/cwatm_dynamic.py']
    needles = ('fracGlacierCover','fractionGlaciercover','dynamic_fracIrrigation','dynamicLandcover','fixLandcoverYear','GlacierMelt','GlacierRain','areaGlacier','excludeGlacierArea')
    evidence = {}
    for name in names:
        p = repo/name
        lines = p.read_text().splitlines()
        evidence[name] = dict(sha256=sha(p), matches=[dict(line=i, code=s.strip()) for i,s in enumerate(lines,1) if any(n in s for n in needles) and not s.strip().startswith('#')])
    settings = ROOT/'config/cwatm.ini.template'
    return dict(revision=CONFIG['cwatm_revision'], source=evidence, template_sha256=sha(settings), template_options=[s for s in settings.read_text().splitlines() if any(n in s for n in needles) and not s.strip().startswith('#')],
                gate='ANNUAL_FRACTION_READER_PRESENT_STORAGE_TRANSITION_NOT_VERIFIED',
                conclusion='The pinned yearly glacier reader uses dynamicLandcover/current date; frozen production does not. Do not enable dynamic land cover globally until storage remapping and fixed non-glacier land-cover semantics are tested.')


def fixed_reference():
    report_path = fine.OUTPUT/'production_report.json'
    report = read_json(report_path)
    require(report['status'] in ('FINE_GLACIER_PRODUCTION_COMPLETE_PROVISIONAL','FINE_GLACIER_PRODUCTION_ACCEPTED_OMISSIONS_PROVISIONAL'), 'Fine glacier reference incomplete')
    e, = [e for e in report['entries'] if e['rgi_id']==GID and e['status']!='BLOCKED']
    folder = ROOT/e['source_directory']
    require(folder in (fine.OUTPUT/GID, ROOT/legacy.OUT/GID), 'Unexpected fixed source path')
    require(sha(folder/'daily.csv') == e['daily_sha256'] and sha(folder/'report.json') == e['report_sha256'], 'Fixed reference changed')
    r = read_json(folder/'report.json')
    rows = read_csv(folder/'daily.csv')
    require([x['date'] for x in rows] == [d.isoformat() for d in DAYS], 'Fixed reference dates differ')
    job, = [j for j in fine.fine_jobs() if j['rgi_id']==GID]
    ov = [(float(x['glacier_polygon_area_in_cell_m2']),int(x['grid_row']),int(x['grid_col'])) for x in read_csv(fine.FINE/'overlap.csv') if x['rgi_id']==GID]
    require(ov and all(a>0 for a,_,_ in ov), 'Missing overlap')
    fraction = min(1.,float(job['polygon_overlap_besham_km2'])/float(job['rgi_area_km2']))
    require(0 < fraction <= 1 and math.isclose(sum(a for a,_,_ in ov),float(job['polygon_overlap_besham_km2'])*1e6,rel_tol=2e-6,abs_tol=30), 'Overlap inconsistent')
    return r, rows, e, ov, fraction, sha(report_path)


def pilot(fetch):
    import oggm
    import xarray as xr
    from oggm import cfg, workflow, utils, tasks
    from oggm.core.flowline import FileModel
    from oggm.core.massbalance import MonthlyTIModel
    require(oggm.__version__ == CONFIG['oggm_version'], 'Wrong OGGM version')
    fixed, fixed_daily, entry, overlap, fraction, reference_sha = fixed_reference()
    climate = legacy.load_climate()
    cfg.initialize_minimal(logging_level='WARNING')
    cfg.PATHS['working_dir'] = str(WORK)
    cfg.PARAMS['border']=80; cfg.PARAMS['rgi_version']='62'; cfg.PARAMS['baseline_climate']='ERA5'
    cfg.PARAMS['use_multiprocessing']=False; cfg.PARAMS['continue_on_error']=False
    cfg.PARAMS['auto_skip_task']=False; cfg.PARAMS['store_model_geometry']=True
    cfg.PARAMS['has_internet']=bool(fetch)
    cfg.PARAMS['store_diagnostic_variables']=list(dict.fromkeys([*cfg.PARAMS['store_diagnostic_variables'],'area','volume','calving','on_area','off_area',*FLUXES,'model_mb','residual_mb','melt_off_glacier','liq_prcp_off_glacier','snowfall_off_glacier','snow_bucket']))
    gd_path = WORK/'per_glacier'/GID[:8]/GID[:11]/GID
    if not gd_path.is_dir():
        print('Acquiring isolated L4 glacier directory (one glacier archive group)', flush=True)
        gd, = workflow.init_glacier_directories([GID], from_prepro_level=4, prepro_base_url=CONFIG['era5_archive'], prepro_border=80, prepro_rgi_version='62')
    else:
        gd = utils.GlacierDirectory(GID, base_dir=str(WORK/'per_glacier'))
    require(Path(gd.dir).resolve()==gd_path.resolve(), 'Unexpected glacier directory')
    files = {k:Path(gd.get_filepath(k)) for k in ('mb_calib','climate_historical','model_flowlines')}
    for k in ('model_geometry','model_diagnostics'):
        files[k+SOURCE_SUFFIX]=Path(gd.get_filepath(k,filesuffix=SOURCE_SUFFIX))
    require(all(p.is_file() for p in files.values()), 'L4 spinup source unavailable; no unspun fallback permitted')
    hashes = {p.name:sha(p) for p in files.values()}
    # L4 calibration may legitimately differ from the L3 fixed-geometry calibration.
    cal = read_json(files['mb_calib'])
    require(cal['rgi_id']==GID and cal['baseline_climate_source']=='ERA5', 'Wrong L4 calibration')
    require(hashes[files['climate_historical'].name]==fixed['model_source_sha256']['climate_historical.nc'], 'L4 climate differs from fixed source')
    by_month, ref = legacy.reference(files['climate_historical'],climate)
    legacy.climate_gate(ref)
    with xr.open_dataset(files['model_diagnostics'+SOURCE_SUFFIX],decode_times=False) as d:
        require('glen_a' in d.attrs and 'fs' in d.attrs, 'Spinup dynamics parameters unavailable')
        dynamics = {k:float(d.attrs[k]) for k in ('glen_a','fs')}
        require(np.isfinite(list(dynamics.values())).all() and dynamics['glen_a']>0 and dynamics['fs']>=0, 'Invalid dynamics parameters')
    fm = FileModel(str(files['model_geometry'+SOURCE_SUFFIX]))
    require(2005 in fm.years, 'Archive lacks dynamic geometry at 2005; do not substitute RGI geometry')
    fm.run_until(2005)
    initial_area, initial_volume = float(fm.area_m2),float(fm.volume_m3)
    require(initial_area>0 and initial_volume>0 and not gd.is_tidewater and not gd.is_lake_terminating, 'Pilot requires non-calving glacier with initial ice')
    print('Running OGGM transient geometry, 2005–2019 with 2020 terminal state',flush=True)
    tasks.run_with_hydro(gd,run_task=tasks.run_from_climate_data,ys=2005,ye=2020,
                        init_model_filesuffix=SOURCE_SUFFIX,init_model_yr=2005,output_filesuffix=SUFFIX,
                        store_monthly_hydro=True,store_model_geometry=True,store_monthly_step=False,**dynamics)
    diag = Path(gd.get_filepath('model_diagnostics',filesuffix=SUFFIX))
    geom = Path(gd.get_filepath('model_geometry',filesuffix=SUFFIX))
    with xr.open_dataset(diag,decode_times=False) as ds:
        require(np.array_equal(ds.time.values,YEARS) and np.array_equal(ds.calendar_month_2d.values,np.arange(1,13)), 'Unexpected OGGM annual/calendar-month coordinates')
        a = np.asarray(ds.area_m2.values,float); v = np.asarray(ds.volume_m3.values,float)
        on = np.asarray(ds.on_area.values[:-1],float)
        require(np.isfinite(a).all() and np.isfinite(v).all() and (a>=0).all() and (v>=0).all() and np.allclose(a[:-1],on,rtol=1e-8,atol=.01), 'Geometry/flux area mismatch')
        require(math.isclose(a[0],initial_area,rel_tol=1e-8) and math.isclose(v[0],initial_volume,rel_tol=1e-8), 'Initial geometry changed')
        fields = {k:np.asarray(ds[k+'_monthly'].values[:-1],float) for k in FLUXES}
        for k,x in fields.items():
            require(x.shape==(15,12) and np.isfinite(x).all() and (x>=0).all(), 'Invalid monthly '+k)
        mb = np.asarray(ds.model_mb.values[:-1],float)
        residual = np.asarray(ds.residual_mb_monthly.values[:-1],float)
        require(np.isfinite(residual).all(), 'Invalid OGGM residual correction')
        if 'calving_m3' in ds:
            require(np.allclose(ds.calving_m3.values,0,atol=1e-9,rtol=0), 'Calving not supported')
    fmod = FileModel(str(geom)); model = MonthlyTIModel(gd, bias=0)
    rho = float(cfg.PARAMS['ice_density'])
    daily,monthly,annual,area_rows = [],[],[],[]
    fixed_by_date = {r['date']:r for r in fixed_daily}
    release = max(overlap,key=lambda x:x[0])[1:]
    for i,y in enumerate(YEARS[:-1]):
        y=int(y); fmod.run_until(y)
        h = np.concatenate([np.asarray(fl.surface_h,float) for fl in fmod.fls]); ar = np.concatenate([np.asarray(fl.bin_area_m2,float) for fl in fmod.fls])
        require(np.isfinite(h).all() and np.isfinite(ar).all() and (ar>=0).all() and math.isclose(float(ar.sum()),a[i],rel_tol=1e-8,abs_tol=.01), 'Invalid evolving geometry')
        res = mass_gate(fields[FLUXES[2]][i].sum(),fields[FLUXES[0]][i].sum(),v[i],v[i+1],rho,mb[i])
        annual.append(dict(year=y,area_start_m2=float(a[i]),area_end_m2=float(a[i+1]),volume_start_m3=float(v[i]),volume_end_m3=float(v[i+1]),melt_m3=float(fields[FLUXES[0]][i].sum()/1000),rain_m3=float(fields[FLUXES[1]][i].sum()/1000),snowfall_m3=float(fields[FLUXES[2]][i].sum()/1000),ice_mass_residual_kg=float(res),oggm_residual_correction_kg=float(residual[i].sum())))
        for ov,r,c in overlap:
            # Allocation of absolute OGGM area under static polygon-overlap weights, not actual retreat geometry.
            area_rows.append(dict(year=y,row=r,col=c,static_overlap_m2=ov,provisional_dynamic_area_m2=float(a[i]*fraction*ov/sum(x[0] for x in overlap))))
        for j in range(12):
            m=j+1; field=physics.climate_month(model,y,m,by_month[y,m],h,utils.date_to_floatyear)
            w=[field['pdd']@ar,field['rain']@ar,field['snow']@ar]; fallback=(field['rain']+field['snow'])@ar
            arrays=[]; methods=[]
            for k,weight in zip(FLUXES,w):
                x,method=allocate(float(fields[k][i,j]/1000),weight,fallback); arrays.append(x); methods.append(method)
            monthly.append(dict(year=y,month=m,**{k+'_m3':float(fields[k][i,j]/1000) for k in FLUXES},melt_weights=methods[0],rain_weights=methods[1],snow_weights=methods[2]))
            for d,melt,rain,snow in zip(field['days'],*arrays):
                fr=fixed_by_date[d.isoformat()]
                daily.append(dict(date=d.isoformat(),dynamic_melt_m3=float(melt),dynamic_rain_m3=float(rain),dynamic_snowfall_m3=float(snow),fixed_melt_m3=float(fr['total_melt_m3']),fixed_rain_m3=float(fr['rain_m3']),release_row=release[0],release_col=release[1],provisional_basin_melt_m3=float(melt*fraction),provisional_basin_rain_m3=float(rain*fraction)))
    require([x['date'] for x in daily]==[d.isoformat() for d in DAYS], 'Incomplete daily pilot')
    require(hashes=={p.name:sha(p) for p in files.values()}, 'L4 input changed')
    for name,rows in [('daily',daily),('monthly',monthly),('annual',annual),('area_allocation',area_rows)]: write_csv(OUT/(name+'.csv'),rows)
    atomic_json(OUT/'report.json',dict(status='TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED',rgi_id=GID,oggm_version=oggm.__version__,source_archive_level=4,source_archive_url=CONFIG['era5_archive'],source_sha256=hashes,reference_sha256=reference_sha,fixed_entry=entry,fixed_calibration=fixed['calibration'],transient_calibration=cal,climate_sha256=climate[3],dynamics=dynamics,ice_density_kg_m3=rho,geometry_sha256=sha(geom),diagnostics_sha256=sha(diag),implementation_sha256=sha(Path(__file__)),daily_days=len(daily),overlap_fraction=fraction,release_row_col=list(release),release_verified=False,output_sha256={name:sha(OUT/name) for name in ('daily.csv','monthly.csv','annual.csv','area_allocation.csv','cwatm_audit.json')},limitations=['L4 dynamic spinup and L3 fixed calibration may differ; comparison is not geometry-only.','Monthly OGGM hydro totals imposed; daily weights do not independently validate daily flux or daily ice mass.','No off-glacier melt/rain export; CWatM should own exposed-land hydrology.','Static overlap weights and provisional release point are not spatial retreat or terminus maps.','No CWatM run or storage transition verified.']))
    dest=ROOT/'archives/5min_transient_glacier_pilot.zip'; dest.parent.mkdir(exist_ok=True)
    tmp=dest.with_suffix('.tmp')
    with zipfile.ZipFile(tmp,'w',zipfile.ZIP_DEFLATED) as z:
        for n in ('report.json','cwatm_audit.json','daily.csv','monthly.csv','annual.csv','area_allocation.csv'): z.write(OUT/n,n)
    tmp.replace(dest)
    print('TRANSIENT_GLACIER_EXPORT_PILOT_COMPLETE_NOT_CWATM_VALIDATED',dest,flush=True)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit-only',action='store_true'); p.add_argument('--fetch-prepro',action='store_true')
    args=p.parse_args(); OUT.mkdir(parents=True,exist_ok=True); WORK.mkdir(parents=True,exist_ok=True)
    with (OUT/'.lock').open('a') as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        atomic_json(OUT/'cwatm_audit.json',local_audit())
        if args.audit_only:
            print('CWatM source audit:',OUT/'cwatm_audit.json'); return
        pilot(args.fetch_prepro)

if __name__=='__main__': main()
