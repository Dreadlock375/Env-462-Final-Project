"""Postprocess retained December snow states and flagged glacier area jumps.
No model execution; no extraction of entire compact archives.
"""
from __future__ import annotations
import hashlib
from contextlib import ExitStack
import io
import json
import tempfile
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd
from .common import ROOT, sha, require, read_json, atomic_json
from .ensemble_analysis import KEY, BASE, LABELS, COLORS, unchanged
from .ensemble_diagnostic_collect import collect

GRID=['row','col']
SNOW_KEY=KEY+['date']

def digest(b): return hashlib.sha256(b).hexdigest()

def equivalent_flags(a,b):
    columns=KEY+['year','metric','block_boundary']
    a=a.sort_values(columns).reset_index(drop=True); b=b.sort_values(columns).reset_index(drop=True)
    return a[columns].equals(b[columns]) and np.allclose(a.change_pct,b.change_pct,rtol=0,atol=1e-10)

def exchange(z, production, analysis):
    """Verify exchange checksums and links to the frozen index and area flags."""
    entries=json.loads(z.read('exchange_checksums.json'))
    require(len(z.namelist())==len(set(z.namelist())) and set(z.namelist())==set(entries)|{'exchange_checksums.json'},'Exchange entry set differs')
    for name,h in entries.items(): require(digest(z.read(name))==h,'Exchange entry checksum differs: '+name)
    p=read_json(production/'report.json'); r=read_json(analysis/'report.json'); ph=sha(production/'report.json')
    require(entries['production_report.json']==ph and r['production_report_sha256']==ph,'Exchange production differs')
    old=json.loads(z.read('analysis_report.json'))
    require(old['production_report_sha256']==ph and entries['geometry_jump_screen.csv']==old['outputs']['geometry_jump_screen.csv'] and r['outputs']['geometry_jump_screen.csv']==sha(analysis/'geometry_jump_screen.csv'),'Area screening checksum differs')
    # Separate authenticated CSVs can differ in last-bit float formatting across
    # pandas versions. Require identical flags and numerically equivalent changes.
    require(equivalent_flags(pd.read_csv(io.BytesIO(z.read('geometry_jump_screen.csv'))),pd.read_csv(analysis/'geometry_jump_screen.csv')),'Area screening differs')
    require(entries['glacier_manifest.csv']==json.loads(z.read('historical_maps_report.json'))['inputs']['provenance']['manifest'],'Inventory manifest differs')
    for m in p['members']:
        name=f"members/{m['model']}/{m['scenario']}/report.json"
        require(entries[name]==m['report_sha256'],'Member report differs: '+name)
    require(not json.loads(z.read('collector_limitations.json'))['missing_or_unverified'],'Collection incomplete; inspect retained inputs')
    return entries,p,ph

def snow_tables(s,e,index,annual):
    require(not s.duplicated(SNOW_KEY+GRID).any() and not e.duplicated(GRID).any(),'Duplicate spatial records')
    require(len(e)==2325 and len(s)==135*2325 and len(index)==135,'Unexpected spatial snapshot coverage')
    s=s.merge(e[GRID+['dem_m','area_m2']],on=GRID,how='left',validate='many_to_one')
    require(np.isfinite(s.select_dtypes(include='number')).all().all() and np.allclose(s.cell_area_m2,s.area_m2,rtol=1e-6,atol=1),'Elevation grid differs')
    require((s.cell_area_m2>0).all() and s.glacier_fraction.between(0,1).all() and (s.snow_water_equivalent_m>=-1e-10).all(),'Invalid snow values')
    require(np.allclose(s.snow_volume_m3,s.cell_area_m2*(1-s.glacier_fraction)*s.snow_water_equivalent_m,rtol=1e-9,atol=.01),'Snow volume formula differs')
    totals=s.groupby(SNOW_KEY).agg(cells=('row','size'),snow_m3=('snow_volume_m3','sum'),max_swe_m=('snow_water_equivalent_m','max')).reset_index()
    idx=pd.DataFrame(index); require(not idx.duplicated(SNOW_KEY).any(),'Duplicate checkpoint index')
    totals=totals.merge(idx,on=SNOW_KEY,suffixes=('','_index'),validate='one_to_one')
    require(len(totals)==135 and (totals.cells==2325).all() and np.allclose(totals.snow_m3,totals.snow_m3_index,rtol=1e-9,atol=.1),'Checkpoint snow totals differ')
    dates={'2019-12-31','2030-12-31',*[f'{y}-12-31' for y in range(2040,2101,10)]}
    require(len(totals.groupby(KEY))==15 and all(set(v.date)==dates for _,v in totals.groupby(KEY)),'Checkpoint dates differ')
    totals['year']=totals.date.str[:4].astype(int)
    chk=totals[totals.year>=2020].merge(annual[KEY+['year','snow_storage_end_m3']],on=KEY+['year'],validate='one_to_one')
    require(len(chk)==120 and np.allclose(chk.snow_m3,chk.snow_storage_end_m3,rtol=1e-8,atol=.1),'Snow storage differs from production')
    initial=s[s.date=='2019-12-31']; final=s[s.date=='2100-12-31']; join=KEY+GRID
    cells=final.merge(initial[join+['snow_volume_m3','snow_water_equivalent_m','glacier_fraction']],on=join,suffixes=('_final','_initial'),validate='one_to_one')
    require(len(cells)==15*2325,'Endpoint spatial coverage differs')
    cells['delta_m3']=cells.snow_volume_m3_final-cells.snow_volume_m3_initial
    cells['positive_delta_m3']=cells.delta_m3.clip(lower=0)
    cells['negative_delta_m3']=cells.delta_m3.clip(upper=0)
    cells['elevation_band_m']=np.floor(cells.dem_m/500).astype(int)*500
    rows=[]
    for pair,v in cells.groupby(KEY):
        pos=v.positive_delta_m3.sum(); high=v.dem_m>=5000; top=v.nlargest(int(np.ceil(len(v)*.1)),'positive_delta_m3')
        rows.append(dict(zip(KEY,pair),net_change_km3=v.delta_m3.sum()/1e9,positive_change_km3=pos/1e9,negative_change_km3=v.negative_delta_m3.sum()/1e9,positive_above_5000_pct=100*v.loc[high,'positive_delta_m3'].sum()/pos if pos else np.nan,positive_top_10pct_cells_pct=100*top.positive_delta_m3.sum()/pos if pos else np.nan,area_above_5000_pct=100*v.loc[high,'cell_area_m2'].sum()/v.cell_area_m2.sum(),max_final_swe_m=v.snow_water_equivalent_m_final.max()))
    member=pd.DataFrame(rows); scenario=member.groupby('scenario')[member.select_dtypes(include='number').columns].agg(['median','min','max']); scenario.columns=['_'.join(c) for c in scenario.columns]; scenario=scenario.reset_index()
    elev=cells.groupby(KEY+['elevation_band_m']).agg(cells=('row','size'),area_m2=('cell_area_m2','sum'),net_change_m3=('delta_m3','sum'),positive_change_m3=('positive_delta_m3','sum')).reset_index()
    return dict(snow_checkpoints=totals,snow_cell_changes=cells,snow_member=member,snow_scenario=scenario,snow_elevation=elev)

def geometry_pair(ids,kinds,area,volume,manifest):
    require(len(set(ids))==len(ids) and set(ids)==set(manifest.index),'Glacier ID coverage differs')
    m=manifest.loc[ids]; f=m.overlap_fraction.to_numpy(); overlap=m.overlap_km2.to_numpy()*1e6
    require(np.isfinite(area).all() and np.isfinite(volume).all() and (area>=0).all() and (volume>=0).all() and ((f>0)&(f<=1)).all() and set(kinds)<= {'dynamic','inventory','domain'},'Invalid glacier trajectories')
    weighted=np.where((kinds=='inventory')[:,None],np.where(area>0,overlap[:,None],0),area*f[:,None]); vol=volume*f[:,None]
    return weighted,vol

def geometry_tables(z,flags,g,manifest):
    manifest=manifest.set_index('rgi_id',verify_integrity=True); rows=[]; details=[]
    for r in flags[flags.metric=='basin_area_m2'].itertuples(index=False):
        names=[n for n in z.namelist() if n.startswith(f'geometry/{r.model}/{r.scenario}/') and n.endswith('.npz')]
        candidates=[]
        for n in names:
            with np.load(io.BytesIO(z.read(n)),allow_pickle=False) as a:
                years=a['years']; i=np.flatnonzero(years==r.year)
                if len(i)==1 and i[0]>0: candidates.append((n,int(i[0])))
        require(len(candidates)==1,'Geometry interval not uniquely available')
        n,i=candidates[0]
        with np.load(io.BytesIO(z.read(n)),allow_pickle=False) as a:
            ids=a['rgi_id']; kinds=a['kind']; raw=a['area_m2'][:,i-1:i+1]; weighted,vol=geometry_pair(ids,kinds,raw,a['volume_m3'][:,i-1:i+1],manifest)
        ref=g[(g.model==r.model)&(g.scenario==r.scenario)&g.year.isin([r.year-1,r.year])].sort_values('year')
        require(len(ref)==2 and np.allclose(weighted.sum(axis=0),ref.basin_area_m2,rtol=1e-7,atol=10),'Overlap-weighted area differs from production')
        dynamic=kinds=='dynamic'
        # At a block boundary stock can be reclassified dynamic -> domain. Area remains continuous;
        # compare combined stocks, not dynamic classification at the previous endpoint.
        require(np.allclose(vol.sum(axis=0),ref.combined_dynamic_and_proxy_stock_m3,rtol=1e-7,atol=10),'Combined ice stock differs from production')
        delta=weighted[:,1]-weighted[:,0]; signed=delta*np.sign(r.change_pct); positive=signed.clip(min=0); total=positive.sum(); small=raw[:,0]<5e6
        reconstructed=100*(weighted[:,1].sum()/weighted[:,0].sum()-1)
        require(np.isclose(reconstructed,r.change_pct,rtol=1e-6,atol=1e-6),'Area change differs')
        rows.append(dict(model=r.model,scenario=r.scenario,year=r.year,block_boundary=r.block_boundary,change_pct=reconstructed,net_area_change_km2=delta.sum()/1e6,combined_stock_change_pct=100*(vol[:,1].sum()/vol[:,0].sum()-1),n_aligned=int((signed>0).sum()),aligned_small_glacier_pct=100*positive[small].sum()/total,aligned_dynamic_pct=100*positive[dynamic].sum()/total,aligned_top10_pct=100*np.sort(positive)[-10:].sum()/total))
        details.append(pd.DataFrame(dict(model=r.model,scenario=r.scenario,year=r.year,rgi_id=ids,kind=kinds,raw_start_area_m2=raw[:,0],basin_start_area_m2=weighted[:,0],basin_end_area_m2=weighted[:,1],basin_area_change_m2=delta,basin_stock_change_m3=vol[:,1]-vol[:,0])))
    columns=KEY+['year','block_boundary','change_pct','net_area_change_km2','combined_stock_change_pct','n_aligned','aligned_small_glacier_pct','aligned_dynamic_pct','aligned_top10_pct']
    individual=KEY+['year','rgi_id','kind','raw_start_area_m2','basin_start_area_m2','basin_end_area_m2','basin_area_change_m2','basin_stock_change_m3']
    return dict(glacier_jump_attribution=pd.DataFrame(rows,columns=columns),glacier_jump_individual=pd.concat(details,ignore_index=True) if details else pd.DataFrame(columns=individual))

def extreme_tables(analysis):
    """Descriptive empirical extremes; no tail extrapolation or GCM pooling."""
    maxima=pd.read_csv(analysis/'empirical_annual_maxima.csv'); e=pd.read_csv(analysis/'high_flow_events.csv')
    maxima['peak_month']=pd.to_datetime(maxima.peak_date).dt.month
    timing=maxima.groupby(KEY+['window','peak_month']).size().rename('annual_maxima').reset_index()
    require((maxima.groupby(KEY+['window']).size()==20).all(),'Annual maxima window incomplete')
    stats=e.groupby(KEY+['window','threshold_id','threshold_m3s']).agg(events=('peak_m3s','size'),median_peak_m3s=('peak_m3s','median'),max_peak_m3s=('peak_m3s','max'),median_span_days=('span_days','median'),max_span_days=('span_days','max')).reset_index()
    frequency=pd.read_csv(analysis/'event_frequency_member.csv')
    keys=KEY+['window','threshold_id','threshold_m3s']
    stats=frequency[keys+['events']].merge(stats.drop(columns='events'),on=keys,how='left',validate='one_to_one')
    # Zero events have undefined severity/duration, not a zero flood magnitude.
    require(stats.loc[stats.events>0,'median_peak_m3s'].notna().all(),'Event severity coverage differs')
    return dict(annual_peak_month=timing,event_severity=stats)

def figures(out,tables,analysis):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm
    def save(fig,name): fig.savefig(out/(name+'.png'),dpi=200,bbox_inches='tight'); plt.close(fig)
    cells=tables['snow_cell_changes']; maps=cells.groupby(['scenario']+GRID).delta_m3.median().reset_index(); limit=max(abs(maps.delta_m3.min()),abs(maps.delta_m3.max()),1.)/1e6
    fig,axes=plt.subplots(1,3,figsize=(13,4),sharex=True,sharey=True,layout='constrained')
    for ax,s in zip(axes,LABELS):
        v=maps[maps.scenario==s]; sc=ax.scatter(-180+(v.col+.5)/12,90-(v.row+.5)/12,c=v.delta_m3/1e6,s=5,marker='s',cmap='RdBu',norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit),linewidths=0); ax.set(title=LABELS[s],xlabel='Longitude (°E)',aspect='equal')
    axes[0].set_ylabel('Latitude (°N)'); fig.colorbar(sc,ax=axes,label='Median net snow storage change (million m³/cell)'); save(fig,'snow_storage_change_map')
    elev=tables['snow_elevation'].groupby(['scenario','elevation_band_m']).net_change_m3.median().reset_index(); fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for s in LABELS:
        v=elev[elev.scenario==s]; ax.plot(v.net_change_m3/1e9,v.elevation_band_m+250,marker='o',color=COLORS[s],label=LABELS[s])
    ax.axvline(0,color='gray',lw=.8); ax.set(xlabel='Median net snow storage change (km³ per band)',ylabel='Elevation band midpoint (m)'); ax.legend(); save(fig,'snow_elevation')
    j=tables['glacier_jump_attribution']; fig,ax=plt.subplots(figsize=(9,5),layout='constrained'); x=np.arange(len(j)); ax.bar(x-.18,j.change_pct,.36,label='Area'); ax.bar(x+.18,j.combined_stock_change_pct,.36,label='Combined stock'); ax.set(xticks=x,xticklabels=[f'{m.split("-")[0]} {y}' for m,y in zip(j.model,j.year)],ylabel='Annual change (%)'); ax.tick_params(axis='x',rotation=45); ax.legend();
    if j.empty: ax.text(.5,.5,'No area jumps meet the screening threshold',ha='center',va='center',transform=ax.transAxes)
    save(fig,'glacier_jump_area_stock')
    ex=pd.read_csv(analysis/'empirical_annual_maxima.csv'); fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,layout='constrained')
    for ax,s in zip(axes,LABELS):
        for (m,w),v in ex[ex.scenario==s].groupby(['model','window']):
            v=v.sort_values('empirical_return_period_years'); ax.plot(v.empirical_return_period_years,v.peak_m3s,color=COLORS[s],alpha=.55,ls='--' if w=='early' else '-');
        ax.set(xscale='log',title=LABELS[s],xlabel='Empirical plotting position (years)')
    axes[0].set_ylabel('Annual maximum daily mean (m³/s)'); fig.suptitle('Dashed: 2021–2040; solid: 2081–2100; one curve per GCM'); save(fig,'empirical_annual_maxima')

def run(analysis,archive=None,root=ROOT):
    root=Path(root); analysis=Path(analysis); base=root/'results/5min/future/ensemble'; production=base/'production'; out=base/'diagnostics'; out.mkdir(parents=True,exist_ok=True)
    rec=read_json(analysis/'report.json'); require(all(sha(analysis/n)==v for n,v in rec['outputs'].items()),'Base analysis differs')
    with ExitStack() as stack:
        tmp=Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='.diagnostic-',dir=out)))
        if archive:
            src=Path(archive)
        else:
            exchanges=root/'archives'; exchanges.mkdir(exist_ok=True)
            exchange_dir=Path(stack.enter_context(tempfile.TemporaryDirectory(prefix='.diagnostic-exchange-',dir=exchanges)))
            src=collect(root,analysis,exchange_dir/'exchange.zip')
        with zipfile.ZipFile(src) as z:
            entries,p,ph=exchange(z,production,analysis); unchanged(production,p,ph)
            source={name:sha(Path(__file__).with_name(name)) for name in ['ensemble_diagnostics.py','ensemble_diagnostic_collect.py']}
            key=digest(json.dumps([entries,source,sha(analysis/'report.json')],sort_keys=True).encode())[:16]; final=out/key
            if final.exists():
                rr=read_json(final/'report.json'); require(rr['exchange_entries']==entries and rr['source_sha256']==source and all(sha(final/n)==v for n,v in rr['outputs'].items()),'Existing diagnostic outputs differ'); print('ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL:',final); return final
            def csv(name): return pd.read_csv(io.BytesIO(z.read(name)))
            annual=pd.read_csv(production/'annual_hydrology.csv'); g=pd.read_csv(production/'annual_geometry.csv')
            tables=snow_tables(csv('snow_cells.csv'),csv('elevation.csv'),json.loads(z.read('snow_checkpoint_index.json')),annual)
            tables.update(geometry_tables(z,csv('geometry_jump_screen.csv'),g,csv('glacier_manifest.csv'))); tables.update(extreme_tables(analysis))
        stage=tmp/'output'; stage.mkdir(); fig=stage/'figures'; fig.mkdir()
        for name,v in tables.items(): v.to_csv(stage/(name+'.csv'),index=False)
        figures(fig,tables,analysis); unchanged(production,p,ph)
        atomic_json(stage/'report.json',dict(status='ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL',production_report_sha256=ph,analysis_report_sha256=sha(analysis/'report.json'),source_sha256=source,exchange_entries=entries,collection='verified exchange' if archive else 'local authenticated checkpoints',limitations=['December boundary SWE, not August snow cover or observations. Elevation input hashed in exchange, not independently tied to terrain receipt.','Exchange checksums establish internal consistency; original checkpoint and compact archive bytes are authenticated during local collection, not included in exchange.','Glacier attribution uses static overlap weights and inventory area rule; small refers to whole-glacier start area <5 km². Only flagged area intervals examined.','Empirical positions only; 20 annual maxima per window, no stationary tail extrapolation or pooling.','No physical cause attribution, model modification or simulation.'],outputs={str(x.relative_to(stage)):sha(x) for x in sorted(stage.rglob('*')) if x.is_file()})); stage.rename(final)
    print('ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL:',final); return final
