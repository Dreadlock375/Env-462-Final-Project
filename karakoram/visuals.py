"""Read-only, offline figures for the historical workflow; never run a model."""
import argparse
from collections import defaultdict
from datetime import date, timedelta
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PatchCollection
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from .common import ROOT, BASIN, OBS, MAPS, HYDROLOGY, CLIMATE, CONFIG, read_csv, read_json, sha, atomic_json

OUT = ROOT / 'results/figures'
Q = 'Discharge (m³/s)'
COLORS = {'Observed':'#303030', 'Uncalibrated':'#c47935', 'Calibrated':'#27689b', 'Melt':'#287ca3', 'Rainfall':'#68a47c'}
GROUPS = ('observations','hydrology','calibration','basin','glaciers','climate')
MONTHS = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.18,'figure.dpi':120,'savefig.dpi':300,'pdf.fonttype':42})


def date_series(rows, fields):
    """Reject duplicate dates and invalid negative/nonfinite flow values."""
    rows = sorted(rows, key=lambda r:r['date'])
    dates = np.array([date.fromisoformat(r['date']) for r in rows], dtype=object)
    if not len(dates) or len(set(dates)) != len(dates):
        raise ValueError('Empty or duplicate daily records')
    values = {f:np.array([float(r[f]) if r[f] not in ('',None) else np.nan for r in rows]) for f in fields}
    if any(np.any(np.isinf(v) | (v < 0)) for v in values.values()):
        raise ValueError('Invalid daily flow')
    return dates, values


def monthly(dates, values):
    groups=[values[[d.month == m for d in dates]] for m in range(1,13)]
    return np.array([np.nanmean(v) if np.isfinite(v).any() else np.nan for v in groups])


def yearly(dates, values, operation='max'):
    years = sorted({d.year for d in dates})
    fn = np.nanmax if operation == 'max' else np.nansum
    groups=[values[[d.year == y for d in dates]] for y in years]
    return years, np.array([fn(v) if np.isfinite(v).any() else np.nan for v in groups])


def duration(values):
    v = np.sort(values[np.isfinite(values)])[::-1]
    return 100 * np.arange(1,len(v)+1)/(len(v)+1), v


class Figures:
    def __init__(self, group, formats, resolution="30min"):
        self.group, self.formats = group, formats
        self.inputs, self.files, self.notes = {}, [], []
        if resolution not in ('5min','30min'): raise ValueError('Invalid resolution')
        self.resolution = resolution
        self.fine = resolution == '5min'
        fine = ROOT/'data/processed/5min'
        self.basin = fine/'basin' if self.fine else BASIN
        self.routing = fine/'routing' if self.fine else BASIN
        self.maps = fine/'glacier_forcing' if self.fine else MAPS
        self.hydrology = ROOT/'results/5min/production' if self.fine else HYDROLOGY
        self.evaluation = self.hydrology if self.fine else self.hydrology/'calibrated'
        self.climate_report = fine/'climate/report.json' if self.fine else CLIMATE/'conversion_report.json'
        self.export_report = self.maps/('report.json' if self.fine else 'export_report.json')
        self.out = self.hydrology/'figures' if self.fine else OUT
        self.spacing = 1/12 if self.fine else .5
        self.outlet = (72.875, 34.9583333333333) if self.fine else CONFIG['outlet_lon_lat']

    def source(self,path):
        if not path.is_file():
            raise FileNotFoundError(str(path.relative_to(ROOT)))
        self.inputs[str(path.relative_to(ROOT))] = sha(path)
        return path

    def verified_source(self, path, report_path):
        """Authenticate fine derived files against the producing stage manifest."""
        report=read_json(self.source(report_path))
        path=self.source(path)
        if self.inputs[str(path.relative_to(ROOT))] != report['outputs'][path.name]:
            raise ValueError(f'Input checksum differs: {path}')
        return path

    def routing_source(self, name):
        path=self.routing/name
        return self.verified_source(path,self.routing/'report.json') if self.fine else self.source(path)

    def inventory_source(self, name):
        path=self.basin/name
        return self.verified_source(path,self.basin/'report.json') if self.fine else self.source(path)

    def manifest_source(self):
        path=self.maps/'manifest.csv'
        return self.verified_source(path,self.export_report) if self.fine else self.source(path)

    def save(self, fig, name):
        folder = self.out/self.group
        folder.mkdir(parents=True,exist_ok=True)
        try:
            if self.fine and self.group != 'observations':
                if fig._suptitle is None: fig.suptitle('v0.2.5 — 5-minute historical model', fontsize=11)
                else: fig._suptitle.set_text(fig._suptitle.get_text()+' — v0.2.5 5-minute model')
            fig.tight_layout()
            for ext in self.formats:
                path = folder/f'{name}.{ext}'
                fig.savefig(path,bbox_inches='tight',facecolor='white')
                self.files.append(str(path.relative_to(ROOT)))
        finally:
            plt.close(fig)


def lines(ax, x, data, ylabel=Q):
    for name,v in data.items():
        ax.plot(x,v,label=name,color=COLORS.get(name),lw=.85 if len(x)>1000 else 1.6,alpha=.92)
    ax.set_ylabel(ylabel)
    if len(data)>1: ax.legend(frameon=False)


def monthplot(ax, dates, data, ylabel=Q):
    lines(ax,np.arange(1,13),{k:monthly(dates,v) for k,v in data.items()},ylabel)
    ax.set_xticks(range(1,13),MONTHS)


def yearplot(ax, dates, data, ylabel=Q, operation='max', scale=1):
    for name,v in data.items():
        years,y = yearly(dates,v,operation)
        ax.plot(years,y*scale,'o-',ms=3,label=name,color=COLORS.get(name))
    ax.set_ylabel(ylabel); ax.xaxis.set_major_locator(MaxNLocator(integer=True))
    if len(data)>1: ax.legend(frameon=False)


def observations(f):
    # Prepared series is unchanged in magnitude by the observation preparation.
    # Read the original source separately when available to inspect its full extent.
    from .observations import SOURCE, resolve_column, DATE_HEADERS, VALUE_HEADERS, read_date, read_discharge
    if SOURCE.is_file():
        rows=read_csv(f.source(SOURCE))
        dc=resolve_column(list(rows[0]),DATE_HEADERS,'date')
        qc=resolve_column(list(rows[0]),VALUE_HEADERS,'discharge')
        if not dc or not qc: raise ValueError('Original WAPDA CSV lacks date or discharge column')
        rows=[{'date':read_date(r[dc]).isoformat(),'q':read_discharge(r[qc])} for r in rows if any(r.values())]
        d,v=date_series(rows,['q']); title='Original WAPDA station CSV'
    else:
        d,v=date_series(read_csv(f.source(OBS/'daily.csv')),['discharge_m3s']); v={'q':v['discharge_m3s']}
        title='Prepared WAPDA observations (original CSV unavailable)'
        f.notes.append('Prepared observations used instead of original station CSV.')
    # Explicit missing-day gaps, not interpolation.
    all_days=np.array([d[0]+timedelta(days=i) for i in range((d[-1]-d[0]).days+1)],dtype=object)
    lookup=dict(zip(d,v['q'])); q=np.array([lookup.get(day,np.nan) for day in all_days]); d=all_days
    data={'Observed':q}
    fig,ax=plt.subplots(figsize=(11,3.8)); lines(ax,d,data); ax.set_title(title+' — Besham Qila'); f.save(fig,'daily_discharge')
    fig,ax=plt.subplots(figsize=(7,4)); monthplot(ax,d,data); ax.set_title('Observed monthly climatology'); f.save(fig,'monthly_climatology')
    fig,ax=plt.subplots(figsize=(9,4)); yearplot(ax,d,data); ax.set_title('Annual maximum daily observed discharge'); f.save(fig,'annual_maxima')
    fig,ax=plt.subplots(figsize=(7,4)); x,y=duration(q); ax.plot(x,y,color=COLORS['Observed']); ax.set(xlabel='Exceedance probability (%)',ylabel=Q,title='Observed flow duration curve'); f.save(fig,'flow_duration')
    fig,ax=plt.subplots(figsize=(9,3.7)); years=sorted({day.year for day in d}); coverage=[100*np.isfinite(q[[day.year==y for day in d]]).sum()/(366 if date(y,12,31).timetuple().tm_yday==366 else 365) for y in years]; ax.bar(years,coverage,color='#568ba4'); ax.set(ylabel='Days with data (%)',ylim=(0,105),title='Observation completeness by calendar year'); ax.xaxis.set_major_locator(MaxNLocator(integer=True)); f.save(fig,'completeness')


def production_hydrology(f):
    """Read only the frozen production outputs, with two discharge conventions."""
    report_path=f.evaluation/'report.json'
    report=read_json(f.verified_source(f.evaluation/'summary.json',report_path))
    d,v=date_series(read_csv(f.verified_source(f.evaluation/'daily_paired.csv',report_path)),['observed_m3s','end_of_day_m3s','daily_mean_m3s'])
    if len(d)!=5113 or any(b-a!=timedelta(days=1) for a,b in zip(d,d[1:])) or any(not np.isfinite(x).all() for x in v.values()): raise ValueError('Incomplete production daily series')
    data=dict(zip(('Observed','End of day','Daily mean'),v.values()))
    cut=date.fromisoformat(CONFIG['calibration_end']); boundary=cut+timedelta(days=1)
    fig,ax=plt.subplots(figsize=(12,4)); lines(ax,d,data);ax.axvline(boundary,color='.5',ls='--');ax.set_title('Frozen historical hydrograph');f.save(fig,'historical_hydrograph')
    for name,mask in [('calibration',d<=cut),('validation',d>cut)]:
        fig,ax=plt.subplots(figsize=(11,4)); lines(ax,d[mask],{k:v[mask] for k,v in data.items()});ax.set_title(name.title()+' period');f.save(fig,name+'_period')
    fig,ax=plt.subplots(figsize=(8,4));monthplot(ax,d,data);ax.set_title('Mean monthly discharge');f.save(fig,'monthly_climatology')
    fig,ax=plt.subplots(figsize=(9,4));yearplot(ax,d,data);ax.set_title('Annual daily maxima');f.save(fig,'annual_maxima')
    fig,axs=plt.subplots(1,2,figsize=(10,4),sharex=True,sharey=True); upper=max(np.max(v) for v in data.values())
    for ax,name in zip(axs,('End of day','Daily mean')):
        ax.scatter(data['Observed'],data[name],s=5,alpha=.24,rasterized=True);ax.plot([0,upper],[0,upper],'--',color='.4');ax.set(xlabel='Observed (m³/s)',ylabel='Simulated (m³/s)',title=name);ax.set_aspect('equal')
    f.save(fig,'observed_simulated_scatter')
    fig,ax=plt.subplots(figsize=(7,4))
    for name,v in data.items():
        x,y=duration(v);ax.plot(x,y,label=name)
    ax.set(xlabel='Exceedance probability (%)',ylabel=Q,title='Flow duration curves');ax.legend();f.save(fig,'flow_duration')
    fig,ax=plt.subplots(figsize=(8,4));monthplot(ax,d,{k:data[k]-data['Observed'] for k in ('End of day','Daily mean')},'Mean bias (m³/s)');ax.axhline(0,color='.4');ax.set_title('Seasonal bias');f.save(fig,'monthly_bias')
    fig,ax=plt.subplots(figsize=(10,4));lines(ax,d,{'Simulated daily mean':np.cumsum(data['Daily mean'])*86400/1e9,'Observed (assuming daily mean)':np.cumsum(data['Observed'])*86400/1e9},'Cumulative volume (km³)');ax.set_title('Cumulative discharge; observation convention unconfirmed');f.save(fig,'cumulative_volume')
    peaks=report['scores']['full']['end_of_day']['annual_peaks'];fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True)
    for ax,key,label in zip(axs,('relative_error_pct','timing_error_days'),('Magnitude error (%)','Timing error (days)')):
        ax.bar([r['year'] for r in peaks],[r[key] for r in peaks]);ax.axhline(0,color='.4');ax.set_ylabel(label)
    axs[0].set_title('Annual peak errors (end of day)');f.save(fig,'peak_errors')
    annual=read_csv(f.verified_source(f.evaluation/'annual.csv',report_path));years=[int(r['period']) for r in annual]
    fig,ax=plt.subplots(figsize=(9,4));lines(ax,years,{k:[float(r[k+'_storage_end_m3'])/1e9 for r in annual] for k in ('snow','groundwater','soil')},'Year-end storage (km³)');ax.axvline(2005.5,ls='--',color='.5');ax.set_title('Storage, including synthetic initialization');f.save(fig,'annual_storage')
    monthly_rows=[r for r in read_csv(f.verified_source(f.evaluation/'monthly.csv',report_path)) if r['period']>='2006-01']
    fig,ax=plt.subplots(figsize=(9,4));x=[date.fromisoformat(r['period']+'-01') for r in monthly_rows];lines(ax,x,{'Snow':[float(r['snow_storage_end_m3'])/1e9 for r in monthly_rows]},'Snow water storage (km³)');ax.set_title('Persistent snow accumulation');f.save(fig,'monthly_snow_storage')
    f.notes.append('WAPDA reporting convention unconfirmed; discharge volumes use simulated daily means. Snow accumulation remains unresolved.')


def production_calibration(f):
    report=read_json(f.verified_source(f.evaluation/'summary.json',f.evaluation/'report.json'))
    periods=('calibration','validation');keys=('nse','kge','bias_pct','annual_peak_abs_relative_error_pct','annual_peak_mean_abs_timing_error_days','april_june_bias_pct')
    fig,axs=plt.subplots(2,3,figsize=(11,6));x=np.arange(2)
    for ax,k,label in zip(axs.flat,keys,('NSE','KGE','Bias (%)','Peak magnitude MAE (%)','Peak timing MAE (days)','April–June bias (%)')):
        for i,c in enumerate(('end_of_day','daily_mean')):
            ax.bar(x+(i-.5)*.34,[report['scores'][p][c][k] for p in periods],width=.34,label=c.replace('_',' '))
        ax.set_xticks(x,['Calibration','Validation']);ax.set_ylabel(label);ax.axhline(0,color='.5',lw=.5)
    axs[0,0].legend(fontsize=8);f.save(fig,'calibration_validation_metrics')
    f.notes.append('Frozen candidate L_C5_p725; no production calibration search. Earlier search figures belong to the experimental Git history.')


def hydrology(f):
    if f.fine: return production_hydrology(f)
    path=f.source(f.evaluation/'validation_daily.csv')
    d,v=date_series(read_csv(path),['observed_m3s','uncalibrated_m3s','calibrated_m3s'])
    if any(not np.isfinite(x).all() for x in v.values()): raise ValueError('Missing model evaluation values')
    if any(b-a!=timedelta(days=1) for a,b in zip(d,d[1:])): raise ValueError('Model evaluation has date gaps')
    data=dict(zip(('Observed','Uncalibrated','Calibrated'),v.values()))
    cut=date.fromisoformat(CONFIG['calibration_end']); boundary=cut+timedelta(days=1)
    for label in ('Uncalibrated','Calibrated'):
        fig,ax=plt.subplots(figsize=(12,4)); lines(ax,d,{'Observed':data['Observed'],label:data[label]}); ax.axvline(boundary,color='0.5',ls='--',lw=1); ax.set_title(f'Besham Qila — {label.lower()} versus observed (validation starts {boundary.year})'); f.save(fig,label.lower()+'_hydrograph')
    for name,mask in [('calibration',d<=cut),('validation',d>cut)]:
        fig,ax=plt.subplots(figsize=(11,4)); lines(ax,d[mask],{k:v[mask] for k,v in data.items()}); ax.set_title(name.capitalize()+' period'); f.save(fig,name+'_period')
    fig,ax=plt.subplots(figsize=(8,4)); monthplot(ax,d,data); ax.set_title('Mean monthly discharge'); f.save(fig,'monthly_climatology')
    fig,ax=plt.subplots(figsize=(9,4)); yearplot(ax,d,data); ax.set_title('Annual maximum daily discharge'); f.save(fig,'annual_maxima')
    fig,axs=plt.subplots(1,2,figsize=(10,4),sharex=True,sharey=True); upper=max(np.max(v) for v in data.values());
    for ax,name in zip(axs,('Uncalibrated','Calibrated')):
        ax.scatter(data['Observed'],data[name],s=5,alpha=.24,color=COLORS[name],rasterized=True); ax.plot([0,upper],[0,upper],'--',color='0.4',lw=1); ax.set(xlabel='Observed (m³/s)',ylabel='Simulated (m³/s)',title=name,xlim=(0,upper*1.02),ylim=(0,upper*1.02)); ax.set_aspect('equal')
    f.save(fig,'observed_simulated_scatter')
    fig,ax=plt.subplots(figsize=(7,4));
    for name,v in data.items():
        x,y=duration(v); ax.plot(x,y,color=COLORS[name],label=name)
    ax.set(xlabel='Exceedance probability (%)',ylabel=Q,title='Flow duration curves'); ax.legend(frameon=False); f.save(fig,'flow_duration')
    fig,ax=plt.subplots(figsize=(9,4)); monthplot(ax,d,{k:data[k]-data['Observed'] for k in ('Uncalibrated','Calibrated')},'Mean bias (m³/s)'); ax.axhline(0,color='.4',lw=.8); ax.set_title('Seasonal discharge bias (simulated − observed)'); f.save(fig,'monthly_bias')
    fig,ax=plt.subplots(figsize=(10,4)); lines(ax,d,{k:np.cumsum(v)*86400/1e9 for k,v in data.items()},'Cumulative volume (km³)'); ax.set_title('Cumulative outlet discharge volume'); f.save(fig,'cumulative_volume')
    report=read_json(f.source(f.evaluation/'validation_report.json'))
    peaks=report['periods']['full_2006_2019']['calibrated']['annual_peaks']
    fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True); years=[p['year'] for p in peaks]
    for ax,key,ylabel in zip(axs,('relative_error_pct','timing_error_days'),('Peak magnitude error (%)','Peak timing error (days)')):
        ax.bar(years,[p[key] for p in peaks],color=COLORS['Calibrated']); ax.axhline(0,color='.4',lw=.8); ax.set_ylabel(ylabel)
    axs[0].set_title('Calibrated annual peaks (simulated − observed)'); axs[1].xaxis.set_major_locator(MaxNLocator(integer=True)); f.save(fig,'peak_errors')
    fig,axs=plt.subplots(2,2,figsize=(12,7)); lines(axs[0,0],d,{'Observed':data['Observed'],'Calibrated':data['Calibrated']}); axs[0,0].set_title('Daily discharge'); monthplot(axs[0,1],d,data); axs[0,1].set_title('Seasonal climatology'); yearplot(axs[1,0],d,data); axs[1,0].set_title('Annual daily maxima');
    ax=axs[1,1]; ax.axis('off'); p=report['periods']['full_2006_2019']['calibrated']; ax.text(.04,.95,'Historical calibrated performance\n\n'+f"NSE   {p['nse']:.3f}\nKGE   {p['kge']:.3f}\nBias   {p['bias_pct']:+.2f}%\nPeak magnitude MAE   {p['annual_peak_abs_relative_error_pct']:.2f}%\nPeak timing MAE   {p['annual_peak_mean_abs_timing_error_days']:.1f} days",va='top',fontsize=12); f.save(fig,'historical_summary')


def calibration(f):
    if f.fine: return production_calibration(f)
    report=read_json(f.source(f.evaluation/'validation_report.json'))
    periods=report['periods']; keys=['nse','kge','bias_pct','annual_peak_abs_relative_error_pct']; labels=['NSE','KGE','Bias (%)','Peak magnitude MAE (%)']
    fig,axs=plt.subplots(2,2,figsize=(9,6)); x=np.arange(2)
    for ax,k,label in zip(axs.flat,keys,labels):
        for i,name in enumerate(('uncalibrated','calibrated')):
            ax.bar(x+(i-.5)*.32,[periods[p][name][k] for p in ('calibration_2006_2012','validation_2013_2019')],width=.32,label=name.capitalize(),color=COLORS[name.capitalize()]);
        ax.set_xticks(x,['Calibration','Validation']); ax.set_ylabel(label); ax.axhline(0,color='.5',lw=.5)
    axs[0,0].legend(frameon=False); f.save(fig,'calibration_validation_metrics')
    path=f.hydrology/'calibration/report.json'
    if not path.is_file() and not f.fine: path=ROOT/'results/hydrology_pre_relocation/calibration/report.json'
    if not path.is_file():
        f.notes.append('Calibration search report not found; candidate plots skipped.'); return
    search=read_json(f.source(path)); cases=search['cases']; selected=search['selection']
    if f.fine:
        groups=[('fine',list(cases))]
    else:
        from .hydrology import SENSITIVITY, COMBINED
        groups=[('sensitivity',list(SENSITIVITY)),('combined',['precip_070',*COMBINED])]
    for tag,names in groups:
        names=[n for n in names if n in cases]
        if not names: f.notes.append(f'{tag}: no candidates in report'); continue
        fig,axs=plt.subplots(1,3,figsize=(12,max(3.8,len(names)*.42)),sharey=True)
        for ax,k,label in zip(axs,['nse','bias_pct','annual_peak_abs_relative_error_pct'],['NSE','Bias (%)','Peak magnitude MAE (%)']):
            ax.barh(names,[cases[n][k] for n in names],color=[COLORS['Calibrated'] if n==selected else '#9aa9b6' for n in names]); ax.set_xlabel(label); ax.axvline(0,color='.5',lw=.5)
        axs[0].invert_yaxis(); fig.suptitle(f'{tag.capitalize()} calibration candidates — 2006–2012; selected: {selected}'); f.save(fig,tag+'_candidates')


def grid_geometry(rows):
    return {(int(r['row']),int(r['col'])):(float(r['longitude']),float(r['latitude']),float(r['cell_area_km2'])) for r in rows}


def map_cells(ax, cells, values=None, label=None, spacing=.5, outlet=None):
    rects=[Rectangle((lon-spacing/2,lat-spacing/2),spacing,spacing) for lon,lat,area in cells.values()]
    collection=PatchCollection(rects,edgecolor='#6b8797',linewidth=.16 if spacing<.5 else .45,facecolor='#e4edf2' if values is None else None,cmap='viridis')
    if values is not None: collection.set_array(np.array([values.get(k,0) for k in cells])); ax.figure.colorbar(collection,ax=ax,label=label,shrink=.8)
    ax.add_collection(collection); ax.autoscale_view(); ax.set_aspect(1/np.cos(np.deg2rad(np.mean([v[1] for v in cells.values()])))); ax.set(xlabel='Longitude (°E)',ylabel='Latitude (°N)'); ax.grid(False)
    lon,lat=CONFIG['outlet_lon_lat'] if outlet is None else outlet; station=CONFIG['observation_station']; ax.scatter(lon,lat,marker='*',s=95,color='#ba362a',edgecolor='white',lw=.6,label='Model outlet',zorder=5); ax.scatter(station['longitude'],station['latitude'],marker='x',s=35,color='black',label='WAPDA gauge',zorder=6)


def fine_routes(path, cells):
    """Read corrected LDD directions at active cells, without loading the global grid."""
    from netCDF4 import Dataset
    from .basin import DIRS
    r0=min(r for r,c in cells); r1=max(r for r,c in cells)+1
    c0=min(c for r,c in cells); c1=max(c for r,c in cells)+1
    with Dataset(path) as ds:
        ldd=ds['ldd']
        if ldd.dimensions != ('lat','lon'): raise ValueError('Unexpected LDD dimensions')
        lat=ds['lat'][r0:r1]; lon=ds['lon'][c0:c1]; a=ldd[r0:r1,c0:c1]
    for (r,c),(x,y,_) in cells.items():
        if not np.isclose(lat[r-r0],y,atol=1e-8,rtol=0) or not np.isclose(lon[c-c0],x,atol=1e-8,rtol=0):
            raise ValueError('LDD and cell coordinates differ')
        code=a[r-r0,c-c0]
        if np.ma.is_masked(code) or not np.isfinite(code) or code not in (*DIRS,5): raise ValueError('Invalid active LDD code')
        if code==5: continue
        dr,dc=DIRS[int(code)]; dest=(r+dr,c+dc)
        if dest in cells: yield (r,c),dest


def plot_map(f, ax, cells, values=None, label=None):
    map_cells(ax,cells,values,label,spacing=f.spacing,outlet=f.outlet)


def basin(f):
    cells=grid_geometry(read_csv(f.routing_source('cells.csv')))
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
    if f.fine:
        routes=list(fine_routes(f.routing_source('ldd.nc'),cells))
        x,y,u,w=[],[],[],[]
        for k,dest in routes:
            a,b,_=cells[k]; c,d,_=cells[dest]
            x.append(a); y.append(b); u.append(.72*(c-a)); w.append(.72*(d-b))
        ax.quiver(x,y,u,w,angles='xy',scale_units='xy',scale=1,width=.0012,color='#40657e')
    else:
        for r in read_csv(f.source(f.routing/'routing.csv')):
            k=int(r['grid_row']),int(r['grid_col'])
            try: dest=int(r['downstream_row']),int(r['downstream_col'])
            except ValueError: continue
            if k in cells and dest in cells and k!=dest:
                x,y,_=cells[k]; xx,yy,_=cells[dest]; ax.annotate('',(x+.72*(xx-x),y+.72*(yy-y)),(x,y),arrowprops={'arrowstyle':'->','color':'#40657e','lw':.65})
    ax.set_title(f'Provisional Besham catchment — {len(cells)} cells, {sum(v[2] for v in cells.values()):,.0f} km²'); ax.legend(frameon=False,loc='upper right'); f.save(fig,'catchment_routing')
    overlap=defaultdict(float)
    overlaps=read_csv(f.inventory_source('overlap.csv'))
    for r in overlaps: overlap[int(r['grid_row']),int(r['grid_col'])]+=float(r['glacier_polygon_area_in_cell_m2'])/1e6
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:100*overlap[k]/v[2] for k,v in cells.items()},'Polygon overlap (% of cell area)'); ax.set_title('RGI 6.2 glacier polygon coverage within model cells'); ax.legend(frameon=False); f.save(fig,'glacier_cover')
    manifest=read_csv(f.manifest_source()); release=defaultdict(int)
    if f.fine:
        represented=defaultdict(float); ids={r['rgi_id'] for r in manifest}
        for r in overlaps:
            if r['rgi_id'] in ids: represented[int(r['grid_row']),int(r['grid_col'])]+=float(r['glacier_polygon_area_in_cell_m2'])/1e6
        fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:100*min(1,represented[k]/v[2]) for k,v in cells.items()},'Represented coverage (% of cell area)'); ax.set_title('Static glacier cover for included glaciers only'); ax.legend(frameon=False); f.save(fig,'represented_glacier_cover')
    for r in manifest: release[int(r['release_row']),int(r['release_col'])]+=1
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,release,'Glaciers assigned per cell'); ax.set_title('Provisional glacier release cells — not verified termini'); ax.legend(frameon=False); f.save(fig,'release_cells')
    # True outlines from locally available RGI shapefiles, not centroid approximations.
    try:
        import geopandas as gpd
        candidates={r['rgi_id'] for r in read_csv(f.inventory_source('candidates.csv'))}; fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells)
        for region in sorted({gid[6:8] for gid in candidates}):
            paths=[]
            for root in (ROOT/'data/raw/rgi',ROOT/'.runtime-home/OGGM/rgi'):
                paths=sorted(root.rglob(f'{region}_rgi62_*.shp'))
                if paths: break
            if len(paths)!=1: raise FileNotFoundError(f'Unique local RGI {region} shapefile not available')
            for ext in ('.shp','.shx','.dbf','.prj'): f.source(paths[0].with_suffix(ext))
            g=gpd.read_file(paths[0]); g=g[g.RGIId.isin(candidates)].to_crs(4326)
            if len(g): g.plot(ax=ax,color='#3b82b4',linewidth=0,aspect=None,zorder=2)
        ax.set_title('RGI glacier outlines intersecting provisional catchment'); ax.legend(frameon=False); f.save(fig,'glacier_outlines')
    except (FileNotFoundError,ImportError) as exc:
        plt.close('all'); f.notes.append(f'Glacier outlines skipped: {exc}')


def grid_daily(path, variable):
    """Read exported m³/day maps, preserve dates, sum every release cell."""
    from netCDF4 import Dataset, num2date
    with Dataset(path) as nc:
        t=nc['time']; d=np.array([date(x.year,x.month,x.day) for x in num2date(t[:],t.units,getattr(t,'calendar','standard'))],dtype=object)
        v=nc[variable]
        if v.dimensions!=('time','lat','lon') or v.units!='m3 day-1': raise ValueError('Unexpected glacier forcing dimensions or units')
        sums=[]
        for i in range(0,len(d),31):
            a=np.ma.asarray(v[i:i+31],dtype='float64')
            if np.ma.getmaskarray(a).any() or not np.isfinite(a).all() or (a<0).any(): raise ValueError('Missing or invalid glacier forcing')
            sums.append(np.asarray(a.sum(axis=(1,2))))
        if len(set(d))!=len(d) or any(b-a!=timedelta(days=1) for a,b in zip(d,d[1:])): raise ValueError('Unexpected forcing date axis')
        return d,np.concatenate(sums)


def glaciers(f):
    report=read_json(f.source(f.export_report)); rows=read_csv(f.manifest_source())
    cells=grid_geometry(read_csv(f.routing_source('cells.csv')))
    bycell=defaultdict(float)
    for r in rows: bycell[int(r['release_row']),int(r['release_col'])]+=float(r['scaled_melt_m3'])+float(r['scaled_rain_m3'])
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:v/1e9 for k,v in bycell.items()},'Total exported water (km³)'); ax.set_title('Glacier liquid-water input at provisional release cells, 2005–2019'); ax.legend(frameon=False); f.save(fig,'release_volume_map')
    coverage=100*report['represented_overlap_km2']/(report['represented_overlap_km2']+report['missing_overlap_km2']) if f.fine else report['coverage_percent']
    fig,ax=plt.subplots(figsize=(6,4)); volumes=[report['exported_m3'][k]/1e9 for k in ('melt','rain')]; ax.bar(['Melt','Rainfall'],volumes,color=[COLORS['Melt'],COLORS['Rainfall']]); ax.set(ylabel='Exported water (km³)',title=f"Glacier forcing — {report['glaciers']:,} glaciers; {coverage:.3f}% area coverage"); f.save(fig,'exported_volume_breakdown')
    try:
        d,m=grid_daily(f.source(f.maps/'melt_on_glacier_2005_2019.nc'),'melt_on_glacier'); dr,r=grid_daily(f.source(f.maps/'liq_prcp_on_glacier_2005_2019.nc'),'liq_prcp_on_glacier')
    except (FileNotFoundError,ImportError) as exc:
        f.notes.append(f'Daily glacier forcing figures skipped: {exc}'); return
    if d[0] != date.fromisoformat(CONFIG['start']) or d[-1] != date.fromisoformat(CONFIG['end']): raise ValueError('Glacier forcing date coverage mismatch')
    for filename in ('melt_on_glacier_2005_2019.nc','liq_prcp_on_glacier_2005_2019.nc'):
        if f.inputs[str((f.maps/filename).relative_to(ROOT))] != report['outputs' if f.fine else 'output_sha256'][filename]: raise ValueError(f'Glacier forcing checksum differs: {filename}')
    if not np.array_equal(d,dr): raise ValueError('Melt and rain dates differ')
    for name,v in [('melt',m),('rain',r)]:
        if not np.isclose(v.sum(),report['exported_m3'][name],rtol=1e-6,atol=1): raise ValueError(f'{name} map total differs from export report')
    data={'Melt':m/86400,'Rainfall':r/86400}; label='Liquid-water input (m³/s equivalent)'
    fig,ax=plt.subplots(figsize=(11,4)); lines(ax,d,data,label); ax.set_title('Daily glacier forcing (before CWatM routing)'); f.save(fig,'daily_glacier_water')
    fig,ax=plt.subplots(figsize=(7,4)); monthplot(ax,d,data,label); ax.set_title('Monthly glacier forcing climatology'); f.save(fig,'monthly_glacier_water')
    fig,ax=plt.subplots(figsize=(9,4)); yearplot(ax,d,{'Melt':m,'Rainfall':r},'Annual input (km³)',operation='sum',scale=1e-9); ax.set_title('Annual glacier water input'); f.save(fig,'annual_glacier_water')
    f.notes.append('Glacier forcing is pre-routing liquid water; not a tagged contribution to outlet discharge. Non-glacier runoff components are not saved by current CWatM settings.')


def annual_climate(monthly_rows):
    """Fine report contains monthly totals and daily-weighted temperature means."""
    annual={}
    for key,m in sorted(monthly_rows.items()):
        y=key[:4]; a=annual.setdefault(y,dict(days=0,precipitation_mm=0.,temperature_mean_C=0.))
        days=m['days']
        if days<=0: raise ValueError('Invalid climate day count')
        a['days']+=days; a['precipitation_mm']+=m['precipitation_mm']; a['temperature_mean_C']+=days*m['temperature_mean_C']
    for a in annual.values(): a['temperature_mean_C']/=a['days']
    return annual


def climate(f):
    report=read_json(f.source(f.climate_report))
    monthly_rows=report['monthly_basin']; keys=sorted(monthly_rows); dates=[date.fromisoformat(k+'-01') for k in keys]
    fig,axs=plt.subplots(2,1,figsize=(11,6),sharex=True)
    axs[0].bar(dates,[monthly_rows[k]['precipitation_mm'] for k in keys],width=23,color='#397da2'); axs[0].set(ylabel='Precipitation (mm/month)',title='ERA5 basin-area-weighted monthly climate (before CWatM correction)')
    axs[1].plot(dates,[monthly_rows[k]['temperature_mean_C'] for k in keys],color='#bd7041'); axs[1].set_ylabel('Mean temperature (°C)'); f.save(fig,'monthly_climate')
    annual=annual_climate(monthly_rows) if f.fine else report['annual_basin']; years=sorted(annual,key=int); x=list(map(int,years))
    fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True)
    axs[0].bar(x,[annual[y]['precipitation_mm'] for y in years],color='#397da2'); axs[0].set(ylabel='Precipitation (mm/year)',title='ERA5 basin-area-weighted annual climate (before CWatM correction)')
    axs[1].plot(x,[annual[y]['temperature_mean_C'] for y in years],'o-',color='#bd7041'); axs[1].set_ylabel('Mean temperature (°C)'); axs[1].xaxis.set_major_locator(MaxNLocator(integer=True)); f.save(fig,'annual_climate')
    if f.fine:
        path=ROOT/'data/processed/5min/climate_terrain/expected_temperature.csv'
        daily=read_csv(f.verified_source(path,path.parent/'report.json')); dates=np.array([date.fromisoformat(r['date']) for r in daily]); values=np.array([float(r['expected_temperature_C']) for r in daily])
        fig,ax=plt.subplots(figsize=(9,4)); monthplot(ax,dates,{'Terrain-corrected':values},'Temperature (°C)'); ax.set_title('Terrain-corrected daily temperature climatology'); f.save(fig,'corrected_temperature_climatology')


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('group',choices=(*GROUPS,'all'),nargs='?',default='all'); p.add_argument('--format',choices=('png','pdf','both'),default='both'); p.add_argument('--resolution',choices=('5min','30min'),default='30min'); a=p.parse_args()
    groups=GROUPS if a.group=='all' else (a.group,); errors=[]
    for group in groups:
        f=Figures(group,('png','pdf') if a.format=='both' else (a.format,),a.resolution); status='complete'
        try: globals()[group](f)
        except (FileNotFoundError,ImportError) as exc: f.notes.append(str(exc)); status='incomplete'; errors.append(group)
        except Exception as exc: f.notes.append(f'{type(exc).__name__}: {exc}'); status='failed'; errors.append(group)
        finally: plt.close('all')
        if status=='complete' and f.notes: status='complete_with_notes'
        atomic_json(f.out/group/'figure_manifest.json',dict(resolution=f.resolution,status=status,inputs_sha256=f.inputs,figures=f.files,output_sha256={name:sha(ROOT/name) for name in f.files},notes=f.notes))
        print(f'{group}: {status}, {len(f.files)} files',flush=True)
        for note in f.notes: print('  '+note,flush=True)
    if errors: sys.exit('Figure groups failed/incomplete: '+', '.join(errors))

if __name__=='__main__': main()
