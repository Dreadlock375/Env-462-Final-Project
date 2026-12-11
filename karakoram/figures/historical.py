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
from ..common import ROOT, BASIN, OBS, MAPS, HYDROLOGY, CLIMATE, CONFIG, read_csv, read_json, sha, atomic_json

OUT = ROOT / 'results/figures'
Q = 'Discharge (m³/s)'
from .common import HYDRO_COLORS as COLORS, save as save_image, style
GROUPS = ('observations','hydrology','calibration','basin','glaciers','climate')
MONTHS = 'Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec'.split()
style()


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
        key=str(path.relative_to(ROOT)); digest=sha(path)
        if key in self.inputs and self.inputs[key]!=digest: raise ValueError('Input checksum differs during rendering: '+key)
        self.inputs[key]=digest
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
            for ext in self.formats:
                path = folder/f'{name}.{ext}'
                # Legacy explicit dual-format option must keep the figure open.
                if len(self.formats)==1: save_image(fig,path)
                else:
                    fig.tight_layout(); fig.savefig(path,dpi=300,bbox_inches='tight',facecolor='white')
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
    from ..observations import SOURCE, resolve_column, DATE_HEADERS, VALUE_HEADERS, read_date, read_discharge
    if SOURCE.is_file():
        rows=read_csv(f.source(SOURCE))
        dc=resolve_column(list(rows[0]),DATE_HEADERS,'date')
        qc=resolve_column(list(rows[0]),VALUE_HEADERS,'discharge')
        if not dc or not qc: raise ValueError('Original WAPDA CSV lacks date or discharge column')
        rows=[{'date':read_date(r[dc]).isoformat(),'q':read_discharge(r[qc])} for r in rows if any(r.values())]
        d,v=date_series(rows,['q']); title='Original WAPDA station CSV'
    else:
        d,v=date_series(read_csv(f.source(OBS/'daily.csv')),['discharge_m3s']); v={'q':v['discharge_m3s']}
        title='Prepared WAPDA observations'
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
    fig,ax=plt.subplots(figsize=(12,4)); lines(ax,d,data);ax.axvline(boundary,color='.5',ls='--');ax.set_title('Historical discharge');f.save(fig,'historical_hydrograph')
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
    peaks=report['scores']['full']['end_of_day']['annual_peaks'];fig,axs=plt.subplots(2,1,figsize=(9,6),sharex=True)
    for ax,key,label in zip(axs,('relative_error_pct','timing_error_days'),('Magnitude error (%)','Timing error (days)')):
        ax.bar([r['year'] for r in peaks],[r[key] for r in peaks]);ax.axhline(0,color='.4');ax.set_ylabel(label)
    axs[0].set_title('Annual peak errors (end of day)');f.save(fig,'peak_errors')
    production_storage(f, d, data)


def production_storage(f, d=None, data=None):
    report_path=f.evaluation/'report.json'
    if d is None:
        d,v=date_series(read_csv(f.verified_source(f.evaluation/'daily_paired.csv',report_path)),['observed_m3s','daily_mean_m3s'])
        data={'Observed':v['observed_m3s'],'Daily mean':v['daily_mean_m3s']}
    fig,ax=plt.subplots(figsize=(10,4));lines(ax,d,{'Simulated daily mean':np.cumsum(data['Daily mean'])*86400/1e9,'Observed (assuming daily mean)':np.cumsum(data['Observed'])*86400/1e9},'Cumulative volume (km³)');ax.set_title('Cumulative discharge');f.save(fig,'cumulative_volume')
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
        from ..hydrology import SENSITIVITY, COMBINED
        groups=[('sensitivity',list(SENSITIVITY)),('combined',['precip_070',*COMBINED])]
    for tag,names in groups:
        names=[n for n in names if n in cases]
        if not names: f.notes.append(f'{tag}: no candidates in report'); continue
        fig,axs=plt.subplots(1,3,figsize=(12,max(3.8,len(names)*.42)),sharey=True)
        for ax,k,label in zip(axs,['nse','bias_pct','annual_peak_abs_relative_error_pct'],['NSE','Bias (%)','Peak magnitude MAE (%)']):
            ax.barh(names,[cases[n][k] for n in names],color=[COLORS['Calibrated'] if n==selected else '#9aa9b6' for n in names]); ax.set_xlabel(label); ax.axvline(0,color='.5',lw=.5)
        axs[0].invert_yaxis(); fig.suptitle(f'{tag.capitalize()} calibration candidates — 2006–2012; selected: {selected}'); f.save(fig,tag+'_candidates')


from .catchment import grid_geometry, map_cells, fine_routes, plot_map, basin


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
    fig,ax=plt.subplots(figsize=(10,5.7)); plot_map(f,ax,cells,{k:v/1e9 for k,v in bycell.items()},'Total exported water (km³)'); ax.set_title('Glacier liquid-water input at release cells, 2005–2019'); ax.legend(frameon=False); f.save(fig,'release_volume_map')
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
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('group',choices=(*GROUPS,'all'),nargs='?',default='all'); p.add_argument('--format',choices=('png','pdf','both'),default='png'); p.add_argument('--resolution',choices=('5min','30min'),default='30min'); a=p.parse_args()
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


def paired_hydrology(f):
    """Render the transient/fixed comparison from the authenticated underlying series."""
    from ..common import require
    from ..final_validation import period_metrics
    fixed=f.evaluation/'daily_paired.csv'
    d,v=date_series(read_csv(f.verified_source(fixed,f.evaluation/'report.json')),['observed_m3s','end_of_day_m3s','daily_mean_m3s'])
    root=ROOT/'results/5min/glaciers/transient/basin'; report=root/'cwatm/report.json'
    receipt=read_json(f.source(report)); require(receipt['status']=='BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL','Transient historical stage incomplete')
    rows=read_csv(f.verified_source(root/'cwatm/budget_daily.csv',report)); bydate={r['date']:r for r in rows}
    require(len(bydate)==len(rows) and len(d)==5113 and d[0]==date(2006,1,1) and d[-1]==date(2019,12,31) and all(b-a==timedelta(days=1) for a,b in zip(d,d[1:])), 'Incomplete historical date coverage')
    paired=read_csv(f.source(root/'comparison_daily.csv')); fields=['observed_m3s','fixed_end_of_day_m3s','fixed_daily_mean_m3s','transient_end_of_day_m3s','transient_daily_mean_m3s']; dp,p=date_series(paired,fields)
    require(np.array_equal(dp,d),'Transient comparison dates differ')
    expected=[v['observed_m3s'],v['end_of_day_m3s'],v['daily_mean_m3s'],np.array([float(bydate[str(t)]['outlet_end_m3s']) for t in d]),np.array([float(bydate[str(t)]['outlet_m3'])/86400 for t in d])]
    require(all(np.isfinite(a).all() and (a>=0).all() and np.allclose(a,p[k],rtol=1e-10,atol=1e-7) for k,a in zip(fields,expected)),'Transient comparison does not reconcile to source outputs')
    cut=date.fromisoformat(CONFIG['calibration_end']); masks={'full':np.ones(len(d),bool),'calibration':d<=cut,'validation':d>cut}
    for convention,title in [('end_of_day','End-of-day discharge'),('daily_mean','Daily-mean discharge')]:
        data={'Observed':p['observed_m3s'],'Fixed geometry':p['fixed_'+convention+'_m3s'],'Transient geometry':p['transient_'+convention+'_m3s']}
        for name,mask in masks.items():
            fig,ax=plt.subplots(figsize=(12,4)); lines(ax,d[mask],{k:a[mask] for k,a in data.items()}); ax.set_title(f'{title} | {name.capitalize()} ({d[mask][0].year}–{d[mask][-1].year})')
            if name=='full': ax.axvline(cut+timedelta(days=1),color='.5',ls='--',lw=.8)
            f.save(fig,f'{convention}_{name}_hydrograph')
        fig,ax=plt.subplots(figsize=(8,4)); monthplot(ax,d,data); ax.set_title(title+' | monthly climatology'); f.save(fig,convention+'_monthly_climatology')
        fig,ax=plt.subplots(figsize=(8,4)); yearplot(ax,d,data); ax.set_title(title+' | annual maxima'); f.save(fig,convention+'_annual_maxima')
        fig,ax=plt.subplots(figsize=(8,4)); monthplot(ax,d,{k:a-data['Observed'] for k,a in data.items() if k!='Observed'},'Mean bias (m³/s)'); ax.axhline(0,color='.5'); ax.set_title(title+' | monthly bias'); f.save(fig,convention+'_monthly_bias')
        fig,ax=plt.subplots(figsize=(8,4));
        for k,a in data.items():
            x,y=duration(a); ax.plot(x,y,label=k,color=COLORS[k])
        ax.set(xlabel='Exceedance probability (%)',ylabel=Q,title=title+' | flow duration'); ax.legend(); f.save(fig,convention+'_flow_duration')
        fig,axes=plt.subplots(1,2,figsize=(9,4.5),sharex=True,sharey=True); upper=max(a.max() for a in data.values())
        for ax,k in zip(axes,('Fixed geometry','Transient geometry')):
            ax.scatter(data['Observed'],data[k],s=5,alpha=.25,color=COLORS[k]); ax.plot([0,upper],[0,upper],'--',color='.5'); ax.set(xlabel='Observed (m³/s)',ylabel='Simulated (m³/s)',title=k,aspect='equal')
        fig.suptitle(title); f.save(fig,convention+'_scatter')
        scores={(k,period):period_metrics(a[m],data['Observed'][m],list(d[m])) for k,a in data.items() if k!='Observed' for period,m in masks.items()}
        fig,axes=plt.subplots(2,3,figsize=(11,6)); periods=['calibration','validation']; x=np.arange(2)
        for ax,key,label in zip(axes.flat,('nse','kge','bias_pct','annual_peak_abs_relative_error_pct','annual_peak_mean_abs_timing_error_days','april_june_bias_pct'),('NSE','KGE','Bias (%)','Peak magnitude MAE (%)','Peak timing MAE (days)','April–June bias (%)')):
            for i,k in enumerate(('Fixed geometry','Transient geometry')): ax.bar(x+(i-.5)*.34,[scores[k,w][key] for w in periods],width=.34,color=COLORS[k],label=k)
            ax.set(xticks=x,xticklabels=['Calibration','Validation'],ylabel=label); ax.axhline(0,color='.5',lw=.6)
        axes[0,0].legend(fontsize=8); fig.suptitle(title); f.save(fig,convention+'_evaluation_metrics')
        fig,axes=plt.subplots(2,1,figsize=(10,6),sharex=True)
        for i,k in enumerate(('Fixed geometry','Transient geometry')):
            peaks=scores[k,'full']['annual_peaks']; years=np.array([r['year'] for r in peaks]);
            for ax,key,label in zip(axes,('relative_error_pct','timing_error_days'),('Peak magnitude error (%)','Peak timing error (days)')):
                ax.bar(years+(i-.5)*.34,[r[key] for r in peaks],width=.34,label=k,color=COLORS[k]); ax.set_ylabel(label); ax.axhline(0,color='.5',lw=.6)
        axes[0].legend(); fig.suptitle(title+' | annual peak errors'); f.save(fig,convention+'_peak_errors')
    f.notes.append('WAPDA averaging convention is unconfirmed. Fixed and transient daily-mean and end-of-day series are displayed separately.')
