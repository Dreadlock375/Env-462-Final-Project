"""Canonical ensemble plots shared by analysis, diagnostics and standalone figures."""
import numpy as np
import pandas as pd
from .common import COLORS, LABELS, plt, style, save as save_image


def analysis_plots(out,tables,g):
    from ..ensemble_analysis import SEASONS, WINDOWS
    from .. import ensemble_run as er
    style()
    a=tables['annual_hydrology_analysis']
    def save(fig,name): save_image(fig,out/(name+'.png'))
    def trajectory(frame,field,scale,label,name):
        fig,ax=plt.subplots(figsize=(9,4.8))
        for s in er.SCENARIOS:
            p=frame[frame.scenario==s].pivot(index='year',columns='model',values=field)/scale
            ax.fill_between(p.index.to_numpy(),p.min(axis=1).to_numpy(),p.max(axis=1).to_numpy(),color=COLORS[s],alpha=.15)
            ax.plot(p.index,p.median(axis=1),color=COLORS[s],label=LABELS[s],lw=2)
        ax.set(xlabel='Year',ylabel=label); ax.legend(title='Median and GCM range'); save(fig,name)
    trajectory(g,'basin_area_m2',1e6,'Glacier area (km²)','glacier_area')
    trajectory(g,'transient_ice_volume_m3',1e9,'Dynamic ice volume (km³)','dynamic_ice_volume')
    trajectory(a,'glacier_melt_m3_11yr',1e9,'On-glacier melt (km³/yr, 11-year mean)','glacier_melt')
    trajectory(a,'mean_discharge_m3s_11yr',1,'Besham discharge (m³/s, 11-year mean)','mean_discharge')
    trajectory(a,'peak_daily_mean_m3s_11yr',1,'Annual maximum daily mean (m³/s, 11-year mean)','annual_peak_discharge')
    trajectory(a,'minimum_august_snow_storage_m3',1e9,'Minimum August snow storage (km³ water equivalent)','snow_storage')
    se=tables['seasonal_scenario']; fig,ax=plt.subplots(figsize=(9,4.8)); x=np.arange(len(SEASONS))
    for i,s in enumerate(er.SCENARIOS):
        v=se[se.scenario==s].set_index('season').loc[list(SEASONS)]; ax.bar(x+(i-1)*.25,v['median'],.24,color=COLORS[s],label=LABELS[s])
    ax.set(xticks=x,xticklabels=list(SEASONS),ylabel='Median individual discharge change (%)',title='2081–2100 relative to 2021–2040'); ax.axhline(0,color='black',lw=.7); ax.legend(); save(fig,'seasonal_discharge')
    mm=tables['monthly_discharge']; fig,axes=plt.subplots(1,3,figsize=(13,4),sharey=True)
    for ax,s in zip(axes,er.SCENARIOS):
        for w,ls in [('early','--'),('late','-')]:
            z=mm[(mm.scenario==s)&(mm.window==w)].pivot(index='month',columns='model',values='mean_m3s'); ax.plot(z.index,z.median(axis=1),ls=ls,color=COLORS[s],label=str(WINDOWS[w][0])+'–'+str(WINDOWS[w][1])); ax.fill_between(z.index.to_numpy(),z.min(axis=1).to_numpy(),z.max(axis=1).to_numpy(),alpha=.09,color=COLORS[s])
        ax.set(title=LABELS[s],xlabel='Month',xticks=[1,4,7,10,12]); ax.legend()
    axes[0].set_ylabel('Mean daily discharge (m³/s)'); save(fig,'monthly_discharge')
    f=tables['event_frequency_scenario']; f=f[f.threshold_id=='fixed_11589'].set_index('scenario').loc[list(er.SCENARIOS)]; fig,ax=plt.subplots(figsize=(8,4.6)); x=np.arange(3)
    ax.bar(x-.18,f.early_median,.36,label='2021–2040'); ax.bar(x+.18,f.late_median,.36,label='2081–2100'); ax.set(xticks=x,xticklabels=list(LABELS.values()),ylabel='Median events per decade (>11,589 m³/s)'); ax.legend(); save(fig,'high_flow_frequency')


def diagnostic_plots(out,tables,analysis):
    from ..ensemble_diagnostics import GRID
    style()
    from matplotlib.colors import TwoSlopeNorm
    def save(fig,name): save_image(fig,out/(name+'.png'))
    cells=tables['snow_cell_changes']; maps=cells.groupby(['scenario']+GRID).delta_m3.median().reset_index(); limit=max(abs(maps.delta_m3.min()),abs(maps.delta_m3.max()),1.)/1e6
    fig,axes=plt.subplots(1,3,figsize=(13,4),sharex=True,sharey=True,layout='constrained')
    for ax,s in zip(axes,LABELS):
        v=maps[maps.scenario==s]; sc=ax.scatter(-180+(v.col+.5)/12,90-(v.row+.5)/12,c=v.delta_m3/1e6,s=5,marker='s',cmap='RdBu',norm=TwoSlopeNorm(vmin=-limit,vcenter=0,vmax=limit),linewidths=0); ax.set(title=LABELS[s],xlabel='Longitude (°E)',aspect='equal')
    axes[0].set_ylabel('Latitude (°N)'); fig.colorbar(sc,ax=axes,label='Median net snow storage change (million m³/cell)'); save(fig,'snow_storage_change_map')
    elev=tables['snow_elevation'].groupby(['scenario','elevation_band_m']).net_change_m3.median().reset_index(); fig,ax=plt.subplots(figsize=(8,5),layout='constrained')
    for s in LABELS:
        v=elev[elev.scenario==s]; ax.plot(v.net_change_m3/1e9,v.elevation_band_m+250,marker='o',color=COLORS[s],label=LABELS[s])
    ax.axvline(0,color='gray',lw=.8); ax.set(xlabel='Median net snow storage change (km³ per band)',ylabel='Elevation band midpoint (m)'); ax.legend(); save(fig,'snow_elevation')
    j=tables['glacier_jump_attribution']; fig,ax=plt.subplots(figsize=(9,5),layout='constrained'); x=np.arange(len(j)); ax.bar(x-.18,j.change_pct,.36,label='Area'); ax.bar(x+.18,j.combined_stock_change_pct,.36,label='Combined stock'); ax.set(xticks=x,xticklabels=[f'{m.split("-")[0]} / {LABELS[s]} / {y}' for m,s,y in zip(j.model,j.scenario,j.year)],ylabel='Annual change (%)'); ax.tick_params(axis='x',rotation=45); ax.legend();
    if j.empty: ax.set_xticks([])
    save(fig,'glacier_jump_area_stock')
    ex=pd.read_csv(analysis/'empirical_annual_maxima.csv'); fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True,layout='constrained')
    for ax,s in zip(axes,LABELS):
        for (m,w),v in ex[ex.scenario==s].groupby(['model','window']):
            v=v.sort_values('empirical_return_period_years'); ax.plot(v.empirical_return_period_years,v.peak_m3s,color=COLORS[s],alpha=.55,ls='--' if w=='early' else '-');
        ax.set(xscale='log',title=LABELS[s],xlabel='Empirical plotting position (years)')
    axes[0].set_ylabel('Annual maximum daily mean (m³/s)'); fig.suptitle('Dashed: 2021–2040; solid: 2081–2100; one curve per GCM'); save(fig,'empirical_annual_maxima')

def report_plots(out,t):
    style()
    def save(fig,name): save_image(fig,out/(name+'.png'))
    m=t['member_summary']; fields=['area_change_pct','dynamic_volume_change_pct','mean_q_change_pct','annual_peak_change_pct']; names=['Area','Dynamic ice volume','Mean Q','Mean annual maximum Q']
    fig,axes=plt.subplots(1,4,figsize=(12,7),sharey=True); order=m.sort_values(['scenario','model']); yy=np.arange(len(order)); colors=[COLORS[s] for s in order.scenario]
    for ax,c,n in zip(axes,fields,names): ax.barh(yy,order[c],color=colors); ax.axvline(0,color='gray',lw=.7); ax.set(title=n,xlabel='Change (%)')
    axes[0].set_yticks(yy,[f'{x.model} / {LABELS[x.scenario]}' for x in order.itertuples()]); axes[0].invert_yaxis(); fig.suptitle('Individual member changes: geometry 2020–2101; flow late vs early century'); save(fig,'member_changes')
    fig,ax=plt.subplots(figsize=(9,4));
    for i,s in enumerate(LABELS):
        x=m[m.scenario==s]; ax.scatter(x.peak_water_year,np.full(len(x),i)+np.linspace(-.15,.15,len(x)),color=COLORS[s],alpha=.75); ax.scatter(x.peak_water_year.median(),i,marker='D',s=85,color=COLORS[s],edgecolor='black',zorder=4)
    ax.set(yticks=range(3),yticklabels=list(LABELS.values()),xlabel='Year of maximum centred 11-year on-glacier melt',title='Individual GCM peaks and scenario median (diamond)'); save(fig,'peak_water_timing')
    h=t['historical_comparison']; h=h[h.definition_matched.astype(str).str.lower()=='true']; fig,axes=plt.subplots(1,2,figsize=(10,4),sharey=True)
    for ax,c,title in zip(axes,['mean_change_pct','p99_change_pct'],['Mean discharge','99th percentile']):
        for i,s in enumerate(LABELS):
            for w,offset,marker in [('early',-.12,'o'),('late',.12,'s')]:
                x=h[(h.scenario==s)&(h.window==w)][c]; ax.plot([x.min(),x.max()],[i+offset]*2,color=COLORS[s]); ax.scatter(x.median(),i+offset,marker=marker,color=COLORS[s])
        ax.axvline(0,color='gray',lw=.7); ax.set(title=title,xlabel='Change from historical daily-mean statistic (%)')
    axes[0].set_yticks(range(3),list(LABELS.values())); fig.suptitle('Median and GCM range: circles 2021–2040, squares 2081–2100'); save(fig,'historical_change')
    f=t['event_frequency_scenario']; fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,s in zip(axes,LABELS):
        x=f[(f.scenario==s)&f.threshold_id.str.startswith('fixed_')].sort_values('threshold_m3s'); ax.plot(x.threshold_m3s,x.early_median,'o--',color=COLORS[s],label='2021–2040'); ax.plot(x.threshold_m3s,x.late_median,'s-',color=COLORS[s],label='2081–2100'); ax.set(title=LABELS[s],xlabel='Threshold (m³/s)'); ax.legend()
    axes[0].set_ylabel('Median events per decade'); save(fig,'threshold_sensitivity')
    timing=t['annual_peak_month']; fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True); months=np.arange(1,13)
    for ax,s in zip(axes,LABELS):
        for w,off in [('early',-.18),('late',.18)]:
            z=timing[(timing.scenario==s)&(timing.window==w)].pivot(index='peak_month',columns='model',values='annual_maxima').reindex(index=months,columns=m[m.scenario==s].model).fillna(0); ax.bar(months+off,z.mean(axis=1)/20*100,.36,label={'early':'2021–2040','late':'2081–2100'}[w])
        ax.set(title=LABELS[s],xlabel='Month',xticks=[1,4,7,10,12]); ax.legend()
    axes[0].set_ylabel('Mean member annual peak share (%)'); save(fig,'annual_peak_timing')



def severity_plot(out, t):
    """Member-level median high-flow event magnitude and duration by window."""
    from matplotlib.lines import Line2D
    style(); fig,axes=plt.subplots(1,2,figsize=(10,4.5)); t=t[t.threshold_id=='fixed_11589']
    for ax,col,label in zip(axes,('median_peak_m3s','median_span_days'),('Median event peak (m³/s)','Median event duration (days)')):
        for i,s in enumerate(LABELS):
            for w,offset,marker in [('early',-.12,'o'),('late',.12,'s')]:
                v=t[(t.scenario==s)&(t.window==w)][col].dropna(); ax.scatter(v,np.full(len(v),i+offset),marker=marker,color=COLORS[s],alpha=.65)
        ax.set(yticks=range(3),yticklabels=list(LABELS.values()),xlabel=label)
    axes[1].legend(handles=[Line2D([0],[0],marker=m,color='.4',linestyle='none',label=w) for m,w in [('o','2021–2040'),('s','2081–2100')]],loc='lower right')
    fig.suptitle('High-flow events above 11,589 m³/s'); save_image(fig,out/'event_severity.png')
