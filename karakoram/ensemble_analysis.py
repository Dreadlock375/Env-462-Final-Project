"""Read-only analysis of the frozen 15-member production index."""
from __future__ import annotations
import argparse
import csv
import hashlib
from pathlib import Path
import shutil
import tempfile
import numpy as np
import pandas as pd
from .common import ROOT, sha, read_json, atomic_json, require
from . import ensemble_run as er

BASE = ROOT/'results/5min/future/ensemble'
HIST = ROOT/'results/5min/glaciers/transient/basin/comparison_daily.csv'
KEY = ['model','scenario']
WINDOWS = {'early': (2021,2040), 'late': (2081,2100)}
SEASONS = {'DJF':[12,1,2], 'MAM':[3,4,5], 'JJA':[6,7,8], 'SON':[9,10,11], 'AMJ':[4,5,6], 'JA':[7,8]}
THRESHOLDS = (10000.,11589.,13000.,15000.)
COLORS = dict(ssp126='#0072B2',ssp370='#D55E00',ssp585='#CC79A7')
LABELS = dict(ssp126='SSP1-2.6',ssp370='SSP3-7.0',ssp585='SSP5-8.5')
SOURCE_KEYS = dict(orchestration='ensemble_run',projection='ensemble_projection',forcing='ensemble_forcing',acquisition_controller='ensemble_acquisition',retention='ensemble_compact')


def unchanged(production,r,h):
    require(sha(production/'report.json')==h and all(sha(production/n)==v for n,v in r['outputs'].items()),'Production index changed or checksum differs')


def audit(production,source_dir):
    """Authenticate consolidated tables and reuse the production member validator."""
    production=Path(production); h=sha(production/'report.json'); r=read_json(production/'report.json')
    require(r['status']=='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL' and r['completed']==r['expected']==15 and not r['failed'] and r['period']==[2020,2100],'Full production not complete')
    require(set(r['outputs'])=={'member_status.csv',*er.FILES},'Unexpected output manifest')
    require(r['row_counts']=={k:15*v for k,v in er.COUNTS.items()},'Unexpected report row counts')
    unchanged(production,r,h)
    for key,stem in SOURCE_KEYS.items():
        require(sha(Path(source_dir)/(stem+'.py'))==r['source_sha256'][key],'Frozen controller differs: '+stem)
    status=pd.read_csv(production/'member_status.csv',keep_default_na=False)
    rec={(m['model'],m['scenario']):m for m in r['members']}
    require(len(status)==len(r['members'])==15 and set(rec)==set(er.ALL) and set(status[KEY].itertuples(index=False,name=None))==set(er.ALL) and (status.status=='COMPLETE').all(),'Invalid member index')
    for row in status.to_dict('records'):
        m=rec[(row['model'],row['scenario'])]
        require(all(row[k]==m[k] for k in ('report','report_sha256','archive','archive_sha256')),'Status/report metadata differs')
    tables={}
    for name in er.FILES:
        by_pair={p:[] for p in er.ALL}
        with (production/name).open(newline='',encoding='utf-8-sig') as f:
            for row in csv.DictReader(f):
                pair=(row.pop('model'),row.pop('scenario'))
                require(pair in by_pair,'Unexpected member in '+name); by_pair[pair].append(row)
        tables[name]=by_pair
    for pair in er.ALL:
        er.validate_tables(lambda name: iter(tables[name][pair]))
    del tables
    frames=[pd.read_csv(production/name) for name in er.FILES]; d,a,g,b=frames
    for f,name in zip(frames,er.FILES):
        require(len(f)==r['row_counts'][name] and not f.isna().any().any() and np.isfinite(f.select_dtypes(include='number').to_numpy()).all(),'Missing/nonfinite records: '+name)
    require(np.allclose(b.next_dynamic_m3-b.previous_dynamic_m3,b.dynamic_reclassification_m3,rtol=1e-10,atol=.05),'Dynamic stock ledger differs')
    require(np.allclose(b.next_fixed_domain_m3-b.previous_fixed_domain_m3,-b.dynamic_reclassification_m3,rtol=1e-10,atol=.05),'Domain stock ledger differs')
    d.date=pd.to_datetime(d.date,format='%Y-%m-%d'); d['year']=d.date.dt.year; d['month']=d.date.dt.month
    for f in frames:
        f.sort_values(KEY+(['date'] if f is d else ['year']),inplace=True); f.reset_index(drop=True,inplace=True)
    unchanged(production,r,h)
    return r,h,d,a,g,b


def change(early,late):
    require(np.isfinite([early,late]).all() and early>0,'Invalid relative-change baseline')
    return 100*(late/early-1)


def peak_water(years,values):
    s=pd.Series(np.asarray(values,dtype=float),index=np.asarray(years)).rolling(11,center=True,min_periods=11).mean().dropna()
    require(len(s)>0 and np.isfinite(s).all(),'Incomplete peak-water series')
    y=int(s.idxmax()); return y,float(s.loc[y]),bool(y in (s.index[0],s.index[-1]))


def events(frame,threshold):
    """Strict exceedance; three intervening non-exceedance days separate events."""
    x=frame.loc[frame.daily_mean_m3s>threshold,['date','daily_mean_m3s']].copy()
    if x.empty: return []
    x['event']=x.date.diff().dt.days.ge(4).cumsum(); rows=[]
    for _,v in x.groupby('event'):
        start,end=v.date.iloc[0],v.date.iloc[-1]; peak=v.loc[v.daily_mean_m3s.idxmax()]
        rows.append(dict(start=str(start.date()),end=str(end.date()),peak_date=str(peak.date.date()),peak_m3s=float(peak.daily_mean_m3s),span_days=(end-start).days+1,exceedance_days=len(v)))
    return rows


def historical(path):
    if path is None or not path.is_file(): return None,None
    hsh=sha(path); h=pd.read_csv(path)
    cols=['date','observed_m3s','transient_daily_mean_m3s','transient_end_of_day_m3s']
    require(set(cols)<=set(h),'Historical paired table schema differs'); h=h[cols].copy()
    h.date=pd.to_datetime(h.date,format='%Y-%m-%d'); h.sort_values('date',inplace=True)
    require(np.array_equal(h.date.to_numpy(),pd.date_range('2006-01-01','2019-12-31').to_numpy()),'Historical calendar differs')
    require(np.isfinite(h[cols[1:]].to_numpy()).all() and (h[cols[1:]]>=0).all().all(),'Invalid historical discharge')
    require(sha(path)==hsh,'Historical input changed'); return h,hsh


def summarize(d,a,g,b,h):
    members=[]; seasonal=[]; event_rows=[]; freq=[]; anomalies=[]; annual_extremes=[]; hist_rows=[]; comparisons=[]; monthly=[]
    thresholds={f'fixed_{int(t)}':t for t in THRESHOLDS}
    if h is not None:
        thresholds['historical_simulated_p99']=float(h.transient_daily_mean_m3s.quantile(.99))
        for col in ('observed_m3s','transient_daily_mean_m3s','transient_end_of_day_m3s'):
            hist_rows.append(dict(series=col,period='2006–2019',days=len(h),mean_m3s=h[col].mean(),p99_m3s=h[col].quantile(.99),maximum_m3s=h[col].max(),maximum_date=str(h.loc[h[col].idxmax(),'date'].date())))
    for (m,s),z in a.groupby(KEY,sort=True):
        base=dict(model=m,scenario=s); row=base.copy()
        dd=d[(d.model==m)&(d.scenario==s)]; gg=g[(g.model==m)&(g.scenario==s)]; bb=b[(b.model==m)&(b.scenario==s)]
        for field,label in [('basin_area_m2','area'),('transient_ice_volume_m3','dynamic_volume'),('combined_dynamic_and_proxy_stock_m3','combined_stock')]:
            row[label+'_change_pct']=change(gg[field].iloc[0],gg[field].iloc[-1])
        aa={k:z[z.year.between(*w)] for k,w in WINDOWS.items()}; ds={k:dd[dd.year.between(*w)] for k,w in WINDOWS.items()}
        row['early_mean_q_m3s']=ds['early'].daily_mean_m3s.mean(); row['late_mean_q_m3s']=ds['late'].daily_mean_m3s.mean()
        row['mean_q_change_pct']=change(row['early_mean_q_m3s'],row['late_mean_q_m3s'])
        for field,label in [('peak_daily_mean_m3s','annual_peak'),('glacier_melt_m3','glacier_melt'),('glacier_rain_m3','glacier_rain'),('precipitation_m3','non_glacier_precipitation')]:
            row[label+'_change_pct']=change(aa['early'][field].mean(),aa['late'][field].mean())
        y,p,edge=peak_water(z.year,z.glacier_melt_m3/1e9)
        row.update(peak_water_year=y,peak_water_km3_per_year=p,peak_water_boundary=edge,august_snow_2020_km3=z.minimum_august_snow_storage_m3.iloc[0]/1e9,august_snow_2100_km3=z.minimum_august_snow_storage_m3.iloc[-1]/1e9,year_end_snow_change_km3=(z.snow_storage_end_m3.iloc[-1]-z.snow_storage_end_m3.iloc[0])/1e9,max_annual_abs_balance_residual_pct=z.catchment_residual_pct.abs().max(),boundary_dynamic_reclassification_km3=bb.dynamic_reclassification_m3.sum()/1e9,maximum_daily_mean_m3s=dd.daily_mean_m3s.max(),maximum_date=str(dd.loc[dd.daily_mean_m3s.idxmax(),'date'].date()))
        members.append(row)
        for season,months in SEASONS.items():
            means={k:v.loc[v.month.isin(months),'daily_mean_m3s'].mean() for k,v in ds.items()}
            seasonal.append(dict(**base,season=season,early_mean_m3s=means['early'],late_mean_m3s=means['late'],change_pct=change(means['early'],means['late'])))
        for k,v in ds.items():
            for month,mv in v.groupby('month'):
                monthly.append(dict(**base,window=k,month=month,mean_m3s=mv.daily_mean_m3s.mean()))
            if h is not None:
                for col in ('observed_m3s','transient_daily_mean_m3s','transient_end_of_day_m3s'):
                    # Only the simulated daily mean is definition-matched to future daily mean.
                    hs=h[col]; future=v.daily_mean_m3s
                    comparisons.append(dict(**base,window=k,historical_series=col,definition_matched=col=='transient_daily_mean_m3s',mean_change_pct=change(hs.mean(),future.mean()),p99_change_pct=change(hs.quantile(.99),future.quantile(.99)),historical_max_m3s=hs.max(),future_max_m3s=future.max()))
            for name,t in thresholds.items():
                e=events(v,t); freq.append(dict(**base,window=k,threshold_id=name,threshold_m3s=t,events=len(e),events_per_decade=len(e)/2,exceedance_days=int((v.daily_mean_m3s>t).sum())))
                event_rows.extend(dict(**base,window=k,threshold_id=name,threshold_m3s=t,**r) for r in e)
            ranked=aa[k].sort_values('peak_daily_mean_m3s',ascending=False)
            for rank,r in enumerate(ranked.itertuples(),1):
                annual_extremes.append(dict(**base,window=k,year=r.year,peak_date=r.peak_daily_mean_date,peak_m3s=r.peak_daily_mean_m3s,rank=rank,empirical_return_period_years=(len(ranked)+1)/rank))
        for field in ('basin_area_m2','transient_ice_volume_m3','combined_dynamic_and_proxy_stock_m3'):
            pct=gg[field].pct_change(fill_method=None)*100
            for i in pct.index[pct.abs()>=5]:
                anomalies.append(dict(**base,year=int(gg.loc[i,'year']),metric=field,change_pct=pct.loc[i],block_boundary=int(gg.loc[i,'year']) in [x[0] for x in er.BLOCKS[1:]]))
    x=pd.DataFrame(members); se=pd.DataFrame(seasonal); fr=pd.DataFrame(freq); sm=[]
    for s,v in x.groupby('scenario'):
        for col in v.select_dtypes(include='number').columns:
            vals=v[col]; sm.append(dict(scenario=s,metric=col,n=len(vals),median=vals.median(),minimum=vals.min(),maximum=vals.max(),n_positive=int((vals>0).sum()) if col.endswith('_change_pct') else None,n_negative=int((vals<0).sum()) if col.endswith('_change_pct') else None))
    sr=se.groupby(['scenario','season']).change_pct.agg(['median','min','max']).reset_index()
    fc=fr.pivot(index=KEY+['threshold_id','threshold_m3s'],columns='window',values='events_per_decade').reset_index(); fc['delta']=fc.late-fc.early
    fs=fc.groupby(['scenario','threshold_id','threshold_m3s']).agg(early_median=('early','median'),late_median=('late','median'),n_decreasing=('delta',lambda v:int((v<0).sum())),n_increasing=('delta',lambda v:int((v>0).sum()))).reset_index()
    annual=a.copy()
    for col in ['mean_discharge_m3s','peak_daily_mean_m3s','glacier_melt_m3']:
        annual[col+'_11yr']=annual.groupby(KEY)[col].transform(lambda v:v.rolling(11,center=True,min_periods=11).mean())
    return dict(member_summary=x,scenario_summary=pd.DataFrame(sm),seasonal_member=se,seasonal_scenario=sr,event_frequency_member=fr,event_frequency_scenario=fs,high_flow_events=pd.DataFrame(event_rows,columns=KEY+['window','threshold_id','threshold_m3s','start','end','peak_date','peak_m3s','span_days','exceedance_days']),empirical_annual_maxima=pd.DataFrame(annual_extremes),geometry_jump_screen=pd.DataFrame(anomalies,columns=KEY+['year','metric','change_pct','block_boundary']),historical_summary=pd.DataFrame(hist_rows),historical_comparison=pd.DataFrame(comparisons),monthly_discharge=pd.DataFrame(monthly),annual_hydrology_analysis=annual)


def figures(out,tables,g):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.2,'axes.axisbelow':True})
    a=tables['annual_hydrology_analysis']
    def save(fig,name):
        fig.tight_layout(); fig.savefig(out/(name+'.png'),dpi=200,bbox_inches='tight'); plt.close(fig)
    def trajectory(frame,field,scale,label,name):
        fig,ax=plt.subplots(figsize=(9,4.8))
        for s in er.SCENARIOS:
            p=frame[frame.scenario==s].pivot(index='year',columns='model',values=field)/scale
            ax.fill_between(p.index,p.min(axis=1),p.max(axis=1),color=COLORS[s],alpha=.15)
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
    ax.set(xticks=x,xticklabels=list(SEASONS),ylabel='Median individual discharge change (%)'); ax.axhline(0,color='black',lw=.7); ax.legend(); save(fig,'seasonal_discharge')
    mm=tables['monthly_discharge']; fig,axes=plt.subplots(1,3,figsize=(13,4),sharey=True)
    for ax,s in zip(axes,er.SCENARIOS):
        for w,ls in [('early','--'),('late','-')]:
            z=mm[(mm.scenario==s)&(mm.window==w)].pivot(index='month',columns='model',values='mean_m3s'); ax.plot(z.index,z.median(axis=1),ls=ls,color=COLORS[s],label=str(WINDOWS[w][0])+'–'+str(WINDOWS[w][1])); ax.fill_between(z.index,z.min(axis=1),z.max(axis=1),alpha=.09,color=COLORS[s])
        ax.set(title=LABELS[s],xlabel='Month',xticks=[1,4,7,10,12]); ax.legend()
    axes[0].set_ylabel('Mean daily discharge (m³/s)'); save(fig,'monthly_discharge')
    f=tables['event_frequency_scenario']; f=f[f.threshold_id=='fixed_11589'].set_index('scenario').loc[list(er.SCENARIOS)]; fig,ax=plt.subplots(figsize=(8,4.6)); x=np.arange(3)
    ax.bar(x-.18,f.early_median,.36,label='2021–2040'); ax.bar(x+.18,f.late_median,.36,label='2081–2100'); ax.set(xticks=x,xticklabels=list(LABELS.values()),ylabel='Median events per decade (>11,589 m³/s)'); ax.legend(); save(fig,'high_flow_frequency')


def retained_inventory(root,report):
    rows=[]
    for m in report['members']:
        member=Path(root)/m['report']; folder=member.parent; compact=m.get('compact_archive')
        rows.append(dict(model=m['model'],scenario=m['scenario'],compact_archive_present=bool(compact and (Path(root)/compact).is_file()),member_report_present=member.is_file(),block_state_files=len(list(folder.glob('*/cwatm/state_*.npz'))),scope='presence_only; pilot may be elsewhere'))
    return pd.DataFrame(rows)


def run(production=BASE/'production',analysis=BASE/'analysis',historical_path=HIST,source_dir=None):
    production,analysis=Path(production),Path(analysis)
    require(not analysis.resolve().is_relative_to(production.resolve()) and not production.resolve().is_relative_to(analysis.resolve()),'Analysis and production must be separate')
    r,rhash,d,a,g,b=audit(production,Path(source_dir) if source_dir is not None else Path(__file__).parent); h,hhash=historical(historical_path); codehash=sha(Path(__file__))
    key=hashlib.sha256((rhash+codehash+(hhash or 'absent')).encode()).hexdigest()[:16]; analysis.mkdir(parents=True,exist_ok=True); final=analysis/key
    if final.exists():
        rec=read_json(final/'report.json'); require(rec['production_report_sha256']==rhash and rec['analysis_source_sha256']==codehash and rec['historical_sha256']==hhash and all(sha(final/n)==v for n,v in rec['outputs'].items()),'Existing derived output differs; preserve and inspect')
        print('ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL:',final,flush=True); return final
    stage=Path(tempfile.mkdtemp(prefix='.analysis-',dir=analysis))
    try:
        tables=summarize(d,a,g,b,h); tables['retained_inventory']=retained_inventory(ROOT,r)
        for name,frame in tables.items():
            if name in ('historical_summary','historical_comparison') and h is None: continue
            frame.to_csv(stage/(name+'.csv'),index=False)
        figdir=stage/'figures'; figdir.mkdir(); figures(figdir,tables,g)
        receipt=dict(status='ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL',members=15,production_report_sha256=rhash,production_outputs=r['outputs'],frozen_source_sha256=r['source_sha256'],analysis_source_sha256=codehash,historical_sha256=hhash,historical_available=h is not None,window_years=WINDOWS,peak_water='centred 11-year mean of annual on-glacier melt; earliest tied maximum; edge maximum unresolved',geometry='January 2020 to January 2101; dynamic volume and proxy stock distinct',mean_discharge='day-weighted mean daily discharge; previous annual-mean weighting can differ slightly',seasonal='calendar-month groups within each window; DJF is not assigned to a separate winter year',extremes='strict exceedance; 3 intervening non-exceedance days separate events; events truncated at window edges; fixed 11589 threshold carried forward, optional historical p99 separately calculated; empirical Weibull positions only',snow='basin aggregate storage only; no spatial snow validation',limitations=['Five GCMs per SSP; medians of individual changes, spread not confidence intervals.','No model execution or changes; no glacier source attribution at outlet.','WAPDA averaging convention unconfirmed; paired file hashed, not independently authenticated against raw WAPDA.','No GEV/GPD extrapolation; short windows and nonstationarity limit return-level inference.','Geometry jumps >=5% are screening flags; individual attribution and spatial snow diagnostics pending.','Retained-file inventory is presence only; compact archives not reaudited here.'],outputs={str(p.relative_to(stage)):sha(p) for p in sorted(stage.rglob('*')) if p.is_file()})
        unchanged(production,r,rhash); atomic_json(stage/'report.json',receipt); stage.rename(final)
    finally:
        if stage.exists(): shutil.rmtree(stage)
    print('ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL:',final,flush=True); return final


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--historical',type=Path,default=HIST,help='Local historical paired CSV (optional if missing)'); p.add_argument('--diagnostics',action='store_true',help='Analyze retained states without model execution'); p.add_argument('--diagnostics-archive',type=Path,help='Reuse a verified diagnostic exchange rather than collect locally'); args=p.parse_args(); result=run(historical_path=args.historical)
    if args.diagnostics or args.diagnostics_archive:
        from .ensemble_diagnostics import run as diagnose
        diagnose(result,args.diagnostics_archive)

if __name__=='__main__': main()
