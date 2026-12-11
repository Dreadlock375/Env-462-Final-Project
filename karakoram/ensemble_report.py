"""Read-only synthesis of authenticated frozen ensemble analysis and diagnostics."""
from __future__ import annotations
import argparse
import hashlib
from pathlib import Path
import shutil
import tempfile
import numpy as np
import pandas as pd
from .common import ROOT, sha, read_json, atomic_json, require
from .ensemble_analysis import COLORS, LABELS, unchanged

BASE = ROOT/'results/5min/future/ensemble'


def verified(folder, status):
    folder=Path(folder); report=read_json(folder/'report.json')
    require(report['status']==status, 'Unexpected receipt status: '+str(folder))
    require(bool(report['outputs']), 'Empty output manifest')
    for name, digest in report['outputs'].items():
        p=folder/name
        require(p.resolve().is_relative_to(folder.resolve()) and p.is_file() and sha(p)==digest, 'Invalid output: '+str(p))
    return report


def linked(a,d,production_hash,analysis_hash):
    require(a['production_report_sha256']==d['production_report_sha256']==production_hash, 'Production receipt mismatch')
    require(d['analysis_report_sha256']==analysis_hash, 'Diagnostic receipt is linked to a different analysis')
    require(a['members']==15 and a['historical_available'], 'Complete ensemble and historical comparison required')


def data(analysis,diagnostics):
    def read(folder,name): return pd.read_csv(folder/(name+'.csv'))
    tables={n:read(analysis,n) for n in ('member_summary','historical_comparison','historical_summary','event_frequency_scenario','seasonal_scenario')}
    tables.update({n:read(diagnostics,n) for n in ('snow_member','glacier_jump_attribution','annual_peak_month')})
    m=tables['member_summary']; require(len(m)==15 and not m.duplicated(['model','scenario']).any() and set(m.scenario)==set(LABELS) and (m.groupby('scenario').model.nunique()==5).all(),'Incomplete member summary')
    return tables


def summary(t):
    m=t['member_summary']; snow=t['snow_member']; h=t['historical_comparison']; hist=t['historical_summary']; f=t['event_frequency_scenario']; j=t['glacier_jump_attribution']
    lines=['# Frozen Upper Indus ensemble: scientific summary','','**Provisional model projections, not forecasts or a validated flood-risk assessment.**','','All five GCMs per SSP. Glacier geometry: January 2020 to January 2101. Hydrological change: 2081–2100 relative to 2021–2040. Entries are medians of individual member changes [minimum, maximum]; spread is not a confidence interval.','', '| Scenario | Area change (%) | Dynamic ice volume change (%) | Mean Q change (%) | Mean annual peak change (%) | Peak melt year |','|---|---:|---:|---:|---:|---:|']
    def rng(v): return f'{v.median():+.2f} [{v.min():+.2f}, {v.max():+.2f}]'
    for s,label in LABELS.items():
        x=m[m.scenario==s]; y=x.peak_water_year
        lines.append('| '+label+' | '+' | '.join(rng(x[c]) for c in ('area_change_pct','dynamic_volume_change_pct','mean_q_change_pct','annual_peak_change_pct'))+f' | {y.median():.0f} [{y.min()}, {y.max()}] |')
    # Actual paired-table name is selected from the matched comparison, not guessed.
    match=h[h.definition_matched.astype(str).str.lower()=='true']; require(len(match)==30,'Expected 30 definition-matched comparisons')
    series=match.historical_series.unique(); require(len(series)==1,'Ambiguous matched baseline')
    baseline=hist[hist.series==series[0]]; require(len(baseline)==1,'Historical baseline missing'); b=baseline.iloc[0]
    lines+=['','## Historical daily-mean comparison',f'Historical simulated baseline ({b.period}): mean {b.mean_m3s:,.2f} m³/s; p99 {b.p99_m3s:,.2f} m³/s. WAPDA daily averaging convention unconfirmed; paired source is hashed, not reauthenticated here.','', '| Scenario | Early mean change (%) | Late mean change (%) | Late p99 change (%) |','|---|---:|---:|---:|']
    for s,label in LABELS.items():
        x=match[match.scenario==s]; e=x[x.window=='early']; l=x[x.window=='late']; lines.append(f'| {label} | {rng(e.mean_change_pct)} | {rng(l.mean_change_pct)} | {rng(l.p99_change_pct)} |')
    lines+=['','## High flows and persistent snow','', '| Scenario | Events/decade early → late (fixed 11,589 m³/s) | Members with fewer events | December snow storage change (km³) | Positive accumulation above 5,000 m (%) |','|---|---:|---:|---:|---:|']
    for s,label in LABELS.items():
        x=f[(f.scenario==s)&(f.threshold_id=='fixed_11589')].iloc[0]; z=snow[snow.scenario==s]
        lines.append(f'| {label} | {x.early_median:g} → {x.late_median:g} | {x.n_decreasing}/5 | {rng(z.net_change_km3)} | {z.positive_above_5000_pct.median():.1f} |')
    lines+=['',f'- {int((m.area_change_pct<0).sum())}/15 members lose glacier area; {int((m.annual_peak_change_pct<0).sum())}/15 have lower mean annual maximum daily-mean discharge.',(f'- {len(j)} flagged area-jump intervals reconciled; {j.aligned_small_glacier_pct.min():.1f}–{j.aligned_small_glacier_pct.max():.1f}% of aligned changes attributable to glaciers smaller than 5 km² at the start of the interval. Mechanism unconfirmed.' if len(j) else '- No annual basin-area changes met the geometry screening threshold.'),'- Peak melt is the maximum centred 11-year mean of total on-glacier snow and ice melt, not net ice wastage. Edge maxima unresolved.','- Events use strict exceedance, separated by three non-exceedance days; threshold is not an official flood warning level. No GCM pooling or extrapolated return levels.','- Persistent high-elevation December SWE accumulation and historical spring discharge bias limit physical interpretation. Conservation does not demonstrate correct storage partitioning.','- Projections are outlet discharge at Besham Qila, not spatial flood inundation or damage. No GLOFs, demand or reservoir operations. Glacier overlap and release routing remain provisional.','- Retained compact evidence is not an immediately restartable OGGM terminal state; raw observations and input archives remain private.','']
    return '\n'.join(lines)


def plots(out,t):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.alpha':.2,'axes.axisbelow':True})
    def save(fig,name): fig.tight_layout(); fig.savefig(out/(name+'.png'),dpi=200,bbox_inches='tight'); plt.close(fig)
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
    axes[0].set_yticks(range(3),list(LABELS.values())); fig.suptitle('Median and GCM range: circles early, squares late'); save(fig,'historical_change')
    f=t['event_frequency_scenario']; fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True)
    for ax,s in zip(axes,LABELS):
        x=f[(f.scenario==s)&f.threshold_id.str.startswith('fixed_')].sort_values('threshold_m3s'); ax.plot(x.threshold_m3s,x.early_median,'o--',color=COLORS[s],label='2021–2040'); ax.plot(x.threshold_m3s,x.late_median,'s-',color=COLORS[s],label='2081–2100'); ax.set(title=LABELS[s],xlabel='Threshold (m³/s)'); ax.legend()
    axes[0].set_ylabel('Median events per decade'); save(fig,'threshold_sensitivity')
    timing=t['annual_peak_month']; fig,axes=plt.subplots(1,3,figsize=(12,4),sharey=True); months=np.arange(1,13)
    for ax,s in zip(axes,LABELS):
        for w,off in [('early',-.18),('late',.18)]:
            z=timing[(timing.scenario==s)&(timing.window==w)].pivot(index='peak_month',columns='model',values='annual_maxima').reindex(index=months,columns=m[m.scenario==s].model).fillna(0); ax.bar(months+off,z.mean(axis=1)/20*100,.36,label=w)
        ax.set(title=LABELS[s],xlabel='Month',xticks=[1,4,7,10,12]); ax.legend()
    axes[0].set_ylabel('Mean member annual peak share (%)'); save(fig,'annual_peak_timing')


def run(analysis,diagnostics,base=BASE):
    analysis,diagnostics,base=map(Path,(analysis,diagnostics,base)); production=base/'production'; out=base/'report'; p=read_json(production/'report.json'); ph=sha(production/'report.json'); require(p['status']=='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL' and p['completed']==15,'Production incomplete'); unchanged(production,p,ph)
    a=verified(analysis,'ENSEMBLE_ANALYSIS_COMPLETE_PROVISIONAL'); d=verified(diagnostics,'ENSEMBLE_DIAGNOSTICS_COMPLETE_PROVISIONAL'); ah=sha(analysis/'report.json'); dh=sha(diagnostics/'report.json'); linked(a,d,ph,ah)
    code=sha(Path(__file__)); key=hashlib.sha256((ph+ah+dh+code).encode()).hexdigest()[:16]; out.mkdir(parents=True,exist_ok=True); final=out/key
    if final.exists():
        r=verified(final,'ENSEMBLE_REPORT_COMPLETE_PROVISIONAL'); require(r['analysis_report_sha256']==ah and r['diagnostics_report_sha256']==dh and r['production_report_sha256']==ph and r['source_sha256']==code,'Report provenance differs')
    else:
        with tempfile.TemporaryDirectory(prefix='.report-',dir=out) as tmp:
            stage=Path(tmp)/'output'; stage.mkdir(); fig=stage/'figures'; fig.mkdir(); t=data(analysis,diagnostics); (stage/'RESULTS.md').write_text(summary(t),encoding='utf-8')
            for folder,rec in [(analysis,a),(diagnostics,d)]:
                for name in rec['outputs']:
                    if name.startswith('figures/') and name.endswith('.png'):
                        target=fig/Path(name).name; require(not target.exists(),'Duplicate figure name'); shutil.copy2(folder/name,target)
            plots(fig,t); require(len(list(fig.glob('*.png')))==18,'Expected 18 consolidated PNGs'); unchanged(production,p,ph); require(sha(analysis/'report.json')==ah and sha(diagnostics/'report.json')==dh,'Input receipt changed'); verified(analysis,a['status']); verified(diagnostics,d['status'])
            atomic_json(stage/'report.json',dict(status='ENSEMBLE_REPORT_COMPLETE_PROVISIONAL',production_report_sha256=ph,analysis_report_sha256=ah,diagnostics_report_sha256=dh,source_sha256=code,outputs={str(x.relative_to(stage)):sha(x) for x in sorted(stage.rglob('*')) if x.is_file()})); stage.rename(final)
    print('ENSEMBLE_REPORT_COMPLETE_PROVISIONAL:',final); return final


def main():
    p=argparse.ArgumentParser(description=__doc__); p.add_argument('--analysis',type=Path,required=True); p.add_argument('--diagnostics',type=Path,required=True); a=p.parse_args(); run(a.analysis,a.diagnostics)

if __name__=='__main__': main()
