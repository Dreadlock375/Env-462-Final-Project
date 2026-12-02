"""Read-only v0.3.0 candidate audit and figures; never run a model or acquire data."""
from __future__ import annotations
import argparse
from collections import Counter, defaultdict
from contextlib import ExitStack
import csv
from datetime import date, timedelta
import hashlib
import io
import json
import math
from pathlib import Path
from statistics import mean
from zipfile import ZipFile
from .common import ROOT, require, sha, atomic_json

ARCHIVES = {
    'historical': '5min_transient_basin_review.zip',
    'terminal': '5min_future_terminal_review.zip',
    'restart': '5min_future_restart_review.zip',
    'forcing': '5min_future_forcing_review.zip',
    'pilot': '5min_future_glacier_pilot_review.zip',
    'projection': '5min_future_projection_review.zip',
}
OUT = ROOT / 'results/5min/release_v030'


def digest(data):
    return hashlib.sha256(data).hexdigest()


def number(row, key):
    value = float(row[key])
    require(math.isfinite(value), 'Nonfinite value: ' + key)
    return value


def close(a, b, label, abs_tol=1e-6, rel_tol=1e-10):
    require(math.isclose(a, b, abs_tol=abs_tol, rel_tol=rel_tol), f'{label}: {a} != {b}')


def dates(rows, start, end):
    start, end = date.fromisoformat(start), date.fromisoformat(end)
    expected = [(start + timedelta(days=i)).isoformat() for i in range((end-start).days+1)]
    require([r['date'] for r in rows] == expected, 'Missing, duplicate or unordered dates')


class Review:
    def __init__(self, archive):
        self.z = archive
        self.names = set(archive.namelist())
        require(len(self.names) == len(archive.namelist()), 'Duplicate ZIP members')
        require(archive.testzip() is None, 'Corrupt ZIP: ' + str(archive.filename))
        self.verified = set()
        self.absent = set()

    def data(self, name):
        return self.z.read(name)

    def json(self, name):
        return json.loads(self.data(name))

    def rows(self, name):
        return list(csv.DictReader(io.StringIO(self.data(name).decode('utf-8-sig'))))

    def check(self, name, expected):
        require(digest(self.data(name)) == expected, 'Hash mismatch: ' + name)
        self.verified.add(name)

    def outputs(self, folder, expected):
        for name, value in expected.items():
            path = folder + name
            if path in self.names:
                self.check(path, value)
            else:
                self.absent.add(path)


def status(report, expected):
    require(report['status'] == expected, 'Unexpected status: ' + report['status'])


def regression(rows, count):
    require(len(rows) == count and len({(r.get('date'), r['variable']) for r in rows}) == count,
            'Regression rows missing or duplicated')
    require(all(r['passed'] == 'True' and number(r, 'max_abs') == 0 for r in rows), 'Non-exact regression')


def budget(rows, report, start, end):
    dates(rows, start, end)
    inp = math.fsum(number(r, k) for r in rows for k in ('precipitation','glacier_melt','glacier_rain'))
    out = math.fsum(number(r, k) for r in rows for k in ('outlet_m3','land_et','channel_et'))
    # CWatM land storage already includes snow/soil/interception. Do not double count.
    stocks = ('land','groundwater','concentration','channel')
    delta = math.fsum(number(rows[-1], k+'_storage_end_m3')-number(rows[0], k+'_storage_start_m3') for k in stocks)
    residual = inp-out-delta
    logged = math.fsum(number(r,'catchment_residual') for r in rows)
    close(residual, logged, 'Integrated water budget', abs_tol=.1)
    pct = 100*logged/inp
    absolute = 100*math.fsum(abs(number(r,'catchment_residual')) for r in rows)/inp
    require(abs(pct)<.01 and absolute<.05, 'Catchment conservation gate failed')
    close(pct, report['catchment_residual_pct_input'], 'Reported balance percentage')
    close(absolute, report['daily_abs_residual_pct_input'], 'Reported absolute balance percentage')
    return dict(days=len(rows), input_m3=inp, outlet_m3=math.fsum(number(r,'outlet_m3') for r in rows),
                residual_m3=residual, residual_pct=pct, absolute_daily_residual_pct=absolute)


def transitions(rows, start, end, count):
    require(len(rows)==count and len({(r['date'],r['index']) for r in rows})==count,'Transition count/uniqueness differs')
    years=set(range(start,end+1))
    require({r['date'] for r in rows}=={f'{y}-01-01' for y in years},'Transition dates differ')
    require(all(0<=number(r,k)<=1 for r in rows for k in ('old_glacier_fraction','new_glacier_fraction')), 'Invalid glacier fraction')
    maximum=max(abs(number(r,'residual_m3')) for r in rows)
    require(maximum<=.01, 'Transition residual exceeds tolerance')
    return maximum


def verify_sources(h, r, p, f):
    expected = {'transient_basin':h['provenance']['implementation'], 'future_restart':r['inputs']['implementation'],
                'future_projection':p['inputs']['provenance']['implementation'],
                'future_glacier_pilot':p['inputs']['provenance']['pilot_implementation'],
                'future_forcing':f['inputs']['implementation']}
    for name, fingerprint in expected.items():
        require(sha(ROOT/'karakoram'/ (name+'.py'))==fingerprint, 'Scientific source changed: '+name)
    return expected


def audit(reviews):
    h,t,r,f,g,p = [reviews[k] for k in ('historical','terminal','restart','forcing','pilot','projection')]
    hr=h.json('cwatm/report.json'); hm=h.json('forcing/report.json'); hc=h.json('coverage.json')
    tr=t.json('report.json'); rr=r.json('report.json'); fr=f.json('fine/report.json'); cr=f.json('native/report.json')
    hand=f.json('handoff/handoff.json'); pr=g.json('report.json'); report=p.json('report.json'); pc=p.json('coverage.json')
    pm=p.json('forcing/report.json'); pu=p.json('humidity/report.json'); receipt=p.json('cwatm/run_receipt.json')
    for obj, expected in [(hr,'BASIN_TRANSIENT_HISTORICAL_COMPLETE_PROVISIONAL'),(hm,'TRANSIENT_BASIN_MAPS_COMPLETE_PROVISIONAL'),(hc,'MIXED_EXPORT_COMPLETE_PROVISIONAL'),(tr,'TRANSIENT_TERMINAL_STATES_COMPLETE'),(rr,'NATIVE_RESTART_REGRESSION_PASSED'),(cr,'PRECIPITATION_DISTRIBUTION_CANDIDATE_PREPARED_NOT_ACCEPTED'),(fr,'FINE_PROJECTION_FORCING_CANDIDATE_PREPARED'),(hand,'2020_HANDOFF_CAPACITY_PASSED_NOT_PROJECTION_READY'),(pr,'FUTURE_GLACIER_ADAPTER_PILOT_COMPLETE_PROVISIONAL'),(report,'BASIN_FUTURE_PROJECTION_COMPLETE_PROVISIONAL'),(pc,'PROJECTION_GLACIER_EXPORT_COMPLETE'),(pm,'FUTURE_GLACIER_MAPS_COMPLETE_PROVISIONAL'),(pu,'FUTURE_HUMIDITY_CAPPED_PROVISIONAL')]:
        status(obj,expected)
    prov=report['inputs']['provenance']
    for key, review, name in [('historical_maps',h,'forcing/report.json'),('terminal',t,'report.json'),('restart',r,'report.json'),('handoff',f,'handoff/handoff.json'),('candidate',f,'native/report.json'),('fine',f,'fine/report.json'),('pilot',g,'report.json')]:
        review.check(name,prov[key])
    h.check('cwatm/report.json',rr['inputs']['historical']); h.check('forcing/report.json',tr['maps'])
    f.check('native/report.json',fr['inputs']['candidate']); t.check('report.json',hand['terminal_report']); r.check('report.json',hand['restart_report'])
    p.check('forcing/report.json',report['inputs']['maps']); p.check('humidity/report.json',report['inputs']['humidity']); p.check('coverage.json',pm['inputs']['coverage']); p.check('cwatm/run_receipt.json',report['run_receipt'])
    require(receipt['inputs']==report['inputs'] and pm['inputs']['provenance']==prov and pc['provenance']==prov,'Projection provenance differs')
    for review, folder, obj in [(h,'cwatm/',hr),(h,'forcing/',hm),(f,'native/',cr),(f,'fine/',fr),(f,'handoff/',hand),(p,'',report),(p,'forcing/',pm),(p,'humidity/',pu),(p,'cwatm/',receipt)]:
        review.outputs(folder,obj['outputs'])
    r.check('replay/run_receipt.json',rr['replay']); r.check('split_corrected/run_receipt.json',rr['split']);
    r.outputs('replay/',r.json('replay/run_receipt.json')['outputs']); r.outputs('split_corrected/',r.json('split_corrected/run_receipt.json')['outputs']);
    t.check('inventory.csv',tr['inventory_sha256']); p.check('forcing/glaciers.csv',pm['outputs']['glaciers.csv'])
    sources=verify_sources(hr,rr,report,fr)
    require(hc['represented']==13853 and hc['inventory']==13863 and hc['complete']==13849 and len(hc['original_omissions'])==10 and not hc['pending_or_blocked'],'Historical coverage differs')
    require(tr['completed']==tr['required']==13849 and pc['completed']==pc['required']==13853 and not pc['pending'] and pc['worker_error'] is None,'Incomplete glacier coverage')
    inventory=t.rows('inventory.csv'); glaciers=p.rows('forcing/glaciers.csv')
    ids={x['rgi_id'] for x in inventory}; require(len(inventory)==len(ids)==13849,'Terminal inventory differs')
    require(len(glaciers)==13853 and {x['rgi_id'] for x in glaciers}==ids|set(hc['fixed_fallback_ids']),'Future membership differs')
    require(Counter(x['kind'] for x in glaciers)==pc['kinds'],'Future coverage categories differ')
    for a in (h,p):
        gate=a.json('area_gate.json'); require(not gate['invalid'] and 0<=gate['maximum_fraction']<=1,'Capacity gate failed')
    for name,count in [('replay_regression.csv',52),('split_regression.csv',52),('state_regression.csv',32)]: regression(r.rows(name),count)
    regression(p.rows('boundary_regression.csv'),16)
    hb=h.rows('cwatm/budget_daily.csv'); pb=p.rows('cwatm/budget_daily.csv'); hd=h.rows('comparison_daily.csv'); pd=p.rows('daily_discharge.csv')
    dates(hd,'2006-01-01','2019-12-31'); dates(pd,'2020-01-01','2030-12-31')
    historical_balance=budget(hb,hr['balance'],'2001-01-01','2019-12-31'); future_balance=budget(pb,report['balance'],'2020-01-01','2030-12-31')
    # Historical report aggregates are keyed by period; compare directly from paired daily ledger.
    hb_eval=[x for x in hb if x['date']>='2006-01-01']
    for row, ledger in zip(pd,pb):
        close(number(row,'daily_mean_m3s'),number(ledger,'outlet_m3')/86400,'Future daily mean')
        close(number(row,'end_of_day_m3s'),number(ledger,'outlet_end_m3s'),'Future daily end')
    for row, ledger in zip(hd,hb_eval):
        close(number(row,'transient_daily_mean_m3s'),number(ledger,'outlet_m3')/86400,'Historical daily mean')
    for key in ('land','snow','soil','interception','groundwater','concentration','channel'):
        close(number(hb[-1],key+'_storage_end_m3'),number(pb[0],key+'_storage_start_m3'),'Historical-future boundary '+key,abs_tol=.01)
    ht=transitions(h.rows('cwatm/transitions.csv'),2005,2019,21285)
    pt=transitions(p.rows('cwatm/transitions.csv'),2020,2030,report['transition_cells'])
    close(pt,report['max_transition_residual_m3'],'Future transition residual')
    hg=h.rows('forcing/annual_geometry.csv'); pg=p.rows('forcing/annual_geometry.csv')
    require([int(x['year']) for x in hg]==list(range(2005,2021)) and [int(x['year']) for x in pg]==list(range(2020,2032)),'Geometry year coverage differs')
    close(number(hg[-1],'basin_area_m2'),number(pg[0],'basin_area_m2'),'2020 glacier area',abs_tol=.05)
    historical_q=mean(number(x,'transient_daily_mean_m3s') for x in hd); future_q=mean(number(x,'daily_mean_m3s') for x in pd)
    return dict(status='V030_ARCHIVE_AUDIT_PASSED_PROVISIONAL',source_sha256=sources, historical_days=len(hd), future_days=len(pd), historical_mean_m3s=historical_q,future_mean_m3s=future_q, glacier_kinds=pc['kinds'], historical_balance=historical_balance, future_balance=future_balance, historical_max_transition_residual_m3=ht,future_max_transition_residual_m3=pt, archives={k:dict(sha256=sha(a.z.filename),verified_members=sorted(a.verified),unavailable_members=sorted(a.absent)) for k,a in reviews.items()}, limitations=report['limitations'],scope='Archive and scientific source checks; no raw state or forcing authentication unless local check explicitly requested.')


def local_check(reviews):
    """Use existing verified controllers to authenticate every retained checkpoint and receipt."""
    from . import future_projection as p
    mr,hand,manifest,prov=p.references()
    # Link local receipts to the very same archives used for figures and audit.
    links=[('historical','cwatm/report.json',p.b.RUN/'report.json'),
           ('historical','forcing/report.json',p.b.MAPS/'report.json'),
           ('terminal','report.json',p.term.OUT/'report.json'),
           ('restart','report.json',p.restart.OUT/'report.json'),
           ('forcing','native/report.json',p.ff.CANDIDATE/'report.json'),
           ('forcing','fine/report.json',p.ff.FINE/'report.json'),
           ('forcing','handoff/handoff.json',p.ff.OUT/'handoff.json'),
           ('pilot','report.json',p.pilot.OUT/'report.json'),
           ('projection','report.json',p.OUT/'report.json'),
           ('projection','forcing/report.json',p.MAPS/'report.json'),
           ('projection','humidity/report.json',p.HUMID/'report.json'),
           ('projection','cwatm/run_receipt.json',p.RUN/'run_receipt.json')]
    for key,name,path in links:
        require(sha(path)==digest(reviews[key].data(name)), 'Local/archive receipt differs: '+str(path))
    for i,gid in enumerate(sorted(manifest),1):
        # member_inputs calls term.existing for transient members, which authenticates
        # terminal source provenance and its retained full geometry file.
        require(p.cached(gid,p.member_inputs(gid,mr,prov)[0]) is not None,'Missing projection export: '+gid)
        if i%500==0: print(f'Authenticated {i}/{len(manifest)} glacier checkpoints',flush=True)
    for folder in (p.MAPS,p.HUMID,p.OUT):
        p.prod.authenticate_inputs(folder,p.read_json(folder/'report.json')['outputs'])
    p.prod.authenticate_inputs(p.RUN,p.read_json(p.RUN/'run_receipt.json')['outputs'])
    return dict(status='LOCAL_OUTPUT_HASHES_PASSED',projection_checkpoints=len(manifest),historical_terminal_checkpoints=len(manifest)-len(hand['fixed_fallbacks']),scope='Existing controller input checks and recorded checkpoint/output hashes; no new simulations.')


def figures(reviews,out):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    out.mkdir(parents=True,exist_ok=True)
    h,p,f=[reviews[k] for k in ('historical','projection','forcing')]
    hd=h.rows('comparison_daily.csv'); pd=p.rows('daily_discharge.csv'); hg=h.rows('forcing/annual_geometry.csv'); pg=p.rows('forcing/annual_geometry.csv')
    def save(fig,name):
        fig.tight_layout(); fig.savefig(out/name,dpi=160); plt.close(fig)
    def grouped(rows,key,period,operation):
        data=defaultdict(list)
        for x in rows: data[int(x['date'][period])].append(number(x,key))
        return sorted(data),[operation(data[k]) for k in sorted(data)]
    for name,op,label in [('annual_mean_discharge.png',mean,'Annual mean discharge (m³/s)'),('annual_peak_discharge.png',max,'Annual maximum daily mean discharge (m³/s)')]:
        fig,ax=plt.subplots(figsize=(9,4));
        for rows,key,l in [(hd,'observed_m3s','WAPDA observations'),(hd,'transient_daily_mean_m3s','Historical transient'),(pd,'daily_mean_m3s','GFDL-ESM4 SSP3-7.0')]:
            ax.plot(*grouped(rows,key,slice(0,4),op),marker='o',label=l)
        ax.axvline(2019.5,ls='--',color='0.5'); ax.set(ylabel=label,xlabel='Year'); ax.legend(); ax.grid(alpha=.2); save(fig,name)
    fig,ax=plt.subplots(figsize=(8,4));
    for rows,key,l in [(hd,'observed_m3s','WAPDA observations'),(hd,'fixed_daily_mean_m3s','Fixed historical'),(hd,'transient_daily_mean_m3s','Transient historical'),(pd,'daily_mean_m3s','GFDL-ESM4 SSP3-7.0')]:
        ax.plot(*grouped(rows,key,slice(5,7),mean),marker='o',label=l)
    ax.set(xticks=range(1,13),xlabel='Month',ylabel='Mean discharge (m³/s)'); ax.legend(); ax.grid(alpha=.2); save(fig,'seasonal_discharge.png')
    for name,k1,k2,label,scale in [('glacier_area.png','basin_area_m2','basin_area_m2','Glacier area (km²)',1e6),('glacier_volume.png','basin_transient_only_ice_volume_m3','transient_ice_volume_m3','Dynamic ice volume (km³)',1e9)]:
        fig,ax=plt.subplots(figsize=(9,4))
        for rows,key,l in [(hg,k1,'Historical'),(pg,k2,'Projection')]: ax.plot([int(x['year']) for x in rows],[number(x,key)/scale for x in rows],marker='o',label=l)
        ax.set(xlabel='January geometry year',ylabel=label); ax.axvline(2020,color='0.5',ls='--'); ax.legend(); ax.grid(alpha=.2); save(fig,name)
    fig,ax=plt.subplots(figsize=(9,4))
    for a,first,l in [(h,2006,'Historical'),(p,2020,'Projection')]:
        rows=[x for x in a.rows('cwatm/budget_daily.csv') if int(x['date'][:4])>=first and x['date'][5:7]=='08']; y,v=grouped(rows,'snow_storage_end_m3',slice(0,4),min); ax.plot(y,[x/1e9 for x in v],marker='o',label=l)
    ax.set(xlabel='Year',ylabel='Minimum August snow storage (km³)'); ax.legend(); ax.grid(alpha=.2); save(fig,'persistent_snow.png')
    return sorted(x.name for x in out.glob('*.png'))


def main():
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--archives',type=Path,default=ROOT/'archives'); parser.add_argument('--restart-archive',type=Path,help='Corrected restart review if saved with a different filename'); parser.add_argument('--local',action='store_true',help='Also authenticate local scientific output files'); parser.add_argument('--figures',action='store_true'); args=parser.parse_args()
    with ExitStack() as stack:
        reviews={k:Review(stack.enter_context(ZipFile(args.restart_archive if k=='restart' and args.restart_archive else args.archives/name))) for k,name in ARCHIVES.items()}
        report=audit(reviews)
        if args.local: report['local']=local_check(reviews)
        if args.figures: report['figures']=figures(reviews,OUT/'figures')
        atomic_json(OUT/'audit.json',report)
    print(report['status']); print('Report:',OUT/'audit.json')


if __name__=='__main__': main()
