#!/usr/bin/env python3
"""Read-only collection of authenticated retained states and selected glacier trajectories."""
import csv, hashlib, io, json, os, zipfile
from pathlib import Path
import numpy as np
from .common import sha as file_sha

def sha(b): return hashlib.sha256(b).hexdigest()
def check(ok,msg):
    if not ok: raise RuntimeError(msg)
def raw(p,expected):
    b=p.read_bytes(); check(sha(b)==expected,f'Checksum mismatch: {p}'); return b
def csvrows(b): return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
def annual_from_local(root, block, expected_ids):
    """Read only authenticated annual geometry from retained, unpruned cases.

    For the 2020–2030 pilot translate the original projection kind names to
    the diagnostic ledger's three classes (the same policy as predecessor
    reconstruction). Never recompute a glacier or infer its geometry.
    """
    folder=root/block['folder']; inv=raw(folder/'inventory.csv',block['inventory'])
    rows=csvrows(inv); ids=[r['rgi_id'] for r in rows]
    check(len(ids)==len(set(ids)) and set(ids)==expected_ids,'Local inventory membership differs')
    pilot=block['kind']=='pilot'; n=block['period'][1]-block['period'][0]+1
    status='FUTURE_GLACIER_COMPLETE_PROVISIONAL' if pilot else 'ENSEMBLE_GLACIER_BLOCK_COMPLETE'
    mapping={'fixed_finite_proxy':'inventory','domain_fixed_2020':'domain','dynamic':'dynamic','extinct_no_regrowth':'dynamic','dynamic_extinction_policy':'dynamic'} if pilot else {'inventory':'inventory','domain':'domain','dynamic':'dynamic'}
    area=[]; vol=[]; kinds=[]
    for row in rows:
        gid=row['rgi_id']; check(gid.startswith('RGI60-') and Path(gid).name==gid,'Invalid glacier ID')
        case=folder/'individual'/gid
        r=json.loads(raw(case/'report.json',row['report_sha256']))
        check(r['status']==status and row['kind']==r['kind'] and r['rgi_id']==gid and r['kind'] in mapping,'Local glacier receipt differs')
        with np.load(io.BytesIO(raw(case/'series.npz',r['outputs']['series.npz'])),allow_pickle=False) as a:
            aa=a['area']; vv=a['volume']
            check(aa.shape==vv.shape==(n+1,) and np.isfinite([aa,vv]).all() and (aa>=0).all() and (vv>=0).all(),'Invalid local annual geometry')
            if not pilot:
                check(aa[-1]==r['end_area_m2'] and vv[-1]==r['end_volume_m3'],'Local terminal arrays differ')
            area.append(aa.copy()); vol.append(vv.copy()); kinds.append(mapping[r['kind']])
    buf=io.BytesIO(); np.savez_compressed(buf,rgi_id=np.array(ids),kind=np.array(kinds),years=np.arange(block['period'][0],block['period'][1]+2),area_m2=np.array(area),volume_m3=np.array(vol))
    return buf.getvalue()

def collect(root, analysis, output):
    ROOT, ANALYSIS, OUT = map(Path, (root, analysis, output))
    BASE = ROOT / "results/5min/future/ensemble"
    p=BASE/'production/report.json'; prod=json.loads(p.read_bytes()); ana=json.loads((ANALYSIS/'report.json').read_bytes())
    check(prod['status']=='ENSEMBLE_PRODUCTION_COMPLETE_PROVISIONAL' and prod['completed']==15,'Production incomplete')
    check(file_sha(p)==ana['production_report_sha256'],'Analysis does not match production')
    flags=csvrows(raw(ANALYSIS/'geometry_jump_screen.csv',ana['outputs']['geometry_jump_screen.csv']))
    flags=[r for r in flags if r['metric']=='basin_area_m2']
    annual=csvrows(raw(BASE/'production/annual_hydrology.csv',prod['outputs']['annual_hydrology.csv']))
    snow_total={(r['model'],r['scenario'],int(r['year'])):float(r['snow_storage_end_m3']) for r in annual}
    members=prod['members']; check(len(members)==15,'Member count differs')
    OUT.parent.mkdir(parents=True,exist_ok=True); check(not OUT.exists(),f'{OUT} already exists; preserve or rename it before retrying')
    tmp=OUT.with_suffix('.partial.zip'); check(not tmp.exists(),f'Partial archive exists: {tmp}')
    entries={}; coverage=[]; missing=[]
    try:
        with zipfile.ZipFile(tmp,'x',compression=zipfile.ZIP_DEFLATED,compresslevel=5) as z:
            def add(name,b):
                check(name not in entries,f'Duplicate {name}'); z.writestr(name,b); entries[name]=sha(b)
            add('production_report.json',p.read_bytes()); add('analysis_report.json',(ANALYSIS/'report.json').read_bytes())
            add('geometry_jump_screen.csv',raw(ANALYSIS/'geometry_jump_screen.csv',ana['outputs']['geometry_jump_screen.csv']))
            manifest=ROOT/'data/processed/5min/glacier_forcing/manifest.csv'
            hist=ROOT/'data/processed/5min/glacier_forcing_transient/report.json'
            if hist.is_file():
                hr=json.loads(hist.read_bytes()); expected=hr['inputs']['provenance']['manifest']; add('glacier_manifest.csv',raw(manifest,expected)); add('historical_maps_report.json',hist.read_bytes())
            else:
                # Preserve actual bytes, explicitly record missing authentication link.
                add('glacier_manifest.csv',manifest.read_bytes()); missing.append('Historical maps report not found at expected location; manifest authentication pending')
            expected_ids={r['rgi_id'] for r in csvrows(manifest.read_bytes())}
            elev=ROOT/'data/processed/5min/climate_terrain/elevation.csv'
            if elev.is_file():
                tr=json.loads((elev.parent/'report.json').read_bytes()); add('elevation.csv',raw(elev,tr['outputs']['elevation.csv']))
            else: missing.append('Elevation CSV absent at expected path')
            sf=io.StringIO(); writer=csv.writer(sf); writer.writerow(['model','scenario','date','row','col','cell_area_m2','glacier_fraction','snow_water_equivalent_m','snow_volume_m3'])
            for m in members:
                model,scenario=m['model'],m['scenario']; label=f'{model}/{scenario}'
                mr=raw(ROOT/m['report'],m['report_sha256']); report=json.loads(mr); add(f'members/{label}/report.json',mr)
                for i,b in enumerate(report['blocks']):
                    folder=ROOT/b['folder']; run=folder/'cwatm'; receipt=json.loads(raw(run/'run_receipt.json',b['run_receipt'])); plan=json.loads(raw(run/'plan.json',receipt['outputs']['plan.json']))
                    cells=np.asarray(plan['cells']); area=np.asarray(plan['area'],float); check(cells.shape==(len(area),2) and len(area)==2325 and np.isfinite(area).all() and (area>0).all(),'Invalid plan grid')
                    dates=[f'{b["period"][1]}-12-31']
                    if i==0: dates.insert(0,f'{b["period"][0]-1}-12-31')
                    for date in dates:
                        name=f'state_{date}.npz'; source=raw(run/name,receipt['outputs'][name]);
                        with np.load(io.BytesIO(source),allow_pickle=False) as a:
                            cover=np.asarray(a['fracGlacierCover'],float); depth=np.asarray(a['SnowCover'],float); bands=np.asarray(a['SnowCoverS'],float)
                        check(cover.shape==depth.shape==area.shape and bands.shape[-1]==len(area) and np.isfinite([cover,depth]).all() and np.isfinite(bands).all() and ((cover>=0)&(cover<=1)).all() and (depth>=-1e-10).all(),'Invalid snow state')
                        volume=depth*area*(1-cover); total=float(volume.sum()); expected=snow_total.get((model,scenario,int(date[:4])))
                        coverage.append(dict(model=model,scenario=scenario,date=date,state_sha256=sha(source),run_receipt_sha256=b['run_receipt'],snow_m3=total,annual_snow_m3=expected,relative_difference=None if expected is None else (total-expected)/max(abs(expected),1)))
                        for (r,c),a,g,d,v in zip(cells,area,cover,depth,volume): writer.writerow([model,scenario,date,int(r),int(c),a,g,d,v])
                selected=[r for r in flags if (r['model'],r['scenario'])==(model,scenario)]
                if selected:
                    blocks={}
                    for r in selected:
                        y=int(r['year']); matches=[b for b in report['blocks'] if b['period'][0]<=y-1<=b['period'][1]]; check(len(matches)==1,'Geometry interval not uniquely covered'); b=matches[0]; blocks[f'{b["period"][0]}_{b["period"][1]}']=b
                    if not m.get('compact_archive'):
                        for key,b in sorted(blocks.items()):
                            add(f'geometry/{label}/{key}/annual_glaciers.npz',annual_from_local(ROOT,b,expected_ids))
                    else:
                        cp=ROOT/m['compact_archive']; check(file_sha(cp)==m['compact_archive_sha256'],f'Compact archive mismatch: {cp}')
                        with zipfile.ZipFile(cp) as cz:
                            meta=json.loads(cz.read('manifest.json')); check((meta['model'],meta['scenario'])==(model,scenario),'Compact member identity differs')
                            for key in sorted(blocks):
                                name=f'{key}/annual_glaciers.npz'; data=cz.read(name); check(sha(data)==meta['entries'][name],f'Compact entry mismatch: {label}/{name}'); add(f'geometry/{label}/{name}',data)
                print('Collected',label,flush=True)
            add('snow_cells.csv',sf.getvalue().encode()); add('snow_checkpoint_index.json',json.dumps(coverage,indent=2,allow_nan=False).encode())
            add('collector_limitations.json',json.dumps({'snow':'December and initial snapshots only; no spatial August snapshots assumed. Plan area used, compare against runtime annual aggregate.','geometry':'Selected intervals for flagged basin-area jumps; raw individual trajectories, not overlap-weighted.','missing_or_unverified':missing},indent=2).encode())
            z.writestr('exchange_checksums.json',json.dumps(entries,indent=2))
        os.replace(tmp,OUT)
    except BaseException:
        if tmp.exists(): tmp.unlink()
        raise
    print(f'Collected {len(coverage)} snow checkpoints; archive: {OUT}',flush=True)
    return OUT
