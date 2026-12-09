"""Opt-in member-level archival and bounded-storage production.

Never prunes an incomplete member or the frozen GFDL pilot member. Original
scientific receipts are preserved, not rewritten. Archive verification is
not a claim that removed NetCDF/NPZ files remain directly available.
"""
from __future__ import annotations
import base64
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import zipfile
from . import ensemble_run as er
from .common import require, sha, read_json, atomic_json, read_csv

GB=10**9
MARGIN=5*GB
GLACIERS=13853


def budget(limit):
    path=er.OUT/'compact_budget.json'
    require(limit>MARGIN,'Budget must exceed the 5 GB guard margin')
    if path.exists():
        r=read_json(path); require(r['limit_bytes']==limit and r['device']==er.ROOT.stat().st_dev,'Existing compact budget/device differs; inspect compact_budget.json')
    else:
        r=dict(limit_bytes=limit,device=er.ROOT.stat().st_dev,baseline_free_bytes=shutil.disk_usage(er.ROOT).free,guard_margin_bytes=MARGIN)
        atomic_json(path,r)
    return r


def remaining(r):
    free=shutil.disk_usage(er.ROOT).free
    # Conservatively count net growth on the entire project filesystem,
    # including unrelated writes. Never grant more than the original budget.
    return min(r['limit_bytes'],r['limit_bytes']-max(0,r['baseline_free_bytes']-free),free-er.RESERVE)


def guard(r):
    require(remaining(r)>MARGIN,'Compact storage guard reached; retain all checkpoints and free space before resuming')


def run_member(pair,jobs,r):
    guard(r)
    base,root,_,_=paths(pair)
    for target in (base,root,er.ROOT/'working/ensemble_projection'/pair[0].lower()/pair[1]):
        for pth in (target,*target.parents):
            require(not pth.is_symlink(),'Compact mode refuses linked member storage: '+str(pth))
            if pth.exists(): require(pth.stat().st_dev==er.ROOT.stat().st_dev,'Compact mode requires same filesystem')
            if pth==er.ROOT: break
    # The parent holds the original project lock. Invoke run(), not the CLI
    # which would try to acquire that same lock a second time.
    args=[sys.executable,'-c','from karakoram.ensemble_projection import run; import sys; run(sys.argv[1],sys.argv[2],2100,sys.argv[3])',*pair,jobs]
    p=subprocess.Popen(args,cwd=er.ROOT,start_new_session=True)
    try:
        while p.poll() is None:
            guard(r); time.sleep(2)
        require(p.returncode==0,'Member process failed; inspect its blocked archive and logs')
    except BaseException:
        try: os.killpg(p.pid,signal.SIGTERM)
        except ProcessLookupError: pass
        try: p.wait(timeout=5)
        except subprocess.TimeoutExpired: pass
        # A worker can survive its parent; stop the whole process group.
        try: os.killpg(p.pid,signal.SIGKILL)
        except ProcessLookupError: pass
        p.wait()
        raise
    guard(r)


def paths(pair):
    base,root=er.paths(*pair)
    return base,root,root/'compact_receipt.json',er.ROOT/'archives'/f'5min_ensemble_compact_{pair[0].lower()}_{pair[1]}.zip'


def safe(path,root):
    """No symlink traversal or cleanup outside the exact generated member."""
    require(path.is_relative_to(root) and root.is_relative_to(er.ROOT),'Unsafe compact path')
    for p in (path,*path.parents):
        require(not p.is_symlink(),'Compact mode refuses symlinks: '+str(p))
        if p==er.ROOT: break
    require(root.stat().st_dev==er.ROOT.stat().st_dev,'Compact mode requires project filesystem')


def _entry(z,name,data,entries):
    z.writestr(name,data); entries[name]=hashlib.sha256(data).hexdigest()


def _original(z,name,path,expected,entries):
    data=path.read_bytes(); require(hashlib.sha256(data).hexdigest()==expected,'Receipt changed: '+str(path)); _entry(z,name,data,entries)


def _case(folder,row):
    rp=folder/'report.json'; raw=rp.read_bytes(); require(hashlib.sha256(raw).hexdigest()==row['report_sha256'],'Individual receipt differs')
    report=json.loads(raw); outputs=report['outputs']
    require(report['rgi_id']==row['rgi_id'] and report['status']=='ENSEMBLE_GLACIER_BLOCK_COMPLETE' and report['kind']==row['kind'],'Individual identity differs')
    require(set(outputs) in ({'series.npz'},{'series.npz','model_geometry.nc'}),'Unexpected glacier outputs')
    require({p.name for p in folder.iterdir()}=={'report.json',*outputs},'Unexpected files in individual folder: '+str(folder))
    for name,h in outputs.items():
        p=folder/name; require(p.is_file() and not p.is_symlink() and sha(p)==h,'Individual output differs: '+str(p))
    return raw,report


def make_archive(ep,pair,record,r):
    """Create a lossless receipt ledger and exact annual arrays before pruning."""
    import numpy as np
    base,root,marker,archive=paths(pair); require(pair!=er.PREFIX,'Frozen pilot member must not be compacted')
    require(not marker.exists(),'Compact receipt already exists'); safe(base,base); safe(root,root)
    require(record['local_audit']=='all_individual_checkpoints','Full deep audit required before compaction')
    out=root/'projection'; report=read_json(out/'report.json'); fr=read_json(root/'forcing_report.json'); require(sha(root/'forcing_report.json')==record['forcing_sha256'],'Forcing report differs')
    require(not archive.exists() or not archive.is_symlink(),'Unsafe compact archive path')
    fd,tmp=tempfile.mkstemp(prefix='.compact-',suffix='.zip',dir=archive.parent); os.close(fd)
    entries={}; remove=[]; blocks=[]
    try:
        with zipfile.ZipFile(tmp,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=4) as z:
            _original(z,'member_report.json',out/'report.json',record['report_sha256'],entries)
            _original(z,'forcing_report.json',root/'forcing_report.json',record['forcing_sha256'],entries)
            for b,f in zip(report['blocks'],fr['blocks']):
                guard(r); key=f"{b['period'][0]}_{b['period'][1]}"; folder=out/key; individual=folder/'individual'; safe(individual,root)
                require(b['kind']=='block' and ROOT_relative(folder)==b['folder'],'Unexpected compact block path')
                inv=folder/'inventory.csv'; rows=read_csv(inv); require(sha(inv)==b['inventory'] and len(rows)==GLACIERS and len({x['rgi_id'] for x in rows})==len(rows),'Incomplete glacier inventory')
                require({p.name for p in individual.iterdir()}=={x['rgi_id'] for x in rows},'Unexpected individual directory contents')
                _original(z,key+'/inventory.csv',inv,b['inventory'],entries)
                area=[]; volume=[]; flux=[]; receipts=io.BytesIO()
                for i,row in enumerate(rows):
                    gid=row['rgi_id']; require(gid.startswith('RGI60-') and '/' not in gid and '\\' not in gid,'Invalid glacier ID')
                    case=individual/gid; safe(case,root); raw,rr=_case(case,row)
                    # Exact original receipt bytes, not reconstructed JSON.
                    receipts.write(base64.b64encode(raw)+b'\n')
                    with np.load(case/'series.npz',allow_pickle=False) as a:
                        aa=a['area']; vv=a['volume']; mo=a['monthly']; n=b['period'][1]-b['period'][0]+1
                        require(aa.shape==vv.shape==(n+1,) and mo.shape==(n,12,3),'Annual array shape differs')
                        require(np.isfinite(aa).all() and np.isfinite(vv).all() and np.isfinite(mo).all() and (aa>=0).all() and (vv>=0).all() and (mo>=0).all(),'Invalid compact array')
                        require(float(aa[-1])==rr['end_area_m2'] and float(vv[-1])==rr['end_volume_m3'],'Terminal arrays differ')
                        area.append(aa.copy()); volume.append(vv.copy()); flux.append(mo.sum(axis=1))
                    if (i+1)%1000==0: guard(r)
                _entry(z,key+'/individual_receipts.b64',receipts.getvalue(),entries)
                buf=io.BytesIO(); np.savez_compressed(buf,rgi_id=np.array([x['rgi_id'] for x in rows]),kind=np.array([x['kind'] for x in rows]),years=np.arange(b['period'][0],b['period'][1]+2),area_m2=np.array(area),volume_m3=np.array(volume),annual_flux_m3=np.array(flux)); _entry(z,key+'/annual_glaciers.npz',buf.getvalue(),entries)
                remove.append(dict(kind='individual',path=ROOT_relative(individual),inventory=b['inventory'],block=key))
                for kind in ('native','fine'):
                    d=base/key/kind; rp=d/'report.json'; h=f[kind+'_sha256']; _original(z,key+'/'+kind+'_report.json',rp,h,entries)
                    rr=read_json(rp)
                    for name in sorted(set(rr['files'].values())):
                        require(Path(name).name==name and name.endswith('.nc') and name in rr['outputs'],'Unexpected forcing file name')
                        p=d/name; safe(p,base); require(sha(p)==rr['outputs'][name],'Forcing payload differs'); remove.append(dict(kind='file',path=ROOT_relative(p),sha256=rr['outputs'][name]))
                maps=folder/'maps'; rp=maps/'report.json'; _original(z,key+'/maps_report.json',rp,b['maps'],entries)
                for name,h in read_json(rp)['outputs'].items():
                    if name.endswith('.nc'):
                        require(Path(name).name==name,'Unsafe map file name'); p=maps/name; safe(p,root); require(sha(p)==h,'Map payload differs'); remove.append(dict(kind='file',path=ROOT_relative(p),sha256=h))
                blocks.append(dict(key=key,glaciers=len(rows),inventory=b['inventory'])); print('Archived compact glacier trajectories',*pair,key,flush=True)
            meta=dict(version=1,model=pair[0],scenario=pair[1],member_report=record['report_sha256'],forcing_report=record['forcing_sha256'],review_archive=record['archive_sha256'],blocks=blocks,entries=entries,remove=remove,source_sha256=sha(Path(__file__)),audit='full_local_deep_audit_before_pruning')
            z.writestr('manifest.json',json.dumps(meta,indent=2,allow_nan=False))
        # Flush archive to disk and re-read every entry before authorizing deletion.
        with open(tmp,'rb') as f: os.fsync(f.fileno())
        verify_archive(Path(tmp),meta)
        os.replace(tmp,archive)
        fd=os.open(archive.parent,os.O_RDONLY)
        try: os.fsync(fd)
        finally: os.close(fd)
        atomic_json(marker,dict(manifest=meta,archive_sha256=sha(archive)))
        # Persist the receipt before unlinking any payload.
        with marker.open('rb') as f: os.fsync(f.fileno())
        fd=os.open(marker.parent,os.O_RDONLY)
        try: os.fsync(fd)
        finally: os.close(fd)
    finally: Path(tmp).unlink(missing_ok=True)
    return read_json(marker)


def ROOT_relative(p): return str(p.relative_to(er.ROOT))


def verify_archive(path,meta):
    with zipfile.ZipFile(path) as z:
        require(len(z.namelist())==len(set(z.namelist())) and set(z.namelist())=={'manifest.json',*meta['entries']},'Compact archive entries differ')
        require(json.loads(z.read('manifest.json'))==meta,'Compact manifest differs')
        for name,h in meta['entries'].items():
            with z.open(name) as f: require(er.stream_hash(f)==h,'Compact archive checksum differs: '+name)
        for b in meta['blocks']:
            key=b['key']; rows=list(csv.DictReader(io.StringIO(z.read(key+'/inventory.csv').decode('utf-8-sig')))); lines=z.read(key+'/individual_receipts.b64').splitlines()
            require(len(rows)==len(lines)==b['glaciers'] and meta['entries'][key+'/inventory.csv']==b['inventory'],'Compact receipt count differs')
            for row,line in zip(rows,lines):
                raw=base64.b64decode(line,validate=True); require(hashlib.sha256(raw).hexdigest()==row['report_sha256'] and json.loads(raw)['rgi_id']==row['rgi_id'],'Archived individual receipt differs')


def audit(ep,pair,prune=False):
    base,root,marker,archive=paths(pair); require(pair!=er.PREFIX,'Frozen member cannot have compact receipt'); r=read_json(marker); meta=r['manifest']; require((meta['model'],meta['scenario'])==pair and meta['version']==1 and meta['audit']=='full_local_deep_audit_before_pruning','Wrong compact receipt')
    safe(base,base); safe(root,root); require(not archive.is_symlink() and sha(archive)==r['archive_sha256'],'Compact archive differs'); verify_archive(archive,meta)
    out=root/'projection'; rp=out/'report.json'; require(sha(rp)==meta['member_report'],'Member report changed'); summary=read_json(rp); implementation=sha(Path(ep.__file__)); er.verify_summary(summary,*pair,implementation)
    require(sha(root/'forcing_report.json')==meta['forcing_report']==summary['forcing'],'Compact forcing provenance differs')
    ep.prod.authenticate_inputs(out,summary['outputs']); ap=er.archive_path(*pair); require(sha(ap)==meta['review_archive'],'Original review archive differs'); info=er.audit_archive(ap,*pair,implementation,meta['member_report'])
    # Retained block budgets, restart files, summaries and metadata remain directly checkable.
    for b in summary['blocks']:
        key=f"{b['period'][0]}_{b['period'][1]}"; folder=out/key; br=read_json(folder/'report.json'); require(sha(folder/'report.json')==b['report'],'Block report differs'); ep.prod.authenticate_inputs(folder,br['outputs'])
        require(sha(folder/'cwatm/run_receipt.json')==b['run_receipt'],'Run receipt differs'); ep.prod.authenticate_inputs(folder/'cwatm',read_json(folder/'cwatm/run_receipt.json')['outputs'])
    if prune: finish_prune(pair,r,archive)
    return dict(model=pair[0],scenario=pair[1],report=ROOT_relative(rp),archive=ROOT_relative(ap),forcing_sha256=meta['forcing_report'],local_audit='compact_archive_after_full_deep_audit',compact_archive=ROOT_relative(archive),compact_archive_sha256=r['archive_sha256'],**info)


def finish_prune(pair,r,archive):
    """Idempotent, whitelist-only cleanup after the durable archive verifies."""
    base,root,marker,_=paths(pair); meta=r['manifest']; require(pair!=er.PREFIX,'Frozen member protected')
    with zipfile.ZipFile(archive) as z:
        for item in meta['remove']:
            p=er.ROOT/item['path']; owner=base if p.is_relative_to(base) else root; safe(p,owner)
            if item['kind']=='file':
                require(p.suffix=='.nc' and p.parent.name in ('native','fine','maps'),'Refusing unexpected compact payload')
                if p.exists(): require(p.is_file() and sha(p)==item['sha256'],'Changed payload; refusing deletion'); p.unlink()
            else:
                require(item['kind']=='individual' and p==root/'projection'/item['block']/'individual','Unexpected compact deletion directory')
                if not p.exists(): continue
                key=item['block']; rows=list(csv.DictReader(io.StringIO(z.read(key+'/inventory.csv').decode('utf-8-sig')))); lines=z.read(key+'/individual_receipts.b64').splitlines(); expected={row['rgi_id']:(row,json.loads(base64.b64decode(line))) for row,line in zip(rows,lines)}
                # Only known outputs, no recursive removal of unrecognized files.
                for case in p.iterdir():
                    safe(case,root); require(case.is_dir() and case.name in expected,'Unexpected individual directory')
                    row,rr=expected[case.name]; allowed=dict(rr['outputs'],**{'report.json':row['report_sha256']})
                    for f in case.iterdir():
                        require(f.is_file() and not f.is_symlink() and f.name in allowed and sha(f)==allowed[f.name],'Unknown/changed individual output; refusing deletion')
                        f.unlink()
                    case.rmdir()
                p.rmdir()
    print('Compact retention complete:',*pair,flush=True)
