"""Fine-grid production orchestration; preserve the exact 30-minute driver.

Whole-glacier water series are independent of release cells and overlap scaling.
The legacy driver hashes its own source, so this controller calls its unchanged
numerical implementation with a scoped output-directory binding. It never
rewrites legacy reports or changes their provenance.
"""
from __future__ import annotations
import argparse
from contextlib import contextmanager
import fcntl
import math
import re
import shutil
import traceback
import tarfile
from pathlib import PurePosixPath
from pathlib import Path
from .common import ROOT, CONFIG, GLACIERS, require, sha, read_json, read_csv, atomic_json
from . import glaciers as legacy, setup_inputs
from .basin import read_jobs

FINE = ROOT/'data/processed/5min/basin'
ROUTING = ROOT/'data/processed/5min/routing'
OUTPUT = ROOT/'results/5min/glaciers/historical'



# Only the reviewed failures from the corrected fine-grid inventory are eligible.
KNOWN_OMISSIONS = {
    'RGI60-14.02087': 1.202476, 'RGI60-14.02290': 0.131717,
    'RGI60-14.06493': 0.024726, 'RGI60-14.06629': 0.035882,
    'RGI60-14.06796': 0.367839, 'RGI60-14.06797': 0.158476,
    'RGI60-14.06855': 0.091608, 'RGI60-14.07757': 0.120774,
    'RGI60-14.16499': 0.148935, 'RGI60-14.16830': 0.118172,
}


def archive_missing(outer, gid):
    """Inspect the individual compressed tar without extracting or editing it."""
    with tarfile.open(outer, 'r:*') as bundle:
        matches = [m for m in bundle.getmembers()
                   if PurePosixPath(m.name).name == gid + '.tar.gz']
        require(len(matches) == 1 and matches[0].isfile(),
                f'Cannot uniquely identify archived glacier: {gid}')
        member = matches[0]
        with bundle.extractfile(member) as raw:
            # Consume the complete gzip stream (including CRC) before accepting absence.
            import gzip
            with gzip.GzipFile(fileobj=raw) as stream:
                with tarfile.open(fileobj=stream, mode='r|') as inner:
                    names = set()
                    for m in inner:
                        parts = PurePosixPath(m.name).parts
                        if len(parts) >= 2 and parts[-2] == gid and m.isfile() and m.size > 0:
                            names.add(parts[-1])
                while stream.read(1024 * 1024):
                    pass
    return sorted(set(legacy.INPUTS) - names)


def approve_known_omissions(final):
    """Fail closed for other failures, incomplete selections, or complete source tars."""
    bad = final['blocked_entries']
    require(final['phase'] == 'production' and final['not_processed_in_selection'] == 0
            and final['completed'] + len(bad) == final['expected_glaciers'],
            'Cannot approve incomplete selection')
    require(bad and len({e['rgi_id'] for e in bad}) == len(bad)
            and final['coverage_percent'] >= 99.98
            and final['unrepresented_overlap_km2'] <= 2.401,
            'Omission area or coverage outside reviewed limits')
    for e in bad:
        gid = e['rgi_id']
        require(gid in KNOWN_OMISSIONS and e['error_class'] == 'RuntimeError'
                and e['error'] == 'Incomplete ERA5 glacier directory'
                and math.isclose(e['overlap_km2'], KNOWN_OMISSIONS[gid], rel_tol=0, abs_tol=1e-7),
                f'Unapproved failure or changed overlap: {gid}')
    evidence = []; digests = {}
    for e in bad:
        gid = e['rgi_id']
        archives = setup_inputs.glacier_archives(False, [e])
        require(len(archives) == 1, f'Unexpected archive selection: {gid}')
        url, outer = next(iter(archives.items()))
        source = ROOT / legacy.WORK / 'per_glacier' / gid[:8] / gid[:11] / gid
        missing_local = sorted(f for f in legacy.INPUTS if not (source / f).is_file())
        missing_archive = archive_missing(outer, gid)
        require(missing_archive and set(missing_archive) <= set(missing_local),
                f'Archive does not establish source omission for {gid}: archived missing={missing_archive}; extracted missing={missing_local}')
        if outer not in digests: digests[outer] = sha(outer)
        evidence.append(dict(rgi_id=gid, archive_url=url, archive_sha256=digests[outer],
                             missing_archived_inputs=missing_archive, missing_extracted_inputs=missing_local))
    final['status'] = 'FINE_GLACIER_PRODUCTION_ACCEPTED_OMISSIONS_PROVISIONAL'
    final['accepted_omissions'] = evidence
    final['limitations'].append('Explicitly approved known source omissions; no missing-glacier infilling. Area coverage is not discharge coverage.')
    return final


def fine_jobs():
    report = read_json(FINE/'report.json')
    require(report['status']=='FINE_GLACIER_INVENTORY_PROVISIONAL', 'Invalid fine inventory status')
    for name in ('worklist.csv','candidates.csv','overlap.csv','release_screen.csv'):
        require(sha(FINE/name)==report['outputs'][name], f'Fine inventory changed: {name}')
    for name,digest in report['routing_inputs_sha256'].items():
        require(sha(ROUTING/name)==digest, f'Fine routing changed: {name}')
    jobs = read_csv(FINE/'worklist.csv')
    require(len(jobs)==report['glaciers'] and len({j['rgi_id'] for j in jobs})==len(jobs)>0, 'Invalid fine worklist')
    for j in jobs:
        require(re.fullmatch(r'RGI60-(13|14|15)\.\d{5}',j['rgi_id']) is not None, 'Unexpected RGI ID')
        require(all(math.isfinite(float(j[k])) and float(j[k])>0 for k in ('rgi_area_km2','polygon_overlap_besham_km2')), 'Invalid glacier area')
    return sorted(jobs,key=lambda j:j['rgi_id'])


def same_glacier(old,new):
    """Compare physical inventory inputs, not grid-specific allocation fields."""
    return (old['rgi_id']==new['rgi_id'] and old['rgi_region']==new['rgi_region'] and
            all(float(old[k])==float(new[k]) for k in ('rgi_area_km2','rgi_centre_lat','rgi_centre_lon')))


def verified(path, job, prov):
    r=legacy.verify_existing(path,job,prov)
    require(r['production_runner_sha256']==prov['driver_sha256'], 'Unexpected production driver')
    hashes=r['model_source_sha256']
    require(set(hashes)==set(legacy.INPUTS) and all(re.fullmatch(r'[0-9a-f]{64}',h) for h in hashes.values()), 'Invalid recorded source hashes')
    return r


def fine_provenance(native):
    return {'method':legacy.METHOD,'native_era5_sha256':native,
            'worklist_sha256':sha(FINE/'worklist.csv'), 'physics_sha256':sha(Path(legacy.physics.__file__)),
            'driver_sha256':sha(Path(legacy.__file__)), 'archive_url':legacy.URL,
            'oggm_version':CONFIG['oggm_version'],'reproduce_omissions':False}


def entry(job, path, r, status):
    return dict(rgi_id=job['rgi_id'],status=status,source_directory=str(path.relative_to(ROOT)),
                daily_sha256=r['daily_csv_sha256'],report_sha256=sha(path/'report.json'),
                overlap_km2=float(job['polygon_overlap_besham_km2']),
                modeled_area_km2=r['glacier_area_m2']/1e6,
                melt_m3=r['diagnostic_summary']['total_disaggregated_melt_m3'],
                rain_m3=r['diagnostic_summary']['total_disaggregated_rain_m3'])


def plan(jobs, prov):
    """Fail closed if an existing result cannot be verified. Cold builds need no 30′ data."""
    old_jobs={}; old_prov=None
    if any((GLACIERS/j['rgi_id']).exists() for j in jobs):
        old_jobs={j['rgi_id']:j for j in read_jobs(ROOT)}
        old_report=read_json(GLACIERS/'production_report.json')
        old_prov=legacy.provenance(prov['native_era5_sha256'],old_report['provenance']['reproduce_omissions'])
        require(old_report['provenance']==old_prov,'30-minute production provenance differs; do not reuse')
    entries=[]; pending=[]
    for j in jobs:
        gid=j['rgi_id']; new=OUTPUT/gid; old=GLACIERS/gid
        if new.exists():
            entries.append(entry(j,new,verified(new,j,prov),'REUSED_5MIN'))
        elif old.exists():
            require(gid in old_jobs and same_glacier(old_jobs[gid],j),f'Old glacier identity differs: {gid}')
            entries.append(entry(j,old,verified(old,old_jobs[gid],old_prov),'REUSED_30MIN'))
        else:
            pending.append(j)
    return entries,pending


@contextmanager
def fine_output():
    # Only this single-threaded, locked controller changes the module binding.
    # Keep legacy source unchanged to preserve its exact baseline hash.
    previous=legacy.OUT
    legacy.OUT=OUTPUT.relative_to(ROOT)
    try:
        yield
    finally:
        legacy.OUT=previous


def report(jobs,entries,prov,finished,phase):
    ok=[e for e in entries if e['status']!='BLOCKED']; bad=[e for e in entries if e['status']=='BLOCKED']
    area=math.fsum(float(j['polygon_overlap_besham_km2']) for j in jobs)
    covered=math.fsum(e['overlap_km2'] for e in ok)
    return dict(status='FINE_GLACIER_PRODUCTION_COMPLETE_PROVISIONAL' if finished and len(ok)==len(jobs) else 'FINE_GLACIER_PRODUCTION_INCOMPLETE',
                phase=phase,provenance=prov,controller_sha256=sha(Path(__file__)),
                expected_glaciers=len(jobs),completed=len(ok),reused_30min=sum(e['status']=='REUSED_30MIN' for e in ok),
                reused_5min=sum(e['status']=='REUSED_5MIN' for e in ok),computed=sum(e['status']=='COMPUTED' for e in ok),
                blocked=len(bad),not_processed_in_selection=len(jobs)-len(entries),
                overlap_km2=area,completed_overlap_km2=covered,unrepresented_overlap_km2=area-covered,
                coverage_percent=100*covered/area,blocked_entries=bad,entries=sorted(entries,key=lambda e:e['rgi_id']),
                limitations=['Reuse validates existing reports, original worklist, current native ERA5 and numerical driver hashes, and daily CSV hashes. Pruned OGGM source files are not rehashed; their recorded hashes and pinned archive source are retained.',
                             'Whole-glacier production is not scaled or routed here; release locations remain provisional.',
                             'No legacy reference omissions are automatically accepted for 5-minute production.'])


def run(args):
    jobs=fine_jobs()
    OUTPUT.mkdir(parents=True,exist_ok=True)
    # Lock both productions: shared archive cache and extracted working directories.
    GLACIERS.mkdir(parents=True,exist_ok=True)
    with (GLACIERS/'.production.lock').open('a') as old_lock, (OUTPUT/'.production.lock').open('a') as lock:
        for f in (old_lock,lock): fcntl.flock(f,fcntl.LOCK_EX|fcntl.LOCK_NB)
        native=ROOT/legacy.CLIMATE/legacy.NATIVE
        cr=read_json(ROOT/legacy.CLIMATE/'conversion_report.json')
        digest=sha(native)
        require(cr['output_sha256'][str(legacy.NATIVE)]==digest and cr['days']==len(legacy.DAYS),'Native ERA5 provenance mismatch')
        prov=fine_provenance(digest)
        entries,pending=plan(jobs,prov)
        path=OUTPUT/'production_report.json'
        print(f'Fine glacier plan: {len(entries)} verified reusable; {len(pending)} require calculation',flush=True)
        atomic_json(path,report(jobs,entries,prov,not pending,'reuse_audit'))
        if args.audit_only or not pending:return
        # Network acquisition must finish before starting numerical work.
        setup_inputs.prepare_oggm('glaciers',allow_download=args.fetch_prepro,jobs=pending)
        climate=legacy.load_climate()
        require(climate[3]==digest,'Native climate changed')
        import oggm
        from oggm import cfg, workflow, utils
        from oggm.core.massbalance import MonthlyTIModel
        require(oggm.__version__==CONFIG['oggm_version'],'Unexpected OGGM version')
        cfg.initialize_minimal(logging_level='WARNING')
        cfg.PARAMS['border']=80;cfg.PARAMS['use_multiprocessing']=False
        cfg.PARAMS['baseline_climate']='ERA5';cfg.PARAMS['rgi_version']='62'
        require(not cfg.PARAMS.get('has_internet',False),'Expected offline OGGM computation')
        w=ROOT/legacy.WORK;w.mkdir(parents=True,exist_ok=True);cfg.PATHS['working_dir']=str(w)
        consecutive=0; finished=False
        try:
            with fine_output():
                for i,j in enumerate(pending,1):
                    gid=j['rgi_id']
                    require(min(shutil.disk_usage(w).free,shutil.disk_usage(OUTPUT).free)>=legacy.MIN_FREE,'Less than 8 GiB free; stopping safely')
                    try:
                        status,r,source=legacy.process(j,climate,prov,workflow,utils,MonthlyTIModel)
                        r=verified(OUTPUT/gid,j,prov)
                        e=entry(j,OUTPUT/gid,r,'COMPUTED' if status=='COMPUTED' else 'REUSED_5MIN')
                        if args.prune_gdirs:
                            try: legacy.prune(source,j)
                            except Exception as exc: e['prune_warning']=str(exc)
                        consecutive=0
                    except Exception as exc:
                        e=dict(rgi_id=gid,status='BLOCKED',error_class=type(exc).__name__,error=str(exc),overlap_km2=float(j['polygon_overlap_besham_km2']))
                        consecutive+=1
                        with (OUTPUT/'production_errors.log').open('a') as f:f.write(f'\n{legacy.utc()} {gid}\n{traceback.format_exc()}\n')
                    entries.append(e)
                    print(f'[{i}/{len(pending)}] {gid} {e["status"]} {e.get("error", "")}',flush=True)
                    if i%25==0:atomic_json(path,report(jobs,entries,prov,False,'production'))
                    require(consecutive<20,'20 consecutive failures; inspect production_errors.log')
                finished=True
        finally:
            atomic_json(path,report(jobs,entries,prov,finished,'production'))
        final=read_json(path)
        print('Complete',final['completed'],'blocked',final['blocked'],'report',path,flush=True)
        if final['blocked'] and args.accept_known_omissions:
            final=approve_known_omissions(final)
            atomic_json(path,final)
            print(final['status'],flush=True)
        else:
            require(final['blocked']==0,'Fine production incomplete; review failures before export')


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--audit-only',action='store_true',help='Verify reusable files and report pending calculations; no download')
    p.add_argument('--fetch-prepro',action='store_true',help='Permit acquisition of missing source archives before offline production')
    p.add_argument('--accept-known-omissions',action='store_true',help='Permit only reviewed missing source inputs after archive inspection')
    p.add_argument('--prune-gdirs',action='store_true',help='Remove verified extracted glacier directories, never archives')
    run(p.parse_args())

if __name__=='__main__': main()
