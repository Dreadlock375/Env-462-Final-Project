"""Acquire regional ISIMIP3b forcing for the full ensemble without changing v0.3.0.

Only raw acquisition is authorized here. Long-horizon bias correction, glacier
continuation and hydrology must be separately implemented and verified.
"""
from __future__ import annotations
import argparse
import datetime as dt
import fcntl
from pathlib import Path
import shutil
import tempfile
import time
import zipfile
import threading
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from .common import ROOT, require, sha, read_json, atomic_json
from . import future_preparation as prep, production as prod, prepare_climate as pc, terrain

MODELS = {m: ('r1i1p1f2' if m == 'UKESM1-0-LL' else 'r1i1p1f1') for m in prep.MODELS}
SCENARIOS = tuple(prep.SCENARIOS)
BASE = ROOT/'data/climate/isimip3b'
OUT = ROOT/'results/5min/future/ensemble_acquisition'
BBOX = [70.5, 84., 29., 39.]
HIST = [(2001, 2010), (2011, 2014)]
FUTURE = [(2015, 2020)] + [(y, y+9) for y in range(2021, 2100, 10)]
MIN_FREE = 8 * 1024**3
PENDING_STATES = ('queued', 'started', 'deferred', 'scheduled')
# netCDF4/HDF5 calls must not run concurrently in threads.
VALIDATION_LOCK = threading.Lock()


def batches(models, scenarios):
    """One historical batch per model, never duplicated per SSP."""
    for model in models:
        require(model in MODELS, 'Unknown model: '+model)
        for experiment, periods in [('historical', HIST), *((s, FUTURE) for s in scenarios)]:
            require(experiment == 'historical' or experiment in SCENARIOS, 'Unknown scenario')
            for start, end in periods:
                key = f'{experiment}_{start}_{end}'
                # The existing pilot kept GFDL historical data under ssp370.
                branch = ('ssp370' if model == 'GFDL-ESM4' else 'historical') if experiment == 'historical' else experiment
                prefix = f'{model.lower()}_{MODELS[model]}_w5e5_{experiment}'
                paths = [f'ISIMIP3b/InputData/climate/atmosphere/bias-adjusted/global/daily/{experiment}/{model}/{prefix}_{v}_global_daily_{start}_{end}.nc' for v in prep.VARIABLES]
                yield dict(model=model, experiment=experiment, key=key, start=start, end=end,
                           relative_folder=f'{model.lower()}/{branch}/regional/{key}',
                           request=dict(paths=paths, operations=[dict(operation='cutout_bbox', bbox=BBOX.copy())]))


def expected_names(batch):
    # File service's cutout naming convention, verified against the v0.3.0 receipts.
    stem = f"{batch['model'].lower()}_{MODELS[batch['model']]}_w5e5_{batch['experiment']}"
    return {v: f"{stem}_{v}_lon70.5to84.0lat29.0to39.0_daily_{batch['start']}_{batch['end']}.nc" for v in prep.VARIABLES}


def check_receipt(folder, batch, receipt):
    require(receipt['request'] == batch['request'], 'Receipt request mismatch: '+str(folder))
    expected = expected_names(batch)
    require(set(receipt['files']) == set(expected.values()), 'Wrong model/member/scenario/period filenames')
    prod.authenticate_inputs(folder, receipt['files'])
    validation = prep.validate_cutout(folder, receipt['files'], batch['key'])
    require(validation == receipt['validation'], 'Receipt validation mismatch')
    for v, r in validation.items():
        require(r['file'] == expected[v] and r['units'] == pc.META[v][0] and r['masked_values'] == 0 and r['grid_shape'] == [20, 27], 'Invalid climate variable: '+v)
        if v not in ('tas', 'tasmin', 'tasmax'):
            require(r['minimum'] >= 0, 'Negative climate variable: '+v)
    # The archived pilot grid is the common 0.5 degree pixel-centre cutout.
    # Check actual coordinates and alignment, not just array shape.
    from netCDF4 import Dataset
    import numpy as np
    with Dataset(folder/expected['tas']) as ds:
        lat, lon = np.asarray(ds['lat'][:], float), np.asarray(ds['lon'][:], float)
        require(np.allclose(np.sort(lat), np.arange(29.25, 39, .5)) and np.allclose(np.sort(lon), np.arange(70.75, 84, .5)), 'Unexpected regional pixel centres')
    return dict(grid_lat=lat.tolist(), grid_lon=lon.tolist(), bytes=sum((folder/n).stat().st_size for n in receipt['files']))


def check_url(url):
    require(isinstance(url, str) and url.startswith(prep.API+'/'), 'Unexpected ISIMIP job/download URL')
    return url


def check_stop(stop):
    require(not stop.is_set(), 'Acquisition interrupted; saved jobs retained')


def get_job(session, batch, folder, stop, poll_seconds, timeout_minutes):
    """Resume the recorded job; never duplicate a job on a transient GET error."""
    path = folder/'job.json'
    job = None
    check_stop(stop)
    if path.exists():
        saved = read_json(path)
        require(saved['request'] == batch['request'], 'Saved job request differs')
        if saved['response'].get('job_url'):
            response = session.get(check_url(saved['response']['job_url']), timeout=(15, 30))
            if response.status_code not in (404, 410):
                response.raise_for_status(); job = response.json()
    if job is None:
        check_stop(stop)
        response = session.post(prep.API, json=batch['request'], timeout=(15, 30))
        response.raise_for_status(); job = response.json()
    deadline = time.monotonic() + 60 * timeout_minutes
    while True:
        atomic_json(path, dict(request=batch['request'], response=job))
        status = job['status']
        print(batch['model'], batch['key'], status, job.get('meta', {}), flush=True)
        if status == 'finished':
            require(not job.get('meta', {}).get('errors'), 'Server reported partial cutout errors')
            return job
        require(status in PENDING_STATES, 'ISIMIP cutout failed: '+str(job))
        remaining = deadline - time.monotonic()
        require(remaining > 0, 'Server job still pending; rerun to resume polling')
        stop.wait(min(poll_seconds, remaining))
        check_stop(stop)
        require(time.monotonic() < deadline, 'Server job still pending; rerun to resume polling')
        response = session.get(check_url(job['job_url']), timeout=(15, 30))
        response.raise_for_status(); job = response.json()


def acquire(session, batch, folder, stop, transfers, poll_seconds, timeout_minutes):
    folder.mkdir(parents=True, exist_ok=True)
    require(shutil.disk_usage(ROOT).free >= MIN_FREE, 'Less than 8 GiB free; stop acquisition')
    job = get_job(session, batch, folder, stop, poll_seconds, timeout_minutes)
    archive = folder/'cutout.zip.part'
    # Only two transfers at a time; validation runs separately under one lock.
    while not transfers.acquire(timeout=.5):
        check_stop(stop)
    try:
        check_stop(stop)
        print(batch['model'], batch['key'], 'downloading', flush=True)
        with session.get(check_url(job['file_url']), stream=True, timeout=(15, 60)) as response:
            response.raise_for_status()
            with archive.open('wb') as f:
                for chunk in response.iter_content(1024*1024):
                    check_stop(stop)
                    if chunk:
                        require(shutil.disk_usage(ROOT).free >= MIN_FREE, 'Less than 8 GiB free during transfer')
                        f.write(chunk)
    finally:
        transfers.release()
    expected = set(expected_names(batch).values())
    with VALIDATION_LOCK:
        check_stop(stop)
        with tempfile.TemporaryDirectory(prefix='.validate-', dir=folder) as name:
            stage = Path(name)
            with zipfile.ZipFile(archive) as z:
                members = [m for m in z.infolist() if not m.is_dir() and m.filename.endswith('.nc')]
                require(len(members) == len(expected) and {Path(m.filename).name for m in members} == expected, 'Unexpected cutout contents')
                for member in members:
                    require(member.file_size < 1024**3 and shutil.disk_usage(ROOT).free >= MIN_FREE + member.file_size, 'Regional file too large or disk reserve insufficient')
                    with z.open(member) as src, (stage/Path(member.filename).name).open('wb') as dst:
                        shutil.copyfileobj(src, dst)
            hashes = {n: sha(stage/n) for n in sorted(expected)}
            receipt = dict(request=batch['request'], job=job, files=hashes, validation=prep.validate_cutout(stage, hashes, batch['key']))
            info = check_receipt(stage, batch, receipt)
            for n in sorted(expected): (stage/n).replace(folder/n)
            atomic_json(folder/'receipt.json', receipt)
        archive.unlink(missing_ok=True)
    return info


def saved_pending(batch):
    folder = BASE/batch['relative_folder']
    path = folder/'job.json'
    if (folder/'receipt.json').is_file() or not path.is_file(): return False
    saved = read_json(path)
    require(saved['request'] == batch['request'], 'Saved job request differs: '+str(path))
    return saved['response'].get('status') in PENDING_STATES


def new_session():
    import requests
    from requests.adapters import HTTPAdapter
    from urllib3.util.retry import Retry
    session = requests.Session()
    # Do not retry POST automatically. An ambiguous POST can have created a job.
    session.mount('https://', HTTPAdapter(max_retries=Retry(total=2, connect=0, read=0,
        backoff_factor=2, status_forcelist=(500, 502, 503, 504),
        allowed_methods={'GET'}, respect_retry_after_header=False)))
    return session


def fetch_one(batch, stop, transfers, poll_seconds, timeout_minutes):
    with new_session() as session:
        return acquire(session, batch, BASE/batch['relative_folder'], stop, transfers, poll_seconds, timeout_minutes)


def concurrent_fetch(pending, jobs, worker, accept, stop):
    """Refill successful slots only. A failed slot retires, since its server job may still be alive."""
    todo = iter(pending)
    running = {}
    failures = []
    def submit(pool):
        b = next(todo, None)
        if b is not None and not stop.is_set(): running[pool.submit(worker, b)] = b
    pool = ThreadPoolExecutor(max_workers=jobs)
    try:
        for _ in range(jobs): submit(pool)
        while running:
            done, _ = wait(running, return_when=FIRST_COMPLETED)
            for f in done:
                b = running.pop(f)
                try:
                    info = f.result()
                    accept(b, info)
                except Exception as exc:
                    failure = dict(batch=b['key'], model=b['model'], error=type(exc).__name__+': '+str(exc))
                    failures.append(failure)
                    print('Batch blocked; retiring its slot:', failure, flush=True)
                else:
                    submit(pool)
    finally:
        stop.set()
        pool.shutdown(wait=True, cancel_futures=True)
    return failures


def estimate(batch):
    days = (dt.date(batch['end']+1, 1, 1)-dt.date(batch['start'], 1, 1)).days
    return days * 20 * 27 * len(prep.VARIABLES) * 4


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--model', choices=['all', *MODELS], default='all')
    p.add_argument('--scenario', choices=['all', *SCENARIOS], default='all')
    p.add_argument('--fetch', action='store_true', help='Acquire missing batches; otherwise print and save plan only')
    p.add_argument('--jobs', type=int, default=4, choices=range(1, 5), help='Maximum outstanding regional batches (default 4)')
    p.add_argument('--downloads', type=int, default=2, choices=(1, 2), help='Maximum simultaneous ZIP transfers')
    p.add_argument('--poll-seconds', type=int, default=30, help='Status polling interval (minimum 30 seconds)')
    p.add_argument('--queue-timeout-minutes', type=int, default=180, help='Maximum wait per job per invocation')
    args = p.parse_args()
    if args.poll_seconds < 30 or args.queue_timeout_minutes < 1:
        p.error('Poll interval must be >=30 seconds and queue timeout positive')
    models = list(MODELS) if args.model == 'all' else [args.model]
    scenarios = list(SCENARIOS) if args.scenario == 'all' else [args.scenario]
    # Start with the pilot GFDL SSP370 extension whenever the full ensemble is selected.
    if 'ssp370' in scenarios: scenarios = ['ssp370', *[s for s in scenarios if s != 'ssp370']]
    plan = list(batches(models, scenarios)); OUT.mkdir(parents=True, exist_ok=True)
    pending = [b for b in plan if not (BASE/b['relative_folder']/'receipt.json').is_file()]
    with (OUT/'.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX|fcntl.LOCK_NB)
        atomic_json(OUT/'plan.json', dict(models=models, scenarios=scenarios, batches=plan, files=len(plan)*9,
                    missing_receipts=len(pending), estimated_missing_uncompressed_bytes=sum(map(estimate, pending)),
                    status='RAW_ACQUISITION_ONLY', reference=[2005, 2019], projection=[2020, 2100]))
        print(f'{len(plan)} batches, {len(pending)} without receipts, estimated missing raw float32 payload {sum(map(estimate, pending))/1e9:.2f} GB', flush=True)
        if not args.fetch: return
        records = []; grid = None; failure = None; failures = []
        stop = threading.Event()
        transfers = threading.BoundedSemaphore(min(args.downloads, args.jobs))
        def accept(b, info):
            nonlocal grid
            info = dict(info)
            xy = (info.pop('grid_lat'), info.pop('grid_lon'))
            if grid is None: grid = xy
            require(xy == grid, 'Coordinate ordering differs across climate batches')
            path = BASE/b['relative_folder']/'receipt.json'
            records.append(dict(model=b['model'], key=b['key'], folder=b['relative_folder'], receipt_sha256=sha(path), **info))
            print('Authenticated', len(records), '/', len(plan), b['model'], b['key'], flush=True)
        try:
            # Recheck pending after acquiring the project lock. Authenticate existing receipts first.
            pending = []
            for b in plan:
                dest = BASE/b['relative_folder']; path = dest/'receipt.json'
                if path.is_file(): accept(b, check_receipt(dest, b, read_json(path)))
                else: pending.append(b)
            # Count saved outstanding jobs across the whole ensemble, even for filtered invocations.
            all_active = [b for b in batches(MODELS, SCENARIOS) if saved_pending(b)]
            active = [b for b in pending if saved_pending(b)]
            require(len(all_active) <= args.jobs and len(all_active) == len(active),
                    'Saved outstanding jobs exceed the selected slots/scope; resume the full ensemble with --jobs 4')
            active_folders = {b['relative_folder'] for b in active}
            pending = active + [b for b in pending if b['relative_folder'] not in active_folders]
            print(f'Resuming {len(active)} saved jobs; {args.jobs} batch slots, {min(args.downloads,args.jobs)} transfers', flush=True)
            failures = concurrent_fetch(pending, args.jobs,
                lambda b: fetch_one(b, stop, transfers, args.poll_seconds, args.queue_timeout_minutes), accept, stop)
            require(len(records) == len(plan) and not failures, 'Incomplete acquisition; saved jobs retained; inspect report and rerun')
        except (Exception, KeyboardInterrupt) as exc:
            failure = dict(error=type(exc).__name__+': '+str(exc))
            raise
        finally:
            stop.set()
            records.sort(key=lambda r: r['folder'])
            status = 'ENSEMBLE_RAW_CLIMATE_COMPLETE' if len(records) == len(plan) and failure is None else 'ENSEMBLE_RAW_CLIMATE_INCOMPLETE'
            atomic_json(OUT/'report.json', dict(status=status, models=models, scenarios=scenarios, requested=len(plan), authenticated=len(records), failure=failure, failures=failures, records=records, total_bytes=sum(r['bytes'] for r in records)))
            files = [(OUT/'plan.json', 'plan.json'), (OUT/'report.json', 'report.json')]
            files.extend((BASE/r['folder']/'receipt.json', r['folder']+'/receipt.json') for r in records)
            terrain.archive(OUT, '5min_ensemble_acquisition_review.zip', files)
        print(status, flush=True)


if __name__ == '__main__': main()
