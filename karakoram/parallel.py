"""Bounded, deterministic dispatch for independent external model jobs.

Threads only coordinate subprocesses; scientific work stays in separate model
processes. Never use this for tasks that mutate shared scientific inputs.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor, wait, FIRST_COMPLETED
from dataclasses import asdict, dataclass
import json
import os
from pathlib import Path

MIB = 1024**2
DEFAULT_WORKER_MIB = 768  # planning allowance, not a measured peak or hard limit
RESERVE_MIB = 2048
THREAD_ENV = ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
              'NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS')


def cpu_counts():
    """Count permitted logical CPUs and distinct Linux physical core pairs."""
    allowed = sorted(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else list(range(os.cpu_count() or 1))
    cores = set()
    try:
        for cpu in allowed:
            p = Path(f'/sys/devices/system/cpu/cpu{cpu}/topology')
            cores.add(((p/'physical_package_id').read_text().strip(), (p/'core_id').read_text().strip()))
    except OSError:
        # Unknown topology: conservative fallback rather than assuming SMT ratio.
        return len(allowed), 1
    return len(allowed), max(1,len(cores))


def available_mib():
    """Linux MemAvailable (excluding swap), capped by a visible cgroup v2 limit."""
    try:
        entries = dict((k, int(v.split()[0])) for k,v in (line.split(':',1) for line in Path('/proc/meminfo').read_text().splitlines()) if v.strip().split()[0].isdigit())
        available = entries['MemAvailable'] // 1024
    except (OSError, KeyError, ValueError, IndexError):
        return None
    try:
        group = next(line.split(':',2)[2] for line in Path('/proc/self/cgroup').read_text().splitlines() if line.startswith('0::'))
        root = Path('/sys/fs/cgroup'); p = root / group.lstrip('/')
        for folder in (p,*p.parents):
            if folder != root and root not in folder.parents: break
            limit = (folder/'memory.max').read_text().strip()
            if limit != 'max':
                current = int((folder/'memory.current').read_text())
                available = min(available, max(0,(int(limit)-current)//MIB))
    except (OSError, StopIteration, ValueError):
        pass  # host MemAvailable is still usable; no claim of hard enforcement
    return available


@dataclass(frozen=True)
class Plan:
    requested: str
    workers: int
    pending: int
    logical_cpus: int
    physical_cores: int
    available_mib: int | None
    worker_mib: int
    reserve_mib: int


def plan(requested, pending, worker_mib=DEFAULT_WORKER_MIB, reserve_mib=RESERVE_MIB):
    if pending < 0 or worker_mib <= 0 or reserve_mib < 0:
        raise ValueError('Invalid batch resource limits')
    logical, physical = cpu_counts(); mem = available_mib()
    if str(requested) == 'auto':
        wanted = physical
    else:
        try: wanted = int(requested)
        except (TypeError, ValueError): raise ValueError('--jobs must be auto or a positive integer') from None
        if wanted < 1 or wanted > logical: raise ValueError(f'--jobs must be between 1 and {logical}, or auto')
    if pending == 0: workers = 0
    else:
        # Unknown memory: do not launch a concurrent batch blindly.
        memory_slots = 1 if mem is None else max(0,(mem-reserve_mib)//worker_mib)
        if not memory_slots: raise RuntimeError('Insufficient available memory for a worker plus reserve; close other applications or review the planning allowance')
        workers = min(wanted,pending,logical,memory_slots)
    return Plan(str(requested),workers,pending,logical,physical,mem,worker_mib,reserve_mib)


def child_env():
    """Prevent nested BLAS/OpenMP thread pools in independent model processes."""
    return {**os.environ, **dict.fromkeys(THREAD_ENV,'1'), 'PYTHONUNBUFFERED':'1'}


def run_batch(tasks, worker, resource_plan):
    """Run named independent tasks, return results in input order.

    Stop submitting new tasks after a failure; allow already-running jobs to
    finish so successful checkpoints survive. No shared cwd changes or worker
    mutation of parent process globals. Worker is responsible for output locks,
    provenance, atomic checkpoints and subprocess error handling.
    """
    items=list(tasks.items())
    if len(items)!=resource_plan.pending: raise ValueError('Resource plan does not match task count')
    if not items: return {}
    if not 1 <= resource_plan.workers <= len(items): raise ValueError('Invalid worker count')
    results={}; errors={}; remaining=iter(items)
    with ThreadPoolExecutor(max_workers=resource_plan.workers) as pool:
        active={}
        def submit():
            try: name,value=next(remaining)
            except StopIteration: return
            active[pool.submit(worker,name,value)]=name
        for _ in range(resource_plan.workers): submit()
        while active:
            done,_=wait(active,return_when=FIRST_COMPLETED)
            for f in done:
                name=active.pop(f)
                try: results[name]=f.result()
                except Exception as exc: errors[name]=exc
            if not errors:
                for _ in done: submit()
    if errors:
        names=', '.join(k for k,_ in items if k in errors)
        raise RuntimeError(f'Batch failed: {names}; completed cases retained; see individual logs') from errors[next(iter(errors))]
    return {name:results[name] for name,_ in items}


def main():
    p=argparse.ArgumentParser(description='Report safe worker planning for independent CWatM jobs (no simulations launched).')
    p.add_argument('--jobs',default='auto'); p.add_argument('--tasks',type=int,default=8)
    p.add_argument('--worker-mib',type=int,default=DEFAULT_WORKER_MIB)
    args=p.parse_args()
    print(json.dumps(asdict(plan(args.jobs,args.tasks,args.worker_mib)),indent=2))

if __name__=='__main__': main()
