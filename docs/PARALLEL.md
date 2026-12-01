# Independent simulation concurrency

`bash workflow.sh resources --tasks 6 --jobs auto` reports a worker plan without
running the model. Automatic mode uses distinct physical cores within the CPU
affinity mask, then limits workers by pending tasks and available RAM. Manual
`--jobs N` permits logical CPU concurrency, still capped by the RAM estimate.
The initial allowance is 768 MiB per worker and a 2 GiB reserve (not a measured
peak or hard memory limit); swap is not counted. Benchmark actual throughput and
memory before increasing concurrency. A laptop may be thermally constrained.

`karakoram.parallel.run_batch` is the reusable dispatcher for independent model
cases. It schedules distinct named jobs, collects results in input order, stops
submitting on failure, retains completed checkpoints, and caps child BLAS/OpenMP
threads via `child_env()`. The caller must supply separate output directories,
read-only common inputs, provenance checks and locks. It does not speed up a
single CWatM process, or divide a single frozen historical trajectory across independent workers. The v0.2.5 production run uses one CWatM process and the shared child thread limits. The
scientific sensitivity workflows can opt into the dispatcher without modifying
historical fingerprints. No generated data or new dependencies are introduced.
