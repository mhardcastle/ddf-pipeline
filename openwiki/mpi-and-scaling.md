---
type: concept
title: MPI, CPU allocation and scaling
description: The pipeline's MPI rank/thread model, list checks, data distribution, cross-node file movement, monitoring and performance comparison tools.
tags: [mpi, scaling, performance, monitoring, cpu-allocation]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-4ce2c1dabf7337ff18ef21e2
    resource: repo://docs/explanation/mpi.md
  - id: openwiki-source-d0d9abdfcce2f4756ee596fc
    resource: repo://docs/how-to/mpi-mode.md
  - id: openwiki-source-ace89e860fba43ee3f2af04e
    resource: repo://scripts/compare_runs.py
  - id: openwiki-source-d1b4e8a62fe1dfbc038ca1b1
    resource: repo://scripts/perf_report.py
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
  - id: openwiki-source-d022b69e41408b77429e811d
    resource: repo://utils/getcpus.py
  - id: openwiki-source-6f65951de9dbf51e0c6994ed
    resource: repo://utils/mpi_manager.py
  - id: openwiki-source-9164fc0fe05ec6757507794e
    resource: repo://utils/startup_checks.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# MPI, CPU allocation and scaling

`ddf-pipeline` uses MPI to distribute Measurement Sets across ranks and nodes. `scripts/pipeline.py` obtains `MPI_SIZE`, `RANK`, `LOCAL_RANK` and `NODE_ID` from `DDFacet.Other.MPIManager` (with `mpi4py`) and enables MPI mode only when `MPI_SIZE > 1`; without MPI it falls back to rank 0, size 0 ([scripts/pipeline.py](../scripts/pipeline.py#L30-L45), [utils/mpi_manager.py](../utils/mpi_manager.py#L1-L46)). There is no option to toggle MPI: it is driven by how the job is launched (`srun pipeline.py` or `mpirun -np ... pipeline.py`).

## Startup checks and data distribution

Every MPI rank must own at least one Measurement Set, because imaging and calibration collectives run on `MPI.COMM_WORLD` and idle ranks deadlock. `check_mslist_ranks` runs at the start of `main()` and rejects missing lists, blank entries, or lists shorter than the MPI rank count with a `Configuration error` message and exit/abort status 2 ([utils/startup_checks.py](../utils/startup_checks.py#L8-L61), [scripts/pipeline.py](../scripts/pipeline.py#L1421-L1432)).

`MSSet` in `utils/mpi_manager.py` parses entries as `host:path` or `host@N:path` (the N-th rank on a host) and writes per-rank lists `local_<host>@<rank>_mslist.txt` and `..._fullmslist.txt`; unprefixed entries are dealt to ranks in turn, cycling when there are more MSs than ranks ([utils/mpi_manager.py](../utils/mpi_manager.py#L89-L151), [utils/mpi_manager.py](../utils/mpi_manager.py#L283-L307)). `mpi_manager` raises `MSs lists not consistent` if a small-list MS is absent from the full list for the same node/rank ([utils/mpi_manager.py](../utils/mpi_manager.py#L246-L267)).

## Execution model

All ranks run `main()` and stay in step through collectives ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L20-L45)):

- **Rank-0-only stages** (masks, catalogues, clustering, model filtering, merging/smoothing) are wrapped with `_mpi_rank0_guard()`; other ranks return and wait at the next checkpoint.
- **Imaging:** each rank imports and runs `DDFacet.DDF.driver(OP_IN=OP)` in its own process. Rank 0 first runs `DDF.py` with `DDF_SAVE_OPTIONS_AND_EXIT=1` to write `last_DDFacet.finalised.obj`, distributes it if needed, then all ranks execute imaging. Consequently there is no `logs/DDF-<image>.log`; DDFacet's `<image>.log` and per-rank `.rank_<N>.ddfcache` caches remain ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L62-L78)).
- **Calibration:** `kMS.py` has no native MPI (`DDF_FORCE_NOT_USE_MPI=1`); `killms_data_mpi` uses `mpi_manager.callParallel` so each rank runs `killms_data_serial` on its local MSs. Rank 0 gathers solutions with `scpGatherSolutions`, merges/smooths them, and scatters results with `scpScatterSolutions` ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L80-L87), [utils/mpi_manager.py](../utils/mpi_manager.py#L345-L406)).

## File movement and failure modes

`CheckDistributedFS()` treats `nfs`, `beegfs`, `lustre`, `gpfs` and `ceph` mounts as shared, so no copying is needed; on other filesystems rank 0 uses `scp` and `ssh` through `os.system` with output suppressed and status unchecked ([utils/mpi_manager.py](../utils/mpi_manager.py#L58-L87), [utils/mpi_manager.py](../utils/mpi_manager.py#L309-L343)). This requires identical absolute paths and passwordless SSH between nodes.

Ranks synchronize only by reaching the same collective call. A Python exception on one rank, a `kMS.py` failure after workers start, or a DDFacet error caught inside one rank can leave the other ranks waiting indefinitely; there are no collective timeouts. `SIGUSR1` stops also become unreliable under MPI after the first in-process image because DDFacet installs its own handler, so always run under a job time limit and treat silence as trouble ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L131-L149)).

## CPU/thread allocation

`getcpus()` returns the number of lines in `$PBS_NODEFILE` when that file exists; otherwise it returns the process CPU-affinity count (falling back to physical core count when affinity is unavailable) ([utils/getcpus.py](../utils/getcpus.py#L4-L20)). `NCPU_DDF` and `NCPU_killms` default to `getcpus()` and should be set explicitly to the per-rank thread count: on Adastra GENOA that is 192 threads for one rank/node, 96 for two or 64 for three; on Jean Zay cpu_p1 it is 40 for one or 20 for two ([docs/how-to/mpi-mode.md](../docs/how-to/mpi-mode.md#L82-L96)). `NCPU_killms` below 4 causes DI solves to fail; single-threaded BLAS/OpenMP variables keep library threads from oversubscribing cores ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L151-L157), [docs/how-to/hardware-and-memory.md](../docs/how-to/hardware-and-memory.md#L110-L120)).

## Monitoring and reporting tools

`[control] monitor_dir` sets `DDF_MONITOR_DIR`; monitors run per node and write CSVs named with host, rank and node, so `monitor_dir = .` keeps one set per run directory instead of overwriting files in `$HOME` ([docs/explanation/mpi.md](../docs/explanation/mpi.md#L98-L106), [scripts/pipeline.py](../scripts/pipeline.py#L1519-L1526)).

- `scripts/perf_report.py -j <jobids>` queries `sacct` for the job row and pipeline step `<jobid>.0` and computes elapsed seconds, CPU efficiency, average cores, MaxRSS/AveRSS per job and energy; `--json` emits the sanitised row format used for run reports, `--cpus-per-node` selects 40 (Jean Zay) or 192 (Adastra), and `--exclusive` is available when older Slurm lacks the `Exclusive` field ([scripts/perf_report.py](../scripts/perf_report.py#L1-L16), [scripts/perf_report.py](../scripts/perf_report.py#L116-L199)).
- `scripts/compare_runs.py manifest DIR OUT [--exclude PAT]` hashes every file in a run directory with SHA256, and `compare A B` reports identical, changed and one-sided files ([scripts/compare_runs.py](../scripts/compare_runs.py#L1-L10), [scripts/compare_runs.py](../scripts/compare_runs.py#L24-L73)).
- `scripts/smoke_check.py` validates final artifacts, absence of log tracebacks and image statistics against a configuration-specific reference; see [Quality control, tests and validation](quality-and-testing.md).

The validated layouts and measured results for this branch are recorded in the machine notes and run reports ([docs/machines/adastra.md](../docs/machines/adastra.md#L143-L201), [docs/machines/jean-zay.md](../docs/machines/jean-zay.md#L69-L133), [docs/runs.md](../docs/runs.md)). Use the same rank/thread conventions and launcher environment described in [SLURM batch execution and smoke runs](batch-execution.md) when reproducing them.
