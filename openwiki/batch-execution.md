---
type: operations
title: SLURM batch execution and smoke runs
description: How the Adastra and Jean Zay SLURM launchers set up the environment, submit the pipeline, and validate results with smoke checks.
tags: [slurm, batch, launchers, smoke-check, adastra, jean-zay]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-b38529486a47fab0037463c3
    resource: repo://docs/how-to/batch-scheduler.md
  - id: openwiki-source-23b9837787c8f170a29c2574
    resource: repo://scripts/smoke_check.py
  - id: openwiki-source-bb8a90b7d5cb532cb27bcde2
    resource: repo://slurm/adastra-stream.slurm
  - id: openwiki-source-796e61550a2d92157f4a98cc
    resource: repo://slurm/adastra.slurm
  - id: openwiki-source-30d613883f83eb6c5ffdfaac
    resource: repo://slurm/env.sh
  - id: openwiki-source-04b93ac88a7273c22efdf5e2
    resource: repo://slurm/jean-zay-big.slurm
  - id: openwiki-source-b0371604a0a169354138bbf5
    resource: repo://slurm/jean-zay.slurm
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# SLURM batch execution and smoke runs

The `slurm/` directory contains launchers for Adastra GENOA, Jean Zay cpu_p1 and the column-free streaming pipeline. Submit from the repository root (or pass the checkout paths the launcher expects); launchers source `slurm/env.sh` and run `scripts/pipeline.py` (or `pipeline_noWriteCol.py`) under `srun` ([docs/how-to/batch-scheduler.md](../docs/how-to/batch-scheduler.md#L5-L36)).

## Shared environment

`slurm/env.sh` resolves `REPO_DIR` from its own location and `SRC` as the parent directory holding sibling `DDFacet`, `killMS` and related checkouts ([slurm/env.sh](../slurm/env.sh#L6-L13)). It:

- selects `DATA_DIR` from `DDF_SIM_DIR`, `SCRATCH` or `SCRATCHDIR` and `CFG` from `DDF_PIPELINE_CFG` with a default simulated parset ([slurm/env.sh](../slurm/env.sh#L15-L21));
- activates `$REPO_DIR/.venv`, pins BLAS/OpenMP/NumExpr threads, sets `PYTHONPATH_FIRST=1`, `DDF_LOCAL_DEV=1`, `DDF_PIPELINE_CATALOGS` and prepends sibling package and build paths to `PYTHONPATH`, `LD_LIBRARY_PATH` and `PATH` ([slurm/env.sh](../slurm/env.sh#L23-L58));
- prints the resolved `REPO_DIR`, `SRC`, `DATA_DIR`, `CFG` and task CPU count into the job output ([slurm/env.sh](../slurm/env.sh#L60-L66)).

## Launchers

| Launcher | Default layout | Default resources | Account handling |
| --- | --- | --- | --- |
| `slurm/adastra.slurm` | 1 rank/node × 192 threads, GENOA constraint | 1 node, 40 min, exclusive | No account line; pass `--account=<project>` |
| `slurm/jean-zay.slurm` | 1 rank/node × 40 threads, `cpu_p1` | 1 node, 40 min, exclusive | Header sets `--account=doz@cpu`; override on `sbatch` |
| `slurm/jean-zay-big.slurm` | 1 rank/node, `cpu_p1` | 12 nodes, 13 h, exclusive | No account line; pass `--account=<project>` |
| `slurm/adastra-stream.slurm` | 2 ranks/node × 96 threads, GENOA constraint | 2 nodes, 12 h, exclusive | No account line; pass `--account=<project>` |

These defaults come from the launcher headers ([slurm/adastra.slurm](../slurm/adastra.slurm#L1-L30), [slurm/jean-zay.slurm](../slurm/jean-zay.slurm#L1-L24), [slurm/jean-zay-big.slurm](../slurm/jean-zay-big.slurm#L1-L39), [slurm/adastra-stream.slurm](../slurm/adastra-stream.slurm#L1-L15)). The Adastra launcher loads Cray MPICH and exposes its ABI library when `CRAY_MPICH_DIR` is set ([slurm/adastra.slurm](../slurm/adastra.slurm#L23-L47)); Jean Zay launchers load gcc, OpenMPI, CMake and GSL ([slurm/jean-zay.slurm](../slurm/jean-zay.slurm#L19-L22), [slurm/jean-zay-big.slurm](../slurm/jean-zay-big.slurm#L41-L46)).

Launchers resolve `REPO_DIR` from `SLURM_SUBMIT_DIR` because SLURM copies scripts to a spool directory, fail if `slurm/env.sh` cannot be found, change into `DATA_DIR`, run `srun ... pipeline.py "$CFG"`, and skip the smoke check when the pipeline exits non-zero ([slurm/adastra.slurm](../slurm/adastra.slurm#L32-L62), [slurm/jean-zay.slurm](../slurm/jean-zay.slurm#L26-L49)).

Use the launcher overrides described in the guide for multi-rank nodes, e.g. `--nodes=6 --ntasks-per-node=2 --cpus-per-task=96`, and set `[machine] NCPU_DDF = NCPU_killms` to the threads per rank ([docs/how-to/batch-scheduler.md](../docs/how-to/batch-scheduler.md#L41-L57)).

## Smoke check

`scripts/smoke_check.py RUN_DIR --reference FILE` validates a finished run without requiring pixel-level reproducibility ([scripts/smoke_check.py](../scripts/smoke_check.py#L1-L16)). For the given reference JSON it checks:

1. every listed `artifact` exists under the run directory;
2. no file under `logs/` contains `Traceback`;
3. the restored image exists and its global statistics (`mean`, `std`, `p1`, `p99`, `max`) match expected values within per-statistic relative tolerances and optional absolute floors ([scripts/smoke_check.py](../scripts/smoke_check.py#L28-L62), [scripts/smoke_check.py](../scripts/smoke_check.py#L65-L110)).

It prints `PASS` or `FAIL` and returns exit status 0 or 1 accordingly. The launchers run it only when `DDF_SMOKE_CHECK=1`. Default references are configuration-specific: `adastra.slurm` and `jean-zay.slurm` use `tests/data/smoke_reference_june26.json` (falling back to `smoke_reference.json`), `jean-zay-big.slurm` uses `tests/data/smoke_reference_lotss.json` (falling back to the June 26 reference), and `DDF_SMOKE_REFERENCE` overrides the choice ([slurm/adastra.slurm](../slurm/adastra.slurm#L56-L62), [slurm/jean-zay.slurm](../slurm/jean-zay.slurm#L44-L49), [slurm/jean-zay-big.slurm](../slurm/jean-zay-big.slurm#L63-L68)).

## Resubmitting after a stop

`[control] restart=True` reuses existing products in the same run directory; append a guarded `sbatch` for `terminating gracefully` only when automatic resumption after a clean `SIGUSR1` stop is desired, so real errors do not loop ([docs/how-to/batch-scheduler.md](../docs/how-to/batch-scheduler.md#L82-L93)). See [Restart, state and failure handling](restart-and-state.md) for repair rules after a kill.

## Streaming launcher

`slurm/adastra-stream.slurm` runs `pipeline_noWriteCol.py` with two ranks per GENOA node and 96 threads per rank, uses `scripts/ddf-pystage` to stage the Python stack, strips `/pe/cce/` from `LD_LIBRARY_PATH`, sets single-threaded BLAS/OpenMP and CXI fork-safety variables, and runs `srun --label --kill-on-bad-exit=1` ([slurm/adastra-stream.slurm](../slurm/adastra-stream.slurm#L30-L86)). See [Streaming pipeline](streaming-pipeline.md) for the driver differences.
