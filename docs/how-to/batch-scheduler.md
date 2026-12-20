# Run under a batch scheduler

*[All guides](README.md) · [ddf-pipeline](../README.md)*

SLURM launchers ship in `slurm/` for Adastra, Jean Zay and the streaming
pipeline. Submit from the repository root; they resolve the checkout from the
submit directory and source `slurm/env.sh`.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| SLURM account | Yes | Your centre |
| Node memory and `/dev/shm` ([Hardware and memory](hardware-and-memory.md)) | Yes | Your centre |
| Installed environment and data ([Install ddf-pipeline](install.md), [Data](../data.md)) | Yes | You |
| Working directory with data, lists, parset | Yes | You |

## Launchers

| Launcher | Layout | Defaults | Account |
| --- | --- | --- | --- |
| `slurm/adastra.slurm` | 1 rank/node × 192 threads | 1 GENOA node, 40 min, exclusive | none: pass `--account` |
| `slurm/jean-zay.slurm` | 1 rank/node × 40 threads | 1 cpu_p1 node, 40 min | `doz@cpu` (override) |
| `slurm/jean-zay-big.slurm` | 1 rank/node | 12 nodes, 13 h | none |
| `slurm/adastra-stream.slurm` | 2 ranks/node × 96 threads | streaming driver | none |

`slurm/env.sh` activates `$REPO_DIR/.venv`, sets `PYTHONPATH` to sibling
`DDFacet`, `killMS`, `lotss-query`, sets `DDF_LOCAL_DEV=1`,
`DDF_PIPELINE_CATALOGS` and single-threaded BLAS/OpenMP. It chooses `DATA_DIR`
(`DDF_SIM_DIR` or `${SCRATCH:-${SCRATCHDIR:-}}/ddf-sim-dataset/Sim`) and `CFG`
(`DDF_PIPELINE_CFG`, default `examples/Simul-Hackaton.cfg`), runs
`srun pipeline.py "$CFG"` there, and on `DDF_SMOKE_CHECK=1` runs
`smoke_check.py` with `DDF_SMOKE_REFERENCE` (default
`tests/data/smoke_reference_june26.json`; the big launcher defaults to
`smoke_reference_lotss.json`).

## Steps

1. Prepare the directory and parset. 2. Submit. 3. Watch. 4. Resubmit.

## 1. Prepare

Install the simulated or LoTSS big dataset ([Data](../data.md)). Set
`[data] mslist`, `full_mslist`, `colname`, and `[machine]` `NCPU_DDF =
NCPU_killms` equal to threads per rank for reproducible resources.

For multiple ranks per node, override the launcher; startup rejects fewer MS
entries than ranks:

```bash
# Adastra: 6 nodes, 2 ranks/node, 96 threads/rank (needs 24 MS)
sbatch --account=<project> --nodes=6 --ntasks-per-node=2 --cpus-per-task=96 \
    slurm/adastra.slurm
```

Validated layouts are in [Adastra](../machines/adastra.md) and
[Jean Zay](../machines/jean-zay.md).

## 2. Submit

```bash
sbatch --account=<project> slurm/adastra.slurm
DDF_SIM_DIR=<run-dir> DDF_PIPELINE_CFG=<cfg> sbatch --account=<project> slurm/jean-zay-big.slurm
```

The Jean Zay big launcher header tabulates allocation times for the LoTSS
campaign (1–24 nodes; default 12 nodes, 13 h). Submit through
`scripts/sbatch_log` to rebuild the staged Python stack when code changes and
follow the log:

```bash
DDF_REPO=<repo> scripts/sbatch_log <repo>/slurm/adastra-stream.slurm --account=<project> --nodes=10
```

## 3. Watch

Console: `DDF_MPI_<job>.out`. Follow newest log with `ls -t logs | head -n 3`.
Failed pipeline exits non-zero and skips smoke check. With
`DDF_SMOKE_CHECK=1`, `smoke_check.py` checks final artefacts, log
`Traceback`s, and image statistics against the reference JSON.

## 4. Resubmit after a stop

`[control] restart=True` skips finished steps on the same command in the same
directory. That is enough after a clean `SIGUSR1` stop; after a kill repair
first ([Restart a run](restart.md)). To continue automatically after a clean
stop, append:

```bash
if grep -q "terminating gracefully" "DDF_MPI_${SLURM_JOB_ID}.out"; then sbatch "$0"; fi
```

Only `terminating gracefully` triggers it, so real errors do not loop.

## Streaming launcher

`slurm/adastra-stream.slurm` runs `pipeline_noWriteCol.py`, two ranks/node,
strips `/pe/cce/` from `LD_LIBRARY_PATH`, stages the Python stack with
`scripts/ddf-pystage`, sets `OMP_NUM_THREADS=1` and CXI fork-safety variables,
and uses `srun --kill-on-bad-exit=1 --label` ([ddf-stream](../ddf-stream.md)).

## Other schedulers

Same structure: a rank per node (or several per node), the environment of
`slurm/env.sh`, and `pipeline.py` in the background with `SIGUSR1` forwarded
by a `trap`. For PBS/Torque, `getcpus()` reads `PBS_NODEFILE` line count.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `cannot find slurm/env.sh under ...` | submitted outside repo root | submit from root |
| `NCPU_DDF` smaller than expected | binding/affinity | set `--cpus-per-task` and parset |
| Worker `killed by signal SIGBUS` | `/dev/shm` full or quota | [Hardware and memory](hardware-and-memory.md) |
| Killed at memory limit | node or `--mem` too small | more memory or smaller image |
| `Configuration error: ... MS for ... MPI ranks` | ranks > MS entries | fewer ranks or more MSs |
| Stop request has no effect for hours | current step is long | wait or inspect `logs/` |

See [Stop with a signal](stop-with-a-signal.md), [Restart a run](restart.md),
[Run in MPI mode](mpi-mode.md).
