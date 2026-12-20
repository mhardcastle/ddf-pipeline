# Run in MPI mode

*[All guides](README.md) · [ddf-pipeline](../README.md)*

MPI runs one program as several cooperating processes (*ranks*) on one or
several nodes. ddf-pipeline uses it to spread the Measurement Sets of a field
over nodes and/or ranks. This branch is validated on Adastra (1–12 nodes,
1–2 ranks/node, LoTSS big 6 nodes × 2 ranks) and Jean Zay (1, 3 and 12 nodes,
1–2 ranks/node); see the machine notes for the measured layouts.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Open MPI (Jean Zay) or Cray MPICH (Adastra), and `mpi4py` built against it | Yes | Installers ([Install ddf-pipeline](install.md)) |
| DDFacet with `mpi-support` | Yes | installers |
| The same working directory path on every node (or copies via `distribute_ms.py`) | Yes | You |
| Shared filesystem, or passwordless SSH between nodes | Yes | Your centre |
| Enough memory and `/dev/shm` per node | Yes | [Hardware and memory](hardware-and-memory.md) |

## How it works

`pipeline.py` checks `mpi4py` and enters MPI mode when there is more than one
rank. Every rank runs `main()`; collective operations keep them in step.

- **Data:** each MS belongs to the node and rank named in its list entry
  (`host:path` or `host@N:path`).
- **Imaging:** every rank calls DDFacet inside its own process; DDFacet
  coordinates the ranks. There is no `logs/DDF-<image>.log`; each image has
  DDFacet's own log and each rank its cache (`.rank_<N>.ddfcache`).
- **Calibration:** each rank runs `kMS.py` on its own MSs (Clipping is inside killMS).
- **Merging, smoothing, masks, catalogues, clustering:** rank 0 alone.
- **Files:** rank 0 copies lists, masks, models and solutions with `scp` on
  non-shared filesystems (NFS, Lustre, BeeGFS, GPFS, Ceph need no copy).

## Startup checks

Before any stage, `utils/startup_checks.py` validates both lists:

- the files exist and contain no blank entries;
- each list has at least as many MS entries as there are MPI ranks, because
  idle ranks would deadlock in the imaging/calibration collectives.

An error prints `Configuration error: ...` on rank 0 and the pipeline exits
with status 2 (MPI abort). This is the check that rejects, for example,
12 nodes × 2 ranks on 12 MSs.

## Steps

1. Put the MSs on the nodes, or rely on a shared filesystem.
2. Write the lists with host names if needed.
3. Set the options the layout needs.
4. Start one or more ranks per node.

## 1. Put the MSs on the nodes

On a shared filesystem (Lustre on Jean Zay, Lustre/other on Adastra) every node
sees the same files; use the working directory directly. Otherwise
`scripts/distribute_ms.py` copies each MS with `rsync` and writes
`dist_mslist.txt` and `dist_big-mslist.txt`:

```text
python <ddf-pipeline>/scripts/distribute_ms.py hosts.txt /local/scratch/P123+45
```

## 2. Lists with host names

Run in the directory after `make_mslists.py`. An entry is `host:path` or
`host@N:path` (the N-th rank on that host):

```text
node01:/local/scratch/P123+45/L123456_SB000_uv.ms
node01@1:/local/scratch/P123+45/L123456_SB001_uv.ms
node02:/local/scratch/P123+45/L123456_SB002_uv.ms
```

Every host/rank gets at least one MS; every small-list entry must appear in
the full list on the same rank (`MSs lists not consistent`). Without a prefix,
MSs are dealt to ranks in order, one each. Each rank's local lists are written
as `local_<host>@<rank>_mslist.txt` / `..._fullmslist.txt`.

## 3. Options for the layout

```ini
[control]
clearcache=False

[machine]
NCPU_DDF=96
NCPU_killms=96
```

- `NCPU_DDF` and `NCPU_killms` must equal the threads available per rank
  (`cpus-per-task` per node with `--ntasks-per-node`). `NCPU_killms` must be
  at least 4. On Adastra, a full GENOA node is 192 threads for one rank, 96
  for two, 64 for three. On Jean Zay, 40 for one rank, 20 for two.
- `[control] clearcache=False` avoids unnecessary cache clearing; the startup
  still clears the caches of both lists.
- `examples/mpi.cfg` exists but sets an ignored `[mpi]` section and
  `bootstrap=True`; start from a current parset (`examples/Simul-Hackaton.cfg`,
  `examples/lotss_mpi-no_low.cfg`).
- `DDF_LOCAL_DEV=1` now works and is set by `slurm/env.sh`; it selects the
  package imports.

## 4. Start ranks

On Adastra and Jean Zay, use the SLURM launchers with `srun`; override
`--nodes`, `--ntasks-per-node` and `--cpus-per-task`:

```bash
sbatch --account=<project> --nodes=6 --ntasks-per-node=2 --cpus-per-task=96 slurm/adastra.slurm
```

Without SLURM, call `pipeline.py` directly under `mpirun`; every rank must run
`pipeline.py` (never `python -m mpi4py.futures`):

```text
mpirun -np 2 --bind-to none -host node01:1,node02:1 \
    -x OPENBLAS_NUM_THREADS=1 -x PATH -x VIRTUAL_ENV -x LD_LIBRARY_PATH -x PYTHONPATH \
    -x DDF_PIPELINE_CATALOGS -wdir $PWD \
    pipeline.py my-field.cfg
```

`--bind-to none` lets each rank use all node cores; otherwise the process
affinity reports one core and the default `NCPU_killms` is 1. `scripts/pipeline_mpi.sh`
is still the old broken draft (`python -m mpi4py.futures`, `ifconfig`, passes
`@N` to `mpirun`); do not use it.

## Differences from a single-node run

- **Failures can hang the job.** A rank that raises leaves others waiting at
  the next collective. A DDFacet error inside a rank is caught and logged;
  that rank continues while others wait. Run under a time limit and treat
  silence as trouble.
- **SIGUSR1 is not a reliable stop** in MPI mode after the first in-process
  image, because importing DDFacet replaces the pipeline's handler. Plan for
  the time limit.
- **Logs and files** stay on the node that ran the step; merged/smoothed
  solutions are gathered to rank 0.
- **Restart** checks images on rank 0's files and solutions on each node's.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `Configuration error: ... MS for ... MPI ranks` | fewer MS entries than ranks | reduce `--nodes`/`--ntasks-per-node` or add MSs |
| `has blank MS entries at line(s) ...` | blank line/entry in a list | remove it |
| `MSs lists not consistent` | small-list MS missing from full list or on another rank | correct lists |
| `You have at least one MPI Process with no MS files` | a rank has no MS | give every rank ≥1 MS |
| `Bus error`, `mpirun` status 135 | `/dev/shm` full per rank | enlarge `/dev/shm` or fewer ranks |
| Job stops making progress, no error | one rank failed; others wait | search console traceback, cancel job |

See [MPI explanation](../explanation/mpi.md), [Batch scheduler](batch-scheduler.md)
and the machine notes.
