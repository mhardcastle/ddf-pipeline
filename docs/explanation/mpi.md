# MPI

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

MPI runs one program as several cooperating processes (*ranks*) on one or more
nodes. ddf-pipeline uses it to spread the Measurement Sets (MSs) over nodes
and/or ranks so each holds less and the run is faster. This branch validates
the mode on Adastra (1–12 nodes, 1–2 ranks per node, up to 24 MS) and Jean Zay
(1, 3, 12 nodes, 1–2 ranks per node); measured results are in the machine
notes. The design and its remaining fragility are below.

## How the mode switches on

`scripts/pipeline.py` imports `mpi4py` and `DDFacet.Other.MPIManager`, which
provide `MPI_SIZE`, `RANK`, `LOCAL_RANK`, `NODE_ID`. `USE_MPI` is true when
`MPI_SIZE > 1`; no option controls it. Without MPI, `mpi4py` is still imported
but size is 1. The SLURM launchers run `srun pipeline.py`; on other systems
start `pipeline.py` directly under `mpirun` ([Run in MPI mode](../how-to/mpi-mode.md)).

## Every rank runs `main()`

Every rank starts `pipeline.py`; rank 0 parses options, broadcasts them, and
all ranks walk through the same `main()` in step at collective operations
(`MPI.COMM_WORLD.Barrier()`). Three kinds of step diverge:

- **One rank:** masks, catalogues, clustering, model filtering start with
  `_mpi_rank0_guard` (other ranks return). Rank 0 also creates `mpi_manager`.
- **Each rank:** `run(..., mpiManager=MPI_Manager)` turns into
  `callParallel`: each rank runs jobs carrying its own `host@local_rank` and
  all meet at a `Barrier`.
- **Shared steps:** imaging runs inside all ranks' processes; `DDF.py` is not
  started as a child.

## Startup checks

`utils/startup_checks.py` runs at the very start of `main()`, before any
collective or step:

- both lists exist and contain no blank entries;
- each list has at least as many MS entries as MPI ranks.

If not, rank 0 prints `Configuration error: ...` and the run exits with status
2 (`MPI.COMM_WORLD.Abort`). This prevents the deadlock where extra ranks have
no MS and wait forever in `mpi_manager.callParallel`'s barrier. An example
rejected configuration: 12 nodes × 2 ranks with 12 MS.

## How data is shared out

Each line of an MS list can have a prefix: `host:path` (= `host@0:path`) or
`host@N:path` (rank N on that host). `MSSet` in `utils/mpi_manager.py` builds
the per-host mapping. Without prefixes, MSs are dealt out to ranks in turn,
cycling when there are more MSs than ranks. `mpi_manager` writes local lists
`local_<host>@<rank>_mslist.txt` and `local_<host>@<rank>_full_mslist.txt`, and
each step passes its local list. `utils/pernode.py` builds per-node option
dicts (`per_node_config`, `node_mslist_dict`): `mslist` and `full_mslist` can
cover different node sets, and a node missing from the small-list mapping
falls back to the global list instead of raising `KeyError`.

Every small-list MS must also appear in the full list on the same node/rank,
or `mpi_manager` raises `MSs lists not consistent: ...`.

## How an image is made

Under MPI, each rank calls `DDFacet.DDF.driver(OP_IN=OP)` in its own process:

1. Rank 0 runs `DDF.py` with `DDF_SAVE_OPTIONS_AND_EXIT=1`; it parses the
   command, writes `last_DDFacet.finalised.obj`, exits.
2. `CleanSHM.py` runs locally (`local_rank=0`).
3. The options file goes to other nodes (if not a shared filesystem).
4. Every rank loads it and calls `DDFacet.DDF.driver(OP_IN=OP)`.

DDFacet sums the grids of each rank; rank 0 runs the minor cycle. Consequences:

- no `logs/DDF-<image>.log`; DDFacet's own `<image>.log` remains;
- each rank keeps its own cache, e.g. `mslist.txt.rank_0.ddfcache`; the skip
  test looks at rank 0's cache/rank-0 output;
- a DDFacet error is caught inside its driver and logged; the rank can
  continue while others wait.

## How a calibration is made

killMS has no MPI; `kMS.py` sets `DDF_FORCE_NOT_USE_MPI=1`. `killms_data_mpi`
hands a job to each rank via `callParallel`; each rank runs
`killms_data_serial` on its local MSs as ordinary child processes. Solutions
land in `SOLSDIR` and logs in `logs/` on the node that ran them. Rank 0
gathers solutions with `scpGatherSolutions`, merges and smooths them, then
scatters the results with `scpScatterSolutions`.

## How files move between nodes

`CheckDistributedFS` inspects `/proc/self/mounts` for the working directory. On
NFS, BeeGFS, Lustre, GPFS or Ceph all nodes see the files and copying is
skipped. On anything else `mpi_manager` copies with `scp` and links/removes
with `ssh`, through `os.system` with output to `/dev/null` and status not
checked. A failed copy therefore appears later as a missing file. It needs
same absolute paths on every node and passwordless SSH from the first node.

## Monitoring

`[control] monitor_dir` sets `DDF_MONITOR_DIR` (created if missing); the
monitors run on `local_rank=0` of each node and rank 0 kills old copies. CSVs
are named `DDF_monitor.<host>_<rank>_<node>.csv`, `DDF_io_monitor...` and
`DDF_register...`; set `monitor_dir=.` to keep them in the run directory so
concurrent runs on a node do not overwrite each other's files in `$HOME`.
Each rank keeps its own logs and cache on its node, and rank 0 gathers
solutions; the merged/smoothed files live on rank 0.

## What was measured

Validated in this branch (simulated dataset, 12 MS in both lists unless noted):

- **Adastra:** 1, 3, 6, 12 nodes × 1 rank × 192 threads (two runs each); and
  multi-rank 1 node × 2 ranks × 96, 3×2×96, 3×3×64, 6×2×96 all smoke `PASS`.
  A 12-node × 2-rank run on 12 MS deadlocked (24 ranks > 12 MS); the startup
  check now rejects it. Realistic LoTSS big (24 MS) 6 nodes × 2 ranks × 96
  completed in `05:12:43`, smoke `PASS`. See [Adastra](../machines/adastra.md)
  and [Run reports](../runs.md).
- **Jean Zay:** three pairs at 3, 6, 12 nodes × 1 rank × 40 threads; and
  2026-12-20 runs with the new heads: 1×1×40, 1×2×20, 3×2×20 and two
  12×1×40, all `COMPLETED 0:0`, smoke `PASS`. See
  [Jean Zay](../machines/jean-zay.md).

Reproducibility is statistical, not pixel-by-pixel: spreading data changes
clustering and deconvolution (genetic algorithm and floating-point rounding);
see [Quality control](../quality-control.md). `DDF_LOCAL_DEV=1` works and is
set by `slurm/env.sh`. `scripts/pipeline_mpi.sh` is an old draft that still
uses `python -m mpi4py.futures` (pipeline only on rank 0) and `ifconfig`; do
not use it. `examples/mpi.cfg` has an ignored `[mpi]` section and
`bootstrap=True`.

## Why a failure can still hang

Ranks stay in step only by reaching the same collective calls. If one raises
and leaves `main()`, the others wait at the next collective; there are no timeouts.

- **A Python failure on one rank** raises and exits that rank; others wait.
- **A failure inside DDFacet** is caught/logged; the rank continues to the
  next stage while rank 0 waits inside DDFacet. Seen: rank 1 lost a worker,
  logged `There was a problem`, went on, rank 0 waited until the time limit.
- **A `kMS.py` failure after workers start** never exits; its rank waits, the
  others wait for that rank.

Always run under a time limit and treat silence as trouble.

## SIGUSR1

The `SIGUSR1` stop works in serial runs but is unreliable in MPI after the
first in-process image: importing DDFacet in a rank installs its own signal
handler over the pipeline's. Plan for the time limit.

## Processor counts

`getcpus()` (used for the defaults of `NCPU_DDF` and `NCPU_killms`) returns
the process affinity count. `mpirun` from Open MPI binds a rank to one core by
default, giving 1; pass `--bind-to none`, or in SLURM set `--cpus-per-task`
per rank (Adastra 192 for one rank, 96 for two, 64 for three; Jean Zay 40 for
one, 20 for two). `NCPU_killms` below 4 makes DI solves fail (`--NChains` 0).

## Related

- [Run in MPI mode](../how-to/mpi-mode.md): steps
- [Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md)
- [How the pipeline drives DDFacet and killMS](driving-ddfacet-and-killms.md)
- [MPI in DDFacet](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/mpi.md)
- [Computing for astronomers](../foundations/README.md)
