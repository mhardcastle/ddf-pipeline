# Adastra (GENOA)

Adastra is the Cray machine used for the MPI work on this branch. The launchers
and the installer here target the GENOA scalar partition.

## Node layout

| | |
| --- | --- |
| CPU | 2 x AMD EPYC 9654 (Zen 4), 96 cores each = **192 cores** |
| Memory | **768 GB** per node |
| MPI | Cray MPICH 9.0.1 (`cray-mpich`), PMI over OFI |
| Scheduler | SLURM |

The pipeline runs one MPI rank per task and takes its thread count from the
process affinity: on a full GENOA node that is 192 threads for one rank, 96 for
two ranks per node or 64 for three ranks per node (`NCPU_DDF = NCPU_killms` must
match the per-rank thread count). The number of MPI ranks must not exceed the
number of MS in both `mslist` and `full_mslist`: an idle rank without an MS
deadlocks in the collective imaging/calibration barriers. The pipeline checks
this at startup and aborts with a configuration error. This differs from Jean
Zay, where a node has 40 cores (see `jean-zay.md`).

The `mpi4py` wheel is built against an ABI-compatible MPICH; `slurm/adastra.slurm`
adds `$CRAY_MPICH_DIR/lib-abi-mpich` to `LD_LIBRARY_PATH` so the loader finds it.

## Modules

```
craype/2.7.35
craype-network-ofi
craype-x86-genoa
gcc-native/14
cray-mpich/9.0.1
gsl/2.7.1
```

`install/install_uv_adastra.sh` loads them, so a plain shell does not need to.

## Install

```bash
./install/install_uv_adastra.sh
```

The script clones DDFacet and killMS next to the repository, on the same branch
as the checkout, creates a Python 3.12 virtual environment, installs the
`mpi-support` extra, rebuilds `mpi4py` from source against Cray MPICH and
installs the LOFAR beam wheel.

The C extensions **must be built with GCC and GNU OpenMP**. The installer loads
`gcc-native/14`, which makes the compiler wrapper GCC; on another Adastra setup
(the generic `install/install_uv.sh`) uncomment `export CC=gcc` before running.
Built with Cray CCE, the extensions depend on CCE's OpenMP runtime, which the
streaming job strips from `LD_LIBRARY_PATH` — and they may then fail to load.
`source init_dev_venv.sh` activates the venv and sets `PATH`/`PYTHONPATH`; the
job scripts and `ddf-pystage` rely on it.

DDFacet and killMS are **not pinned** by default: the clones follow the branch
head. The commits this branch was last validated with are written at the top of
the script. To reproduce a run exactly:

```bash
DDFACET_REF=<sha> KILLMS_REF=<sha> ./install/install_uv_adastra.sh
```

## Run

```bash
sbatch --account=<project> slurm/adastra.slurm
```

No project account is shipped in the launcher. By default it requests a full
exclusive GENOA node (192 cores, 40 min). A cheaper shared run drops
`--exclusive` and asks for 48 cores; the job then lands in the shared partition.

### Streaming jobs (`pipeline_noWriteCol.py`)

The column-free pipeline uses a different layout and a stricter environment; see
`docs/ddf-stream.md` and `slurm/adastra-stream.slurm`:

- **two MPI ranks per node, 96 cores each** (192 cores per node), against one rank of 192
  for `pipeline.py`;
- **no Cray CCE OpenMP runtime in the Python processes**: `/pe/cce/` is stripped from
  `LD_LIBRARY_PATH` and the job fails if it is still there. Mixed CCE/GNU OpenMP makes
  workers abort at `fork()` once every one or two runs;
- **`ddf-pystage`**: the Python stack is extracted to node-local tmpfs, because a single
  import stuck on a Lustre OST can freeze a rank for an hour while the others wait in
  `MPI_Barrier`. Submit through `scripts/sbatch_log`, which rebuilds the staged tar when
  the code changes;
- `OMP_NUM_THREADS=1` (and BLAS), `MALLOC_ARENA_MAX=4`, `MPICH_SMP_SINGLE_COPY_MODE=NONE`,
  `CXI_FORK_SAFE=1`, `srun --label --kill-on-bad-exit=1`.

`sbatch --account=<project>` from the run directory:

```bash
DDF_REPO=<repo> scripts/sbatch_log <repo>/slurm/adastra-stream.slurm --account=<project> --nodes=10
```

## Data

There is no Adastra-specific dataset installer yet: the simulated dataset and
the LoTSS "big" dataset are fetched by the Jean Zay scripts, which only need
`$SCRATCH` and `wget`, both available on Adastra.

## Measurements

`scripts/perf_report.py` defaults to 40 CPUs per node, the Jean Zay value. On
Adastra pass the real figure:

```bash
scripts/perf_report.py -j <jobid> --cpus-per-node 192
```

## Monitoring

The pipeline starts `MemMonitor.py` and `IOMonitor.py` itself; no extra job step. Where
the CSVs go is decided by `[control] monitor_dir`:

- unset (the old default) → `$HOME`, and two runs that reuse a node **overwrite each
  other's** `DDF_monitor.<host>_<rank>_<node>.csv` — the profile of the first run is lost;
- `monitor_dir = .` → the run directory, one set per run.

The data installers now add `monitor_dir = .` to the configurations they install. For an
existing run directory, add the line by hand before submitting:

```bash
sed -i '/^\[control\]/a monitor_dir = .' <run-dir>/run.cfg
```

Plot one run:

```bash
cd <run-dir>
DOSHOW=0 DDF_MONITOR_DIR=$PWD MemMonitor.py --Mode PlotOnce:3 --SaveDir=$PWD/plots
```

`--SaveDir` is what writes `Monitor00000.png` (and it deletes the directory first: use a
fresh name). `:3` is the many-node layout: rank-0 CPU against the median and 10–90 %
range of the others, CPU and memory per node, aggregate disk I/O, with DDFacet steps in
red and killMS solves in blue.

## Validation

Two runs at each size on the simulated dataset (12 MS in both lists,
`NCPU_DDF = NCPU_killms = 192`), one MPI rank per node. All `COMPLETED 0:0`, no
`Traceback`, final image present.

| nodes | elapsed | MaxRSS/rank | smoke |
| --- | --- | --- | --- |
| 1 | 00:35:21 | 3.0 GB | PASS |
| 3 | 00:33:12 | 4.7 GB | PASS |
| 6 | 00:24:00 and 00:29:08 | 3.9 and 3.7 GB | PASS |
| 12 | 00:25:07 | 3.6 GB | PASS |

The 1-node run (job `6299249`, 2026-12-18) is the first on the new heads (`e2c37cc`,
DDFacet `9342496d`, killMS `eb27de4`); the 3/6/12-node rows used the previous heads
(`8413e4d5`, `7fc09327`). At 1 node the smoke check agrees with
`tests/data/smoke_reference_june26.json` to 0.40–3.17 % (mean 3.17 %, std 0.40 %, p1
0.70 %, p99 1.08 %, max 1.63 %).

Multi-rank layouts were validated on the same simulated dataset (12 MS) with the
new heads; all `COMPLETED 0:0` and smoke `PASS` (12 MS in both lists):

| layout | job | elapsed | smoke |
| --- | --- | --- | --- |
| 1 node × 2 ranks × 96 threads | 6323862 | 00:15:27 | PASS |
| 3 nodes × 2 ranks × 96 threads | 6323897 | 00:08:40 | PASS |
| 3 nodes × 3 ranks × 64 threads | 6323899 | 00:07:44 | PASS |
| 6 nodes × 2 ranks × 96 threads | 6323454 | 00:07:16 | PASS |
| 12 nodes × 2 ranks | 6323898 | deadlock (24 ranks > 12 MS) | cancelled |

The 12-node × 2-rank test with only 12 MS deadlocked in
`mpi_manager.callParallel` (`MPI.COMM_WORLD.Barrier`) because half the ranks had no
MS; that configuration is now rejected before the pipeline starts. The realistic
LoTSS big 6 nodes × 2 ranks run (job `6324418`, 24 MS, 96 threads/rank) completed
`05:12:43` with smoke `PASS` against `tests/data/smoke_reference_lotss.json`
(see `docs/runs.md`). The LoTSS big 12 nodes × 1 rank run (job `6334097`, 24 MS,
192 threads/rank) completed `05:00:49` and also passed the LoTSS smoke reference
(see `docs/runs.md`).

Run-to-run spread over the three pairs: mean 2.3 / 0.4 / 3.1 %, std 0.7 / 1.0 / 0.7 %,
max 1.6 / 1.9 / 2.0 % (3 / 6 / 12 nodes). Pixel difference stays at `rms_ratio`
0.24–0.37 and the facet partition moves by 3.6–7.2°: the pipeline is statistically
reproducible, not pixel- or solution-reproducible. The smoke statistics are checked
against `tests/data/smoke_reference_june26.json`.

## Tests

```bash
pytest -q
```

The unit tests need numpy, psutil and pytest only; they do not import DDFacet or
killMS.

The smoke check (`DDF_SMOKE_CHECK=1`) uses
`tests/data/smoke_reference_june26.json`, pinned from four Adastra runs of the simulated
dataset with this configuration (12 MS, 192 threads). A reference is valid for one dataset
and one configuration, not for one machine: the 3-node Jean Zay run (40 threads) agrees to
0.3–1.0 % and uses the same file. The historical astra reference
(`tests/data/smoke_reference.json`, 6 MS) differs by 8–17 % and does not apply. Override
with `DDF_SMOKE_REFERENCE=<file>` for another configuration.
