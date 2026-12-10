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

The pipeline runs **one MPI rank per node** and takes its thread count from the
process affinity, so a full node gives `NCPU_DDF = NCPU_killms = 192`. Extra
ranks on one node would replay the same work. This differs from Jean Zay, where
a node has 40 cores (see `jean-zay.md`).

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

## Tests

```bash
pytest -q
```

The unit tests need numpy, psutil and pytest only; they do not import DDFacet or
killMS.
