# Jean Zay (cpu_p1)

Jean Zay is the Intel machine where the astra lineage was validated. It still
hosts the simulated smoke runs and the LoTSS "big" runs; Adastra is used for the
MPI work on this branch.

## Node layout

| | |
| --- | --- |
| CPU | Intel, 2 x 20 cores = **40 cores** |
| Memory | **192 GB** per node |
| MPI | OpenMPI 4.1.6 |
| Scheduler | SLURM |

One MPI rank per node, 40 threads inside it. `scripts/perf_report.py` defaults to
40 CPUs per node, which is this machine; on Adastra pass `--cpus-per-node 192`.

## Modules

```
python/3.10.4
gcc/11.4.1
openmpi/4.1.6
cmake/3.21.3
gsl/2.7.1
```

## Install

`install/install_uv_jean_zay.sh` reproduces the validated Jean Zay set. It pins
Python 3.10 and the astra-lineage DDFacet and killMS commits, so it applies to a
ddf-pipeline checkout on `HackathonRennes_no_futures`, **not** to this branch
(which requires Python >= 3.11). It is kept here for reference.

## Run

```bash
sbatch slurm/jean-zay.slurm        # simulated dataset
sbatch slurm/jean-zay-big.slurm    # LoTSS "big"
```

Both launchers carry `--account=doz@cpu`. Override it if you run under another
project: `sbatch --account=<project> slurm/jean-zay.slurm`.

## Data

```bash
./install/install_data_jean_zay.sh   # simulated dataset + catalogs + cfg
./install/install_data_big.sh        # LoTSS L234026 lists, cfg, catalogs, MS
```

Both verify every download against a pinned SHA256 before extracting it.

## Validation

Two pairs, 3 and 6 nodes, on the simulated dataset (12 MS in both lists,
`NCPU_DDF = NCPU_killms = 40`), one MPI rank per node:

| | 3 nodes | 6 nodes |
| --- | --- | --- |
| mean spread | 0.12 % | 5.76 % |
| std | 0.37 % | 1.0 % |
| p1 | 0.06 % | 0.6 % |
| p99 | 0.24 % | 0.8 % |
| max | 0.29 % | 1.0 % |
| facet positions | 9.3e-06 rad | 7.1e-06 rad |

Pixel difference `rms_ratio` 0.24–0.34. The facet partition is **identical** at both
sizes, where the Adastra pairs moved by 3.6–7.2°: here the clustering converges to the
same facets, so the gains are comparable — p50 ~3 %, max ~9 %, one antenna at 80 % of the
slot gain scale in the worst slot.

The 6-node `mean` spread is the deconvolution depth, not the mask: the final masks are
identical (49,134 against 49,125 pixels, 5.17 %), the model peaks agree to 0.3 %, but the
model differs by 10 % RMS, so the clean splits the flux differently and `mean` — a flux
scale — moves while the other four statistics hold to 1 %. The two 6-node jobs used the
same nodes, which explains 10:52 against 28:32 through a warm Lustre cache.

The smoke statistics are checked against `tests/data/smoke_reference_june26.json`, shared
with Adastra: the 3-node runs agree to 0.3–1.0 %, the 6-node runs to 2.5–3.1 %.

## Tests

```bash
pytest -q
```

The unit tests are machine-independent. The smoke check (`DDF_SMOKE_CHECK=1`) uses the
June26 configuration reference, `tests/data/smoke_reference_june26.json`, shared with
Adastra: the 3-node run here agrees with it to 0.3–1.0 %. The historical astra reference
(`tests/data/smoke_reference.json`) is for the 6-MS configuration and does not apply.
