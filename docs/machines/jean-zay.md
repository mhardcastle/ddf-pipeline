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
gcc/11.4.1
openmpi/4.1.6
cmake/3.21.3
gsl/2.7.1
```

## Install

The Jean Zay install scripts live in the shared checkout
`/lustre/fswork/projects/rech/doz/commun/astra/continuum/ddf-pipeline/install/`.
`install_uv_jean_zay.sh` creates a Python 3.12 virtual environment with
`uv venv -p 3.12`, clones the June26 DDFacet and killMS branches and installs
the `mpi-support` extra plus the cp312 LOFARBeam wheel. It does not enforce
commit pins: export `DDFACET_REF` / `KILLMS_REF` to pin a run. The version set
this branch was last validated with is recorded in `VERSIONS.md`.

## Run

```bash
sbatch --account=<project> slurm/jean-zay.slurm        # simulated dataset
sbatch --account=<project> slurm/jean-zay-big.slurm    # LoTSS "big"
```

`slurm/jean-zay-big.slurm` carries no project account; submit it with
`--account=<project>`. `slurm/jean-zay.slurm` still carries
`--account=doz@cpu`, overridable with `--account=<project>` under another
project.

The LoTSS "big" allocation times are tabulated in the header of
`slurm/jean-zay-big.slurm`: reference elapsed times come from Certenais et
al. 2026 (1, 6, 12, 24 nodes), rounded up to the next hour with a 2 h margin;
untabulated sizes use the next slower tabulated size (1–4 nodes 71 h, 6–8
nodes 17 h, 12–16 nodes 13 h, 24 nodes 11 h). The default is 12 nodes and
`13:00:00`; override `--nodes` and `--time` at every submission.

## Data

```bash
./install/install_data_jean_zay.sh   # simulated dataset + catalogs + cfg
./install/install_data_big.sh        # LoTSS L234026 lists, cfg, catalogs, MS
```

Both verify every download against a pinned SHA256 before extracting it.

## Validation

Three pairs, 3, 6 and 12 nodes, on the simulated dataset (12 MS in both lists,
`NCPU_DDF = NCPU_killms = 40`), one MPI rank per node:

| | 3 nodes | 6 nodes | 12 nodes |
| --- | --- | --- | --- |
| mean spread | 0.12 % | 5.76 % | 3.63 % |
| std | 0.37 % | 1.0 % | 1.2 % |
| p1 | 0.06 % | 0.6 % | 1.2 % |
| p99 | 0.24 % | 0.8 % | 1.5 % |
| max | 0.29 % | 1.0 % | 2.6 % |
| facet positions | 9.3e-06 rad | 7.1e-06 rad | 6.3e-02 rad |

Pixel difference `rms_ratio` 0.24–0.35. The facet partition is identical at 3 and 6 nodes
but **differs at 12** (3.6°), as on Adastra: determinism holds while the job is small
enough for the clustering input to be stable, and breaks when each rank carries one MS.
The gains are comparable at 3 and 6 nodes (p50 ~3 %, max ~9 %, one antenna at 80 % of the
slot gain scale) and incomparable at 12.

The `mean` spread is the deconvolution depth, not the mask: at 6 nodes the masks were
identical (49,134 against 49,125 pixels, 5.17 %) and the model peaks agreed to 0.3 %, but
the model differed by 10 % RMS, so the clean splits the flux differently and `mean` — a
flux scale — moves while the other four statistics hold. The second run of each size used
nodes warmed by the first, which explains 10:52 against 28:32 and 10:32 against 27:19.

The smoke statistics are checked against `tests/data/smoke_reference_june26.json`, shared
with Adastra, with `mean` at 10 %: the 3-node runs agree to 0.3–1.0 %, the 6-node runs to
2.5–3.1 %, the 12-node runs to 0.7–2.9 %.

## Tests

```bash
pytest -q
```

The unit tests are machine-independent. The smoke check (`DDF_SMOKE_CHECK=1`) uses the
June26 configuration reference, `tests/data/smoke_reference_june26.json`, shared with
Adastra: the 3-node run here agrees with it to 0.3–1.0 %. The historical astra reference
(`tests/data/smoke_reference.json`) is for the 6-MS configuration and does not apply.
