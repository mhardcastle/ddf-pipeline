# ddf-pipeline

`ddf-pipeline` carries out several iterations of direction-dependent
self-calibration on LOFAR imaging data using [DDFacet](https://ddf.mathiscertenais.com/ddfacet)
and [killMS](https://ddf.mathiscertenais.com/killms). It is the pipeline used by
the LOFAR Two-metre Sky Survey (LoTSS) to reduce continuum, Stokes I data to a
science-ready state without human intervention.

This README describes branch `HackathonRennes_June26_Adastra_CI`, ddf-pipeline
0.1.0: the June26 Adastra lineage plus CI/CD, multi-node MPI validation and the
column-free streaming driver (`scripts/pipeline_noWriteCol.py`). Validated
DDFacet and killMS commits are recorded in [VERSIONS.md](VERSIONS.md).

## Documentation

Full documentation: <https://ddf.mathiscertenais.com/ddf-pipeline>

- **Install and run**: [installation
  guide](https://ddf.mathiscertenais.com/ddf-pipeline/how-to/install),
  [Adastra notes](https://ddf.mathiscertenais.com/ddf-pipeline/machines/adastra),
  [Jean Zay notes](https://ddf.mathiscertenais.com/ddf-pipeline/machines/jean-zay)
- **Reference**: [options, scripts and output
  products](https://ddf.mathiscertenais.com/ddf-pipeline/reference)
- **Development**: [source tour and contributing
  guide](https://ddf.mathiscertenais.com/ddf-pipeline/how-to/develop)
- **Quality and results**: [quality
  control](https://ddf.mathiscertenais.com/ddf-pipeline/quality-control),
  [LoTSS big run report](https://ddf.mathiscertenais.com/reports/lotss-big)
- **Sibling tools**: [DDFacet](https://ddf.mathiscertenais.com/ddfacet),
  [killMS](https://ddf.mathiscertenais.com/killms)
- **Background**: [foundations](https://ddf.mathiscertenais.com/foundations),
  [glossary](https://ddf.mathiscertenais.com/glossary)

## Requirements

- Python ≥ 3.11, Linux/POSIX shell, `git` and standard C/C++ build tools. The
  installers create a Python 3.12 virtual environment with `uv` (installed
  automatically if missing) and build the MPI extension for multi-node runs.
- Sibling source trees `DDFacet` and `killMS` on the matching June26 lineage
  branch. The installers clone them next to this repository; pin validated
  commits with `DDFACET_REF` and `KILLMS_REF` (see [VERSIONS.md](VERSIONS.md)).
- The generic installer is
  [`install/install_uv.sh`](install/install_uv.sh); machine-specific installers
  are listed under [Getting started](#getting-started).
- For a real LOFAR field: at least 192 GB of RAM, several TB of fast disk, about
  100 GB of swap and `/dev/shm` sized to memory; keep numerical libraries
  single-threaded (`OPENBLAS_NUM_THREADS=1`, `OPENBLAS_MAX_THREADS=1`). The
  [installation guide](https://ddf.mathiscertenais.com/ddf-pipeline/how-to/install)
  covers LOFARBeam, optional EveryBeam support, survey catalogues and helper
  packages.
- Unit tests need `numpy`, `psutil` and `pytest` only; running the pipeline
  requires DDFacet and killMS.

## Getting started

Clone this branch and choose an installer:

```bash
git clone --branch HackathonRennes_June26_Adastra_CI \
  https://github.com/mhardcastle/ddf-pipeline.git
cd ddf-pipeline
```

| Machine or environment | Installer |
| --- | --- |
| Adastra GENOA (Cray MPICH) | [`install/install_uv_adastra.sh`](install/install_uv_adastra.sh) |
| Jean Zay cpu_p1 (OpenMPI) | [`install/install_uv_jean_zay.sh`](install/install_uv_jean_zay.sh) |
| Other Linux machine | [`install/install_uv.sh`](install/install_uv.sh) |

For example, on Adastra:

```bash
./install/install_uv_adastra.sh
source init_dev_venv.sh
command -v DDF.py kMS.py pipeline.py
sbatch --account=<project> slurm/adastra.slurm
```

The Adastra smoke launcher runs a simulated dataset in about 40 minutes. On
Jean Zay use `slurm/jean-zay.slurm`; for a real LoTSS field use
`install/install_data_big.sh`, `examples/lotss_mpi-no_low.cfg` and
`slurm/jean-zay-big.slurm`. The [installation
guide](https://ddf.mathiscertenais.com/ddf-pipeline/how-to/install) and
[machine notes](https://ddf.mathiscertenais.com/ddf-pipeline/machines/adastra)
give the full setup, data installers and submission details.

## Tests

From the repository root, after `source init_dev_venv.sh`:

```bash
python -m pytest -q
python3 -m compileall -q utils scripts
bash -n install/*.sh slurm/*.sh slurm/*.slurm
```

The unit suite needs `numpy`, `psutil` and `pytest` only and does not import
DDFacet or killMS. End-to-end and multi-node runs are validated on Adastra and
Jean Zay; see [quality control](https://ddf.mathiscertenais.com/ddf-pipeline/quality-control)
and the [LoTSS big run report](https://ddf.mathiscertenais.com/reports/lotss-big).

## Citation, licence and support

Written by Martin Hardcastle, Tim Shimwell, Cyril Tasse and Wendy Williams.
Scientific users are requested to cite Shimwell et al. (2019, A&A 622, A1;
<https://doi.org/10.1051/0004-6361/201833559>) and Tasse et al. (2021, A&A 648,
A1; <https://doi.org/10.1051/0004-6361/202038804>), and to link to
<https://github.com/mhardcastle/ddf-pipeline>.

Licensed under the GNU GPL v2+ ([LICENSE.md](LICENSE.md)). Support is best-effort
through issues on <https://github.com/mhardcastle/ddf-pipeline>, not by email.
