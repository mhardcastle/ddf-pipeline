# ddf-pipeline

ddf-pipeline carries out several iterations of direction-dependent
self-calibration on LOFAR imaging data using DDFacet and killMS. It is the
pipeline used by the LOFAR Two-metre Sky Survey (LoTSS) to reduce continuum,
Stokes I data to a science-ready state without human intervention.

Written by Martin Hardcastle, Tim Shimwell, Cyril Tasse and Wendy Williams.
Described by Shimwell et al. (2019, A&A 622, A1) and Tasse et al. (2021,
A&A 648, A1). Scientific users are requested to cite those papers and link to
<https://github.com/mhardcastle/ddf-pipeline>. Licensed under the GNU GPL v2+.

## Quick start on this branch

This branch is `HackathonRennes_June26_Adastra_CI`, ddf-pipeline 0.1.0: the
June26 Adastra lineage plus CI/CD, multi-node MPI validation and the
column-free streaming driver (`scripts/pipeline_noWriteCol.py`). Validated
DDFacet/killMS commits are in [VERSIONS.md](VERSIONS.md).

```bash
./install/install_uv_adastra.sh                 # Adastra GENOA, Python 3.12 venv
source init_dev_venv.sh                         # activate venv, set PATH/PYTHONPATH
python -m pytest -q                             # 55 unit tests, no DDFacet required
sbatch --account=<project> slurm/adastra.slurm  # simulated dataset, 40 min
```

On Jean Zay use `install/install_uv_jean_zay.sh` and `slurm/jean-zay.slurm`;
for a real LoTSS field use `install/install_data_big.sh`,
`examples/lotss_mpi-no_low.cfg` and `slurm/jean-zay-big.slurm`. A generic
installer is `install/install_uv.sh`.

## Documentation

Start at [docs/README.md](docs/README.md). Branch-specific documents:

- Machine notes: [Adastra](docs/machines/adastra.md), [Jean Zay](docs/machines/jean-zay.md)
- [Run reports — LoTSS big](docs/runs.md), [Quality control](docs/quality-control.md),
  [ddf-stream](docs/ddf-stream.md), [Datasets](docs/data.md)
- Sibling documentation:
  - DDFacet: <https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/README.md>
  - killMS: <https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/README.md>

## Support

Issues on <https://github.com/mhardcastle/ddf-pipeline>, best-effort, not
through e-mail.
