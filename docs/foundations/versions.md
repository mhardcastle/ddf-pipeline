# Versions

*Reference · [Foundations](README.md) · [ddf-pipeline](../README.md)*

This page states which code this documentation describes, which Python and
NumPy combinations its `pyproject.toml` files allow, and what has been run.
The version labels in the trees do not identify the branch code: pin the
commits below for a reproducible run.

## The three source trees

| Tool | Version label | Branch | Validated commit | Role |
|---|---|---|---|---|
| ddf-pipeline | 0.1.0 | `HackathonRennes_June26_Adastra_CI` | `28400a9` | pipeline, CI and documentation |
| DDFacet | 1.0.0.0 | `HackathonRennes_June26_Adastra` | `9342496d` | imaging and deconvolution |
| killMS | 3.3.0 | `HackathonRennes_June26_Adastra` | `eb27de4` | direction-dependent calibration |

Later commits on `HackathonRennes_June26_Adastra_CI` after `28400a9` are
documentation and performance tooling only; the pipeline code is the same.
The repository root `VERSIONS.md` records the full validation history.

The DDFacet and killMS trees belong together and with this ddf-pipeline. The
installers `install/install_uv_adastra.sh` and `install/install_uv_jean_zay.sh`
clone DDFacet and killMS as siblings of the repository on branch
`HackathonRennes_June26_Adastra`. The branch head is followed by default;
`DDFACET_REF` and `KILLMS_REF` check out a specific commit when a run has to be
reproduced. ddf-pipeline's `pyproject.toml` names the sibling paths `../DDFacet`
and `../killMS` for `uv`. The installers create a Python 3.12 virtual
environment (`.venv`) with `uv`, install the `mpi-support` extra, rebuild
`mpi4py` from source against the machine's MPI, and install the LOFARBeam
wheel.

## Requirements in the current pyproject files

| Component | DDFacet | killMS | ddf-pipeline |
|---|---|---|---|
| Python | >=3.11, <3.13 | >=3.11, <3.13 | >=3.11 |
| NumPy | >=1.15.1, <=2.3.2 | >=1.15.1, <=2.3.2 | unpinned |
| python-casacore | <=3.7.1 | through DDFacet | ==3.7.1 |
| SciPy | >=1.15.0, <=1.17.0 | through DDFacet | ==1.15.3 |
| Astropy | >=3.0, <=7.2.0 | through DDFacet | ==6.1.7 |
| Dask | <2024.11.0 | through DDFacet | through DDFacet |
| EveryBeam | not declared | not declared | ==0.5.8 |
| LOFARBeam | not declared | not declared | wheel installed by the scripts |

Taken together, the Python requirements leave Python 3.11 or 3.12. DDFacet
also declares Cython, sharedarray, Polygon3, pyFFTW, deap, python-casacore,
pyephem, numexpr, matplotlib, scipy, psutil, py-cpuinfo, tables, prettytable,
pybind11, configparser, pandas, ruamel.yaml, pylru, six, dask, codex-africanus,
regions, pywavelets, tqdm, pyproj and zarr; see `DDFacet/pyproject.toml`.
killMS depends on `DDFacet[kms-support]` (which adds PyBDSF) and `toml`.
ddf-pipeline depends on `DDFacet[fits-beam-support]` (which adds
MeqTrees/Cattery), `killms`, and pinned versions of Astropy, SciPy,
python-casacore, EveryBeam, psutil and others; `uv.lock` records exact
versions. DDFacet's optional extras are `dft-support` (Montblanc),
`moresane-support`, `fits-beam-support`, `kms-support`, `mpi-support` and
`alternate-data-backends`. The GPL v2 licence of DDFacet and killMS and the
GPL licence of ddf-pipeline are in the respective repositories.

## What was run

The validated set (`28400a9`, `9342496d`, `eb27de4`) was run on the simulated
12-MS dataset on both clusters. The Adastra campaign began with `e2c37cc` (an
ancestor of `28400a9` with the same pipeline code) and the same DDFacet and
killMS commits:

- **Adastra (GENOA)**: 1 node × 1 rank (job `6299249`, `00:35:21`, MaxRSS/rank
  3.0 GB), and multi-rank smoke runs with 1 node × 2 ranks, 3 nodes × 2,
  3 nodes × 3 and 6 nodes × 2, all `COMPLETED 0:0` and smoke `PASS`. A
  realistic LoTSS "big" run on 6 nodes × 2 ranks (24 MS) completed in
  `05:12:43` and passed the LoTSS smoke reference.
- **Jean Zay (cpu_p1)**: 1 node × 1 rank (`00:27:09`, 31.4 GiB/rank), 1 node ×
  2 ranks (`00:15:56`), 3 nodes × 2 ranks (`00:09:48`) and two 12-node runs
  with one rank per node (`00:07:38` and `00:08:03`), all `COMPLETED 0:0` and
  smoke `PASS` against `tests/data/smoke_reference_june26.json`.

Earlier runs of the same lineage at 3, 6 and 12 nodes, one rank per node, are
tabulated in [Run reports](../runs.md). A smoke reference is valid for one
dataset and one configuration, not for one machine: the June26 reference
covers these 12-MS runs, and `DDF_SMOKE_REFERENCE` overrides it. The three
Adastra and Jean Zay runs agree with the reference within tolerance; the
pipeline is statistically reproducible, not pixel- or solution-reproducible.

No GPU was used. The validated clusters are x86-64; see
[Computing for astronomers](computing-for-astronomers.md) for the arm64 compile
note (killMS's C code uses an x86-only header).

## Checks

- `pytest -q` runs the unit suite; it needs NumPy, psutil and pytest only and
  does not import DDFacet or killMS.
- `python -m compileall -q utils scripts` is what CI runs as well.
- `scripts/smoke_check.py <run-dir> --reference <file>` checks the final
  artefacts, scans the logs for a `Traceback`, and compares the restored
  image's statistics with a reference. See [Testing](../testing.md) and
  [Quality control](../quality-control.md).

## See also

- [How the tools fit together](how-the-tools-fit-together.md) describes the
  data flow of this version.
- [Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md)
  give modules, installers and launchers.
- [Run reports](../runs.md) list the recorded measurements.
