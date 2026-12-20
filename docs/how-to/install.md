# Install ddf-pipeline

*[All guides](README.md) · [ddf-pipeline](../README.md)*

ddf-pipeline is a Python driver that runs DDFacet and killMS. Install the three
together from sibling source trees; then add what real LOFAR data needs.

## Choose a route

| Situation | Installer | Notes |
| --- | --- | --- |
| Adastra GENOA (Cray MPICH) | `./install/install_uv_adastra.sh` | loads the modules, clones siblings on `HackathonRennes_June26_Adastra`, builds the `mpi-support` venv |
| Jean Zay cpu_p1 (OpenMPI) | `./install/install_uv_jean_zay.sh` | same; `install/install_uv_jean_zay.sh` is also in the shared checkout `/lustre/fswork/projects/rech/doz/commun/astra/continuum/ddf-pipeline/install/` |
| Another Linux machine | `./install/install_uv.sh` | generic; set `DDF_BRANCH` or use the branch of this checkout |
| Legacy pip/venv | `install/install_bash.sh` | kept for reference only |

The installers clone **DDFacet** and **killMS** next to this repository, on
branch `HackathonRennes_June26_Adastra`, create a Python 3.12 virtual
environment in `.venv`, install the `mpi-support` extra, rebuild `mpi4py` from
source, and install the LOFARBeam wheel. They do **not** pin DDFacet/killMS
commits: a clone follows the branch head. To reproduce the validated commits
(`VERSIONS.md`), pass `DDFACET_REF=<sha>` and `KILLMS_REF=<sha>`:

```bash
DDFACET_REF=<sha> KILLMS_REF=<sha> ./install/install_uv_adastra.sh
```

On Adastra the C extensions must be built with GCC and GNU OpenMP
(`gcc-native/14`, loaded by the installer). Built with Cray CCE, they depend on
the CCE OpenMP runtime, which `slurm/adastra-stream.slurm` strips from
`LD_LIBRARY_PATH`. On another machine, uncomment `export CC=gcc` in
`install/install_uv.sh` before running it.

## Activate and check

```bash
source init_dev_venv.sh
command -v DDF.py kMS.py pipeline.py
python -m pytest -q
```

`init_dev_venv.sh` activates `.venv`, sets `PATH` and `PYTHONPATH` to the
sibling trees (`DDFacet`, `killMS`, `ddf-pipeline`, `lotss-query`), and sets
`OPENBLAS_NUM_THREADS=1`. The unit tests need numpy, psutil and pytest only
(55 tests; no DDFacet or killMS import).

`pipeline.py` with no argument prints every option with its default and exits
with status 1. `DDF_LOCAL_DEV=1` selects package-style imports (`utils.*`,
`scripts.*`) and works in this branch; the SLURM environment sets it.

`scripts/` must stay on `PATH` for programs the pipeline starts by name, such
as `offsets.py`. `init_dev_venv.sh` and `slurm/env.sh` do this.

## Data installers

```bash
./install/install_data_jean_zay.sh   # simulated dataset + CATALOGS + examples/Simul-Hackaton.cfg
./install/install_data_big.sh        # LoTSS L234026 "big": lists, examples/lotss_mpi.cfg, CATALOGS
```

Both verify every download against a pinned SHA256. [Datasets and data
access](../data.md) lists URLs, checksums and sizes.

## Optional parts: real LOFAR data

| Part | Needed for | How |
| --- | --- | --- |
| LOFARBeam | default `[image] BeamModel=LOFAR` | installed by the installers as the cp312 LOFARBeam wheel; otherwise `pip install` the `dguibert/LOFARBeam` wheel release `v0.1-10-gc49afaf` |
| EveryBeam | `BeamModel=Everybeam` | optional; `pyproject.toml` declares `everybeam==0.5.8` |
| Survey catalogues | `$$` in `[masking] tgss` or `[bootstrap] catalogues` | put files in a directory and set `DDF_PIPELINE_CATALOGS` |
| Helper packages | mosaics, catalogue downloads, extraction | `reproject==0.14.1` (0.21.0 breaks `mosaic.py`), `radio-beam`, `photutils`, `astroquery`, `astropy-healpix`, `requests`, `lxml`, `losoto`, `aplpy`, `scikit-learn` |
| DP3, fpack, `ms2dynspec.py` | MS compression/archives, cubes, dynamic spectra | external ASTRON/CFITSIO/DynSpecMS programs |

## Machine settings for real fields

The manual's figures for one 8-h, 48-MHz LOFAR field: at least 192 GB of RAM
(256 GB and 32 cores give a 4–5 day reduction), several TB of fast disk, and
about 100 GB of swap. With administrator rights:

```text
mount -o remount -o size=256g /dev/shm
echo never > /sys/kernel/mm/transparent_hugepage/defrag
```

`/dev/shm` is shared memory for DDFacet and killMS; give it about the size of
memory. Without rights, ask your administrator or reduce `imsize`, `ndir` or
`nfacets_di`. Set single-threaded numerical libraries:

```bash
export OPENBLAS_NUM_THREADS=1 OPENBLAS_MAX_THREADS=1
```

See [Hardware and memory](hardware-and-memory.md) and the machine notes for
[Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md).

## Update and uninstall

ddf-pipeline needs no update step with `init_dev_venv.sh`: Python reads the
tree. Replace the DDFacet/killMS trees and rerun the installer or `uv sync`.
To uninstall, delete `.venv`; source trees and run directories stay.

## If something goes wrong

| Message | Cause | Fix |
| --- | --- | --- |
| `ModuleNotFoundError: No module named 'mpi_manager'` | installed without editable/dev mode | use the installer or `init_dev_venv.sh` |
| `ModuleNotFoundError: No module named 'lofar'` in a `DDF.py`/`kMS.py` log | LOFAR beam missing | install LOFARBeam, or set `BeamModel=None` |
| `ModuleNotFoundError: No module named 'requests'` with `offsets.method` | helper package missing | install `requests`, or keep `method=None` |
| `reproject`, `radio_beam`, `photutils` missing | helper package missing | install it (see table) |
| `ImportError: cannot import name '_reproject_full'` in `mosaic.py` | `reproject` 0.21.0 | install `reproject==0.14.1` |

See also [Troubleshooting](troubleshooting.md) and [Options](../reference/options.md).
