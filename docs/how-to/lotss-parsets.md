# Start from the LoTSS parsets

*[All guides](README.md) · [ddf-pipeline](../README.md)*

LoTSS reduces each field with one set of settings, kept in `examples/` as
`tier1*.cfg`. This guide reduces a survey-like field (48 MHz, several hours,
HBA) from one of them in this branch. Not run on a real observation: the
requirements come from the manual, the option states from the code, and the
combination was checked on small simulated data up to the first images.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Machine with ≥192 GB RAM, several TB fast disk ([Hardware and memory](hardware-and-memory.md)) | Yes | You |
| Large `/dev/shm` | Yes | Administrator |
| Working directory with MSs and two lists ([Prepare the data](prepare-data.md)) | Yes | You |
| ddf-pipeline, DDFacet, killMS ([Install ddf-pipeline](install.md)) | Yes | You |
| TGSS catalogue FITS | Optional, recommended | You ([Catalogues](catalogues.md)) |
| Batch scheduler | Optional ([Batch scheduler](batch-scheduler.md)) | Your centre |

## Steps

1. Choose a parset. 2. Turn off unsupported stages. 3. Catalogue or not.
4. Check options. 5. Run. 6. Follow the order. 7. Check the result.

## 1. Choose a parset

Most recent are September 2024:

| Parset | For | Difference from `tier1-sep2024.cfg` |
| --- | --- | --- |
| `tier1-sep2024.cfg` | ordinary declination | reference |
| `tier1-sep2024-NVSS.cfg` | same + NVSS | one more bootstrap catalogue |
| `tier1-sep2024-lowdec.cfg` | low declination | wide-field subtraction, final beam 9×8″ |
| `tier1-sep2024-MW.cfg` | bright extended emission | phase-only, DI per 20 min, low-res threshold 5 |
| `tier1-sep2024-MW-lowdec.cfg` | both | both |
| `tier1-minimal.cfg` | no internet | no optional product |
| `tier1-rerun.cfg` | from an existing sky model | see Variations |

Older parsets hold options this branch ignores silently, and `tier1-dec2017.cfg`
raises `ValueError: Not a boolean: 100` (`smoothing=100`). Use them as records.
Copy a starting parset with `cp <ddf-pipeline>/examples/tier1-sep2024.cfg .`.

## 2. Turn off stages this branch lacks

Most `tier1` parsets set bootstrap or other unsupported stages, which stop a
run after hours. Write a second parset; a later file overrides an earlier one.

| Option | Here | When |
| --- | --- | --- |
| `[image] do_wide=True` (`lowdec`) | `NotImplementedError: Subtraction not implemented in this version yet` | start |
| `[control] bootstrap=True` | `NotImplementedError: Bootstrap not implemented in MPI version` | after first DD calibration |
| `[control] spectral_restored=True`, `polcubes=True` | `NotImplementedError` | after final image |
| `[offsets] method` set | fails at shift step | after final image |
| `[control] redofrom` | `NotImplementedError` | start |
| `[control] msss_mode=True` | `TypeError` | first full-list image |
| `[control] stokesv`, `[spectra] do_dynspec`, `[compression] compress_ms` | unreachable (`main()` returns) | never |
| `[masking] rmsfacet=True` | may hang on low-resolution masks | low-resolution stage |

Save as `this-version.cfg`:

```ini
[image]
do_wide=False
[control]
bootstrap=False
polcubes=False
spectral_restored=False
stokesv=False
[masking]
rmsfacet=False
[bootstrap]
catalogues=None
[offsets]
method=None
[spectra]
do_dynspec=False
[compression]
compress_polcubes=False
delete_compressed=False
compress_ms=False
```

Without bootstrap the flux scale stays that of the input data; the manual
reports ≥10 % scatter even after bootstrap, so check it
([Check the quality](quality-checks.md)). Without `do_wide`, off-field
sources stay in the data. Check `colname`: most parsets say `CORRECTED_DATA`,
`tier1-minimal.cfg` says `DATA`. A zero-filled `CORRECTED_DATA` added by an
earlier run passes the check and stops later at `KeyError: 'Comp'`.

## 3. Catalogue, or not

With TGSS: `tgss=$$/TGSSADR1_7sigma_catalog.fits`, where `$$` is
`DDF_PIPELINE_CATALOGS`:

```text
export DDF_PIPELINE_CATALOGS=$HOME/CATALOGS
ls $DDF_PIPELINE_CATALOGS/TGSSADR1_7sigma_catalog.fits
```

Without it add `tgss=None` and `force_disable_extmask=True` under `[masking]`.
The TGSS mask helps convergence with bright off-centre sources; without it
early calibrations rest on the first image.

## 4. Check options

`python <ddf-pipeline>/utils/options.py tier1-sep2024.cfg this-version.cfg`
prints the effective options. Set `NCPU_DDF`/`NCPU_killms` to the job's
processors; a login node shows its own count.

## 5. Run

Run in the working directory under a session-surviving command or SLURM.
Keep the console in a file.

```text
export OPENBLAS_NUM_THREADS=1
export PYTHONUNBUFFERED=1
nohup pipeline.py tier1-sep2024.cfg this-version.cfg > pipeline.out 2>&1 &
```

On Adastra/Jean Zay use `slurm/*.slurm` with `DDF_PIPELINE_CFG` or a parset
argument ([Batch scheduler](batch-scheduler.md)). Monitors run when installed
and write CSV files to `monitor_dir` (`.` keeps one set per run directory).

## 6. Follow the order

Manual figure for a LoTSS field: 4–5 days on 32 cores and 256 GB. Watch these
files; solution sets live in `SOLSDIR/`.

| # | Runs | Data | Product |
| --- | --- | --- | --- |
| 1 | first dirty image | small | `image_dirin_SSD_init.dirty.fits` |
| 2 | deconvolution with masks | small | `image_dirin_SSD.app.restored.fits`, `image_dirin_SSD_m.app.restored.fits` |
| 3 | source finding, clustering (`ndir`) | | `image_dirin_SSD_m.npy.ClusterCat.npy` |
| 4 | faceted image | small | `image_dirin_SSD_m_c.app.restored.fits` |
| 5 | DI calibration, imaging | small | `DIS0`, `image_dirin_SSD_m_c_di_m.app.restored.fits` |
| 6 | DD calibration (phases), imaging | small | `DDS0`, `image_phase1.app.restored.fits` |
| 7 | DD calibration (amp+phase), imaging | small | `DDS1`, `image_ampphase1.app.restored.fits` |
| 8 | DI calibration, imaging | small | `DIS1`, `image_ampphase1_di.app.restored.fits` |
| 9 | DD calibration, all data | full | `DDS2_full` |
| 10 | prediction, DI calibration | full | `DIS2_full` |
| 11 | imaging all data | full | `image_full_ampphase_di.dirty.fits`, `image_full_ampphase_di_m.app.restored.fits` |
| 12 | DD calibration, fast then very slow | full | `DDS3_full`, `DDS3_full_slow` |
| 13 | low-resolution images (if `low_psf_arcsec`) | full | `image_full_low_m.app.restored.fits` |
| 14 | final image | full | `image_full_ampphase_di_m.NS.app.restored.fits` |

Ends with `Successfully ran ddf-pipeline`.

## 7. Check the result

Exit status 0 says programs ended, not that the image is good. Follow [Check
the quality](quality-checks.md). If the run stopped, [Restart a run](restart.md)
continues finished steps.

## Variations

**From an existing model.** `[inputmodel]` of `tier1-rerun.cfg` and
`tier1-nov2018-deepfields.cfg` skips early rounds; with `basedicomodel` set,
`clusterfile`, `basemaskname` and `baseimagename` are required or the run
stops with status 4. Not run.

**No DI calibrations.** `[control] skip_di=True` omits `DIS0`, `DIS1`,
`DIS2_full`; intermediate images lose `_di`, the final image keeps its name.

**Fewer sources.** `ndir=45` needs 45 first-catalogue sources; otherwise
`There are less sources than clustering directions`. Lower `ndir`.

**Current branch.** `examples/lotss_mpi-no_low.cfg` is the validated LoTSS big
configuration: `mslist=full_mslist=big-mslist.txt`, `bootstrap=False`,
`polcubes=False`, `spectral_restored=False`,
`monitor_dir=.`, `tgss` + `force_disable_extmask=True`. [Run
reports](../runs.md) gives measured time, memory and sizes.

## If something goes wrong

| Message | Cause | Fix |
| --- | --- | --- |
| `NotImplementedError` | stage in step 2 is on | fix `this-version.cfg`; restart |
| `Catalog ... does not exist` | named catalogue | provide or `None` |
| `You need to define ... DDF_PIPELINE_CATALOGS` | `$$` in parset | set it or `None` |
| `Provided external mask is empty!` | no catalogue/region | `force_disable_extmask=True` or `tgss` |
| `Configuration error: ... MS for ... MPI ranks` | ranks > MS count | fewer ranks or more MSs |

See [Example parsets](../reference/example-parsets.md) and [The LoTSS
context](../explanation/lotss-context.md).
