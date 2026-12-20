# Provide catalogues and databases, or turn them off

*[All guides](README.md) · [ddf-pipeline](../README.md)*

Several stages compare the data with other surveys through *catalogues*
(tables of known sources). The LoTSS survey also has a database. This guide
says what each stage needs and how to switch it off. You can run with no
catalogue when every catalogue option is set to `None` and
`force_disable_extmask=True`.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| A directory for catalogues | If any is used | You |
| Catalogue files | Per stage, see table | You ([step 2](#2-get-the-files)) |
| Network access on the run machine | Optional, for `offsets` and `redo_DI` | Your centre |

## What each stage needs

| Stage | Option | Needs | Without it |
| --- | --- | --- | --- |
| External mask | `[masking] tgss` | TGSS catalogue | `tgss=None` + `force_disable_extmask=True`; automatic masks only |
| Flux scale (bootstrap) | `[control] bootstrap`, `[bootstrap] catalogues` | VLSS, WENSS, NVSS (parset-dependent) | not available; keep `bootstrap=False` and check flux scale afterwards |
| Astrometric offsets | `[offsets] method` | Pan-STARRS, network | `method=None`; correct positions afterwards |
| Quality report | `quality_pipeline.py` | TGSS, FIRST, NVSS | run with an empty list |
| Redo DI calibration | `[control] redo_DI` | online sky model + DP3 | off by default |
| Dynamic spectra | `[spectra] do_dynspec` | target catalogue + DynSpecMS | never reached |
| LoTSS database | `DDF_PIPELINE_DATABASE` | survey credentials | off when unset |

## 1. Choose a catalogue directory

A parset names a catalogue by absolute path or with `$$`, which expands to
`DDF_PIPELINE_CATALOGS` in `tgss` and `catalogues`. If `$$` is used and the
variable is unset, the run stops at start with `You need to define the
environment variable DDF_PIPELINE_CATALOGS where your catalogs are located`.

```ini
[masking]
tgss=$$/TGSSADR1_7sigma_catalog.fits
```

```text
export DDF_PIPELINE_CATALOGS=$HOME/CATALOGS
```

## 2. Get the files

| Catalogue | What it is | Where |
| --- | --- | --- |
| TGSS ADR1 | 150-MHz survey ([Intema et al. 2017](https://doi.org/10.1051/0004-6361/201628536)) | <http://tgssadr.strw.leidenuniv.nl/doku.php> |
| VLSS, WENSS, NVSS, others | other-frequency surveys, PyBDSF format | <http://www.extragalactic.info/bootstrap/> |

Save under the names parsets use (`TGSSADR1_7sigma_catalog.fits`, `VLSS.fits`,
`wenss.fits`, `NVSS.fits`) or change the parset. `pipeline.py` checks at
startup that every file named by `tgss` and `catalogues` exists, even if the
stage is off (`Catalog ... does not exist`).

## 3. Use or turn off the external mask

A *mask* tells deconvolution where to look for sources. With `tgss`, the
pipeline marks every TGSS source above `tgss_flux` (300 mJy default). It helps
convergence according to the manual.

To go without it, say so explicitly; otherwise the pipeline makes an empty
`external_mask.fits`, which DDFacet refuses with `Provided external mask is
empty! Will not continue.`:

```ini
[masking]
tgss=None
force_disable_extmask=True
```

`[masking] region` (ds9 region) or `external_fits_mask` (FITS mask) also give
the mask content.

## 4. Bootstrap: the flux scale

Not available in this branch. Bootstrap compares LOFAR flux densities with
other-frequency catalogues and scales the data. `[control] bootstrap=True`
stops the run after the first DD calibration with `NotImplementedError:
Bootstrap not implemented in MPI version`, and most `tier1` parsets enable it.

```ini
[control]
bootstrap=False

[bootstrap]
catalogues=None
```

Without bootstrap the flux scale is that of the input data. Check it against
known sources ([Check the quality](quality-checks.md)) and scale results
yourself if needed (`mosaic.py --scale`). `scripts/bootstrap.py` exists, but
`pipeline.py` cannot run it ([Bootstrap and
astrometry](../explanation/bootstrap-and-astrometry.md)); it needs four
frequencies per observation in the small list.

## 5. Astrometric offsets

Optional. Images from the ionosphere-corrected loop can be shifted by a small
amount per facet; *astrometric offsets* measure these against an optical
catalogue (Smith et al. 2011), useful before optical cross-matching or
mosaics.

The `[offsets] method` route has requirements in this branch:

- `scripts/` on `PATH` (the pipeline calls `offsets.py` by name).
- `requests` for `offsets.py`; `astropy_healpix` for `method=pslocal`.
- `pslocal` downloads Pan-STARRS pieces from the University of Hertfordshire
  unless at `/data/lofar/panstarrs/healpix`; `panstarrs` asks STScI;
  `wise` needs `astroquery`.

The route ends in failure in this branch: `offsets.py` writes measurements
but `facet-offset.txt` is never written (the call is commented out), so the
shift step stops and with it the run. Keep `method=None` and do the work after
the run with the same commands the pipeline would use:

```text
python <ddf-pipeline>/utils/get_cat.py pslocal
python <ddf-pipeline>/scripts/offsets.py my-field.cfg --offsets-method=pslocal
apply-astrometric-shifts.py
```

The first gets the catalogue; the second writes `pslocal-facet_offsets.fits`
and `astromap.fits`; the third writes
`image_full_ampphase_di_m.NS_newshift.app.restored.fits`. These have not been
shown to work on a real field; on 30 sources `offsets.py` stopped in
`find_compact.py` with a `TypeError` from too few sources.

## 6. Redo the DI calibration

Optional, off by default. `[control] redo_DI=True` repeats a first calibration
with DP3 against a sky model from the network (`redo_DI_type`: `GSM` or
`TGSS`), writing `CORRECTED_DATA` from `DATA` for every MS of the full list.
Needs `DP3`, `makesourcedb`, `wget`, and the LOFAR `OBSERVATION` tables. Not
tested.

## 7. The LoTSS database

Optional, for survey members. Scripts report progress to a shared database
when `DDF_PIPELINE_DATABASE` is set to any value; credentials come from
`~/.surveys`. Leave it unset otherwise. Some scripts require it:
`mosaic_pointing.py` reads pointings from the database, and `extraction.py`
imports `lotss-hba-survey` modules ([Make a mosaic](mosaics.md),
[Extract a target](extract-a-target.md)).

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `Catalog ... does not exist` | named file missing | provide it or set `None` |
| `You need to define the environment variable DDF_PIPELINE_CATALOGS ...` | `$$` in parset | set the variable |
| `Provided external mask is empty! Will not continue.` | empty mask | `force_disable_extmask=True` or a catalogue/region |
| `NotImplementedError: Bootstrap not implemented in MPI version` | `bootstrap=True` | set `False`, restart |
| `offsets.py: not found` | `scripts/` not on `PATH` | add it or keep `method=None` |
| `TypeError: Improper input` in `offsets.py` | too few compact sources | do offsets by hand with more sources |

See [Environment variables](../reference/environment-variables.md) and
[Masks](../explanation/masks.md).
