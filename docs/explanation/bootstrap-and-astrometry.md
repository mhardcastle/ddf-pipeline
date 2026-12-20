# Bootstrap and astrometry

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

Self-calibration makes an image sharp and clean but cannot say whether source
brightness or position is right: the model carries the same common error.
Two stages address this: the *bootstrap* corrects the flux scale, the
*astrometric correction* aligns positions with an optical catalogue. In this
branch **neither completes**: bootstrap raises `NotImplementedError`, and the
astrometric stage fits offsets but fails before applying them.

## Why the data cannot fix its own flux and positions

**Flux density scale.** The scale comes from an earlier calibration against a
bright calibrator; on LOFAR the transfer is poor because beam models are not
exact. Hardcastle et al. 2016 reported errors up to 50 %; Shimwell et al. 2019
confirm.

**Positions.** The ionosphere shifts apparent positions; solution phases can
settle on a shifted sky, differently per direction. In LoTSS DR1 offsets
reached 4.4 arcseconds, median 0.8″ (Shimwell et al. 2019), against 6″
resolution and optical cross-matching.

## The bootstrap

Method: Hardcastle et al. 2016. It takes sources also seen by other surveys,
assumes a power-law spectrum, and fits a correction per frequency where
LOFAR's points depart from the line.

How `scripts/bootstrap.py` is written (steps from code; per *obsid* split at
the first underscore):

1. Sort MSs by frequency; fewer than four stops with `Not enough frequencies
   to bootstrap`.
2. Image each frequency at low resolution with `DDS0` applied, as a cube
   (`--Output-Cubes I`): `image_bootstrap_<obsid>_init`, `image_bootstrap_<obsid>`.
3. Find sources in the cube with PyBDSF.
4. Cross-match with catalogues in `[bootstrap]`, keeping within 2.5° of centre,
   above 0.15 Jy, isolated by 100″ (`make_fitting_product.py`).
5. Fit one scale factor per frequency assuming power laws
   (`fitting_factors.py`), using `emcee`.
6. Reject poorly fitted sources and fit again (`find_outliers.py`).
7. Interpolate factors linearly in frequency and apply to all MSs of the full
   list: columns `SCALED_DATA` and, if possible, `<colname>_SCALED`.
8. Average images into `image_bootstrap.app.mean.fits`.

### What it does here

`main()` raises `NotImplementedError('Bootstrap not implemented in MPI
version')` after `DDS0` whenever `bootstrap=True` (parset or defaults). A
restart after setting `bootstrap=False` skips the finished steps. The script
cannot run alone either: installed command finds `pipeline.py` instead of the
module (`ImportError: cannot import name 'ddf_image' from 'pipeline'`), and by
path it stops with `TypeError: mpi_manager.__init__() missing 1 required
positional argument: 'MainNode'`. So the flux scale is that of the input data
(possibly wrong by the amounts above); `quality_pipeline.py` can show the
ratio to TGSS/NVSS; `extended_size` has no bootstrap image to use.

## The astrometric correction

With `[offsets] method` set, three parts:

**Before the final image**, a thread fetches the catalogue with `get_cat`
because a download can take hours:

| `method` | Catalogue | Needs |
| --- | --- | --- |
| `pslocal` | Pan-STARRS, local copy or server | `astropy_healpix` |
| `panstarrs` | Pan-STARRS archive web service | network |
| `wise` | WISE from IRSA | `astroquery`, network |

**After the final image**, `offsets.py`:

1. runs PyBDSF on the final image;
2. keeps compact sources (`find_compact.py`);
3. labels each source with its facet from
   `image_full_ampphase_di_m.NS.tessel.reg`;
4. for each facet takes pairs within 60″ and histograms RA and Dec
   differences;
5. fits each histogram with a Gaussian on a flat background (`emcee` for
   `fit=mcmc`).

It writes `<method>-facet_offsets.fits`, diagnostic PDFs and `astromap.fits`.

**Finally**, `ddf_shift` was meant to run `DDF.py` in mode `RestoreAndShift`
to restore the image with each facet moved by its offset, reading
`facet-offset.txt`, and write
`image_full_ampphase_di_m.NS_shift.app.facetRestored.fits`.

## What stops the astrometric stage

Setting `method` does not give a shifted image and ends the run with an error:

1. `requests` is imported by `get_cat.py` but not declared in
   `pyproject.toml`; without it `ModuleNotFoundError` before the final image.
2. `offsets.py` is started by name but not installed as a command; put
   `scripts/` on `PATH`.
3. For `pslocal`, `download_required` uses `~os.path.isfile(...)`, which
   inverts bits instead of the boolean, so a download is always attempted.
4. `offsets_to_facetshift` in `offsets.py` is commented out, so
   `facet-offset.txt` is never written and `ddf_shift` receives a missing file.
5. Mode `RestoreAndShift` in DDFacet's `ClassDeconvMachine.py` holds a bare
   `stop`, so it ends with `NameError: name 'stop' is not defined` and `DDF.py`
   exits 1 (`FAILED to run`).

Real offsets were not measured here; on an 18-source test field `offsets.py`
stopped in compact-source filtering.

## What to do instead

`offsets.py` runs and writes its table before the failure. Two programs can
use it:

- `apply-astrometric-shifts.py` moves each facet in the image plane and writes
  `image_full_ampphase_di_m.NS_newshift.app.restored.fits`. It reads
  `pslocal-facet_offsets.fits`, so needs `method=pslocal`, and assumes 1.5″
  pixels.
- `mosaic.py --apply_shift` applies shifts while mosaicking.

Keep `[offsets] method=None` in the run and run these after it
([Catalogues and databases](../how-to/catalogues.md)).

## Related

- [What the pipeline does](pipeline-stages.md)
- [Masks](masks.md)
- [LoTSS context](lotss-context.md)
- [Catalogues and databases](../how-to/catalogues.md)
- [Scripts](../reference/scripts.md)
