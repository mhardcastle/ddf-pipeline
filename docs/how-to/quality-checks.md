# Check the quality of a run

*[All guides](README.md) · [ddf-pipeline](../README.md)*

A run ending with `Successfully ran ddf-pipeline` shows only that its programs
ended. Calibration can fail for one station or direction and still report
success. This guide judges a run from its products: did every step finish, did
the image improve, and how does it compare with other surveys.

Run it after every run, before trusting or deleting anything.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Finished run and working directory | Yes | You |
| `scripts/` of the source tree | For steps 4–5 | You: replace `<ddf-pipeline>` below |
| Catalogues (TGSS, FIRST, NVSS) | Optional, step 4 | [Catalogues](catalogues.md) |
| FITS viewer (`ds9`) | Optional, recommended | You |

## Steps

1. Check that every step ended well.
2. Check that noise fell from stage to stage.
3. Look at the images.
4. Run the quality pipeline.
5. Look for bad facets.

## 1. Check that every step ended well

```text
grep -L "Process terminated with return value 0" logs/*
```

An empty list means all logged steps ended 0. The console should contain
`Successfully ran ddf-pipeline`. Merging and smoothing leave no log; only the
console shows them. A list entry means a failed step or one killed early.

## 2. Check that noise fell from stage to stage

Noise must fall over the run as a whole, not necessarily at every step. Use an
image-noise helper (for example `foundations/files/measure_image.py`):

```text
python3 "$DOCS/foundations/files/measure_image.py" \
    image_dirin_SSD_m.app.restored.fits image_phase1.app.restored.fits \
    image_ampphase1.app.restored.fits image_ampphase1_di.app.restored.fits \
    image_full_ampphase_di_m.app.restored.fits \
    image_full_ampphase_di_m.NS.app.restored.fits
```

Keep two points in mind:

- Early images use the small list and images from `image_full_` use all data
  and different weighting (`final_robust`), so they are not comparable one to
  one.
- Falling noise means a cleaner image, not a right one. The brightest sources
  should gain in peak as errors are corrected and settle near one value by the
  full-list images.

## 3. Look at the images

```text
ds9 image_dirin_SSD_m.app.restored.fits image_full_ampphase_di_m.NS.app.restored.fits
```

| What you see | Suggests |
| --- | --- |
| Rings or spokes around bright sources | calibration error in that direction, or a source missing from the model |
| One facet noisier than neighbours | bad direction calibration (step 5) |
| Straight edges in the noise | boundary between facets with different solutions |
| Negative bowls around extended sources | extended emission left out of the mask |

Facet boundaries are in `image_full_ampphase_di_m.NS.tessel.reg`, a ds9 region
file.

## 4. Run the quality pipeline

`scripts/quality_pipeline.py` finds sources in the final image with PyBDSF,
measures noise and dynamic range, fits source counts, and with catalogues
compares positions and fluxes. It is not installed as a command; write a parset
(see `examples/quality-example.cfg`; the manual's `quality_pipeline.cfg` does
not exist).

With catalogues:

```ini
[machine]
NCPU=16

[comparison_cats]
list=['TGSS','FIRST','NVSS']
filenames=['TGSSADR1_7sigma_catalog.fits','first_14dec17.fits','NVSS.fits']
radii=[10,10,10]
```

Files are read from `DDF_PIPELINE_CATALOGS` if set. Without catalogues the list
must be empty, and turn off source-count fitting on a small field:

```ini
[machine]
NCPU=4

[control]
fit_sourcecounts=False

[comparison_cats]
list=[]
```

```text
python <ddf-pipeline>/scripts/quality_pipeline.py quality.cfg
```

It prints, then writes products starting `image_full_ampphase_di_m.NS`:
`.cat.fits` (catalogue), `.rms.fits` (noise), `.resid.fits` (residual), and
with catalogues crossmatched catalogues and plots. The last printed line gives
noise in µJy/beam, dynamic range, source count, and `None` for values that
need catalogues or a source-count fit. For a small test image, note that the
noise box is 1,000 pixels at the centre and source sizes are filtered in
arcseconds; on 729-pixel images it samples a corner.

In a run without bootstrap, the ratio to TGSS is your flux-scale check (TGSS
is near LoTSS frequency); the ratio to NVSS at 1.4 GHz also depends on source
spectra. Even with bootstrap the manual warns of ≥10 % scatter.

### Meshed MS metrics

`scripts/ms_quality.py` computes calibrated-MS metrics from the MS and the
`killMS.*.sols.npz`/`gu.npy`: normalised residual RMS, flag fraction, weight
statistics, model-vs-data correlation, per-antenna solution amplitude, phase
and coverage; writes JSON. Use it alongside the image statistics; the metrics
and their caveats are defined in [Quality control](../quality-control.md). The
`scripts/compare_products.py`, `compare_runs.py` and `compare_sols.py` tools
compare two runs or solution sets.

The smoke check `scripts/smoke_check.py RUN_DIR --reference FILE` automates
the final artefacts, log `Traceback` scan and restored-image statistics; see
[Scripts](../reference/scripts.md#smoke_check.py).

## 5. Look for bad facets

A bad calibration in one direction shows as one noisy facet.
`scripts/make_facet_noise.py <run-dir>` makes a per-facet noise map; it needs
the low-resolution image and calls `get_rms_map3`, which can hang
([Troubleshooting](troubleshooting.md#the-run-hangs)).

`scripts/find-bad-facets.py` fits the noise distribution per facet and writes
`Badfacets.txt`, read by `mosaic.py --use_badfacet`. It needs survey products
and is untested here.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `TypeError: 'NoneType' object is not iterable` in `quality_pipeline.py` | `[comparison_cats] list` absent | set `list=[]` |
| `Insufficient matches, abandoning catalogue` | fewer than 10 matches | check catalogue/field; continues without it |
| `Failed to converge` | noise not estimated in box | inspect image; may be blank |

See [Quality control](../quality-control.md),
[Output products](../reference/output-products.md) and [Mosaics](mosaics.md).
