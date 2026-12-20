# Make a mosaic of several pointings

*[All guides](README.md) · [ddf-pipeline](../README.md)*

A LOFAR *pointing* is one field observed and reduced on its own. Survey
pointings overlap, and a source often lies between two. A *mosaic* combines
pointings into one image, each sky position weighted by how well each pointing
sees it; noise falls in the overlap.

## Before you start

| What | Required | Provided by |
| --- | --- | --- |
| Two or more finished runs, one directory each | Yes | You |
| Python packages `reproject` and `radio-beam` | Yes (not installed by default) | You |
| `scripts/` on `PYTHONPATH` | Yes (editable install does this) | You |
| LoTSS database | Only for `mosaic_pointing.py` | The survey |

`mosaic.py` is not installed as a command. `reproject` must be 0.14.1:
0.21.0 stops at import with `ImportError: cannot import name '_reproject_full'`.

```text
pip install -c <ddf-pipeline>/docs/foundations/files/stack-requirements.txt \
    reproject==0.14.1 astropy-healpix radio-beam
```

## Steps

1. Check that images are comparable.
2. Find the noise of each pointing.
3. Make the mosaic.
4. Check the result.

## 1. Comparable images

For each directory `mosaic.py` reads:

| File | What it is | Used for |
| --- | --- | --- |
| `image_full_ampphase_di_m.NS.int.restored.fits` | beam-corrected image | mosaic values |
| `image_full_ampphase_di_m.NS.app.restored.fits` | apparent image | with the first, gives the beam |

Their ratio gives the station beam; pixels where it falls below `--beamcut`
(default 0.3) are dropped. On simulated data with `BeamModel=None` this ratio
holds only the mean calibration amplitude. All pointings need the same
restoring beam and pixel size; the mosaic uses the first image's pixel size.

## 2. Noise of each pointing

Each pointing is weighted by its beam and inverse noise squared.

- `--find_noise`: measures noise in a box at the image centre (1,000 pixels,
  or 1,500 with `--do_lowres`). On small images the slice hits a corner; do
  not use it there.
- `--noise`: noise per pointing in Jy/beam, in directory order (use for small
  images or your own measurements).

Without either, pointings get equal noise.

## 3. Make the mosaic

From the directory above the pointings:

```text
python <ddf-pipeline>/scripts/mosaic.py --directories P123+45 P130+45 --noise 0.00008 0.00009
```

It reprojects onto a common frame centred on the mean pointing position and
writes `mosaic.fits`, `mosaic-weights.fits` and `mosaic-header.pickle`; with
`--rootname NAME` names start with `NAME-`.

| Option | Effect |
| --- | --- |
| `--scale` | one factor per pointing, multiplied into its image (flux-scale correction) |
| `--do_lowres` | mosaic `image_full_low_m.*` instead of final images |
| `--convolve` | smooth to this resolution (arcsec) first; needs `radio-beam` |
| `--save`, `--load` | keep reprojected images; reuse in a later try |
| `--load_layout` | reuse an earlier mosaic frame |
| `--read_noise` | weight by per-facet noise maps from `*.tessel.reg` |
| `--apply_shift` | apply `pslocal-facet_offsets.fits` per facet ([Catalogues](catalogues.md)) |

## 4. Check the result

Measure the mosaic as you measure single images, and look at it. In the
overlap noise should fall, up to √2 for two equal pointings; a source there
should keep the flux density of each pointing. On simulated runs with default
calibration, two pointings 0.8° apart (six-degree fields) gave noise 3.62 and
3.53 mJy/beam, peak 3.015 and 3.007 Jy/beam, and `mosaic.fits` 3.18 mJy/beam,
peak 2.992 Jy/beam: about 10 % noise reduction, less than √2 because most of
that noise was shared calibration error.

## Variations

**Survey pointing with neighbours.** `mosaic_pointing.py` finds neighbours,
makes the header, calls the same code and runs source finding; it reads
pointings from the LoTSS database and needs survey credentials.

**Source finding on the mosaic.** `scripts/sourcefind.py` runs tiered PyBDSF
on `--intfile` and `--appfile`.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `ModuleNotFoundError: reproject` / `radio_beam` | packages missing | install them |
| `ImportError: ... '_reproject_full'` | `reproject` too recent | install 0.14.1 |
| `Expected file ... does not exist` | directory missing final image | check the run finished |
| `apply_shift specified but no tessel file ...` | missing `*.tessel.reg` | copy it or drop the option |
| `Scales provided must match directories` | wrong list length | one value per directory |

See [Check the quality](quality-checks.md), [Catalogues and databases](catalogues.md)
and [Extract a target](extract-a-target.md).
