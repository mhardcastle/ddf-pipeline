# Masks

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

A *mask* is an image of zeros and ones telling deconvolution where it may look
for sources. In self-calibration, whatever deconvolution puts into the model
is taken as true by calibration; a false source can be locked in. Masks are a
main defence.

## Why deconvolution needs a mask

A *dirty image* is raw, blurred and full of artefacts; without limits
deconvolution can take artefacts for sources. A tight mask keeps false sources
out and leaves faint real ones undeconvolved; a loose mask risks more. The
pipeline starts tight (threshold 15 times the noise) and loosens as the image
improves. The default `SSD` algorithm also works on separate *islands*, which
the mask defines.

## Three sources of a mask

Most `DDF.py` calls receive two kinds, combined:

- **Automatic mask:** `--Mask-Auto=1 --Mask-SigTh=<n>` makes a mask during
  deconvolution at `<n>` times local noise from the residual, adapting each
  *major cycle*.
- **Previous image mask:** `--Mask-External=<file>` from `make_mask`
  (`MakeMask.py` on the previous restored image).
- **External mask:** outside knowledge (catalogue, hand-drawn region, low-res
  emission), merged into every later mask by `make_mask`.

## `MakeMask.py`

`make_mask(imagename, thresh, ...)` runs:

```text
MakeMask.py --RestoredIm=<image> --Th=<thresh> --Box=50,2
```

It estimates noise with a moving box and marks pixels above `<thresh>` times
local noise, writing `<image>.mask.fits`. The box `50,2` is fixed in
`pipeline.py`; `box_size` is read only by `pipeline_noWriteCol.py`.

## External mask

`make_external_mask` starts from the dirty image (size, coordinates), writes
an empty mask and adds, in order: TGSS catalogue sources (`tgss`), a ds9
region (`region`), an extended mask if present. `main()` then merges
`external_fits_mask` if set.

**Why a catalogue.** TGSS covers ~90 % of the sky north of −53° at 150 MHz
(Intema et al. 2017). `modify_mask` keeps sources with `Peak_flux` above
`tgss_flux` (300 mJy) and draws circles (`tgss_radius`, 8 px) or, with
`tgss_extended=True`, ellipses for sources larger than `tgss_pointlike` (30″).
The first image is poor and can miss bright sources; a catalogue puts them in
the first model.

**Empty-mask trap.** An all-zero external mask is refused by `DDF.py`
(`Provided external mask is empty!`). With no catalogue/region set
`force_disable_extmask=True`: every later merge is skipped, including
`external_fits_mask`, silently.

## Diffuse and extended masks

After the first deep image, `main()` runs on `image_dirin_SSD.residual01.fits`:

```text
MakeMask.py --RestoredIm=image_dirin_SSD.residual01.fits --Th=15 --Box=50,2
    --OutMaskExtended MaskDiffuse --OutNameNoiseMap Noise
```

It writes `MaskDiffuse.fits` (mask), `MaskDiffuse.pickle` (polygons for
`ClusterCat.py`), `Noise.fits` (noise map) and `Noise.mean.fits` (zero map for
`MakeCatalog.py`). With `use_maskdiffuse=True` (default), `MaskDiffuse.fits`
joins the external mask and the polygons reach `ClusterCat.py` via
`--AvoidPolygons`, keeping facet boundaries off diffuse sources.
`thres_outmaskextended` (15) sets this threshold.

`make_extended_mask` marks pixels above `extended_rms` times the noise in a
low-resolution image, keeps connected islands over a size limit, and writes
`<root>-mask-low.fits` and `<root>-mask-high.fits`. Two calls: `bootstrap`
(root `bootstrap`, size `extended_size`) needs `image_bootstrap.app.mean.fits`
and cannot run; `full` (root `full`, 1,500 px) runs with `low_psf_arcsec`.
With `rmsfacet=True`, noise per facet is used, needing the facet region file
and capable of hanging (`get_rms_map3`). `full-mask-low.fits` becomes the next
low-res mask; `full-mask-high.fits` goes into `external_mask_ext-deep.fits`,
which nothing reads here.

## Filtering the model

`mask_dicomodel` runs `MaskDicoModel.py` and removes model components outside
the mask:

```text
MaskDicoModel.py --MaskName=<mask> --InDicoModel=image_phase1.DicoModel
    --OutDicoModel=image_phase1_masked.DicoModel
```

Components outside the mask are likely false, so the next calibration does not
fit them. Calibrations from `DDS1` on and their images use masked models.

## Sequence through a run

Thresholds come from `thresholds` except where a number is given.

| After image | Mask from | Threshold | Used next for |
| --- | --- | --- | --- |
| `image_dirin_SSD_init` | external mask | | `image_dirin_SSD` |
| `image_dirin_SSD` | its residual | `thres_outmaskextended` | diffuse mask |
| `image_dirin_SSD` | its restored image | index 0 | `image_dirin_SSD_m`, `_m_c`, `_m_c_di` |
| `image_dirin_SSD_m_c_di` | its restored image | index 0 | `image_dirin_SSD_m_c_di_m` |
| `image_dirin_SSD_m_c_di_m` | its restored image | index 1 | `image_phase1` |
| `image_phase1` | its restored image | index 1 | `image_ampphase1`, filter for `DDS1` |
| `image_ampphase1` | its restored image | index 1 | `Predict_DI1`, `image_ampphase1_di`, filters |
| `image_ampphase1_di` | its restored image | index 1 | `image_full_ampphase_di`, filter for `DDS2_full` |
| `image_full_ampphase_di` | its restored image | 10 | `image_full_ampphase_di_m` |
| `image_full_ampphase_di_m` | its restored image | index 2 | final image, filter for `DDS3_full` |

With `skip_di=True`, `_di` steps disappear and `image_ampphase1` takes the
place of `image_ampphase1_di`. Defaults read three entries
(`[15,10,10,5]`); most LoTSS parsets set `[15,5,5,5]`;
`tier1-apr2021-galactic.cfg` and `tier1-jul2018-MW.cfg` set 50 everywhere.
The fourth entry is never read. Low-res images use fixed auto thresholds
5, 5, 4 and masks at `low_threshold`.

## Related

[What the pipeline does](pipeline-stages.md), [The self-calibration
loop](self-calibration-loop.md), [Options: masking](../reference/options.md#section-masking),
[Output products](../reference/output-products.md).
