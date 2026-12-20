# Make spectral and polarisation products

*[All guides](README.md) · [ddf-pipeline](../README.md)*

The final image is one total-intensity picture averaged over the band. Science
often needs images in several frequency bands, and polarisation images. The
LoTSS options for these products do not run in this branch, so this guide
makes them by hand with `DDF.py` from a finished run.

Commands were run on a simulated run with default calibration options (noise
higher than a well-calibrated run); its sources are unpolarised, so the tables
show that commands work and the noise, not recovery of real polarisation.

## State of the options

| Option | Product | In this branch |
| --- | --- | --- |
| `[control] spectral_restored` | three band images at `[image] centralfreqs` | `NotImplementedError` after final image |
| `[control] polcubes` | Stokes Q and U cubes at low/very-low resolution | `NotImplementedError` after final image |
| `[control] stokesv` | one Stokes V image per observation | never reached |
| `[spectra] do_dynspec` | dynamic spectra with DynSpecMS | never reached |

Keep them off; if one stopped your run, set it `False` (the final image exists
by then). All commands start from `image_full_ampphase_di_m.NS.parset`, which
records the final image settings; run in the working directory.

## Steps

1. Make band images.
2. Make a Stokes V image.
3. Make Stokes Q and U cubes.

## 1. Band images

Optional. A band image uses the final sky model and part of the data, so it
costs one imaging step and no calibration. List the MSs of each band; the
strategy uses three bands around 128, 144 and 160 MHz. Example with two bands
of two MSs:

```text
printf 'sim_sb00.ms\nsim_sb01.ms\n' > mslist_band0.txt
printf 'sim_sb02.ms\nsim_sb03.ms\n' > mslist_band1.txt
```

```text
DDF.py image_full_ampphase_di_m.NS.parset --Output-Name=image_band0 \
    --Data-MS=mslist_band0.txt --Deconv-MaxMajorIter=0 --Predict-ColName=None \
    --Cache-Dir=. --Cache-Dirty=auto --Cache-PSF=auto --Cache-Reset=1
```

- `--Output-Name` sets the file prefix;
- `--Data-MS` selects the band;
- `--Deconv-MaxMajorIter=0` requests no new deconvolution (subtract the final
  model and add the band residual);
- `--Predict-ColName=None` leaves MS columns alone;
- the `--Cache` options force a fresh computation instead of reusing the final
  cache.

Result: `image_band0.app.restored.fits` and `.int.restored.fits`. On the
simulated run, bands gave 6.14 and 6.06 mJy/beam against 4.30 mJy/beam for the
whole band (√2 rise from half the data, mostly leftover calibration error).

> **Caution.** Check `CRVAL4` in the headers. Both test band images carried
> the same 122.25 MHz. Set each band's mean frequency (Hz):

```text
python - <<'EOF'
from astropy.io import fits
name, frequency = "image_band1.app.restored.fits", 124.59e6
with fits.open(name, mode="update") as hdus:
    hdus[0].header["CRVAL4"] = frequency
    hdus[0].header["RESTFRQ"] = frequency
EOF
```

## 2. Stokes V image

Optional. A dirty image of Stokes I and V needs no sky model:

```text
DDF.py image_full_ampphase_di_m.NS.parset --Output-Name=image_stokesV \
    --RIME-PolMode=IV --Output-Mode=Dirty \
    --Predict-InitDicoModel=None --Predict-ColName=None \
    --Mask-External=None --Mask-Auto=0 \
    --Cache-Dir=. --Cache-Dirty=auto --Cache-PSF=auto --Cache-Reset=1
```

`--RIME-PolMode=IV` writes I and V as two planes along the third axis;
`image_stokesV.dirty.corr.fits` is corrected like `.int.` images. On the
simulated run (no circular polarisation) the Stokes V plane had 0.51 mJy/beam
noise and a 2 mJy/beam maximum near a 3-Jy source.

## 3. Stokes Q and U cubes

Optional. Linear polarisation rotates with frequency (Faraday rotation), so Q
and U must keep their channels. The strategy makes one image with all channels
per group of MSs at one frequency, then joins them. Example (8 channels/MS):

```text
printf 'sim_sb00.ms\n' > stokes-mslist-0.txt
DDF.py image_full_ampphase_di_m.NS.parset --Output-Name=image_IQU_cube0 \
    --Data-MS=stokes-mslist-0.txt \
    --RIME-PolMode=IQU --Output-Mode=Dirty --Output-Cubes=dD \
    --Freq-NBand=8 --Selection-ChanStart=0 --Selection-ChanEnd=8 \
    --Predict-InitDicoModel=None --Predict-ColName=None \
    --Mask-External=None --Mask-Auto=0 \
    --Cache-Dir=. --Cache-Dirty=auto --Cache-PSF=auto --Cache-Reset=1
```

| Option | Effect |
| --- | --- |
| `--RIME-PolMode=IQU` | computes the three Stokes parameters |
| `--Output-Cubes=dD` | writes the dirty cube as `.cube.dirty.fits` and `.cube.dirty.corr.fits` |
| `--Freq-NBand=8` | one plane per channel; set to your MS channel count |
| `--Selection-ChanStart`, `--Selection-ChanEnd` | all channels |

`image_IQU_cube0.cube.dirty.fits` has 8 frequencies, 3 Stokes parameters and
two pixel axes; on the simulated run one channel of Q/U had about 3.8 mJy/beam
noise and 17 mJy/beam maximum near a 3-Jy source.

The strategy makes these cubes at low resolution on short baselines
(`low_psf_arcsec`, 20″ in tier1 parsets), and a very low resolution with
baselines cut at 1.6 km (`vlow_psf_arcsec`). Add `--Image-NPix`,
`--Image-Cell`, `--Output-RestoringBeam`, `--Selection-UVRangeKm` as needed.
`scripts/do_polcubes.py` (`make_cube`) stacks frequencies and drops Stokes I
when joining cubes; compress with `fpack -q 4`.

## Variations

**Dynamic spectra.** Need the separate DynSpecMS package and are untested; a
full command is in `scripts/pipeline.py` after the end of `main()`.

**Other bands.** `[image] centralfreqs` records the three frequencies of a
48-MHz LoTSS field; band lists are free.

## If something goes wrong

| What you see | Cause | Fix |
| --- | --- | --- |
| `NotImplementedError` at end of run | option is on | set `False`; final image is done |
| `DDF.py` cannot find solutions | broken `SOLSDIR/` links or moved run | [Clean up and archive](clean-up-and-archive.md) |
| `DDF.py` stops at `DATA_DI_CORRECTED` | pipeline columns removed | these images need the column |

See [Check the quality](quality-checks.md), [Make a mosaic](mosaics.md) and
[Output products](../reference/output-products.md).
