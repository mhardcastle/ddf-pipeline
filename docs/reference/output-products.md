# Output products

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

What a run of `pipeline.py` writes: images, masks, sky models, solutions, MS
columns, housekeeping. Lists come from a complete simulated run (7 MSs, 16 min,
low-resolution stage on); files depend on options. Paths start in the working
directory.

## Look at first

`image_full_ampphase_di_m.NS.app.restored.fits` is the final image;
`image_full_ampphase_di_m.NS.int.restored.fits` is corrected for the primary
beam. `.app.` = apparent brightness, `.int.` = intrinsic. Names are unchanged
with `skip_di=True`.

**Not written by a normal run:** `summary.txt` (code after `main()`'s `return`;
written only on stop paths 3 and 4), the end-of-run cache clear (full-list
caches remain; delete `*.ddfcache` yourself), and products of unreachable
stages (`spectral_restored`, `polcubes`, `stokesv`, bootstrap files,
`..._shift.*`, archives).

## Images

One `ddf_image` call per row, in order. *Cycles* = major cycles (0 = no new
deconvolution).

| Image | List | Cycles | Gate |
| --- | --- | --- | --- |
| `image_dirin_SSD_init` | small | 0 | |
| `image_dirin_SSD` | small | 1 | |
| `image_dirin_SSD_m` | small | 2 | |
| `image_dirin_SSD_m_c` | small | 1 | |
| `image_dirin_SSD_m_c_di` | small | 0 | not `skip_di` |
| `image_dirin_SSD_m_c_di_m` | small | 1 | not `skip_di` |
| `image_phase1` | small | 2 | |
| `image_ampphase1` | small | 1 | |
| `Predict_DI1` | small | prediction | not `skip_di` |
| `image_ampphase1_di` | small | 1 | not `skip_di` |
| `Predict_DDS2` | full | prediction | not `skip_di` |
| `image_full_ampphase_di` | full | 0 | `image_full_ampphase` with `skip_di` |
| `image_full_ampphase_di_m` | full | 1 | `image_full_ampphase_m` with `skip_di` |
| `image_full_low`, `_im`, `_m` | full | 2, 1, 1 | `low_psf_arcsec` |
| `image_full_ampphase_di_m.NS` | full | 1 | |

With `basedicomodel`, small-list images are skipped.

### Files of one image

Family of `image_phase1` (two major cycles):

| Suffix | Content |
| --- | --- |
| `.app.restored.fits`, `.int.restored.fits` | restored image, apparent and intrinsic |
| `.app.model.fits`, `.int.model.fits`, `.model.fits` | sky model as image |
| `.int.residual.fits`, `.residual01.fits`, `.residual02.fits` | residuals per major cycle |
| `.dirty.fits`, `.dirty.corr.fits` | dirty image and beam-corrected form |
| `.psf.fits` | point spread function |
| `.alpha.fits` | spectral index per pixel |
| `.mask01.fits`, `.mask02.fits` | auto mask per major cycle |
| `.noise01.fits`, `.noise02.fits` | noise map per major cycle |
| `.model01.fits`, `.model02.fits` | model after each major cycle |
| `.brutalRestored01.fits`, `.brutalModelConv01.fits` | quick deconvolution behind auto mask |
| `.labelIslands01.fits` | SSD islands |
| `.Norm.fits`, `.NormFacets.fits`, `.fluxscale.fits` | normalisation images |
| `.DicoModel`, `.01.DicoModel` | sky model, and after major cycle 1 |
| `.DicoFacet`, `.psf.DicoFacet` | facet layout |
| `.tessel.reg`, `.psf.tessel.psf.reg` | facets as ds9 regions |
| `.facetCoord.txt`, `.facetCoord.psf.txt` | facet centres |
| `.NodesCatAll.npy`, `.NodesCatImaged.npy` | facet directions |
| `.PointingCenter.reg` | phase centre |
| `.parset` | every setting of this `DDF.py` |
| `.log` | DDFacet's own log |

The set depends on `saveimages`, `--Output-Also` and the mode; a prediction
writes `.DicoFacet`, region, parset and log but no FITS image.

## Masks

| File | Written by | Meaning |
| --- | --- | --- |
| `external_mask.fits` | `make_external_mask` | external knowledge; absent with `force_disable_extmask=True` |
| `<image>.app.restored.fits.mask.fits` | `make_mask` | mask from an image |
| `image_dirin_SSD.residual01.fits.mask.fits` | `make_mask` | mask of first residual |
| `MaskDiffuse.fits`, `.reg`, `.pickle` | `MakeMask.py` | diffuse mask, regions, polygons for `ClusterCat.py` |
| `Noise.fits`, `Noise.mean.fits` | `MakeMask.py` | noise map; zero map for `MakeCatalog.py` |
| `full-mask-low.fits`, `full-mask-high.fits` | `make_extended_mask` | extended islands, low/high resolution |
| `external_mask_ext-deep.fits` | `make_external_mask` | after low-res stage; read by nothing |
| `bootstrap-mask-*.fits`, `external_mask_ext.fits` | `make_extended_mask` | need bootstrap image (none made) |

## Sky models and directions

Filtered models from `mask_dicomodel`, read by calibration and the next image:
`image_phase1_masked.DicoModel` (`DDS1`, `image_ampphase1`);
`image_ampphase1m_masked.DicoModel` (`Predict_DI1`, `image_ampphase1_di`,
`DDS2_full` with `skip_di`); `image_ampphase1_di_masked.DicoModel` (`DDS2_full`,
`Predict_DDS2`, `image_full_ampphase_di`, `_di_m`);
`image_full_ampphase_di_m_masked.DicoModel` (`DDS3_full`, `DDS3_full_slow`,
final image).

Clustering writes: `image_dirin_SSD_m.npy.ClusterCat.npy` (directions, read by
`DDF.py` and `kMS.py`); `image_dirin_SSD_m.app.restored.pybdsf.srl.fits` and
`.gaul.fits` (PyBDSF catalogues; `gaul.fits` makes `MakeCatalog.py` skip);
`.sky_in`, `pybdsf_rms.fits`, `pybdsf_mean.fits`, `.pybdsf.log`; and
`image_dirin_SSD_m.app.restored.pybdsf.srl.fits.tessel.reg` (ds9 regions).

## Solutions

`SOLSDIR/<MS>/` contains for set `<set>`: `killMS.<set>.sols.npz` (tested by
restart), `killMS.<set>.parset`, `killMS.<set>.Weights.0.npy`, and links
`killMS.<set>_smoothed.sols.npz` (or `..._merged.sols.npz` for
`DDS3_full_slow`). Small-list sets (`DIS0`, `DDS0`, `DDS1`, `DIS1`) sit in
small-list MS directories; full-list sets (`DDS2_full`, `DIS2_full`,
`DDS3_full`, `DDS3_full_slow`) in full-list MS directories.

In the working directory, per observation start time:
`<set>_<time>_merged.npz`, `<set>_<time>_smoothed.npz`,
`solslist_<time>.txt`. DI sets are not merged. Links are absolute; a restart
recreates them, `utils/fixsymlinks.py` repairs `DDS3_full`.

## MS columns

| Column | Written by | Content |
| --- | --- | --- |
| `IMAGING_WEIGHT` | `check_imaging_weight` (zeros), `kMS.py` | imaging weights |
| `MODEL_DATA` | `check_imaging_weight` | zeros; unused |
| `CORRECTED_DATA` | `check_imaging_weight` | zeros unless the MS had it |
| `DD_PREDICT` | `DDF.py` prediction | last predicted model |
| `DATA_DI_CORRECTED` | `kMS.py` DI solve | data after last DI calibration |
| `UVWDT` | killMS | baseline time derivative |

`remove_columns.py` removes `SCALED_DATA`, `PREDICT_DATA`, `DD_PREDICT`,
`DATA_DI_CORRECTED`, `DATA_DI_CORRECTED_SCALED`, `DATA_SCALED`,
`CORRECTED_SCALED`, `CORRECTED_DATA_SCALED`, `DATA_SUB`, `IMAGING_WEIGHT` and
`IMAGING_WEIGHT.zarr`; it leaves `MODEL_DATA`, `CORRECTED_DATA`, `UVWDT`.

## Caches

Directories ending `.ddfcache`: `mslist.txt.ddfcache`, `big-mslist.txt.ddfcache`
(per list); `<ms>.N<i>.F0.D0.ddfcache` (per MS, place `i` in list);
`<list>.rank_<N>.ddfcache` (per rank). `clearcache_end=True` removes the
small-list cache after `image_ampphase1_di`; full-list caches stay (537 MiB in
the measured run). Delete when done unless rerunning last stages:

```text
rm -rf *.ddfcache
```

`cache_dir` moves caches; missing directory falls back to cwd silently.
`light_io` and `mask_from_mfs` affect only `pipeline_noWriteCol.py`.

## Housekeeping files

`logs/` (logs); `local_<node>_mslist.txt` and `local_<node>_full_mslist.txt`
(per-node lists, `None` serial); `_has_predicted_OK.<name>.info`;
`last_DDFacet.obj`, `last_killMS.obj`, `last_MakeMask.obj`,
`last_MaskDicoModel.obj`, `last_InterPol.obj`, `ClipCal.last` (not called by
`pipeline.py`), `MakeCatalog.last`, `ClusterImage.last`; `BatchCurrentParset.parset`;
`-/Wisdom.pickle` (FFT plans; use `./-` in a shell); `ddf-pipeline.last`,
`last_DDFacet.finalised.obj` (MPI).

Outside the working directory: `$DDF_MONITOR_DIR/DDF_monitor.<host>_<rank>_<node>.csv`,
`DDF_io_monitor...`, `DDF_register...` (`monitor_dir`; `.` = run directory,
default `$HOME`); `/dev/shm` during a run (`CleanSHM.py` clears it).

## Measured sizes

Simulated run, 7 MSs (40 stations, 120 times, 8 channels), 720-pixel images:

| Part | Size |
| --- | --- |
| 7 MSs after run (162 MiB each) | 1,131 MiB |
| Images and files | 448 MiB |
| Caches | 537 MiB |
| `SOLSDIR/` | 211 MiB |
| `logs/` | 4.5 MiB |
| Total | 2.7 GiB |

## What to keep

`image_full_ampphase_di_m.NS.*`, `SOLSDIR/`, `*_merged.npz`,
`*_smoothed.npz`, masks and `image_dirin_SSD_m.npy.ClusterCat.npy` let you
reuse the calibration; final `.DicoModel` and mask start a new run via
`basedicomodel`, `basemaskname`. Keep everything until sure; `restart` relies
on these files.

See [What the pipeline does](../explanation/pipeline-stages.md),
[Logs](logs.md), [Output products of DDFacet](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/output-products.md),
[Output files of killMS](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/output-files.md)
and [Clean up and archive](../how-to/clean-up-and-archive.md).
