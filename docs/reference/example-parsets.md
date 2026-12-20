# Example parsets

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

The `examples/` directory holds example parsets and one ds9 region file. This
page says what each is for, how it differs from defaults, and where an
unchanged run stops in this branch.

**Most LoTSS parsets cannot finish as they stand** because they enable stages
this branch lacks; the table says where each stops and which command-line
options avoid it. Differences were produced by giving each file to the real
parser and comparing with defaults, so a line set to its default does not
appear.

## Compare a parset with defaults

```text
python3 - my.cfg <<'EOF'
import sys
from options import options
from parset import option_list
defaults = options([], option_list)
chosen = options(sys.argv[1:], option_list)
for name in defaults:
    if chosen[name] != defaults[name]:
        print(name, defaults[name], '->', chosen[name])
EOF
```

Names in the output are option-dictionary keys; duplicated names carry the
section prefix (`solutions_uvmin`, `image_robust`).

## Where each parset stops

Third column: where an unchanged run stops. Fourth: options removing this stop
and later ones of the same kind. Derived from `main()`'s tests; none was run
with real catalogues.

| Parset | Purpose | Stops at | Options removing the stop |
| --- | --- | --- | --- |
| `example.cfg` | shows the format | `Catalog cat1.fits does not exist` at start | `--bootstrap-catalogues=None` |
| `tier1-minimal.cfg` | compact LoTSS config, no internet | `NotImplementedError` after `DDS0` | `--control-bootstrap=False` |
| `mpi.cfg` | `tier1-minimal` style with ignored `[mpi]` | `NotImplementedError` after `DDS0` | `--control-bootstrap=False` |
| `ska_low_sim.cfg` | simulated SKA-Low data, EveryBeam | hang in low-resolution stage | `--masking-rmsfacet=False` |
| `tier1.cfg` | LoTSS config with 1.5 km calibration cut | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-spectral_restored=False --control-polcubes=False --offsets-method=None` |
| `tier1-dec2017.cfg` | December 2017 config | `ValueError` at start (`smoothing=100`) | correct the file |
| `tier1-feb2018.cfg` | February 2018 config | `IndexError` at `DIS1` (`NIterKF` 3 entries) | `--offsets-method=None --solutions-NIterKF=[1,1,1,1,6,1,6]` |
| `tier1-apr2018.cfg` | April 2018 config | `IndexError` at `DIS1` | same |
| `tier1-jul2018.cfg` | July 2018 config | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-spectral_restored=False --control-polcubes=False --offsets-method=None` |
| `tier1-jul2018-NVSS.cfg` | July 2018 + NVSS bootstrap | `NotImplementedError` after `DDS0` | same |
| `tier1-jul2018-lowdec.cfg` | NVSS variant, low declination, `do_wide` | `NotImplementedError` before first image | `--image-do_wide=False` + above |
| `tier1-jul2018-MW.cfg` | phase-only, `skip_di`, high thresholds | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-spectral_restored=False --control-polcubes=False --offsets-method=None` |
| `tier1-nov2018-deepfields.cfg` | starts from an existing model | astrometry stage | `--offsets-method=None` |
| `tier1-rerun.cfg` | reruns from model, mask, cluster | hang in low-resolution stage | `--masking-rmsfacet=False` |
| `tier1-apr2021-galactic.cfg` | Galactic variant, `skip_di` | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-spectral_restored=False --control-polcubes=False --offsets-method=None` |
| `tier1-mar2024-MW.cfg` | phase-only, `dt_di=20` | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-spectral_restored=False --control-polcubes=False --offsets-method=None` |
| `tier1-mar2024-MW-lowdec.cfg` | same, low declination, `do_wide` | `NotImplementedError` before first image | `--image-do_wide=False` + above |
| `tier1-sep2024.cfg` | September 2024 config | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-polcubes=False` |
| `tier1-sep2024-NVSS.cfg` | plus NVSS bootstrap | `NotImplementedError` after `DDS0` | same |
| `tier1-sep2024-lowdec.cfg` | low declination, `do_wide` | `NotImplementedError` before first image | `--image-do_wide=False --control-bootstrap=False --control-polcubes=False` |
| `tier1-sep2024-MW.cfg` | phase-only, `dt_di=20` | `NotImplementedError` after `DDS0` | `--control-bootstrap=False --control-polcubes=False` |
| `tier1-sep2024-MW-lowdec.cfg` | same, low declination, `do_wide` | `NotImplementedError` before first image | `--image-do_wide=False --control-bootstrap=False --control-polcubes=False` |
| `lotss_mpi-no_low.cfg` | current branch LoTSS big config | runs to the end (validated) | — |
| `quality-example.cfg` | parset of `quality_pipeline.py` | handled by that script | — |

Notes:

- One obstacle hides another: `bootstrap=True` raises after `DDS0`, while
  `polcubes=True` raises only after the final image. Set all options of a row
  at once.
- Many parsets combine `rmsfacet=True` with `low_psf_arcsec=20` and hang in
  `get_rms_map3` (20 of 20 calls); add `--masking-rmsfacet=False` if the
  parset has both (all except `example.cfg`, `tier1-dec2017.cfg`,
  `tier1-apr2021-galactic.cfg`, `tier1-jul2018-MW.cfg`,
  `tier1-nov2018-deepfields.cfg`, `lotss_mpi-no_low.cfg` which comments
  `low_psf_arcsec` out, and `quality-example.cfg`).
- `--image-do_wide=False` changes low-declination science: off-field sources
  stay in the data.
- Parsets naming catalogues with `$$` need `DDF_PIPELINE_CATALOGS` and the
  files, because startup checks them even for disabled stages. Add
  `--bootstrap-catalogues=None`; to drop TGSS too, add
  `--masking-tgss=None` and `--masking-force_disable_extmask=True`.

## Shared values of the recent LoTSS parsets

`tier1-minimal`, `tier1-jul2018*`, `tier1-apr2021-galactic`,
`tier1-nov2018-deepfields`, `tier1-mar2024*` and `tier1-sep2024*` share:

| Option | Default | These parsets |
| --- | --- | --- |
| `data.mslist` | `None` | `mslist.txt` |
| `data.full_mslist` | `None` | `big-mslist.txt` |
| `solutions.NIterKF` | `[1,1,1,1,6,1,6]` | `[6,6,6,6,6,6,6]` |
| `solutions.normalize` | `['BLBased','BLBased','SumBLBased']` | `['None','None','None']` |
| `solutions.uvmin` | `None` | `0.1` |
| `masking.tgss` | `None` | `$$/TGSSADR1_7sigma_catalog.fits` |
| `masking.extended_size` | `None` | `2000` |
| `masking.thresholds` | `[15,10,10,5]` | `[15,5,5,5]` (or `50` everywhere in `tier1-jul2018-MW.cfg` and `tier1-apr2021-galactic.cfg`) |
| `control.clearcache` | `True` | `False` |
| `control.bootstrap` | `False` | `True` |

These values changed together on one simulated field cut final noise about 8×
against defaults (1.31 vs 10.05 mJy/beam); see [What the pipeline
does](../explanation/pipeline-stages.md#the-same-data-with-the-survey-values).
`clearcache=False` does not keep caches across starts
([Restart logic](../explanation/restart-logic.md)). `normalize=None` turns off
normalisation; smoothing replaces it.

## Each parset compared with defaults

The shared table above is not repeated. "No other difference" means only the
shared values.

### `example.cfg`

| Section: options | Default → value |
| --- | --- |
| `machine`: `NCPU_DDF=32` | `getcpus()` → 32 |
| `data`: `mslist=mslist.txt`, `full_mslist=big-mslist.txt` | `None` → names |
| `control`: `dryrun=True` | `False` → `True` |
| `bootstrap`: `catalogues=['cat1.fits','cat2.fits']` | `None` → list |

Stops at once because `cat1.fits` is missing; with catalogues present, a dry
run still writes columns to MSs.

### `lotss_mpi-no_low.cfg`

| Section: options | Default → value |
| --- | --- |
| `data`: `mslist=full_mslist=big-mslist.txt`, `colname=DATA` | `None/None/CORRECTED_DATA` → values |
| `image`: `imsize=10000`, `cellsize=3`, `flux_threshold=0.001`, `low_imsize=6000`, `low_robust=-0.25` | defaults → values (no `low_psf_arcsec`: low-res stage off) |
| `machine`: `NCPU_DDF=NCPU_killms=40` | `getcpus()` → 40 |
| `control`: `monitor_dir=.`, `clearcache=False`, `bootstrap=False`, `polcubes=False`, `stokesv=False`, `spectral_restored=False` | `None/True/False...` → values |
| `masking`: `thresholds=[15,5,5,5]`, `extended_size=2000`, `rmsfacet=True`, `force_disable_extmask=True`, `tgss=$$/TGSSADR1_7sigma_catalog.fits` | defaults → values |
| `bootstrap`: catalogues VLSS/WENSS, names, radii `[40,10]`, frequencies `[74e6,327e6]` | `None` → values |
| `solutions`: `NIterKF=[6]*7`, `normalize=None*3`, `uvmin=.1`, `dt_di=0.2`, `di_cal_mode="Scalar"` | defaults → values |
| `spectra.offsets.compression`: `do_dynspec=False`, `method=None`, `compress_*=False` | already defaults |

Used for the LoTSS big runs in [Run reports](../runs.md); it reaches the end.

### `mpi.cfg`

| Section: options | Default → value |
| --- | --- |
| `data`: `mslist=mslist.txt`, `full_mslist=big-mslist.txt`, `colname=DATA` | `None/None/CORRECTED_DATA` → values |
| `solutions`: shared + `dt_di=0.2` | |
| `image`: `low_imsize=6000`, `low_psf_arcsec=20.0`, `low_robust=-0.25` | `None/Nothing/ -0.2` → values |
| `masking`: shared + `rmsfacet=True` | `False` → `True` |
| `control`: `clearcache=False`, `bootstrap=True` | shared |
| `bootstrap`: catalogues VLSS/WENSS, names, radii, frequencies | `None` → values |
| ignored: `[mpi] ddf_nproc=2`, `[mpi] kms_nproc=2` (no `[mpi]` section in `option_list`) | | |

### `ska_low_sim.cfg`

| Section: options | Default → value |
| --- | --- |
| `machine`: `NCPU_DDF=NCPU_killms=96` | `getcpus()` → 96 |
| `data`: `mslist=mslist.txt`, `full_mslist=big-mslist.txt`, `colname=DATA` | → values |
| `image`: `flux_threshold=0.001`, `low_imsize=6000`, `low_psf_arcsec=20.0`, `low_robust=-0.25`, `BeamModel=EveryBeam`, `mask_from_mfs=True` (default shown explicitly) | defaults → values |
| `masking`: `thresholds=[15,5,5,5]`, `extended_size=2000`, `rmsfacet=True`, `force_disable_extmask=True`, `tgss=$$/...` | → values |
| `control`: `clearcache=False`, `bootstrap=False` etc. | shared |
| `bootstrap`: VLSS/WENSS catalogues, names, radii, frequencies | → values |
| `solutions`: `NIterKF=[6]*7`, `normalize=None*3`, `uvmin=.1`, `ThSolve=0.01`, `uvmin_very_slow=0.1`, `dt_di=0.2`, `di_cal_mode="Scalar"` | `0.0`, `0.5`, etc. → values |
| `spectra.offsets.compression`: disabled | defaults |

`ThSolve` and `uvmin_very_slow` are read only by `pipeline_noWriteCol.py`;
`di_cal_mode` keeps its quotes through the parser and the shell removes them.
Hangs in the low-resolution stage unless `--masking-rmsfacet=False`.

### `tier1-minimal.cfg`

Shared table + `data.colname=DATA`, `solutions.dt_di=0.2`,
`image.low_psf_arcsec=20.0`, `image.low_robust=-0.25`,
`image.low_imsize=6000`, `masking.rmsfacet=True`,
`bootstrap.catalogues=['$$/VLSS.fits','$$/wenss.fits']`,
`bootstrap.names=['VLSS','WENSS']`, `bootstrap.radii=[40,10]`,
`bootstrap.frequencies=[74e6,327e6]`, `control.bootstrap=True`;
`control.polcubes/stokesv/spectral_restored=False`, `spectra.do_dynspec=False`,
`offsets.method=None`, `compression.*=False` equal defaults. No other
difference. Stops after `DDS0` on bootstrap.

### `tier1.cfg`

| Section: options | Default → value |
| --- | --- |
| `data`: `mslist=mslist.txt`, `full_mslist=big-mslist.txt` | `None` → names |
| `solutions`: `NIterKF=[6]*7`, `normalize=None*3`, `uvmin=1.5` | shared except `1.5` |
| `image`: `low_psf_arcsec=20.0`, `low_robust=-0.25`, `low_imsize=6000` | `None/-0.2/None` → values |
| `masking`: `thresholds=[15,4,4,4]`, `tgss=$$/...`, `extended_size=2000`, `rmsfacet=True` | → values |
| `control`: `cache_dir=.`, `clearcache=False`, `bootstrap=True`, `spectral_restored=True`, `polcubes=True` | → values |
| `bootstrap`: VLSS/WENSS catalogues, names, radii, frequencies | `None` → values |
| `offsets.method=panstarrs` | `None` → value |
| ignored: `[solutions] auto_uvmin` | | |

### `tier1-dec2017.cfg`

Parser stops with `ValueError: Not a boolean: 100` (`smoothing=100`). Lines
naming absent options: `auto_uvmin`, `PowerSmooth`, `dt`, `final_dt`. Also
contains absolute author paths for catalogues and `nobar=True`; not portable.

### `tier1-feb2018.cfg` and `tier1-apr2018.cfg`

| Section: options | Default → value |
| --- | --- |
| `data`: `mslist=mslist.txt`, `full_mslist=big-mslist.txt`, `colname=DATA` | → values |
| `solutions`: `NIterKF=[1,1,1]`, `normalize=None*3`, `uvmin=0.1`, `dt_di=0.2` (`apr2018` also `ndir=90`) | defaults → values |
| `image`: `low_psf_arcsec=20.0`, `low_robust=-0.25`, `low_imsize=6000` (`apr2018` also `imsize=25000`) | → values |
| `masking`: `thresholds=[15,5,5,5]`, `tgss=$$/...`, `extended_size=2000`, `rmsfacet=True` | → values |
| `control`: `cache_dir=.`, `clearcache=False` | `None/True` → values |
| `bootstrap`: VLSS/WENSS catalogues, names, radii, frequencies | `None` → values |
| `offsets.method=panstarrs` | `None` → value |

Ignored names: `second_selfcal`, `auto_uvmin`, `powersmooth` (`apr2018` also
`nchansols_di`). `NIterKF` has three entries, code reads seven → `IndexError`
at `DIS1`.

### `tier1-jul2018.cfg`, `tier1-jul2018-NVSS.cfg`, `tier1-jul2018-lowdec.cfg`

Common (`jul2018` base): `image.low_psf_arcsec=20.0`, `low_robust=-0.25`,
`low_imsize=6000`; `masking.thresholds=[15,5,5,5]`, `tgss=$$/...`,
`extended_size=2000`, `rmsfacet=True`; `control.spectral_restored=True`,
`polcubes=True`, `stokesv=True`, `clearcache=False`; `bootstrap` VLSS/WENSS;
`compression.compress_polcubes=delete_compressed=compress_ms=True`;
`offsets.method=pslocal`; `spectra.do_dynspec=True`. Data lists/colname remain
defaults (`mslist.txt`, `big-mslist.txt`, `CORRECTED_DATA`).

- `NVSS`: adds NVSS (`groups=[1,2,2]`, `radii=[40,10,30]`,
  `frequencies=[74e6,327e6,1400e6]`, catalogue `$$/NVSS.fits`).
- `lowdec`: adds `do_wide=True`, `final_psf_arcsec=9.0`,
  `final_psf_minor_arcsec=8.0`, `final_psf_pa_deg=90.0`, and the NVSS set.

### `tier1-jul2018-MW.cfg`

`apply_sols=['P']*7`; `image` low-res values + `use_splitisland=True`;
`masking.thresholds=[50,50,50,50]`, `rmsfacet=False` (set explicitly),
`tgss`, `extended_size`; `control.skip_di=True`, `bootstrap=True`,
`spectral_restored=True`, `polcubes=True`, `stokesv=True`, `clearcache=False`;
`bootstrap` NVSS set including `groups`; `compression` three True;
`offsets.method=pslocal`; `spectra.do_dynspec=True`.

### `tier1-nov2018-deepfields.cfg`

| Section: options | Default → value |
| --- | --- |
| `solutions`: `NIterKF=[6]*7`, `normalize=None*3`, `uvmin=.1`, `dt_di=0.2` | → values |
| `image.clusterfile=path_to_my_best_run/image_dirin_SSD_m.npy.ClusterCat.npy` | `None` → placeholder |
| `masking`: `thresholds=[15,5,5,5]`, `tgss=$$/...`, `extended_size=2000`, `rmsfacet=True` | → values |
| `control`: `bootstrap=True`, `clearcache=False` | → values |
| `bootstrap`: VLSS/WENSS catalogues, names, radii, frequencies | → values |
| `compression`: `compress_polcubes=delete_compressed=compress_ms=True` | → True |
| `offsets.method=panstarrs` | `None` → value |
| `spectra.do_dynspec=True` | `False` → True |
| `inputmodel`: `basedicomodel=path_to_my_best_run/image_full_ampphase_di_m.NS`, `basemaskname=...NS.mask01.fits`, `baseimagename=...NS` | `None` → placeholders |

Replace the `path_to_my_best_run` placeholders. `bootstrap=True` is harmless
here because starting from `basedicomodel` skips the part of `main()` that
tests it.

### `tier1-rerun.cfg`

`data` `mslist`/`full_mslist`/`colname=DATA`; `solutions.NIterKF=[6]*7`,
`normalize=None*3`, `uvmin=.1`; `image.low_*` values + `clusterfile=
template/image_dirin_SSD_m.npy.ClusterCat.npy`; `masking` thresholds
`[15,5,5,5]`, `tgss=$$/...`, `extended_size=2000`, `rmsfacet=True`;
`control.clearcache=False`, `bootstrap=False`, `polcubes=False` etc.;
`bootstrap` VLSS/WENSS; `compression` all True; `inputmodel`:
`basedicomodel=template/image_full_ampphase_di_m.NS`,
`basemaskname=template/image_full_ampphase_di_m.NS.mask01.fits`,
`baseimagename=template/image_full_ampphase_di_m.NS.app.restored.fits`;
`spectra.do_dynspec=False`; `offsets` default. Expects a `template/` directory
and the TGSS/bootstrap catalogues to exist.

### `tier1-apr2021-galactic.cfg`

| Section: options | Default → value |
| --- | --- |
| `machine.NCPU_DDF=32` | `getcpus()` → 32 |
| `data.colname=DATA` | `CORRECTED_DATA` → DATA |
| `solutions`: `NIterKF=[6]*7`, `normalize=None*3`, `uvmin=.1`, `dt_di=0.2`, `apply_sols=['P']*7` | → values |
| `image.low_*` values + `use_splitisland=True` | → values |
| `masking.thresholds=[50,50,50,50]` (not shared `[15,5,5,5]`), `rmsfacet=False` (set explicitly), `tgss`, `extended_size` | → values |
| `control`: `bootstrap=True`, `spectral_restored=True`, `polcubes=True`, `stokesv=True`, `skip_di=True`, `clearcache=False` | → values |
| `bootstrap`: VLSS/WENSS (no NVSS), names, radii, frequencies | → values |
| `compression`: three True; `spectra.do_dynspec=True`; `offsets.method=pslocal` | → values |

### `tier1-mar2024-MW.cfg` and `tier1-mar2024-MW-lowdec.cfg`

Both: `solutions.dt_di=20.0`, `apply_sols=['P']*7`, `NIterKF=[6]*7`,
`normalize=None*3`, `uvmin=.1`; `image.low_*` values;
`masking.thresholds=[15,5,5,5]`, `low_threshold=5.0`, `tgss`,
`extended_size=2000`, `rmsfacet=True`; `control.bootstrap=True`,
`spectral_restored=True`, `polcubes=True`, `stokesv=True`, `clearcache=False`;
`bootstrap` NVSS set including `groups=[1,2,2]`; `compression` three True;
`offsets.method=pslocal`; `spectra.do_dynspec=True`.
`lowdec` adds `do_wide=True`, `final_psf_arcsec=9.0`,
`final_psf_minor_arcsec=8.0`, `final_psf_pa_deg=90.0`.

### `tier1-sep2024.cfg`, `-NVSS`, `-lowdec`, `-MW`, `-MW-lowdec`

All: `image.low_*` values; `masking.thresholds=[15,5,5,5]`,
`tgss=$$/...`, `extended_size=2000`, `rmsfacet=True`; `control.polcubes=True`,
`stokesv=True`, `bootstrap=True`, `clearcache=False`;
`bootstrap` catalogues VLSS/WENSS; `compression` three True;
`spectra.do_dynspec=True`; `solutions.NIterKF=[6]*7`, `normalize=None*3`,
`uvmin=.1`; `data` lists standard, `colname=CORRECTED_DATA`.

- `-NVSS`: adds NVSS (`groups=[1,2,2]`, radii `[40,10,30]`, frequency
  1400e6).
- `-lowdec`: adds `do_wide=True`, `final_psf_arcsec=9.0`,
  `final_psf_minor_arcsec=8.0`, `final_psf_pa_deg=90.0`, NVSS set.
- `-MW`: adds `solutions.dt_di=20.0`, `apply_sols=['P']*7`,
  `masking.low_threshold=5.0`, NVSS set. `spectral_restored` stays `False`,
  `method=None`, so it stops at bootstrap only (and `polcubes` after final if
  bootstrap off).
- `-MW-lowdec`: `-MW` + `do_wide=True`, final elliptical beam 9×8″ PA 90°.

## `quality-example.cfg`

Serves `quality_pipeline.py` (own option list in `utils/quality_parset.py`);
`pipeline.py` ignores all of it.

| Option | Default → value |
| --- | --- |
| `machine.NCPU` | `getcpus()` → 16 |
| `control.sfind_pixel_fraction` | `1.0` → 0.5 |
| `comparison_cats.list` | `None` → `['TGSS','FIRST','NVSS']` |
| `comparison_cats.filenames` | `None` → `['TGSSADR1_7sigma_catalog.fits','first_14dec17.fits','NVSS.fits']` |
| `comparison_cats.radii` | `None` → `[10,10,10]` |

Line `sfind = True` names no option of that list and is ignored.

## `all-sky-manual-regions.ds9.reg`

ds9 region file of hand-drawn polygons for `[masking] region`. No code reads
it by name.

## See also

- [Options](options.md)
- [What the pipeline does](../explanation/pipeline-stages.md)
- [LoTSS context](../explanation/lotss-context.md)
