---
type: operations
title: Operational and science utility scripts
description: Guide to ddf-pipeline scripts for data preparation, mosaics, catalogues, target extraction, spectral and polarisation products, archiving and reproducibility workflows.
tags: [scripts, operations, mosaics, extraction, catalogues, spectral]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-7b6497d9263630177816ec14
    resource: repo://docs/how-to/catalogues.md
  - id: openwiki-source-67d263ee2b582537e024e329
    resource: repo://docs/how-to/extract-a-target.md
  - id: openwiki-source-a16118a6449464b6e4be9759
    resource: repo://docs/how-to/mosaics.md
  - id: openwiki-source-53ebc28f14a5b54ac26e83b4
    resource: repo://docs/how-to/spectral-and-polarisation.md
  - id: openwiki-source-f11b6141cbbf2f952e0ee8eb
    resource: repo://docs/reference/scripts.md
  - id: openwiki-source-05ccef8d4cf1698187f20464
    resource: repo://pyproject.toml
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Operational and science utility scripts

Most programs live as files under `scripts/` or `utils/`. Only ten are installed as console commands by `pyproject.toml` (`pipeline.py`, `make_mslists.py`, `remove_columns.py`, `bootstrap.py`, `apply-astrometric-shifts.py`, `analyse_logs.py`, `average.py`, `SplitInFreq.py`, `compress_all_ms.py`, `runwsclean.py`); the rest must be called by path or have `scripts/` on `PATH` ([docs/reference/scripts.md](../docs/reference/scripts.md#L10-L32), [pyproject.toml](../pyproject.toml#L47-L75)). Several helpers require optional packages or external programs (`requests`, `astropy_healpix`, `astroquery`, `lxml`, `radio_beam`, `reproject==0.14.1`, `photutils`, `losoto`, `aplpy`, `scikit-learn`; `DP3`, `makesourcedb`, `wsclean`, `aoflagger`, `rclone`, `ada`, `fpack`, `wget`, `rsync`, `scp`, `ssh`, `qsub`) ([docs/reference/scripts.md](../docs/reference/scripts.md#L21-L32)).

## Data preparation and run maintenance

- `make_mslists.py [force]` builds `mslist.txt` and `big-mslist.txt` from `*.ms`; `remove_columns.py <mslist-or-ms>` removes pipeline-added columns; `average.py` and `SplitInFreq.py` use DP3 to average or split MSs ([docs/reference/scripts.md](../docs/reference/scripts.md#L89-L116)).
- `download.py <name>`, `download_field.py` and `unpack.py` fetch/unpack LoTSS archive data; `add_phased_array.py` and `generate_ms_set_simms.py` prepare simulated or phased-array MSs; `chunk_ms_time.py` splits long MSs into time chunks ([docs/reference/scripts.md](../docs/reference/scripts.md#L118-L140)).
- `scripts/repackage_dataset.sh` re-archives a dataset while removing stale `table.lock` files and printing its SHA256 ([docs/reference/scripts.md](../docs/reference/scripts.md#L221-L223)).
- `scripts/cleanup.sh`, `remove_columns.py` and `archivems.py` implement cleanup, column removal and Dysco MS archiving; see [Data preparation, outputs and run directories](data-and-products.md).

## Mosaics and source finding

`scripts/mosaic.py` combines finished runs for overlapping pointings. It reads each directory's `image_full_ampphase_di_m.NS.int.restored.fits` and `image_full_ampphase_di_m.NS.app.restored.fits` to derive the station beam, weights pointings by beam and inverse noise squared, reprojects onto a common frame and writes `mosaic.fits`, `mosaic-weights.fits` and `mosaic-header.pickle` ([docs/how-to/mosaics.md](../docs/how-to/mosaics.md#L5-L70)). It requires `reproject==0.14.1` (newer 0.21.0 fails on import) and `radio-beam`; key options include `--noise` or `--find_noise` for per-pointing noise, `--scale` for flux-scale corrections, `--do_lowres`, `--convolve`, `--save`/`--load`, `--read_noise` and `--apply_shift` ([docs/how-to/mosaics.md](../docs/how-to/mosaics.md#L19-L80)).

`mosaic_pointing.py` adds survey-database pointing discovery, header creation and source finding for survey pointings; `sourcefind.py` runs tiered PyBDSF source finding on a mosaic ([docs/how-to/mosaics.md](../docs/how-to/mosaics.md#L92-L99), [docs/reference/scripts.md](../docs/reference/scripts.md#L188-L202)).

## Catalogues, masks and astrometry

Catalogue files are referenced either by absolute path or through `$$`, which expands to `DDF_PIPELINE_CATALOGS` in `[masking] tgss` and `[bootstrap] catalogues`; `pipeline.py` checks that every named file exists at startup even when the stage is disabled ([docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L31-L57)). Without TGSS set `[masking] tgss=None` and `force_disable_extmask=True`, otherwise an empty `external_mask.fits` stops DDFacet ([docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L59-L76)).

Bootstrap flux scaling is not available on this branch (`bootstrap=True` raises `NotImplementedError` after the first DD calibration), and the `[offsets] method` route ends in failure because `offsets.py` does not write `facet-offset.txt` ([docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L78-L130)). The documented manual workflow uses `utils/get_cat.py`, `scripts/offsets.py` and `apply-astrometric-shifts.py`; `redo_DI=True` needs DP3/makesourcedb and is off by default ([docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L100-L138)). The optional LoTSS database is enabled by `DDF_PIPELINE_DATABASE` and reads credentials from `~/.surveys` ([docs/how-to/catalogues.md](../docs/how-to/catalogues.md#L140-L147)).

## Target extraction and follow-up self-calibration

Extraction subtracts everything outside a box around a target, shifts the phase centre and averages the data into one MS per observation. It requires large-memory multi-core resources plus DDFacet, killMS, DP3, WSClean, `losoto`, `aplpy`, LOFARBeam and `lotss-hba-survey` (`db_utils`) on `PYTHONPATH`; `DDF_DIR` must name a directory holding `DDFacet/` ([docs/how-to/extract-a-target.md](../docs/how-to/extract-a-target.md#L11-L43)).

`extraction.py <target> [<size>] [<ra> <dec>]` finds the target, selects finished survey fields within 2.2°, downloads products and compressed MSs, runs `sub-sources-outside-region.py`, and moves the extracted MSs (`.dysco.sub.shift.avg.weights.ms.archive*`) to the target directory ([docs/how-to/extract-a-target.md](../docs/how-to/extract-a-target.md#L45-L88)). `runwsclean.py -b <region> -i <name> <ms>...` alternates WSClean imaging with DP3 phase/amplitude self-calibration cycles 0–9 and writes the final `<name>_9-MFS-image.fits`; `align-extrationimage-fluxes.py` compares extracted-image fluxes with the DR2 catalogue ([docs/how-to/extract-a-target.md](../docs/how-to/extract-a-target.md#L90-L110), [docs/reference/scripts.md](../docs/reference/scripts.md#L225-L251)). `sub-sources-outside-region.py` also works in any pipeline run directory with final products but expects `summary.txt`, which this branch does not produce by default ([docs/how-to/extract-a-target.md](../docs/how-to/extract-a-target.md#L112-L130)).

## Spectral and polarisation products

The pipeline options `[control] spectral_restored` and `[control] polcubes` raise `NotImplementedError` after the final image, while `stokesv` and `do_dynspec` are never reached ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L14-L25)). Products can be made by hand with `DDF.py` starting from the final image parset `image_full_ampphase_di_m.NS.parset` ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L27-L56)):

- **Band images:** pass `--Data-MS=<band list> --Deconv-MaxMajorIter=0 --Predict-ColName=None` and fresh cache options; check and set `CRVAL4`/`RESTFRQ` in the headers afterwards ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L33-L74)).
- **Stokes V:** use `--RIME-PolMode=IV --Output-Mode=Dirty` with no init model, output mask or auto mask ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L76-L91)).
- **Stokes Q/U cubes:** use `--RIME-PolMode=IQU --Output-Mode=Dirty --Output-Cubes=dD --Freq-NBand=<channels>` with channel selection to keep frequency dependence; `scripts/do_polcubes.py` stacks cubes across frequencies ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L93-L126)).

Dynamic spectra require the separate DynSpecMS package and are untested ([docs/how-to/spectral-and-polarisation.md](../docs/how-to/spectral-and-polarisation.md#L128-L134)).

## Smoothing, links and utility helpers

`utils/smoothsols.py` performs standalone Savitzky–Golay smoothing; `utils/fixsymlinks.py` repairs `DDS3_full` links in the current directory; `utils/options.py`, `utils/get_cat.py`, `utils/modify_mask.py`, `utils/make_extended_mask.py` and plotting/diagnostic helpers are runnable files under `utils/` ([docs/reference/scripts.md](../docs/reference/scripts.md#L270-L292)). Performance, quality and comparison tools are covered in [MPI, CPU allocation and scaling](mpi-and-scaling.md) and [Quality control, tests and validation](quality-and-testing.md); `analyse_logs.py` summarises log timings ([docs/reference/logs.md](../docs/reference/logs.md#L109-L140)).
