# Scripts

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

Programs a person runs in `scripts/` and `utils/`. States: **Runs** (run on
real input), **Starts** (reacts to arguments, not run on real input), **Needs**
(stops at import/start for the named reason), **Broken**. Only `argparse`
programs answer `-h`; `download.py -h` tries to download a field `-h`.

## Installed commands

`pyproject.toml` installs ten: `pipeline.py`, `make_mslists.py`,
`remove_columns.py`, `bootstrap.py`, `apply-astrometric-shifts.py`,
`analyse_logs.py`, `average.py`, `SplitInFreq.py`, `compress_all_ms.py`,
`runwsclean.py`. Everything else is a file: run by path or put `scripts/` on
`PATH`. `pipeline.py` starts `offsets.py` and `archivems.sh` by name, so
`scripts/` must be on `PATH`; `init_dev_venv.sh` and `slurm/env.sh` add it.
`apply-astrometric-shifts.py` has a hyphen in the command, underscore in the
file name.

Undeclared Python packages used by helpers: `requests` (`get_cat.py` for
`method`, `offsets.py`, `download*.py`, `extraction.py`,
`sub-sources-outside-region.py`, `run_full_field_reprocessing_pipeline.py`,
`rerun_offsets.py`, `sdr_wrapper.py`); `astropy_healpix` (`get_cat.py`
`pslocal`); `astroquery` (`wise`); `lxml` (`download*.py`); `radio_beam`
(`convolve.py`, `make_facet_noise.py`, `mosaic.py`); `reproject`
(`mosaic*.py`, `reproj_test.py`, needs 0.14.1; 0.21.0 breaks `mosaic.py` import
with `cannot import name '_reproject_full'`); `photutils` (`sourcefind.py`,
`mosaic_pointing.py`); `losoto`, `aplpy` (`runwsclean.py`), `scikit-learn`
(`align-extrationimage-fluxes.py`). `db_utils` and `upload` come from
`lotss-hba-survey`. External programs: `DP3`, `makesourcedb`, `wsclean`,
`aoflagger`, `rclone`, `ada`, `fpack`, `wget`, `rsync`, `scp`, `ssh`, `qsub`.

## The driver

### `pipeline.py`

```text
pipeline.py <parset>... [--<section>-<option>=<value>]...
```

Installed. **Runs.** No argument prints every option and exits 1
([Options](options.md)).

| Exit status | Meaning |
| --- | --- |
| 0 | end of `main()` |
| 1 | error, failed command, `SIGUSR1` stop, or option list |
| 2 | `exitafter` stop, unknown command-line option, or startup `Configuration error` |
| 3 | `full_mslist` is `None` at the full-list switch |
| 4 | `basedicomodel` set and `clusterfile`, `baseimagename` or `basemaskname` missing |

### `pipeline_noWriteCol.py`

```text
python scripts/pipeline_noWriteCol.py <parset>... [--<section>-<option>=<value>]...
```

Not installed. **Runs** to `image_ampphase1` on the streaming test set
([ddf-stream](../ddf-stream.md)). Column-free: `IMAGING_WEIGHT.zarr`, on-the-fly
corrections (`--Data-ApplyJonesCorr`), zarr solutions. Reads `light_io`,
`mask_from_mfs`, `ThSolve`, `kms_serial_chunk_load`, `box_size`.

### MPI and streaming helpers

- `pipeline_mpi.sh <parset>|Clean` — not installed, **Broken** (old
  `mpi4py.futures` wrapper, `ifconfig`, `@N` passed to `mpirun`). Use
  `pipeline.py` under `srun`/`mpirun` or the SLURM launchers.
- `testMPI.py` (`mpirun -np <n> python scripts/testMPI.py`) — **Broken**:
  `mpi_manager` called with 3 arguments instead of 4.
- `kMS-MPI.py --KMDir <dir> --MSTESTDir <dir> --Container <name> --CPath <path> [kMS options]`
  — **Starts** as a draft; answers `-h`; runs one `kMS.py` per MS through
  `MPIPoolExecutor` in Singularity, but every job has `dry_run=True`.
- `distribute_ms.py <hostlist> <location>` — **Starts** (needs arguments);
  copies MSs with `rsync` and writes `dist_mslist.txt`, `dist_big-mslist.txt`.
- `chunk_ms_time.py <mslist> --nMS <n> [--overwrite] [--deep] [--dry-run] [--link-subtables]`
  — **Starts** (casacore); splits each MS into `<MS>.tChunk_<i>.ms` and writes
  `<mslist>.chunked.txt`. Default reference tables; `--deep` copies data;
  `--link-subtables` links original subtables for tools opening `<ms>/SUBTABLE`.
- `ddf-pystage build [tar]|check|ensure|run CMD [ARGS]|status|clean` —
  **Starts**; stages Python stack to node-local disk, strips source paths from
  `PATH`/`PYTHONPATH`/`LD_LIBRARY_PATH`. Env `DDF_PYSTAGE`, `DDF_PYSTAGE_TAR`,
  `DDF_PYSTAGE_LOCALDIR`, `DDF_PYSTAGE_QUICKCHECK`.
- `sbatch_log [--no-build] <sbatch_file> [sbatch args...]` — **Starts** (SLURM);
  rebuilds `ddf-pystage` tar if the job uses it, submits, follows its log.

## Before a run

### `make_mslists.py [force]`

Installed. **Runs.** Reads `*.ms` (lower case), keeps MSs with <80 % flagged
and the same channel count as the first; writes `big-mslist.txt` (all) and
`mslist.txt` (every fourth from the third, per observation). <18 MSs prints
`Too few MS found...`, writes nothing, exits 0; `force` writes anyway. <3 MSs
gives empty `mslist.txt`.

### `remove_columns.py <mslist-or-ms>`

Installed. **Runs.** Removes `SCALED_DATA`, `PREDICT_DATA`, `DD_PREDICT`,
`DATA_DI_CORRECTED`, `DATA_DI_CORRECTED_SCALED`, `DATA_SCALED`,
`CORRECTED_SCALED`, `CORRECTED_DATA_SCALED`, `DATA_SUB`, `IMAGING_WEIGHT` and
store `IMAGING_WEIGHT.zarr`. Argument: list file or name ending `.ms`.

### `redo_dppp_di.py <parset>...`

Not installed. **Needs** `wget`, `makesourcedb`, `DP3`. Used by `redo_DI`:
downloads sky model (`GSM` or `TGSS`), DP3 phase calibration per MS of
`full_mslist` into `CORRECTED_DATA`; runs programs through `os.system`
ignoring status; reads `LOFAR_TARGET` from first MS.

### `utils/remove_bootstrap.py <mslist> <column>`; `average.py`; `SplitInFreq.py <ms>`

`remove_bootstrap.py` not installed, **Starts**; removes one column per MS.
`average.py` installed, **Starts**: for each `*.pre-cal.ms`, DP3 average by 2
in frequency and time into `*.ave.ms`. `SplitInFreq.py` installed, **Needs**
DP3: splits one MS into 20 in frequency (`<ms>.chunk000.ms`, ...).

### Downloads: `download.py <name>`; `download_field.py [--force] [--no_update] [--use_http] [--macaroons <file>...] <field>`; `unpack.py`

Not installed. `download.py` **Needs** `requests`, `lxml`, storage account;
downloads into `<name>`, exits 0 even on failure. `download_field.py` **Needs**
`requests`, database, macaroons; answers `-h`. `unpack.py` **Starts**: unpacks
`*.tar(.gz)` and moves MSs up; `Cannot find files to unpack` if none.

### Simulation helpers

`add_phased_array.py <ms>... --tm <dir> [--overwrite]` — **Starts**, answers
`-h`; adds a `PHASED_ARRAY` table to MSs from element positions in a telescope
model directory.

`generate_ms_set_simms.py --nMS <n> --f0 <hz> --f1 <hz> --dT <s> --telescope <path> [options]`
— **Starts**, answers `-h`; makes empty MSs with `simms`. Options: `--df 1e5`
(Hz), `--dt`/`--num-time-steps` (give one), `--pos-type`, `--tel-name`,
`--lon-lat` (read from telescope directory if unset), `--dish-diam 87.0`,
`--coords`, `--ra-deg 170.0 --dec-deg -10.0`, `--date UTC,2025/3/31`,
`--start-utc 00:00:00`, `--stokes "XX XY YX YY"`, `--feed "perfect X Y"`,
`--outdir ms_output`, `--ms-prefix chunk`, `--ms-list ms_list.txt`,
`--task-id $SLURM_PROCID`, `--num-tasks $SLURM_NTASKS`, `--n-stations`,
`--station-seed 42`, `--plot`, `--plot-save`, `--dry-run`. `--telescope`
accepts a telescope model directory, `simms` text file or CASA table.

## After a run

- `analyse_logs.py` (installed, **Runs**): sums step times from `logs/`, draws
  a pie chart (set `MPLBACKEND=Agg`); see [Logs](logs.md).
- `quality_pipeline.py <parset>...` (not installed, **Starts**): no argument
  prints options from `utils/quality_parset.py` (exit 1). PyBDSF sources,
  catalogue matching, plots, noise, dynamic range, flux ratios; needs
  `DDF_PIPELINE_CATALOGS` and `image_full_ampphase_di_m.NS.tessel.reg`
  ([Check the quality](../how-to/quality-checks.md)).
- `smoke_check.py <run_dir> [--reference <json>]` (not installed, **Starts**):
  checks artefacts, scans logs for `Traceback`, compares image `mean`, `std`,
  `p1`, `p99`, `max` with tolerances (optional `tolerance_abs` floor). Prints
  PASS/FAIL, exit 0/1. Default reference `tests/data/smoke_reference.json`;
  launchers use the June26/LoTSS references.
- `ms_quality.py <ms_or_dir> [--colname COL] [--model-col COL] [--sols GLOB] [--out PATH] [--tolerance PATH]`
  (not installed, **Starts**): MS metrics (residual RMS, flags, weights,
  model-data, per-antenna solution amplitude/phase/coverage). Auto-detects
  `DATA_DI_CORRECTED`, `CORRECTED_DATA`, `DATA_SUB`, `SCALED_DATA`; model
  `DD_PREDICT`/`MODEL_DATA`/`PREDICT_DATA`. Exits 1 on missing column or
  tolerance failure, 2 on usage/IO error ([Quality control](../quality-control.md)).
- `compare_products.py A B [--rtol 1e-6] [--atol 0]` / `stats A`;
  `compare_runs.py manifest DIR OUT [--exclude PAT,PAT]` / `compare A B`;
  `compare_sols.py A B [--tol 0.05] [--tol-pos 1e-3]` (all not installed,
  **Start**, numpy/astropy): compare array products, hashed run manifests
  (exclude e.g. `DDF_monitor*,DDF_register*,DDF_io_monitor*`), solution sets
  (up to degeneracy and direction order).
- `perf_report.py -j <jobids> [--cpus-per-node 40] [--json] ...` or
  `--from-csv <scaling.csv>` (not installed, **Starts**): SLURM `sacct` report
  (time, CPU efficiency, memory, energy); default 40 cpus/node (Jean Zay; 192
  on Adastra); `--json` gives the [Run reports](../runs.md) row.
- `offsets.py <parset>...` (not installed, **Needs** `requests`, many
  sources): fits facet offsets, writes `<method>-facet_offsets.fits`; does not
  write `facet-offset.txt`, so the pipeline shift fails. `rerun_offsets.py`
  (**Needs** `requests`, `.int.restored.fits`) re-fits with `pslocal`, `mcmc`,
  1.5″ cells. `apply-astrometric-shifts.py` (installed, **Needs**
  `pslocal-facet_offsets.fits`/`.npy`, final image, region) shifts facets and
  writes `image_full_ampphase_di_m.NS_newshift.app.restored.fits`.
- Image helpers: `make_subim.py <fits> <size> <ra> <dec>` (**Starts**, writes
  `cutout.fits`); `convolve.py <fits> <resolution>` (**Needs** `radio_beam`);
  `make_facet_noise.py <directory>` (**Needs** `radio_beam`; needs declination
  in directory name); `find-bad-facets.py` (**Needs** low-res images, mask,
  offsets; writes `Badfacets.txt`, `Facet_statistics.fits`, blanked image);
  `plot_source_cutouts.py <region.reg> [images...] [-o cutouts.png] [--dir .] [--suffix .app.restored.fits]`
  (**Starts**, many scale/tessel options, see `--help`); `plot_dir_pos.py
  <directory>...` (**Starts**, needs display); `utils/cent-rms.py <fits>...`
  (**Starts**).
- `sourcefind.py --intfile <fits> [--appfile <fits>] [--prefix mosaic] [--simple]`
  (**Needs** `photutils`, answers `-h`; `--simple` single pass).
- `mosaic.py --directories <dir>... [options]` (**Needs** `reproject` not
  0.21.0, `radio_beam`). Options: `--rootname`, `--beamcut 0.3`,
  `--convolve None`, `--band None`, `--exact`, `--save/--load`, `--noise`,
  `--scale`, `--use_shifted`, `--apply_shift`, `--facet_only`, `--no_write`,
  `--find_noise`, `--read_noise`, `--use_badfacet`, `--do_lowres`, `--do_vlow`,
  `--do_wsclean`, `--do_stokesV`, `--astromap_blank`, `--load_layout`
  ([Make a mosaic](../how-to/mosaics.md)).
- `mosaic_pointing.py <pointing> --directories <dir>... [options]` (**Needs**
  `reproject`, `photutils`, database). Options: `--astromap_blank 0.5`,
  `--beamcut 0.3`, `--band`, `--no-check`, `--no-highres`, `--no_bdsf`,
  `--do-lowres`, `--do-wsclean`, `--do-vlow`, `--do-stokesV`,
  `--record-checksum`, `--do_scaling`, `--save-header`, `--apply-shift`,
  `--ignorepointings`, `--ignore_field`.

## Bootstrap, archives and cleanup

- `bootstrap.py <parset>...` — installed, **Broken**: `pipeline.py` raises
  `NotImplementedError` before running it; as command it stops with
  `ImportError: cannot import name 'ddf_image' from 'pipeline'`, by path with
  `TypeError: mpi_manager.__init__() missing 1 required positional argument:
  'MainNode'`.
- `archivems.py [-m big-mslist.txt] [-c DATA_DI_CORRECTED] [--inmsdir] [--skipimweights] [--preserve]`
  — not installed, **Needs** `DP3`/Dysco, answers `-h`; copies one column into
  `<ms>.archive`. `archivems.sh <directory> [<column>]` **Needs** `DDF_DIR`.
- `compress_all_ms.py` — installed, **Needs** database (`~/.surveys`) and
  `qsub`; submits compression jobs for one site.
- `cleanup.sh` — not installed, **Starts**; **deletes run products** without
  asking (moves two old-named images to `old/`, deletes `image_*`, `logs/`,
  `*.ddfcache`, `SOLSDIR/`, masks, solutions, columns via
  `remove_columns.py big-mslist.txt`, `CleanSHM.py`, monitor CSVs in
  `$DDF_MONITOR_DIR`/`$HOME`). Keeps parsets, lists, MSs.
- `repackage_dataset.sh <archive.tgz> [dest.tgz]` — **Runs**: extracts, removes
  `table.lock` files (keeping `table.f0/f1/f0i/f1i`), re-tars (default
  `Sim.tgz` → `Sim_clean.tgz`), prints SHA256.

## Extraction and target self-calibration

| Script | Usage | State / notes |
| --- | --- | --- |
| `extraction.py` | `[<sub-sources options>] <target> [<size>] [<ra> <dec>]` | **Needs** `db_utils`, `requests`, survey data; fields within 2.2°, downloads, extracts |
| `run_extraction_pipeline.py` | `[<target> <field>]` | **Needs** `db_utils`, database |
| `sub-sources-outside-region.py` | `-b <region> [options]` | **Needs** `requests`, `DDF_DIR`, `DP3`, finished run; answers `-h` |
| `runwsclean.py` | `-i <name> [-b <region> \| --imsize <n>] [options] <ms>...` | Installed; **Needs** `losoto`, `aplpy`, `wsclean`, `DP3` |
| `run_selfcal_pipeline.py` | none | **Needs** `db_utils`, database, `RCLONE_CONFIG_DIR`, `SELFCAL_CONFIG_DIR` |
| `align-extrationimage-fluxes.py` | `<fits> <catalogue> <region> [--fieldname LoTSS-DR2] [--nodatabase] [--fieldfactor]` | **Needs** `scikit-learn`; answers `-h` |

`sub-sources-outside-region.py` options: `-m/--mslist big-mslist.txt`,
`-c/--column DATA`, `-f/--freqavg 4`, `-t/--timeavg 2`, `-n/--ncpu`,
`-p/--prefixname object`, `--adjustboxrotation True`, `--nodysco`, `--split`,
`--aoflaggerbefore/after`, `--maxamplitude 1e6`, `--uselowres` (help text says
the opposite), `--noconcat`, `--nophaseshift`, `--onlyPredict`,
`--AlsoMakeResidualImage`, `--keeplongbaselines`, `--h5sols`,
`--h5solstring`, `--DDESolutions-DDSols`, `--clustercat`, `--chunkhours 9.0`,
`--dicomask`, `--indico`, `--nofixsym`, `--nopredict`,
`--onlyuseweightspectrum`, `--HMPmodelfits`, `--nosubtract`,
`--overwriteoutput`, `--useHMP`.

`runwsclean.py` options: `-b/--boxfile`, `--fitsmask`, `--H5sols solsgrid`,
`--imsize`, `-n/--niter 15000`, `--robust -0.5`, `--channelsout 6`,
`-u/--uvmin 350.0` (wavelengths), `--no-tec`, `--multiscale`,
`--pixelscale 1.5`, `--idg`, `--no-beamcor`, `--start 0`, `--stop 10`,
`--no-smoothcal`, `--maskthreshold 5`, `--ncpu`.

## Reprocessing, simulation and site tools

- `run_full_field_reprocessing_pipeline.py [options]` — **Needs** `requests`,
  database; answers `-h`; options `--StokesV`, `--FullSub`, `--HighPol`,
  `--Dynspec`, `--DoResidVisIm`, `--DownloadOnly`, `--Field`, `--ObsID`,
  `--Parset`, `--NoDBSync 0`.
- `run_smooth_again.py --field <name>` — **Broken**: `TabError`.
- `simulation-pipeline.py -f <field> -m <model> -r <realmap>` — **Broken**:
  `TabError` and Python 2 prints.
- `ctop [<partition>] [<seconds>]` — **Needs** SLURM; default partition
  `genoa`, 5 s refresh.
- `scaling_matrix.sh` — node-count pairs on the simulated dataset; env
  `SIM_PRISTINE`, `SCALING_ROOT`, `NODES="3 6 12"`, `TIME`, `CFG`, `LAUNCHER`,
  `MONITOR`, `CLUSTERFILE`, `EXCLUDE`; writes `scaling.csv`.
- `install.sh` (writes `init.sh` from `misc/DDF.sh`) and `pull_ddfpipeline.sh`
  (**Needs** `DDF_DIR` and Git trees) — legacy/site helpers.

## Small programs in `utils/`

None installed; several use one person's paths or file names.

| Program | Arguments | Does |
| --- | --- | --- |
| `options.py` | `<parset>...` | prints options dictionary |
| `pipeline_version.py` | none | prints version |
| `pipeline_logging.py` | `<log> <command>...` | runs a command with logging |
| `get_cat.py` | `<method>` | downloads catalogue (`requests`) |
| `download_file.py` | `<url> <file>` | download with retries |
| `modify_mask.py` | `<in> <out> <table> <radius> [<save>]` | adds catalogue sources to mask |
| `make_extended_mask.py` | `<low> <template> <size> <rms> <rmsfacet> <region>` | extended mask, prefix `test-` |
| `histmsamp.py` | `<mslist> <image-root>` | amplitude histogram (display) |
| `bad_pix_filter.py` | `<fits>...` | blanks bad pixels |
| `fitting_factors.py`, `find_outliers.py` | `<iteration> [<name>]` | bootstrap fits/outliers |
| `find_mosaic_pointings.py` | `<pointing>` | lists pointings (database) |
| `smoothsols.py` | `--MSName <ms> --SolsFile <name> [--WSize 53] [--Order 2] [--Plot False]` | Savitzky-Golay smoothing |
| `fixsymlinks.py` | none | repairs `DDS3_full` links in cwd |
| `find_bright_offset_sources.py` | none | writes `brightlist.csv` |
| `mpi_manager.py` | none | runs `testParallel()` |
| `plot_factors.py` | `<iteration> [<name>]` | plots bootstrap factors |
| `plotsols_mslist.py` | `<mslist>` | plots station scale factor (needs `gu.npy`) |

Test-like `__main__` blocks: `fit_sourcecounts.py`, `hextile.py`,
`crossmatch_utils.py`, `dr_checker.py`, `make_fitting_product.py`,
`quality_make_plots.py`, `termsize.py`.

## See also

[Options](options.md), [Source layout](source-layout.md),
[Environment variables](environment-variables.md), [Install
ddf-pipeline](../how-to/install.md).
