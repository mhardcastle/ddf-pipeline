# Source layout

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

Map of ddf-pipeline 0.1.0 on `HackathonRennes_June26_Adastra_CI`. Paths start
at the repository root. Programs have entries in [Scripts](scripts.md);
*library* modules are imported.

## Root

| Path | What it is |
| --- | --- |
| `scripts/` | `pipeline.py`, `pipeline_noWriteCol.py`, programs |
| `utils/` | shared code and small tools |
| `others/` | survey database module and unused parset copy |
| `examples/` | example parsets, one region file |
| `install/` | `install_uv_adastra.sh`, `install_uv_jean_zay.sh`, `install_uv.sh`, `install_data_*.sh` |
| `slurm/` | `env.sh`, `adastra.slurm`, `jean-zay.slurm`, `jean-zay-big.slurm`, `adastra-stream.slurm` |
| `docs/` | this documentation (`README.md`, `how-to/`, `reference/`, `explanation/`, `machines/`, `legacy/`, figures, run reports) |
| `tests/` | 55 pytest unit tests and `data/` smoke references (`smoke_reference.json` historical astra 6-MS, `smoke_reference_june26.json`, `smoke_reference_lotss.json`) |
| `harness/` | `fundamentals/` pure-numpy known-answer tests; `synthetic/` gain injection/recovery |
| `misc/` | LoTSS pointing grids, `DDF.sh` template |
| `.github/workflows/ci.yml` | unit-test and compile CI (informative, no required check) |
| `pyproject.toml`, `uv.lock` | dependencies, installed commands, lock |
| `init_dev_venv.sh` | activates `.venv`, sets `PATH`/`PYTHONPATH`/thread limits |
| `ddf-py3.singularity` | Singularity recipe (Debian Bullseye) |
| `VERSIONS.md` | validated DDFacet/killMS commits |
| `README.md`, `LICENSE.md` | introduction and GNU GPL |

## How modules are found

Code mostly imports by bare name (`import auxcodes`). `pyproject.toml`
declares dev-mode dirs `.`, `./utils`, `./others`, `./scripts`, so an editable
install puts them on the path; a plain install fails with
`ModuleNotFoundError: No module named 'mpi_manager'`. `pipeline.py` also adds
its own directory and the root to `sys.path`. `DDF_LOCAL_DEV=1` selects
package imports (`utils.*`, `scripts.*`, `others.*`) and works in this branch;
the launchers set it.

## `scripts/`: driver, pipeline and tools

- Driver: `pipeline.py` (`ddf_image`, `ddf_shift`, `make_external_mask`,
  `clusterGA`, `make_mask`, `killms_data`, `mask_dicomodel`, `clearcache`,
  `full_clearcache`, `smooth_solutions`, `give_dt_dnu`, `check_imaging_weight`,
  `checkColName`, `summary`, `main`, `driver`), `pipeline_noWriteCol.py`
  (column-free streaming variant).
- MPI/platform: `kMS-MPI.py`, `testMPI.py`, `distribute_ms.py`,
  `pipeline_mpi.sh` (old broken draft), `ddf-pystage`, `sbatch_log`,
  `chunk_ms_time.py`.
- Steps: `make_mslists.py`, `remove_columns.py`, `redo_dppp_di.py`,
  `bootstrap.py`, `offsets.py`, `rerun_offsets.py`,
  `apply_astrometric_shifts.py`, `do_spectral_restored.py`, `do_polcubes.py`.
- Quality/comparison/products: `quality_pipeline.py`, `smoke_check.py`,
  `ms_quality.py`, `compare_products.py`, `compare_runs.py`, `compare_sols.py`,
  `perf_report.py`, `mosaic.py`, `mosaic_pointing.py`, `sourcefind.py`,
  `plot_source_cutouts.py`, `make_subim.py`, `convolve.py`,
  `make_facet_noise.py`, `find-bad-facets.py`, `analyse_logs.py`,
  `plot_dir_pos.py`, `scaling_matrix.sh`.
- Data/extraction: `download.py`, `download_field.py`, `unpack.py`,
  `average.py`, `SplitInFreq.py`, `archivems.py`, `archivems.sh`,
  `compress_all_ms.py`, `cleanup.sh`, `repackage_dataset.sh`, `extraction.py`,
  `run_extraction_pipeline.py`, `sub-sources-outside-region.py`,
  `runwsclean.py`, `run_selfcal_pipeline.py`,
  `align-extrationimage-fluxes.py`, `run_full_field_reprocessing_pipeline.py`,
  `run_smooth_again.py` (does not parse), `simulation-pipeline.py` (does not
  parse), `generate_ms_set_simms.py`, `add_phased_array.py`, `install.sh`,
  `pull_ddfpipeline.sh`, `ctop`.

Not reachable in a normal run: `make_model`, `subtract_data`, `cubical_data`,
`run_standalone`, `compress_fits`, `ingest_dynspec`, `subtractOuterSquare`.

## `utils/`

- Core: `parset.py` (`option_list`), `options.py` (parser), `auxcodes.py`
  (`run`, `run_serial`, `report`, `warn`, `die`, `separator`, `Catcher`,
  `MSList`, image/region helpers), `pipeline_logging.py` (`run_log`),
  `mpi_manager.py` (`MSSet`, `mpi_manager`, `callParallel`, scp helpers),
  `pernode.py` (`per_node_config`, `node_mslist_dict`), `startup_checks.py`
  (MS list validation), `getcpus.py`, `termsize.py`, `pipeline_version.py`.
- Masks/catalogues: `modify_mask.py`, `make_extended_mask.py` (and `get_rms`,
  `get_rms_map3` which can hang), `get_cat.py`, `download_file.py`,
  `hextile.py`, `facet_offsets.py`, `find_compact.py`,
  `find_bright_offset_sources.py`, `histmsamp.py`.
- Bootstrap/archive: `make_fitting_product.py`, `fitting_factors.py`,
  `find_outliers.py`, `plot_factors.py`, `remove_bootstrap.py`.
- Quality/mosaic: `quality_parset.py`, `quality_make_plots.py`,
  `crossmatch_utils.py`, `dr_checker.py`, `fit_sourcecounts.py`,
  `bad_pix_filter.py`, `reproj_test.py`, `find_mosaic_pointings.py`.
- Solutions/data: `fixsymlinks.py`, `smoothsols.py`, `plotsols_mslist.py`,
  `cent-rms.py`, `reprocessing_utils.py`, `rclone.py`, `sdr_wrapper.py`.

## `others/` and `examples/`

`others/surveys_db.py` is the LoTSS database interface (idle without
`DDF_PIPELINE_DATABASE`); `others/DefaultParset.cfg` is an unread copy.
`pipeline.py` reads installed packages' default parsets through
`DDFacet.Parset`/`killMS.Parset`. `examples/` holds parsets and
`all-sky-manual-regions.ds9.reg` ([Example parsets](example-parsets.md)).

## `misc/`

`DDF.sh` (template of `init.sh`), `LoTSS_grid_hba_progress.txt` (3,168 LoTSS
pointings), `DR2-pointings.txt` (384 pointings).

## See also

[Source tour](../how-to/develop/source-tour.md), [Scripts](scripts.md),
[Options](options.md).
