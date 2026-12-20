# Environment variables

*[All reference pages](README.md) · [ddf-pipeline](../README.md)*

Every environment variable read or set by ddf-pipeline in `scripts/`, `utils/`,
`others/`, `install/`, `slurm/` and its shell scripts. "Required" here means
the named program fails without it.

## Variables a run may need

| Variable | Read by | Effect | Required? |
| --- | --- | --- | --- |
| `DDF_PIPELINE_CATALOGS` | `pipeline.py`, `bootstrap.py`, `quality_pipeline.py`, `slurm/env.sh` | Directory replacing `$$` in `tgss` and `catalogues` | If an option uses `$$`; otherwise no |
| `PBS_NODEFILE` | `utils/getcpus.py` | Line count sets the default of `NCPU_DDF`/`NCPU_killms` | No |
| `PATH` | shell started by `run()` | Finds `DDF.py`, `kMS.py`, SkyModel programs, killMS helpers, `offsets.py` | Yes |
| `HOME` | monitors / register, `surveys_db` | Default `monitor_dir` location (`DDF_*.csv`) and `~/.surveys` | Yes for monitors/database |
| `PYTHONPATH_FIRST` | `scripts/pipeline.py` | Non-zero puts `PYTHONPATH` entries first on `sys.path`; **requires `PYTHONPATH`** or stops with `KeyError` | No |

`init_dev_venv.sh` sets `DDF_PIPELINE_CATALOGS=$HOME/CATALOGS`;
`slurm/env.sh` defaults it to `$REPO_DIR/CATALOGS`. `quality_pipeline.py`
stores `DDF_PIPELINE_CATALOGS` as its `catdir` option; unset, the catalogue
step raises `KeyError`. `monitor_dir` overrides the CSV directory; otherwise
`DDF_MONITOR_DIR` if set, else `$HOME`.

## Variables that change how code loads

| Variable | Read by | Effect |
| --- | --- | --- |
| `DDF_LOCAL_DEV` | `pipeline.py`, `pipeline_noWriteCol.py`, `options.py`, `parset.py`, `auxcodes.py`, `make_extended_mask.py`, `histmsamp.py` | `1` imports package-style (`utils.*`, `scripts.*`, `others.*`) instead of bare names. **Works in this branch**; `slurm/env.sh` sets `1` |
| `PYTHONPATH` | Python | Module search path; `init_dev_venv.sh` and `slurm/env.sh` put the sibling trees on it |
| `DDF_FORCE_NOT_USE_MPI` | `utils/auxcodes.py` `run()` | Set to `1` in front of every serial command so DDFacet's MPI layer stays off inside `mpirun` |
| `DDF_SAVE_OPTIONS_AND_EXIT` | `ddf_image` in MPI mode, rank 0 | `DDF.py` writes options to `last_DDFacet.finalised.obj` and exits |
| `MAIN_PROCESS_RANKS` | `main()`, `pipeline_noWriteCol.py`, monitors | Four numbers `RANK,LOCAL_RANK,NODE_ID,MPI_SIZE`; read by DDFacet monitors/register |
| `DDF_MONITOR_DIR` | DDFacet monitors, `cleanup.sh`, `monitor_dir` handling | Directory of `DDF_monitor.*`, `DDF_io_monitor.*`, `DDF_register.*` CSVs; set by `pipeline.py` when `monitor_dir` is set |

`pipeline.py` exports `DDF_MONITOR_DIR` from `[control] monitor_dir` (created
if missing). Monitors (`MemMonitor.py`, `IOMonitor.py`) are part of DDFacet in
this branch and run; their CSVs include host, rank and node in the name, so
two runs on one node overwrite each other in `$HOME` — use `monitor_dir=.`.

## Variables of the LoTSS survey database

| Variable | Read by | Effect | Required? |
| --- | --- | --- | --- |
| `DDF_PIPELINE_DATABASE` | `use_database()` in `others/surveys_db.py` | Any value enables database updates | No; leave unset without database |
| `DDF_PIPELINE_MYSQLHOST` | `SurveysDB` | Database host; default `lofar-server.data` | No |
| `DDF_PIPELINE_CLUSTER` | `get_cluster()` | Cluster name stored with a field; default `Unknown` | No |
| `DDF_PIPELINE_LEIDENUSER` | `scripts/run_smooth_again.py`, `simulation-pipeline.py` | SSH user at Leiden | These scripts do not parse |
| `USER` | `get_user()` | User name stored with a field | No |

Credentials come from `~/.surveys`.

## Variables of downloads and archives

| Variable | Read by | Effect |
| --- | --- | --- |
| `RCLONE_CONFIG_DIR` | `utils/rclone.py`, `extraction.py` (via helpers), `run_selfcal_pipeline.py` | Directory of rclone configuration ("macaroons") |
| `MACAROON_DIR` | `utils/rclone.py` | Second choice for that directory |
| `RCLONE_COMMAND` | `utils/rclone.py` | rclone program; default `rclone` |
| `ADA_COMMAND` | `utils/rclone.py` | ada program; default `ada` |
| `SDR_URL` | `utils/sdr_wrapper.py` | Science Data Repository URL; default LoTSS DR2 address |
| `SDR_TOKEN` | `utils/sdr_wrapper.py` | Access token |
| `SELFCAL_CONFIG_DIR` | `scripts/run_selfcal_pipeline.py` | Directory of self-calibration scripts to copy |

## Variables of install and launch

| Variable | Read/set by | Effect |
| --- | --- | --- |
| `DDF_DIR` | `sub-sources-outside-region.py`, `archivems.sh`, `pull_ddfpipeline.sh`, `run_smooth_again.py` | Directory holding `DDFacet/`, `killMS/`, `ddf-pipeline/` |
| `KILLMS_DIR` | `misc/DDF.sh` sets | Unused by code |
| `VIRTUAL_ENV` | `install_bash.sh`; `pipeline_mpi.sh` | Active Python environment |
| `LD_LIBRARY_PATH` | loader; `init_dev_venv.sh`, `slurm/env.sh`, `slurm/adastra.slurm` | Compiled libraries; Adastra adds `$CRAY_MPICH_DIR/lib-abi-mpich` |
| `UV_CACHE_DIR` | `install/install_uv*.sh` | uv cache (`${SCRATCH:-$HOME/scratch}/uv_cache` or `$PWD/uv_cache`) |
| `UV_LINK_MODE` | `install_uv_adastra.sh`, `install_uv_jean_zay.sh` | `copy` |
| `METHOD_CLONE` | `install_uv.sh`, Adastra/Jean Zay installers | Clone URL prefix; `https://github.com/` or `git@github.com:` |
| `DDF_BRANCH` | `install_uv*.sh` | DDFacet/killMS branch; default `HackathonRennes_June26_Adastra` |
| `DDFACET_REF`, `KILLMS_REF` | `install_uv_adastra.sh`, `install_uv_jean_zay.sh` | Optional commit pins after clone |
| `CC` | build | Uncomment `export CC=gcc` in `install_uv.sh` on non-Adastra machines |
| `WORK`, `SCRATCH`, `SCRATCHDIR`, `BIG_DATA_DIR` | data installers, `slurm/env.sh` | Data locations |
| `DDF_SIM_DIR` | `slurm/env.sh`, launchers | Simulated/full dataset directory (`DATA_DIR`) |
| `DDF_PIPELINE_CFG` | `slurm/env.sh`, launchers | Parset passed to `pipeline.py` (default `examples/Simul-Hackaton.cfg`) |
| `DDF_SMOKE_CHECK` | launchers | `1` runs `scripts/smoke_check.py` after success |
| `DDF_SMOKE_REFERENCE` | launchers | Reference JSON; default `tests/data/smoke_reference_june26.json` (big LoTSS launcher defaults to `smoke_reference_lotss.json`) |
| `DDF_PYSTAGE`, `DDF_PYSTAGE_TAR`, `DDF_PYSTAGE_LOCALDIR`, `DDF_PYSTAGE_QUICKCHECK` | `scripts/ddf-pystage` | Staging of the Python stack to node-local disk |
| `DDF_REPO`, `DDF_RUN_DIR` | `slurm/adastra-stream.slurm` | Repo path and run directory for the streaming launcher |
| `SIM_PRISTINE`, `SCALING_ROOT`, `NODES`, `TIME`, `CFG`, `LAUNCHER`, `MONITOR`, `CLUSTERFILE`, `EXCLUDE` | `scripts/scaling_matrix.sh` | Scaling/reproducibility matrix inputs |
| `WD`, `PS1`, `SOURCE_DIR` | `scripts/install.sh`, `init_dev_venv.sh` | Legacy init helpers |

## Thread counts and MPI

| Variable | Set by | Value |
| --- | --- | --- |
| `OPENBLAS_NUM_THREADS`, `OPENBLAS_MAX_THREADS` | `init_dev_venv.sh`, `slurm/env.sh`, `misc/DDF.sh`, `scripts/pipeline_mpi.sh` | `1` |
| `OMP_NUM_THREADS`, `MKL_NUM_THREADS`, `NUMEXPR_NUM_THREADS` | `slurm/env.sh`, `slurm/adastra-stream.slurm` | `1` |
| `NUMEXPR_MAX_THREADS` | `init_dev_venv.sh`, `slurm/env.sh` | `96` or `SLURM_CPUS_PER_TASK` |
| `PYTHONHASHSEED` | `init_dev_venv.sh`, `slurm/env.sh` | `0` |
| `OMPI_MCA_btl_tcp_if_include` | `scripts/pipeline_mpi.sh` | Host interfaces except `lo`, `docker*`, `br-*` |
| `MPICH_SMP_SINGLE_COPY_MODE`, `CXI_FORK_SAFE`, `CXI_FORK_SAFE_HP`, `FI_MR_CACHE_MONITOR`, `MALLOC_ARENA_MAX`, `PYTHONFAULTHANDLER` | `slurm/adastra-stream.slurm` | `NONE`, `1`, `1`, `kdreg2`, `4`, `1` |

`pipeline.py` sets none of the thread limits itself (beyond what the launchers
set); set `OPENBLAS_NUM_THREADS=1` before a manual run.

## Variables read by helpers

| Variable | Read by | Effect |
| --- | --- | --- |
| `SLURM_PROCID`, `SLURM_NTASKS` | `scripts/generate_ms_set_simms.py` | Defaults of `--task-id`, `--num-tasks` |
| `DISPLAY` | `generate_ms_set_simms.py`, `analyse_logs.py`, `plot_dir_pos.py` | Whether plots can open a window |
| `MPLBACKEND` | matplotlib | Set `Agg` without display |
| `LINES`, `COLUMNS` | `utils/termsize.py` | Terminal size for separators/options list |
| `SINGULARITY_ALLOWED_DIR` | `scripts/kMS-MPI.py` | Singularity image directory |
| `DOSHOW` | DDFacet monitors | Plot/monitor behaviour |

## See also

- [Options](options.md), [Scripts](scripts.md)
- [Environment variables of DDFacet](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/reference/environment-variables.md)
- [Environment variables of killMS](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/environment-variables.md)
