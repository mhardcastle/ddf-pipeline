# Read the source of ddf-pipeline

*[Development guides](README.md) · [ddf-pipeline](../../README.md)*

A reading order through the code, for a first pass with the code open. The
tree is about 22,000 lines of Python and shell; a run depends on a small part.
Paths start from the repository root.

## The reading order

1. How a run starts: `driver()`.
2. How options arrive: `utils/parset.py`, `utils/options.py`.
3. How commands run: `utils/auxcodes.py`.
4. How an image is built: `ddf_image`.
5. How a calibration is built: `killms_data_serial`.
6. How the run flows: `main()`.
7. The small pieces around it.

## 1. How a run starts

Open `scripts/pipeline.py` and find `driver()` near the end. It prints the
welcome line, prints the option list if there is no argument, parses the
options into the dictionary `o`, and calls `main(o)`. `o` is global; many
functions fall back on it when `options` is `None`, so pass `options=o` when
calling them from another module.

At the top of the file:

- `mpi4py` and `DDFacet.Other.MPIManager` are imported in a `try` block and set
  `RANK`, `LOCAL_RANK`, `NODE_ID`, `MPI_SIZE`, `USE_MPI`. A *rank* is one MPI
  process. See [MPI](../../explanation/mpi.md).
- `sys.path` gets the file's directory and the repository root, so
  `import auxcodes` and `import parset` work.
- `DDF_LOCAL_DEV=1` selects package-style imports (`utils.*`, `scripts.*`,
  `others.*`) instead of bare imports. Both branches work in this branch.

## 2. How options arrive

`utils/parset.py` holds one tuple, `option_list`, one entry per option:
section, name, type, default and description. Nothing else defines an option.
`utils/options.py` (`options()`) parses files and command-line options:

- `RawConfigParser`, so unknown parset names are ignored;
- `list` values use `eval`;
- a name appearing in two sections gets its section as a prefix
  (`solutions_uvmin`, `image_uvmin`, `solutions_robust`, `image_robust`).

`utils/startup_checks.py` validates both MS lists before `main()` starts any
stage: the files exist, no blank entries, and at least one MS per MPI rank.

## 3. How commands run

`utils/auxcodes.py` holds `run`, `run_serial`, `die`, `warn`, `report` and
`separator`.

- `run` chooses MPI (`mpiManager.callParallel`) or serial (`run_serial`).
- `run_serial` prefixes `env DDF_FORCE_NOT_USE_MPI=1` and starts a shell;
  failure calls `die` and raises `RuntimeError`.
- `Catcher` handles `SIGUSR1`; `check()` raises to stop a run between steps.
- `MSList` reads MS properties; `get_rms` and the image/region helpers live
  here too.

`utils/pipeline_logging.py` (`run_log`) writes the logs.

## 4. How an image is built

In `scripts/pipeline.py`, read `ddf_image`. It builds one `DDF.py` command
string, conditionally adding options, then tests whether its output exists.
The last 40 lines matter when changing behaviour. The page [How the pipeline
drives DDFacet and killMS](../../explanation/driving-ddfacet-and-killms.md)
explains each part. `make_mask` has the same 30-line pattern; copy it for a
new step:

```python
def make_mask(imagename, thresh, ..., options=None, catcher=None):
    if catcher: catcher.check()                 # honour a stop request
    if options is None: options = o             # global fallback
    if options['dryrun']: return
    fname = imagename + '.mask.fits'            # the file that proves the step ran
    should_run, comm, size, rank = _mpi_rank0_guard()
    if not should_run: return fname             # only rank 0 does this step
    ...
    if options['restart'] and os.path.isfile(fname):
        warn('File '+fname+' already exists, skipping MakeMask step')
    else:
        run(runcommand, log=logfilename('MM-'+imagename+'.log', options=options), ...)
```

## 5. How a calibration is built

Read `killms_data`, then `killms_data_serial`. Same structure as
`ddf_image`, looping over the MSs of a list, with the skip test per MS. Then
`smooth_solutions` (merge, smooth, interpolate) and `give_dt_dnu` (time and
frequency interval).

## 6. How the run flows

Read `main()` from start to end; it is the description of the pipeline,
nearly straight-line calls. Four aids:

- `separator("...")` markers appear in the log, matching the code.
- `if o['basedicomodel'] is None:` opens the normal path; its `else` branch
  starts from an existing model.
- Follow `colname`, `CurrentBaseDicoModelName`, `CurrentMaskName`,
  `CurrentDDkMSSolName` as state passed between steps.
- All `raise NotImplementedError` marks stages this branch lacks; code under
  them and after the early `return` near the end of `main()` cannot run.

`pipeline_noWriteCol.py` is a separate copy of the driver with its own version
of most functions: changes to `pipeline.py` do not reach it
([ddf-stream](../../ddf-stream.md)).

## 7. Small pieces

| To understand | Read |
| --- | --- |
| Masks | `make_external_mask` in `scripts/pipeline.py`, `utils/modify_mask.py`, `utils/make_extended_mask.py` |
| Directions | `clusterGA` in `scripts/pipeline.py` |
| MS lists | `scripts/make_mslists.py` |
| MPI | `utils/mpi_manager.py`, branches on `MPI_Manager` in `ddf_image`, `utils/pernode.py` |
| Startup checks | `utils/startup_checks.py` |
| Database hooks | `use_database` in `others/surveys_db.py` |
| Astrometric offsets | `scripts/offsets.py`, `utils/get_cat.py` |
| Monitor CSV directory | `monitor_dir` handling in `main()`; `DDF_MONITOR_DIR` |

[Maps everything else](../../reference/source-layout.md). Some functions are
not reachable by a run: `make_model`, `subtract_data`, `run_standalone`,
`compress_fits`, `ingest_dynspec`, and commented blocks. Read them as notes.

## Related

- [Contribute](contribute.md)
- [Reference: source layout](../../reference/source-layout.md)
- [Reference: scripts](../../reference/scripts.md)
