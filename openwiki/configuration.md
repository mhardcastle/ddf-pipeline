---
type: reference
title: Configuration, parsets and options
description: How ddf-pipeline defines, parses, merges and validates parset files and command-line option overrides.
tags: [configuration, parset, options, validation]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-0ac5494b8e2f57b7e3148af5
    resource: repo://docs/how-to/write-a-parset.md
  - id: openwiki-source-196170e31ff8ec60a116165b
    resource: repo://docs/README.md
  - id: openwiki-source-9ee04a029294b4528e4d9438
    resource: repo://docs/reference/example-parsets.md
  - id: openwiki-source-0e3a4fd0280ef9bdc4c3e696
    resource: repo://docs/reference/options.md
  - id: openwiki-source-dffa7e8bdaab05020e3b64f7
    resource: repo://examples/lotss_mpi-no_low.cfg
  - id: openwiki-source-c16c935ecf1b1e061efd8734
    resource: repo://scripts/pipeline.py
  - id: openwiki-source-71e4be4ca2582f2b00b69442
    resource: repo://utils/options.py
  - id: openwiki-source-9af37cd78148d45ad92304e3
    resource: repo://utils/parset.py
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Configuration, parsets and options

`pipeline.py` is configured by one or more INI-style `.cfg` parsets and optional command-line overrides. Every recognised option is declared in `utils/parset.py` as `(section, name, type, default, help)` tuples ([utils/parset.py](../utils/parset.py#L10-L148)); running `pipeline.py` with no arguments prints this option list with types, defaults and help, then exits 1 ([scripts/pipeline.py](../scripts/pipeline.py#L2645-L2652), [utils/options.py](../utils/options.py#L93-L125)).

## Parsing and precedence

`utils/options.py` implements the parser ([utils/options.py](../utils/options.py#L22-L88)):

1. Arguments are split into parset filenames and command-line options matching `--section-name=value`.
2. Missing parset files stop with an error; all existing files are read in order by `ConfigParser`, so later files override earlier values.
3. Command-line options are applied with `config.set()`, overriding every file value.
4. Options absent from both file and command line receive their default from `option_list`.

Effective precedence is therefore: **default → parset files in order → command line** ([docs/how-to/write-a-parset.md](../docs/how-to/write-a-parset.md#L155-L172)). If one option name exists in multiple sections, the returned dictionary uses `section_name` keys such as `solutions_uvmin` or `image_robust` ([utils/options.py](../utils/options.py#L65-L88)).

Parser behaviour worth knowing:

- Parset section names are case-sensitive; option names in files are case-insensitive; command-line option names are case-sensitive, and an unknown command-line option exits 2 with `Option ... does not exist!` ([utils/options.py](../utils/options.py#L34-L58), [docs/reference/options.md](../docs/reference/options.md#L31-L56)).
- Unknown options in a parset are silently ignored; a malformed command-line token prints `Cannot parse option ...` and is skipped ([utils/options.py](../utils/options.py#L34-L43), [docs/how-to/write-a-parset.md](../docs/how-to/write-a-parset.md#L68-L85)).
- Lists are parsed with Python `eval`; booleans use `ConfigParser.getboolean`; the string `None` maps to Python `None`, while integer and float options cannot use `None` ([utils/options.py](../utils/options.py#L64-L83)).
- `[machine] NCPU_DDF` and `NCPU_killms` default to `getcpus()` evaluated when the option module is loaded, so defaults differ between login and compute nodes ([utils/parset.py](../utils/parset.py#L10-L13), [docs/how-to/write-a-parset.md](../docs/how-to/write-a-parset.md#L22-L27)).

## Startup validation

Before running scientific stages, `main(o)` performs checks that fail early rather than mid-run ([scripts/pipeline.py](../scripts/pipeline.py#L1421-L1472)):

- `check_mslist_ranks(o['mslist'], o['full_mslist'], MPI_SIZE)` verifies that both MS lists have at least one entry per MPI rank; failures print a message and exit/abort with status 2.
- `$$` in `[masking] tgss` or `[bootstrap] catalogues` expands `DDF_PIPELINE_CATALOGS`; if the variable is unset the pipeline exits, and every referenced catalogue file is checked for existence even when its stage is disabled.
- A missing `mslist` stops with `MS list must be specified`.

`[control] monitor_dir` is resolved to an absolute path, created if necessary, and exported as `DDF_MONITOR_DIR` for the monitors and child processes ([scripts/pipeline.py](../scripts/pipeline.py#L1519-L1526)).

## Option states and example parsets

The options reference classifies every option as `active`, `no effect`, `raises` or `noWriteCol` for the current branch ([docs/reference/options.md](../docs/reference/options.md#L5-L23)). Some LoTSS strategy options are accepted by the parser without warning but stop the run when reached: for example `[control] bootstrap` raises `NotImplementedError` after the first DD calibration, and `polcubes`/`spectral_restored` raise after the final image ([docs/README.md](../docs/README.md#L46-L62)).

`examples/` contains the example parsets. `examples/lotss_mpi-no_low.cfg` is the validated LoTSS "big" configuration on this branch; many older `tier1-*` parsets still stop because they enable stages not ported here, and `examples/tier1-minimal.cfg` is a compact starting point once unsupported flags are disabled ([examples/lotss_mpi-no_low.cfg](../examples/lotss_mpi-no_low.cfg#L1-L67), [docs/reference/example-parsets.md](../docs/reference/example-parsets.md#L39-L64)).

To inspect the effective option dictionary without starting a run, use `options.py` on the parset rather than `pipeline.py` ([docs/how-to/write-a-parset.md](../docs/how-to/write-a-parset.md#L174-L183)). For the meaning of individual sections and how configuration reaches DDFacet/killMS, see [Direction-dependent self-calibration loop](self-calibration-loop.md) and [Pipeline stages and execution flow](pipeline-stages.md).
