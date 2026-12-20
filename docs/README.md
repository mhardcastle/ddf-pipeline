# ddf-pipeline

*[Repository](../README.md) · [Foundations](foundations/README.md) · [Glossary](glossary.md)*

ddf-pipeline reduces a LOFAR observation to a calibrated image in one command.
It drives **DDFacet** (`DDF.py`, `MakeMask.py`) and **killMS** (`kMS.py`,
`SmoothSols.py`) through the direction-dependent self-calibration
loop used by the LOFAR Two-metre Sky Survey (LoTSS). It is pure Python: it builds
the command lines, runs the programs in a fixed order, and stops on a failure or
a failed measurement set.

`pipeline.py` skips each step whose product already exists, so the same command
in the same directory resumes a stopped run. After a kill or a failed command a
product can exist and be incomplete; repair it first ([Restart a run](how-to/restart.md)).

Around the driver, the repository holds installers (`install/`), SLURM launchers
(`slurm/`), quality and comparison tools, and the scripts for making MS lists,
mosaics and target extractions.

## A run at a glance

```mermaid
flowchart TD
    data["Measurement Sets, one per sub-band"] --> di["First images, no direction-dependent correction"]
    di --> cluster["Find sources, group into directions"]
    cluster --> dical["Direction-independent calibration"]
    dical --> loop["Small list: direction-dependent calibration and imaging"]
    loop --> full["Full list: calibration, then imaging"]
    full --> final["Final image, at full resolution"]
```

The early rounds read the small list (`mslist`); the last rounds read all the
data (`full_mslist`). [What the pipeline does](explanation/pipeline-stages.md)
explains each stage.

## Current branch

This documentation describes `HackathonRennes_June26_Adastra_CI`, ddf-pipeline
0.1.0. It adds MPI runs with one or more ranks per node, validated on Adastra
(GENOA, Cray MPICH) and Jean Zay (cpu_p1, OpenMPI); see [Adastra](machines/adastra.md)
and [Jean Zay](machines/jean-zay.md). The pipeline rejects at startup an MS list
with fewer entries than MPI ranks (`utils/startup_checks.py`). Monitors run when
installed by DDFacet; `[control] monitor_dir` chooses where their CSV files go.
`DDF_LOCAL_DEV=1` selects the package-style imports (`utils.*`, `scripts.*`).

Some LoTSS strategy stages are not ported in this line:

| Stage or option | State |
| --- | --- |
| Self-calibration loop, final image, low-resolution image | active |
| `[control] bootstrap` | `NotImplementedError` after the first DD calibration |
| `[control] polcubes`, `spectral_restored` | `NotImplementedError` after the final image |
| `[image] do_wide`, `[control] redofrom` | `NotImplementedError` at the start |
| `[control] msss_mode` | `TypeError` at the first full-list image |
| `[offsets] method` | fails after the final image (no `facet-offset.txt`) |
| `[masking] rmsfacet` | can hang when making low-resolution extended masks |
| `[control] stokesv`, `[spectra] do_dynspec`, `[compression] compress_ms` | code after `main()` returns: never reached |
| `summary.txt`, end-of-run cache clear | never reached, same reason |

A parset accepts these options without a warning, so the stop comes only when
the run reaches that point. [Options](reference/options.md) marks each option
`active`, `no effect` or `raises`.

The defaults of `utils/parset.py` are not the survey's settings: `normalize`,
`NIterKF`, `uvmin` and `thresholds` should come from a LoTSS parset
([Start from the LoTSS parsets](how-to/lotss-parsets.md)).

## Documentation map

- **Start here**: [How-to guides](how-to/README.md).
- **Foundations**: [Foundations](foundations/README.md) and the [Glossary](glossary.md).
- **Look up**: [Reference](reference/README.md) — [options](reference/options.md),
  [scripts](reference/scripts.md), [example parsets](reference/example-parsets.md),
  [output products](reference/output-products.md), [logs](reference/logs.md),
  [environment variables](reference/environment-variables.md),
  [source layout](reference/source-layout.md).
- **Understand**: [Explanations](explanation/README.md) — [pipeline stages](explanation/pipeline-stages.md),
  [self-calibration loop](explanation/self-calibration-loop.md), [masks](explanation/masks.md),
  [bootstrap and astrometry](explanation/bootstrap-and-astrometry.md),
  [driving DDFacet and killMS](explanation/driving-ddfacet-and-killms.md),
  [restart logic](explanation/restart-logic.md), [LoTSS context](explanation/lotss-context.md),
  [MPI](explanation/mpi.md).

### Machine and branch documents

- [Adastra (GENOA)](machines/adastra.md) and [Jean Zay (cpu_p1)](machines/jean-zay.md):
  node layout, installers, launchers, validation.
- [Run reports — LoTSS big](runs.md): sanitised timings, memory, I/O and energy.
- [Quality control](quality-control.md): calibrated-MS and image metrics.
- [ddf-stream](ddf-stream.md): column-free streaming pipeline on Adastra
  ([design note](streaming-ddf-pipeline-adastra.pdf)).
- [Datasets and data access](data.md), [column names](colname.txt),
  figures in [`figures/`](figures/).

### Legacy documents

Kept for reference, superseded by the pages above:

- [User manual](legacy/manual.md)
- [Extraction](legacy/extract.md)
- [Singularity container](legacy/singularity.md)
- [Developer notes](legacy/developer_notes.md)
- [Exa-ATOW notes](legacy/exa-atow.md)

### Sibling repositories

- DDFacet: <https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/README.md>
- killMS: <https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/README.md>

## Citing and support

Cite [Shimwell et al. 2019](https://doi.org/10.1051/0004-6361/201833559) and
[Tasse et al. 2021](https://doi.org/10.1051/0004-6361/202038804), and link to
<https://github.com/mhardcastle/ddf-pipeline>. Support is best-effort through
issues on that repository.
