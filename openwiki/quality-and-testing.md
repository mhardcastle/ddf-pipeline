---
type: testing
title: Quality control, tests and validation
description: Unit tests, CI, smoke references, quality-control metrics and comparison tools used to validate ddf-pipeline changes and runs.
tags: [testing, quality-control, smoke-check, validation, ci]
verified:
  - by: openwiki/0.10.1
    at: 2026-12-20T16:54:20.325Z
sources:
  - id: openwiki-source-164e2da859b5277df81c7d94
    resource: repo://.github/workflows/ci.yml
  - id: openwiki-source-81b3742eccd3c284610ccd53
    resource: repo://docs/how-to/install.md
  - id: openwiki-source-f40ab3c94dcc578b9394a6e3
    resource: repo://docs/how-to/quality-checks.md
  - id: openwiki-source-01b0eca7ccf264fed6365a34
    resource: repo://docs/machines/adastra.md
  - id: openwiki-source-3617f7f24bc65c30162127dd
    resource: repo://docs/quality-control.md
  - id: openwiki-source-1a521884421e70276d622182
    resource: repo://docs/reference/logs.md
  - id: openwiki-source-05ccef8d4cf1698187f20464
    resource: repo://pyproject.toml
  - id: openwiki-source-23775c3de52f3ab95a13cb8b
    resource: repo://README.md
  - id: openwiki-source-4adea8af7aa568061af6dc02
    resource: repo://scripts/compare_products.py
  - id: openwiki-source-ace89e860fba43ee3f2af04e
    resource: repo://scripts/compare_runs.py
  - id: openwiki-source-8ab7c94c2bb78add345968b6
    resource: repo://scripts/compare_sols.py
  - id: openwiki-source-39780a55627ad84d6f664f7b
    resource: repo://scripts/ms_quality.py
  - id: openwiki-source-fe15c1742a798a8620f1f5e9
    resource: repo://scripts/quality_pipeline.py
  - id: openwiki-source-23b9837787c8f170a29c2574
    resource: repo://scripts/smoke_check.py
  - id: openwiki-source-f0a6e7dc03522b2682f88655
    resource: repo://tests/conftest.py
  - id: openwiki-source-aa951715c5ec981f783d335a
    resource: repo://tests/data/smoke_reference_june26.json
  - id: openwiki-source-ea81d47e62da157ad3538431
    resource: repo://tests/data/smoke_reference_lotss.json
  - id: openwiki-source-264af6cde4913677ea8f1bc7
    resource: repo://tests/data/smoke_reference.json
generated: { by: "opencode", at: "2026-12-20T16:54:20.325Z" }
---

# Quality control, tests and validation

ddf-pipeline validates changes at three levels: lightweight unit tests for pure-Python code, a smoke check on final run artefacts, and release-level science quality metrics on calibrated Measurement Sets and images ([docs/quality-control.md](../docs/quality-control.md#L3-L27)).

## Commands for contributors

From an activated development environment:

```bash
source init_dev_venv.sh
python -m pytest -q
python -m compileall -q utils scripts
```

The unit tests set `DDF_LOCAL_DEV=1` in `tests/conftest.py` so package-style imports work, and the test configuration points pytest at `tests/` with the repository root on `pythonpath` ([tests/conftest.py](../tests/conftest.py#L1-L5), [pyproject.toml](../pyproject.toml#L103-L108)). The suite covers option/parset parsing, startup checks, MS-list distribution, performance reports, comparisons, `ms_quality`, `smoke_check` and documentation checks; it is intended to run without DDFacet or killMS installed ([README.md](../README.md#L20-L25), [docs/how-to/install.md](../docs/how-to/install.md#L36-L45)).

CI in `.github/workflows/ci.yml` runs on pushes, pull requests and manual dispatch. It installs lightweight dependencies (`pytest psutil future numpy`), runs `python -m pytest -q`, and has a separate job running `python -m compileall -q utils scripts`; the workflow is informative only because no required status check is configured, and a failed test job writes an explanatory job summary ([.github/workflows/ci.yml](../.github/workflows/ci.yml#L1-L55)).

## Smoke check and references

`scripts/smoke_check.py RUN_DIR --reference FILE` checks that both final artefacts exist (`image_full_ampphase_di_m.NS.app.restored.fits` and `.int.restored.fits`), that no file under `logs/` contains `Traceback`, and that the restored image's `mean`, `std`, `p1`, `p99` and `max` match a JSON reference within tolerances ([scripts/smoke_check.py](../scripts/smoke_check.py#L1-L110)). For statistics near zero, a reference may define `tolerance_abs` so the allowed difference is `max(rel_tol * |ref|, floor)` ([scripts/smoke_check.py](../scripts/smoke_check.py#L12-L15), [scripts/smoke_check.py](../scripts/smoke_check.py#L94-L107)).

References are valid for one **configuration and dataset**, not for one machine:

- `tests/data/smoke_reference_june26.json` covers the simulated 12-MS June26 configuration: mean tolerance 10 %, std 5 %, p1/p99 20 %, max 10 % ([tests/data/smoke_reference_june26.json](../tests/data/smoke_reference_june26.json#L1-L22)).
- `tests/data/smoke_reference_lotss.json` covers the 24-MS LoTSS L234026 big run and adds an absolute floor of about `1.3136e-5` for near-zero `mean`, `p1` and `p99` ([tests/data/smoke_reference_lotss.json](../tests/data/smoke_reference_lotss.json#L1-L27)).
- `tests/data/smoke_reference.json` is the historical astra 6-MS configuration and is not the June26 reference ([docs/machines/adastra.md](../docs/machines/adastra.md#L195-L201)).

The SLURM launchers select the reference and enable the check with `DDF_SMOKE_CHECK=1`, overridable with `DDF_SMOKE_REFERENCE` ([docs/how-to/batch-scheduler.md](../docs/how-to/batch-scheduler.md#L75-L81)); current 12-node LoTSS results are validated against the LoTSS reference before publication ([tests/data/smoke_reference_lotss.json](../tests/data/smoke_reference_lotss.json#L1-L2)).

## Image and log checks

`docs/how-to/quality-checks.md` gives the operator procedure after every run ([docs/how-to/quality-checks.md](../docs/how-to/quality-checks.md#L29-L75)):

1. `grep -L "Process terminated with return value 0" logs/*` to find logs that did not end normally.
2. Compare stage-to-stage noise with `foundations/files/measure_image.py`; noise should fall overall, and bright-source peaks should rise and stabilise.
3. Inspect the final images visually (rings/spokes, noisy facets, straight facet edges, negative bowls indicate different problems).
4. Run `scripts/quality_pipeline.py` with a parset for source finding, noise, dynamic range, catalogues and source counts.
5. Use `scripts/make_facet_noise.py` and `scripts/find-bad-facets.py` to locate bad facets; note `get_rms_map3` can hang.

## Calibrated-MS science metrics

`docs/quality-control.md` treats calibrated visibilities and solutions as the primary outputs and the restored image as a by-product. It defines nine MS-level metrics: normalised residual RMS, solution amplitude and phase, closure phase and amplitude, flag fraction, weight distribution, model-vs-data amplitude ratio and solution coverage; it also lists image-level metrics (central RMS, flux scale, astrometry, dynamic range, completeness/purity, artefacts) ([docs/quality-control.md](../docs/quality-control.md#L28-L60)). Important caveats: self-calibrated residual RMS can be biased by over-fitting, closure quantities are invariant to antenna-based gains, amplitude near 1 is necessary but not sufficient, flag fraction is not a quality score, and weights are a proxy rather than a measurement ([docs/quality-control.md](../docs/quality-control.md#L62-L108)).

`scripts/ms_quality.py MS_OR_DIR` computes the MS-level metrics from a calibrated MS and its `killMS.*.sols.npz`/`gu.npy`, emits JSON, accepts `--colname`, `--model-col`, `--sols`, `--out` and `--tolerance`, and exits 0 when metrics are computed (and within tolerance), 1 for missing column or tolerance failure, and 2 for usage/IO errors ([scripts/ms_quality.py](../scripts/ms_quality.py#L1-L28)). `scripts/quality_pipeline.py` uses PyBDSF and optional catalogues for release-level flux/astrometry/source-count checks and writes products such as `.cat.fits`, `.rms.fits` and `.resid.fits` ([scripts/quality_pipeline.py](../scripts/quality_pipeline.py#L1-L24), [docs/how-to/quality-checks.md](../docs/how-to/quality-checks.md#L77-L139)).

## Comparison utilities

- `scripts/compare_products.py A B [--rtol] [--atol]` compares arrays (including structured and complex arrays) and FITS HDUs, reporting scales, relative differences and differing header keys while ignoring volatile header entries ([scripts/compare_products.py](../scripts/compare_products.py#L1-L20)).
- `scripts/compare_sols.py` compares two killMS `.sols.npz` files up to the per-slot global complex degeneracy after ordering directions by sky position, and reports when directions differ too much to be comparable ([scripts/compare_sols.py](../scripts/compare_sols.py#L1-L16)).
- `scripts/compare_runs.py manifest DIR OUT [--exclude PAT]` and `compare A B` hash and compare run directories ([scripts/compare_runs.py](../scripts/compare_runs.py#L1-L10)).
- `scripts/analyse_logs.py` reads timestamps from `logs/` to print a per-operation time table and pie chart ([docs/reference/logs.md](../docs/reference/logs.md#L109-L140)).

For failed runs and log interpretation see [Troubleshooting](troubleshooting.md); for scheduler integration see [SLURM batch execution and smoke runs](batch-execution.md).
