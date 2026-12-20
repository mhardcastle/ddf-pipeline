---
okf_version: "0.3"
---

# Files

- [Architecture and repository layout](architecture.md) - Map of ddf-pipeline's driver, DDFacet/killMS orchestration, utilities, launchers and the relationship between its standard and streaming pipelines.
- [SLURM batch execution and smoke runs](batch-execution.md) - How the Adastra and Jean Zay SLURM launchers set up the environment, submit the pipeline, and validate results with smoke checks.
- [Configuration, parsets and options](configuration.md) - How ddf-pipeline defines, parses, merges and validates parset files and command-line option overrides.
- [Data preparation, outputs and run directories](data-and-products.md) - Lifecycle of LoTSS Measurement Sets from download and list preparation through pipeline outputs, logs, caches and cleanup.
- [Installation, environments and machines](installation-and-machines.md) - How to install ddf-pipeline with its uv environments, installers, datasets, environment variables and cluster-specific setup for Adastra and Jean Zay.
- [MPI, CPU allocation and scaling](mpi-and-scaling.md) - The pipeline's MPI rank/thread model, list checks, data distribution, cross-node file movement, monitoring and performance comparison tools.
- [Pipeline stages and execution flow](pipeline-stages.md) - Ordered stages of scripts/pipeline.py from startup checks through small-list and full-list self-calibration to the final image, including active options and unreachable stages.
- [Quality control, tests and validation](quality-and-testing.md) - Unit tests, CI, smoke references, quality-control metrics and comparison tools used to validate ddf-pipeline changes and runs.
- [Quickstart](quickstart.md)
- [Restart, state and failure handling](restart-and-state.md) - How ddf-pipeline decides to skip or rerun stages from output files, what restarts miss after a kill, and how startup validation, signals and cleanup behave.
- [Operational and science utility scripts](scripts-and-operations.md) - Guide to ddf-pipeline scripts for data preparation, mosaics, catalogues, target extraction, spectral and polarisation products, archiving and reproducibility workflows.
- [Direction-dependent self-calibration loop](self-calibration-loop.md) - How ddf-pipeline alternates DDFacet imaging and killMS calibration, passes masks, models, solutions and MS columns between them, and why the loop has its fixed structure.
- [Streaming pipeline (`pipeline_noWriteCol.py`)](streaming-pipeline.md)
- [Troubleshooting and diagnostics](troubleshooting.md) - Diagnose ddf-pipeline failures from console output, logs, exit status, memory pressure and known hang conditions.
