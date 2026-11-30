# DDF Pipeline

ddf-pipeline carries out several iterations of direction-dependent
self-calibration on your LOFAR imaging data using DDFacet and KillMS
For more on KillMS see Tasse 2014a,b
(http://adsabs.harvard.edu/abs/2014arXiv1410.8706T
http://adsabs.harvard.edu/abs/2014A%26A...566A.127T) and Smirnov &
Tasse 2015 (http://adsabs.harvard.edu/abs/2015MNRAS.449.2668S); for
DDFacet see Tasse et al 2017 (https://arxiv.org/abs/1712.02078). The objective of ddf-pipeline is to
fully reduce LOFAR (continuum, Stokes I) imaging data to a
science-ready state with no human intervention. ddf-pipeline is
currently in use by the LOFAR Surveys KSP for reduction of the LoTSS
survey (Shimwell et al 2017
http://adsabs.harvard.edu/abs/2017A%26A...598A.104S).

ddf-pipeline was written by Martin Hardcastle, Tim Shimwell, Cyril
Tasse and Wendy Williams and is described by Shimwell et al (2019 https://ui.adsabs.harvard.edu/abs/2019A%26A...622A...1S/abstract) and Tasse et al (2021 https://ui.adsabs.harvard.edu/abs/2021A%26A...648A...1T/abstract).
Scientific users of ddf-pipeline are requested to cite the relevant
papers and provide a link to the ddf-pipeline github.

ddf-pipeline is licensed under the GPL and is free to use. For full
documentation and installation instructions
see docs/manual.md.

## Global system architecture

```mermaid
flowchart TD
    %% Prerequisites / Inputs
    subgraph Inputs["Inputs"]
        MS["Measurements Dataset (.ms)"]
        CFG["Configuration Dataset (.cfg)"]
        MSLIST["mslist.txt"]
        BIGMSLIST["big-mslist.txt"]
    end

    subgraph Pipeline["Processing"]
        DDF["pipeline.py"]
        DDFacet["DDFacet (Imaging)"]
        KMS["killMS (Calibration)"]
    end

    subgraph Outputs["Outputs"]
        FITS["Products Dataset (.fits)"]
        MMS["Modeled Measurements Dataset (.ms)"]

    end

    %% Inputs
    MS --> DDF
    CFG --> DDF
    MSLIST --> DDF
    BIGMSLIST --> DDF

    %% Processing Loops
    DDF <-->|"options list"| DDFacet
    DDF <-->|"options list"| KMS

    %% Outputs
    DDF --> FITS
    DDF --> MMS
```

## Core Components

| Component | File Path | Description |
| ----------- | ----------- | ----------- |
| Main Pipeline | scripts/pipeline.py | Orchestration and workflow control |
| Configuration System | utils/parset.py | Parameter parsing and option management |
| Core Utilities | utils/auxcodes.py | Utility functions and helpers |

## Hardware and System Requirements
- RAM: 512 GB
- CPU Cores: Recommended 32 cores
- Storage: 600 GB fast storage
- Shared Memory: 256 GB (/dev/shm)

## Getting Started

The following configuration has been tested on the Jean Zay supercomputer cpu partition.

### 1. Prerequisites
- Measurements dataset, .ms extension
- Configuration dataset, .cfg extension
- Lists dataset: mslist.txt, big-mslist.txt
- Catalogs

### 2. Installation

```bash
git clone --branch HackathonRennes_no_futures https://github.com/mhardcastle/ddf-pipeline.git
cd ddf-pipeline
./install_uv_jean_zay.sh     # modules + pinned DDFacet/killMS + uv sync
./install_data_jean_zay.sh   # simulated "small" dataset + catalogs
```

Datasets and downloads (LoTSS "big", SKA Low AAstar, catalogs): see `docs/data.md`.
For a realistic run, `./install_data_big.sh` installs the LoTSS "big" lists/config/catalogs.

### 3. Usage

```bash
sbatch slurm/jean-zay.slurm   # Jean Zay cpu_p1
sbatch slurm/adastra.slurm    # Adastra GENOA
```
