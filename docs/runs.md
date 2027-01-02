# Run reports — LoTSS big

Sanitised records of the realistic LoTSS runs for reports. Nothing here contains a
project account, user name, host name, internal filesystem path or raw `sacct --json`
dump.

Conventions:

- sizes are in **GiB** (1 GiB = 1 024³ bytes); the exact byte total of a run directory is
  measured with `du -sb` at the end of the run;
- `elapsed` / `elapsed_s` come from the job-level `sacct` row, `maxrss_gib` /
  `averss_gib` / `total_cpu_s` from the pipeline step `<jobid>.0`, and `energy_j` from
  the job-level `ConsumedEnergyRaw`;
- memory is per MPI rank (with one rank per node it is the node figure); for runs with
  several ranks per node the total per node must be read with `ntasks_per_node`;
- `cpu_capacity_threads = nodes × ntasks_per_node × cpus_per_task`,
  `cpu_cores_avg = total_cpu_s / elapsed_s`,
  `cpu_efficiency_pct = 100 × cpu_cores_avg / cpu_capacity_threads`;
- `scripts/perf_report.py --json` produces one row from `sacct` with these fields.

## Dataset and configuration

### Input — Données

| Field | Value |
| --- | --- |
| Dataset | LoTSS L234026 "big" |
| MS list | 24 Measurement Sets, 121–166 MHz (2 MHz spacing) |
| Lists | `mslist = full_mslist = big-mslist.txt` (24 MS); the source archive also carries a 6-MS subset `mslist.txt` |
| Volume extracted before run | **133 GiB** (24 MS), from 45 GiB gzip tarballs |

### Input — Configuration applicative

Configuration `examples/lotss_mpi-no_low.cfg`; key parameters:

| Section | Parameters |
| --- | --- |
| `data` | `mslist = full_mslist = big-mslist.txt`, `colname = DATA` |
| `image` | `imsize = 10000`, `cellsize = 3`, `robust = -0.15`, `psf_arcsec = 12.0`, `final_robust = -0.5`, `final_psf_arcsec = 6.0`, `low_imsize = 6000`, `low_robust = -0.25`, `flux_threshold = 0.001`, `final_rmsfactor = 1.0`, `do_decorr = True` |
| `solutions` | `ndir = 45`, `uvmin = 0.1`, `NIterKF = [6, 6, 6, 6, 6, 6, 6]`, `dt_slow = 1.0`, `dt_fast = 0.5`, `dt_di = 0.2`, `di_cal_mode = Scalar` |
| `masking` | `tgss = $$/TGSSADR1_7sigma_catalog.fits`, `extended_size = 2000`, `thresholds = [15, 5, 5, 5]`, `rmsfacet = True`, `force_disable_extmask = True` |
| `control` | `restart = True`, `bootstrap = False`, `polcubes = False`, `spectral_restored = False`, `clearcache = False`, `monitor_dir = .` |
| `machine` | cfg sets `NCPU_DDF = NCPU_killms = 40`; overridden per run below |
| code versions | ddf-pipeline `e2c37cc` (Run 1) / `468df91` (Run 2, same pipeline code) / `5ad6460` (Runs 3–6, 8) / `28400a9` (Run 7); DDFacet `9342496d` (`58543529` docs-only CI commit in Runs 3–6, 8), killMS `eb27de4` (Runs 1–2, 7) / `58fa22b` (Runs 3–6, 8) |

## Jean Zay

Deux rangs par nœud ne sont pas retenus sur Jean Zay : les deux rangs dépassent la capacité de mémoire partagée du nœud et DDFacet s'arrête sur `SIGBUS`.

### Comparaison inter-sites — 6 nœuds × 1 rang

| Site | Elapsed | CPU efficiency | CPU cores avg | MaxRSS/rank | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| Adastra | 07:38:36 | 21.27 % | 245.1 | 209.15 GiB | 66.90 MJ |
| Jean Zay | 14:43:24 | 53.31 % | 127.9 | 112.61 GiB | 70.60 MJ |

### Montée en charge Jean Zay (1 rang/nœud)

| Run | Elapsed | CPU efficiency | CPU cores avg | MaxRSS/rank | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| 1 nœud × 1 rang (2 jobs) | 71:00:00 + 03:37:15 = 74:37:15 | 63.31 % | 25.3 | 62.7 GiB | 62.66 MJ |
| 3 nœuds × 1 rang | 1-01:58:25 | 59.92 % | 71.9 | 227.31 GiB | 63.09 MJ |
| 6 nœuds × 1 rang | 14:43:24 | 53.31 % | 127.9 | 112.61 GiB | 70.60 MJ |
| 12 nœuds × 1 rang | 08:59:17 | 43.38 % | 208.2 | 52.35 GiB | 79.68 MJ |
| 24 nœuds × 1 rang | 06:05:40 | 31.64 % | 303.7 | 27.68 GiB | 95.60 MJ |

The 1-node Jean Zay run was executed as **two jobs**, not a single one-shot job:
job `533885` reached the 71 h time limit (`TIMEOUT`, 255 600 s), and job `774434`
restarted from the existing run directory and completed in `03:37:15` (13 035 s).
Its elapsed, CPU efficiency, energy and run-directory figures aggregate the two
jobs; peak memory is the maximum of the two attempts.

### Run 3 — Jean Zay, 6 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Jean Zay (cpu_p1) |
| partition | cpu_p1 |
| date | 2026-12-22 |
| jobid | 219573 |
| launcher | `slurm/jean-zay-big.slurm` |
| nodes | 6 |
| ntasks_per_node | 1 |
| cpus_per_task | 40 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 20:00:00 |
| node CPUs | 40 physical (`NCPU_DDF = NCPU_killms = 40` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `14:43:24` |
| elapsed_s | 53 004 |
| maxrss_gib | 675.66 GiB (step value over 6 ranks; ~112.6 GiB per rank/node) |
| averss_gib | 672.86 GiB (~112.1 GiB per rank/node) |
| total_cpu_s | 6 781 181 s |
| cpu_capacity_threads | 240 (6 × 1 × 40) |
| cpu_cores_avg | 127.94 (21.32 per node) |
| cpu_efficiency_pct | 53.31 % |
| energy_j | 70 600 607 J (70.60 MJ, 19.61 kWh; 1.33 kW average over 53 004 s) |

The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits` and
`image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback` appears in
`logs/`, and the smoke check against `tests/data/smoke_reference_lotss.json` is `PASS`
(mean 6.3395e-06 vs 6.2951e-06; std rel 3.59 %; p1/p99 abs 1.35e-08/1.11e-07; max rel
1.22 %). The `AsyncPredict` fallback of killMS `58fa22b` triggered at `DDS3_full_slow`
(39.7–40.1 GB requested against 63–64 GB available) and switched to per-antenna
prediction without `SIGBUS`.

#### Output — Taille du répertoire de données

`du -sb` total: **1 147.04 GiB** (`1 231 629 497 415` bytes; `du -sh` rounds to 1.2T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 352.75 GiB | 54 répertoires `*.ddfcache` |
| `SOLSDIR` | 173.13 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.16 GiB | 18 fichiers : 6 `DDF_monitor`, 6 `DDF_io_monitor`, 6 `DDF_register` |
| Logs | 0.12 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 6 nœuds sur Jean Zay](figures/lotss-big-jean-zay-6nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node5` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.

### Run 4 — Jean Zay, 12 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Jean Zay (cpu_p1) |
| partition | cpu_p1 |
| date | 2026-12-24 |
| jobid | 314673 |
| launcher | `slurm/jean-zay-big.slurm` |
| nodes | 12 |
| ntasks_per_node | 1 |
| cpus_per_task | 40 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 13:00:00 |
| node CPUs | 40 physical (`NCPU_DDF = NCPU_killms = 40` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `08:59:17` |
| elapsed_s | 32 357 |
| maxrss_gib | 628.22 GiB (step value over 12 ranks; ~52.35 GiB per rank/node) |
| averss_gib | 623.61 GiB (~51.97 GiB per rank/node) |
| total_cpu_s | 6 738 163 s |
| cpu_capacity_threads | 480 (12 × 1 × 40) |
| cpu_cores_avg | 208.24 (17.35 per node) |
| cpu_efficiency_pct | 43.38 % |
| energy_j | 79 679 203 J (79.68 MJ, 22.13 kWh; 2.46 kW average over 32 357 s) |

The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits` and
`image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback` appears in
`logs/`, and the smoke check against `tests/data/smoke_reference_lotss.json` is `PASS`
(mean 6.3562e-06 vs 6.2951e-06; std rel 1.49 %; p1/p99 abs 3.92e-06/3.67e-06; max rel
7.14 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 315.81 GiB** (`1 412 838 926 807` bytes; `du -sh` rounds to 1.3T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 521.85 GiB | 60 répertoires `*.ddfcache` |
| `SOLSDIR` | 172.76 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.19 GiB | 36 fichiers : 12 `DDF_monitor`, 12 `DDF_io_monitor`, 12 `DDF_register` |
| Logs | 0.12 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 12 nœuds sur Jean Zay](figures/lotss-big-jean-zay-12nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node11` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.

### Run 5 — Jean Zay, 3 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Jean Zay (cpu_p1) |
| partition | cpu_p1 |
| date | 2026-12-26 |
| jobid | 350208 |
| launcher | `slurm/jean-zay-big.slurm` |
| nodes | 3 |
| ntasks_per_node | 1 |
| cpus_per_task | 40 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 1-16:00:00 |
| node CPUs | 40 physical (`NCPU_DDF = NCPU_killms = 40` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `1-01:58:25` |
| elapsed_s | 93 505 |
| maxrss_gib | 681.94 GiB (step value over 3 ranks; ~227.3 GiB per rank/node) |
| averss_gib | 666.52 GiB (~222.2 GiB per rank/node) |
| total_cpu_s | 6 723 544 s |
| cpu_capacity_threads | 120 (3 × 1 × 40) |
| cpu_cores_avg | 71.91 (23.97 per node) |
| cpu_efficiency_pct | 59.92 % |
| energy_j | 63 085 447 J (63.09 MJ, 17.52 kWh; 0.67 kW average over 93 505 s) |

The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits` and
`image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback` appears in
`logs/`, and the smoke check against `tests/data/smoke_reference_lotss.json` is `PASS`
(mean 6.3565e-06 vs 6.2951e-06; std rel 2.86 %; p1/p99 abs 4.6e-07/4.71e-07; max rel
3.50 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 055.43 GiB** (`1 133 256 260 000` bytes; `du -sh` rounds to 1.1T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 261.15 GiB | 51 répertoires `*.ddfcache` |
| `SOLSDIR` | 173.13 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.14 GiB | 9 fichiers : 3 `DDF_monitor`, 3 `DDF_io_monitor`, 3 `DDF_register` |
| Logs | 0.12 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 3 nœuds sur Jean Zay](figures/lotss-big-jean-zay-3nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node2` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.

### Run 6 — Jean Zay, 24 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Jean Zay (cpu_p1) |
| partition | cpu_p1 |
| date | 2026-12-27 |
| jobid | 492069 |
| launcher | `slurm/jean-zay-big.slurm` |
| nodes | 24 |
| ntasks_per_node | 1 |
| cpus_per_task | 40 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 09:00:00 |
| node CPUs | 40 physical (`NCPU_DDF = NCPU_killms = 40` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `06:05:40` |
| elapsed_s | 21 940 |
| maxrss_gib | 664.20 GiB (step value over 24 ranks; ~27.68 GiB per rank/node) |
| averss_gib | 648.57 GiB (~27.02 GiB per rank/node) |
| total_cpu_s | 6 664 149 s |
| cpu_capacity_threads | 960 (24 × 1 × 40) |
| cpu_cores_avg | 303.74 (12.66 per node) |
| cpu_efficiency_pct | 31.64 % |
| energy_j | 95 600 313 J (95.60 MJ, 26.56 kWh; 4.36 kW average over 21 940 s) |

The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits` and
`image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback` appears in
`logs/`, and the smoke check against `tests/data/smoke_reference_lotss.json` is `PASS`
(mean 6.3379e-06 vs 6.2951e-06; std rel 1.23 %; p1/p99 abs 8.47e-07/1.02e-06; max rel
1.11 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 637.15 GiB** (`1 757 878 030 686` bytes; `du -sh` rounds to 1.6T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 844.20 GiB | 72 répertoires `*.ddfcache` |
| `SOLSDIR` | 171.67 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.26 GiB | 72 fichiers : 24 `DDF_monitor`, 24 `DDF_io_monitor`, 24 `DDF_register` |
| Logs | 0.12 GiB | `logs/` |
| Autres | 0.35 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 24 nœuds sur Jean Zay](figures/lotss-big-jean-zay-24nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node23` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.

## Adastra

### Comparaison 6×1 vs 6×2 (LoTSS big)

| Run | Elapsed | CPU efficiency | CPU cores avg | MaxRSS/rank | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 nœuds × 1 rang | 07:38:36 | 21.27 % | 245.1 | 209.15 GiB | 66.90 MJ |
| 6 nœuds × 2 rangs | 05:12:43 | 28.32 % | 326.2 | 139.21 GiB | 48.66 MJ |

### Montée en charge Adastra (1 rang/nœud)

| Run | Elapsed | CPU efficiency | CPU cores avg | MaxRSS/rank | Energy |
| --- | ---: | ---: | ---: | ---: | ---: |
| 6 nœuds × 1 rang | 07:38:36 | 21.27 % | 245.1 | 209.15 GiB | 66.90 MJ |
| 12 nœuds × 1 rang | 05:00:49 | 16.25 % | 374.3 | 201.56 GiB | 82.12 MJ |

### Run 1 — Adastra, 6 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Adastra (GENOA) |
| partition | genoa |
| date | 2026-12-18 |
| jobid | 6300245 |
| launcher | `slurm/adastra.slurm` |
| nodes | 6 |
| ntasks_per_node | 1 |
| cpus_per_task | 192 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 17:00:00 |
| node CPUs | 192 physical (`NCPU_DDF = NCPU_killms = 192` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `07:38:36` |
| elapsed_s | 27 516 |
| maxrss_gib | 209.15 GiB |
| averss_gib | 193.59 GiB |
| total_cpu_s | 6 743 679 s |
| cpu_capacity_threads | 1 152 (6 × 1 × 192) |
| cpu_cores_avg | 245.1 (40.85 per node) |
| cpu_efficiency_pct | 21.27 % |
| energy_j | 66 902 190 J (66.90 MJ, 18.58 kWh; 2.43 kW average over 27 516 s) |

For reference the pipeline step `6300245.0` alone reports 27 510 s elapsed,
6 743 679 s CPU and 66 891 320 J; the job-level value includes the batch wrapper.
The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits`
and `image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback`
appears in `logs/`.

#### Output — Taille du répertoire de données

`du -sb` total: **1 150.17 GiB** (`1 234 989 994 817` bytes; `du -sh` rounds to 1.2T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 355.94 GiB | 6 répertoires `big-mslist.txt.rank_*.ddfcache` |
| `SOLSDIR` | 173.13 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.09 GiB | 18 fichiers : 6 `DDF_monitor`, 6 `DDF_io_monitor`, 6 `DDF_register` |
| Logs | 0.13 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 6 nœuds](figures/lotss-big-adastra-6nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node5` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.

### Run 2 — Adastra, 6 nodes, 2 MPI ranks/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Adastra (GENOA) |
| partition | genoa |
| date | 2026-12-20 |
| jobid | 6324418 |
| launcher | `slurm/adastra.slurm` |
| nodes | 6 |
| ntasks_per_node | 2 |
| cpus_per_task | 96 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 10:00:00 |
| node CPUs | 192 physical (`NCPU_DDF = NCPU_killms = 96` per rank in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `05:12:43` |
| elapsed_s | 18 763 |
| maxrss_gib | 139.21 GiB per rank |
| averss_gib | 129.79 GiB per rank |
| total_cpu_s | 6 120 374 s |
| cpu_capacity_threads | 1 152 (6 × 2 × 96) |
| cpu_cores_avg | 326.2 (54.37 per node) |
| cpu_efficiency_pct | 28.32 % |
| energy_j | 48 662 850 J (48.66 MJ, 13.52 kWh; 2.59 kW average over 18 763 s) |

The two final restored images are present (392 MiB each), no `Traceback` appears in
`logs/`, and the manual smoke check against `tests/data/smoke_reference_lotss.json`
is `PASS` (mean 6.3313e-06 vs 6.2951e-06, abs 3.62e-08; std rel 1.93 %; p1/p99 abs
1.12e-06; max rel 3.28 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 310.31 GiB** (`1 406 930 020 794` bytes; `du -sh` rounds to 1.3T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` |
| Cache DDFacet | 516.47 GiB | 60 répertoires `*.ddfcache` |
| `SOLSDIR` | 172.76 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.06 GiB | 24 fichiers : 6 `DDF_monitor`, 6 `DDF_io_monitor`, 12 `DDF_register` |
| Logs | 0.13 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 6 nœuds × 2 rangs](figures/lotss-big-adastra-6nodes-2rank.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node5`).

### Run 7 — Adastra, 12 nodes, 1 MPI rank/node

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Adastra (GENOA) |
| partition | genoa |
| date | 2026-12-31 |
| jobid | 6334097 |
| launcher | `slurm/adastra.slurm` |
| nodes | 12 |
| ntasks_per_node | 1 |
| cpus_per_task | 192 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 13:00:00 |
| node CPUs | 192 physical (`NCPU_DDF = NCPU_killms = 192` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | `COMPLETED` |
| exit_code | `0:0` |
| elapsed | `05:00:49` |
| elapsed_s | 18 049 |
| maxrss_gib | 201.56 GiB |
| averss_gib | 184.94 GiB |
| total_cpu_s | 6 755 958 s |
| cpu_capacity_threads | 2 304 (12 × 1 × 192) |
| cpu_cores_avg | 374.3 (31.19 per node) |
| cpu_efficiency_pct | 16.25 % |
| energy_j | 82 117 807 J (82.12 MJ, 22.81 kWh; 4.55 kW average over 18 049 s) |

The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits`
and `image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback`
appears in `logs/`, and the smoke check against `tests/data/smoke_reference_lotss.json`
is `PASS` (mean 6.3188e-06 vs 6.2951e-06, abs 2.37e-08; std 0.0013145 vs 0.0013136,
rel 0.06 %; p1/p99 abs 2.65e-06/2.73e-06; max rel 2.43 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 305.81 GiB** (`1 402 104 287 875` bytes; `du -sh` rounds to 1.3T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 511.91 GiB | 60 répertoires `*.ddfcache` |
| `SOLSDIR` | 172.76 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.11 GiB | 36 fichiers : 12 `DDF_monitor`, 12 `DDF_io_monitor`, 12 `DDF_register` |
| Logs | 0.13 GiB | `logs/` |
| Autres | 0.35 GiB | DicoModel, parset, fichiers de contrôle |

#### Output — Profil mémoire et I/O

Pic mémoire surveillé par nœud : **169,4–189,9 GiB** (moyenne 180,4 GiB), sur
`DDF_monitor` ; les CSV bruts restent dans le répertoire de run.

### Run 8 — Jean Zay, 1 node, 1 MPI rank/node (two jobs)

#### Input — Configuration SLURM

| Field | Value |
| --- | --- |
| machine | Jean Zay (cpu_p1) |
| partition | cpu_p1 |
| date | 2026-12-29 (job 1), 2027-01-01 (job 2) |
| jobid | 533885 (job 1, TIMEOUT) + 774434 (job 2, restart) |
| launcher | `slurm/jean-zay-big.slurm` |
| nodes | 1 |
| ntasks_per_node | 1 |
| cpus_per_task | 40 |
| threads_per_core | 1 |
| exclusive | true |
| time_limit | 71:00:00 (job 1), 100:00:00 (job 2) |
| node CPUs | 40 physical (`NCPU_DDF = NCPU_killms = 40` in the run cfg) |

#### Output — sacct

| Field | Value |
| --- | --- |
| state | job 1 `TIMEOUT`; job 2 `COMPLETED` |
| exit_code | job 1 `0:0` (TIMEOUT); job 2 `0:0` |
| elapsed | `71:00:00 + 03:37:15 = 74:37:15` |
| elapsed_s | 255 600 + 13 035 = 268 635 |
| maxrss_gib | 692.80 GiB (job 1) / 328.81 GiB (job 2) — Slurm step aggregate anomaly, not physical |
| averss_gib | 692.80 GiB (job 1) / 328.81 GiB (job 2) |
| total_cpu_s | 6 803 139 s (steps `.0`: 6 418 689 + 384 450 s) |
| cpu_capacity_threads | 40 (1 × 1 × 40) |
| cpu_cores_avg | 25.3 |
| cpu_efficiency_pct | 63.31 % |
| energy_j | 62 660 509 J (62.66 MJ, 17.41 kWh; 0.233 kW average over 268 635 s) |

The 1-node run was executed as two jobs: the first job (`533885`) reached the 71 h
time limit and was cancelled, and the second job (`774434`) restarted from the
existing run directory and completed in `03:37:15`. Elapsed, CPU efficiency and
energy aggregate the two jobs; peak memory is the maximum of the two attempts.
The two final restored images are `image_full_ampphase_di_m.NS.app.restored.fits`
and `image_full_ampphase_di_m.NS.int.restored.fits` (392 MiB each); no `Traceback`
appears in `logs/`, and the smoke check against
`tests/data/smoke_reference_lotss.json` is `PASS` (mean 6.3711e-06 vs 6.2951e-06,
abs 7.6e-08; std rel 3.11 %; p1/p99 abs 1.73e-06/2.27e-06; max rel 2.94 %).

#### Output — Taille du répertoire de données

`du -sb` total: **1 002.72 GiB** (`1 076 665 846 876` bytes; `du -sh` rounds to 1.0T).

| Poste | Taille | Détail |
| --- | ---: | --- |
| MS après run | 472.13 GiB | 24 répertoires `.ms` (133 GiB à l'extraction ; colonnes/solutions ajoutées par le pipeline) |
| Cache DDFacet | 208.41 GiB | 26 répertoires `*.ddfcache` |
| `SOLSDIR` | 173.13 GiB | solutions et produits de calibration |
| Images FITS intermédiaires | 133.68 GiB | 339 fichiers `*.fits` hors images restaurées finales |
| Images restaurées finales | 0.76 GiB | 2 fichiers (392 MiB chacun) |
| Solutions `.npz` | 13.98 GiB | `DDS*_merged.npz` / `*_smoothed.npz` |
| CSV monitoring | 0.13 GiB | 6 fichiers : 2 `DDF_monitor`, 2 `DDF_io_monitor`, 2 `DDF_register` |
| Logs | 0.16 GiB | `logs/` |
| Autres | 0.34 GiB | DicoModel, parset, fichiers de contrôle |

Inodes: `find | wc -l` = `du --inodes -s` = **6 163** entries
(5 386 files, 561 directories, 216 symlinks).

#### Output — Profil mémoire et I/O

`DDF_monitor` peak per node: **62.69 GiB** (job `533885`, `r2i7n29`) and
**57.16 GiB** (job `774434`, `r1i6n7`); maximum across both jobs **62.7 GiB/node**.
`memTotal` is 186.78 GiB; swap stays at 0. Raw CSVs remain in the run directory.
