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
| code versions | ddf-pipeline `e2c37cc`, DDFacet `9342496d`, killMS `eb27de4` |

## Run 1 — Adastra, 6 nodes, 1 MPI rank/node

### Input — Configuration SLURM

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

### Output — sacct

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

### Output — Taille du répertoire de données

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

### Output — Profil mémoire et I/O

![Monitoring CPU, mémoire et I/O du run LoTSS 6 nœuds](figures/lotss-big-adastra-6nodes.png)

Généré par `MemMonitor.py --Mode PlotOnce:3` depuis une copie anonymisée des CSV de
monitoring (hôtes remplacés par `node0`…`node5` ; les CSV bruts restent dans le
répertoire de run). De haut en bas : CPU par nœud (rang 0, médiane et bande 10–90 %
des autres), mémoire par nœud et I/O agrégé.
