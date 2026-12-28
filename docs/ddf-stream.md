# ddf-stream: column-free, on-the-fly DDF/kMS on Adastra

Summary of the design note *Streaming ddf-pipeline: column-free, on-the-fly DDF/kMS
calibration on Adastra* (18 Nov 2026), which is the reference for the numbers below. The
note itself is in this directory:
[`streaming-ddf-pipeline-adastra.pdf`](streaming-ddf-pipeline-adastra.pdf). This page keeps
the operational parts next to the code that implements them.

Code: `scripts/pipeline_noWriteCol.py`, on the `HackathonRennes_June26_Adastra` lineage of
DDFacet, killMS and ddf-pipeline. The column-writing `scripts/pipeline.py` is unchanged.
Whether `pipeline_noWriteCol.py` becomes the standard is a decision still open.

## Why

LoTSS on LOFAR HBA (120–168 MHz, 1.4:1) never stressed disk or bandwidth. A full SKA-LOW
observation does both:

| | |
| --- | --- |
| Stations / baselines | 350 / 61,075 |
| Duration / integration | 6 h / 8 s (2,700 integrations) |
| Band | 100–350 MHz, 100 kHz channels (2,500) |
| MS layout | 400 Measurement Sets |
| Visibilities | ~1.6 × 10¹² complex, 4 correlations |
| `DATA` column alone | ~13 TB (single precision) |
| On disk (flags, UVW, weights) | ~20 TB |
| Adastra quota | 35 TB |

The three extra columns `pipeline.py` writes would add another ~13 TB: the classic
two-stage chain does not fit. The band is also 3.5:1 wide, so the beam changes size by
3.5× across it: errors far from the phase centre that LOFAR hid become visible, and masks,
restore and SSD3 island models have to be built per band.

## What it does, and how it differs from `pipeline.py`

No column is ever written: the MSs stay read-only and DI/DD Jones are applied as the data
stream through DDFacet and killMS. Weights live in an `IMAGING_WEIGHT.zarr` sidecar, and
solutions are zarr stores read lazily per MS.

| Stage | `pipeline.py` | `pipeline_noWriteCol.py` |
| --- | --- | --- |
| Data used | subset `mslist`, then `full_mslist` | one big `mslist` (all MSs, all bands) throughout |
| DI images | subset of bands | full band |
| DI solve (DIS0) | kMS on a `PREDICT` column, writes `DATA_DI_CORRECTED` | kMS `--ForceDISolve`, predicts from the DicoModel, writes nothing |
| DI-corrected images | read `DATA_DI_CORRECTED` | read `DATA`, apply DIS0 on the fly |
| DD phase solve (DDS0) | on the corrected column | DI applied on the fly inside kMS and DDF |
| DD amp+phase | DDS1, then DDS3_full + DDS3_full_slow on `full_mslist` | Fast + Slow (same settings) before `ampphase1` |
| Final image | `image_full_*` after the full-band stage | `image_ampphase1` is already full band |
| Imaging weights | `IMAGING_WEIGHT` column | `IMAGING_WEIGHT.zarr` per MS |
| Solutions | `.npz` | `.zarr`, lazy and MS-aware |

One pass of the chain instead of two, no columns, no repeated full-band DD solve and
re-imaging.

Not yet in `pipeline_noWriteCol.py`: DIS1 (DI re-solved with the DD solutions in the
predict) and a second DD round on the deeper model. Accepted differences: the DI ClipCal
clips the DI-corrected data rather than the residual, and the Slow solve runs at the
`--TChunk` length (6 min) instead of `dt_very_slow`, because kMS clamps solution intervals
to the chunk.

## What had to be built

**Streaming corrections.** DI Jones applied on the fly in both codes (`--Data-ApplyJonesCorr`,
kMS `--ApplyJonesCorr` / `--PreApplySols`); kMS predicts from the DicoModel
(`--ForceDISolve`); imaging weights in `IMAGING_WEIGHT.zarr` (`--Cache-Weight=reset` wherever
they change); DI-corrected weights scaled by the inverse gain norm; singular Jones flagged,
not zeroed; ClipCal on DI-corrected visibilities.

**Solutions storage.** `SolsZarrIO`: chunked zarr, lazy per-MS reads of the
time/frequency/antenna slices actually needed. `--Misc-AlignSolsDomainsToMS 1` lets an
external solution file (here the LoTSS DDS3_full solutions, solved for other stations,
times, frequencies and pointing) be laid onto the SKA-LOW MSs: time and frequency tiled
periodically, phase rebuilt from the fitted TEC + constant-phase model, antennas mapped
positionally, directions rotated rigidly to the new phase centre.

**Calibration parity.** DI solve with CohJones and `di_cal_mode`; Fast/Slow DD settings
identical to `DDS3_full` / `DDS3_full_slow`; `ThSolve` on DD solves with inactive directions
written as J=1 and excluded from smoothing.

**Beam and band.** EveryBeam array factor kept complex (only the real part was used, wrong
in the sidelobes); astropy's automatic IERS download disabled (it was triggered by the
sky-to-station transforms in every process); telescope loaded once per MS; directions
converted in one vectorised astropy call; telescopes use the `skala40_wave` element
model. Restore and SSD3 island models built per band (`GiveModelImageBands`); MFS masks
(`mask_from_mfs`).

**Simulation.** Empty MSs from `generate_ms_set_simms.py`, with a proper `PHASED_ARRAY`
subtable checked against EveryBeam; DD effects simulated (DicoModel + DD solutions + beam
predicted into `DATA`); thermal noise from integration time, channel width and station
diameter using the Galactic spectrum (`--Predict-InjectNoise`); the whole setup automated.

**MPI and performance.** Several MPI ranks per node; one log per rank and rank labels;
`--kill-on-bad-exit`; per-rank FFTW wisdom; `uvmax`/`wmax` estimated without scanning the
data; metadata read from subtables; parallel chunk loading; async kMS read-ahead; correct
cache keys for beam, kMS Jones and BDA; `chunk_ms_time.py` to split MSs in time.

**Platform (Adastra).** Cray CCE OpenMP runtime kept out of the Python processes;
node-local staging of the Python stack (`scripts/ddf-pystage`); monitoring with `ctop` and
`MemMonitor.py`.

## Running it

### Install

`install/install_uv_adastra.sh` (or `install/install_uv.sh` on another machine) clones
DDFacet and killMS next to ddf-pipeline, both on `HackathonRennes_June26_Adastra`, and
builds them in a Python 3.12 venv. On Adastra, the C extensions **must** be built with GCC
and GNU OpenMP: `install_uv.sh` has `export CC=gcc` to uncomment; our Adastra installer
loads `gcc-native/14`, which has the same effect. Built with Cray CCE, the extensions
depend on the CCE OpenMP runtime — the runtime the job strips, after which they may fail
to load.

### Data

The test set is built from `LoTSS_example_field.tgz` (2.1 GB, see [Datasets and data access](data.md)): a real
LoTSS field predicted into empty SKA-LOW AA4 MSs.

```bash
cd <run directory>
tar xzf LoTSS_example_field.tgz          # creates LoTSS_example_field/
```

**Size it before you build it.** `--dry-run` prints the frequency plan and the size
estimate, and writes nothing. Two knobs decide the cost, and they are independent:

- `--nMS` splits the **band**: each MS carries `(f1-f0)/df/nMS` channels. The report's
  production layout (`nMS=400`, 100 kHz) gives ~6 channels per MS; a coarse split such as
  `nMS=4` gives 625 channels per MS, so each MS is ~100× heavier at the same time span.
- `--dT` with `--dt` (or `--num-time-steps`) sets the **time** axis: rows per MS are
  `n_baselines × n_steps`.

`DATA` alone is `rows × channels × 4 correlations × 8 bytes`; simms first writes three
columns and the script trims to `DATA`. Measured with the 350-station AA4 layout
(61,425 baselines including autocorrelations), 4 MS:

| layout | steps | channels/MS | rows/MS | `DATA`/MS after trim | 4 MS |
| --- | --- | --- | --- | --- | --- |
| `--nMS 4 --dT 80 --dt 8` | 10 | 625 | 614,250 | 13 GB | **52 GB** |
| `--nMS 4 --dT 800 --dt 8` | 100 | 625 | 6,142,500 | 129 GB | 518 GB |
| `--nMS 400` (report), 6 h | 2,700 | ~6 | 165,847,500 | ~33 GB | 13 TB for 400 MS |

A functional test is the first row. The report's 400-MS / 6 h set is ~20 TB on disk and
does not fit the 35 TB quota with columns.

1. **Empty MSs** (1 node; relaunch if it runs out of time, it resumes):
   `generate_ms_set_simms.py --nMS 400 --f0 100e6 --f1 350e6 --df 100000
   --num-time-steps 2700 --dT 21600 --telescope LoTSS_example_field/ska1_low_aa4_telescope.tm
   --n-stations 350 --ra-deg 170 --dec-deg -10 --date UTC,2025/3/31 --start-utc 12:00:00
   --outdir ms_output --ms-list ms_list.txt`. `--keep-every 8` keeps 50 MSs across the
   band (the 50-node set); `--task-id`/`--num-tasks` default to `$SLURM_PROCID`/`$SLURM_NTASKS`,
   so several tasks create MSs in parallel.
2. **Predict the sky into `DATA`** with DDF in `--Output-Mode Predict`, using
   `--Predict-InitDicoModel`, `--DDESolutions-DDSols ...smoothed.zarr`,
   `--Misc-AlignSolsDomainsToMS 1`, `--Predict-InjectNoise='Diam:39m'` and a fixed
   `--Misc-RandomSeed`.
3. **Optional time split**: `chunk_ms_time.py mslist.txt --nMS 2` writes virtual MSs
   (casacore reference tables, no data copy) and `mslist.chunked.txt`. More independent
   work units per rank.

### Run

Copy the direction catalogue before the pipeline, after `scripts/cleanup.sh` (which deletes
`image_*`):

```bash
scripts/cleanup.sh
cp LoTSS_example_field/Template_big.ToPredict.NodesCatAll.npy \
   image_dirin_SSD_m.npy.ClusterCat.npy
```

That file makes the pipeline skip `clusterGA`, so the DD solve uses the same directions as
the simulated DD effects.

Then, from the run directory:

```bash
DDF_REPO=<repo> scripts/sbatch_log <repo>/slurm/adastra-stream.slurm --account=<project> --nodes=10
```

`slurm/adastra-stream.slurm` carries the environment the note says is mandatory: two MPI
ranks per node of 96 cores, the CCE strip, `ddf-pystage`, `OMP_NUM_THREADS=1`,
`MALLOC_ARENA_MAX=4`, `MPICH_SMP_SINGLE_COPY_MODE=NONE`, the CXI fork-safety variables,
`srun --label --kill-on-bad-exit=1`.

The configuration used for the runs below is `ska-low-simulation.cfg`: `mslist` and
`full_mslist` are the time-split lists, `colname=DATA`, `chunk_hours=0.1`, `imsize=20000` at
1.5″ (8.3°), SSD3, EveryBeam, `ndir=45`, `NCPU_DDF = NCPU_killms = 96`, `light_io=True`,
`monitor_dir=.`.

### Profiling

The pipeline starts `MemMonitor.py` and `IOMonitor.py` itself, and every DDFacet image,
killMS solve and `clusterGA` writes register markers. Profiles go to
`$DDF_MONITOR_DIR/DDF_monitor.*.csv`; `monitor_dir=.` in the cfg keeps one profile per run.
Plot with `DDF_MONITOR_DIR=$PWD MemMonitor.py --Mode PlotOnce:3`.

## Problems met on Adastra, and the fix in the job

| Symptom | Cause | Fix |
| --- | --- | --- |
| Random worker aborts at `fork()` (`double free`, SIGIOT); a rank dies every 1–2 runs | two OpenMP runtimes in one process: Cray CCE's libgomp shim for the gridder, GNU libgomp for pyfftw | strip `/pe/cce/` from `LD_LIBRARY_PATH`, and fail if it is still there |
| A rank looks hung for ~60 min | one Python import stuck on a Lustre OST; cold imports take 30 s on a compute node, 23 min on a login node | `ddf-pystage run` (node-local tmpfs, ~1.5 s imports) |
| Other ranks wait in `MPI_Barrier` until walltime | no abort propagation | `srun --kill-on-bad-exit=1` |
| Unreadable, interleaved logs | all ranks writing to one file | `srun --label`, one DDF log per rank |
| Memory spikes, `/dev/shm` full (capped at 50 % of RAM) | many workers per rank, shared caches | `OMP_NUM_THREADS=1` (and BLAS), `MALLOC_ARENA_MAX=4` |
| Possible fork + RDMA problems on Slingshot | workers forked inside MPI ranks | `CXI_FORK_SAFE=1`, `CXI_FORK_SAFE_HP=1`, `FI_MR_CACHE_MONITOR=kdreg2` |
| Crash with no Python context | — | `PYTHONFAULTHANDLER=1` |

## Results

**10 nodes, 20 ranks** (10 sub-bands × 2 time chunks, 20 virtual MSs): whole chain to
`image_ampphase1` in **10.3 h**. Local rms around the test sources drops 3–7× from the DI
image to `image_ampphase1`:

| Source | Peak DI → ampphase1 | Local rms DI → DI-corr → phase1 → ampphase1 (µJy) |
| --- | --- | --- |
| S1 | 1.79 → 1.71 Jy | 93 → 63 → 37 → 30 |
| S2 | 200 → 240 mJy | 111 → 73 → 39 → 29 |
| S3 | 34 → 48 mJy | 138 → 63 → 38 → 26 |
| S4 | 2.36 → 2.49 Jy | 278 → 63 → 56 → 42 |

**50 nodes, 100 ranks** (50 sub-bands × 2 chunks): reached the end of `image_phase1` and
`DDS1_Fast`, then hit the 12 h walltime in the Slow solve. `image_phase1` took ~3.6 h
against ~1.8 h at 10 nodes because a single large extended island went through the SSD3 GA
step serially on one node; `ga_island_size` now keeps such islands out of the GA step.
Local rms after phase1: 16–20 µJy, consistent with 5× more data.

### Jean Zay smoke runs (2026-12-28)

On Jean Zay cpu_p1, on the June26 simulated dataset (12 MS,
`mslist = full_mslist = big-mslist.txt`, `NCPU_DDF = NCPU_killms = 40`, fresh copies of
`Sim` with no `table.lock`), `pipeline_noWriteCol.py` reached `image_ampphase1` with
2 nodes × 1 rank (job `537478`, `COMPLETED 0:0`, `00:09:52`) and 6 nodes × 1 rank
(job `537643`, `COMPLETED 0:0`, `00:07:12`), with `image_ampphase1.app.restored.fits`
and `.int.restored.fits` present and no `Traceback`. The driver stops at
`image_ampphase1`; DIS1 and the second DD round are not yet ported. These runs used
`DDF_SMOKE_CHECK=0`: the June26 reference targets `image_full_ampphase_di_m.NS.*` and
its statistics differ from the `image_ampphase1` output; a dedicated noWriteCol
reference is still to be pinned.

## Open items

- Add DIS1 and a second DD round, to reach the LoTSS final-image depth.
- Slow DD solve: interval set by `--TChunk` (6 min) rather than `dt_very_slow`.
- Weight normalisation across bands and time chunks (currently per chunk and per MS).
- End-of-pass MPI grid reduction and rank-0 cache writes on Lustre (~1.5 h of the ~10 h
  first 4-MS run); measure with the rank 1–3 logs.
- Upstream: build DDFacet under `PrgEnv-gnu` with an RPATH to GNU libgomp, and check for
  mixed OpenMP runtimes at start-up.
- 50-node run: rerun with `ga_island_size`, and test MPI `SmoothSols` on Adastra.
