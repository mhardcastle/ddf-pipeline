# The LoTSS context

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

ddf-pipeline was written to reduce one radio sky survey, one observation after
another, unattended. This page says what that survey is, what it demands, how
the pipeline's design follows, and how the published papers compare with this
tree.

## What LoTSS is

The LOFAR Two-metre Sky Survey (LoTSS) maps the northern sky at 120–168 MHz
(Shimwell et al. 2019), using LOFAR's High Band Antenna (HBA) stations spread
over the Netherlands and beyond. The survey splits the sky into 3,168
overlapping pointings (`misc/LoTSS_grid_hba_progress.txt` lists them). Each
pointing is observed 8 h, targeting 6″ resolution and about 100 µJy/beam.
Data Release 1 covers 424 square degrees with 325,694 sources at median
71 µJy/beam (Shimwell et al. 2019). A survey this size must run unattended.

## Why the data is hard to calibrate

LOFAR observes at low frequency with a wide field, 2–10° (Tasse et al. 2021).
Two effects change across the field: the ionosphere and station beams. These
are *direction-dependent* errors; one correction per station for the whole sky
cannot remove them.

So calibration solves per station and per *direction*, multiplying unknowns.
Too many unknowns let the solver fit data too well and absorb missing emission
from the model, especially extended sources (only short baselines see them).
Most of the pipeline's design answers this ([The self-calibration
loop](self-calibration-loop.md)).

## What the pipeline starts from

A first direction-independent calibration (prefactor) is assumed done. Input
per pointing: 25 Measurement Sets (MSs), each holding 10 sub-bands of 195 kHz
= 1.95 MHz, two channels per sub-band, 8 s time steps (Shimwell et al. 2019).
This explains the two lists: self-calibration on the full band takes too long,
so early rounds use a quarter of the data and the model is finished on all of
it. `make_mslists.py` keeps one MS in four from the third, giving 6 of 25
("60 sub-bands" of the papers against 240). The band has 244 sub-bands, so
the last MS is partly full.

Terms: *facet* = image piece with its own correction; *Jones matrix* =
complex 2×2 response of a station to two polarisations (a full one has four
complex numbers); *restoring beam* = Gaussian giving image resolution;
*Stokes parameters* I,Q,U,V describe polarisation; *cube* = images stacked in
frequency; *TEC* = total electron content.

## The two papers

Shimwell et al. 2019 section 2.3 gives the version-1 strategy; Tasse et al.
2021 gives version 2 (its Algorithm 1). Differences:

| | Version 1 | Version 2 |
| --- | --- | --- |
| Against absorption | baselines above 1.5 km, normalised solutions | smoothing of solutions in time and frequency |
| DI calibration | left to prefactor | inside the pipeline, full Jones matrices |
| Final calibration | amp+phase every 1 min | 0.5–1 min solve, then a slow ~43 min solve |

Tasse et al. report version 1's normalisation produced haloes around extended
sources and some very bright fields did not converge. This tree follows
Algorithm 1:

| Algorithm 1 | What it does | In `main()` |
| --- | --- | --- |
| 1.1 | first image without DD corrections | `image_dirin_SSD_init`, `_SSD`, `_SSD_m` |
| 1.2 | clustering into directions | `clusterGA` |
| 1.3 | image with facets | `image_dirin_SSD_m_c` |
| 1.4 | DI solve, full Jones | `DIS0` |
| 1.5 | image of corrected data | `image_dirin_SSD_m_c_di`, `_di_m` |
| 1.6 | flux-scale bootstrap | `NotImplementedError` |
| 1.7 | phase-only DD solve | `DDS0` (ordinary solve; phase-only is in `image_phase1`) |
| 1.8–1.10 | image, DD solve, image | `image_phase1`, `DDS1`, `image_ampphase1` |
| 1.11–1.12 | DI solve, image | `Predict_DI1`, `DIS1`, `image_ampphase1_di` |
| 1.13 | DD solve on all data | `DDS2_full` |
| 1.14–1.15 | DI solve on all data, image | `Predict_DDS2`, `DIS2_full`, `image_full_ampphase_di`, `_di_m` |
| 1.16–1.17 | DD solve, slow DD solve | `DDS3_full`, `DDS3_full_slow` |
| 1.18 | final image | `image_full_ampphase_di_m.NS` |
| 1.19 | astrometric correction | `offsets.py`, `ddf_shift` (fails here) |

Low-resolution images run between 1.17 and 1.18 if `low_psf_arcsec` is set.

## Paper claims in this tree

| Claim | Where | Here |
| --- | --- | --- |
| 20,000×20,000 pixel images, 1.5″ pixels | Shimwell 2.3 | defaults |
| beam 12″ on small list, 6″ final | Shimwell 2.3 | defaults |
| 45 facets | Shimwell 2.3 | default `ndir` |
| solutions every 60 s and 1.95 MHz | Shimwell 2.3 | `dt_slow=1`, one solution per MS |
| automask 15, 10, 5 σ | Shimwell 2.3 | in part: three of four entries read; defaults 15/10/10, recent parsets 15/5/5 |
| TGSS mask | Shimwell 2.3 | holds (`tgss`) |
| calibration on baselines >1.5 km | Shimwell 2.3 | only `tier1.cfg`; recent parsets `uvmin=0.1` |
| 20″ low-res image, baselines cut 25.75 km | Shimwell 2.3 | holds with `low_psf_arcsec=20` |
| three low-res passes | Shimwell 2.3 | holds |
| extended islands >2,000 px above 3σ | Shimwell 2.3 | options exist; input image from bootstrap, cannot run |
| bootstrap vs VLSSr/WENSS, 40″/10″ | Shimwell 2.3 | set in parsets; raises `NotImplementedError` |
| astrometry vs Pan-STARRS within 60″, `emcee` | Shimwell 2.3 | `offsets.py` does; stage does not finish |
| DI interval from target SNR | Tasse 3.1 | `give_dt_dnu`, `T=10` |
| TEC + polynomial smoothing | Tasse 3.2 | default `TEC,PolyAmp` |
| DD solves 0.5–1 min | Tasse 3.3 | `dt_slow=1`, `dt_fast=0.5` (Algorithm 1 writes 1 min for 1.16) |
| slow solve ~43 min | Tasse 3.3 | `dt_very_slow=43.63` |
| very-low-res cubes, baselines 1.6 km | Tasse 3.4 | value in unreachable code |
| 3 frequency chunks | Tasse 3.4 | `spectral_restored` raises |
| QU cubes 480 planes | Tasse 3.4 | `polcubes` raises |
| Stokes V image | Tasse 3.4 | after `return`: unreachable |
| several observations of one field | Tasse Algorithm 2 | via `inputmodel` options |
| ~5 days/pointing on 32 cores and 192 GB | Tasse 3.6 | not measured here |

## Configurations and survey choices

Defaults of `utils/parset.py` are not the survey configuration
([Example parsets](../reference/example-parsets.md)). Three differences stand
out:

- `normalize`: default `BLBased`; recent parsets `None` (smoothing replaces it).
- `NIterKF`: default gives 1 iteration to `DDS0`/`DDS1`; recent parsets give 6
  (other entries already 6; DI solves ignore it).
- `colname`: default `CORRECTED_DATA`; several parsets `DATA`.

One simulated run with four survey values changed together gave final noise
1.31 against 10.05 mJy/beam for defaults ([What the pipeline
does](pipeline-stages.md#the-same-data-with-the-survey-values)). It credits
none of the four alone and says nothing of real data. Most survey parsets
also switch on stages that stop this branch.

## Where this tree stands

This is development line 0.1.0 on branch `HackathonRennes_June26_Adastra_CI`,
with a validated MPI mode (Adastra and Jean Zay, 1–12 nodes, 1–2 ranks per
node; see [Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md)).
The self-calibration loop of Algorithm 1 runs from first image to final image.

| Published stage | State |
| --- | --- |
| DI and DD loop | runs |
| Low-resolution images | runs |
| Bootstrap | raises `NotImplementedError` |
| Astrometric correction | fits offsets, cannot apply |
| Frequency-band images | raises `NotImplementedError` |
| Polarisation cubes | raises `NotImplementedError` |
| Stokes V, dynamic spectra, compression, `summary.txt` | after `return`: unreachable |

## Related

- [What the pipeline does](pipeline-stages.md)
- [The self-calibration loop](self-calibration-loop.md)
- [Bootstrap and astrometry](bootstrap-and-astrometry.md)
- [Example parsets](../reference/example-parsets.md)
- [Versions](../../VERSIONS.md)
