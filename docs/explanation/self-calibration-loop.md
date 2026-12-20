# The self-calibration loop

*[All explanations](README.md) · [ddf-pipeline](../README.md)*

The heart of ddf-pipeline is a loop: make an image, use it as the sky model,
measure the errors, correct, and make a better image. This is
*self-calibration*: the data calibrates itself. This page explains why the
loop works, why it has this shape, and what can go wrong. For the ordered
steps see [What the pipeline does](pipeline-stages.md).

## Why a loop can improve on its starting point

Calibration needs a sky model; on a real observation the only model source is
the data. That sounds circular; it works for two reasons:

1. The strongest sources survive bad calibration. Their position and rough
   brightness can be read from the first image even if errors scattered flux.
2. There are far more measurements than unknowns. With 40 stations there are
   780 baselines but only 40 gains to find per direction.

A rough model of bright sources pins down the gains, corrected data shows
fainter sources, the model improves, the gains improve.

## The two variables that alternate

The loop fixes one and solves the other, in turn:

| Step | Fixed | Solved for | Program |
| --- | --- | --- | --- |
| Imaging and deconvolution | gains | sky | `DDF.py` |
| Calibration | sky | gains | `kMS.py` |

In `main()` this appears as `CurrentBaseDicoModelName` (sky) and
`CurrentDDkMSSolName` (gains). Each image starts from the previous model.

## What goes wrong: absorption

Direction-dependent calibration has many unknowns: one gain per station,
direction, time interval and frequency interval. When the sky model lacks a
real source, the solver can bend the gains so the prediction matches the data.
The source disappears from the corrected data: it is *absorbed* into the
solutions. The next image does not show it, so it never enters the model.
[Tasse et al. 2021](https://doi.org/10.1051/0004-6361/202038804) show this on
simulations; extended emission suffers most because only short baselines see
it.

So the sky model must be complete, and the gains must not be too free. Most
of the pipeline's structure serves one of these needs.

## Defence 1: reduce the freedom of solutions

**Smoothing.** After each DD solve except the slowest, `SmoothSols.py`
replaces raw gains by a fit (`smoothingtype`, default `TEC,PolyAmp`): phases
follow an ionospheric *total electron content* (TEC) model across frequency,
amplitudes follow a polynomial in time per station, frequency band and
direction. Most freedom disappears: at each time step, phases come down to a
few numbers instead of one per frequency. Tasse et al. report 20× fewer free
parameters on 8-h pointings solved every 30 s and 2 MHz, and >60 % recovery of
injected faint extended sources omitted from the model. So smoothing reduces
absorption; it does not remove it. The LoTSS parsets rely on smoothing and set
`normalize=['None','None','None']`.

**Long intervals.** More data per solution means better conditioning.
`DDS3_full_slow` uses one solution per 43.63 minutes (`dt_very_slow`); it runs
after `DDS3_full` and solves only what is left (`--PreApplySols`). The interval
must be long enough to be well conditioned, short enough to follow change.

**Fewer directions.** More directions describe the ionosphere better but add
unknowns, cost time, and leave fewer sources per direction.

**Careful start.** KAFCA is a *Kalman filter*. `DDS0` and `DDS1` use
`CovQ=0.02` (expect small changes between intervals); later solves use 0.1.

## Defence 2: only trust what is in the mask

A false source is as dangerous as a missing one: calibration bends gains to
fit it and the next image reinforces it. From `image_phase1` on,
`mask_dicomodel` removes model components outside the mask after each image
that feeds a solve. Both the next calibration and next image continue from
the filtered model ([Masks](masks.md)).

## Defence 3: phases before amplitudes

`image_phase1` applies phases only (`apply_sols[0]='P'`). Amplitudes wait
(`image_ampphase1`, `'AP'`). Phase errors move flux around; amplitude solutions
can make flux appear or vanish, riskier while the model is poor.

## Why two kinds of calibration

A direction-independent solve (`DIS0`, `DIS1`, `DIS2_full`) finds one
correction per station for the whole sky with full 2×2 Jones matrices
(`di_cal_mode`, default `IFull`, four complex numbers). Tasse et al. show all
four are needed: terms mixing polarisations follow a differential Faraday
rotation across the array. A DD solve (`DDS0`..`DDS3_full_slow`) finds one
scalar per station and direction.

The first DI solve repairs what prefactor left: Tasse et al. found small errors
in the preparatory calibration limit dynamic range near bright sources, not
good enough to start DD calibration.

`DIS1` and `DIS2_full` have a subtlety: by then the DD errors are known, so
the model must carry them. Before these solves a `DDF.py` in `Predict` mode
with solutions applied writes `DD_PREDICT` with DD errors included
(`Predict_DI1`, `Predict_DDS2`). The DI solve then finds only what is left.
That is why they return to the original column `o['colname']`; each overwrites
`DATA_DI_CORRECTED`.

## Why a small list, then a full list

Self-calibration needs many rounds, each expensive. A sky model is much less
demanding than an image: it holds sources and spectra, which barely depend on
which part of the band they came from. A model from a quarter of the band can
calibrate the whole band; its higher noise is why the last rounds and final
image use all data. The switch comes after `image_ampphase1_di`; from
`DDS2_full` on every step reads `full_mslist`, and the small-list cache is
cleared. `make_mslists.py` samples every fourth MS (not the first quarter), so
the model covers the whole band.

## Time and frequency intervals

A solution assumes constant gain within its interval. Too long averages over
real change; too short follows noise.

- The ionosphere moves within minutes, so DD solves use `dt_slow=1` minute.
  `DDS3_full` uses `dt_fast=0.5` on all data with the best model.
- In frequency the default is one solution per MS, so the width of an MS sets
  the interval: 1.95 MHz on LoTSS data.
- DI solves compute the interval from the data to reach signal-to-noise 10
  through `give_dt_dnu` ([Driving DDFacet and
  killMS](driving-ddfacet-and-killms.md)).

## What the loop does not do

There is no convergence test. It runs a fixed sequence and stops at the end;
it does not measure whether an image improved, repeat a round that failed to
help, or stop a diverged round. Each program only has to exit 0. A measurement
after the run is therefore necessary: see [What the pipeline
does](pipeline-stages.md#measured-results) and [Check the
quality](../how-to/quality-checks.md). The number of rounds is a fixed design
choice; a parset cannot add one.

## Related

- [What the pipeline does](pipeline-stages.md)
- [Masks](masks.md)
- [Driving DDFacet and killMS](driving-ddfacet-and-killms.md)
- [LoTSS context](lotss-context.md)
- [Quality control](../quality-control.md)
