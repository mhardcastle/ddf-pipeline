# Calibration

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

[The measurement equation](measurement-equation.md) says what happens to a
signal between the sky and the recorded numbers. *Calibration* goes the other
way: it finds how large those effects were in a given observation so they can
be undone. This page answers: how can the errors be measured from the data
itself, what can never be measured, and why are direction-dependent errors so
much harder than the others?

A calibration can also go wrong with no warning: a solver can end normally
with poor solutions, and it can absorb real sources into its corrections.
Understanding how it works is how you recognise these cases.

The page assumes [The measurement equation](measurement-equation.md) and
[Imaging and deconvolution](imaging-and-deconvolution.md).

## Calibration as a fit

Take the simplest case: one complex gain $`g_p`$ per station, and a sky that
is known. A *sky model* describes the sky. From it, visibilities that a perfect
telescope would record can be predicted, as
[Imaging and deconvolution](imaging-and-deconvolution.md#gridding-and-the-fast-fourier-transform)
describes. Call these predictions $`M_{pq}`$. The measurement equation then
says

```math
V_{pq} = g_p\, g_q^*\, M_{pq} + \text{noise}.
```

Calibration looks for the gains that make this hold as well as possible. The
usual measure is the weighted sum of squared differences over all baselines and
samples in a chosen stretch of time and frequency:

```math
\chi^2 = \sum_{p<q} w_{pq}\, \big|\, V_{pq} - g_p g_q^* M_{pq} \,\big|^2.
```

Here $`w_{pq}`$ is the data weight of the visibility. The gains that minimise
$`\chi^2`$ form one *solution*, and the stretch of data they cover is the
*solution interval*.

The fit is non-linear, because two unknowns are multiplied together, so it has
no closed formula and a solver must start from a guess. killMS offers two
solvers, selected by `--SolverType`:

- **CohJones** (the default) minimises $`\chi^2`$ with Levenberg-Marquardt,
  using Wirtinger derivatives
  ([Tasse, 2014a](https://arxiv.org/abs/1410.8706);
  [Smirnov and Tasse, 2015](https://doi.org/10.1093/mnras/stv418)).
- **KAFCA** is a Kalman filter. It follows the gains from one interval to the
  next, constrained by the previous estimate and an assumed rate of change
  ([Tasse, 2014b](https://doi.org/10.1051/0004-6361/201423503)). ddf-pipeline
  uses KAFCA for its direction-dependent solves.

See [Wirtinger calculus](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/wirtinger-calculus.md),
[CohJones](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/cohjones.md)
and
[KAFCA](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/kafca.md).

## Why the data is enough

The fit works because the unknowns belong to the stations and the data belongs
to the baselines. An array of $`N`$ stations has $`N(N-1)/2`$ baselines, so
the number of data values grows as the square of the number of stations, while
the number of gains grows only linearly.

One gain per station for the whole sky leaves a useful invariant: in a product
of visibilities around a triangle of stations, $`V_{pq}V_{qr}V_{rp}`$, each
gain appears once with its conjugate and cancels. The phase of that product,
the *closure phase*, therefore depends on the sky alone.

The ratio also shows which way the limits run. More directions, shorter
intervals, or more parameters per station all reduce the surplus of data over
unknowns.

## What the data cannot determine

Some properties of the gains leave every visibility unchanged, so no amount of
data can reveal them. These are the *ambiguities* of calibration;
[Smirnov (2011)](https://doi.org/10.1051/0004-6361/201116434) describes them
in full. Three matter here:

- **A common phase.** Multiply every station's gain by the same
  $`e^{i\theta}`$; the factors cancel in $`g_p g_q^*`$. Only differences
  between stations are measurable. A solver fixes the absolute phase by its own
  convention, and solutions can differ by one phase per direction, time slot
  and frequency block. The field `HasSolved` and `Stats` in a solution file
  record what was solved; compare phases between stations.
- **Flux scale and position.** Multiply all gains by a real number $`a`$ and
  divide the sky's brightness by $`a^2`$; the visibilities are unchanged. With
  a sky model taken from the data itself, calibration cannot fix the absolute
  flux scale. A phase that grows steadily across the array acts as a shift of
  the whole sky, so absolute positions are also undetermined. Both must come
  from outside: a known calibrator or an existing catalogue. ddf-pipeline's
  flux and astrometric steps are described in
  [bootstrap and astrometry](../explanation/bootstrap-and-astrometry.md).
- **A rotation of the polarisation frame.** With full Jones matrices,
  multiplying every station's matrix on the right by the same unitary matrix
  leaves an unpolarised sky unchanged. Calibration on an unpolarised sky
  therefore leaves the polarisation response undetermined. This ambiguity also
  makes solutions hard to interpolate between directions, one reason DDFacet
  applies solutions per facet
  ([Tasse et al., 2018](https://doi.org/10.1051/0004-6361/201731474)).

## Where the sky model comes from

A calibration needs a sky model, and a sky model comes from an image. Two ways
out of this circle exist:

- An external **calibrator**: a bright compact source of known flux density,
  observed for a few minutes before or after the target. The gains found on it
  are transferred to the target, fixing the flux scale and the electronics.
  LoTSS brackets each 8-hour pointing with 10-minute calibrator observations
  ([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)).
- **Self-calibration**, which uses the target itself
  ([Cornwell and Wilkinson, 1981](https://doi.org/10.1093/mnras/196.4.1067);
  [Pearson and Readhead, 1984](https://doi.org/10.1146/annurev.aa.22.090184.000525)).
  The sky model comes from an image of the same data; corrected data then
  gives a better image, and the image a better sky model.

Self-calibration works because of the surplus of data over unknowns. Gains
constrained to be per station cannot reproduce an arbitrary pattern in the
visibilities. A model that is good in its bright parts pulls the gains towards
the truth, and better gains reveal fainter parts. ddf-pipeline first applies
phases alone, then amplitudes and phases together
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)): the
image `image_phase1` uses phases only, and `image_ampphase1` uses both.

The danger lies in the model. The solver can only explain data with what the
model holds. If a real source is missing, the solver can absorb part of its
signal into the gains, and the source fades in the corrected image. If a false
source is in the model, it can be reinforced. This *source suppression* gets
worse with the number of free parameters
([Tasse, 2014b](https://doi.org/10.1051/0004-6361/201423503)). ddf-pipeline
restricts its sky models with a mask at each round, which keeps doubtful
components out of calibrations; robustness against absorption is a stated aim
of its design
([Tasse et al., 2021](https://doi.org/10.1051/0004-6361/202038804)).

## Choosing a solution interval

An effect changes with time and frequency, but a solution needs enough data to
rise above the noise. The solution interval balances the two:

- A **short** interval follows fast changes but has fewer visibilities, so each
  solution is noisier.
- A **long** interval averages more data and is less noisy, but cannot follow
  changes within the interval.

In killMS the interval is set by `--dt` in minutes, and `--NChanSols` sets
the number of frequency bands (default 1). `--dt` defaults to 30 minutes and
must be set explicitly. ddf-pipeline chooses per solve: `dt_slow = 1.0`
minute for most direction-dependent calibrations, `dt_fast = 0.5` for the
final fast solve, `dt_very_slow = 43.63` for slowly changing amplitudes, and
`dt_di` for direction-independent solves, selected automatically when unset.

Real data makes the choice harder. The ionosphere changes within seconds on
long baselines ([de Gasperin et al., 2019](https://doi.org/10.1051/0004-6361/201833867)),
so a long interval averages away real structure.

## Why one gain per station is not enough

A *direction-independent* calibration fits one gain per station for the whole
sky. It suits effects that are the same in every direction, such as the
electronics, and it can follow an ionosphere that is the same across the field
of view. That condition is *isoplanatic*.
[Intema et al. (2009)](https://doi.org/10.1051/0004-6361/200811094) describe
what happens otherwise: one phase correction per station is not sufficient.
Self-calibration may still converge, but its correction is a flux-weighted
average of the ionospheric phases across the field.

A *direction-dependent* calibration fits one set of gains per station and per
*direction*, where a direction is a region of sky treated as one. The fit gains
a sum:

```math
V_{pq} = \sum_d g_{p,d}\, g_{q,d}^*\, M_{pq,d} + \text{noise},
```

where $`M_{pq,d}`$ is the model of direction $`d`$ alone.

## Why direction-dependent calibration is hard

Five consequences explain why this is the central difficulty of these tools.

**The number of unknowns multiplies.** Each direction adds a full set of
gains. ddf-pipeline uses 45 directions by default (`ndir = 45`), where a
direction-independent solution has one. With full Jones matrices that is 180
complex numbers per station, per solution interval and per frequency band.

**The signal per unknown falls.** A direction-independent solution uses the
whole flux of the sky; a direction has only its own share, so its gains are
measured with less signal. A faint direction is poorly determined whatever the
solver does. The way the sky is cut into directions therefore matters. By
default `ClusterCat.py` searches for a partition that balances total flux and
the number of sources across directions.

**The directions interact.** A visibility holds all directions at once. When
one direction's gains are wrong, the fit moves the others to compensate. The
older way, *peeling*, solves for the brightest source, subtracts it and moves
on ([Noordam, 2004](https://doi.org/10.1117/12.544262);
[Intema et al., 2009](https://doi.org/10.1051/0004-6361/200811094)). killMS
solves for all directions together.

**The computation is expensive.** Each direction needs its own model
visibilities, computed by a degridding for the sky of that direction, and a
naive solution grows steeply with the number of directions
([Tasse et al., 2021](https://doi.org/10.1051/0004-6361/202038804)). The
*Jacobian* is the matrix of derivatives of the model with respect to the
gains. Wirtinger derivatives make it sparse, so each station's solution needs
only its own visibilities. This can save a factor as large as the square of
the number of stations
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)).

**The problem is ill-conditioned.** The $`\chi^2`$ surface has flat valleys and
may have several local minima
([Tasse, 2014b](https://doi.org/10.1051/0004-6361/201423503)). Two combinations
of gains can fit almost equally well; two nearby directions have similar
fringes on short baselines, for example. A solver left to itself then wanders
in the valley and fits noise. Its solutions jump from one interval to the
next in a way no physical effect could produce.

Calibration needs extra information to resolve this. Adding it is called
*regularisation*. Forms in use:

- **A Kalman filter**, as in KAFCA, adds an assumption about how gains change
  in time. An estimate is constrained by the previous one; `--CovQ` sets how
  much change is expected.
- **Fewer parameters.** A phase-only solve, or a scalar solution, has fewer
  unknowns. Solving for physical quantities such as TEC reduces them further
  but asks for a physical model.
- **Smoothing.** `SmoothSols.py` fits a model of the frequency dependence
  across the band, so each station's solutions follow a physical law.
- **Long intervals for slow effects.** Amplitudes of the beam change slowly,
  so they use a longer interval, such as `dt_very_slow`.

See
[Regularisation](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/regularisation.md).

## Why low frequencies suffer most

Everything above gets worse towards low frequencies:

- **The ionosphere's phase grows.** Phase shifts go as $`\nu^{-1}`$ and Faraday
  rotation as $`\nu^{-2}`$
  ([de Gasperin et al., 2019](https://doi.org/10.1051/0004-6361/201833867)).
- **The field of view grows.** A station sees a patch of width
  $`\lambda/D`$, so a wider sky covers more ionospheric fluctuations and the
  field stops being isoplanatic. At 150 MHz a LOFAR beam is 3.8 degrees wide
  ([van Haarlem et al., 2013](https://doi.org/10.1051/0004-6361/201220873)).
- **The scales combine.** [Intema et al. (2009)](https://doi.org/10.1051/0004-6361/200811094)
  combine them in $`AV/S^2`$: array size $`A`$, projected field of view
  $`V`$, and phase-fluctuation scale $`S`$. This goes as $`\nu^{-3}`$, so
  halving the frequency makes the problem eight times harder by this measure.
- **The sky is more complex.** A wide beam takes in more sources, and
  [Tasse et al. (2021)](https://doi.org/10.1051/0004-6361/202038804) name
  sky complexity and direction-dependent effects as the main obstacle to
  thermal-noise-limited images.
- **The beam changes.** Stations of fixed dipoles see a source through a beam
  that changes during the observation and differs between stations.
- **Errors change quickly.** Ionospheric terms vary within seconds for widely
  separated stations, so the solution interval cannot be long.

killMS and DDFacet address these effects. LoTSS images reach a median noise of
83 µJy/beam at 6 arcseconds over 27 % of the northern sky
([Shimwell et al., 2022](https://doi.org/10.1051/0004-6361/202142484)).

## Applying and judging solutions

Solutions are applied in one of two places:

- A direction-independent solution can be applied to the visibilities
  directly. killMS writes the result in the column named by `--OutCol`, which
  ddf-pipeline sets to `DATA_DI_CORRECTED`. Any program can then read it.
- A direction-dependent solution must be applied during imaging. DDFacet
  receives it through `--DDESolutions-DDSols` and applies it facet by facet.

A calibration on real data has no truth to compare with, so it is judged by
its effects:

- **The image.** Noise near the theoretical value, no ripples around bright
  sources, and a dynamic range that rises from round to round are the main
  signs. A calibration that makes a source fainter is a warning.
- **The solutions.** `PlotSols.py` draws them against time. A smooth curve
  suggests a physical effect; jumps between intervals suggest noise. In a
  solution file, `HasSolved` and `Stats` tell which intervals were solved:
  a skipped interval copies `HasSolved` from the one before, so that field alone
  can read as solved. See
  [The solution files](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/reference/solution-files.md).
- **A held-back check.** Sources kept out of the sky model, or an image of a
  subset of the data, show whether real flux has been absorbed.

A successful exit proves little. A program that finishes has only shown that it
could compute; see [Quality control](../quality-control.md) and
[Testing](../testing.md).

## What this means in practice

- Calibration needs a surplus of data over unknowns. Count them before adding
  directions or shortening intervals.
- Gains are defined only up to a common phase, and self-calibration leaves
  flux scale and position open.
- A sky model must hold what the sky holds, in the regions it covers. What it
  lacks can be absorbed.
- Short intervals follow the ionosphere and fit the noise. Long ones do the
  reverse.
- Direction-dependent calibration goes hand in hand with imaging: its
  solutions need an imager that applies them direction by direction, such as
  DDFacet.

## Related

- [Imaging and deconvolution](imaging-and-deconvolution.md) is the previous
  page.
- [Measurement Sets](measurement-sets.md) is the next: how all this is stored.
- [The calibration problem](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/calibration-problem.md)
  goes further into killMS's formulation.
- [Bibliography](bibliography.md) lists the papers cited here.
