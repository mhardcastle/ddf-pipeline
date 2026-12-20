# The measurement equation

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

A perfect telescope would measure pure Fourier components of the sky. A real
signal passes through the atmosphere, the station beam and the electronics
before it is recorded. This page answers the question: how do those effects
combine in the recorded numbers, and how can that be written precisely enough
for a program to use?

The answer is one equation, the *radio interferometer measurement equation*
(RIME). All three tools are built around it:

- **killMS** solves it for the unknown effects, given a sky model and data.
- **DDFacet** inverts it for the sky, given the effects.
- **ddf-pipeline** alternates the last two.

The page assumes [Radio interferometry](radio-interferometry.md): the
visibility, the baseline, $`(u,v,w)`$ and $`(l,m,n)`$, and the Stokes
parameters. From linear algebra it uses 2-by-2 complex matrices and the
*Hermitian transpose*, written $`H`$: the transpose with every element
conjugated.

## One gain per station

Suppose station $`p`$ multiplies its voltage by a complex number $`g_p`$, its
*gain*: the magnitude scales the signal and the angle shifts its phase. A
visibility contains $`g_p g_q^*`$:

```math
V_{pq}^{\text{recorded}}
= \langle\, g_p v_p\,(g_q v_q)^*\,\rangle
= g_p g_q^* V_{pq}.
```

The errors belong to the *stations* and the data to the *baselines*. An array
of 40 stations has 40 unknown gains and 780 visibilities at each moment, so
the data holds many more measurements than unknowns. This surplus is what
makes calibration possible.

## Polarisation and the Jones matrix

A station has two receivers, X and Y, so the field it senses is a vector of
two complex numbers. Any linear effect on that vector is a 2-by-2 complex
matrix $`\mathbf{J}`$, a *Jones matrix*:

```math
\begin{pmatrix} v_x \\ v_y \end{pmatrix}
= \begin{pmatrix} j_{xx} & j_{xy} \\ j_{yx} & j_{yy} \end{pmatrix}
  \begin{pmatrix} e_x \\ e_y \end{pmatrix},
\qquad \mathbf{v} = \mathbf{J}\,\mathbf{e}.
```

The shape says what kind of effect it is:

| Shape | What it does | Example |
|---|---|---|
| scalar: a number times the identity | changes both polarisations alike | an ionospheric phase shift |
| diagonal | changes each polarisation separately | an electronic gain per receiver |
| rotation | mixes the two polarisations, keeping total power | Faraday rotation, the parallactic angle |
| full | any linear effect | a station beam away from its centre |

In killMS the choice is `--PolMode`: `Scalar` solves for one complex number
per station, `IDiag` for two diagonal terms, and `IFull` for all four
elements. Fewer numbers per solution means fewer unknowns and easier fitting,
at the cost of describing fewer effects.

## The brightness matrix

The four correlations of a baseline form a matrix too. For a source seen by a
perfect pair of stations, it is fixed by the source's Stokes parameters. This
is the *brightness matrix* $`\mathbf{B}`$:

```math
\mathbf{B} = \begin{pmatrix} I + Q & U + iV \\ U - iV & I - Q \end{pmatrix}.
```

In this convention an unpolarised source of 1 Jy has the identity matrix, and
Stokes I is $`(XX+YY)/2`$. The literature also contains a convention with a
factor of 1/2; [Smirnov (2011)](https://doi.org/10.1051/0004-6361/201016082)
sets out the history.

## The equation for one source

Station $`p`$ turns the field into a voltage with $`\mathbf{v}_p =
\mathbf{J}_p \mathbf{e}`$, and likewise for $`q`$. Substituting into the
visibility gives the measurement equation for one source:

```math
\mathbf{V}_{pq}
= \mathbf{J}_p \langle\, \mathbf{e}\mathbf{e}^H \,\rangle \mathbf{J}_q^H
= \mathbf{J}_p\, \mathbf{B}\, \mathbf{J}_q^H.
```

The Jones matrices leave the average because they change slowly compared with
the voltages. The scalar line is the special case
$`\mathbf{J} = g\,\mathbf{1}`$.

The sky sits in the middle, the first station on the left and the second on
the right, so each station's effects can be studied alone. This 2-by-2 form
is due to [Hamaker (2000)](https://doi.org/10.1051/aas:2000337); the first
statement, by
[Hamaker, Bregman and Sault (1996)](https://doi.org/10.1051/aas:1996146),
used 4-by-4 *Mueller matrices* acting on the four correlations at once. Both
forms describe the same physics; [Tasse et al. (2018)](https://doi.org/10.1051/0004-6361/201731474)
uses the Mueller form.

## A chain of effects

Each effect multiplies the signal by its own Jones matrix. The total matrix
of a station is their product, the *Jones chain*, with the first effect met
next to the sky:

```math
\mathbf{J}_p = \mathbf{J}_{n,p}\,\cdots\,\mathbf{J}_{2,p}\,\mathbf{J}_{1,p}.
```

Matrices do not commute, so the order is the physical order along the signal
path ([de Gasperin et al., 2019](https://doi.org/10.1051/0004-6361/201833867)).
The chain is read from right to left.

| Term | Effect | Shape | Depends on direction? |
|---|---|---|---|
| $`\mathbf{K}`$ | geometric phase of the baseline | scalar | yes |
| $`\mathbf{Z}`$ | phase shift of the ionosphere | scalar | yes |
| $`\mathbf{F}`$ | Faraday rotation in the ionosphere | rotation | yes |
| $`\mathbf{E}`$ | station beam, with the parallactic rotation | full | yes |
| $`\mathbf{G}`$ | electronics, in gain and delay | diagonal | no |

The geometric term is the phase of the previous page, written per station:

```math
\mathbf{K}_p = e^{-2\pi i (u_p l + v_p m + w_p (n-1))}\,\mathbf{1},
```

with $`(u_p,v_p,w_p)`$ the station position in wavelengths. The product
$`\mathbf{K}_p \mathbf{K}_q^H`$ gives the baseline phase, so the Fourier
transform of the sky is itself a scalar term of the chain.

The *parallactic angle* is the angle between the north of the sky and the
vertical of the station. Receivers are fixed to the ground while the sky
turns, so the sky rotates against them and mixes the linear polarisations.
The letter $`\mathbf{B}`$ is also used in the calibration literature for the
*bandpass*; here the bandpass counts as part of $`\mathbf{G}`$.

## The equation for the whole sky

Sources are independent, so their visibilities add. Each source has its own
direction, so its Jones matrices can differ. Direction-independent terms stay
outside the sum:

```math
\mathbf{V}_{pq}
= \mathbf{G}_p
  \left(
    \sum_s
    \mathbf{K}_{p,s}\mathbf{Z}_{p,s}\mathbf{E}_{p,s}\;
    \mathbf{B}_s\;
    \mathbf{E}_{q,s}^H\mathbf{Z}_{q,s}^H\mathbf{K}_{q,s}^H
  \right)
  \mathbf{G}_q^H.
```

Each matrix also depends on time and frequency. A sky of smooth brightness
gives an integral in place of the sum. Setting every term but $`\mathbf{K}`$
to the identity recovers the Fourier relation of a perfect telescope.
[Smirnov (2011)](https://doi.org/10.1051/0004-6361/201016082) gives the
full-sky form in detail.

| Symbol | Meaning | Who knows it |
|---|---|---|
| $`\mathbf{V}_{pq}`$ | the four correlations of baseline $`pq`$ | the data |
| $`\mathbf{G}_p`$ | direction-independent effects of station $`p`$ | calibration |
| $`\mathbf{K}_{p,s}`$ | geometric phase towards source $`s`$ | geometry |
| $`\mathbf{Z}_{p,s}`$ | ionosphere towards source $`s`$ | calibration |
| $`\mathbf{E}_{p,s}`$ | beam towards source $`s`$ | beam model, refined by calibration |
| $`\mathbf{B}_s`$ | brightness matrix of source $`s`$ | imaging |

## Direction-independent and direction-dependent effects

The equation separates effects into two groups, and this drives the design
of the tools.

- A **direction-independent** (DI) effect is the same for the whole sky seen
  by a station. Electronics are of this kind: once the signal is in the
  receiver, its origin on the sky plays no further part. Such a term stands
  outside the sum. It can be removed from the data: multiplying by the
  inverse of $`\mathbf{G}_p`$ gives corrected visibilities that any program
  can read from a Measurement Set column.
- A **direction-dependent** (DD) effect differs across the sky. The
  ionosphere and the station beam are of this kind, because each direction
  crosses a different path and a different part of the beam. Such a term
  stands inside the sum. A visibility holds all directions at once, so no
  single matrix can undo it; the correction must happen while the sky is
  separated into directions, during imaging.

Grouping the DD terms of a source into one matrix $`\mathbf{J}_{p,s}`$:

```math
\mathbf{V}_{pq}
= \mathbf{G}_p
  \Big(\sum_s \mathbf{J}_{p,s}\,\mathbf{B}_s\,\mathbf{J}_{q,s}^H\Big)
  \mathbf{G}_q^H.
```

[Tasse et al. (2021)](https://doi.org/10.1051/0004-6361/202038804) use this
division for LOFAR: $`\mathbf{G}`$ gathers station electronics and clocks,
and $`\mathbf{J}`$ gathers the ionosphere and the phased-array beam. This is
why DDFacet cuts the image into facets, each corrected with the matrices of
its own direction; see
[Imaging and deconvolution](imaging-and-deconvolution.md#facets-and-direction-dependent-corrections).

The word *direction* has two uses: a position on the sky, and in calibration a
region of sky treated as one, holding many sources that share one set of Jones
matrices.

## The ionosphere

The *ionosphere* is the upper atmosphere where solar radiation frees
electrons from atoms. These electrons shift the phase of a radio wave. The
number of electrons in a column of one square metre along the line of sight
is the *total electron content* (TEC); its unit is the TEC unit (TECU), or
$`10^{16}`$ electrons per square metre.

A wave crossing a column of electrons has its phase shifted by an amount
inversely proportional to frequency. With TEC in TECU and $`\nu`$ in hertz
([Mevius et al., 2016](https://doi.org/10.1002/2016RS006028)):

```math
\phi_{\text{ion}} \approx -8.45 \times 10^{9}\;
\frac{\text{TEC}}{\nu}\ \text{radians}.
```

A visibility contains $`\mathbf{Z}_p\mathbf{Z}_q^H`$, so the phase of the
whole column cancels and only the difference $`\Delta\text{TEC}`$ between
the two lines of sight matters. Two stations close together look through
almost the same electrons; widely separated stations do not, which is why
long baselines suffer most.

The inverse frequency sets the size. A difference of 0.01 TECU gives:

| Frequency | Phase error |
|---|---|
| 60 MHz | 81 degrees |
| 150 MHz | 32 degrees |
| 1.4 GHz | 3.5 degrees |

Differential TEC on LOFAR is measured to better than 0.001 TECU over 1 to
100 km, and it changes within seconds on long baselines
([Mevius et al., 2016](https://doi.org/10.1002/2016RS006028)).
[de Gasperin et al. (2019)](https://doi.org/10.1051/0004-6361/201833867)
order the effects by inverse powers of frequency; all depend on direction:

| Effect | Shape | Grows at low frequency as | Changes in |
|---|---|---|---|
| phase shift from the TEC | scalar | $`\nu^{-1}`$ | seconds |
| Faraday rotation | rotation | $`\nu^{-2}`$ | seconds |
| third-order term, below about 40 MHz | scalar | $`\nu^{-3}`$ | seconds |
| scintillation, a rapid amplitude change | diagonal | not a fixed law | seconds |

Faraday rotation turns the plane of linear polarisation, so it mixes X and Y
and is the rotation term of the chain.

## The station beam

The term $`\mathbf{E}`$ describes the sensitivity of a station towards a
direction. It has two consequences.

A source away from the centre looks fainter. Every image therefore has two
flux scales: the *apparent* scale, showing brightness seen through the beam,
and the *intrinsic* scale, with the beam divided out. DDFacet writes them as
files whose names hold `.app.` and `.int.`.

The source also picks up polarisation it does not have. The X and Y dipoles of
a LOFAR station respond differently, so the beam is a full 2-by-2 matrix
([de Gasperin et al., 2019](https://doi.org/10.1051/0004-6361/201833867)).
On a phased array the beam also changes with time: as a source moves across
the sky, the station sees it from a changing angle. DDFacet and killMS
recompute it during a run; the option `DtBeamMin` sets the interval, 5 minutes
by default.

A beam model gives a good first $`\mathbf{E}`$. DDFacet and killMS select a
model with `--Beam-Model` and `--BeamModel`; ddf-pipeline sets it to `LOFAR`
by default. The model is imperfect, so calibration solves for what remains.
In LoTSS processing, beam-model errors and ionospheric errors make up the
direction-dependent effects
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)).

## What each tool does with the equation

The same equation runs in three directions:

- **killMS** holds the data and a sky model fixed, and finds the Jones
  matrices per station, direction, time interval and frequency band. It
  writes them as *solutions*, one 2-by-2 matrix for each combination. See
  [The calibration problem](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/calibration-problem.md).
- **DDFacet** holds the data and the Jones matrices fixed, and finds the sky.
  See
  [Applying corrections](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/applying-corrections.md).
- **ddf-pipeline** alternates imaging and calibration. The sky and the Jones
  matrices are multiplied in the equation, so solving for one while holding
  the other fixed is far simpler than solving for both at once.
  [Tasse et al. (2021)](https://doi.org/10.1051/0004-6361/202038804) call
  the two steps calibration and imaging, and their alternation
  *self-calibration*.

DDFacet's gridders evaluate the equation forwards when they predict
visibilities from a sky model, and backwards when they grid data into facets.

## What this means for the tools

- Calibration fits matrices per station, which is why it can work: stations
  are few and baselines are many.
- A direction-independent correction goes into the data. A direction-dependent
  one goes into imaging, which is why DDFacet takes solutions as input.
- Stokes I is the mean of XX and YY here; data moved between programs must
  follow the same convention.
- Ionospheric effects grow at low frequency, so LOFAR meets the
  direction-dependent problem in its strongest form.

## Related

- [Radio interferometry](radio-interferometry.md) is the previous page.
- [Imaging and deconvolution](imaging-and-deconvolution.md) inverts the
  equation for the sky.
- [Calibration](calibration.md) inverts it for the Jones matrices.
- [Bibliography](bibliography.md) lists the papers cited here.
