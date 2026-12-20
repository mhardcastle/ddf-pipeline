# Imaging and deconvolution

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

[Radio interferometry](radio-interferometry.md) showed that each visibility is
a sample of the Fourier transform of the sky. An image should therefore come
from an inverse Fourier transform. This page explains why that simple idea
becomes a long computation with weights, gridding, cycles and facets. It
describes how DDFacet works and how to read its output.

The pages on [Measurement Sets](measurement-sets.md) show where the inputs
live. Options named here are DDFacet's; their defaults come from
`DDFacet/Parset/DefaultParset.cfg`.

## The dirty image and the point spread function

Suppose the plain Fourier relation holds. The visibility function $`V(u,v)`$
is the Fourier transform of the brightness $`I(l,m)`$. The data samples it at
a limited set of points, described by a *sampling function* $`S(u,v)`$: 1
where a measurement exists and 0 elsewhere. The inverse Fourier transform of
the product $`S V`$ is the *dirty image* $`I^D`$:

```math
I^D(l,m) = \mathcal{F}^{-1}\{\, S(u,v)\, V(u,v) \,\}.
```

The convolution theorem says that a product in one domain is a convolution in
the other, so the dirty image is the true sky convolved with one pattern, the
*point spread function* (PSF), also called the *dirty beam* or *synthesised
beam*:

```math
I^D = I * B^D, \qquad B^D = \mathcal{F}^{-1}\{\, S(u,v) \,\}.
```

A single point source would give the PSF itself. Gaps in the sampling make the
PSF a poor spot: a narrow central *main lobe* surrounded by ripples called
*sidelobes*, which reach across the image. Every source in the dirty image
carries a copy of them, and a bright source's sidelobes can hide faint
sources nearby.

The *station beam* is different from the synthesised beam. The station beam
is the sensitivity of one station on the sky and fixes the field of view; the
synthesised beam is the response of the whole array and fixes the resolution.

The peak of the dirty image is close to the flux density of the brightest
source, because DDFacet normalises the PSF to a peak of 1. That is the meaning
of the unit *jansky per beam*.

## Gridding and the fast Fourier transform

A dirty image can be computed directly: for each pixel, sum all visibilities
with their phase factors. The cost is the number of visibilities times the
number of pixels, which is out of reach for a full survey image.

The *fast Fourier transform* (FFT) does the same job for a regular grid in
about $`N^2 \log_2 N^2`$ operations for $`N \times N`$ pixels, but visibilities
fall anywhere in the uv plane. *Gridding* moves them onto a regular grid. Each
visibility is spread over nearby cells with a small weighting pattern, a
*convolution kernel* $`C`$:

```math
V_{\text{grid}}(u_i, v_j) \mathrel{+}= C(u_i - u_k,\ v_j - v_k)\, V_k.
```

DDFacet's kernel covers 7 cells on a side by default (`--CF-Support 7`) and is
stored at 11 times the grid resolution (`--CF-OverS 11`), so a visibility can
sit between cells. Gridding costs about 49 operations per visibility plus the
FFT.

The kernel must be smooth because of *aliasing*: power from sources outside
the image folds back into it when data is sampled on a grid. Spreading on a
grid multiplies the image by the Fourier transform of the kernel; the inverse
division after the FFT restores its scale.

*Degridding* does the reverse: an FFT takes a model image to the grid, and a
kernel interpolates the grid at each visibility. This is *prediction*, the
forward direction of the measurement equation. Both deconvolution and
calibration depend on it. Gridding and degridding touch every visibility and
take most of the time of a large run.

DDFacet also averages visibilities where it can, a step called
*baseline-dependent averaging* (BDA). Short baselines change slowly, so
neighbouring visibilities can be merged before gridding with little loss.
`--Comp-GridDecorr` sets the maximum decorrelation allowed; it is 0.02 by
default. The stored data is not changed.

## Weighting

Two separate notions of weight are at work.

- A **data weight** is a property of a visibility, set by its noise: the
  inverse of the noise variance. The columns `WEIGHT` and `WEIGHT_SPECTRUM`
  hold data weights. DDFacet reads them from `--Weight-ColName`, by default
  `WEIGHT_SPECTRUM`.
- An **imaging weight** is a choice made when forming an image. It decides
  what to do about the uneven density of points in the uv plane.

Three imaging schemes exist, set with `--Weight-Mode`:

- **Natural** weighting keeps the data weights as they are. It minimises the
  noise, and the crowded short baselines dominate the sum, so the PSF is
  broad.
- **Uniform** weighting divides each weight by the local density of points, so
  each region of the uv plane counts alike. The resolution sharpens and the
  noise rises.
- **Briggs** or robust weighting
  ([Briggs, 1995](https://www.aoc.nrao.edu/dissertations/dbriggs/)) moves
  smoothly between the two. `--Weight-Robust` runs from -2 (close to uniform)
  to 2 (close to natural). DDFacet's default is `Briggs` with 0.

The trade-off is monotonic: towards natural, the beam widens and the noise
falls; towards uniform, the beam narrows and the noise rises. To detect faint
sources, move towards natural; to separate close sources or reduce sidelobes,
move towards uniform.

ddf-pipeline uses `robust = -0.15` for most images, `final_robust = -0.5` for
the full-band and final images, and `low_robust = -0.20` for low-resolution
images. DDFacet images read `IMAGING_WEIGHT` when ddf-pipeline asks for it;
otherwise they use the weight column named by `--Weight-ColName`.

## Deconvolution and CLEAN

The dirty image is the sky convolved with the PSF, and both are known.
Recovering the sky is *deconvolution*. It is hard because missing uv points
mean an infinite number of skies fit the same dirty image; the problem is
linear but ill-conditioned
([Tasse et al., 2018](https://doi.org/10.1051/0004-6361/201731474)). A
deconvolution algorithm must assume something about the sky.

The classic assumption is a mostly empty sky with compact sources. This leads
to *CLEAN*, the algorithm of
[Högbom (1974)](https://openalex.org/W1613559169), which represents the sky
as a list of point components. It repeats a step on an image that starts as
the dirty image:

1. Find the brightest pixel.
2. Record a component there with a fraction of its value: the *loop gain*,
   `--Deconv-Gain`, 0.1 by default. It is unrelated to a station gain.
3. Subtract the PSF centred on that pixel, scaled by the component's flux.
4. Stop if the brightest pixel is below a threshold; otherwise go back to 1.

The small loop gain stops the algorithm taking too much from a blend or a
noise peak. Each subtraction removes a source's sidelobes with its peak, so
faint sources emerge as bright ones are removed.

The result has three parts:

- The list of components is the **sky model**. DDFacet stores it in
  `<name>.DicoModel`.
- The **residual image** is what remains after subtraction.
- The **restored image** is the sky model convolved with a smooth Gaussian
  *restoring beam*, plus the residual image. The restoring beam is fitted to
  the main lobe of the PSF; DDFacet writes its size in the image header as
  `BMAJ`, `BMIN` and `BPA`.

A *mask* restricts where components may be placed, so that noise and sidelobes
are not taken for sources. DDFacet can make an automatic mask during
deconvolution (`--Mask-Auto`, with threshold `--Mask-SigTh`, 10 sigma by
default) and can also take an external mask (`--Mask-External`). A mask here
means a region of the sky, not a bit mask.

CLEAN's point-source assumption is poor for diffuse emission. DDFacet therefore
offers other algorithms, selected by `--Deconv-Mode`:

- `HMP`, hybrid matching pursuit, is DDFacet's default and fits several scales
  at once.
- `SSD` fits islands of emission jointly; it is ddf-pipeline's default
  (`deconv_mode = SSD`).
- `Hogbom` is the classic algorithm described above.
- `WSCMS`, `SSD2` and `SSD3` add further multi-scale and wideband variants.

See
[Deconvolution algorithms](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/deconvolution-algorithms.md).

## Major and minor cycles

Subtracting a PSF in the image is fast but approximate. The PSF differs
across a wide field, and errors leave traces that later iterations mistake for
sky. [Clark (1980)](https://openalex.org/W3026858350) split the work in two,
and [Schwab (1984)](https://doi.org/10.1086/113605) gave the form in which
subtraction goes back to the visibilities.

- A **minor cycle** works in the image. It runs CLEAN's loop with an
  approximate PSF, thousands of times if needed, and is cheap.
- A **major cycle** goes back to the data. It degrids the sky model found so
  far, subtracts the predicted visibilities from the measured ones, and grids
  what remains into a new residual image. It costs a full pass over the
  visibilities, so a run aims to need only a few.

Minor cycles stop at the highest of three thresholds: the absolute level
`--Deconv-FluxThreshold` (default 0), a fraction of the peak
`--Deconv-PeakFactor` (default 0.15), and a multiple of the residual noise
`--Deconv-RMSFactor` (default 0). `--Deconv-MaxMajorIter` limits the number of
major cycles (default 20); a value of 0 gives a dirty image with no
deconvolution, which ddf-pipeline uses for its first look at the data.
See
[Major and minor cycles](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/major-and-minor-cycles.md).

## Wide fields and the w-term

The plain Fourier relation drops a term:

```math
V(u,v,w) = \iint \frac{I(l,m)}{n}\,
           e^{-2\pi i (ul + vm + w(n-1))}\, dl\, dm.
```

The term $`w(n-1)`$ depends on direction through $`n`$ and on baseline through
$`w`$. For small $`l`$ and $`m`$, $`n-1 \approx -(l^2+m^2)/2`$, so the phase
error is

```math
\phi_w = 2\pi w (n-1) \approx -\pi w (l^2+m^2).
```

It grows with the square of the distance from the centre and in proportion to
$`w`$, which is large for long baselines and low elevation. A LOFAR field of
view at 150 MHz is several degrees wide, so the term cannot be ignored.

Three families of method deal with it:

- **W-projection**
  ([Cornwell, Golap and Bhatnagar, 2008](https://doi.org/10.1109/JSTSP.2008.2005290))
  treats the term as one more convolution in the uv plane; each visibility
  gets a kernel chosen by its $`w`$.
- **W-stacking**
  ([Offringa et al., 2014](https://doi.org/10.1093/mnras/stu1368)) sorts
  visibilities into planes by $`w`$, images each plane, and adds them.
- **Faceting** cuts the image into pieces small enough for the term to be
  nearly constant across each one
  ([Cornwell and Perley, 1992](https://openalex.org/W1632833305)).

DDFacet combines w-projection and faceting. `--CF-Nw` sets the number of
w-planes (100 by default) and `--CF-wmax` the largest $`w`$ to grid. The
default of 0 sets no limit; with a limit, visibilities with larger $`w`$ are
left out with no error. ddf-pipeline sets `wmax = 50000` m by default.
See
[W-projection](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/w-projection.md).

## Facets and direction-dependent corrections

A direction-dependent correction cannot be applied to the visibilities as a
whole: each direction needs its own Jones matrices, and a visibility holds all
directions at once. There are two ways to bring the correction into imaging
([Tasse et al., 2018](https://doi.org/10.1051/0004-6361/201731474)):

- **In the uv plane**, with A-projection
  ([Bhatnagar et al., 2008](https://doi.org/10.1051/0004-6361:20079284)):
  the Jones matrices join the gridding kernel. This needs a continuous
  description of the matrices across the sky.
- **In the image**, with facets: each facet gets the matrices of its own
  direction. This matches what calibration provides, at the price of possible
  jumps at facet edges.

DDFacet takes the second way. A *facet* is one region of the image, treated as
one for correction. The image is cut around the directions of a calibration,
or around a regular grid:

- `--Facets-CatNodes` names a file of directions, such as the `ClusterCat`
  array of a run.
- `--Facets-NFacets` sets a regular grid when no catalogue is given
  (ddf-pipeline sets 11 facets for its direction-independent images).
- When `--DDESolutions-DDSols` names a solution file, DDFacet can take the
  facet directions from its catalogue.

A facet wider than `--Facets-DiamMax` is broken into smaller ones
(ddf-pipeline sets 1.5 degrees for its initial images).

For each facet, DDFacet:

1. rotates the phases of the visibilities to the facet centre;
2. corrects the visibilities with that direction's Jones matrices, named by
   `--DDESolutions-DDSols`, and with the station beam if a model is set;
3. grids the visibilities with w-kernels for that facet;
4. computes an FFT and places the facet on the single image plane.

The facets share one *tangent plane*, so they join without geometric seams.
This relies on a correction to the w-kernels that generalises an idea of Kogan
and Greisen ([Tasse et al., 2018](https://doi.org/10.1051/0004-6361/201731474)).

Each facet sees the data through its own Jones matrices, so each facet has its
own PSF. The file `<name>.psf.fits` holds them side by side. Smearing from
averaging in time and frequency adds to this: it blurs sources more the further
they lie from the phase centre. DDFacet builds this variation into its facet
PSFs so that the deconvolution solves the correct problem.

Facets also carry the two flux scales of
[the measurement equation](measurement-equation.md#the-station-beam): images
on the apparent scale carry `.app.` in the name, and images on the intrinsic
scale, with the beam divided out, carry `.int.`. See
[Facets](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/facets.md)
and
[Applying corrections](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/applying-corrections.md).

## Wide bands

Visibilities at different frequencies fall at different points of the uv
plane, so a wide band fills the plane better. This use of the band is called
*multi-frequency synthesis*. Its cost is that a source's brightness and the
station beam change with frequency; an image that ignores this mistakes
spectral change for structure.

A wideband imager therefore models the spectrum as well as the position of
each component. The usual model is a power law in frequency, whose exponent
is the *spectral index*. [Rau and Cornwell (2011)](https://doi.org/10.1051/0004-6361/201117104)
set out the approach and
[Tasse et al. (2018)](https://doi.org/10.1051/0004-6361/201731474) give
DDFacet's. DDFacet's `--Freq-NBand` sets the number of image bands; ddf-pipeline
uses two for its images by default. See
[Wideband imaging](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/wideband-imaging.md).

Averaging in time and frequency also smears sources, more strongly away from
the phase centre
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)).
DDFacet models this decorrelation when asked; ddf-pipeline enables it with
`do_decorr = True` and `--RIME-DecorrMode=FT`. See
[Smearing](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/smearing.md).

## What this means in practice

- The dirty image holds what the data says, blurred by the PSF. Its noise and
  sidelobes depend on the weighting.
- A sky model is a choice among the skies that fit the data. It depends on the
  algorithm, the mask and the thresholds, and a source outside the mask stays
  out of it.
- A run's time goes mostly to gridding and degridding, so the number of major
  cycles largely sets the running time.
- A low `--CF-wmax` silently removes data. A value set by hand must exceed the
  largest $`|w|`$ of the observation.
- A restored image holds a sky model, so its quality speaks about the
  deconvolution as well as about the data.

## Related

- [Calibration](calibration.md) is the next page: how the errors are found.
- [Radio interferometry](radio-interferometry.md) explains the uv plane.
- [The imaging run](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/imaging-run.md)
  follows `DDF.py` from start to end.
- [Bibliography](bibliography.md) lists the papers cited here.
