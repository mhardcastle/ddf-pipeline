# Radio interferometry: from waves to visibilities

*Explanation · [Foundations](README.md) · [ddf-pipeline](../README.md)*

A radio interferometer records *visibilities*; an image is computed from them.
This page explains what a visibility measures, and why a set of visibilities
is a Fourier sample of the sky.

The answer matters because all three tools work on visibilities: DDFacet turns
them into images, killMS measures their errors, and ddf-pipeline organises the
work. The options, file formats and long run times of these tools follow from
what a visibility is.

The page assumes complex numbers and the Fourier transform. It uses LOFAR and
LoTSS as examples.

## Radio waves and flux density

A radio wave is an electromagnetic wave travelling at the speed of light,
$`c \approx 3 \times 10^8`$ m/s. Its *frequency* $`\nu`$ (in hertz) and
*wavelength* $`\lambda`$ are tied by

```math
\lambda = \frac{c}{\nu}.
```

The LOFAR Two-metre Sky Survey (LoTSS) observes from 120 to 168 MHz
([Shimwell et al., 2022](https://doi.org/10.1051/0004-6361/202142484)), which
gives wavelengths of 2.5 m to 1.8 m.

The strength of a radio source is its *flux density*: the power that reaches
one square metre of area in one hertz of bandwidth. The unit is the *jansky*
(Jy):

```math
1\ \text{Jy} = 10^{-26}\ \text{W m}^{-2}\ \text{Hz}^{-1}.
```

Bright sources are quoted in Jy; survey images and noise are usually quoted in
millijanskys (mJy) and microjanskys (µJy).

## Antennas and stations

An antenna is a conductor. A passing electric field moves its electrons, and
the receiver digitises the resulting voltage. An oscillating voltage is written
$`a e^{i\phi}`$: $`a`$ is the amplitude and $`\phi`$ the phase.

A source emits a noise-like signal, and the receiver adds noise of its own. A
single antenna's voltage therefore looks like noise. The method below extracts
a source from many such voltages.

One element of an array is called a *station*. On a dish array, a station is
one dish. On LOFAR, the Low-Frequency Array, a station is a group of fixed
antennas whose signals are delayed and added electronically
([van Haarlem et al., 2013](https://doi.org/10.1051/0004-6361/201220873)).
After that step, the station behaves as one antenna with one signal.

## Resolution and baselines

The *resolution* of a telescope of diameter $`D`$ is the smallest angle at
which it can tell two sources apart:

```math
\theta \approx \frac{\lambda}{D}.
```

Long wavelengths therefore need large telescopes. LoTSS reaches about
6 arcseconds at 144 MHz, where the rule asks for a telescope about 70 km wide.
An *interferometer* reaches that resolution with separate stations spread over
such a distance. The longest distance between two stations plays the part of
$`D`$.

Take two stations $`p`$ and $`q`$, and the vector $`\mathbf{b}`$ that joins
them. This pair is a *baseline*, and the word also names the vector. A distant
source in direction $`\mathbf{s}`$ gives flat wavefronts. Unless the source
lies at right angles to the baseline, one station receives the wave later than
the other. The extra path is $`\mathbf{b}\cdot\mathbf{s}`$, and the
*geometric delay* is

```math
\tau_g = \frac{\mathbf{b}\cdot\mathbf{s}}{c}.
```

Write the voltage at $`q`$ as $`v_q = a e^{2\pi i \nu t}`$. The voltage at
$`p`$ lags by $`\tau_g`$, so multiplying $`v_p`$ by $`v_q^*`$ cancels the time
dependence:

```math
v_p v_q^* = a^2 e^{-2\pi i \nu \tau_g}
          = a^2 e^{-2\pi i \mathbf{b}\cdot\mathbf{s}/\lambda}.
```

This product is constant. Its amplitude $`a^2`$ measures the source's power,
and its phase measures the path difference in wavelengths. As a direction
sweeps across the sky, the real part draws stripes called *fringes*. A long
baseline gives closely spaced fringes, which is why the baseline sets the
resolution.

## The correlator and the visibility

The *correlator* multiplies the digitised voltage of each station by the
conjugate of every other, and averages the product over a short time and a
narrow frequency band, a *channel*. The result is a *visibility*:

```math
V_{pq} = \langle\, v_p(t)\, v_q^*(t) \,\rangle.
```

Averaging pulls the source out of the noise: receiver noises are independent
and average to zero, while the source is common to both stations. In
statistical language, a visibility is a *covariance* between two signals.
Averaging over a short interval leaves noise in each visibility; an image
combines millions of them.

## From a sky to visibilities

The sources of a sky radiate independently. Their visibilities add, and the
cross terms average to zero. For a sky of brightness $`I(\mathbf{s})`$, a flux
density per unit solid angle, the sum becomes an integral:

```math
V_{pq} = \int I(\mathbf{s})\,
         e^{-2\pi i\, \mathbf{b}\cdot\mathbf{s}/\lambda}\, d\Omega.
```

This is the *van Cittert-Zernike theorem*
([van Cittert, 1934](https://doi.org/10.1016/S0031-8914(34)90026-4);
[Zernike, 1938](https://doi.org/10.1016/S0031-8914(38)80203-2)). The sources
are *incoherent*, so their visibilities add.
[Thompson, Moran and Swenson (2017)](https://doi.org/10.1007/978-3-319-44431-4)
give the full derivation.

## The uv plane

An observation is referred to a chosen direction, the *phase centre*
$`\mathbf{s}_0`$. Delays of that direction are removed from every baseline, so
a source at the phase centre has zero phase. The phase then depends on
$`\mathbf{s}-\mathbf{s}_0`$.

Use two sets of coordinates:

- **Baseline coordinates** $`(u, v, w)`$: the baseline in wavelengths. $`w`$
  points at the phase centre, and $`u`$ and $`v`$ point east and north across
  the line of sight.
- **Direction cosines** $`(l, m, n)`$: the direction along the same axes, with
  $`n = \sqrt{1-l^2-m^2}`$. The phase centre is $`(0,0,1)`$.

The phase of a direction is then
$`2\pi (ul + vm + w(n-1))`$, and $`d\Omega = dl\,dm/n`$. The visibility is

```math
V(u,v,w) = \iint \frac{I(l,m)}{n}\,
           e^{-2\pi i (ul + vm + w(n-1))}\, dl\, dm.
```

For a small field around the phase centre, $`l`$ and $`m`$ are small,
$`n \approx 1`$, and the term in $`w`$ vanishes:

```math
V(u,v) \approx \iint I(l,m)\, e^{-2\pi i (ul+vm)}\, dl\, dm.
```

Each visibility is one value of the two-dimensional Fourier transform of the
sky, at a point $`(u,v)`$ of the *uv plane*. Here $`(u,v)`$ is a *spatial
frequency*: a number of cycles per radian of sky.

- A **short baseline** has small $`u`$ and $`v`$, and measures broad structure.
- A **long baseline** has large $`u`$ and $`v`$, and measures fine detail.

The period of a ripple is $`1/\sqrt{u^2+v^2}`$ radians. The term in $`w`$
makes wide fields harder; [Imaging and deconvolution](imaging-and-deconvolution.md#wide-fields-and-the-w-term)
explains what is done about it.

The sign of the exponent depends on the order of the stations and on the
correlator convention. Check it on one baseline before relying on a formula.

## Filling the uv plane

An array of $`N`$ stations has $`N(N-1)/2`$ baselines. That is a sparse
sampling of the uv plane at one moment and one channel. Two effects fill in
more of it, without extra hardware:

- **Earth rotation.** As the Earth turns, a fixed baseline is seen from a
  changing angle, so its point moves along an ellipse. This is *aperture
  synthesis*.
- **Bandwidth.** Each channel is at a different frequency, so one baseline
  falls at a different point in wavelengths. A wide band moves the points
  outwards.

Each baseline also gives the conjugate point $`(-u,-v)`$, because the sky's
brightness is real.

Three things stay missing however long the observation lasts:

- **Gaps between baselines.** Missing Fourier components make false ripples in
  the image, which is why [deconvolution](imaging-and-deconvolution.md) is
  needed.
- **Nothing beyond the longest baseline.** Detail finer than the longest
  baseline is not measured and cannot be recovered by computation.
- **A hole at the centre.** Two stations cannot stand closer than their own
  size, so the broadest structures and the total brightness of the field are
  not measured directly.

The degree of flattening of the coverage depends on elevation. An array seen
low in the sky is foreshortened along one direction, so images are elongated
along that line.

## Polarisation

The direction of a wave's electric field is its *polarisation*. A station has
two receivers at right angles, usually named X and Y, so each baseline gives
four products: XX, XY, YX and YY. Each is a *correlation*, and a visibility is
a small 2-by-2 matrix of complex numbers.

The polarisation of the radiation is described by the four *Stokes
parameters*: *I* for total intensity, *Q* and *U* for linear polarisation, and
*V* for circular polarisation. Most images are of Stokes I. For linear
receivers, as on LOFAR, and the convention these tools share:

```math
\begin{pmatrix} XX & XY \\ YX & YY \end{pmatrix}
=
\begin{pmatrix} I + Q & U + iV \\ U - iV & I - Q \end{pmatrix}.
```

Stokes I is $`(XX+YY)/2`$, and an unpolarised source of 1 Jy gives XX = YY =
1 Jy. [The measurement equation](measurement-equation.md) builds on this
matrix.

## Field of view and data size

A station also has a limited view of the sky, set by the same rule with the
station's diameter for $`D`$. Its sensitivity pattern is the *station beam* or
*primary beam*, and the area inside its width is the *field of view*. A LOFAR
station of 30.75 m at 150 MHz has a beam 3.8 degrees wide at half maximum
([van Haarlem et al., 2013](https://doi.org/10.1051/0004-6361/201220873)).

The word *beam* has several meanings. The station beam is the sensitivity of
one station; the *synthesised beam*, described in
[Imaging and deconvolution](imaging-and-deconvolution.md), is the image of a
point source and fixes the resolution.

The size of a station sets the field of view, and the size of the array sets
the resolution. A wide field at fine resolution means many pixels and a large
computation. A LoTSS image in ddf-pipeline holds 20,000 pixels on a side at
1.5 arcseconds per pixel by default.

The amount of data is the product of baselines, time steps, channels and
correlations. A LoTSS pointing of 8 hours takes about 16 TB in the archive
([Shimwell et al., 2019](https://doi.org/10.1051/0004-6361/201833559)). That
scale is why these tools run for days on large computers and why
[computing](computing-for-astronomers.md) has its own page.

## What this means for the tools

- **Imaging is an inverse Fourier transform of incomplete data.** DDFacet's
  central task is to do that at scale.
- **A sky can be turned into visibilities by computation.** DDFacet and killMS
  use this *prediction* to compare a sky model with the data; beamed and
  direction-dependent models need the same machinery.
- **Phases are fragile.** A small path difference turns a phase by a large
  angle when counted in wavelengths.
  [The measurement equation](measurement-equation.md) describes those effects,
  and [Calibration](calibration.md) measures them.
- **The data grows with the square of the number of stations.** Imaging and
  calibration therefore run in parallel.

## Related

- [The measurement equation](measurement-equation.md) continues: what the sky,
  the atmosphere and the instrument do to a visibility.
- [Imaging and deconvolution](imaging-and-deconvolution.md) computes an image.
- [Measurement Sets](measurement-sets.md) shows where the numbers are stored.
- [Bibliography](bibliography.md) lists the papers cited here.
