# Fundamentals of Radio Interferometry course

*Reference · [Foundations](README.md) · [ddf-pipeline](../README.md)*

[Fundamentals of Radio Interferometry](https://github.com/o-smirnov/fundamentals_of_interferometry)
is an open, notebook-based book and course on radio interferometry, maintained by
Oleg Smirnov and other contributors and used for the NASSP 2016 Masters course.
It is a teaching reference, not part of ddf-pipeline; the pages here summarise
its structure and point to the parts that support these tools. The repository
is licensed under the GNU GPL v2 ([LICENSE](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/LICENSE)).

## How to use the course

The course is a set of Jupyter notebooks organised in nine numbered chapters,
each with an introduction, individual lessons and a further-reading notebook.
The README documents the notebook environment and links the large FITS images
and KAT-7 Measurement Sets separately rather than storing them in the repository.
Read the chapter outlines first, then follow a lesson notebook; the interactive
figures and exercises are designed to be run locally with Jupyter.

The course also includes three problem sets and worked notebook implementations:

- [Visibility Space problem set](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/4_Visibility_Space/4_problem_set.ipynb)
- [Högbom CLEAN](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/6_Deconvolution/hogbom_clean.ipynb)
  and the [Clark CLEAN assignment](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/6_Deconvolution/clark_clean_assignment.ipynb)
- [Calibration problem set](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/8_Calibration/8_problem_set.ipynb)
  and the StEFCal practical

## Course map and where it connects here

| Chapter | Contents in the course | Related pages here |
| --- | --- | --- |
| 0. Introduction | Course outline, [glossary](https://github.com/o-smirnov/fundamentals_of_interferometry/blob/master/0_Introduction/1_glossary.ipynb), appendix derivations and editing guide | [Glossary](../glossary.md) |
| 1. Radio Science | Basic astrophysics, electromagnetic waves and astronomical quantities, radiative transport, radio regime, blackbody/synchrotron/line emission, radio sources, single-dish limits, interferometry history and modern arrays | [Radio interferometry](radio-interferometry.md), [Measurement equation](measurement-equation.md) |
| 2. Mathematical Groundwork | Complex numbers, special functions, Fourier series/transform/theorems, convolution and correlation, DFT/FFT, sampling theory, linear algebra, least squares, solid angle and spherical trigonometry | [Radio interferometry](radio-interferometry.md) (Fourier and resolution background); useful for reading killMS's Wirtinger solvers |
| 3. Positional Astronomy | Equatorial coordinates, hour angle and sidereal time, horizontal coordinates, direction cosines `(l,m,n)` | [Measurement equation](measurement-equation.md), [Measurement Sets](measurement-sets.md) |
| 4. Visibility Space | Baseline and `(u,v,w)` coordinates, the two-element interferometer, visibility function, uv coverage and tracks, van Cittert–Zernike theorem and its Fourier approximations | [Radio interferometry](radio-interferometry.md), [Measurement Sets](measurement-sets.md) |
| 5. Imaging | Spatial frequencies, sampling functions and point spread functions, gridding/degridding, imaging weights, breakdown of the small-angle approximation and the w-term | [Imaging and deconvolution](imaging-and-deconvolution.md); DDFacet's [Gridding, W-projection and smearing](https://github.com/cyriltasse/DDFacet/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/w-projection.md) |
| 6. Deconvolution | Sky models, iterative CLEAN, CLEAN flavours (Högbom, Clark), residuals and image-quality assessment, source finding | [Imaging and deconvolution](imaging-and-deconvolution.md); DDFacet's deconvolution modes |
| 7. Observing Systems | Jones notation, RIME, analogue and digital receivers/correlators, primary beam and antenna mounts, polarization and Stokes parameters, propagation effects (ionosphere/ISM/troposphere), RFI | [Measurement equation](measurement-equation.md), [Calibration](calibration.md) |
| 8. Calibration | Calibration as least squares, 1GC (calibrator-based), 2GC direction-independent self-calibration, 3GC direction-dependent self-calibration, StEFCal derivation and practical | [Calibration](calibration.md); killMS's [Wirtinger calculus and CohJones](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/cohjones.md) and [KAFCA](https://github.com/cyriltasse/killMS/blob/HackathonRennes_June26_Adastra_CI/docs/explanation/kafca.md) |
| 9. Practical | Measurement Set inspection with CASA, visualisation, and time/bandwidth smearing experiments | [Measurement Sets](measurement-sets.md), [Computing for astronomers](computing-for-astronomers.md), [Hardware and memory](../how-to/hardware-and-memory.md) |

The course's chapter-level notebooks include:

- [0_Introduction](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/0_Introduction)
- [1_Radio_Science](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/1_Radio_Science)
- [2_Mathematical_Groundwork](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/2_Mathematical_Groundwork)
- [3_Positional_Astronomy](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/3_Positional_Astronomy)
- [4_Visibility_Space](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/4_Visibility_Space)
- [5_Imaging](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/5_Imaging)
- [6_Deconvolution](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/6_Deconvolution)
- [7_Observing_Systems](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/7_Observing_Systems)
- [8_Calibration](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/8_Calibration)
- [9_Practical](https://github.com/o-smirnov/fundamentals_of_interferometry/tree/master/9_Practical)

## Relationship to this documentation

The course explains the physics and mathematics behind the definitions used by
ddf-pipeline, DDFacet and killMS: visibilities as Fourier samples, the RIME and
Jones matrices, PSF and uv sampling, CLEAN and direction-dependent calibration.
The detailed implementation contracts remain the pages here and in the sibling
DDFacet and killMS documentation; use the course when you want a derivation or a
guided notebook, and the tool documentation when you need the exact behaviour of
a program or option.
