# Foundations

*[ddf-pipeline](../README.md) · [Foundations](README.md)*

This section explains the radio-interferometry, computing and data-format
background that ddf-pipeline, DDFacet and killMS share. Each tool's pages
assume it.

## The subject

Read in this order; each page rests on the one before.

- [Radio interferometry](radio-interferometry.md) — what a visibility measures,
  and why a set of visibilities is a Fourier sample of the sky.
- [The measurement equation](measurement-equation.md) — how the sky, the
  atmosphere and the instrument combine in the recorded data.
- [Imaging and deconvolution](imaging-and-deconvolution.md) — how DDFacet turns
  visibilities into an image.
- [Calibration](calibration.md) — how killMS measures the errors, and why
  direction-dependent calibration is hard.
- [Measurement Sets](measurement-sets.md) — how the data is stored and how to
  inspect it.

## The computing

- [Computing for astronomers](computing-for-astronomers.md) — processes, shared
  memory, Python environments, containers, batch schedulers, MPI and library
  threads, for readers who come from astronomy.

## Course reference

- [Fundamentals of Radio Interferometry](fundamentals-of-interferometry.md) — an
  external open notebook-based course/textbook by O. Smirnov, G. Foster and
  contributors, with a chapter map to these pages.

## The software as a whole

- [How the tools fit together](how-the-tools-fit-together.md) — the data flow
  between ddf-pipeline, DDFacet and killMS, the files they pass, and the
  Measurement Set columns they share.
- [Versions](versions.md) — the commits this branch is validated with, the
  Python and NumPy limits in the current `pyproject.toml` files, and what has
  been run.

## Related

- [How-to guides](../how-to/README.md), [Reference](../reference/README.md),
  [Data](../data.md), and machine notes for
  [Adastra](../machines/adastra.md) and [Jean Zay](../machines/jean-zay.md).
- [Quality control](../quality-control.md) and
  [Run reports](../runs.md) for checking a run.
- [Bibliography](bibliography.md) lists the cited papers.
- The [glossary](../glossary.md) defines the terms used here.

## Files

`files/` holds helpers used by the guides:

- `measure_image.py` — prints the peak, noise and dynamic range of FITS images.
- `show_images.py` — draws FITS images side by side on one brightness scale.
- `stack-requirements.txt` — pinned Python packages for `pip install -c`.
