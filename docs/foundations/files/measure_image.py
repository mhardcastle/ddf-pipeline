#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Olivier Aumage
"""Print the peak, the noise and the dynamic range of radio images.

A radio image is judged by how bright its brightest source is compared with
the fluctuations of the background. This script measures three numbers for
each FITS image given to it:

    peak           the largest pixel value, in janskys per beam
    noise          the spread of the background, in millijanskys per beam
    dynamic range  the peak divided by the noise

The noise is the median absolute deviation of all the pixels, multiplied by
1.4826. For a Gaussian background that factor makes it equal to the standard
deviation, and a median is barely disturbed by the few bright pixels that
belong to sources, so the sources need no masking. Calibration errors spread
false structure over the whole image, and this figure rises with them.

Usage:
    python3 measure_image.py IMAGE.fits [IMAGE.fits ...]

The script needs NumPy and Astropy.
"""

import sys

import numpy as np
from astropy.io import fits


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    print(f"{'image':<36} {'peak (Jy/beam)':>15} {'noise (mJy/beam)':>17}"
          f" {'dynamic range':>14}")
    for name in sys.argv[1:]:
        pixels = fits.getdata(name).squeeze()
        pixels = pixels[np.isfinite(pixels)]
        median = np.median(pixels)
        noise = 1.4826 * np.median(np.abs(pixels - median))
        peak = pixels.max()
        print(f"{name:<36} {peak:>15.3f} {noise * 1e3:>17.2f}"
              f" {peak / noise:>14.0f}")


if __name__ == "__main__":
    main()
