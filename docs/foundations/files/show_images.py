#!/usr/bin/env python3
# SPDX-License-Identifier: MIT
# Copyright (c) 2026 Olivier Aumage
"""Draw FITS images side by side in one PNG file, on one common brightness scale.

Using a single scale for every panel is what makes the comparison fair: a panel
with stronger false structure looks worse, as it should. The scale runs from
SCALE_MIN to SCALE_MAX millijanskys per beam, and a square-root stretch keeps
faint structure visible next to bright sources. Dark pixels are bright sky.

Usage:
    python3 show_images.py OUTPUT.png TITLE=IMAGE.fits [TITLE=IMAGE.fits ...]
                           [--min SCALE_MIN] [--max SCALE_MAX]

Write each title with underscores for spaces. The script needs NumPy, Astropy
and Matplotlib.
"""

import argparse

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from astropy.io import fits
from matplotlib.colors import PowerNorm


def main():
    parser = argparse.ArgumentParser(description="Draw FITS images side by side.")
    parser.add_argument("output")
    parser.add_argument("panels", nargs="+", metavar="TITLE=IMAGE.fits")
    parser.add_argument("--min", type=float, default=-5.0,
                        help="bottom of the scale, in mJy/beam")
    parser.add_argument("--max", type=float, default=200.0,
                        help="top of the scale, in mJy/beam")
    args = parser.parse_args()

    width = 3.0 * len(args.panels) + 0.9
    figure, axes = plt.subplots(1, len(args.panels), figsize=(width, 3.4),
                                constrained_layout=True, squeeze=False)
    norm = PowerNorm(0.5, vmin=args.min, vmax=args.max)
    for axis, panel in zip(axes[0], args.panels):
        title, name = panel.split("=", 1)
        pixels = fits.getdata(name).squeeze() * 1e3
        drawn = axis.imshow(pixels, origin="lower", cmap="gray_r", norm=norm,
                            interpolation="nearest")
        axis.set_title(title.replace("_", " "), fontsize=10)
        axis.set_xticks([])
        axis.set_yticks([])
    bar = figure.colorbar(drawn, ax=axes[0].tolist(), shrink=0.85, pad=0.02)
    bar.set_label("brightness (mJy/beam)", fontsize=9)
    bar.ax.tick_params(labelsize=8)
    figure.savefig(args.output, dpi=110)


if __name__ == "__main__":
    main()
