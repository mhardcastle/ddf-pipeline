#!/usr/bin/env python3
"""Compare two killMS .sols.npz up to the self-calibration degeneracy.

The gains are defined only up to a global complex factor per solution slot
(Smirnov & Tasse 2015). Also, the facet directions can be produced in a different
order between runs, so comparing ``direction 0`` element-wise compares different
sky directions. This loads the direction positions (ClusterCat/SkyModel), orders
both runs by (ra, dec), checks the positions agree, and then reports the
phase/amplitude-invariant gain difference max |g_a/g_a[0] - g_b/g_b[0]|.

If the directions (or their count) differ beyond the tolerance, the solutions are
not comparable and that is reported instead of a misleading number.
"""
import argparse
import sys

import numpy as np


def load(path):
    d = np.load(path, allow_pickle=False)
    sols = d["Sols"]
    names = sols.dtype.names or ()
    G = np.asarray(sols["G"]) if "G" in names else np.asarray(d["Gains"])
    cat = d["ClusterCat"] if "ClusterCat" in d else d["SkyModel"]
    ra = np.asarray(cat["ra"], dtype=float)
    dec = np.asarray(cat["dec"], dtype=float)
    return G, ra, dec


def scalar_gains(G):
    """(nt, nch, na, nd) complex scalar gains from Sols.G (or already 4-D)."""
    G = np.asarray(G, dtype=complex)
    if G.ndim == 6:
        return G[..., 0, 0]
    if G.ndim == 4:
        return G
    raise ValueError("unexpected Sols.G shape %r" % (G.shape,))


def direction_order(ra, dec):
    return np.lexsort((dec, ra))


def phase_invariant_diff(g_a, g_b):
    """g_a, g_b: (nt, nch, na, nd). Removes the global complex factor per slot.

    Dividing by antenna 0 is exact for the degeneracy but amplifies any error by
    1/|g_0|: when the reference antenna is nearly flagged the number explodes for
    reasons that have nothing to do with the solver. Kept for continuity; prefer
    ``residual_fraction``, which fits the factor instead of assuming an antenna.
    """
    a = g_a / g_a[..., :1, :]
    b = g_b / g_b[..., :1, :]
    return float(np.nanmax(np.abs(a - b)))


def fit_degeneracy(g_a, g_b):
    """Per-slot complex factor c (shape (nt, nch, 1, nd)) with g_b ~ c * g_a.

    Least squares over the antenna axis, per (time, channel, direction) slot: that
    is exactly the set of factors the self-calibration degeneracy allows.
    """
    num = np.nansum(g_b * np.conj(g_a), axis=-2, keepdims=True)
    den = np.nansum(np.abs(g_a) ** 2, axis=-2, keepdims=True)
    with np.errstate(invalid="ignore", divide="ignore"):
        return num / den


def residual_fraction(g_a, g_b):
    """Per-slot fraction of gain power in g_b not explained by a global factor.

    Returns shape (nt, nch, nd), in [0, ~1]: 0 means the two runs are the same
    solutions up to the degeneracy, 1 means they are unrelated. Bounded, so a
    single bad antenna cannot masquerade as a catastrophic difference.

    It is an RMS over antennas, so a single bad antenna is diluted: an 80 %
    error on one of 350 antennas moves it by only ~4 %. Use
    ``per_antenna_residual`` to see that antenna.
    """
    c = fit_degeneracy(g_a, g_b)
    r = g_b - c * g_a
    num = np.nansum(np.abs(r) ** 2, axis=-2)
    den = np.nansum(np.abs(g_b) ** 2, axis=-2)
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.sqrt(num / den)


def per_antenna_residual(g_a, g_b):
    """Per-antenna residual after removing the best global factor (shape as input).

    Expressed in units of the slot's gain scale, so a single antenna that moved
    between the runs is visible even when it is diluted in the RMS.
    """
    c = fit_degeneracy(g_a, g_b)
    r = np.abs(g_b - c * g_a)
    scale = np.sqrt(np.nanmean(np.abs(g_b) ** 2, axis=-2, keepdims=True))
    with np.errstate(invalid="ignore", divide="ignore"):
        return r / scale


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("sols_a")
    p.add_argument("sols_b")
    p.add_argument("--tol", type=float, default=0.05,
                   help="warn if the invariant gain difference exceeds this (default 0.05)")
    p.add_argument("--tol-pos", type=float, default=1e-3,
                   help="max direction position difference in radians (default 1e-3)")
    args = p.parse_args(argv)

    Ga, ra_a, dec_a = load(args.sols_a)
    Gb, ra_b, dec_b = load(args.sols_b)
    ga, gb = scalar_gains(Ga), scalar_gains(Gb)
    if ga.shape != gb.shape:
        print("incomparable: Sols.G shapes differ (%r vs %r)" % (ga.shape, gb.shape))
        return 1

    ia = direction_order(ra_a, dec_a)
    ib = direction_order(ra_b, dec_b)
    sep = float(np.max(np.maximum(np.abs(ra_a[ia] - ra_b[ib]), np.abs(dec_a[ia] - dec_b[ib]))))
    print("max direction position difference = %.3e rad" % sep)
    if sep > args.tol_pos:
        print("incomparable: facet directions differ (the clustering differs between runs)")
        return 1

    d = phase_invariant_diff(ga[..., ia], gb[..., ib])
    rho = residual_fraction(ga[..., ia], gb[..., ib])
    finite = np.isfinite(rho)
    print("max diffs (legacy, antenna-0 normalised) = %.4f  <- explodes if the reference antenna is weak"
          % d)
    print("median |g[ant0]| = %.3e (a) / %.3e (b)" % (
        float(np.nanmedian(np.abs(ga[..., 0, :]))),
        float(np.nanmedian(np.abs(gb[..., 0, :])))))
    if not finite.any():
        print("incomparable: no finite solution slots")
        return 1
    r = rho[finite]
    p50, p90, p99 = np.percentile(r, [50, 90, 99])
    print("degeneracy-projected residual: p50=%.4f p90=%.4f p99=%.4f max=%.4f"
          % (p50, p90, p99, r.max()))
    it, ich, idir = np.unravel_index(np.nanargmax(np.where(finite, rho, np.nan)), rho.shape)
    print("worst slot: t=%d ch=%d dir=%d (ra=%.4f deg dec=%.4f deg)"
          % (it, ich, idir, np.degrees(ra_a[ia][idir]), np.degrees(dec_a[ia][idir])))
    c = np.abs(fit_degeneracy(ga[..., ia], gb[..., ib]))
    c = c[np.isfinite(c)]
    if c.size:
        print("fitted amplitude scale |c|: median=%.3f min=%.3f max=%.3f"
              % (np.median(c), c.min(), c.max()))

    pa = per_antenna_residual(ga[..., ia], gb[..., ib])
    fi = np.isfinite(pa)
    if fi.any():
        it, ich, iant, idir = np.unravel_index(
            np.nanargmax(np.where(fi, pa, np.nan)), pa.shape)
        print("worst antenna: %.3f of the slot gain scale (t=%d ch=%d ant=%d dir=%d)"
              % (pa[it, ich, iant, idir], it, ich, iant, idir))

    dmax = float(r.max())
    verdict = "ok" if dmax <= args.tol else "DIFFERS"
    print("verdict (projected max %.4f vs tol %.3f) %s" % (dmax, args.tol, verdict))
    return 0 if verdict == "ok" else 1


if __name__ == "__main__":
    sys.exit(main())
