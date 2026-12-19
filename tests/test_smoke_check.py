"""Unit tests for the smoke-check tolerance helper (no FITS/astropy needed)."""
from scripts.smoke_check import stat_passes


def test_relative_tolerance():
    passed, diff, allowed, rel = stat_passes(0.104, 0.100, 0.05)
    assert passed
    assert abs(diff - 0.004) < 1e-15
    assert abs(allowed - 0.005) < 1e-15
    assert abs(rel - 0.04) < 1e-15
    assert not stat_passes(0.106, 0.100, 0.05)[0]


def test_absolute_floor_for_near_zero_stat():
    expected = 6.295e-06
    tol = 0.1
    floor = 1.31e-5
    # The relative tolerance alone is 6.3e-7; the floor allows 1.31e-5.
    passed, diff, allowed, rel = stat_passes(expected + 1.0e-5, expected, tol, floor)
    assert passed
    assert abs(diff - 1.0e-5) < 1e-15
    assert allowed == floor
    assert rel > tol
    assert not stat_passes(expected + 2.0e-5, expected, tol, floor)[0]


def test_floor_does_not_widen_a_looser_relative_tolerance():
    passed, _diff, allowed, _rel = stat_passes(0.00029, 0.00025, 0.2, 1.31e-5)
    assert passed
    assert abs(allowed - 0.2 * 0.00025) < 1e-15
