"""Tests for the SEC molecular-weight calibration (fit_mw_calibration)."""

import numpy as np
import pytest

from chromatography import MW_STANDARD_KITS, SECChromatogram, fit_mw_calibration

BIORAD = [m for _, m in MW_STANDARD_KITS["biorad-gfs"][1]]
TIMES = [8.6, 10.9, 12.8, 14.3, 17.9]


def test_biorad_kit_values():
    title, stds = MW_STANDARD_KITS["biorad-gfs"]
    assert "Bio-Rad" in title
    assert [m for _, m in stds] == [670.0, 158.0, 44.0, 17.0, 1.35]


def test_exact_line_is_recovered():
    t = np.array([5.0, 7.5, 10.0, 12.5])
    mw = 10 ** (4 - 0.25 * t)
    cal = fit_mw_calibration(t, mw, 1)
    assert cal.coefficients == pytest.approx((-0.25, 4.0), rel=1e-12)
    assert cal.r2 == pytest.approx(1.0, abs=1e-12)
    assert max(abs(r) for r in cal.residual_pct) < 1e-9
    assert cal(10.0) == pytest.approx(10 ** 1.5, rel=1e-12)


@pytest.mark.parametrize("degree", [1, 2, 3])
def test_biorad_fit_is_good_and_monotonic(degree):
    cal = fit_mw_calibration(TIMES, BIORAD, degree)
    assert cal.r2 > 0.999
    assert cal.monotonic
    assert len(cal.residual_pct) == 5
    # interpolation stays inside the standards' MW range
    assert BIORAD[-1] < cal(13.0) < BIORAD[0]


def test_extrapolation_flag():
    cal = fit_mw_calibration(TIMES, BIORAD, 1)
    assert cal.extrapolated(8.0) is True
    assert cal.extrapolated(12.0) is False
    assert list(cal.extrapolated([8.0, 12.0, 18.5])) == [True, False, True]


def test_non_monotonic_fit_is_flagged():
    cal = fit_mw_calibration([8.0, 9.0, 13.0, 14.0, 15.0], [670.0, 158.0, 300.0, 17.0, 1.35], 3)
    assert not cal.monotonic


@pytest.mark.parametrize(
    "times, mws, degree",
    [
        ([10.0, 15.0], [150.0, 15.0], 2),           # too few points
        ([10.0, 10.0, 12.0], [100.0, 90.0, 10.0], 2),  # duplicate times
        ([10.0, 12.0], [100.0, 0.0], 1),            # non-positive MW
        ([10.0, 12.0], [100.0, 10.0], 4),           # unsupported degree
    ],
)
def test_invalid_input_raises(times, mws, degree):
    with pytest.raises(ValueError):
        fit_mw_calibration(times, mws, degree)


def test_calibration_plugs_into_sec_chromatogram():
    cal = fit_mw_calibration(TIMES, BIORAD, 1)
    t = np.linspace(8, 18, 11)
    sec = SECChromatogram(t, np.ones_like(t), mw_calibration=cal)
    np.testing.assert_allclose(sec.molecular_weights(), cal(t))
