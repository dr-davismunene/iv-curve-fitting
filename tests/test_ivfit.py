import numpy as np
import pytest

from ivfit import VT_300K, diode_current, fit_diode, synthetic_iv, thermal_voltage


def test_thermal_voltage():
    assert VT_300K == pytest.approx(0.025852, rel=1e-4)
    assert thermal_voltage(600) == pytest.approx(2 * VT_300K)


def test_explicit_solution_satisfies_implicit_equation():
    v = np.linspace(-0.5, 1.2, 50)
    i_s, n, r_s = 1e-12, 1.7, 3.0
    i = diode_current(v, i_s, n, r_s)
    rhs = i_s * np.expm1((v - i * r_s) / (n * VT_300K))
    assert np.allclose(i, rhs, rtol=1e-9, atol=1e-18)


def test_zero_series_resistance_is_shockley_and_reverse_saturates():
    v = np.linspace(-1, 0.6, 20)
    assert np.allclose(diode_current(v, 1e-12, 1.5, 0.0), 1e-12 * np.expm1(v / (1.5 * VT_300K)))
    assert diode_current(-2.0, 1e-12, 1.5, 2.0) == pytest.approx(-1e-12, rel=1e-6)


def test_series_resistance_limits_high_bias_current():
    assert diode_current(1.0, 1e-12, 1.8, 5.0) < diode_current(1.0, 1e-12, 1.8, 0.0)


def test_fit_recovers_known_parameters():
    v, i = synthetic_iv(i_s=1e-10, n=1.8, r_s=2.5, rel_noise=0.02, seed=4)
    fit = fit_diode(v, i)
    assert abs(np.log10(fit["I_s"]) + 10) < 4 * fit["I_s_err"] / (fit["I_s"] * np.log(10))
    assert abs(fit["n"] - 1.8) < 4 * fit["n_err"]
    assert abs(fit["R_s"] - 2.5) < 4 * fit["R_s_err"]
    assert fit["R_s_err"] < 0.1 * 2.5  # the high-bias data genuinely constrain the series resistance
    assert fit["reduced_chi2"] == pytest.approx(0.02**2, rel=0.6)


def test_more_points_give_smaller_uncertainty():
    v1, i1 = synthetic_iv(v=np.linspace(0.2, 1.2, 15), seed=1)
    v2, i2 = synthetic_iv(v=np.linspace(0.2, 1.2, 120), seed=1)
    assert fit_diode(v2, i2)["n_err"] < fit_diode(v1, i1)["n_err"]


def test_noise_free_fit_is_exact():
    v, i = synthetic_iv(i_s=5e-11, n=1.3, r_s=0.8, rel_noise=0.0)
    fit = fit_diode(v, i)
    assert fit["n"] == pytest.approx(1.3, rel=1e-5) and fit["R_s"] == pytest.approx(0.8, rel=1e-4)
