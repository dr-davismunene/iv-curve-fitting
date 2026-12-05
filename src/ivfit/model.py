"""Diode with series resistance, solved explicitly with the Lambert W function."""
from __future__ import annotations

import numpy as np
from scipy.special import wrightomega

K_B, Q_E = 1.380649e-23, 1.602176634e-19


def thermal_voltage(temperature_k):
    return K_B * temperature_k / Q_E


VT_300K = thermal_voltage(300.0)


def diode_current(v, i_s, n, r_s, vt=VT_300K):
    """Current through I = Is (exp((V - I Rs)/(n Vt)) - 1).

    For Rs > 0 the implicit equation has the explicit solution
    I = (n Vt / Rs) W((Is Rs / n Vt) exp((V + Is Rs) / n Vt)) - Is, evaluated with the Wright omega
    function W(e^z) so that large forward bias does not overflow.
    """
    v = np.asarray(v, float)
    nvt = n * vt
    if r_s <= 0:
        return i_s * np.expm1(v / nvt)
    z = np.log(i_s * r_s / nvt) + (v + i_s * r_s) / nvt
    return nvt / r_s * np.real(wrightomega(z)) - i_s


def synthetic_iv(i_s=1e-10, n=1.8, r_s=2.5, v=None, rel_noise=0.02, seed=0, vt=VT_300K):
    """Forward-bias data from known parameters with multiplicative measurement noise."""
    v = np.linspace(0.2, 1.2, 41) if v is None else np.asarray(v, float)
    rng = np.random.default_rng(seed)
    i = diode_current(v, i_s, n, r_s, vt) * (1 + rng.normal(0, rel_noise, v.size))
    return v, i
