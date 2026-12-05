"""Least-squares fit in log-current space, where multiplicative noise is uniform."""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

from .model import VT_300K, diode_current


def fit_diode(v, i, vt=VT_300K, start=(1e-11, 1.5, 1.0), rel_noise=None):
    """Fit Is, n and Rs to forward-bias data (I > 0).

    Residuals are ln(I_model) - ln(I_measured), appropriate for relative noise. Uncertainties come from
    the Jacobian, scaled by the reduced chi^2 when rel_noise is not given.
    Returns dict with values, 1-sigma errors, reduced chi^2 and residuals.
    """
    v = np.asarray(v, float)
    i = np.asarray(i, float)
    keep = i > 0
    v, i = v[keep], i[keep]

    def residuals(p):
        model = diode_current(v, 10 ** p[0], p[1], p[2], vt)
        return np.log(np.clip(model, 1e-300, None)) - np.log(i)

    p0 = [np.log10(start[0]), start[1], start[2]]
    sol = least_squares(residuals, p0, bounds=([-20, 0.5, 0.0], [-3, 5.0, 1e4]), x_scale="jac")
    dof = v.size - 3
    sigma2 = rel_noise**2 if rel_noise else float(sol.fun @ sol.fun) / dof
    cov = np.linalg.pinv(sol.jac.T @ sol.jac) * sigma2
    err = np.sqrt(np.diag(cov))
    i_s = 10 ** sol.x[0]
    return {"I_s": i_s, "n": sol.x[1], "R_s": sol.x[2],
            "I_s_err": i_s * np.log(10) * err[0], "n_err": err[1], "R_s_err": err[2],
            "reduced_chi2": float(sol.fun @ sol.fun) / dof / (rel_noise**2 if rel_noise else 1.0),
            "residuals": sol.fun, "v": v}
