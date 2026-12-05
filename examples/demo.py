"""Produce docs/iv_demo.png: diode fit with series resistance and residuals (synthetic data)."""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from ivfit import diode_current, fit_diode, synthetic_iv

v, i = synthetic_iv(i_s=1e-10, n=1.8, r_s=2.5, rel_noise=0.02, seed=4)
fit = fit_diode(v, i)
vv = np.linspace(0.15, 1.25, 300)
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8, 5.2), sharex=True, gridspec_kw={"height_ratios": [3, 1]})
ax1.semilogy(v, i, "o", color="#2f5fb3", ms=4, label="synthetic measurements (2 % noise)")
ax1.semilogy(vv, diode_current(vv, fit["I_s"], fit["n"], fit["R_s"]), "k-", lw=1,
             label=(f"fit: n = {fit['n']:.3f} ± {fit['n_err']:.3f}, Rs = {fit['R_s']:.2f} ± {fit['R_s_err']:.2f} Ω, "
                    f"Is = {fit['I_s']:.2e} A"))
ax1.semilogy(vv, diode_current(vv, fit["I_s"], fit["n"], 0.0), "--", color="#d1772e", lw=1,
             label="same diode without series resistance")
ax1.set(ylim=(1e-8, 10), ylabel="current (A)", title="Diode I–V fit (true values: n = 1.8, Rs = 2.5 Ω, Is = 1e-10 A)")
ax1.legend(fontsize=7.5)
ax2.axhline(0, color="grey", lw=0.6)
ax2.plot(fit["v"], fit["residuals"] * 100, "o", ms=3, color="#2f5fb3")
ax2.set(xlabel="voltage (V)", ylabel="residual (%)")
fig.tight_layout()
out = Path(__file__).resolve().parents[1] / "docs" / "iv_demo.png"
fig.savefig(out, dpi=130)
print("saved", out)
