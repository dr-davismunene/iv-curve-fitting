# I-V Curve Fitting

[![tests](https://github.com/dr-davismunene/iv-curve-fitting/actions/workflows/tests.yml/badge.svg)](https://github.com/dr-davismunene/iv-curve-fitting/actions/workflows/tests.yml)
[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24863448.svg)](https://doi.org/10.5281/zenodo.24863448)
![Python](https://img.shields.io/badge/python-3.10%20%7C%203.11%20%7C%203.12-blue)
![License: MIT](https://img.shields.io/badge/license-MIT-green)
![Lint: ruff](https://img.shields.io/badge/lint-ruff-informational)

Fits current–voltage curves of a diode with series resistance, using the exact Lambert-W solution of the implicit diode equation, and reports the saturation current, ideality factor and series resistance with standard errors and residuals.

**Origin.** This is an open reference implementation of the nonlinear-fitting and uncertainty methods I use in my research and teaching (University of Nairobi, 2021–2025; Technical University of Kenya, 2023–2025), applied to a standard device model. It was written in 2026 and is demonstrated on **synthetic** I–V data with known parameters.

![Diode I-V fit with series resistance and residuals](docs/iv_demo.png)

## What it does

- `diode_current`: I = Is[exp((V − IRs)/nVt) − 1] solved explicitly with the Wright omega form of Lambert W, stable at high forward bias.
- `thermal_voltage`: kT/q at any temperature.
- `fit_diode`: least squares on ln I (correct for relative measurement noise), returning Is, n and Rs with standard errors, reduced χ² and residuals.
- `synthetic_iv`: forward-bias data from known parameters with multiplicative noise, for testing.

## What the tests check

| Test | Expectation |
|---|---|
| Exact solution | Satisfies the implicit diode equation to 10⁻⁹ across forward and reverse bias |
| Limits | Rs = 0 reduces to the Shockley equation; reverse current saturates at −Is |
| Physics | Series resistance limits high-bias current |
| Recovery | Fit recovers Is, n and Rs within 4σ, with Rs determined to better than 10 % |
| Uncertainty | More points give smaller errors; noise-free data are fitted exactly |

## Installation

```bash
git clone https://github.com/dr-davismunene/iv-curve-fitting.git
cd iv-curve-fitting
pip install -e ".[dev]"      # package plus test and plotting tools
```

## Run it

```bash
pytest -q                     # run the test suite
ruff check .                  # lint
python examples/demo.py       # regenerate the figure in docs/
```

## Example

```python
from ivfit import fit_diode

fit = fit_diode(voltage, current)        # forward-bias measurements
print(f"n = {fit['n']:.3f} ± {fit['n_err']:.3f}, Rs = {fit['R_s']:.2f} ± {fit['R_s_err']:.2f} ohm")
```

## Project structure

```
iv-curve-fitting/
├── src/ivfit/model.py   diode equation (Lambert W) and synthetic data
├── src/ivfit/fit.py     least-squares fit with uncertainties
├── tests/               exactness, limits and recovery tests
├── examples/demo.py     regenerates docs/iv_demo.png
└── .github/workflows/   lint and tests on every push
```

## Scope and limitations

- Single-diode model without shunt resistance; leaky devices and solar cells under illumination need the shunt and photocurrent terms.
- Assumes relative (multiplicative) noise; for an instrument with a fixed current floor, weight the residuals accordingly.
- Rs is only determined when the data reach currents where I·Rs is comparable to nVt; the reported error shows when it is not.
- Temperature is fixed during a sweep; self-heating at high current is not modelled.

## Citation

If this code helps your work, please cite it using the metadata in [`CITATION.cff`](CITATION.cff), or use GitHub's **Cite this repository** button.

## Author

Dr. Davis Munene, PhD Physicist and Computational Researcher
[Portfolio](https://dr-davismunene.github.io) · [LinkedIn](https://www.linkedin.com/in/dr-davis-munene-449544447/)

Licence: MIT
