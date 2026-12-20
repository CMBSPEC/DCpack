# DCpack for Python

The [example notebook](notebooks/DCpack_examples.ipynb) plots the thermal coefficients and compares the energy budgets of the four double Compton mixing modes. The Python extension calls the same [C++ operator](../Include/DC_mixing_matrix.h) as the standalone examples. The built-in fits require no external tables, Boost or Cuba.

## Run the notebook

From the DCpack root, use Python 3.9 or newer and a C++11 compiler. In an environment with NumPy, setuptools, pybind11, Matplotlib, ipykernel and JupyterLab already installed, run

```sh
make py
make check-python
make notebook
```

For a fresh installation in a virtual environment, run

```sh
python3 -m venv Python/.venv
source Python/.venv/bin/activate
python -m pip install './Python[examples]'
jupyter lab Python/notebooks/DCpack_examples.ipynb
```

Use `python -m pip install ./Python` for the library alone. Build from the full checkout so the compiler can find `Source/` and `Include/`. The `make` targets build in place and use the active virtual environment when available. For local development, install `pybind11` and `setuptools` in that environment too.

## Thermal fits

Use $y=h\nu/(k_B T_\gamma)$ and $\theta_\gamma=k_B T_\gamma/(m_e c^2)$ with $0\leq\theta_\gamma\leq 0.03$. A scalar frequency returns floats. A one-dimensional input returns NumPy arrays.

```python
import numpy as np
import dcpack as dc

y = np.geomspace(1.e-5, 150, 641)
rates = dc.coefficients(y, theta_gamma=0.02)
print(rates.H_DC[:3], rates.a_e[:3], rates.ae_over_theta[:3])
```

The individual functions are `dc.H_DC`, `dc.a_e` and `dc.ae_over_theta`. The last gives the finite cold limit at $\theta_\gamma=0$. DCpack extrapolates the fitted Wien tail from $y=100$ through $150$ and sets soft production to zero above $150$.

## Apply a mixing matrix

Supply a positive, strictly increasing grid. Set `order=1` for linear interpolation (default) or `order=3` for cubic Lagrange interpolation. Pass `weights=Int_wi` to reuse your integration weights for $dy$. The default integrates $dy=y\,d\ln y$ with the trapezoidal rule.

```python
op = dc.MixingMatrix(y, theta_gamma=0.02, order=3)
Delta_n_over_G = 1.e-5 * (y / np.tanh(y / 2) - 4)
rate = op.apply(Delta_n_over_G, Theta_e=0.0)
print("Hard photon number change", (op.w / op.x) @ rate.hard)
print("Photon plus electron energy change", op.w @ rate.photons + rate.matter)

op.update_temperature(0.015)
op.set_mode("gould")
gould = op.apply(Delta_n_over_G)
```

The input is $\Delta n_i/G_i$ with $G_i=y_i e^{-y_i}/(1-e^{-y_i})^2$. The electron perturbation is $\Theta_e=(T_e-T_\gamma)/T_\gamma$. A common shift $\Delta n_i/G_i=\Theta_e$ gives zero response.

| `mode` | Energy source |
| --- | --- |
| `emissivity_only` | Prescribed emission and absorption with external energy supply |
| `emissivity_Y` | A compensating $Y$ distortion takes the emitted energy from the photons |
| `gould` | Cold pair redistribution with thermal emissivity and $a_e=0$ |
| `full` (default) | Thermal pair redistribution and electron energy exchange |

- `rate.photons` is the sum of `rate.soft` and `rate.hard`, in units of $x_i^3\partial_\tau n_i/\kappa_{\rm DC}(T_z)$. The electron term `rate.matter` is zero outside full mode.
- `op.M`, `op.M_soft`, `op.B`, `op.E`, `op.E_soft`, `op.rates` and the grids are independent copies. Use `apply` to evaluate a spectrum without copying the dense matrices.
- For many nearby temperatures, `op.set_temperature_grid([0.014, 0.016, 0.018])` enables linear interpolation in $\theta_\gamma$ for the two pair modes. Use `op.set_temperature_grid([])` to restore direct integration.

## Fixed reference temperature grid

By default $x=y$ and $T_z=T_\gamma$. On a grid $x=h\nu/(k_B T_z)$, pass the ratio $r=T_\gamma/T_z$ and optional weights for $dx$. DCpack evaluates the fits at $y=x/r$ and $\theta_\gamma=r\theta_z$. The matrix and `H_DC_Tz` include the $r^5$ normalization.

```python
x = np.geomspace(1.e-5, 150, 641)
op = dc.MixingMatrix.from_Tz(x, theta_z=0.01, Tg_Tz=1.01)
op.update_Tz(theta_z=0.009, Tg_Tz=1.02)
emissivity = dc.H_DC_Tz(x, theta_z=0.009, Tg_Tz=1.02)
```

For a spectrum stored as `Delta_n_z` relative to the blackbody at $T_z$, use `op.Delta_n_over_G_from_Tz(Delta_n_z)`. An implicit solver can obtain the coupled block for $(\Delta n_i,\Delta T_e)$ from `op.coupled_matrix(kappa_DC_z, T_z, U_z_over_CV)`. See the [normalization and conservation equations](../Examples/DC_mixing_matrix.md).

## One monoenergetic kernel point

This optional calculation needs the [DCcalc executable](../README.md#build). From the repository root, the following reproduces `example.ini` for the lower-energy photon.

```python
point = dc.kernel(p=0.1, omega0=0.1, w2=0.2, component="low")
print(point.kernel, point.error, point.probability, point.fail)
```

Here $p$ is in units of $m_ec$, $\omega_0$ in units of $m_ec^2$, and $w_2=\omega_2/\omega_0$. Choose `low`, `high` or `total` for the DCcalc photon labels. Each call runs the executable in a temporary directory. Pass `executable="/path/to/DCcalc"` when working elsewhere. The expected kernel is about $0.49158$ and includes $G_{\rm soft}$. Check the integration diagnostics before using the value.
