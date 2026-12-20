# DCpack 2.0

DCpack computes double Compton emission, e⁻ + γ₀ → e⁻ + γ₁ + γ₂.
The numerical methods and notation for the direct calculation are described in [Ravenni & Chluba, JCAP 10 (2020) 025](https://doi.org/10.1088/1475-7516/2020/10/025) ([preprint](https://arxiv.org/abs/2005.06941)).

## Python interface

The [Python guide](Python/README.md) covers installation, temperature updates and the optional monoenergetic `DCcalc` interface. The [example notebook](Python/notebooks/DCpack_examples.ipynb) plots the thermal fits and compares photon number and energy transfer in the four mixing modes.

From the repository root, run `python -m pip install ./Python` in a virtual environment. With the local build dependencies installed, `make py` builds in place, `make check-python` runs the tests and `make notebook` opens JupyterLab.

```python
import numpy as np
import dcpack as dc

y = np.geomspace(1.e-5, 150, 641)
op = dc.MixingMatrix(y, theta_gamma=0.02, order=3)
Delta_n_over_G = 1.e-5 * (y / np.tanh(y / 2) - 4)
rate = op.apply(Delta_n_over_G, Theta_e=0.0)
```

## Double Compton mixing matrix

Use [`Mdc_representation`](Include/DC_mixing_matrix.h) for the linearised photon and electron equations. Compile `Source/DC_mixing_matrix.cpp` with `-IInclude` and C++11 or later. The mixing matrix uses the built-in thermal fits and needs only the standard library. Run `make check-mixing` to build and run both examples.

Supply a positive, strictly increasing grid $y_i=h\nu_i/(k_B T_\gamma)$ and $0\leq\theta_\gamma=k_B T_\gamma/(m_ec^2)\leq0.03$. The grid may be nonuniform. For a solver with existing integration weights `Int_wi` for $dy$, initialise once and update the radiation temperature at each step.

```cpp
#include "DC_mixing_matrix.h"
using namespace DC_mixing_matrix;

Mdc_representation dc;
dc.init(yarr, Int_wi, theta_gamma, 3);    // cubic Lagrange interpolation in y

dc.update_temperature(theta_new);
const auto &m = dc.data();                // M, M_soft, B, E, E_soft and rates
auto rate = dc.apply(Delta_n_over_G, Theta_e);  // photons, soft, hard and matter
```

- For linear interpolation and default trapezoidal weights in $\ln y$, use `Mdc_representation dc(yarr, theta_gamma);`.
- The class retains the grid, weights and interpolation stencils. Each new temperature updates the matrices, loss coefficients $B_i=-M_{ii}$, temperature columns and `m.rates[i]` with $H_{\rm DC}$, $a_e$ and $a_e/\theta_\gamma$. Repeated temperatures reuse the current result. The CSpack-style call `const auto &M = dc.Get_Mdc(theta_new);` updates the same state.
- Supply `Delta_n_over_G[i]` as $\Delta n_i/G_i$, where $G_i=y_i e^{-y_i}/(1-e^{-y_i})^2$. For a common temperature shift, $\Delta n_i=G_i\Theta_e$ with $\Theta_e=(T_e-T_\gamma)/T_\gamma$, so $\Theta_e-\Delta n_i/G_i=0$ at every frequency.
- The photon response is $y_i^3\partial_\tau n_i/\kappa_{\rm DC}$. The hard component conserves photon number. The soft component accounts for net photon production. In the default full mode the matter term balances the total photon energy change.
- For an implicit solver evolving $(\Delta n_i,\Delta T_e)$, call `dc.coupled_matrix(kappa_DC, T_gamma, U_gamma_over_CV)` with the current physical factors.
- Direct integration is the default. For many nearby temperatures, `dc.set_temperature_grid({0.019, 0.021, 0.023});` enables linear interpolation between cached temperatures for both pair modes. Check convergence with temperature spacing. Use `dc.set_temperature_grid({});` to return to direct integration.

The [mixing matrix guide](Examples/DC_mixing_matrix.md) covers normalisation, the Gould limit, the soft cutoff at $y=150$ and conservation checks. See [the working example](Examples/check_DC_operator.cpp) for CSpack weights and temperature updates.

### Choose the mixing matrix

| Setting | Photon source | Electron heating |
| --- | --- | --- |
| `Mode::emissivity_only` | Diagonal emission and absorption driven by $\Theta_e-\Delta n_i/G_i$. The emitted energy is supplied externally. | Zero |
| `Mode::emissivity_Y` | Same diagonal source. A $Y$ distortion of opposite energy conserves photon number in the redistribution. | Zero |
| `Mode::gould` | Cold Gould pair redistribution with the thermal $H_{\rm DC}$ and $a_e=0$. All emitted energy comes from the photons. | Zero |
| `Mode::full` (default) | Thermal pair redistribution with the fitted $a_e$. | Balances the net photon energy change |

```cpp
Mdc_representation dc(Mode::emissivity_only);
dc.init(yarr, Int_wi, theta_gamma, 3);
auto local = dc.apply(Delta_n_over_G, Theta_e);

dc.set_mode(Mode::emissivity_Y);
auto compensated = dc.apply(Delta_n_over_G, Theta_e);

dc.set_mode(Mode::gould);
auto gould = dc.apply(Delta_n_over_G, Theta_e);

dc.set_mode(Mode::full);
auto full = dc.apply(Delta_n_over_G, Theta_e);
```

Use the actual radiation temperature for all four settings. The two emissivity settings retain the $\Theta_e$ source even though the electron equation receives no feedback. In Gould mode the independent $\Theta_e$ source vanishes. The [mode definitions](Examples/DC_mixing_matrix.md#choose-the-mixing-matrix) give the equations and conservation properties.

`set_mode` updates the matrices on the current grid. The selection persists across `init`, `init_Tz` and temperature updates. Use `dc.data().M` and `dc.data().E` for the photon matrix and temperature column. The coupled block has a zero electron row in all three simplified settings.

### Using a reference temperature

Let $T_\gamma$ describe the high-frequency blackbody and use $T_z$ for the solver grid. Define $r=T_\gamma/T_z=1+\Theta_\gamma$, $x=h\nu/(k_BT_z)$ and $\theta_z=k_BT_z/(m_ec^2)$. DCpack evaluates the thermal kernel at $y=x/r$ and $\theta_\gamma=r\theta_z$. The emissivity in units of $\kappa_{\rm DC}(T_z)$ is $r^5 H_{\rm DC}(y,\theta_\gamma)$.

```cpp
Mdc_representation dc;
dc.init_Tz(xarr, Int_wi, theta_z, Tg_Tz, 3);  // weights for dx
dc.update_Tz(theta_z_new, Tg_Tz_new);

const auto &m = dc.data();
// Convert a distortion supplied as Delta_n_z = n - n_Pl(x).
auto Delta_n_over_G = m.Delta_n_over_G_from_Tz(Delta_n_z);
auto rate = dc.apply(Delta_n_over_G, Theta_e);
auto block = dc.coupled_matrix(kappa_DC_z, T_z, U_z_over_CV);
```

The electron perturbation is always $\Theta_e=(T_e-T_\gamma)/T_\gamma$. A spectrum already centred on $T_\gamma$ uses $\Delta n_i/G_i$ directly. The returned photon response is $x_i^3\partial_\tau n_i/\kappa_{\rm DC}(T_z)$. The matrix includes the fifth power. Use `m.H_DC_Tz(i)` or `H_DC_Tz(x, theta_z, Tg_Tz)` for the corresponding emissivity alone.

## Run one point

Run from the repository root. The program resolves data and output paths relative to the current directory.

```sh
mkdir -p output
./DCcalc -h
./DCcalc -f example.ini -w -L 1
cat output/OUTPUT_example_SingleW2_LabelLow.dat
```

For this example, electron momentum `p_momentum = 0.1` is in units of mₑc, incident energy `omega0 = 0.1` is in units of mₑc² and `w2 = 0.2` is ω₂/ω₀. The second output column should be about **0.49158**. The remaining columns give the integration error estimate, Cuba probability diagnostic and failure flag. Check these before fitting. The probability is a numerical diagnostic.

- Omit `-w` to sample a spectrum. Add `-l` for logarithmic spacing.
- `-L 1` selects the lower-energy photon (emission/absorption). `-L 2` selects the higher-energy photon (Compton-like scattering). Omit `-L` for the combined forward spectrum.
- The standard run refuses an existing output name. Move the previous result or use a differently named input file for another run.

## Build

Use a C++ compiler with OpenMP, Boost headers and the [Cuba integration library](https://feynarts.de/cuba/). The Makefile contains machine-specific paths. Override them as needed. This example assumes a compatible Cuba header and library in the same directory.

```sh
make CC=g++ CFLAGS='-O3 -std=c++17' BOOSTPATH='-I/path/to/boost/include' \
  CUBAPATH='-I/path/to/Cuba -L/path/to/Cuba -lcuba'
```

Cuba 4.2.2 declares `cubacores` with pointer arguments. The two calls in `Source/DCfunctions.cpp` pass integers. The tested macOS build uses GCC 15 and a local C++ overload, `inline void cubacores(int n, int p) { cubacores(&n, &p); }`, after the Cuba declarations. Where the local overrides are present, use `make -f .local/mac.mk`. That file and the compiled library are machine-local.

## Data and conventions

The archives are stored in [`Data/Archives/`](Data/Archives/). Direct integration and the mixing matrix work without extracting them. For the table readers, run the relevant command from the repository root so the files land in their runtime directories.

```sh
tar -xkf Data/Archives/DCData.tar.gz Data/Tables
tar -xkf Data/Archives/SoftPhotons.tar.gz SoftPhotons
```

| File | Role |
| --- | --- |
| `Data/Tables/p_*.dat` | Precomputed lower-photon kernel. The reader uses indices 0000–0146, with separate files below and above a kinematic cusp. It reconstructs the momentum grid from the indices. The repeated momentum headers are unreliable. |
| `Data/Archives/DCData.tar.gz` | Main grid, backup grids and the dilogarithm table. |
| `Data/Archives/DCPack.tar.gz` | Standalone interpolation sources and another copy of the main grid. |
| `Data/Archives/SoftPhotons.tar.gz` | Soft photon tables and interpolation code. |
| `SoftPhotons/data/Gaunt_soft.dat` | Soft limit G_soft(p, ω₀). The grid covers 0.01 ≤ p ≤ 10⁴ and 10⁻⁸ ≤ ω₀ ≤ 10⁴. The two temperature-averaged files are separate products. |
| `Data/DiLog.dat` | Spline input for radiative corrections (`-R`). |

For monoenergetic inputs write **K = G_soft × w₂H** in the paper's soft-normalized notation. The raw output and `get_wH` already include G_soft. The main grid supplies only K_low. Divide by w₂ for the emission/absorption ordinate in Fig. 10. Use the combined kernel divided by G_soft for the normalized spectra in Figs. 5–7.

## Split a saved spectrum (Figure 10)

Run a standard monoenergetic calculation without `-L`, then pass its total spectrum to the interpolator.

```sh
./DCcalc -f example.ini -w
./DCcalc -f output/OUTPUT_example_SingleW2.dat interpolate-tables
```

The resulting `*_Low.dat` columns are w₂, K_total, K_low and K_total − K_low. Use a total spectrum with w₂ ≥ 10⁻⁴. Subtraction can amplify interpolation errors where the high component is tiny.

The grid coordinate is p = γβ. New spectra store `p_momentum` at full precision. For older spectra the reader multiplies `eps` (γ) by `beta`, which works even if the saved γ rounds to one. When only γ is available as an initial condition, the code factors γ² − 1 into (γ − 1)(γ + 1). For very slow electrons, supply `p_momentum` or `beta` directly. The kinetic energy in units of mₑc² is p²/(γ + 1).

## Before using the legacy analysis modes

- The reader uses the extracted `Data/Tables/` grid unless a legacy `Data/Tables3/` directory is present. Use 10⁻⁴ ≤ p < 7.931016603333 and 10⁻⁴ ≤ ω₀ < 10. The tables do not cover resting electrons.
- `gaunt-factor` expects an external quasi-stationary spectrum even for the Planck case. For the historical Fig. 11 comparison use x₀ ≥ 2x₂. The current routine starts at x₂ + 10⁻⁴. Record this choice and test convergence.
- `Gaunt_soft_thg.dat` has 400 momentum entries in its header but 200 values per data row, excluding the leading column. Check the grid against `Gaunt_soft.dat` before use.

Start with `main.cpp` for mode selection, `Source/runmodes.cpp` for averaging and table generation, and `Source/DCfunctions.cpp` for the integrand.
