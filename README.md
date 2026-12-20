# DCpack

DCpack computes double Compton emission, e⁻ + γ₀ → e⁻ + γ₁ + γ₂.
The numerical methods and notation are described in [Ravenni & Chluba, JCAP 10 (2020) 025](https://doi.org/10.1088/1475-7516/2020/10/025) ([preprint](https://arxiv.org/abs/2005.06941)).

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

The default calculation integrates directly. It does not need the large archives. For a fresh checkout, extract only the required datasets.

```sh
tar -xkf DCData.tar.gz Data/Tables
tar -xkf SoftPhotons.tar.gz SoftPhotons
```

| File | Role |
| --- | --- |
| `Data/Tables/p_*.dat` | Precomputed lower-photon kernel. The reader uses indices 0000–0146, with separate files below and above a kinematic cusp. It reconstructs the momentum grid from the indices. The repeated momentum headers are unreliable. |
| `DCData.tar.gz` | Main grid, backup grids and the dilogarithm table. |
| `DCPack.tar.gz` | Standalone interpolation sources and another copy of the main grid. |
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
