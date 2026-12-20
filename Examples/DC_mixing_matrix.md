# Double Compton mixing matrix

Compile `Source/DC_mixing_matrix.cpp` with `-IInclude` and C++11 or later.
The implementation follows Section 9 of the Double Compton Equilibrium
manuscript. It includes both production and hard redistribution, with the
mean electron energy exchange from the finite-temperature model. At zero
temperature it uses the Gould kernel directly. The overall physical
prefactor $\kappa_{\rm DC}$ is separate.

## Initialise once per frequency grid

Supply strictly increasing, positive $y_i=h\nu_i/(k_BT_\gamma)$ and
$0\le\theta_\gamma=k_BT_\gamma/(m_ec^2)\le0.03$. The class owns copies of
the grid and weights. The simplest setup uses linear interpolation in $y$
and trapezoidal weights for $dy=y\,d\ln y$.

```cpp
#include "DC_mixing_matrix.h"
using namespace std;
namespace dc = DC_mixing_matrix;

dc::Mdc_representation op(yarr, theta_gamma);
op.update_temperature(theta_new);
const auto &m = op.data();
```

If the solver has its own quadrature, supply the same weights for $dy$
to evaluate photon and electron moments consistently. With CSpack
available, include `<iostream>` before `"CSpack_weights.h"` and use

```cpp
vector<double> Int_wi;
CSpack_weights::Integral_weights_logx(yarr, Int_wi);
dc::Mdc_representation op;
op.init(yarr, Int_wi, theta_gamma, 3);
```

The supplied weights must be positive and finite and must include the
Jacobian for $dy$. Order 1 uses linear interpolation in physical frequency
and matches the manuscript. Order 3 uses four-point Lagrange polynomials
with one-sided stencils at the ends. This works well on smoothly spaced
grids. Check convergence at sharp changes in grid spacing where the cubic
weights can become large.

## Apply to a distortion

Write $G_i=y_i e^{-y_i}/(1-e^{-y_i})^2$, $d_i=\Delta n_i/G_i$ and
$\Theta_e=(T_e-T_\gamma)/T_\gamma$. Use the dimensionless temperature
**difference** in this interface.

```cpp
auto rate = op.apply(d, Theta_e);
```

- `rate.photons[i]` is $y_i^3\partial_\tau n_i/\kappa_{\rm DC}$.
  Multiply by $\kappa_{\rm DC}/y_i^3$ for the occupation derivative.
- `rate.soft` and `rate.hard` split the same quantity into photon
  production and hard photon redistribution.
- `rate.matter` is $(C_V/U_\gamma)\partial_\tau T_e/\kappa_{\rm DC}$,
  where $U_\gamma=8\pi(k_BT_\gamma)^4/(hc)^3$ in the manuscript convention.

Use `const auto &m = op.data();` to read the photon matrix `m.M` with
`m.M[i][i] = -m.B[i]`.
The diagonal includes redistribution. The temperature column is `m.E`.
The soft part is available separately as `m.M_soft` and `m.E_soft`.
The application evaluates the equivalent difference form

$$
F_i=\sum_{j\ne i} M_{ij}(d_j-d_i)+E_i(\Theta_e-d_i),
\qquad Q_e=\sum_i w_i E_i(d_i-\Theta_e).
$$

This gives exact zero for $d_i=\Theta_e$ at all frequencies. For an
implicit solver with state $(\Delta n_i,\Delta T_e)$, use the entire
$(N+1)\times(N+1)$ block of Eq. (9.7) instead.

```cpp
auto block = op.coupled_matrix(kappa_DC, T_gamma, U_gamma_over_CV);
```

This block already includes $\kappa_{\rm DC}$ and the temperature units.
For a Gould calculation the shape uses `theta_gamma=0` in the setup
and the actual radiation temperature in the prefactor and block. Include
the DC terms only once when combining with the other processes.

## Use a fixed reference grid

The high-frequency blackbody sets $T_\gamma$. A solver can follow the
expansion with a separate reference temperature $T_z$. We use

$$
\Theta_e=\frac{T_e-T_\gamma}{T_\gamma}, \qquad
\Theta_\gamma=\frac{T_\gamma-T_z}{T_z}, \qquad
r=1+\Theta_\gamma=\frac{T_\gamma}{T_z}.
$$

The capital $\Theta$ denotes a fractional perturbation. The lower-case
$\theta_z=k_BT_z/(m_ec^2)$ and $\theta_\gamma=r\theta_z$ are dimensionless
temperatures. Supply the **ratio** `Tg_Tz` to the class. The thermal fits
require $0\le r\theta_z\le0.03$.

```cpp
dc::Mdc_representation op;
op.init_Tz(xarr, Int_wi, theta_z, Tg_Tz, 3);   // Int_wi integrates dx
op.update_Tz(theta_z_new, Tg_Tz_new);

const auto &m = op.data();
double H = m.rates[i].H_DC;     // thermal shape at y_i, theta_gamma
double H_z = m.H_DC_Tz(i);      // includes (T_gamma/T_z)^5
```

Omit `Int_wi` for the default logarithmic quadrature. The supplied
`m.x` and `m.w` stay fixed. The thermal grid is `m.y`, with
$x=h\nu/(k_BT_z)$ and $y=x/r$. Changing $r$ rebuilds the thermal grid
and discards matrices cached at the old ratio. The interpolation knots,
`update_temperature` and `Get_Mdc` always refer to $\theta_\gamma$.
Use `update_Tz` to change either $\theta_z$ or the ratio.

### Emissivity and moments

Write $\kappa_z=\kappa_{\rm DC}(T_z)$ and
$\kappa_\gamma=\kappa_{\rm DC}(T_\gamma)$. The leading prefactor is
proportional to temperature squared. The frequency denominator contributes
three more powers of $r$. See [Chluba & Sunyaev, Eqs. (8) and (10)](https://arxiv.org/pdf/1109.6552#page=4).

$$
\frac{\kappa_\gamma}{y^3}H_{\rm DC}(y,\theta_\gamma)
=\frac{\kappa_z}{x^3}\,r^5 H_{\rm DC}(x/r,r\theta_z).
$$

For a single frequency, `dc::H_DC_Tz(x, theta_z, Tg_Tz)` returns
$r^5 H_{\rm DC}(x/r,r\theta_z)$. The cutoff is $y>150$, or $x>150r$.
The physical electron energy fraction $a_e$ and its ratio to
$\theta_\gamma$ retain their thermal definitions.

The class includes $r^5$ once in `M`, `M_soft`, `B`, `E` and `E_soft`.
The weights in the energy integral obey $dx=r\,dy$. Thus for the same
physical frequencies and the same input $d$ we have

$$
F_{z,i}=\frac{x_i^3}{\kappa_z}\partial_\tau n_i=r^5 F_{\gamma,i},
\qquad
Q_{e,z}=\frac{C_V}{U_z\kappa_z}\partial_\tau T_e
=-\sum_i w_i F_{z,i}=r^6 Q_{e,\gamma},
$$

where $U_z=8\pi(k_BT_z)^4/(hc)^3$. Hard photon number still satisfies
$\sum_i w_i F^{\rm hard}_{z,i}/x_i=0$. Use the current physical factors
at $T_z$ to construct the coupled block. The class divides the electron
column by $T_\gamma=rT_z$ because $\Delta T_e=T_\gamma\Theta_e$.

### Spectrum stored relative to the reference blackbody

The collision term acts on the residual relative to $T_\gamma$. When the
stored distortion is $\Delta n_z=n-n_{\rm Pl}(x)$, first form

$$
d_i=\frac{\Delta n_{z,i}-[n_{\rm Pl}(y_i)-n_{\rm Pl}(x_i)]}{G(y_i)}.
$$

```cpp
auto d = m.d_from_Delta_n_z(Delta_n_z);
auto rate = op.apply(d, Theta_e);
auto block = op.coupled_matrix(kappa_DC_z, T_z, U_z_over_CV);
```

If the supplied distortion already uses $n_{\rm Pl}(y)$, simply divide
it by $G(y)$. A pure blackbody at $T_\gamma$ has $d=0$ for every $T_z$.
The block acts on $(n-n_{\rm Pl}(y), T_e-T_\gamma)$ at a fixed background.
A solver using $\Delta n_z$ must subtract the same blackbody shift from
its state when evaluating the source. Changes of the reference spectrum
during evolution belong to the host solver.

In the Wien tail a large blackbody shift can hide a tiny residual in
$\Delta n_z$. Store the residual about $T_\gamma$ directly when this
loss of precision matters.

## Update the temperature

At fixed $T_\gamma/T_z$ the class retains the Lagrange stencils. A new
radiation temperature updates all matrices and coefficients together. Requesting the current
temperature again skips the calculation. Use `init` again to change the
frequency grid, weights or interpolation order. This clears any cached
temperatures.

```cpp
op.update_temperature(theta_new);
const auto &m = op.data();
double H = m.rates[i].H_DC;
double a = m.rates[i].a_e;
double a_over_theta = m.rates[i].ae_over_theta;
```

The CSpack-style interface also updates the full state. A reference
tracks the current matrix. Copy it to keep a previous matrix across steps.

```cpp
const auto &M = op.Get_Mdc(theta_new);
dc::Matrix saved;
op.Get_Mdc(theta_new, saved);
```

Temperature interpolation is optional. The default is direct quadrature
at each new temperature. For repeated steps in a narrow range, specify
two or more strictly increasing temperatures in $[0,0.03]$.

```cpp
op.set_temperature_grid({0.019, 0.021, 0.023});
op.update_temperature(0.020);
auto interpolated = op.apply(d, Theta_e);

op.set_temperature_grid({});   // restore direct quadrature at the current temperature
auto direct = op.apply(d, Theta_e);
```

Changing this grid also updates the current result. The two bracketing
matrices are built as needed and reused on later steps. At a knot or
outside the supplied range the result comes from direct quadrature.
The local fits in `m.rates` always use the requested temperature, including
the finite limit of $a_e/\theta_\gamma$ at zero. At zero the operator uses
the Gould kernel directly.

The matrix entries can have either sign. Interpolation is linear in
$\theta_\gamma$ for one triangle of the full matrix, the production
matrix and both temperature columns. The opposite triangle follows from
reciprocity. Reconstructing the diagonal then preserves equilibrium.
The example at $\theta_\gamma=0.020$ between 0.019 and 0.021 gives a
maximum photon response difference of about 0.034% of the peak direct
response for a test $y$ distortion. Check convergence for the temperatures
and spectra of interest.

Each stored temperature uses two dense $N\times N$ arrays, about 16 MB
for 1,000 frequencies. The class retains the current state and at most
two additional temperatures for interpolation. Setup and application
both scale quadratically at fixed frequency range.

The standalone `compute_mixing_matrix` and `interpolate` functions remain
available for callers that manage their own `MixingMatrix` data.

## Integration and conservation

For each soft frequency $s=y_k$ the two hard frequencies are $v$ and
$u=v+s$. The quadrature splits at grid crossings of both $v$ and $u$.
CSpack's single-frequency integration weights can be used for $dy$.
The inner integration needs products of the two interpolation stencils,
so it uses a joint four-point Gauss–Legendre rule on each subinterval.

Only complete events $s\le v\le y_{\max}-s$ contribute. The normalisation
of $P_s(v)$ covers the full thermal tail, even for a truncated grid. Extend
both boundaries to check truncation error. The Wien fit extrapolates for
$100<s\le150$. The cutoff at larger $s$ applies only to the soft photon.

For each event the same interpolation weights evaluate and deposit the
hard photons. Their zeroth and first moments give the following identities
on the thermal grid. On a reference grid replace $y_i$ by $x_i$ and use
the corresponding $dx$ weights.

$$
w_i M_{ij}=w_j M_{ji},\qquad
\sum_i w_i F_i^{\rm hard}/y_i=0,\qquad
\sum_i w_i F_i + Q_e=0.
$$

The net photon-number change is $\sum_i w_i F_i^{\rm soft}/y_i$ in these
units. It is generally nonzero.

## Reproduce the checks

From the DCpack root run `make check-mixing` for both the fits and the
operator. To build just the operator example, run

```sh
c++ -std=c++11 -O3 -IInclude Source/DC_mixing_matrix.cpp Examples/check_DC_operator.cpp -o /tmp/dc_matrix
/tmp/dc_matrix
```

Defining `DC_WITH_CSPACK` with the host's CSpack include and link flags
switches the nonuniform-grid example to `Integral_weights_logx`. The
standalone example uses ordinary trapezoidal weights in $y$ for that test.
Both also run the log-grid benchmark, temperature interpolation, the
Gould limit, equilibrium, column identities and the coupled block. The
operator check also exercises temperature changes in both directions,
invalid inputs, reinitialisation and a return to direct quadrature. It
compares the same physical problem on both grids and checks the photon
and electron scaling, conservation and the unscaled coupled matrix.
