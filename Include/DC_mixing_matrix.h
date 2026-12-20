//==================================================================================================
// Double Compton mixing matrix. Section 9 and Appendix C of Double Compton Equilibrium.
//==================================================================================================

#ifndef DC_mixing_matrix_h
#define DC_mixing_matrix_h

#include "DCpack.h"

#include <cstddef>
#include <memory>
#include <vector>

namespace DC_mixing_matrix {

using namespace std;

//==================================================================================================
// Equilibrium coefficients for the softer photon, y = h nu/(k_B T_gamma).
// The fit extends to y=100. Extrapolate the Wien series to 150 and switch off production above it.
// The hard photon can still reach the end of the grid.
//==================================================================================================
constexpr double y_cutoff = 150.0;

struct Coefficients
{
    double H_DC;             // Emissivity, with H_DC(0,0) = 1
    double a_e;              // Mean electron energy loss in units of the softer photon energy
    double ae_over_theta;    // Finite limit at theta_gamma = 0
};

// All four modes retain the thermal H_DC fit and the reference temperature scaling.
enum class Mode
{
    emissivity_only,        // Diagonal production and absorption, with a prescribed Theta_e
    emissivity_Y,           // Same source with a compensating Y distortion
    gould,                  // Cold pair redistribution, a_e = 0
    full                    // Thermal pair redistribution and electron energy exchange
};

using Matrix = vector<vector<double> >;

struct Response
{
    vector<double> photons, soft, hard;   // x^3 dn/dtau divided by kappa_DC_z
    double matter;                        // (C_V/U_z) dT_e/dtau per kappa_DC_z, zero outside full mode
};

//==================================================================================================
// x = h nu/(k_B T_z), y = h nu/(k_B T_gamma). By default T_z = T_gamma and x = y.
// M, M_soft, B, E and E_soft include (T_gamma/T_z)^5. The prefactor kappa_DC_z stays outside.
//==================================================================================================
struct MixingMatrix
{
    Mode mode = Mode::full;
    double theta_gamma = 0.0;             // k_B T_gamma/(m_e c^2)
    double Tg_Tz = 1.0;                   // T_gamma/T_z = 1 + Theta_gamma
    int order = 1;                        // Lagrange interpolation order in y
    vector<double> x, y, w;               // Reference grid, thermal grid and weights for dx
    vector<Coefficients> rates;           // Thermal H_DC and active a_e terms (zero outside full mode)
    Matrix M, M_soft;                     // Full photon operator and production alone
    vector<double> B, E, E_soft;          // B_i = -M_ii and the two temperature columns
    vector<double> Y_energy;              // Y shape per unit energy, only for emissivity_Y

    // Emissivity in units of kappa_DC_z.
    double H_DC_Tz(size_t i) const;

    // For spectra stored relative to T_z, subtract the blackbody shift and divide by G_i.
    vector<double> Delta_n_over_G_from_Tz(const vector<double> &Delta_n_z) const;

    // Delta_n_over_G[i] = Delta n_i/G_i, with G_i = G(y_i) and Theta_e = (T_e-T_gamma)/T_gamma.
    // A common temperature shift gives Delta n_i/G_i = Theta_e at every frequency.
    Response apply(const vector<double> &Delta_n_over_G, double Theta_e) const;

    // Eq. (9.7) for (Delta n_i, Delta T_e), using the prefactor and energy scale at T_z.
    Matrix coupled_matrix(double kappa_DC_z, double T_z, double U_z_over_CV) const;
};

//==================================================================================================
// Double Compton mixing matrix on a fixed, possibly nonuniform grid.
// Initialise once, then call update_temperature or request Get_Mdc at the new temperature.
//==================================================================================================
struct FrequencyGrid;

class Mdc_representation
{
private:
    shared_ptr<const FrequencyGrid> grid;
    MixingMatrix current;

    vector<double> theta_grid;
    MixingMatrix lower, upper;            // Only the two bracketing temperatures are kept

    MixingMatrix at_temperature(double theta_gamma);
    void rebuild(double theta_gamma, double Tg_Tz, Mode mode);

public:
    Mdc_representation() = default;
    explicit Mdc_representation(Mode mode);
    Mdc_representation(const vector<double> &yarr, double theta_gamma, int order=1);
    Mdc_representation(const vector<double> &yarr, const vector<double> &Int_wi,
                       double theta_gamma, int order=1);

    // Select before init or switch the current matrix in place. The selection persists
    // through init, temperature changes and reference grid updates.
    void set_mode(Mode mode);
    Mode mode() const { return current.mode; }

    // Supply positive weights for dy or use the trapezoidal rule in ln y.
    // Each init clears any previously selected temperature grid.
    void init(const vector<double> &yarr, double theta_gamma, int order=1);
    void init(const vector<double> &yarr, const vector<double> &Int_wi,
              double theta_gamma, int order=1);

    // Fixed reference grid x and weights for dx. theta_z = k_B T_z/(m_e c^2).
    // Changing Tg_Tz recomputes y = x/Tg_Tz and replaces the cached temperature matrices.
    void init_Tz(const vector<double> &xarr, double theta_z, double Tg_Tz, int order=1);
    void init_Tz(const vector<double> &xarr, const vector<double> &Int_wi,
                 double theta_z, double Tg_Tz, int order=1);
    void update_Tz(double theta_z, double Tg_Tz);

    // update_temperature, Get_Mdc and the interpolation grid always use theta_gamma
    // at the current fixed Tg_Tz.
    void update_temperature(double theta_gamma);

    // Optional interpolation for the pair modes. The two emissivity modes always evaluate
    // their source directly. An empty temperature grid restores direct integration.
    void set_temperature_grid(const vector<double> &temperatures);

    // References refer to the current state. Copy the result to retain an earlier temperature.
    const MixingMatrix &data() const;
    const Matrix &Get_Mdc(double theta_gamma);
    void Get_Mdc(double theta_gamma, Matrix &Mdc);

    Response apply(const vector<double> &Delta_n_over_G, double Theta_e) const;
    Matrix coupled_matrix(double kappa_DC_z, double T_z, double U_z_over_CV) const;
};

//==================================================================================================
// Standalone coefficient and single-temperature routines
//==================================================================================================
Coefficients coefficients(double y, double theta_gamma);
double H_DC(double y, double theta_gamma);
double H_DC_Tz(double x, double theta_z, double Tg_Tz);  // (T_gamma/T_z)^5 H_DC(y, theta_gamma)
double a_e(double y, double theta_gamma);
double ae_over_theta(double y, double theta_gamma);
void setup_coefficients(const vector<double> &yarr, double theta_gamma, vector<Coefficients> &rates);

void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           const vector<double> &Int_wi, MixingMatrix &result, int order=1,
                           Mode mode=Mode::full);
void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           MixingMatrix &result, int order=1,
                           Mode mode=Mode::full);

MixingMatrix interpolate(const MixingMatrix &lower, const MixingMatrix &upper, double theta_gamma);

} // namespace DC_mixing_matrix

#endif
