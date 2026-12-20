//==================================================================================================
// Double Compton mixing matrix. Section 9 and Appendix C of Double Compton Equilibrium.
//==================================================================================================

#ifndef DC_mixing_matrix_h
#define DC_mixing_matrix_h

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

using Matrix = vector<vector<double> >;

struct Response
{
    vector<double> photons, soft, hard;   // y^3 dn/dtau divided by kappa_DC
    double matter;                        // (C_V/U_gamma) dT_e/dtau divided by kappa_DC
};

//==================================================================================================
// All quantities at one temperature. The overall factor kappa_DC is kept outside the matrix.
//==================================================================================================
struct MixingMatrix
{
    double theta_gamma = 0.0;             // k_B T_gamma/(m_e c^2)
    int order = 1;                        // Lagrange interpolation order in y
    vector<double> y, w;                  // Frequencies and integration weights for dy
    vector<Coefficients> rates;           // H_DC, a_e and a_e/theta_gamma on this grid
    Matrix M, M_soft;                     // Full photon operator and production alone
    vector<double> B, E, E_soft;          // B_i = -M_ii and the two temperature columns

    // d_i = Delta n_i/G_i, delta_e = (T_e-T_gamma)/T_gamma. Returns M d + E delta_e
    // in difference form, with exact zero for a common temperature shift.
    Response apply(const vector<double> &d, double delta_e) const;

    // Eq. (9.7) for the unscaled variables (Delta n_i, Delta T_e).
    Matrix coupled_matrix(double kappa_DC, double T_gamma, double U_gamma_over_CV) const;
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

public:
    Mdc_representation() = default;
    Mdc_representation(const vector<double> &yarr, double theta_gamma, int order=1);
    Mdc_representation(const vector<double> &yarr, const vector<double> &Int_wi,
                       double theta_gamma, int order=1);

    // Supply positive weights for dy or use the trapezoidal rule in ln y.
    // Each init clears any previously selected temperature grid.
    void init(const vector<double> &yarr, double theta_gamma, int order=1);
    void init(const vector<double> &yarr, const vector<double> &Int_wi,
              double theta_gamma, int order=1);

    void update_temperature(double theta_gamma);

    // Optional linear interpolation between selected temperatures. An empty grid restores
    // direct integration. Temperatures outside the grid always use direct integration.
    void set_temperature_grid(const vector<double> &temperatures);

    // References refer to the current state. Copy the result to retain an earlier temperature.
    const MixingMatrix &data() const;
    const Matrix &Get_Mdc(double theta_gamma);
    void Get_Mdc(double theta_gamma, Matrix &Mdc);

    Response apply(const vector<double> &d, double delta_e) const;
    Matrix coupled_matrix(double kappa_DC, double T_gamma, double U_gamma_over_CV) const;
};

//==================================================================================================
// Standalone coefficient and single-temperature routines
//==================================================================================================
Coefficients coefficients(double y, double theta_gamma);
double H_DC(double y, double theta_gamma);
double a_e(double y, double theta_gamma);
double ae_over_theta(double y, double theta_gamma);
void setup_coefficients(const vector<double> &yarr, double theta_gamma, vector<Coefficients> &rates);

void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           const vector<double> &Int_wi, MixingMatrix &result, int order=1);
void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           MixingMatrix &result, int order=1);

MixingMatrix interpolate(const MixingMatrix &lower, const MixingMatrix &upper, double theta_gamma);

} // namespace DC_mixing_matrix

#endif
