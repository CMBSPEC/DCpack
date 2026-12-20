// Generic routines and algorithms
// Andrea Ravenni

#ifndef GENERICFUNC
#define GENERICFUNC

#include <iostream>
#include <vector>
#include <string>

extern int dbg;
extern int vrb;

//========================================================================================
// CLASSES AND STRUCTS
//========================================================================================


//========================================================================================
// MATHEMATICS
//========================================================================================
// Dimensionless electron kinetic energy, evaluated without cancellation at small p.
inline double electron_kinetic_energy(double p, double gamma)
{
    return p * (p / (gamma + 1.));
}

double Power(double base, double exp);
double Power(double base, int exp);
long double Power(long double base, int exp);
long double Power(long double base, long double exp);

//========================================================================================
// BRACKETING
//========================================================================================
void zbrak(double (*fx)(double, void *), void *userdata,
           double x1, double x2, int n, double xb1[], double xb2[], int *nb);

void zbrak_failsafe(double (*fx)(double, void *), void *userdata,
                    double x1, double x2, int n, double xb1[], double xb2[],
                    int *num_roots, int *num_minima,
                    double minima_braks[]);

//----------------------------------------------------------------------------------------
bool recursive_bracket(double (*fx)(double), double a, double b,
                       int num_roots,
                       std::vector< std::pair<double, double> >);

//========================================================================================
// MINIMIZATION
//========================================================================================
bool dBrent(double ax, double bx, double cx,
            std::pair<double, double> (*fdfx)(double, void *), void *userdata,
            double tol, double &xmin, double &fxmin);

//========================================================================================
// ROOT-FINDING
//========================================================================================
bool NewtonRaphson(std::pair<double, double> (*fdfx)(double, void *), void *userdata,
                   double a, double b, double &root, double eps, int maxiter);

//========================================================================================
// ANCILLARY ROUTINES
//========================================================================================
void shift_values(double &x0, double &x1, double &x2, double x3);
void shift_values(double &x0, double &x1, double x2);

//----------------------------------------------------------------------------------------
void replace_3_variables(double &x0_old, double &x1_old, double &x2_old, 
                         double x0, double x1, double x2);

//----------------------------------------------------------------------------------------
double fabsA_times_signB(double A, double B);


//========================================================================================
// FILE HANDLING
//========================================================================================
std::string remove_extension(const std::string& filename);
bool is_empty(std::ifstream& pFile);
bool delete_file(std::string fname);

//Based on original code by J. Chluba
bool check_if_dir_exists(std::string test_dir);
void create_dir_if_doesnt_exist(std::string dir, bool vrb);
void change_to_executable(std::string fname);

//========================================================================================
// STRING FORMATTING
//========================================================================================
std::string itoa_with_padding(int i, int lenght, char pad = '0');

//========================================================================================
// OUTPUT FORMATTING
//========================================================================================
void printerror(std::string errmsg, std::ostream &out = std::cerr);
void printfineline();
void printthickline();


//========================================================================================
// PARTICLE DISTRIBUTIONS
//========================================================================================
double Planckian(double x_gamma);
double Planckian(double x_gamma, double mu);
double MaxwellJuttner(double p_e, double theta_e);
double DiracDeltaNormalization(double generic_moment);
double I4_Planckian(double theta_g);


//========================================================================================
// INTERPOLATION
//========================================================================================
struct SplineSet{
    double a;
    double b;
    double c;
    double d;
    double x;
};

std::vector<SplineSet> spline(std::vector<double> &x, std::vector<double> &y);
bool splineval(std::vector <SplineSet> coeff, double x, double &y);

#endif
