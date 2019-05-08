/*****************************************************************************************
 * 
 * 
 * 
 ****************************************************************************************/



//==================================================================================================
// Author Jens Chluba Jan 2010
// Last modification: April 2011
//==================================================================================================

//==================================================================================================
// patterson formulae & integration
// Integral_-1^1 f(x) dx = f(0)+Sum _1^order w[i]*(f(0-x[i])+f(0+x[i]))
//==================================================================================================

#ifndef GENERICFUNC
#define GENERICFUNC

extern int dbg;
extern int vrb;

//========================================================================================
// CLASSES AND STRUCTS
//========================================================================================


//========================================================================================
// MATHEMATICS
//========================================================================================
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

//----------------------------------------------------------------------------------------

#endif
