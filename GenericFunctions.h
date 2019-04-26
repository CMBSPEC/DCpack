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

//========================================================================================
// BRACKETING AND ROOT-FINDING
//========================================================================================
void zbrak(double (*fx)(double, void *), void *userdata,
           double x1, double x2, int n, double xb1[], double xb2[], int *nb);

//----------------------------------------------------------------------------------------
bool recursive_bracket(double (*fx)(double), double a, double b,
                       int num_roots,
                       std::vector< std::pair<double, double> >);

//----------------------------------------------------------------------------------------
bool NewtonRaphson(std::pair<double, double> (*fdfx)(double, void *), void *userdata,
                   double a, double b, double &root, double eps, int maxiter);

//----------------------------------------------------------------------------------------

#endif
