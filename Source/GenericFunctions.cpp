// Functions to calculate the exact differential Double Compton cross section
// Andrea Ravenni

#include <iostream>
#include <getopt.h>
#include <vector>
#include <cmath>
#include <sstream>
#include <time.h>
#include <fstream>
#include <string>
#include <iomanip>
#include <tuple>
#include <stdio.h>

#include <dirent.h>
#include <sys/stat.h>

#include <boost/math/special_functions/bessel.hpp>
using boost::math::cyl_bessel_k;
//#include <boost/math/tools/roots.hpp>

#include "GenericFunctions.h"

#define ITMAX 100
#define ZEPS 1.0e-10

//========================================================================================
// ELEMENTARY MATHEMATICAL FUNCTIONS
//========================================================================================

double Power(double base, double exp)
{
    return pow(base, exp);    
}

//----------------------------------------------------------------------------------------
long double Power(long double base, long double exp)
{
    return pow(base, exp);    
}

//----------------------------------------------------------------------------------------
double Power(double base, int exp)
{
    if(exp==0) return 1.;
    else if(exp==1) return base;
    else if(exp==2) return base*base;
    else if(exp==3) return base*base*base;
    else if(exp==4) return base*base*base*base;
    else return pow(base, exp);    
}

//----------------------------------------------------------------------------------------
long double Power(long double base, int exp)
{
    if(exp==0) return 1.;
    else if(exp==1) return base;
    else if(exp==2) return base*base;
    else if(exp==3) return base*base*base;
    else if(exp==4) return base*base*base*base;
    else return pow(base, exp);    
}


//========================================================================================
// SOLVERS
//========================================================================================

void zbrak(double (*fx)(double, void *), void *userdata,
           double x1, double x2, int n, double xb1[], double xb2[], int *nb)
//Given a function fx defined on the interval from x1-x2 
//subdivide the interval into n equally spaced segments,
//and search for zero crossings of the function.
//nb is input as the maximum number of roots sought, 
//and is reset to the number of bracketing pairs xb1[1..nb], xb2[1..nb] that  are  found.
{
    int nbb, i;
    double x, fp, fc, dx;
    
    nbb=0;
    dx=(x2-x1)/n;//Determine  the spacing appropriate  to the mesh.
    fp=(*fx)(x=x1, userdata);
    
    for (i=1;i<=n;i++)
    {
//Loop  over  all  intervals
        fc=(*fx)(x += dx, userdata);
        if (fc*fp <= 0.0) 
        {
//If  a  sign  change  occurs  then  record  values  for  the bounds.
            xb1[++nbb]=x-dx;
            xb2[nbb]=x;
            if(*nb == nbb) return;
        }
        fp=fc;
    }
    *nb = nbb;
}

//----------------------------------------------------------------------------------------
void zbrak_failsafe(double (*fx)(double, void *), void *userdata,
           double x1, double x2, int n, double xb1[], double xb2[],
           int *num_roots, int *num_minima,
           double minima_braks[])
//Given a function fx defined on the interval from x1-x2 
//subdivide the interval into n equally spaced segments,
//and search for zero crossings of the function.
//nb is input as the maximum number of roots sought, 
//and is reset to the number of bracketing pairs xb1[1..nb], xb2[1..nb] that  are  found.
//minima_braks returns the minima braketing triplets 
//[x0l,x0m,x0r, x1l,x1m,x1r,..., xnbl,xnbm,xnbr]
{
    int nbb, i;
    double x, fpp, fp, fc, dx;
    
    nbb=0;
    int num_min = 0;
    dx=(x2-x1)/n;//Determine  the spacing appropriate  to the mesh.
    fp=(*fx)(x=x1, userdata);
    fpp=fp;
    
    for (i=1;i<=n;i++)
    {
//Loop  over  all  intervals
        fc=(*fx)(x += dx, userdata);
        
        if (fc*fp <= 0.0) 
        {
//If  a  sign  change  occurs  then  record  values  for  the bounds.
            xb1[++nbb]=x-dx;
            xb2[nbb]=x;
        
            if(*num_roots == nbb) return;
        }
        
//If a triplet brakets a minimum it is saved
        if(fp<fpp && fp<fc)
        {
            int index=3*num_min;
            
            minima_braks[index]  =x-2.*dx;
            minima_braks[index+1]=x-dx;
            minima_braks[index+2]=x;
            
            num_min++;
        }

        shift_values(fpp,fp,fc);
    }
    *num_roots = nbb;
    *num_minima = num_min;
}

//----------------------------------------------------------------------------------------
bool recursive_bracket(double (*fx)(double), double a, double b,
                       int num_roots,
                       std::vector< std::pair<double, double> > brackets
)
{
    double fa=fx(a), fb=fx(b);
    if(fa*fb < 0. && num_roots == 1)
    {
        brackets.push_back(std::make_pair(a, b));
        return 0;
    }
    int iterations = 13;
    std::vector <double> list;
    list.push_back(a);
    list.push_back(b);
    
    for(int i= 0; i<13; i++)
    {
        int found_roots=0;
        std::vector< std::pair<double, double> > brackets_temp;
        
        fa=fx(list[0]);
        
        for(int j=1; j<list.size(); j++)
        {
            fb=fx(list[j]);
            double c = (list[j]-list[j-1])/2.;
            double fc=fx(c);
            
            if(fa*fb < 0.)
            {
                brackets.push_back(std::make_pair(a, b));
                num_roots++;
            }
            fa=fb;
        }
        
    }
    
    return true;
    
    success:
    return false;
}

//----------------------------------------------------------------------------------------
bool NewtonRaphson(std::pair<double, double> (*fdfx)(double, void *), void *userdata,
                   double a, double b, double &root, double eps, int maxiter)
{
    std::pair<double, double> fdfa, fdfb;
    fdfa = fdfx(a, userdata);
    fdfb = fdfx(b, userdata);
    
    if(std::get<0>(fdfa)*std::get<0>(fdfb) > 0.) return true;
    if(std::get<0>(fdfa)==0.)
    {
        root = a;
        return false;
    }
    if(std::get<0>(fdfb)==0.)
    {
        root = b;
        return false;
    }
    
//orient the domain so that fa < 0 < fb
    if(std::get<0>(fdfa)>0.)
    {
        double swap = a;
        a=b;
        b=swap;
    }
//Initialize guess for root, and last two stepsizes
    root = (a+b)/2.;
    double dxold = fabs(a-b);
    double dx = dxold;
    
    fdfa = fdfx(root, userdata);
    
    for(int i=0; i<maxiter; i++)
    {
        if((((root-b)*std::get<1>(fdfa)-std::get<0>(fdfa))* //out of range
            ((root-a)*std::get<1>(fdfa)-std::get<0>(fdfa)) > 0.)
           ||
           (fabs(2.*std::get<0>(fdfa)) > fabs(dxold*std::get<1>(fdfa)))//or step too small
          )
        {
            dxold=dx;
            dx=(b-a)/2.;
            root=a+dx;
        }
        else
        {
            dxold=dx;
            dx=std::get<0>(fdfa)/std::get<1>(fdfa);
            root -= dx;
        }
        
        if(fabs(dx) < eps*root) return false;
        
        fdfa = fdfx(root, userdata);
        
        if(std::get<0>(fdfa) > 0. )//move positive braket
        {
            b = root;
        }
        else//move negative braket
        {
            a = root;
        }
    }
    
    std::cout <<  a << " " << b << " " << b-a << " " << eps << std::endl;
    
    return true;
}

//----------------------------------------------------------------------------------------
bool dBrent(double ax, double bx, double cx,
            std::pair<double, double> (*fdfx)(double, void *), void* userdata,
            double tol, double &xmin, double &fxmin)
//Given a function f and its derivative function df,
//and given a bracketing triplet of abscissas ax, bx, cx 
//(such that bx is between ax and cx,and f(bx) is less than both f(ax) and f(cx)),
//this routine isolates the minimum to a fractional precision of about tol 
//using a modification of Brent’s method that uses derivatives.
//The abscissa of the minimum is returned as fxmin,
//and the minimum function value is returned as xmin.
{
    double e=0., olde;
//a and b must be in ascending order,but input abscissas need not be.
    double a= (ax<cx) ? ax : cx;
    double b= (ax<cx) ? cx : ax;
    double d;
    
    double x, w, v;
    double fx, fw, fv;
    double dfx, dfw, dfv;
    
    x= w= v= bx;
    
    std::pair<double, double> temp = fdfx(x, userdata);
    fw= fv= fx= std::get<0>(temp);
    dfw= dfv= dfx= std::get<1>(temp);
    
    for(int iter=1; iter<=ITMAX; iter++)
    {
        double xmid= (a+b)/2.;
        double tol1= tol*std::fabs(x) + ZEPS;
        double tol2= 2.*tol1;
        
//Test  for done  here
        if(fabs(x-xmid) <= (tol2-(b-a)/2.))
        {
            xmin= x;
            fxmin= fx;
            return false;
        }
        
//Construct  a trial parabolic fit.
        if(std::fabs(e) > tol1)
        {
//Initialize these d’s to an out-of-bracket value.
            double d1= 2.*(b-a);
            double d2= d1;
            
//Secant method with one point.
            if (dfw != dfx) d1=(w-x)*dfx/(dfx-dfw);
//And the other.
            if (dfv != dfx) d2=(v-x)*dfx/(dfx-dfv);
//Which of these two estimates of df shall we take?
//We will insist that they be within the bracket, and on the side pointed to
//by the derivative at x:
            double u1=x+d1;
            double u2=x+d2;
            bool ok1 = (a-u1)*(u1-b) > 0.0 && dfx*d1 <= 0.0;
            bool ok2 = (a-u2)*(u2-b) > 0.0 && dfx*d2 <= 0.0;
//Movement on the step before last.
            olde=e;
            e=d;
            
//Take only an acceptable d,and if both are acceptable, then take the smallest one.
            if (ok1 || ok2)
            {
                if (ok1 && ok2) d= (std::fabs(d1) < std::fabs(d2)) ? d1 : d2;

                else if (ok1) d=d1;
                else d=d2;
                
//The followig condition determine the acceptability of the parabolic fit
                if (fabs(d) <= fabs(0.5*olde))
                {
                    double u=x+d;
                    if (u-a < tol2 || b-u < tol2) d= fabsA_times_signB(tol1,xmid-x);
                } 
                else //Bisect
                {
//Decide which segment by the sign of the derivative.
                    d=0.5*(e=(dfx >= 0.0 ? a-x : b-x));
                }
            }
            else
            {
                d=0.5*(e=(dfx >= 0.0 ? a-x : b-x));
            }
        } 
        else
        {
            d=0.5*(e=(dfx >= 0.0 ? a-x : b-x));
        }
        
        double u, fu, dfu;
        
        if (fabs(d) >= tol1) 
        {
            u=x+d;
            
            std::pair<double, double> temp = fdfx(u, userdata);
            fu= std::get<0>(temp);
            dfu= std::get<1>(temp);
        }
        else 
        {
            u=x+fabsA_times_signB(tol1,d);
            
            std::pair<double, double> temp = fdfx(u, userdata);
            fu= std::get<0>(temp);
            dfu= std::get<1>(temp);
// If the minimum step in the downhill direction takes us uphill, then we are done.
            if (fu > fx) 
            {
                xmin= x;
                fxmin= fx;
                return false;
            }
        }
        
//housekeeping
        if (fu <= fx)
        {
            if (u >= x) a=x; 
            else b=x;
            
            replace_3_variables(v,fv,dfv, w,fw,dfw);
            replace_3_variables(w,fw,dfw, x,fx,dfx);
            replace_3_variables(x,fx,dfx, u,fu,dfu);
        }
        else
        {
            if (u < x) a=u;
            else b=u;
            
            if (fu <= fw || w == x) 
            {
                replace_3_variables(v,fv,dfv, w,fw,dfw);
                replace_3_variables(w,fw,dfw, u,fu,dfu);
            } 
            else if (fu < fv || v == x || v == w) 
            {
                replace_3_variables(v,fv,dfv, u,fu,dfu);
            }
        }
    }
    
    std::cerr << "Too many iterations in routine dbrent\n";
    return true;    
}


//========================================================================================
// VARIABLES MANIPULATION
//========================================================================================

void shift_values(double &x0, double &x1, double &x2, double x3)
{
    x0 = x1;
    x1 = x2;
    x2 = x3;
    return;
}

//----------------------------------------------------------------------------------------
void shift_values(double &x0, double &x1, double x2)
{
    x0 = x1;
    x1 = x2;
    return;
}

//----------------------------------------------------------------------------------------
void replace_3_variables(double &x0_old, double &x1_old, double &x2_old, 
                         double x0, double x1, double x2)
{
    x0_old = x0;
    x1_old = x1;
    x2_old = x2;
    return;
}

//----------------------------------------------------------------------------------------
double fabsA_times_signB(double A, double B)
{
    return B >= 0.? std::fabs(A) : -std::fabs(A);
}

//========================================================================================
// PARTICLE DISTRIBUTION FUNCTIONS
//========================================================================================
double Planckian(double x_gamma)
{
    return 1./(exp(x_gamma)-1.);
}

double Planckian(double x_gamma, double mu)
{
    return 1./(exp(x_gamma + mu)-1.);
}

//----------------------------------------------------------------------------------------
double I4_Planckian(double theta_g)//dx x^2 n(x/theta_g)
{
    return 24.8863 * pow(theta_g,5);
}


//----------------------------------------------------------------------------------------
// double MaxwellJuttner(double p_e, double theta_e)
// {
//     double norm = 0;
//     
//     if(theta_e < 1.e-3)
//         norm = theta_e*sqrt(theta_e)*
//                         15.74960995*(1. + 1.875 * theta_e);
//                         
//     else if(theta_e < 1.e-2)
//         norm = theta_e*sqrt(theta_e)* 15.74960995 *(1. + (1.875 
//                                                         + 0.8203125 * theta_e) * theta_e);
// 
//     else if(theta_e < 1.e-1)
//         norm = theta_e*sqrt(theta_e)* 15.74960995* (1. + theta_e *(1.875 
//             + theta_e * (0.8203125 + theta_e * (-0.3076171875 + theta_e * (0.3172302246 
//                                                             - 0.515499115 * theta_e)))));
//                         
//     else norm = 4.*M_PI*theta_e*cyl_bessel_k(2, 1./theta_e)*exp(1./theta_e);
//     
//     return exp(1./theta_e - sqrt(1.+p_e*p_e)/theta_e)/norm;
// }

//----------------------------------------------------------------------------------------
double MaxwellJuttnerExact(double p_e, double t)
{
    double norm = 4.*M_PI*t*cyl_bessel_k(2, 1./t)*exp(1./t);
    return exp(1./t - sqrt(1.+p_e*p_e)/t)/norm;
}

double MaxwellJuttner(double p_e, double t)
{    
    if(t>.3) return MaxwellJuttnerExact(p_e, t);
    double x = p_e*p_e/(2.*t);
    
    double N = exp(-x)/pow(2.*M_PI*t, 1.5);
    
    double Q = 
          1 
        + t*(-1.875 + Power(x,2)/2. 
             + t*(2.6953125 - (15*Power(x,2))/16. - Power(x,3)/2. + Power(x,4)/8. 
                  + t*(-3.2080078125 + (345*Power(x,2))/256. + (15*Power(x,3))/16.
                       +(25*Power(x,4))/64. - Power(x,5)/4. + Power(x,6)/48.
                       + t*(  2.910003662109375 - (3285*Power(x,2))/2048. 
                            - (345*Power(x,3))/256. - (855*Power(x,4))/1024. 
                            - (13*Power(x,5))/32. + (51*Power(x,6))/128. 
                            - Power(x,7)/16. + Power(x,8)/384.
                           )
                      )
                 )
            );
                
    return N*Q*Power(2.*M_PI,3);
}

//----------------------------------------------------------------------------------------
double DiracDeltaNormalization(double generic_moment)
{
    return 2.*M_PI*M_PI/generic_moment/generic_moment;
}


//========================================================================================
// INTERPOLATION
//========================================================================================

//----------------------------------------------------------------------------------------
// SPLINE INTERPOLATION ROUTINE
// Credits to helium.
// http://stackoverflow.com/questions/1204553/are-there-any-good-libraries-for-solving-cubic-splines-in-c
//----------------------------------------------------------------------------------------
std::vector<SplineSet> spline(std::vector<double> &x, std::vector<double> &y)
{
    int n = y.size()-1;
    std::vector<double> a;
    a.insert(a.begin(), y.begin(), y.end());
    std::vector<double> b(n);
    std::vector<double> d(n);
    std::vector<double> h;

    for(int i = 0; i < n; ++i)
        h.push_back(x[i+1]-x[i]);

    std::vector<double> alpha;
    for(int i = 0; i < n; ++i)
        alpha.push_back( 3*(a[i+1]-a[i])/h[i] - 3*(a[i]-a[i-1])/h[i-1]  );

    std::vector<double> c(n+1);
    std::vector<double> l(n+1);
    std::vector<double> mu(n+1);
    std::vector<double> z(n+1);
    l[0] = 1;
    mu[0] = 0;
    z[0] = 0;

    for(int i = 1; i < n; ++i)
    {
        l[i] = 2 *(x[i+1]-x[i-1])-h[i-1]*mu[i-1];
        mu[i] = h[i]/l[i];
        z[i] = (alpha[i]-h[i-1]*z[i-1])/l[i];
    }

    l[n] = 1;
    z[n] = 0;
    c[n] = 0;

    for(int j = n-1; j >= 0; --j)
    {
        c[j] = z [j] - mu[j] * c[j+1];
        b[j] = (a[j+1]-a[j])/h[j]-h[j]*(c[j+1]+2*c[j])/3;
        d[j] = (c[j+1]-c[j])/3/h[j];
    }

    std::vector<SplineSet> output_set(n);
    for(int i = 0; i < n; ++i)
    {
        output_set[i].a = a[i];
        output_set[i].b = b[i];
        output_set[i].c = c[i];
        output_set[i].d = d[i];
        output_set[i].x = x[i];
    }
    return output_set;
}

//----------------------------------------------------------------------------------------
// Spline evaluation routine
//----------------------------------------------------------------------------------------
bool splineval(std::vector <SplineSet> coeff, double x, double &y){
    if(x> coeff[coeff.size()-1].x){
        std::stringstream mess;
        
        mess << "ERROR: Spline interpolation failed. Requested value is bigger than upper boundary.\n";
        mess << " --->  Requested value= " << x << ", upper boundary= " << coeff[coeff.size()-1].x << std::endl;
        std::cerr << mess.str();
        return true;
    }
    int i = coeff.size()-1;
    while(x<coeff[i].x && i>=0) i--;
    if(i<0){
        std::stringstream mess;
        
        mess << "ERROR: Spline interpolation failed. Requested value is smaller than lower boundary.\n";
        mess << " --->  Requested value= " << x << ", lower boundary= " << coeff[0].x << std::endl;
        std::cerr << mess.str();
        return true;
    }
    if(x==coeff[i].x){return coeff[i].a;}
    else{
        double dd = x-coeff[i].x;
        y = coeff[i].a + coeff[i].b *dd + coeff[i].c *dd*dd + coeff[i].d *dd*dd*dd;
    }
    return false;
}


//========================================================================================
// OUTPUT FORMATTING
//========================================================================================
void printerror(std::string errmsg, std::ostream &out)
{
    std::stringstream text;
    
    text << "ERROR: " << errmsg << std::endl << std::endl;
    
    out << text.str();
}

//---------------------------------------------------------------------------------------
void printfineline()
{
    std::cout << "----------------------------------------------------------------------\n";
}

//---------------------------------------------------------------------------------------
void printthickline()
{
    std::cout << "\n======================================================================\n";
}


//========================================================================================
// STRING FORMATTING
//========================================================================================
std::string itoa_with_padding(int i, int lenght, char pad)
{
    std::stringstream ss;
    ss << std::setw(lenght) << std::setfill(pad) << i;
    return ss.str();
}


//========================================================================================
// FILE HANDLING
//========================================================================================

//Based on original code by J. Chluba
bool check_if_dir_exists(std::string test_dir)
{
    DIR* dir = opendir(test_dir.c_str());
    if (dir)
    {
        closedir(dir);
        return true; //Directory exists.
    }
    else return false; //Directory does not exist.
}

//----------------------------------------------------------------------------------------
//Based on original code by J. Chluba
void create_dir_if_doesnt_exist(std::string dir, bool vrb)
{
    if(check_if_dir_exists(dir)) return;
    else
    {
        if(vrb) std::cout << "Creating directory " << dir << std::endl;
        mkdir(dir.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH);
    }
    
    return;
}

//----------------------------------------------------------------------------------------
//Based on original code by J. Chluba
void change_to_executable(std::string fname)
{
    std::cout << "Changing " << fname << " to executable." << std::endl;
    chmod(fname.c_str(), S_IRWXU|S_IRGRP|S_IXGRP|S_IROTH);
    return;
}

//----------------------------------------------------------------------------------------
std::string remove_extension(const std::string& filename) {
    size_t lastdot = filename.find_last_of(".txt")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    lastdot = filename.find_last_of(".dat")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    lastdot = filename.find_last_of(".ini")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    return filename;
//If the extension of your file was anything else you automatically lost the right
//to complain about the bad formatting that was generated.
}

//----------------------------------------------------------------------------------------
bool is_empty(std::ifstream& pFile)
{
    return pFile.peek() == std::ifstream::traits_type::eof();
}

//----------------------------------------------------------------------------------------
bool delete_file(std::string fname)
{
    if(remove(fname.c_str()) != 0)
    {
        std::stringstream em;
        em << "Error deleting file \"" << fname << "\"";
        printerror(em.str());
        return true;
    }
    
    return false;
}


