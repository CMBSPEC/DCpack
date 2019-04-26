#include <iostream>
#include <getopt.h>
#include <vector>
#include <cmath>
#include <sstream>
#include <time.h>
#include <fstream>
#include <string.h>
#include <iomanip>
#include <tuple>
//#include <boost/math/tools/roots.hpp>

#include "GenericFunctions.h"

//----------------------------------------------------------------------------------------
double Power(double base, double exp)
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
        
        if(fabs(dx) < eps) return false;
        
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
    
    return true;
}




