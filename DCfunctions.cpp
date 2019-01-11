#include <iostream>
#include <getopt.h>
#include <vector>
#include <cmath>
#include <sstream>
#include <time.h>
#include <fstream>
#include <string.h>

#include "setupfunctions.h"
#include "DCfunctions.h"

//---------------------------------------------------------------------------------------
void pippo()
{};

//---------------------------------------------------------------------------------------
DCintegrand::DCintegrand(void *userdata)
{
    DCparams* p = reinterpret_cast<DCparams*>(userdata);
    dcp = *p;
    Normalization = 512.*M_PI*M_PI*dcp.Om0/(9.*dcp.w2);
}

//---------------------------------------------------------------------------------------
bool DCintegrand::finddomain()
{

    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_integrand()
{
    set_alphas();
    if(set_w1())
    {
        printerror("set_w1 failed");
        return true;
    }
    set_auxiliaryvariables();
    if(set_X())
    {
        printerror("set_X failed");
        return true;
    }
    if(set_G())
    {
        printerror("set_G failed");
        return true;
    }
    if(set_Omegas())
    {
        printerror("set_Omegas failed");
        return true;
    }
    if(set_Jacobian())
    {
        printerror("set_Jacobian failed");
        return true;
    }
    
//the integral is already multiplied by 2pi to take into account the trivial 
//phi2 integration.
    integrand = 2.*M_PI * Jacobian * X*G*Omegas / Normalization;
    
    return false;
}

//---------------------------------------------------------------------------------------
double DCintegrand::get_integrand()
{
    return integrand;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_X()
{
    X = - 8*c 
        - 2*(a*a + b*b)*x 
        + 2*(a*b - c)*(-8 - a*b + c + (a + b)*(2 + x))
        + (4*x*(
              (A + B)*(1 + x)
            + x*x*(1 - z) 
            + 2*z 
            - (a*A + b*B)*(2 + ((1 - x)*z)/x))
          )/(A*B) 
        - 2*(a*b + c*(1 - x))*rho;
    
    if(X!=X)
    {
        printerror("X is NaN");
        return true;
    }
    else if(X < 0.)
    {
        printerror("X is negative");
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_G()
{
    G = 1./
        (dcp.eps*(
              alpha_e1 * dcp.eps 
            + alpha_01 * dcp.Om0 
            - alpha_12 * dcp.Om0 * dcp.w2
        ));

    if(G!=G)
    {
        printerror("G is NaN");
        return true;
    }
    else if(G < 0.)
    {
        printerror("G is negative");
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_Omegas()
{
    Omegas = w1 * dcp.w2 * dcp.Om0;
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_Jacobian()
{
    double j_phi1 = 2.*M_PI;
    double j_phi2 = 2.*M_PI;
    
//  TODO: implement proper jacobian based on the boundaries
    double j_mu_e0 = 1.;
    double j_mu_01 = 1.;
    double j_mu_02 = 1.;
    
    Jacobian = fabs(j_phi1 * j_phi2 * j_mu_e0 * j_mu_01 * j_mu_02);
    
    if(Jacobian!=Jacobian)
    {
        printerror("Jacobian is NaN");
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_alphas()
{
    double mu_e1 =   mu_e0 * mu_01
                   + cos(phie - phi1) * sqrt(1.-mu_e0*mu_e0)
                                      * sqrt(1.-mu_01*mu_01);
                               
    double mu_e2 =   mu_e0 * mu_02
                   + cos(phie) * sqrt(1.-mu_e0*mu_e0)
                               * sqrt(1.-mu_02*mu_02);
                               
    double mu_12 =   mu_01 * mu_02
                   + cos(phi1) * sqrt(1.-mu_01*mu_01)
                               * sqrt(1.-mu_02*mu_02);
                               
    alpha_e0 = 1.- dcp.beta * mu_e0;
    alpha_e1 = 1.- dcp.beta * mu_e1;
    alpha_e2 = 1.- dcp.beta * mu_e2;
    alpha_01 = 1.- mu_01;
    alpha_02 = 1.- mu_02;
    alpha_12 = 1.- mu_12;
        
    return;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_w1()
{
    w1 = (
                       alpha_e0 * dcp.eps
            - dcp.w2 * alpha_e2 * dcp.eps
            - dcp.w2 * alpha_02 * dcp.Om0
         )/(
                       alpha_e1 * dcp.eps
            +          alpha_01 * dcp.Om0
            - dcp.w2 * alpha_12 * dcp.Om0
         );
     
    if(w1!=w1)
    {
        printerror("w1 is NaN");
        return true;
    }
    else if(w1 < 0.)
    {
        printerror("w1 is negative");
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_auxiliaryvariables()
{
    double kappa1 =     w1 * alpha_e1 * dcp.eps * dcp.Om0;
    double kappa2 = dcp.w2 * alpha_e2 * dcp.eps * dcp.Om0;
    double kappa3 =        - alpha_e0 * dcp.eps * dcp.Om0;
    
    double tau1 =        - w1 * alpha_01 * dcp.Om0*dcp.Om0;
    double tau2 =    - dcp.w2 * alpha_02 * dcp.Om0*dcp.Om0;
    double tau3 = w1 * dcp.w2 * alpha_12 * dcp.Om0*dcp.Om0;
    
    double kappabar1 = - kappa1 + tau1 + tau3;
    double kappabar2 = - kappa2 + tau2 + tau3;
    double kappabar3 = - kappa3 + tau1 + tau2;
    
    rho =   kappa1/kappabar1 + kappa2/kappabar2 + kappa3/kappabar3
          + kappabar1/kappa1 + kappabar2/kappa2 + kappabar3/kappa3;
    
    A = kappa1 * kappa2 * kappa3;
    B = kappabar1 * kappabar2 * kappabar3;
    
    a = 1./kappa1 + 1./kappa2 + 1./kappa3;
    b = 1./kappabar1 + 1./kappabar2 + 1./kappabar3;
    c = 1./kappa1/kappabar1 + 1./kappa2/kappabar2 + 1./kappa3/kappabar3;
    
    x = kappa1 + kappa2 + kappa3;
    z = kappa1*kappabar1 + kappa2*kappabar2 + kappa3*kappabar3;
    
    return;
}




























