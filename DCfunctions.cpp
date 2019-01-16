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
bool DCintegrand::set_constellation(const double xx[])
{
    cst.phie = xx[0] * 2. * M_PI;
    cst.phi1 = xx[1] * 2. * M_PI;
//------------------------------------------
    
//I never touch mu_e0 boundaries. However this might very much change in the future.
    mu_e0_min = -1.;
    mu_e0_max =  1.;
    
    cst.mu_e0 = (mu_e0_max - mu_e0_min) * xx[2] + mu_e0_min;
//------------------------------------------

//In case we are considering the forward region, mu_01 \in [-1, 1]
    if(dcp.intdom == "frw")
    {
        mu_01_min = -1.;
        mu_01_max =  1.;
    }
//For the backscattering region we use a rough estimate of mu_01_min
    else if(dcp.intdom == "bkw")
    {
//We obtained this estimate minimizing the denominator w.r.t. mu_01 BEFORE doing the alignement.
//It is not the exact value on the boundery but rather a conservarive guess.
        mu_01_min =   (1. - dcp.beta) * dcp.eps / dcp.Om0 + 1. - 2. * dcp.w2;
        mu_01_min = std::max(-1., mu_01_min);
        mu_01_max = 1.;
    }
    else
    {
        printerror("dpc.intdom is neither frw nor bkw");
        return true;
    }
    
    cst.mu_01 = (mu_01_max + mu_01_min) * xx[3] + mu_01_min;
//------------------------------------------

//In case we are considering the forward region, mu_02 is constrained by the energy condition
    if(dcp.intdom == "frw")
    {
        double gamma = 1./sqrt(1 - dcp.beta*dcp.beta);
        
        double a = gamma*(
                       1.
                     - dcp.w2
                     - dcp.wmin
                     - dcp.beta * cst.mu_e0
                     + dcp.wmin * dcp.beta * (
                         cst.mu_01 * cst.mu_e0 
                       + sqrt(1 - cst.mu_01*cst.mu_01) * sqrt(1 - cst.mu_e0*cst.mu_e0) * cos(cst.phi1 - cst.phie)
                       )
                   )
                   + dcp.Om0 * (
                     - dcp.w2 + dcp.wmin * (
                         dcp.w2 + cst.mu_01 - 1.
                     )
                   );

        double b = dcp.w2 * (
                     gamma * dcp.beta * cst.mu_e0 
                   + dcp.Om0 * (1. - dcp.wmin * cst.mu_01)
                   );
                   
        double c = dcp.w2 * (  dcp.wmin * sqrt(1 - cst.mu_01*cst.mu_01) * dcp.Om0 * cos(cst.phi1) 
                             - dcp.beta * sqrt(1 - cst.mu_e0*cst.mu_e0) * cos(cst.phie) * gamma
                            );
        
        if(c==0. && b>0)
        {
            mu_02_min = -a/b;
        }
        else if(c==0. && b<0)
        {
            mu_02_max = -a/b;        
        }
        else if(c>0)
        {
        
        }
        else if(c<0)
        {
        
        }
        else
        {
            printerror("the code ended up in a condition that I didn't anticipate");
            return true;
        
        }
    }
//For the backscattering region mu_02 is constrained by the denominator
    else if(dcp.intdom == "bkw")
    {
        double gamma = 1./sqrt(1 - dcp.beta*dcp.beta);
        
        double a = gamma * (
                     1. - dcp.beta * (
                         cst.mu_01 * cst.mu_e0 
                       + sqrt(1. - cst.mu_01*cst.mu_01) * sqrt(1. - cst.mu_e0*cst.mu_e0) *cos(cst.phi1 - cst.phie)
                     )
                   )
                   + dcp.Om0 * (1. -dcp.w2 -cst.mu_01);

        double b = dcp.w2 * cst.mu_01 * dcp.Om0;
                   
        double c = -dcp.w2 * sqrt(1 - cst.mu_01*cst.mu_01) * dcp.Om0 * cos(cst.phi1 - cst.phi2);

    }
    else
    {
        printerror("dpc.intdom is neither frw nor bkw");
        return true;
    }

    mu_02_min = std::max(-1., mu_02_min);
    mu_02_max = std::min( 1., mu_02_max);

    cst.mu_02 = (mu_02_max + mu_02_min) * xx[4] + mu_02_min;

    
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
    double mu_e1 =   cst.mu_e0 * cst.mu_01
                   + cos(cst.phie - cst.phi1) * sqrt(1.-cst.mu_e0*cst.mu_e0)
                                      * sqrt(1.-cst.mu_01*cst.mu_01);
                               
    double mu_e2 =   cst.mu_e0 * cst.mu_02
                   + cos(cst.phie) * sqrt(1.-cst.mu_e0*cst.mu_e0)
                               * sqrt(1.-cst.mu_02*cst.mu_02);
                               
    double mu_12 =   cst.mu_01 * cst.mu_02
                   + cos(cst.phi1) * sqrt(1.-cst.mu_01*cst.mu_01)
                               * sqrt(1.-cst.mu_02*cst.mu_02);
                               
    alpha_e0 = 1.- dcp.beta * cst.mu_e0;
    alpha_e1 = 1.- dcp.beta * mu_e1;
    alpha_e2 = 1.- dcp.beta * mu_e2;
    alpha_01 = 1.- cst.mu_01;
    alpha_02 = 1.- cst.mu_02;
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

bool DCintegrator(DCparams dcpar, double *H_w2)
{
//initialize H_w2 to 0
    *H_w2 = 0.;

//declare CUBA variables    
    int comp, nregions, neval, fail;
    double *integral, *error, *prob;

//Integrate the forward region
    dcpar.intdom = "frw";

//Call CUBA bla bla bla
//    Cuhre(NDIM, NCOMP, Integrand, &dcpar, NVEC,
//          EPSREL, EPSABS, VERBOSE | LAST,
//          MINEVAL, MAXEVAL, KEY,
//          STATEFILE, SPIN,
//          &nregions, &neval, &fail, integral, error, prob);

    //mock calculations performed inside cuba
        DCintegrand dcint(&dcpar);
        if(dcint.set_integrand())
        {
            std::cerr << "ERROR occurred in dcint.set_integrand\n";
            return true;
        }
        std::cout << dcint.get_integrand() << std::endl;
    //end of mock calculations

//[TODO] Check integration results
    printf("CUHRE RESULT:\tnregions %d\tneval %d\tfail %d\n",
           nregions, neval, fail);
    printf("CUHRE RESULT:\t%.8f +- %.8f\tp = %.3f\n",
           (double)*integral, (double)*error, (double)*prob);

//let's assume for now that I did check if the integration was successful
    *H_w2 += *integral;


//Possibly integrate the backward region
    double checkcorner = 1. - dcpar.beta 
                         - 2. * dcpar.w2 * dcpar.Om0 * sqrt(1. - dcpar.beta * dcpar.beta);
                         
//if the backward region exists, the (mu_e0 = 1, mu_01 = 1, mu_02 = -1) corner is definitely inside.
//therefore I check if the defining condition is met there.
    if(checkcorner < 0.)
    {
        dcpar.intdom = "bkw";
        
//Call CUBA bla bla bla
//        Cuhre(NDIM, NCOMP, Integrand, &dcpar, NVEC,
//              EPSREL, EPSABS, VERBOSE | LAST,
//              MINEVAL, MAXEVAL, KEY,
//              STATEFILE, SPIN,
//              &nregions, &neval, &fail, integral, error, prob);

        //mock calculations performed inside cuba
            DCintegrand dcint(&dcpar);
            if(dcint.set_integrand())
            {
                std::cerr << "ERROR occurred in dcint.set_integrand\n";
                return true;
            }
            std::cout << dcint.get_integrand() << std::endl;
        //end of mock calculations
        
//[TODO] Check integration results
        printf("CUHRE RESULT:\tnregions %d\tneval %d\tfail %d\n",
               nregions, neval, fail);
        printf("CUHRE RESULT:\t%.8f +- %.8f\tp = %.3f\n",
               (double)*integral, (double)*error, (double)*prob);
    
//let's assume for now that I did check if the integration was successful
        *H_w2 += *integral;
    }

    return false;
}


























