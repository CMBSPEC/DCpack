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

    if(dbg>3)
    {
        std::cerr << "Setting boundaries and constellation\n";
    }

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
    
    cst.mu_01 = (mu_01_max - mu_01_min) * xx[3] + mu_01_min;
//------------------------------------------

    mu_02_min = -1.;
    mu_02_max = 1.;

//In case we are considering the forward region, mu_02 is constrained by the energy condition
    if(dcp.intdom == "frw")
    {
    
        if(dbg>3)
        {
            std::cerr << "inside frw condition\n";
        }
        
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
        
//if c==0. then a + b mu > 0 
        if(c==0. && b>0)
        {
            mu_02_min = std::max(-1., -a/b);
        }
        else if(c==0. && b<0)
        {
            mu_02_max = std::min(1., -a/b);        
        }
//else (g(x)= a + b mu) > (f(x) = sqrt(1+mu^2))
        else if(c>0)
        {
        
            if(dbg>3)
            {
                std::cerr << "    inside c>0 condition\n";
            }
//I start imposing that g(x)>0;
            if(b>0) mu_02_min = std::max(-1., -a/b);
            else if(b<0) mu_02_max = std::min( 1., -a/b);
            else
            {
                if(a>=0.)
                {
                    mu_02_min = -1.;
                    mu_02_max = 1.;
                }
                else //no valid points
                {
                    mu_02_min = mu_02_max = 32.;
                    //they are set to a strange number for debugging purposes
                    
                    if(vrb>3)
                    {
                        std::cout << "Boundaries and constellation have been determined\n";
                        std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                                  << "mu_e0_max= " << mu_e0_max << ",\t"
                                  << "mu_e0= "     << cst.mu_e0 << std::endl;
                        std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                                  << "mu_01_max= " << mu_01_max << ",\t"
                                  << "mu_01= "     << cst.mu_01 << std::endl;
                        std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                                  << "mu_02_max= " << mu_02_max << ",\t"
                                  << "mu_02= "     << cst.mu_02 << std::endl;
                    }
                    
                    
                    return false;
                }
            }
//if Discriminant <= 0 this is the only condition.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
//Since the discriminant is positive I can calculate the two solutions            
                double mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                double mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
                if(mu_p < mu_m)
                {
                    printerror("mu_p < mu_m. Something is wrong");
                    return true;
                }

//Now I check if these boundaries are relevant
//if mu_p is less or equal then mu_02_min there are no extra conditions
//therefore I start from mu_02_min < mu_p < mu_02_max
                if(mu_02_min < mu_p && mu_p < mu_02_max)
                {
                    if(mu_m < mu_02_min)
                    {
//the intersection is the outer right leg of the parabola
                        mu_02_min = mu_p;
                    }
                    else
                    {
//This is a special case, in which the mu_02 domain is split in two parts.
//We consider only the outermost points as boundaries, and remove the inner ones
//using a Heaviside theta.
//To prevents unexpected instance of negative energies we raise a flag to signal
//that the use of the Heaviside theta is expected and only in this case
// it should not rise an error
                        is_negw1expected = true;
                    }
                }
                else if(mu_02_max <= mu_p)
                {
                    if(mu_m < mu_02_max)
                    {
//the intersection is the outer left leg of the parabola
                        mu_02_max = mu_m;
                    }
//if mu_m is greater or equal then mu_02_max there are no extra conditions
                }
                else
                {
                    printerror("the code ended up in a condition that I didn't anticipate");
                    return true;
                }
            }//if Disc > 0.
        }
        else if(c<0)
        {
            if(dbg>3)
            {
                std::cerr << "    inside c>0 condition\n";
            }
            if(b>0.) mu_02_min = std::max(-a/b,-1.);
            if(b<0.) mu_02_max = std::min(-a/b, 1.);
//if Discriminant <= 0 this is the only condition.
//else I might have to enlarge the domain.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
                double mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                double mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
                
                if(mu_p <= -1.)
                {
                    mu_02_min = -1.;
                }
                else if(mu_m <= -1.)
                {
                    mu_02_min = std::min(mu_02_min, mu_p);
                }
                else if(mu_m > -1.)
                {
                    if(mu_m < mu_02_min)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    mu_02_min = -1.;
                }
                
                if(mu_m > 1.)
                {
                    mu_02_max = 1.; 
                }
                else if(mu_p >= 1.)
                {
                    mu_02_max = std::max(mu_02_max, mu_m);
                }
                else if(mu_p < 1.)
                {
                    if(mu_p > mu_02_max)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    mu_02_max = 1.;
                }
            }//if Disc > 0.
        }
        else
        {
            printerror("the code ended up in a condition that I didn't anticipate");
            return true;
        
        }
        
        if(dbg>3)
        {
            std::cerr << "end of frw condition\n";
        }
    }
//For the backscattering region mu_02 is constrained by the denominator
    else if(dcp.intdom == "bkw")
    {
        if(dbg>3)
        {
            std::cerr << "inside bkw condition\n";
        }
        double gamma = 1./sqrt(1 - dcp.beta*dcp.beta);
        
        double a = gamma * (
                     1. - dcp.beta * (
                         cst.mu_01 * cst.mu_e0 
                       + sqrt(1. - cst.mu_01*cst.mu_01) * sqrt(1. - cst.mu_e0*cst.mu_e0) *cos(cst.phi1 - cst.phie)
                     )
                   )
                   + dcp.Om0 * (1. -dcp.w2 -cst.mu_01);

        double b = dcp.w2 * cst.mu_01 * dcp.Om0;
                   
        double c = +dcp.w2 * sqrt(1 - cst.mu_01*cst.mu_01) * dcp.Om0 * cos(cst.phi1);

        if(dbg>3)
        {
            std::cout << "a= "   << a 
                      << ",\tb=" << b
                      << ",\tc=" << c << std::endl;
        }

//if c==0. then a + b mu > 0 
        if(c==0. && b>0)
        {   
            mu_02_min = -1.;
            mu_02_max = std::min(-a/b, 1.);
        }
        else if(c==0. && b<0)
        {
            mu_02_min = std::max(-a/b,-1.);   
            mu_02_max = 1.;     
        }
//else (g(x)= a + b mu) > (f(x) = sqrt(1+mu^2))
        else if(c<0)
        {
        
            if(dbg>3)
            {
                std::cerr << "    inside c<0 condition\n";
            }
//I start imposing that g(x)>0;
            if(b<0) mu_02_min = std::max(-1., -a/b);
            else if(b>0) mu_02_max = std::min( 1., -a/b);
            else
            {
                if(a>=0.)
                {
                    mu_02_min = -1.;
                    mu_02_max = 1.;
                }
                else //no valid points
                {
                    mu_02_min = mu_02_max = 16.;
                    //they are set to a strange number for debugging purposes
                    
                    if(vrb>3)
                    {
                        std::cout << "Boundaries and constellation have been determined\n";
                        std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                                  << "mu_e0_max= " << mu_e0_max << ",\t"
                                  << "mu_e0= "     << cst.mu_e0 << std::endl;
                        std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                                  << "mu_01_max= " << mu_01_max << ",\t"
                                  << "mu_01= "     << cst.mu_01 << std::endl;
                        std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                                  << "mu_02_max= " << mu_02_max << ",\t"
                                  << "mu_02= "     << cst.mu_02 << std::endl;
                    }
                    
                    return false;
                }
            }
//if Discriminant <= 0 this is the only condition.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
//Since the discriminant is positive I can calculate the two solutions            
                double mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                double mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
                if(mu_p < mu_m)
                {
                    printerror("mu_p < mu_m. Something is wrong");
                    return true;
                }

//Now I check if these boundaries are relevant
//if mu_p is less or equal than mu_02_min or if mu_m is bigger than mu_02_max
//there are no valid points to accept
                if(mu_p < mu_02_min || mu_02_max < mu_m)
                {
                    mu_02_min = mu_02_max = 16.;
                    //they are set to a strange number for debugging purposes
                    
                    if(vrb>3)
                    {
                        std::cout << "Boundaries and constellation have been determined\n";
                        std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                                  << "mu_e0_max= " << mu_e0_max << ",\t"
                                  << "mu_e0= "     << cst.mu_e0 << std::endl;
                        std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                                  << "mu_01_max= " << mu_01_max << ",\t"
                                  << "mu_01= "     << cst.mu_01 << std::endl;
                        std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                                  << "mu_02_max= " << mu_02_max << ",\t"
                                  << "mu_02= "     << cst.mu_02 << std::endl;
                    }
                    
                    return false;
                }
                else
                {
                    if(dbg>3)
                    {
                        std::cout << mu_m << " " << mu_02_min << "\n";
                        std::cout << mu_p << " " << mu_02_max << "\n";
                    }
                    
                    mu_02_min = std::max(mu_m, mu_02_min);
                    mu_02_max = std::min(mu_p, mu_02_max);
                }
            }//if Disc > 0.
            else
            {
                mu_02_min = mu_02_max = 16.;
                //they are set to a strange number for debugging purposes
                
                if(vrb>3)
                {
                    std::cout << "Boundaries and constellation have been determined\n";
                    std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                              << "mu_e0_max= " << mu_e0_max << ",\t"
                              << "mu_e0= "     << cst.mu_e0 << std::endl;
                    std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                              << "mu_01_max= " << mu_01_max << ",\t"
                              << "mu_01= "     << cst.mu_01 << std::endl;
                    std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                              << "mu_02_max= " << mu_02_max << ",\t"
                              << "mu_02= "     << cst.mu_02 << std::endl;
                }
                
                return false;
            }//if Disc <= 0.
        }
        else if(c>0)
        {
            if(dbg>3)
            {
                std::cerr << "    inside c>0 condition\n";
            }
            if(b>0.) mu_02_max = std::min(-a/b, 1.);
            if(b<0.) mu_02_min = std::max(-a/b,-1.);
//if Discriminant <= 0 this is the only condition.
//else I might have to enlarge the domain.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
                double mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                double mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
                
                if(mu_m < mu_02_min)
                {
                    if(mu_p < mu_02_min)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    
                    mu_02_min = std::max(-1., mu_m);
                }
                if(mu_p > mu_02_max)
                {
                    if(mu_m > mu_02_max)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    
                    mu_02_max = std::min(1., mu_p);
                }
            }//if Disc > 0.
        }
        else
        {
            printerror("the code ended up in a condition that I didn't anticipate");
            return true;
        
        }
        
        if(dbg>3)
        {
            std::cerr << "end of bkw condition\n";
        }
    }
    else
    {
        printerror("dpc.intdom is neither frw nor bkw");
        return true;
    }
    
    if(dbg>3)
    {
        std::cerr << "about to set mu_02\n";
    }

    cst.mu_02 = (mu_02_max - mu_02_min) * xx[4] + mu_02_min;
    
    if(vrb>3)
    {
        std::cout << "Boundaries and constellation have been determined\n";
        std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                  << "mu_e0_max= " << mu_e0_max << ",\t"
                  << "mu_e0= "     << cst.mu_e0 << std::endl;
        std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                  << "mu_01_max= " << mu_01_max << ",\t"
                  << "mu_01= "     << cst.mu_01 << std::endl;
        std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                  << "mu_02_max= " << mu_02_max << ",\t"
                  << "mu_02= "     << cst.mu_02 << std::endl;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_integrand()
{
    if(mu_02_min == mu_02_max && (mu_02_max == 32. || mu_02_max == 16.))
    {
//If the allowed region has zero dimension the integral is automatically zero
//mu_02_min and mu_02_max are set to a strange number for debugging purposes
        integrand = 0.;
        return false;
    }
    
    set_alphas();
    if(set_w1())
    {
        printerror("set_w1 failed");
        return true;
    }
    if(dbg>3)
    {
        std::cout << "w1 = " << w1 << std::endl;
    }
    
//if the heaviside theta is set to false we can just save 0. and avoid useless
//computations.
    if(theta_H)
    {
        integrand = 0.;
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
    
    if(dbg>3)
    {
        std::cout << "Jacobian= " << Jacobian
                  << ",\tX= " << X
                  << ",\tG= " << G
                  << ",\tOmegas= " << Omegas << std::endl;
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
    
    double j_mu_e0 = mu_e0_max - mu_e0_min;
    double j_mu_01 = mu_01_max - mu_01_min;
    double j_mu_02 = mu_02_max - mu_02_min;
    
    Jacobian = fabs(j_phi1 * j_phi2 * j_mu_e0 * j_mu_01 * j_mu_02);
    
    if(Jacobian!=Jacobian)
    {
        printerror("Jacobian is NaN");
        return true;
    }
    else if(Jacobian<0.)
    {
        printerror("Jacobian is negative. Detected error in the calculated boundaries.");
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
        if(is_negw1expected)
        {
            theta_H = false;
            if(dbg > 2)
            std::cout << "a negative w1 encountered while it was expected.\n"
                      << "theta_H set to false\n\n";
        }
        else
        {    
            printerror("w1 is negative");
            return true;
        }
    }
    else theta_H = true;
    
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
    double integral[1], error[1], prob[1];

//Integrate the forward region
    dcpar.intdom = "frw";

//Call CUBA bla bla bla
//    Cuhre(NDIM, NCOMP, Integrand, &dcpar, NVEC,
//          EPSREL, EPSABS, VERBOSE | LAST,
//          MINEVAL, MAXEVAL, KEY,
//          STATEFILE, SPIN,
//          &nregions, &neval, &fail, integral, error, prob);

    //mock calculations performed inside cuba
        if(vrb>3)
        {
            std::cout << "-------------------------------------------------\n";
            std::cout << "Starting evaluation of the integrand\n";
        }
    
        DCintegrand dcint(&dcpar);
        if(vrb>3)
        {
            std::cout << "DCintegrand has been initialized\n";
        }
        
        double xx[5] = {0.3,0.3,0.60,0.59,0.99};
        if(dcint.set_constellation(xx))
        {
            std::cerr << "ERROR occurred in dcint.set_constellation\n";
            return true;
        }
                
        if(dcint.set_integrand())
        {
            std::cerr << "ERROR occurred in dcint.set_integrand\n";
            return true;
        }
        std::cout << dcint.get_integrand() << std::endl;
        
        *integral = dcint.get_integrand();
        *error = 0.;
        *prob = 0.;
    //end of mock calculations

//[TODO] Check integration results
    printf("CUHRE RESULT:\tnregions %d\tneval %d\tfail %d\n",
           nregions, neval, fail);
    printf("CUHRE RESULT:\t%.8f +- %.8f\tp = %.3f\n",
           (double)integral[0], (double)error[0], (double)prob[0]);

//let's assume for now that I did check if the integration was successful
    *H_w2 += *integral;


//Possibly integrate the backward region
    double checkcorner = 1. - dcpar.beta 
                         - 2. * dcpar.w2 * dcpar.Om0 * sqrt(1. - dcpar.beta * dcpar.beta);
                         
//if the backward region exists, the (mu_e0 = 1, mu_01 = 1, mu_02 = -1) corner 
//is definitely inside. 
//Therefore I check if the defining condition,
//i.e., the denominator < 0 is met there.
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
            if(vrb>3)
            {
                std::cout << "-------------------------------------------------\n";
                std::cout << "Starting evaluation of the integrand\n";
            }
        
            DCintegrand dcint(&dcpar);
            if(vrb>3)
            {
                std::cout << "DCintegrand has been initialized\n";
            }
            
            if(dcint.set_constellation(xx))
            {
                std::cerr << "ERROR occurred in dcint.set_constellation\n";
                return true;
            }
                    
            if(dcint.set_integrand())
            {
                std::cerr << "ERROR occurred in dcint.set_integrand\n";
                return true;
            }
            std::cout << dcint.get_integrand() << std::endl;
            
            *integral = dcint.get_integrand();
            *error = 0.;
            *prob = 0.;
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


























