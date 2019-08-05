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
#include <type_traits>
#include <limits>
#include <boost/math/special_functions/spherical_harmonic.hpp>
using boost::math::spherical_harmonic_r;

#include "GenericFunctions.h"
#include "setupfunctions.h"
#include "DCfunctions.h"
#include "Patterson.h"

#define DC_FUN_NUMCORES 4
#define DC_FUN_POINTS_PER_CORE 200000

extern const double DC_FUN_EPSREL = 1.e-4;
extern const double DC_FUN_EPSABS = 1.e-15;

//#define W1_TOL 1.e-5
#define DC_FUN_W1_CORRECTION 1.e-10
#define DC_FUN_TOLERANCE 1.e-9
#define DC_FUN_MAXITERATIONS 100
#define DC_FUN_WMINSLACK 0.1

extern const double DC_FUN_W2SOFT = 1.e-4; //fine tuned value, should be fine in most cases
extern const double DC_FUN_eHARD = 1.e2; //[TODO] fine tune this value

#if REALSIZE == 16
#include "cubaq.h"
#elif REALSIZE == 10
#include "cubal.h"
#else
#include "cuba.h"
#endif

//----------------------------------------------------------------------------------------
static int Integrand(const int *ndim, const cubareal xx[],
                     const int *ncomp, cubareal ff[], void *dcpar)
{
    if(vrb>6)
    {
        printfineline();
        std::cout << "Starting evaluation of the integrand\n";
    }

    DCintegrand dcint(dcpar);
    if(vrb>6)
    {
        std::cout << "DCintegrand has been initialized\n";
    }
    
    if(dcint.ask_is_w2_small())
    {
        if(dcint.set_constellation_w2_soft(xx))
        {
            std::cerr << "ERROR occurred in dcint.set_constellation_w2_soft\n";
            return -999;//value used to abort integration in cuba
        }
        
        if(dcint.set_integrand_w2_soft())
        {
            std::cerr << "ERROR occurred in dcint.set_integrand_w2_soft\n";
            return -999;//value used to abort integration in cuba
        }
        
        ff[0] = dcint.get_integrand();
        return 0;       
    }
    
    if(dcint.set_constellation(xx))
    {
        std::cerr << "ERROR occurred in dcint.set_constellation\n";
        return -999;//value used to abort integration in cuba
    }
    
    if(dcint.ask_is_conditional_kernel())
    {
        if(dcint.set_integrand_conditional_kernel())
        {
            std::cerr << "ERROR occurred in dcint.set_integrand_conditional_kernel\n";
            return -999;//value used to abort integration in cuba
        }
        
        ff[0] = dcint.get_integrand();
    }
    else if(*ndim==5)
    {
        if(dcint.set_integrand_standard_parametrization())
        {
            std::cerr << "ERROR occurred in dcint.set_integrand\n";
            return -999;//value used to abort integration in cuba
        }
    
        ff[0] = dcint.get_integrand();
    }
    else if(*ndim==4)
    {
        double mu_02_min = dcint.get_mu02_min();
        double mu_02_max = dcint.get_mu02_max();
        
        double section = (mu_02_max - mu_02_min)/1000.;

        ff[0]= Integrate_using_Patterson_adaptive(mu_02_min,mu_02_min+section,
                                                  DC_FUN_EPSREL/2., DC_FUN_EPSABS/2.,
                                                  &DCint_ExternalInt_forwarder,
                                                  &dcint
                                                 );
        
        ff[0]+= Integrate_using_Patterson_adaptive(mu_02_min+section, mu_02_max-section,
                                                  DC_FUN_EPSREL/2., DC_FUN_EPSABS/2.,
                                                  &DCint_ExternalInt_forwarder,
                                                  &dcint
                                                 );

        ff[0]+= Integrate_using_Patterson_adaptive(mu_02_max-section, mu_02_max,
                                                  DC_FUN_EPSREL/2., DC_FUN_EPSABS/2.,
                                                  &DCint_ExternalInt_forwarder,
                                                  &dcint
                                                 );
    }
    
  return 0;
}

//----------------------------------------------------------------------------------------
double DCintegrand::set_integrand_ExternalIntegrator(double mu02)
{
    cst.mu_02 = mu02;
    mu_02_min = 0.;//the Jacobian is already been taken care of by Patterson_adaptive
    mu_02_max = 1.;
    
    if(set_integrand_standard_parametrization())
    {
        std::cerr << "ERROR occurred in dcint.set_integrand\n";
        exit(1);
    }

    return integrand;
}

//----------------------------------------------------------------------------------------
DCintegrand::DCintegrand(void *userdata)
{
    if(dbg>3)
    {
        std::cerr << "Constructor starts\n";
    }
    DCparams* p = reinterpret_cast<DCparams*>(userdata);
    
    if(dbg>3)
    {
        std::cerr << "reinterpretcast: OK\n";
    }

    dcp = *p;
    if(dbg>3)
    {
        std::cerr << "pointer dereferencing: OK\n";
    }

    Normalization = 2048.*M_PI*M_PI*M_PI*dcp.Om0/(9.*dcp.w2);
    Norm_cs = 128.*M_PI*dcp.Om0*dcp.eps/(9.*dcp.w2*dcp.w2);
    
//w1 is not only bounded from below: it must also not exceed the total energy 
//of the initial system.
    w1_max = 1. + dcp.eps /dcp.Om0 - dcp.w2 - 1./dcp.Om0;
    
    if(dbg>3)
    {
        std::cerr << "Constructor ends\n";
    }
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_constellation(const double xx[])
{
    if(dbg>7)
    {
        for(int i = 0; i<5; i++)
        {
            std::cout << "xxs= " << xx[i] << "  ";
        }
        std::cout << "\n";
    }
    if(dbg>3)
    {
        std::cerr << "Setting boundaries and constellation\n";
    }

//========================================================================================
//  SET phi1
//========================================================================================
    cst.phi1 = xx[0] * 2. * M_PI;

//========================================================================================
//  SET mu_01
//========================================================================================  
//I never touch mu_01 boundaries. However this might very much change in the future.
    mu_01_min = -1.;
    mu_01_max =  1.;
    
    cst.mu_01 = (mu_01_max - mu_01_min) * xx[1] + mu_01_min;
    
//========================================================================================
//  parametrization dependent limits
//========================================================================================
    if(dcp.is_conditionalKernel_mu02)
    {
        if(set_cst_mue0_value_and_boundaries(xx[2])) return true;
        if(set_cst_phie_value_and_boundaries(xx[3])) return true;
        if(set_cst_w1_value_and_boundaries(xx[4])) return true;
    }
    else if(dcp.is_conditionalKernel_mue0)
    {
        phie_min = 0.;
        phie_max = M_PI;
        cst.phie = (phie_max - phie_min) * xx[2] + phie_min;
        
        mu_02_min = -1.;
        mu_02_max = 1.;
        cst.mu_02 = (mu_02_max - mu_02_min) * xx[3] + mu_02_min;
        
        if(set_cst_w1_value_and_boundaries(xx[4])) return true;
        
    }
    else
    {
        if(set_cst_mue0_value_and_boundaries(xx[2])) return true;
        if(set_cst_phie_value_and_boundaries(xx[3])) return true;
        if(set_cst_mu02_value_and_boundaries(xx[4])) return true;
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_constellation_w2_soft(const double xx[])
{
    if(dbg>7)
    {
        for(int i = 0; i<3; i++)
        {
            std::cout << "xxs= " << xx[i] << "  ";
        }
        std::cout << "\n";
    }
    if(dbg>3)
    {
        std::cerr << "Setting boundaries and constellation\n";
    }

//========================================================================================
//  SET phi1
//========================================================================================
    cst.phi1 = xx[0] * 2. * M_PI;

//========================================================================================
//  SET mu_e0
//========================================================================================  
    mu_e0_min = -1.;
    mu_e0_max =  1.;
    
    cst.mu_e0 = (mu_e0_max - mu_e0_min) * xx[1] + mu_e0_min;
    
//========================================================================================
//  SET mu_e1
//
//  Pay attention to the fact that we store mu_e1 in the mu_02 variable that is not used
//========================================================================================
    mu_02_min = -1.;
    mu_02_max = 1.;
    cst.mu_02 = (mu_02_max - mu_02_min) * xx[2] + mu_02_min;
    
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_cst_mue0_value_and_boundaries(double xx4)
{
    if(dcp.is_bruteforce)
    {
        is_negw1expected = true;
        
        mu_e0_min = -1.;
        mu_e0_max =  1.;
        cst.mu_e0 = (mu_e0_max - mu_e0_min) * xx4 + mu_e0_min;

        return false;
    }
    
    double w_crit = (1.+dcp.beta)/(1.-dcp.beta + 2.*dcp.Om0/dcp.eps);
    
    if(dcp.w2 < std::min(1., w_crit))//Nothing fancy happens here
    {
        mu_e0_min = -1.;
        mu_e0_max =  1.;
    }
    else if (dcp.w2 < std::max(1., w_crit))//I restrict the boundaries imposing 
                                           //positive w1_numerator
    {
        if(dbg>7)
        {
            std::cout << "setting mue max\n";
        }
        mu_e0_min = -1.;
        mu_e0_max =  1.;
        if(find_mue_limit(dcp, mu_e0_min, mu_e0_max))
        {
            std::cerr << "find_mue_limit failed\n";
            return true;
        }
        if(mu_e0_max < mu_e0_min)
        {
            std::cerr << "Wrong mue_max\n";
            return true;
        }
        
    }//boundary restriction
    else
    {
        if(dbg>7)
        {
            std::cout << "setting mue bracket\n";
        }
        mu_e0_min = -1.;
        mu_e0_max =  1.;
        if(find_mue_braket(dcp, mu_e0_min, mu_e0_max))
        {
            std::cerr << "find_mue_braket failed\n";
            return true;
        }
        if(mu_e0_max < mu_e0_min)
        {
            std::cerr << "Inverted bracket\n";
            return true;
        }
    }
    
    cst.mu_e0 = (mu_e0_max - mu_e0_min) * xx4 + mu_e0_min;
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_cst_phie_value_and_boundaries(double xx4)
{
    phie_min = 0.;
    phie_max = M_PI;
    
    if(dcp.is_bruteforce)
    {
        is_negw1expected = true;
        
        cst.phie = (phie_max - phie_min) * xx4 + phie_min;

        return false;
    }
    
    if(fabs(cst.mu_e0) != 1.)
    {
        if(std::max(w1_mu02_a(phie_min, dcp, cst.mu_e0),
                    w1_mu02_b(phie_min, dcp, cst.mu_e0)
                ) > 0.
        )
        {
            double phie_max_val = std::max(w1_mu02_a(phie_max, dcp, cst.mu_e0),
                        w1_mu02_b(phie_max, dcp, cst.mu_e0)
                    );
            
            if(phie_max_val < 0.)//I have to find the new max,
                                //otherwise all azimuthal angles are allowed
            {
                if(find_phie_limit(dcp, cst.mu_e0, phie_max, phie_max_val))
                {
                    std::cerr << "find_phie_limit failed\n";
                    return true;
                }
            }

        }//else I leave the dirty work to mue
    }
    
    cst.phie = (phie_max - phie_min) * xx4 + phie_min;
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_cst_mu02_value_and_boundaries(double xx4)
{
    mu_02_min = -1.;
    mu_02_max = 1.;

    if(dcp.is_bruteforce)
    {
        is_negw1expected = true;
        cst.mu_02 = (mu_02_max - mu_02_min) * xx4 + mu_02_min;
        return false;
    }

    long double a = dcp.eps*(
                    1.
                    - dcp.w2
                    - dcp.wmin
                    - dcp.beta * cst.mu_e0
                    + dcp.wmin * dcp.beta * (
                        cst.mu_01 * cst.mu_e0 
                    + sqrt(1. - cst.mu_01*cst.mu_01) * sqrt(1. - cst.mu_e0*cst.mu_e0)
                      * cos(cst.phi1 - cst.phie)
                    )
                )
                + dcp.Om0 * (
                    - dcp.w2 + dcp.wmin * (
                        dcp.w2 + cst.mu_01 - 1.
                    )
                );

    long double b = dcp.w2 * (
                    dcp.eps * dcp.beta * cst.mu_e0 
                + dcp.Om0 * (1. - dcp.wmin * cst.mu_01)
                );

    long double c = dcp.w2 *
                    (
                         dcp.wmin * sqrt(1. - cst.mu_01*cst.mu_01) * dcp.Om0 * cos(cst.phi1) 
                        -dcp.beta * sqrt(1. - cst.mu_e0*cst.mu_e0) * cos(cst.phie) * dcp.eps
                    );

//if c==0. then a + b mu >= 0 
    if(c==0. && b>0)
    {
        mu_02_min = std::max(-1.L, -a/b);
    }
    else if(c==0. && b<0)
    {
        mu_02_max = std::min(1.L, -a/b);
    }
    else if(c==0. && b==0.)
    {
        if(a<0)//no valid points
        {
            mu_02_min = mu_02_max = 32.;
            //they are set to a strange number for debugging purposes

            if(vrb>6)
            {
                std::cout << "Boundaries and constellation have been determined\n";
                std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
                std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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
//else (g(x)= a + b mu) > (f(x) = sqrt(1+mu^2))
    else if(c>0)
    {
        if(dbg>3)
        {
            std::cerr << "    inside c>0 condition\n";
            std::cerr << "    initial mu_02_min = " << mu_02_min 
                        << ", mu_02_max = " << mu_02_max << std::endl;
        }
//I start imposing that g(x)>0;
        if(b>0) mu_02_min = std::max(-1.L, -a/b);
        else if(b<0) mu_02_max = std::min( 1.L, -a/b);
        else //b==0
        {
            if(a<0.)//no valid points
            {
                mu_02_min = mu_02_max = 32.;
                //they are set to a strange number for debugging purposes

                if(vrb>6)
                {
                    std::cout << "Boundaries and constellation have been determined\n";
                    std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
                    std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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
        
        if(dbg>4)
            {
                std::cerr << "    initial mu_02_min = " << mu_02_min 
                    << ", mu_02_max = " << mu_02_max << std::endl;
            }
        
        if(mu_02_max <= -(1. - 1.e-12) || mu_02_min >= (1. - 1.e-12))
        {
            //no valid points
            mu_02_min = mu_02_max = 32.;
            //they are set to a strange number for debugging purposes
            
            if(vrb>6)
            {
                std::cout << "Boundaries and constellation have been determined\n";
                std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
                std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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
//if Discriminant <= 0 this is the only condition.
//otherwise I have to intersect that with the parabola outer legs
        double Disc2 = c*c*(b*b + c*c - a*a);
        if(Disc2 > 0.)
        {
            if(dbg>3)
            {
                std::cerr << "    inside Disc2 > 0. condition\n";
            }

            double mu_m, mu_p;

            if( Disc2 < a*b*a*b/4. )
            {
//                     mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c) - W1_CORRECTION;
//                     mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c) + W1_CORRECTION;
                mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
            }
            else
            {
//Since the discriminant is positive I can calculate the two solutions
//The usual formula might be numerically unstable when 4AC << B^2
//hence it is better to only use
//the stable solution (-b -sign(b) disc) and calculate the other using 
//Viete relation
//See Numerical Recipes 5.6
                if(a*b < 0)
                {
                    long double q = -(a*b - sqrt(Disc2));
                    mu_p = q/(b*b + c*c);
                    mu_m = (a*a - c*c == 0.) ?
                            0. :
                            a*a/q - c*c/q;
                }
                else
                {
                    long double q = -(a*b + sqrt(Disc2));
                    mu_m = q/(b*b + c*c);
                    mu_p = (a*a - c*c == 0.) ?
                            0. :
                            a*a/q - c*c/q;
                }
            }
            if(mu_p < mu_m)
            {
                std::stringstream errormess;
                
                errormess << "mu_p < mu_m. Something is wrong 1\n";
                errormess << std::setprecision(50)
                << b*b + c*c << "\n"
                << 2*a*b << "\n"
                << a*a - c*c << "\n\n"
                << mu_m << "\n" << mu_p << "\n\n"
                << (a*a - c*c)/(-(a*b + sqrt(Disc2))) << "\n\n"
                << (-a*b - sqrt(Disc2))/(b*b + c*c) << "\n"
                << (-a*b + sqrt(Disc2))/(b*b + c*c) << "\n\n"
                << -(a*b + sqrt(Disc2)) << "\n"
                << -(a*b - sqrt(Disc2)) << "\n\n"
                << sqrt(Disc2) << "\n";
                
                printerror(errormess.str());
                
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
        }//if Disc > 0.
        
        if(mu_02_max <= -(1. - 1.e-12) || mu_02_min >= (1. - 1.e-12))
        {
            //no valid points
            mu_02_min = mu_02_max = 16.;
            //they are set to a strange number for debugging purposes

            if(vrb>6)
            {
                std::cout << "Boundaries and constellation have been determined\n";
                std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
                std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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
    else if(c<0)
    {
        if(dbg>3)
        {
            std::cerr << "    inside c<0 condition\n";
            std::cerr << "    initial mu_02_min = " << mu_02_min 
                    << ", mu_02_max = " << mu_02_max << std::endl;
        }
        if(b>0.) mu_02_min = std::max(-a/b,-1.L);
        if(b<0.) mu_02_max = std::min(-a/b, 1.L);
        
        if(dbg>4)
            {
                std::cerr << "    initial mu_02_min = " << mu_02_min 
                    << ", mu_02_max = " << mu_02_max << std::endl;
            }
        
//if Discriminant <= 0 this is the only condition.
//else I might have to enlarge the domain.
        long double Disc2 = c*c*(b*b + c*c - a*a);
        if(Disc2 > 0.)
        {
            double mu_m, mu_p;
            
            if( Disc2 < a*b*a*b/4. )
            {
                mu_m =   (-a*b - sqrt(Disc2))/(b*b + c*c) 
                        + std::min(DC_FUN_W1_CORRECTION, (double)(sqrt(Disc2)/(b*b + c*c)/100.));
                mu_p =   (-a*b + sqrt(Disc2))/(b*b + c*c) 
                        - std::min(DC_FUN_W1_CORRECTION, (double)(sqrt(Disc2)/(b*b + c*c)/100.));
            }
            else
            {
//The usual formula might be numerically unstable when 4AC << B^2
//hence it is better to only use
//the stable solution (-b -sign(b) disc) and calculate the other using 
//Viete relation
//See Numerical Recipes 5.6

                if(a*b < 0)
                {
                    double q = -(a*b - sqrt(Disc2));
                    mu_p = q/(b*b + c*c);
                    mu_m = (a*a - c*c == 0.) ?
                            0. :
                            a*a/q - c*c/q;
                }
                else
                {
                    double q = -(a*b + sqrt(Disc2));
                    mu_m = q/(b*b + c*c);
                    mu_p = (a*a - c*c == 0.) ?
                            0. :
                            a*a/q - c*c/q;
                }
            }
            
            if(mu_p < mu_m)
            {
                std::stringstream errormess;
                
                errormess << "mu_p < mu_m. Something is wrong 2";
                errormess << std::setprecision(50)
                << b*b + c*c << "\n"
                << 2*a*b << "\n"
                << a*a - c*c << "\n\n"
                << mu_m << "\n" << mu_p << "\n\n"
                << (a*a - c*c)/(-(a*b + sqrt(Disc2))) << "\n\n"
                << (-a*b - sqrt(Disc2))/(b*b + c*c) << "\n"
                << (-a*b + sqrt(Disc2))/(b*b + c*c) << "\n\n"
                << -(a*b + sqrt(Disc2)) << "\n"
                << -(a*b - sqrt(Disc2)) << "\n\n"
                << sqrt(Disc2) << "\n";
                
                printerror(errormess.str());
                
                return true;
            }
            
            if(dbg>4)
            {
                std::cerr << "    initial mu_m = " << mu_m 
                            << ", mu_p = " << mu_p << std::endl;
            }
            
            double store_mu_min = mu_02_min;
            
            if(mu_m < mu_02_min || mu_02_max < -1.)
            {
                if(-1. <= mu_p && mu_p < mu_02_min && mu_02_min <1.)
                {
//there are 2 separate subdomains, see above.
                    is_negw1expected = true;
                }

                store_mu_min = std::max(-1., mu_m);
            }
            
            if(mu_02_max < mu_p || mu_02_min > 1.)
            {
                if(-1. < mu_02_max && mu_02_max < mu_m && mu_m <= 1.)
                {
//there are 2 separate subdomains, see above.
                    is_negw1expected = true;
                }

                mu_02_max = std::min(1.,mu_p);
            }
            
            mu_02_min = store_mu_min;

        }//if Disc > 0.

        if(mu_02_max <= -(1. - 1.e-12) || mu_02_min >= (1. - 1.e-12))
        {
            //no valid points
            mu_02_min = mu_02_max = 16.;
            //they are set to a strange number for debugging purposes

            if(vrb>6)
            {
                std::cout << "Boundaries and constellation have been determined\n";
                std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
                std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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
    else
    {
        printerror("the code ended up in a condition that I didn't anticipate: if c >=< 0");
        return true;
    
    }
    
    if(dbg>3)
    {
        std::cerr << "about to set mu_02\n";
    }

    if(mu_02_max < mu_02_min)
    {
        std::stringstream errormess;
        errormess << "mu_02_max < mu_02_min\n"
         << std::setprecision(15) << "w2 = " << dcp.w2 << std::endl
         << "\t\t\t\t\tphie= " << cst.phie << std::endl
         << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl
         << "  mu_e0_min= " << mu_e0_min << ",\t" 
                  << "mu_e0_max= " << mu_e0_max << ",\t"
                  << "mu_e0= "     << cst.mu_e0 << std::endl
         << "  mu_01_min= " << mu_01_min << ",\t" 
                  << "mu_01_max= " << mu_01_max << ",\t"
                  << "mu_01= "     << cst.mu_01 << std::endl
         << "  mu_02_min= " << mu_02_min << ",\t" 
                  << "mu_02_max= " << mu_02_max << ",\t"
                  << "mu_02= "     << cst.mu_02 << std::endl;
                  
        printerror(errormess.str());
        return true;
    }

    cst.mu_02 = (mu_02_max - mu_02_min) * xx4 + mu_02_min;
    
    if(vrb>6)
    {
        std::cout << "Boundaries and constellation have been determined\n";
        std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
        std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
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

//----------------------------------------------------------------------------------------
bool DCintegrand::set_cst_w1_value_and_boundaries(double xx4)
{
    w1_min = dcp.wmin;
    
    if(dcp.is_bruteforce)
    {
        w1 = (w1_max - w1_min) * xx4 + w1_min;
        return false;
    }
    
    double fmin = Discriminant_w1_lim(w1_min).first;
    double fmax = Discriminant_w1_lim(w1_max).first;
    
    double left_brakets[3], right_brakets[3];
    double maxima_brakets[6];
    
    if(fmin*fmax<0.)//only one root -> call NewtRaphs
    {
        double root;
        if(NewtonRaphson(&w1limits_forwarder_pair, this, w1_min, w1_max, root,
                         std::numeric_limits<double>::epsilon()*2., DC_FUN_MAXITERATIONS))
        {
            std::stringstream mess;
            mess << "Newton-Raphson failed\n";
            mess << "w2 = " << dcp.w2 << std::endl;
            mess << "phie = " << cst.phie << std::endl;
            mess << "phi1 = " << cst.phi1 << std::endl;
            mess << "mue  = " << cst.mu_e0 << std::endl;
            mess << "mu1  = " << cst.mu_01 << std::endl;
            printerror(mess.str());
            return true;
        }
        
        if(fmin > 0.) w1_max = root;
        else w1_min = root;
    }
    else if(fmin<0.)//both negative -> call zbrak and then NewtRaphs
    {
//the minimimum being 1000 has been chosen with a bit of trial and error
        int num_divisions = std::max(1000, int(pow(10., floor(log10(double(w1_max))))));
        int num_roots = 2;
        int desired_num_roots = num_roots;
        
        int num_maxima;
        
        zbrak_failsafe(&w1limits_forwarder_double, this, w1_min, w1_max, num_divisions,
                    left_brakets, right_brakets, &num_roots, &num_maxima, maxima_brakets);
        
//         zbrak(&w1limits_forwarder_double, this, w1_min, w1_max, num_divisions,
//               left_brakets, right_brakets, &num_roots);
        
//If we bracketed 2 roots already we open a bottle of spumante
//and we carry on with our lives.
//Otherwise we need to use the information about the maxima
        if(desired_num_roots != num_roots)
        {
//If zbrak_failsafe found a single maximum we still are moderately happy
//We refine it with dBrent and use it in NewtonRaphson
            if(num_maxima == 1)
            {
                double xmin, fxmin;
                
                if(dBrent(maxima_brakets[0],maxima_brakets[1],maxima_brakets[2],
                       &w1limits_forwarder_pair, this, 
                       sqrt(std::numeric_limits<double>::epsilon())*0.75,
                       xmin, fxmin))
                {
                    std::stringstream mess;
                    mess << "dBrent failed\n";
                    mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
                    mess << "w2 = " << dcp.w2 << std::endl;
                    mess << "phie = " << cst.phie << std::endl;
                    mess << "phi1 = " << cst.phi1 << std::endl;
                    mess << "mue  = " << cst.mu_e0 << std::endl;
                    mess << "mu1  = " << cst.mu_01 << std::endl;
                    printerror(mess.str());
                    return true;
                }
                
                if((-fxmin)<0.)//we used -fdfx
                {
                    w1_max = w1_min = 16;
                    return false;
                    
                    std::stringstream mess;
                    mess << "dBrent failed, fxmin negative\n";
                    mess << maxima_brakets[0]<< " " <<
                            maxima_brakets[1]<< " " <<
                            maxima_brakets[2] << std::endl;
                    mess << xmin << " " << -fxmin << std::endl;
                    mess << "w2 = " << dcp.w2 << std::endl;
                    mess << "phie = " << cst.phie << std::endl;
                    mess << "phi1 = " << cst.phi1 << std::endl;
                    mess << "mue  = " << cst.mu_e0 << std::endl;
                    mess << "mu1  = " << cst.mu_01 << std::endl;
                    printerror(mess.str());
                    return true;
                }
                
//                 left_brakets[1] = w1_min;
//                 right_brakets[1] = left_brakets[2] = xmin;
//                 right_brakets[2] = w1_max;
//                 
//                 std::stringstream mess;
//                 mess << left_brakets[1] << " " << right_brakets[1] << std::endl;
//                 mess << left_brakets[2] << " " << right_brakets[2] << std::endl;
//                 
//                 printerror(mess.str());
            }
//If zbrak_failsafe found two maxima we have to find out which one is the correct one
//and then proceed in the same way
            if(num_maxima == 2)
            {
//                 std::cout << " " << maxima_brakets[0] << "\t" 
//                          << maxima_brakets[1] << "\t" 
//                         << maxima_brakets[2] << std::endl;
//                 std::cout << " " << maxima_brakets[3] << "\t" 
//                          << maxima_brakets[4] << "\t" 
//                         << maxima_brakets[5] << std::endl;
                
                double xmin1, fxmin1;
                double xmin2, fxmin2;
                
                if(dBrent(maxima_brakets[0],maxima_brakets[1],maxima_brakets[2],
                       &w1limits_forwarder_pair, this, 
                       sqrt(std::numeric_limits<double>::epsilon())*0.75,
                       xmin1, fxmin1))
                {
                    std::stringstream mess;
                    mess << "dBrent failed\n";
                    mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
                    mess << "w2 = " << dcp.w2 << std::endl;
                    mess << "phie = " << cst.phie << std::endl;
                    mess << "phi1 = " << cst.phi1 << std::endl;
                    mess << "mue  = " << cst.mu_e0 << std::endl;
                    mess << "mu1  = " << cst.mu_01 << std::endl;
                    mess << "mu2  = " << cst.mu_02 << std::endl;
                    printerror(mess.str());
                    return true;
                }
                if(dBrent(maxima_brakets[3],maxima_brakets[4],maxima_brakets[5],
                       &w1limits_forwarder_pair, this, 
                       sqrt(std::numeric_limits<double>::epsilon())*0.75,
                       xmin2, fxmin2))
                {
                    std::stringstream mess;
                    mess << "dBrent failed\n";
                    mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
                    mess << "w2 = " << dcp.w2 << std::endl;
                    mess << "phie = " << cst.phie << std::endl;
                    mess << "phi1 = " << cst.phi1 << std::endl;
                    mess << "mue  = " << cst.mu_e0 << std::endl;
                    mess << "mu1  = " << cst.mu_01 << std::endl;
                    mess << "mu2  = " << cst.mu_02 << std::endl;
                    printerror(mess.str());
                    return true;
                }
                
                if((-fxmin1)<1.e-14 && (-fxmin2)<1.e-14)//we used -fdfx
                {
                    w1_max = w1_min = 16;
                    return false;
                    
                    std::stringstream mess;
                    mess << "dBrent failed, both fxmin negative\n";
                    mess << maxima_brakets[0] << "\t" 
                         << maxima_brakets[1] << "\t" 
                        << maxima_brakets[2] << std::endl;
                    mess << maxima_brakets[3] << "\t" 
                         << maxima_brakets[4] << "\t" 
                        << maxima_brakets[5] << std::endl;
                    mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
                    mess << "w2 = " << dcp.w2 << std::endl;
                    mess << "phie = " << cst.phie << std::endl;
                    mess << "phi1 = " << cst.phi1 << std::endl;
                    mess << "mue  = " << cst.mu_e0 << std::endl;
                    mess << "mu1  = " << cst.mu_01 << std::endl;
                    mess << "mu2  = " << cst.mu_02 << std::endl;
                    printerror(mess.str());
                    return true;
                }
                else if((-fxmin1)>1.e-14 && (-fxmin2)>1.e-14)//we used -fdfx
                {
                    if(-fxmin1 > -fxmin2)
                    {
                        left_brakets[1] = w1_min;
                        right_brakets[1] = left_brakets[2] = xmin1;
                        right_brakets[2] = (xmin1 + xmin2)/2.;
                    }
                    else
                    {
                        left_brakets[1] = (xmin1 + xmin2)/2.;
                        right_brakets[1] = left_brakets[2] = xmin2;
                        right_brakets[2] = w1_max;
                    }
                    
//                     std::stringstream mess;
//                     mess << "dBrent failed, both fxmin positive, that is peculiar\n";
//                     mess << std::setprecision(15) << xmin1 << " " << fxmin1 << " " << xmin2 << " " << fxmin2 << std::endl;
//                     mess << "w2 = " << dcp.w2 << std::endl;
//                     mess << "phie = " << cst.phie << std::endl;
//                     mess << "phi1 = " << cst.phi1 << std::endl;
//                     mess << "mue  = " << cst.mu_e0 << std::endl;
//                     mess << "mu1  = " << cst.mu_01 << std::endl;
//                     printerror(mess.str());
//                     return true;
                }
                else if((-fxmin1)>1.e-14)
                {
                    left_brakets[1] = w1_min;
                    right_brakets[1] = left_brakets[2] = xmin1;
                    right_brakets[2] = w1_max;
                }
                else
                {
                    left_brakets[1] = w1_min;
                    right_brakets[1] = left_brakets[2] = xmin2;
                    right_brakets[2] = w1_max;
                }
                
            }
//hopefully we don't end here
//we do but the integrand should not be effected by much
            else
            {
                w1_max = w1_min = 16;
                return false;
                
                std::stringstream mess;
                mess << "some roots have not been bracketed:\nfound roots = "
                    << num_roots << ", divisions = "<< num_divisions
                    << ", maxima brakets = " << num_maxima << std::endl;
                mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
                mess << "w2 = " << dcp.w2 << std::endl;
                mess << "phie = " << cst.phie << std::endl;
                mess << "phi1 = " << cst.phi1 << std::endl;
                mess << "mue  = " << cst.mu_e0 << std::endl;
                mess << "mu1  = " << cst.mu_01 << std::endl;
                mess << "mu2  = " << cst.mu_02 << std::endl;
                printerror(mess.str());
                return true;
            }   
        }
        
        if(NewtonRaphson(&w1limits_forwarder_pair, this,
                         left_brakets[1], right_brakets[1],  w1_min,
                         std::numeric_limits<double>::epsilon()*2., DC_FUN_MAXITERATIONS))
        {
            std::stringstream mess;
            mess << "Newton-Raphson failed to find w1_min" << std::endl;
            mess << w1_min << " " << fmin << " " << w1_max << " " << fmax << std::endl;
            mess << "w2 = " << dcp.w2 << std::endl;
            mess << "phie = " << cst.phie << std::endl;
            mess << "phi1 = " << cst.phi1 << std::endl;
            mess << "mue  = " << cst.mu_e0 << std::endl;
            mess << "mu1  = " << cst.mu_01 << std::endl;
            mess << "mu2  = " << cst.mu_02 << std::endl;
            
            printerror(mess.str());
            return true;
        }
        
        double w1_max_temp;//w1_max is a long double, I cannot plug it in directly.
        if(NewtonRaphson(&w1limits_forwarder_pair, this,
                         left_brakets[2], right_brakets[2], w1_max_temp,
                         std::numeric_limits<double>::epsilon()*2., DC_FUN_MAXITERATIONS))
        {
            std::stringstream mess;
            mess << "Newton-Raphson failed to find w1_max" << std::endl << std::setprecision(15);
            mess << left_brakets[2] << " " << w1_max_temp << " " << right_brakets[2] << std::endl;
            mess << "w2 = " << dcp.w2 << std::endl;
            mess << "phie = " << cst.phie << std::endl;
            mess << "phi1 = " << cst.phi1 << std::endl;
            mess << "mue  = " << cst.mu_e0 << std::endl;
            mess << "mu1  = " << cst.mu_01 << std::endl;
            mess << "mu2  = " << cst.mu_02 << std::endl;
             
            printerror(mess.str());
            return true;
        }
        w1_max = (long double)w1_max_temp;
    }
    //else both positive -> whole domain admitted
    if(std::fabs(w1_max - w1_min) < std::numeric_limits<double>::epsilon()*20.)
    {
        std::stringstream mess;
        mess << "solutions coincide" << std::endl;
        mess << left_brakets[0] << " " << right_brakets[0] << "\n" << left_brakets[1] << " " << right_brakets[1] << std::endl;
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << "mu2  = " << cst.mu_02 << std::endl;
            
        printerror(mess.str());
                
        w1_max = w1_min = 16;
        return false;
    }
    
    w1 = (w1_max - w1_min) * xx4 + w1_min;
    
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_integrand_standard_parametrization()
{
    if(mu_02_min == mu_02_max)
    {
        if(mu_02_max == 32. || mu_02_max == 16. || mu_02_max == 64.)
        {
    //If the allowed region has zero dimension the integral is automatically zero
    //mu_02_min and mu_02_max are set to a strange number for debugging purposes
            integrand = 0.;
            return false;
        }
        else
        {
            printerror("mu_02_min == mu_02_max, while it was unexpected");
            return true;
        }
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
    if(!theta_H)
    {
        integrand = 0.;
        return false;
    }
    set_auxiliaryvariables();
    if(set_Jacobian())
    {
        printerror("set_Jacobian failed");
        return true;
    }
    
    if(false && w1 < 3.e-4)//[TODO] fine tune this value
    {
        std::cout << w1 << std::endl;
        exit(1);
        
        set_XGOmegas_w1();
//the integral is already multiplied by 2pi to take into account the trivial 
//phi2 integration.
        integrand = 2.*M_PI * Jacobian * XGOmegas_w1 / Normalization;
        
        if(integrand < 0.)
        {
            std::stringstream errormess;
            
            errormess << "integrand is negative\n";
            
            errormess << std::setprecision(15) << "w2= " << dcp.w2
                    << ",\tset_XGOmegas_w1= " << XGOmegas_w1 << std::endl
                    << "A: " << XGOmegas_w1_dbg_A
                    << "\nB: " << XGOmegas_w1_dbg_B
                    << "\nC: " << XGOmegas_w1_dbg_C
                    << "\nD: " << XGOmegas_w1_dbg_D
                    << "\nE: " << XGOmegas_w1_dbg_E << std::endl;
        
            errormess << "\t\t\t\t\tphie= " << cst.phie << std::endl;
            errormess << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
            errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
                    << "mu_e0_max= " << mu_e0_max << ",\t"
                    << "mu_e0= "     << cst.mu_e0 << std::endl;
            errormess << "  mu_01_min= " << mu_01_min << ",\t" 
                    << "mu_01_max= " << mu_01_max << ",\t"
                    << "mu_01= "     << cst.mu_01 << std::endl;
            errormess << "  mu_02_min= " << mu_02_min << ",\t" 
                    << "mu_02_max= " << mu_02_max << ",\t"
                    << "mu_02= "     << cst.mu_02 << std::endl;
            errormess << "w1= " << w1 << std::endl;      
            
            printerror(errormess.str());
            return true;
                    
//             integrand = 0;//in this specific regime, if the integrand is negative it is
//                           //for cathastrophic cancellations near the boundaries.
//                           //Since this happen in a measure-0 domain, we can safely neglect
//                           //these points
//             return false;
        }
    }
    else
    {
        if(set_X())
        {
            printerror("set_X failed");
            return true;
        }
        if(set_G_standard_parametrization())
        {
            printerror("set_G failed");
            return true;
        }
        if(set_Omegas())
        {
            printerror("set_Omegas failed");
            return true;
        }
        
        if(dbg>3)
        {
            std::cout << "Jacobian= " << Jacobian
                    << ",\tX= " << X
                    << ",\tG= " << G
                    << ",\tOmegas= " << Omegas 
                    << ",\t(E-E')^n= " << moment << std::endl;
        }
        
    //the integral is already multiplied by 2pi to take into account the trivial 
    //phi2 integration.
        integrand = 2.*M_PI * Jacobian * X*G*Omegas / Normalization;
        
        if(integrand < 0.)
        {
            std::stringstream errormess;
            
            errormess << "integrand is negative\n";
            
            errormess << std::setprecision(15) << "w2= " << dcp.w2
                    << ",\tJacobian= " << Jacobian
                    << ",\tX= " << X
                    << ",\tG= " << G
                    << ",\tOmegas= " << Omegas << std::endl;
        
            errormess << "\t\t\t\t\tphie= " << cst.phie << std::endl;
            errormess << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
            errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
                    << "mu_e0_max= " << mu_e0_max << ",\t"
                    << "mu_e0= "     << cst.mu_e0 << std::endl;
            errormess << "  mu_01_min= " << mu_01_min << ",\t" 
                    << "mu_01_max= " << mu_01_max << ",\t"
                    << "mu_01= "     << cst.mu_01 << std::endl;
            errormess << "  mu_02_min= " << mu_02_min << ",\t" 
                    << "mu_02_max= " << mu_02_max << ",\t"
                    << "mu_02= "     << cst.mu_02 << std::endl;
            errormess << "w1= " << w1 << std::endl;      
            
            printerror(errormess.str());
                    
            return true;
        }
    
        if(dcp.remove_radiative_corrections || dcp.add_radiative_corrections)
        {
            if(set_mu02_cs())
            {
                printerror("set_mu02_cs failed");
                return true;
            }
            
            double intcs = 0.;
            if(mu_of_w1_cs.size()==0) return false;
            
            for(int i=0; i<mu_of_w1_cs.size(); i++)
            {
                alpha_02_cs = 1. - mu_of_w1_cs[i];
                
                set_alpha_cs();
                
                if(set_Gcs())
                {
                    printerror("set_Gcs failed");
                    return true;
                }
                
                if(set_Xcs())
                {
                    printerror("set_Xcs failed");
                    return true;
                }
        
                intcs += Xcs*Gcs *(2.*phie_max-2.*phie_min)*(mu_e0_max-mu_e0_min) 
                         / Norm_cs;
            }
            
//             if(intcs < 0.)
//             {
//                 std::stringstream errormess;
//                 
//                 errormess << "intcs is negative\n";
//                 
//                 errormess << std::setprecision(15) << "w2= " << dcp.w2
//                         << ",\tJacobian= " << Jacobian
//                         << ",\tX= " << X
//                         << ",\tG= " << G
//                         << ",\tOmegas= " << Omegas << std::endl;
//                         
//                 errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
//                         << "mu_e0_max= " << mu_e0_max << ",\t"
//                         << "mu_e0= "     << cst.mu_e0 << std::endl;
//                 errormess << "  mu_01_min= " << mu_01_min << std::endl; 
//                 
//                 printerror(errormess.str());
//                         
//                 exit(1);
//             }

            integrand -= intcs;
        }
        
        if(dcp.is_w1_soft_removed)
        {
            double intw1soft = 0.;
            
            set_XGOmegas_w1();
//the integral is already multiplied by 2pi to take into account the trivial 
//phi2 integration.
            intw1soft = 2.*M_PI * Jacobian * XGOmegas_w1 / Normalization;
        
//             if(intw1soft < 0.)
//             {
//                 std::stringstream errormess;
//                 
//                 errormess << "intcs is negative\n";
//                 
//                 errormess << std::setprecision(15) << "w2= " << dcp.w2
//                         << ",\tJacobian= " << Jacobian
//                         << ",\tXGOmegas= " << XGOmegas_w1 << std::endl;
//                         
//                 errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
//                         << "mu_e0_max= " << mu_e0_max << ",\t"
//                         << "mu_e0= "     << cst.mu_e0 << std::endl;
//                 errormess << "  mu_01_min= " << mu_01_min << std::endl; 
//                 
//                 printerror(errormess.str());
//                         
//                 exit(1);
//             }

            integrand -= intw1soft;
            
//             if(dcp.w2 > 0.9 && integrand < 0.)
//             {
//                 std::stringstream errormess;
//                 
//                 errormess << "difference is negative\n";
//                 
//                 errormess << std::setprecision(15) << "w2= " << dcp.w2
//                         << ",\tX*G*Omegas= " << X*G*Omegas
//                         << ",\tXGOmegas= " << XGOmegas_w1 << std::endl;
//                         
//                 errormess << "  mu_e0= " << cst.mu_e0 << ",\n" 
//                         << "mu_01= " << cst.mu_01 << ",\n"
//                         << "mu_02= "     << cst.mu_02 << std::endl;
//                         
//                 errormess << " phie= " << cst.phie << ",\n"
//                           << " phi1= " << cst.phi1 << "\n";
//                 
//                 printerror(errormess.str());
//                         
//                 exit(1);
//             }
        }
    }
//Multiplying by moment after checking the integrand is positive I am still sure there isn't anything 
//funny going on with the frequencies.
    set_moment();
    integrand = integrand * moment;
    
    if(dcp.Y00n0>0)
    {
        double Y00n0 = spherical_harmonic_r(dcp.Y00n0, 0, acos(1.L-alpha_12), cst.phi1);
        integrand *= Y00n0*2.*sqrt(M_PI);
    }
    
    if(dcp.Yn000>0)
    {
        double Yn000 = spherical_harmonic_r(dcp.Yn000, 0, acos(1.L-alpha_02), 0.);
        integrand *= Yn000*2.*sqrt(M_PI);      
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_integrand_w2_soft()
{
    set_alphas_w2_soft();
    
    if(set_Jacobian_w2_soft())
    {
        printerror("set_Jacobian failed");
        return true;
    }
    
    set_XGOmegas_w2_3int();
    
//the integral is already multiplied by 2pi to take into account the trivial 
//phi2 integration.
    integrand = 2.*M_PI * Jacobian * XGOmegas_w2 / Normalization;
    
    if(integrand < 0. || integrand!=integrand)
    {
        std::stringstream errormess;
        
        errormess << "integrand is " << integrand << "\n";
        
        errormess << std::setprecision(15) << "w2= " << dcp.w2
                << ",\tset_XGOmegas_w2_3int= " << XGOmegas_w2 << std::endl;
    
        errormess << "\t\t\t\t\tphie= " << cst.phie << std::endl;
        errormess << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
        errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
                << "mu_e0_max= " << mu_e0_max << ",\t"
                << "mu_e0= "     << cst.mu_e0 << std::endl;
        errormess << "  mu_01_min= " << mu_01_min << ",\t" 
                << "mu_01_max= " << mu_01_max << ",\t"
                << "mu_01= "     << cst.mu_01 << std::endl;
        errormess << "  mu_02_min= " << mu_02_min << ",\t" 
                << "mu_02_max= " << mu_02_max << ",\t"
                << "mu_02= "     << cst.mu_02 << std::endl;
        errormess << "w1= " << w1 << std::endl;      
        
        printerror(errormess.str());
        return true;
                
    }
//Multiplying by moment after checking the integrand is positive I am still sure there isn't anythng 
//funny going on with the frequencies.
    set_moment();
    integrand *= moment;
    
    if(dcp.Y00n0>0)
    {
        double Y00n0 = spherical_harmonic_r(dcp.Y00n0, 0, acos(1.L-alpha_12), cst.phi1);
        integrand *= Y00n0*2.*sqrt(M_PI);
    }
    
    if(dcp.Yn000>0)
    {
        double Yn000 = spherical_harmonic_r(dcp.Yn000, 0, acos(1.L-alpha_02), 0.);
        integrand *= Yn000*2.*sqrt(M_PI);      
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
bool DCintegrand::set_integrand_conditional_kernel()
{
    if(w1_min == w1_max)
    {
        if(w1_min == 16.)
        {
    //If the allowed region has zero dimension the integral is automatically zero
    //mu_02_min and mu_02_max are set to a strange number for debugging purposes
            integrand = 0.;
            return false;
        }
        else
        {
            printerror("w1_min == w1_max, while it was unexpected");
            return true;
        }
    }
    
    if(dcp.is_conditionalKernel_mu02)
    {
        if(set_mu02())
        {
            printerror("set_mu02 failed");
            return true;
        }
    }
    else if(dcp.is_conditionalKernel_mue0)
    {
        if(set_mue0())
        {
            printerror("set_mue0 failed");
            return true;
        }
    }
    
    integrand = 0.;
//if there are no valids mu02 we can just save 0. and avoid useless computations.
    if(mu_of_w1.size()==0) return false;
    
    for(int i=0; i<mu_of_w1.size(); i++)
    {
        if(dcp.is_conditionalKernel_mu02)
        {
//with mu_02 I have all the info to calculate the integrand
            cst.mu_02 = mu_of_w1[i];
        }
        else if(dcp.is_conditionalKernel_mue0)
        {
            cst.mu_e0 = mu_of_w1[i];
        }
        
        set_alphas();
        
        set_auxiliaryvariables();
        if(set_Jacobian())
        {
            printerror("set_Jacobian failed");
            return true;
        }
        set_moment();
        
        if(set_X())
        {
            printerror("set_X failed");
            return true;
        }
        
        if(X<0)
//It happens near the boundaries. Set to 0 and carry on
        {
            integrand += 0.;
            continue;
        }
        
        
        if(set_Omegas())
        {
            printerror("set_Omegas failed");
            return true;
        }
        if(set_G_conditional_kernel())
        {
            printerror("set_G failed");
            return true;
        }
        
        if(dbg>3)
        {
            std::cout << "\t\t\t\t\tphie= " << cst.phie << std::endl;
            std::cout << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
            std::cout << "  mu_e0_min= " << mu_e0_min << ",\t" 
                    << "mu_e0_max= " << mu_e0_max << ",\t"
                    << "mu_e0= "     << cst.mu_e0 << std::endl;
            std::cout << "  mu_01_min= " << mu_01_min << ",\t" 
                    << "mu_01_max= " << mu_01_max << ",\t"
                    << "mu_01= "     << cst.mu_01 << std::endl;
            std::cout << "  mu_02_min= " << mu_02_min << ",\t" 
                    << "mu_02_max= " << mu_02_max << ",\t"
                    << "mu_02= "     << cst.mu_02 << std::endl;
            std::cout << "w1= " << w1 << std::endl;      
            std::cout << "Jacobian= " << Jacobian
                    << ",\tX= " << X
                    << ",\tG= " << G
                    << ",\tOmegas= " << Omegas 
                    << ",\t(E-E')^n= " << moment << std::endl;
        }
            
//the integral is already multiplied by 2pi to take into account the trivial 
//phi2 integration.
        double temp_integrand = 2.*M_PI * Jacobian * X*G*Omegas / Normalization;
        
        if(temp_integrand < 0.)
        {
            std::stringstream errormess;
            
            errormess << "temp_integrand " << i << " is negative\n";
            
            errormess << std::setprecision(15) << "w2= " << dcp.w2
                    << ",\tJacobian= " << Jacobian
                    << ",\tX= " << X
                    << ",\tG= " << G
                    << ",\tOmegas= " << Omegas << std::endl;
        
            errormess << "\t\t\t\t\tphie= " << cst.phie << std::endl;
            errormess << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
            errormess << "  mu_e0_min= " << mu_e0_min << ",\t" 
                    << "mu_e0_max= " << mu_e0_max << ",\t"
                    << "mu_e0= "     << cst.mu_e0 << std::endl;
            errormess << "  mu_01_min= " << mu_01_min << ",\t" 
                    << "mu_01_max= " << mu_01_max << ",\t"
                    << "mu_01= "     << cst.mu_01 << std::endl;
            errormess << "  mu_02_min= " << mu_02_min << ",\t" 
                    << "mu_02_max= " << mu_02_max << ",\t"
                    << "mu_02= "     << cst.mu_02 << std::endl;
            errormess << "w1= " << w1 << std::endl;      
            
            printerror(errormess.str());
                    
            return true;
        }
        
        //Multiplying by moment after checking the integrand is positive I am still sure there isn't anythng 
//funny going on with the frequencies.
        temp_integrand *= moment;
        
        if(dcp.Y00n0>0)
        {
            double Y00n0 = spherical_harmonic_r(dcp.Y00n0, 0, acos(1.L-alpha_12), cst.phi1);
            temp_integrand *= Y00n0*2.*sqrt(M_PI);
        }
        
        if(dcp.Yn000>0)
        {
            double Yn000 = spherical_harmonic_r(dcp.Yn000, 0, acos(cst.mu_02), 0.);
            temp_integrand *= Yn000*2.*sqrt(M_PI);      
        }
        
        integrand += temp_integrand;
        
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
double DCintegrand::get_integrand()
{
    return integrand;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::ask_is_conditional_kernel()
{
    return dcp.is_conditionalKernel_mu02 || dcp.is_conditionalKernel_mue0;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::ask_is_w2_small()
{
    return dcp.w2 < DC_FUN_W2SOFT;
}

//---------------------------------------------------------------------------------------
double DCintegrand::get_mu02_min()
{
    return (double) mu_02_min;
}

//---------------------------------------------------------------------------------------
double DCintegrand::get_mu02_max()
{
    return (double) mu_02_max;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_X()
{
    X = - 8*c 
        - 2*(a*a + b*b)*x 
        + 2*(a*b - c)*(-8 - a*b + c + (a + b)*(2 + x))
        + 4*(
              x*(
                 (A + B)*(1 + x)
                 + x*x*(1 - z) 
                 + 2*z 
                )
              - (a*A + b*B)*(
                             x*2 
                             + ((1 - x)*z)
                            )
             )/(A*B) 
        - 2*(a*b + c*(1 - x))*rho;
    
    if(dcp.is_doppler_regime)
    {
        X = (4*(alpha_e0 - w1*alpha_e1 - dcp.w2*alpha_e2)*(Power(alpha_e0,4)*Power(dcp.eps,3)*Power(dcp.Om0,3) + 
       Power(w1,4)*Power(alpha_e1,4)*Power(dcp.eps,3)*Power(dcp.Om0,3) + 
       Power(w1,2)*Power(alpha_e1,2)*dcp.eps*dcp.Om0*(-1 + 2*dcp.w2*alpha_e2*dcp.eps*dcp.Om0) + 
       2*w1*alpha_e1*(1 - dcp.w2*alpha_e2*dcp.eps*dcp.Om0 + 
          Power(dcp.w2,2)*Power(alpha_e2,2)*Power(dcp.eps,2)*Power(dcp.Om0,2)) + 
       dcp.w2*alpha_e2*(2 - dcp.w2*alpha_e2*dcp.eps*dcp.Om0 + Power(dcp.w2,3)*Power(alpha_e2,3)*Power(dcp.eps,3)*Power(dcp.Om0,3)) + 
       Power(alpha_e0,2)*dcp.eps*dcp.Om0*(-1 + 2*dcp.w2*alpha_e2*dcp.eps*dcp.Om0 + 2*w1*alpha_e1*dcp.eps*dcp.Om0*(1 + dcp.w2*alpha_e2*dcp.eps*dcp.Om0)) - 
       2*alpha_e0*(1 - dcp.w2*alpha_e2*dcp.eps*dcp.Om0 + Power(dcp.w2,2)*Power(alpha_e2,2)*Power(dcp.eps,2)*Power(dcp.Om0,2) + 
          Power(w1,2)*Power(alpha_e1,2)*Power(dcp.eps,2)*Power(dcp.Om0,2)*(1 + dcp.w2*alpha_e2*dcp.eps*dcp.Om0) + 
          w1*alpha_e1*dcp.eps*dcp.Om0*(-1 - 2*dcp.w2*alpha_e2*dcp.eps*dcp.Om0 + 
             Power(dcp.w2,2)*Power(alpha_e2,2)*Power(dcp.eps,2)*Power(dcp.Om0,2)))))/
   (Power(w1,2)*Power(dcp.w2,2)*Power(alpha_e0,2)*Power(alpha_e1,2)*Power(alpha_e2,2)*Power(dcp.eps,4)*
     Power(dcp.Om0,4));
    }
        
    if(X!=X)
    {
        std::stringstream mess;
        
        mess << "X is NaN"
        << "\n" << - 8*c 
        << "\n" <<  - 2*(a*a + b*b)*x 
        << "\n" <<  + 2*(a*b - c)*(-8 - a*b + c + (a + b)*(2 + x))
        << "\n" <<  + (4*(
              x*(
                 (A + B)*(1 + x)
                 + x*x*(1 - z) 
                 + 2*z 
                )
              - (a*A + b*B)*(
                             x*2 
                             + ((1 - x)*z)
                            )
             )
          )/(A*B) 
        << "\n" <<  - 2*(a*b + c*(1 - x))*rho;
        
        printerror(mess.str());
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_Xcs()
{
    long double kappa  = dcp.eps*dcp.Om0        * alpha_e0;
    long double kappap = dcp.eps*dcp.Om0*dcp.w2 * alpha_e2_cs;
    
    Xcs = kappa/kappap + kappap/kappa
         +Power(alpha_02_cs/(dcp.eps*dcp.eps*alpha_e0*alpha_e2_cs)
              - 1.L, 2)-1;
        
    if(Xcs!=Xcs)
    {
        std::stringstream mess;
        
        mess << "Xcs is NaN"
        << "\n" << kappa
        << "\n" << alpha_e2_cs
        << "\n" << kappap
        << "\n" << Power(alpha_02_cs/(dcp.eps*dcp.eps*alpha_e0*alpha_e2_cs)
               - 1.L, 2)-1.;
        
        printerror(mess.str());
        return true;
    }
    
    if(Xcs<0.)
    {
        std::stringstream mess;
        
        mess << "Xcs <0."
        << "\n" << kappa << " " << alpha_e2_cs
        << "\n" << kappap
        << "\n" << Power(alpha_02_cs/(dcp.eps*dcp.eps*alpha_e0*alpha_e2_cs)
               - 1.L, 2)-1.
        << "\n" << dcp.w2 << " " << (1.-dcp.beta)/(1+dcp.beta + 2.*dcp.Om0);
        
        printerror(mess.str());
        exit(1);
    }
        
    double y = asinh(sqrt((kappa-kappap)/2.));
    
    if(y<0.)
    {
        std::stringstream mess;
        
        mess << "y <0."
        << "\n" << y
        << "\n" << kappa << ", " << kappap
        << "\n" << sqrt((kappa-kappap)/2.)
        << "\n" << dcp.w2 << " " << (1.-dcp.beta)/(1+dcp.beta + 2.*dcp.Om0);
        
        printerror(mess.str());
        return true;
    }
    
//     std::stringstream mess;
//     mess   << Xcs *2.*log(dcp.Om0*dcp.wmin) * (1.-2.*y/tanh(2.*y))
//     << " " << Xcs *2.*log(dcp.Om0*1.e-4) * (1.-2.*y/tanh(2.*y))
//     << " " << Xcs *2.*log(dcp.Om0*1.e-13) * (1.-2.*y/tanh(2.*y))
//     << " | " << dcp.wmin
//     << " " << log(dcp.Om0*dcp.wmin)
//     << " " << log(dcp.Om0*1.e-4)
//     << " " << log(dcp.Om0*1.e-13)
//     << " | ";
    
    if(dcp.remove_radiative_corrections)
    {
        Xcs *= 2.*log(dcp.Om0*dcp.wmin) * (1.-2.*y/tanh(2.*y));
    }
    else if(dcp.add_radiative_corrections)
    {
        double Il_inf= 2.*log(dcp.Om0*dcp.wmin) * (1.-2.*y/tanh(2.*y));
        double Il_fin= -4.*y/tanh(2.*y)*(2.*h_RadCorr(y)-h_RadCorr(2.*y));
        
        //**********
        
        double k = -2.*kappa;
        double t = 2.*kappap;
        
        double line1 = -4.*(1.-1./k-1./t)*y*tanh(y)
                           +2.*(4.+(t+2)/k+(k+2)/t)*y*h_RadCorr(y)/tanh(y)
                           +(3*(k/t+t/k)-8./k/t+4.)*y*y;
                           
        double line23 = line23_RadCorr(k,t,y) + line23_RadCorr(t,k,y);
        
        double line4 = line4_RadCorr(k,t) + line4_RadCorr(t,k);
        
        double line5 = line5_RadCorr(k,t) + line5_RadCorr(t,k);
        
        //**********
        
        Xcs *= Il_fin + Il_inf;
        Xcs += line1 + line23 + line4 + line5;
    }
    else
    {
        printerror("the code is not supposed to reach this");
        exit(1);
    }
/*    
    mess   << Xcs << "\n";
    std::cout << mess.str();*/
    
//     std::cout << 2*log(2.*dcp.wmin)*(1.-2.*y/tanh(2.*y)) << std::endl;
//     if(Xcs<0.)
//     {
//         std::stringstream mess;
//         
//         mess << "Xcs <0."
//         << "\n" << y << ", " << 1.-2.*y/tanh(2.*y) << ", " << 2.*log(dcp.Om0*dcp.wmin)
//         << "\n" << kappa << ", " << kappap
//         << "\n" << sqrt((kappa-kappap)/2.)
//         << "\n" << dcp.w2 << " " << (1.-dcp.beta)/(1+dcp.beta + 2.*dcp.Om0);
//         
//         printerror(mess.str());
//         return true;
//     }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_G_standard_parametrization()
{
    G = 1./
        (dcp.eps*(
              alpha_e1 * dcp.eps 
            + alpha_01 * dcp.Om0 
            - alpha_12 * dcp.Om0 * dcp.w2
        ));
        
    if(dcp.is_doppler_regime)
    {
        G = 1./
        (dcp.eps*(
              alpha_e1 * dcp.eps 
//             + alpha_01 * dcp.Om0 
//             - alpha_12 * dcp.Om0 * dcp.w2
        ));
    }
        
    if(dbg>6)
    {
        printf("---\nG here:\n  eps = %f\n  alpha_e1 = %Lf\n  alpha_01 = %Lf\n  alpha_12 = %Lf\n  Om0 = %f\n  w2 = %f\n---\n",
              dcp.eps, alpha_e1, alpha_01, alpha_12, dcp.Om0, dcp.w2);
    }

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
bool DCintegrand::set_Gcs()
{
    double mu_temp = 1.-alpha_02_cs;
    Gcs=1./std::fabs(
               A1_mu_cs - A2_mu_cs*mu_temp/(sqrt(1.-Power(mu_temp,2)))
        );
    
    if(Gcs!=Gcs)
    {
        printerror("G is NaN");
        return true;
    }
    else if(Gcs < 0.)
    {
        printerror("G is negative");
        return true;
    }
        
    if(dbg>6)
    {
        printf("---\nGcs here:\n  eps = %f\n  Om0 = %f\n  w2 = %f\n---\n",
              dcp.eps, dcp.Om0, dcp.w2);
    }

    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_G_conditional_kernel()
{
    double mu_temp = dcp.is_conditionalKernel_mu02 ? cst.mu_02 : cst.mu_e0;
    G = 1./
        (dcp.eps*
        std::fabs( A1_mu - A2_mu*mu_temp/(sqrt(1.-Power(mu_temp,2))))
        );
        
    if(dbg>6)
    {
        printf("---\nG here:\n  eps = %f\n  alpha_e1 = %Lf\n  alpha_01 = %Lf\n  alpha_12 = %Lf\n  Om0 = %f\n  w2 = %f\n---\n",
              dcp.eps, alpha_e1, alpha_01, alpha_12, dcp.Om0, dcp.w2);
    }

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
    if(dbg>6)
    {
        std::cout << "---\nOmegas here:"
                  << "  w1= " << w1 << "\n  w2= " << dcp.w2 
                  << "\n  Om0= " << dcp.Om0 
                  << "\n  Omegas= " << Omegas << "\n---\n";
    }
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_Jacobian()
{
    double j_phi1 = 2.*M_PI;
    double j_phie = 2.*(phie_max - phie_min);
    double j_mu_01 = mu_01_max - mu_01_min;
    
    double j4, j5;
    
    if(dcp.is_conditionalKernel_mu02)
    {
        j4 = mu_e0_max - mu_e0_min;
        j5 = (w1_max - w1_min)*dcp.Om0;
    }
    else if(dcp.is_conditionalKernel_mue0)
    {
        j4 = mu_02_max - mu_02_min;
        j5 = (w1_max - w1_min)*dcp.Om0;
    }
    else
    {
        j4 = mu_e0_max - mu_e0_min;
        j5 = mu_02_max - mu_02_min;
    }

    Jacobian = j_phi1 * j_phie * j_mu_01 * j4 * j5;
    
    if(dbg>3)
    {
        std::cout << "j_phi1= " << j_phi1 
                << "\nj_phie= " << j_phie
                << "\nj_mu_01= " << j_mu_01
                << "\nj4= " << j4
                << "\nj5= " << j5
                << std::endl;
    }
    
    if(Jacobian!=Jacobian)
    {
        printerror("Jacobian is NaN");
        return true;
    }
    else if(Jacobian<0.)
    {
        std::stringstream mess;
        mess << "Jacobian is negative. Detected error in the calculated boundaries." << std::endl << std::setprecision(15);
        mess << w1_min << " " << " " << w1_max << " " << std::endl;
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << std::fabs(w1_max - w1_min) << " < " <<std::numeric_limits<double>::epsilon()*20. << "\n";
        if(std::fabs(w1_max - w1_min) < std::numeric_limits<double>::epsilon()*20.)
        {
            mess << std::fabs(w1_max - w1_min) << " < " <<std::numeric_limits<double>::epsilon()*20. << "\n";
        }
        printerror(mess.str());
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_Jacobian_w2_soft()
{
    double j_phi1 = 2.*M_PI;
    double j_mu_e0 = mu_e0_max - mu_e0_min;
    double j_mu_e1 = mu_02_max - mu_02_min;//Remember mu_e1 was saved in mu_02

    Jacobian = j_phi1 * j_mu_e0 * j_mu_e1;
    
    if(dbg>3)
    {
        std::cout << "j_phi1= " << j_phi1 
                << "\nj_mu_e0= " << j_mu_e0
                << "\nj_mu_e1= " << j_mu_e1
                << std::endl;
    }
    
    if(Jacobian!=Jacobian)
    {
        printerror("Jacobian is NaN");
        return true;
    }
    else if(Jacobian<0.)
    {
        std::stringstream mess;
        mess << "Jacobian is negative. Detected error in the calculated boundaries." << std::endl << std::setprecision(15);
        mess << w1_min << " " << " " << w1_max << " " << std::endl;
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << std::fabs(w1_max - w1_min) << " < " <<std::numeric_limits<double>::epsilon()*20. << "\n";
        if(std::fabs(w1_max - w1_min) < std::numeric_limits<double>::epsilon()*20.)
        {
            mess << std::fabs(w1_max - w1_min) << " < " <<std::numeric_limits<double>::epsilon()*20. << "\n";
        }
        printerror(mess.str());
        return true;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_alphas()
{
    long double mu_e1 =   cst.mu_e0 * cst.mu_01
                   + cos(cst.phie - cst.phi1) * sqrt(1.L-cst.mu_e0*cst.mu_e0)
                                              * sqrt(1.L-cst.mu_01*cst.mu_01);
                               
    long double mu_e2 =   cst.mu_e0 * cst.mu_02
                   + cos(cst.phie) * sqrt(1.L-cst.mu_e0*cst.mu_e0)
                                   * sqrt(1.L-cst.mu_02*cst.mu_02);
                               
    long double mu_12 =   cst.mu_01 * cst.mu_02
                   + cos(cst.phi1) * sqrt(1.L-cst.mu_01*cst.mu_01)
                                   * sqrt(1.L-cst.mu_02*cst.mu_02);
                               
    alpha_e0 = 1.L- dcp.beta * cst.mu_e0;
    alpha_e1 = 1.L- dcp.beta * mu_e1;
    alpha_e2 = 1.L- dcp.beta * mu_e2;
    alpha_01 = 1.L- cst.mu_01;
    alpha_02 = 1.L- cst.mu_02;
    alpha_12 = 1.L- mu_12;
    
//     std::stringstream mess;
//     mess << alpha_e0 << "\n"
//     <<alpha_e1 << "\n"
//     <<alpha_e2 << "\n"
//     <<alpha_01 << "\n"
//     <<alpha_02 << "\n"
//     <<alpha_12 << "\n";
//     std::cout << mess.str();
    
    return;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_alpha_cs()
{     
    double mu_02 = 1.L-alpha_02_cs;
    double mu_e2 = mu_02*cst.mu_e0 +  sqrt(1.-mu_02*mu_02)
                                     *sqrt(1.-cst.mu_e0*cst.mu_e0)*cos(cst.phie);
    
    alpha_e2_cs = 1.L- dcp.beta * mu_e2;
    
    return;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_alphas_w2_soft()
{
//Remember that mu_e1 is saved in mu_02
    cst.mu_01 =   cst.mu_e0 * cst.mu_02
                   + cos(cst.phi1) * sqrt(1.L-cst.mu_e0*cst.mu_e0)
                                              * sqrt(1.L-cst.mu_02*cst.mu_02);
                               
    alpha_e0 = 1.L- dcp.beta * cst.mu_e0;
    alpha_e1 = 1.L- dcp.beta * cst.mu_02;//Remember that mu_e1 is saved in mu_02
    
    alpha_01 = 1.L- cst.mu_01;
//all the alphas have the right name
    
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
         
    if(dcp.is_doppler_regime)
    {
        w1 = (
                       alpha_e0 * dcp.eps
            - dcp.w2 * alpha_e2 * dcp.eps
//             - dcp.w2 * alpha_02 * dcp.Om0
         )/(
                       alpha_e1 * dcp.eps
//             +          alpha_01 * dcp.Om0
//             - dcp.w2 * alpha_12 * dcp.Om0
         );
    }
     
    if(w1!=w1)
    {
        printerror("w1 is NaN");        
        return true;
    }
    else if(w1 < dcp.wmin * DC_FUN_WMINSLACK)
//if true, the code exits with error
//if w1 in [wmin*slack, wmin], we forgive it as it comes from numerical noise, and set
//the integrand to 0.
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
            std::stringstream errormess;
            errormess << "w1 < wmin"                   
             << std::setprecision(15) 
                      << "w1 = " << w1 << std::endl
                      << "numerator= " << alpha_e0 * dcp.eps
                                          - dcp.w2 * alpha_e2 * dcp.eps
                                          - dcp.w2 * alpha_02 * dcp.Om0
                      << ", denominator= " << alpha_e1 * dcp.eps
                                              + alpha_01 * dcp.Om0
                                              - dcp.w2 * alpha_12 * dcp.Om0
                      << std::endl;
            
            errormess
            << "  alpha_e0 = " << alpha_e0
            << "\n  alpha_e1 = " << alpha_e1
            << "\nalpha_e2 = " << alpha_e2
            << "\nalpha_01 = " << alpha_01
            << "\nalpha_02 = " << alpha_02
            << "\nalpha_12 = " << alpha_12
            << "\nOm0 = " << dcp.Om0
            << "\nw2 = " << dcp.w2
            
             << "\t\t\t\t\tphie= " << cst.phie << std::endl
             << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl
             << "  mu_e0_min= " << mu_e0_min << ",\t" 
                      << "mu_e0_max= " << mu_e0_max << ",\t"
                      << "mu_e0= "     << cst.mu_e0 << std::endl
             << "  mu_01_min= " << mu_01_min << ",\t" 
                      << "mu_01_max= " << mu_01_max << ",\t"
                      << "mu_01= "     << cst.mu_01 << std::endl
             << std::setprecision(15) 
                      << "  mu_02_min= " << mu_02_min << ",\t" 
                      << "mu_02_max= " << mu_02_max << ",\t"
                      << "mu_02= "     << cst.mu_02 << std::endl;
                      
            double a = dcp.eps*(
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
                     dcp.eps * dcp.beta * cst.mu_e0 
                   + dcp.Om0 * (1. - dcp.wmin * cst.mu_01)
                   );
            double c = dcp.w2 * (  dcp.wmin * sqrt(1 - cst.mu_01*cst.mu_01) * dcp.Om0 * cos(cst.phi1) 
                             - dcp.beta * sqrt(1 - cst.mu_e0*cst.mu_e0) * cos(cst.phie) * dcp.eps
                            );
                      
            errormess << "\neps= " << dcp.eps << "\tbeta= " << dcp.beta  
            << "\na= " << a
            << "\nb= " << b                   
            << "\nc= " << c
                    
            << "\n\nA= " << b*b + c*c
            << "\nB= " << 2.*a*b
            << "\nC= " << a*a*(1.- c*c/a/a)
                   << std::endl;

            printerror(errormess.str());
            
            return true;
        }
    }
    else if(w1 < dcp.wmin)
    {
        theta_H = false;
    }
    else if(w1 >= w1_max)
//w1 is not only bounded from below: it must also not exceed the total energy 
//of the initial system.
//it might happen that w1 is not negative outside the boundary, but rather too big.
//both conditions are valid and need to be checked.
//Note to myself: Basically w1 falls in the condition<0 && denominator<0 region
    {
        if(is_negw1expected)
        {
            theta_H = false;
            if(dbg > 2)
            std::cout << "a w1 > w1_max encountered while it was expected.\n"
                      << "theta_H set to false\n\n";
        }
        else
        {   
            std::stringstream mess;
            mess << "w1 > w1_max\nw1 = " << w1 << "\nw1_max = " << w1_max <<std::endl;
            printerror(mess.str());
            return true;
        }
    }
    else theta_H = true;
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_mu02()
{
    long double A0;
    
    A0= dcp.Om0*
        (dcp.eps* (1. - w1 - dcp.w2 - dcp.beta*cst.mu_e0 + w1*dcp.beta*cst.mu_01*cst.mu_e0)
         - dcp.w2*dcp.Om0
         - w1*dcp.Om0* (1. - dcp.w2 - cst.mu_01)
         + w1*dcp.beta*dcp.eps*cos(cst.phi1 - cst.phie)
             *sqrt(1L - (long double)Power(cst.mu_01,2))*sqrt(1L - (long double)Power(cst.mu_e0,2))
        );
    
    A1_mu= dcp.w2*dcp.Om0*(dcp.beta*dcp.eps*cst.mu_e0 + dcp.Om0 - w1*cst.mu_01*dcp.Om0);
      
    A2_mu= dcp.w2*dcp.Om0*(
            - w1*sqrt(1 - Power(cst.mu_01,2))*cos(cst.phi1)*dcp.Om0
            + dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_e0,2))*cos(cst.phie)
        );
    
    long double Disc = A2_mu*A2_mu*(A1_mu*A1_mu+A2_mu*A2_mu-A0*A0);
    
    if(Disc < 0.) return false;
    
    long double q = (A0*A1_mu < 0.) ?
                    -(A0*A1_mu - sqrt(Disc)) :
                    -(A0*A1_mu + sqrt(Disc)) ;
                    
    long double temp1, temp2;
    temp1 = q/(A1_mu*A1_mu + A2_mu*A2_mu);
    temp2 = (A0*A0-A2_mu*A2_mu == 0.) ?
                0. : A0*A0/q-A2_mu*A2_mu/q;
    
//     long double temp1 = (-A0*A1_mu02 + sqrt(Disc))/(A1_mu02*A1_mu02 + A2_mu02*A2_mu02);

    if(dbg>3)
    {
        std::cout << "w2 = " << dcp.w2 << std::endl;
        std::cout << "w1 = " << w1 << std::endl;
        std::cout << "phie = " << cst.phie << std::endl;
        std::cout << "phi1 = " << cst.phi1 << std::endl;
        std::cout << "mue  = " << cst.mu_e0 << std::endl;
        std::cout << "mu1  = " << cst.mu_01 << std::endl;
        std::cout << "A0 = " << A0 << " " << A0*A0
        << "\nA1 = " << A1_mu  << " " << A1_mu*A1_mu
        << "\nA2 = " << A2_mu << " " << A2_mu*A2_mu
        << "\nDisc = " << Disc
        << "\n() = " << A1_mu*A1_mu+A2_mu*A2_mu-A0*A0
        << "\nq = " << q
        << "\ntemp1 = " << temp1
        << "\ntemp2 = " << temp2
        << "\n";
    }    
                
    if(temp1!=temp1 || temp2!=temp2)
    {
        std::stringstream mess;
        mess << "mu02 is NaN" << std::endl << std::setprecision(15);
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "w1 = " << w1 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << temp1 << " " << temp2 << std::endl;
        mess << A0 << " " << A1_mu << " " << A2_mu  << "\n"
        << q << " " << Disc << std::endl;
        
        mess << dcp.Om0*(
            dcp.eps*(
                1. - w1 - dcp.w2 - dcp.beta*cst.mu_e0 + w1*dcp.beta*cst.mu_01*cst.mu_e0
            )
            - dcp.w2*dcp.Om0
            - w1*dcp.Om0*(
                1. - dcp.w2 - cst.mu_01
            )
        )
        << " " << dcp.beta
        << " " << dcp.eps
        << " " << sqrt(1L - (long double)Power(cst.mu_01,2))
        << " " << sqrt(1L - (long double)Power(cst.mu_e0,2))
        << " " << dcp.Om0*w1
        << " " << cosl((long double)cst.phi1 - (long double)cst.phie)
        << " " << std::endl;
        
            
        printerror(mess.str());
        return true;
    }
                
    if(-1.<= temp1 && temp1 <=1. && (-A0-A1_mu*temp1)/A2_mu >= 0.) mu_of_w1.push_back(temp1);
    if(-1.<= temp2 && temp2 <=1. && (-A0-A1_mu*temp2)/A2_mu >= 0.) mu_of_w1.push_back(temp2);
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_mu02_cs()
{
    long double A0;
    
    A0= dcp.Om0*
        (dcp.eps* (1. - dcp.w2 - dcp.beta*cst.mu_e0)
         - dcp.w2*dcp.Om0
        );
    
    A1_mu_cs= dcp.w2*dcp.Om0*(dcp.beta*dcp.eps*cst.mu_e0 + dcp.Om0);
      
    A2_mu_cs= dcp.w2*dcp.Om0*(
               dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_e0,2))*cos(cst.phie)
        );
    
    if(A2_mu_cs == 0. && A1_mu_cs!=0.)
    {
        long double temp = -A0/A1_mu_cs;
        if(-1.<= temp && temp <=1.) mu_of_w1_cs.push_back(temp);
        
        return false;
    }
    
    long double Disc = A2_mu_cs*A2_mu_cs*(A1_mu_cs*A1_mu_cs+A2_mu_cs*A2_mu_cs-A0*A0);
    
    if(Disc < 0.) return false;
    
    long double q = (A0*A1_mu_cs < 0.) ?
                    -(A0*A1_mu_cs - sqrt(Disc)) :
                    -(A0*A1_mu_cs + sqrt(Disc)) ;
                    
    long double temp1, temp2;
    temp1 = q/(A1_mu_cs*A1_mu_cs + A2_mu_cs*A2_mu_cs);
    temp2 = (A0*A0-A2_mu_cs*A2_mu_cs == 0.) ?
                0. : A0*A0/q-A2_mu_cs*A2_mu_cs/q;
    
//     long double temp1 = (-A0*A1_mu02 + sqrt(Disc))/(A1_mu02*A1_mu02 + A2_mu02*A2_mu02);

    if(dbg>3)
    {
        std::cout << "w2 = " << dcp.w2 << std::endl;
        std::cout << "w1 = " << w1 << std::endl;
        std::cout << "phie = " << cst.phie << std::endl;
        std::cout << "phi1 = " << cst.phi1 << std::endl;
        std::cout << "mue  = " << cst.mu_e0 << std::endl;
        std::cout << "mu1  = " << cst.mu_01 << std::endl;
        std::cout << "A0 = " << A0 << " " << A0*A0
        << "\nA1 = " << A1_mu_cs  << " " << A1_mu_cs*A1_mu_cs
        << "\nA2 = " << A2_mu_cs << " " << A2_mu_cs*A2_mu_cs
        << "\nDisc = " << Disc
        << "\n() = " << A1_mu_cs*A1_mu_cs+A2_mu_cs*A2_mu_cs-A0*A0
        << "\nq = " << q
        << "\ntemp1 = " << temp1
        << "\ntemp2 = " << temp2
        << "\n";
    }    
                
    if(temp1!=temp1 || temp2!=temp2)
    {
        std::stringstream mess;
        mess << "mu02 is NaN" << std::endl << std::setprecision(15);
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "w1 = " << w1 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << temp1 << " " << temp2 << std::endl;
        mess << A0 << " " << A1_mu_cs << " " << A2_mu_cs  << "\n"
        << q << " " << Disc << std::endl;
        
        mess << dcp.Om0*(
            dcp.eps*(
                1. - w1 - dcp.w2 - dcp.beta*cst.mu_e0 + w1*dcp.beta*cst.mu_01*cst.mu_e0
            )
            - dcp.w2*dcp.Om0
            - w1*dcp.Om0*(
                1. - dcp.w2 - cst.mu_01
            )
        )
        << " " << dcp.beta
        << " " << dcp.eps
        << " " << sqrt(1L - (long double)Power(cst.mu_01,2))
        << " " << sqrt(1L - (long double)Power(cst.mu_e0,2))
        << " " << dcp.Om0*w1
        << " " << cosl((long double)cst.phi1 - (long double)cst.phie)
        << " " << std::endl;
        
            
        printerror(mess.str());
        return true;
    }
                
    if(-1.<= temp1 && temp1 <=1. && (-A0-A1_mu_cs*temp1)/A2_mu_cs >= 0.) mu_of_w1_cs.push_back(temp1);
    if(-1.<= temp2 && temp2 <=1. && (-A0-A1_mu_cs*temp2)/A2_mu_cs >= 0.) mu_of_w1_cs.push_back(temp2);
    
    return false;
}

//---------------------------------------------------------------------------------------
bool DCintegrand::set_mue0()
{
    long double A0;
    
    A0= -(dcp.Om0*((-1 + w1 + dcp.w2)*dcp.eps + (w1 + dcp.w2 - w1*cst.mu_01 - dcp.w2*cst.mu_02 + w1*dcp.w2*(-1 + cst.mu_01*cst.mu_02))*dcp.Om0 + 
       w1*dcp.w2*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_02,2))*dcp.Om0*cos(cst.phi1)));
    
    A1_mu= dcp.beta*dcp.eps*(-1 + w1*cst.mu_01 + dcp.w2*cst.mu_02)*dcp.Om0;
    
    A2_mu= dcp.beta*dcp.eps*dcp.Om0*(
               w1*sqrt(1L - Power((long double)cst.mu_01,2))*cos((long double)cst.phi1 - (long double)cst.phie)
            + dcp.w2*sqrt(1L - Power((long double)cst.mu_02,2))*cos((long double)cst.phie)
        );
    
    
    long double Disc = A2_mu*A2_mu*(A1_mu*A1_mu+A2_mu*A2_mu-A0*A0);
    
    if(Disc < 0.) return false;
    
    long double q = (A0*A1_mu < 0.) ?
                    -(A0*A1_mu - sqrt(Disc)) :
                    -(A0*A1_mu + sqrt(Disc)) ;
                    
    long double temp1, temp2;
    temp1 = q/(A1_mu*A1_mu + A2_mu*A2_mu);
    temp2 = (A0*A0-A2_mu*A2_mu == 0.) ?
                0. : A0*A0/q-A2_mu*A2_mu/q;
    
//     long double temp1 = (-A0*A1_mu02 + sqrt(Disc))/(A1_mu02*A1_mu02 + A2_mu02*A2_mu02);

    if(dbg>3)
    {
        std::cout << "w2 = " << dcp.w2 << std::endl;
        std::cout << "w1 = " << w1 << std::endl;
        std::cout << "phie = " << cst.phie << std::endl;
        std::cout << "phi1 = " << cst.phi1 << std::endl;
        std::cout << "mu1  = " << cst.mu_01 << std::endl;
        std::cout << "mu2  = " << cst.mu_02 << std::endl;
        std::cout << "A0 = " << A0 << " " << A0*A0
        << "\nA1 = " << A1_mu  << " " << A1_mu*A1_mu
        << "\nA2 = " << A2_mu << " " << A2_mu*A2_mu
        << "\nDisc = " << Disc
        << "\n() = " << A1_mu*A1_mu+A2_mu*A2_mu-A0*A0
        << "\nq = " << q
        << "\ntemp1 = " << temp1
        << "\ntemp2 = " << temp2
        << "\n";
    }
                
    if(temp1!=temp1 || temp2!=temp2)
    {
        std::stringstream mess;
        mess << "mu02 is NaN" << std::endl << std::setprecision(15);
        mess << "w2 = " << dcp.w2 << std::endl;
        mess << "w1 = " << w1 << std::endl;
        mess << "phie = " << cst.phie << std::endl;
        mess << "phi1 = " << cst.phi1 << std::endl;
        mess << "mue  = " << cst.mu_e0 << std::endl;
        mess << "mu1  = " << cst.mu_01 << std::endl;
        mess << temp1 << " " << temp2 << std::endl;
        mess << A0 << " " << A1_mu << " " << A2_mu  << "\n"
        << q << " " << Disc << std::endl;
        
        mess << dcp.Om0*(
            dcp.eps*(
                1. - w1 - dcp.w2 - dcp.beta*cst.mu_e0 + w1*dcp.beta*cst.mu_01*cst.mu_e0
            )
            - dcp.w2*dcp.Om0
            - w1*dcp.Om0*(
                1. - dcp.w2 - cst.mu_01
            )
        )
        << " " << dcp.beta
        << " " << dcp.eps
        << " " << sqrt(1L - (long double)Power(cst.mu_01,2))
        << " " << sqrt(1L - (long double)Power(cst.mu_e0,2))
        << " " << dcp.Om0*w1
        << " " << cosl((long double)cst.phi1 - (long double)cst.phie)
        << " " << std::endl;
        
            
        printerror(mess.str());
        return true;
    }
                
    if(-1.<= temp1 && temp1 <=1. && (-A0-A1_mu*temp1)/A2_mu >= 0.) mu_of_w1.push_back(temp1);
    if(-1.<= temp2 && temp2 <=1. && (-A0-A1_mu*temp2)/A2_mu >= 0.) mu_of_w1.push_back(temp2);
    
    return false;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_moment()
{
    double transferred_energy = dcp.Om0*(w1 + dcp.w2 - 1.);
    double m_en = Power(transferred_energy, dcp.n_moment_energy);
    
    double m_mu01 = Power(cst.mu_01, dcp.n_moment_mu01);
    
    double m_mu02 = Power(cst.mu_02, dcp.n_moment_mu02);
    
    moment = m_en * m_mu01 * m_mu02;
     
    return;
}

//---------------------------------------------------------------------------------------
void DCintegrand::set_auxiliaryvariables()
{
    long double kappa1 =     w1 * alpha_e1 * (long double)(dcp.eps * dcp.Om0);
    long double kappa2 = dcp.w2 * alpha_e2 * (long double)(dcp.eps * dcp.Om0);
    long double kappa3 =        - alpha_e0 * (long double)(dcp.eps * dcp.Om0);
    
    long double tau1 = dcp.is_doppler_regime ? 0 :
                                       - w1 * alpha_01 * (long double)(dcp.Om0*dcp.Om0);
    long double tau2 = dcp.is_doppler_regime ? 0 :
                                   - dcp.w2 * alpha_02 * (long double)(dcp.Om0*dcp.Om0);
    long double tau3 = dcp.is_doppler_regime ? 0 :
                                w1 * dcp.w2 * alpha_12 * (long double)(dcp.Om0*dcp.Om0);
    
    long double kappabar1 = - kappa1 + tau1 + tau3;
    long double kappabar2 = - kappa2 + tau2 + tau3;
    long double kappabar3 = - kappa3 + tau1 + tau2;
    
    rho =   kappa1/kappabar1 + kappa2/kappabar2 + kappa3/kappabar3
          + kappabar1/kappa1 + kappabar2/kappa2 + kappabar3/kappa3;
    
    A = kappa1 * kappa2 * kappa3;
    B = kappabar1 * kappabar2 * kappabar3;
    
    a = 1./kappa1 + 1./kappa2 + 1./kappa3;
    b = 1./kappabar1 + 1./kappabar2 + 1./kappabar3;
    c = 1./kappa1/kappabar1 + 1./kappa2/kappabar2 + 1./kappa3/kappabar3;
    
    x = kappa1 + kappa2 + kappa3;
    z = kappa1*kappabar1 + kappa2*kappabar2 + kappa3*kappabar3;
    
    if(dbg>3)
    {
        std::cout << "w1= " << w1 << std::endl;
        std::cout << "a = " << a << std::endl;
        std::cout << "b = " << b << std::endl;
        std::cout << "c = " << c << std::endl;
        std::cout << "x = " << x << std::endl;
        std::cout << "z = " << z << std::endl;
        std::cout << "rho = " << rho << std::endl;
        std::cout << "A = " << A << std::endl;
        std::cout << "B = " << B << std::endl;
    }
    
    return;
}

//---------------------------------------------------------------------------------------
bool DCintegrator(DCparams dcpar, double *H_w2, double *error,
                  double *probability, int *fail)
{
//initialize H_w2 to 0
    *H_w2 = 0.;

//declare CUBA variables    
    int comp, nregions, neval;
    double integral[1], err[1], prob[1];

//Call CUBA bla bla bla
    cubacores(DC_FUN_NUMCORES, DC_FUN_POINTS_PER_CORE);
    
    if(dbg>1)
    {
        cubacores(1 , 10000);
        std::cerr << "Number of cores used set to 1\n";
    }

    if(vrb>1)
    {
        std::cout << std::endl;
        printfineline();

        std::cout << "w2 = " << std::fixed << std::setprecision(12) << dcpar.w2 << std::endl;
    }

    if(dcpar.is_suave)
        {
        int ndim;//number of dimensions of the integral
        if(dcpar.w2 < DC_FUN_W2SOFT)  ndim = 3;
        else ndim = 5;
        
        int NCOMP = 1;//number of components of the integrand. 1 since it's a scalar
        int NVEC = 1;//number of points to be evaluated in a single go by the integrand function. Used to vectorize the code. Not used at the moment, we will see if it might help
        double EPSREL = 1.e-3;//requested relative precision. Let's be conservative.
        double EPSABS = 1.e-15;//requested absolute precision. Let's be conservative.
        int VERBOSE = std::min(std::max(vrb-2,0),3);
        int FLAGS = 0;//too complicate, read CUBA documentation. I think 0 is fine in most cases.
//         int FLAGS = 8;//to save statefile
        int SEED = 0;//0=Sobol, !0=Pseudo-random chosen with FLAGS
        int MINEVAL = 50000;
        int MAXEVAL = 100000000;
        //    int MAXEVAL = 50000;//minimum and maximum amount of evaluations
        int NNEW = 1000;
        int NMIN = 2;
        double FLATNESS = 10.;
//         char STATEFILE[] = "output/teststatefile";
        char STATEFILE[] = "";//don't store internal state
        void *SPIN = NULL;//CUBA takes the trash out like a big boy.
        
        Suave(ndim, NCOMP, Integrand, &dcpar, NVEC,
                EPSREL, EPSABS, VERBOSE | FLAGS, SEED,
                MINEVAL, MAXEVAL, NNEW, NMIN, FLATNESS,
                STATEFILE, SPIN,
                &nregions, &neval, fail, integral, err, prob);
        
        if(*fail)
        {
            printthickline();
            std::cout << " ATTENTION: SUAVE fail detected\n";
            printthickline();
        }

        if(vrb>1)
        {
            printf("SUAVE RESULT:\tnregions %d\tneval %d\tfail %d\n",
                    nregions, neval, *fail);
            printf("SUAVE RESULT:\t%.8f +- %.8f\tp = %.3f\n",
                    (double)integral[0], (double)err[0], (double)prob[0]);
        }
    }
    if(dcpar.is_vegas)
    {
        long long int neval;
        int ndim;//number of dimensions of the integral
        if(dcpar.w2 < DC_FUN_W2SOFT)  ndim = 3;
        else ndim = 5;
        
        int ncomp = 1;//number of components of the integrand. 1 since it's a scalar
        long long int nvec = 1;//number of points to be evaluated in a single go by the integrand function. Used to vectorize the code. Not used at the moment, we will see if it might help
        double epsrel = DC_FUN_EPSREL;//requested relative precision. Let's be conservative.
        double epsabs = DC_FUN_EPSABS;//requested absolute precision. Let's be conservative.
        int verbose = std::min(std::max(vrb-2,0),3);
        int flags = 0;//too complicate, read CUBA documentation. I think 0 is fine in most cases.
        int seed = 0;
        long long int MINEVAL = 100000;
        long long int MAXEVAL = 10000000000;
//         std::cout << MAXEVAL << std::endl;
//         MAXEVAL = 20000000000;
//         std::cout << MAXEVAL << std::endl;
//         exit(1);
        //    int MAXEVAL = 50000;//minimum and maximum amount of evaluations
        long long int nstart = 1000;
        long long int nincrease = 500;
        long long int nbatch = 1000;
        int gridno = 1;
        char STATEFILE[] = "";//don't store internal state
        void *SPIN = NULL;//CUBA takes the trash out like a big boy.

        llVegas(ndim, ncomp, Integrand, &dcpar, nvec,
              epsrel, epsabs, verbose | flags, seed,
              MINEVAL, MAXEVAL, nstart, nincrease, nbatch, gridno,
              STATEFILE, SPIN, &neval, fail, integral, err, prob);
        
        if(*fail)
        {
            printthickline();
            std::cout << " ATTENTION: VEGAS fail detected\n";
            printthickline();
        }

        if(vrb>1)
        {
            printf("VEGAS RESULT:\tnregions %d\tneval %Ld\tfail %d\n",
                    nregions, neval, *fail);
            printf("VEGAS RESULT:\t%.8f +- %.8f\tp = %.3f\n",
                    (double)integral[0], (double)err[0], (double)prob[0]);
        }
    }
    else//default to cuhre
    {
        int ndim;//number of dimensions of the integral
        if(dcpar.w2 < DC_FUN_W2SOFT) ndim = 3;
        else if(dcpar.is_patterson) ndim = 4;
        else ndim = 5;
        
        int ncomp = 1;//number of components of the integrand. 1 since it's a scalar
        int nvec = 1;//number of points to be evaluated in a single go by the integrand function. Used to vectorize the code. Not used at the moment, we will see if it might help
        double epsrel = DC_FUN_EPSREL;//requested relative precision. Let's be conservative.
        double epsabs = DC_FUN_EPSABS;//requested absolute precision. Let's be conservative.
        int verbose = std::min(std::max(vrb-2,0),3);
        int flags = 0;//too complicate, read CUBA documentation. I think 0 is fine in most cases.
        int MINEVAL = 0;
        int MAXEVAL = 100000000;
        //    int MAXEVAL = 50000;//minimum and maximum amount of evaluations
        int KEY = 0;//cuhre cubature rule set to default.
        char STATEFILE[] = "";//don't store internal state
        void *SPIN = NULL;//CUBA takes the trash out like a big boy.

        Cuhre( ndim, ncomp, Integrand, &dcpar, nvec,
                epsrel, epsabs, verbose | flags,
                MINEVAL, MAXEVAL, KEY,
                STATEFILE, SPIN,
                &nregions, &neval, fail, integral, err, prob);
        if(*fail)
        {
            printthickline();
            std::cout << " ATTENTION: CUHRE fail detected\n";
            printthickline();
        }

        if(vrb>1)
        {
            printf("CUHRE RESULT:\tnregions %d\tneval %d\tfail %d\n",
                    nregions, neval, *fail);
            printf("CUHRE RESULT:\t%.8f +- %.8f\tp = %.3f\n",
                    (double)integral[0], (double)err[0], (double)prob[0]);
        }
    }


    *H_w2 = integral[0];
    *error = err[0];
    *probability = prob[0];

    return false;
}

//---------------------------------------------------------------------------------------
std::pair<double, double> w1_mu02_a(const double mue, const DCparams dcp)
{
//Code generated by Mathematica
    double w1 = dcp.eps - dcp.beta*dcp.eps*mue + dcp.w2*dcp.Om0*(-1 - (dcp.beta*dcp.eps*mue + dcp.Om0)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
  dcp.w2*dcp.eps*(-1 - (dcp.beta*mue*(dcp.beta*dcp.eps*mue + dcp.Om0))/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + 
   dcp.beta*sqrt(1 - mue*mue )*sqrt(1 - 
     pow(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )));
    
    double w1p = dcp.beta*dcp.eps*(-1 - (dcp.w2*dcp.beta*dcp.eps*dcp.Om0*(dcp.beta*dcp.eps + mue*dcp.Om0))/pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5) + 
   dcp.w2*(-((mue*sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ))))/sqrt(1 - mue*mue )) - 
    ( dcp.beta*dcp.beta *dcp.eps*dcp.eps*sqrt(1 - mue*mue )*(dcp.beta*dcp.eps*mue + dcp.Om0)*(dcp.beta*dcp.eps + mue*dcp.Om0))/
     (sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2)) + 
    (dcp.beta*dcp.eps*mue*dcp.Om0*(dcp.beta*dcp.eps*mue + dcp.Om0))/pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5) - (dcp.beta*dcp.eps*mue)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) - 
    (dcp.beta*dcp.eps*mue + dcp.Om0)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )));
    
    double w1pp = 0.;
    
    return std::make_pair(w1, w1p);

//     std::cout << -((dcp.w2*dcp.beta*dcp.eps*(2*Power(dcp.beta,5)*Power(dcp.eps,5)*sqrt(1 - mue*mue ) + 2*pow(dcp.Om0,4)*sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*
//      sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + 2*Power(dcp.beta,4)*Power(dcp.eps,4)*
//      (2*mue*sqrt(1 - mue*mue )*dcp.Om0 + sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*
//        sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
//      Power(dcp.beta,3)*Power(dcp.eps,3)*mue*dcp.Om0*(3*mue*sqrt(1 - mue*mue )*dcp.Om0 + 
//       4*sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
//      dcp.beta*dcp.eps*Power(dcp.Om0,3)*(sqrt(1 - mue*mue )*dcp.Om0 + 4*mue*sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*
//        sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
//      dcp.beta*dcp.beta *dcp.eps*dcp.eps* dcp.Om0*dcp.Om0 *(2*mue*sqrt(1 - mue*mue )*dcp.Om0 + 
//       sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + 
//       3* mue*mue *sqrt(-(( dcp.beta*dcp.beta *dcp.eps*dcp.eps*(-1 + mue*mue ))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))*
//        sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ))))/(sqrt(1 - mue*mue )*Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2.5)))


}

//---------------------------------------------------------------------------------------
std::pair<double, double> w1_mu02_b(const double mue, const DCparams dcp)
{
//Code generated by Mathematica
    double w1 = dcp.eps - dcp.beta*dcp.eps*mue + dcp.w2*dcp.Om0*(-1 + (dcp.beta*dcp.eps*mue + dcp.Om0)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
  dcp.w2*dcp.eps*(-1 + (dcp.beta*mue*(dcp.beta*dcp.eps*mue + dcp.Om0))/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + 
   dcp.beta*sqrt(1 - mue*mue )*sqrt(1 - 
     pow(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )));
    
    double w1p = -(dcp.beta*dcp.eps) + dcp.w2*dcp.Om0*(-((dcp.beta*dcp.eps*dcp.Om0*(dcp.beta*dcp.eps*mue + dcp.Om0))/pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5)) + (dcp.beta*dcp.eps)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )) + 
  dcp.w2*dcp.eps*(-(( dcp.beta*dcp.beta *dcp.eps*mue*dcp.Om0*(dcp.beta*dcp.eps*mue + dcp.Om0))/pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5)) + 
   ( dcp.beta*dcp.beta *dcp.eps*mue)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + (dcp.beta*(dcp.beta*dcp.eps*mue + dcp.Om0))/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) + 
   (dcp.beta*sqrt(1 - mue*mue )*((2*dcp.beta*dcp.eps*dcp.Om0*pow(dcp.beta*dcp.eps*mue + dcp.Om0,2))/pow( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2) - 
      (2*dcp.beta*dcp.eps*(dcp.beta*dcp.eps*mue + dcp.Om0))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/(2.*sqrt(1 - pow(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ))) - 
   (dcp.beta*mue*sqrt(1 - pow(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/sqrt(1 - mue*mue ));
    
    double w1pp = 0.;
    
    return std::make_pair(w1, w1p);

// dcp.w2*dcp.Om0*((3* dcp.beta*dcp.beta *dcp.eps*dcp.eps* dcp.Om0*dcp.Om0 *(dcp.beta*dcp.eps*mue + dcp.Om0))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2.5) - 
//    (2* dcp.beta*dcp.beta *dcp.eps*dcp.eps*dcp.Om0)/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5)) + 
//   dcp.w2*dcp.eps*((3*Power(dcp.beta,3)*dcp.eps*dcp.eps*mue* dcp.Om0*dcp.Om0 *(dcp.beta*dcp.eps*mue + dcp.Om0))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2.5) - 
//    (2*Power(dcp.beta,3)*dcp.eps*dcp.eps*mue*dcp.Om0)/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5) - 
//    (2* dcp.beta*dcp.beta *dcp.eps*dcp.Om0*(dcp.beta*dcp.eps*mue + dcp.Om0))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,1.5) + (2* dcp.beta*dcp.beta *dcp.eps)/sqrt( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ) - 
//    (dcp.beta*sqrt(1 - mue*mue )*Power((2*dcp.beta*dcp.eps*dcp.Om0*Power(dcp.beta*dcp.eps*mue + dcp.Om0,2))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2) - 
//       (2*dcp.beta*dcp.eps*(dcp.beta*dcp.eps*mue + dcp.Om0))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ),2))/
//     (4.*Power(1 - Power(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ),1.5)) + 
//    (dcp.beta*sqrt(1 - mue*mue )*((-8* dcp.beta*dcp.beta *dcp.eps*dcp.eps* dcp.Om0*dcp.Om0 *Power(dcp.beta*dcp.eps*mue + dcp.Om0,2))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,3) + 
//       (8* dcp.beta*dcp.beta *dcp.eps*dcp.eps*dcp.Om0*(dcp.beta*dcp.eps*mue + dcp.Om0))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2) - 
//       (2* dcp.beta*dcp.beta *dcp.eps*dcp.eps)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/(2.*sqrt(1 - Power(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))\
//     - (dcp.beta*mue*((2*dcp.beta*dcp.eps*dcp.Om0*Power(dcp.beta*dcp.eps*mue + dcp.Om0,2))/Power( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ,2) - 
//       (2*dcp.beta*dcp.eps*(dcp.beta*dcp.eps*mue + dcp.Om0))/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/
//     (sqrt(1 - mue*mue )*sqrt(1 - Power(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 ))) - 
//    (dcp.beta* mue*mue *sqrt(1 - Power(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/Power(1 - mue*mue ,1.5) - 
//    (dcp.beta*sqrt(1 - Power(dcp.beta*dcp.eps*mue + dcp.Om0,2)/( dcp.beta*dcp.beta *dcp.eps*dcp.eps + 2*dcp.beta*dcp.eps*mue*dcp.Om0 + dcp.Om0*dcp.Om0 )))/sqrt(1 - mue*mue ))
}

//---------------------------------------------------------------------------------------
double w1_mu02_a(const double phie, const DCparams dcp, const double mue)
{
//Code generated by Mathematica
    double w1 = (-(dcp.w2*dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
          Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2))) - 
     dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
     dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
        Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - 
     dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - 
     dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
        Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) + dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
      sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
            Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
        (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
          Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))/
   sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
     Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4));
    
//     double w1p = -((-(dcp.w2*dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//               Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2))) - 
//          dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//             Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
//          dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.eps*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.beta*dcp.eps*mue*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.Om0*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) + dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//           sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                 Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//             2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*
//        (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//     (2.*Power(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//         Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4),1.5)) + (-((dcp.w2*Power(dcp.beta,3)*dcp.eps*mue*(-1 + Power(mue,2))*
//            (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie))/
//          sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//            Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2))) - 
//       (dcp.w2*Power(dcp.beta,2)*(-1 + Power(mue,2))*dcp.Om0*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie))/
//        sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//          Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) - 
//       dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*
//            (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//          (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//          2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))*sin(phie) + 
//       (dcp.eps*(4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.w2*dcp.eps*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.beta*dcp.eps*mue*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.w2*dcp.Om0*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) + (dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//          sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//            (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//              Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*(4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 
//            4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) + (dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//          sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))*((-2*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - (2*Power(dcp.beta,2)*(-1 + Power(mue,2))*cos(phie)*
//               (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2))*sin(phie))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - (Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*
//               (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2))*
//               (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))
//              /Power(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//               2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4),2)))/
//        (2.*sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//            (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//              Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))))/
//     sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//       Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))

    return w1;
}

//---------------------------------------------------------------------------------------
double w1_mu02_b(double phie, const DCparams dcp, const double mue)
{
//Code generated by Mathematica
    double w1 = (dcp.w2*dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
     dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
     dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
        Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - 
     dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - 
     dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
        Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) + dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
      sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
            Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
        (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
          Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
        2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))/
   sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
     Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4));
    
//     double w1p = -((dcp.w2*dcp.beta*dcp.eps*mue*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//             Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
//          dcp.w2*dcp.Om0*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//             Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
//          dcp.eps*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.eps*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.beta*dcp.eps*mue*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - dcp.w2*dcp.Om0*
//           sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//             Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) + dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//           sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                 Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//             2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*
//        (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//     (2.*Power(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//         Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4),1.5)) + ((dcp.w2*Power(dcp.beta,3)*dcp.eps*mue*(-1 + Power(mue,2))*
//          (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie))/
//        sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//          Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) + 
//       (dcp.w2*Power(dcp.beta,2)*(-1 + Power(mue,2))*dcp.Om0*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie))/
//        sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//          Power(dcp.beta,2)*(-1 + Power(mue,2))*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 + Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2)) - 
//       dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*
//            (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//          (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//          2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))*sin(phie) + 
//       (dcp.eps*(4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.w2*dcp.eps*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.beta*dcp.eps*mue*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) - (dcp.w2*dcp.Om0*
//          (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) + (dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//          sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//            (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//              Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))*(4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 
//            4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))/
//        (2.*sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))) + (dcp.w2*dcp.beta*dcp.eps*sqrt(1 - Power(mue,2))*cos(phie)*
//          sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//            Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4))*((-2*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - (2*Power(dcp.beta,2)*(-1 + Power(mue,2))*cos(phie)*
//               (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2))*sin(phie))/
//             (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//               Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)) - (Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*
//               (2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2))*
//               (4*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*cos(phie)*sin(phie) - 4*Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),3)*sin(phie)))
//              /Power(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 
//               2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4),2)))/
//        (2.*sqrt((Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)*(2*dcp.beta*sqrt(1 - Power(dcp.beta,2))*mue*dcp.Om0 - Power(dcp.Om0,2) + Power(dcp.beta,2)*(-Power(mue,2) + Power(dcp.Om0,2)) + 
//                Power(dcp.beta,2)*(-1 + Power(mue,2))*Power(cos(phie),2)))/
//            (Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//              Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4)))))/
//     sqrt(Power(Power(dcp.Om0,2) - Power(dcp.beta,2)*(Power(mue,2) + Power(dcp.Om0,2)),2) - 2*Power(dcp.beta,2)*(-1 + Power(mue,2))*(Power(dcp.Om0,2) + Power(dcp.beta,2)*(Power(mue,2) - Power(dcp.Om0,2)))*Power(cos(phie),2) + 
//       Power(dcp.beta,4)*Power(-1 + Power(mue,2),2)*Power(cos(phie),4));
    
    return w1;
}

//---------------------------------------------------------------------------------------
bool find_mue_limit(const DCparams dcp, double mue_pos, double &mue_neg)
{
    //Newton-Rapson + bracketing in disguise
    
    double proposed_mue = mue_neg;
    
    std::pair<double, double> w1_a, w1_b;
    
    for(int i=0; i<DC_FUN_MAXITERATIONS; i++)
    {
        if(dbg>7)
        {
            std::cout << "i= " << i << "\tproposed_mue= " << proposed_mue;
        }
        w1_a = w1_mu02_a(proposed_mue, dcp);
        w1_b = w1_mu02_b(proposed_mue, dcp);
        
        if(w1_a.first >= 0. || w1_b.first >= 0.)//move positive braket
        {
            mue_pos = proposed_mue;
            if(dbg>7)
            {
                std::cout << "\tmue_pos updated = " << mue_pos << std::endl;
            }
        }
        else//move negative braket
        {
            mue_neg = proposed_mue;
            if(dbg>7)
            {
                std::cout << "\tmue_neg updated = " << mue_neg << std::endl;
            }
        }
        
        double test_1 = proposed_mue - w1_a.first/w1_a.second;
        double test_2 = proposed_mue - w1_b.first/w1_b.second;
        
        if(dbg>7)
        {
            std::cout << "test1 " << test_1 << "\ttest_2 " << test_2 << std::endl;
        }
    
        if(std::min(mue_neg, mue_pos) < test_1 && test_1 < std::max(mue_neg, mue_pos))
        {
            if(std::min(mue_neg, mue_pos) < test_2 && test_2 < std::max(mue_neg, mue_pos))
            {
                proposed_mue = (mue_neg < mue_pos) ?
                                std::min(test_1, test_2) :
                                std::max(test_1, test_2);
            }
            else
            {
                proposed_mue = test_1;
            }
        }
        else
        {
            if(std::min(mue_neg, mue_pos) < test_2 && test_2 < std::max(mue_neg, mue_pos))
            {
                proposed_mue = test_2;
            }
            else
            {
                proposed_mue = 0.5*(mue_neg + mue_pos);
            }
        }
        
        if(dbg>7)
        {
            std::cout << std::min(mue_neg, mue_pos) << "\t" << proposed_mue << "\t" << std::max(mue_neg, mue_pos) << "\n";
        }
        
        if(fabs(mue_neg - mue_pos) <= DC_FUN_TOLERANCE) break;
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
bool find_mue_braket(const DCparams dcp, double &mue_l, double &mue_r)
{  
    std::pair<double, double> w1_a_m, w1_b_m;

//     w1_a_l = w1_mu02_a(mue_l, dcp);
//     w1_b_l = w1_mu02_b(mue_l, dcp);
//     w1_a_r = w1_mu02_a(mue_r, dcp);
//     w1_b_r = w1_mu02_b(mue_r, dcp);
    
    double mue_m_a, mue_m_b;
    double mue_l_a = mue_l, mue_l_b = mue_l;
    double mue_r_a = mue_r, mue_r_b = mue_r;
    
    int counter;
    
    for(counter = 0; counter < 10; counter ++)
    {
        mue_m_a = 0.5*(mue_l_a + mue_r_a);
        mue_m_b = 0.5*(mue_l_b + mue_r_b);
        
        w1_a_m = w1_mu02_a(mue_m_a, dcp);
        w1_b_m = w1_mu02_b(mue_m_b, dcp);
        
        if(w1_a_m.first > 0.)
        {
            mue_l = mue_l_a;
            mue_r = mue_r_a;
            
            break;
        }
        else if(w1_b_m.first > 0.)
        {
            mue_l = mue_l_b;
            mue_r = mue_r_b;
            
            mue_m_a = mue_m_b;
            
            break;
        }
        
        if(w1_a_m.second > 0.) mue_l_a = mue_m_a;
        else mue_r_a = mue_m_a;
        
        if(w1_b_m.second > 0.) mue_l_b = mue_m_b;
        else mue_r_b = mue_m_b;
    }
        
    if(counter > 10)
    {
        std::cerr << "too many iterations\nw2= " << dcp.w2 << std::endl;
        return true;
    }    
    
    if(dbg>7)
    {
        std::cout << "----left----\n";
    }
    if(find_mue_limit(dcp, mue_m_a, mue_l))
    {
        std::cerr << "find_mue_limit left failed\n";
        return true;
    }
    if(dbg>7)
    {
        std::cout << "\n----right----\n";
    }
    if(find_mue_limit(dcp, mue_m_a, mue_r))
    {
        std::cerr << "find_mue_limit right failed\n";
        return true;
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
double DCint_ExternalInt_forwarder(double mu02, void* context)
{
    return static_cast<DCintegrand*>(context)->set_integrand_ExternalIntegrator(mu02);
}

//----------------------------------------------------------------------------------------
std::pair<double, double> w1limits_forwarder_pair(double w1var, void* context)
{
     std::pair<double, double> temp = static_cast<DCintegrand*>(context)->Discriminant_w1_lim(w1var);
     temp.first = -temp.first;
     temp.second = -temp.second;
     return temp;
}

//----------------------------------------------------------------------------------------
double w1limits_forwarder_double(double w1var, void* context)
{
    double a= static_cast<DCintegrand*>(context)->Discriminant_w1_lim(w1var).first;
//I add a minus cause zbrak_failsafe searches minima, while we want the maximum
    return -a;
}

//----------------------------------------------------------------------------------------
bool find_phie_limit(const DCparams dcp, const double mue, double &phie_neg, double phie_neg_val)
{
    //Brent algorithm in disguise
    
    double a = 0., fa = std::max(w1_mu02_a(0., dcp, mue), w1_mu02_b(0., dcp, mue));
    double b = phie_neg, fb = phie_neg_val;
    
    if(dbg>7)
    {
        std::cout << "\t" << a << "\t\t\t" << b << "\n";
    }

    if(fa*fb >=0.)
    {
        std::cerr << "Function not bracketed\n";
        return true;
    }
    
    if(fabs(fa) < fabs(fb))
    {
        double temp = a;
        a = b;
        b = temp;
        
        temp = fa;
        fa = fb;
        fb = temp;
    }
    
    double c = a, fc = fa;
    double d;
    
    bool flag = true;
    
    for(int i=0; i<DC_FUN_MAXITERATIONS; i++)
    {
        double s, fs;
        
        if(fa!=fc && fb!=fc) //inverse quadratic interpolation
        {
            s =    a*fb*fc/(fa-fb)/(fa-fc)
                + fa* b*fc/(fb-fa)/(fb-fc)
                + fa*fb* c/(fc-fa)/(fc-fb);
            if(dbg>7)
            {
                std::cout << "\t inv quad " << s << " " << a << " " << b << " " << c << " " << fa << " " << fb << " " << fc <<"\n";
            }
        }
        else //secant
        {
            s = b - fb*(b-a)/(fb-fa);
            if(dbg>7)
            {
                std::cout << "\t secant " << s << "\n";
            }
        }
        
        if(    (s < std::min(b, (3.*a + b)/4.) || std::max(b, (3.*a + b)/4.) < s)
            || (flag && fabs(s-b)>=0.5*fabs(b-c))
            || (!flag && fabs(s-b)>=0.5*fabs(c-d))
            || (flag && fabs(b-c)<DC_FUN_TOLERANCE)
            || (!flag && fabs(c-d)<DC_FUN_TOLERANCE)
        )//fall back to bisection if the step is too small
        {
            s = 0.5*(a+b);
            flag = true;
            if(dbg>7)
            {
                std::cout << "\t bisection " << s << "\n";
            }
        }
        else
        {
            flag = false;
        }
        
        fs = std::max(w1_mu02_a(s, dcp, mue), w1_mu02_b(s, dcp, mue));
        
        if(fs == 0.)
        {
            phie_neg = s + DC_FUN_TOLERANCE*0.5;
            return false;
        }
        
        d = c;
        c = b;
        fc = fb;
        
        if(dbg>7)
        {
            std::cout << "\t" << a << "\t" << s << "\t" << b << "\n\n";
        }
        
        if(fa*fs < 0.) //[a,s] bracket the solution
        {
            b = s;
            fb = fs;
        }
        else
        {
            a = s;
            fa = fs;
        }
        
        if(fabs(a-b)<DC_FUN_TOLERANCE)
        {
            if(fa<0.)
            {
                phie_neg = a;
            }
            else
            {
                phie_neg = b;
            }
            return false;
        }
        
        if(fabs(fa) < fabs(fb))
        {
            double temp = a;
            a = b;
            b = temp;
            
            temp = fa;
            fa = fb;
            fb = temp;
        }
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
void DCintegrand::set_XGOmegas_w2()
{
    XGOmegas_w2 = 
    (-2*Power(dcp.Om0,2)*(2*Power(alpha_e0,2)*Power(alpha_e1,3)*Power(dcp.eps,5) + Power(alpha_01,3)*dcp.Om0 + 2*alpha_01*alpha_e0*Power(alpha_e1,2)*Power(dcp.eps,3)*(-1 + alpha_e0*dcp.eps*dcp.Om0) + Power(alpha_01,2)*alpha_e1*dcp.eps*Power(-1 + alpha_e0*dcp.eps*dcp.Om0,2))*
     (Power(alpha_12,2)*Power(alpha_e0,2)*Power(dcp.eps,2) - 2*alpha_12*alpha_e0*dcp.eps*(alpha_02*alpha_e1*dcp.eps + alpha_01*alpha_02*dcp.Om0 - alpha_01*alpha_e0*alpha_e2*Power(dcp.eps,2)*dcp.Om0) + 
       (alpha_e1*dcp.eps + alpha_01*dcp.Om0)*(-2*alpha_01*alpha_e0*Power(alpha_e2,2)*Power(dcp.eps,3) - 2*alpha_01*alpha_02*alpha_e0*alpha_e2*Power(dcp.eps,2)*dcp.Om0 + Power(alpha_02,2)*(alpha_e1*dcp.eps + alpha_01*dcp.Om0))))/
   (alpha_e0*Power(alpha_e1,2)*Power(alpha_e2,2)*Power(dcp.eps,6)*Power(alpha_e1*dcp.eps + alpha_01*dcp.Om0,3)*Power(alpha_e1*dcp.eps*(alpha_e2*dcp.eps + alpha_02*dcp.Om0) + dcp.Om0*(-(alpha_12*alpha_e0*dcp.eps) + alpha_01*alpha_e2*dcp.eps + alpha_01*alpha_02*dcp.Om0),2)*dcp.Om0*dcp.w2);
    
    if(dbg>6)
    {
        std::cout << "---\nXGOmegas_w2 here:"
                  << "  w1= " << w1 << "\n  w2= " << dcp.w2 
                  << "\n  Om0= " << dcp.Om0 
                  << "\n  XGOmegas_w2= " << XGOmegas_w2 << "\n---\n";
    }
    return;
}

//----------------------------------------------------------------------------------------
void DCintegrand::set_XGOmegas_w2_3int()
{
    long double w1 = alpha_e0 / (alpha_e1 + alpha_01*dcp.Om0/dcp.eps);
    
    long double Delta0 = 1.L + alpha_e0 * dcp.eps * dcp.Om0
                             - alpha_e1 * dcp.eps * dcp.Om0 * w1;
    
    Delta0 = Delta0 < 1.L? 1 : Delta0;                             
                             
    long double Delta = dcp.eps + dcp.Om0 - dcp.Om0*w1;
                   
    long double XGO_gamma1 = 
          (2*w1)/(alpha_e1*Power(dcp.eps,2)) 
        + (2*Power(w1,3)*alpha_e1)/(Power(alpha_e0,2)*Power(dcp.eps,2)) 
        + (2*Power(w1,2))/(Power(alpha_e0,3)*Power(dcp.eps,4)*Power(dcp.Om0,2)) 
        + 2/(alpha_e0*Power(alpha_e1,2)*Power(dcp.eps,4)*Power(dcp.Om0,2)) 
        - (4*w1)/(Power(alpha_e0,2)*alpha_e1*Power(dcp.eps,4)*Power(dcp.Om0,2)) 
        + (4*Power(w1,2))/(Power(alpha_e0,2)*Power(dcp.eps,3)*dcp.Om0) 
        - (4*w1)/(alpha_e0*alpha_e1*Power(dcp.eps,3)*dcp.Om0);
    
    long double XGO_gamma2 = Delta0 < 1.01? //if Delta0 is small enough we use the taylor series
    8*M_PI*(
        2.L/3.L *(Delta0-1.L) - 0.2L*Power(Delta0-1.L,2) + 8.L/105.L*Power(Delta0-1.L,3)
    )
    :   8*M_PI*(
            - 1. 
            + Delta0/sqrt(-1 + Power(Delta0,2))
                *log(
//                     -(
//                         dcp.beta*dcp.eps + (Delta0 + sqrt(-1.L + Power(Delta0,2)))
//                                             *(Delta - (1.L + dcp.beta)*Delta0*dcp.eps)
//                     )/(
//                         dcp.beta*dcp.eps + (-Delta0 + sqrt(-1.L + Power(Delta0,2)))
//                                             *(Delta + (-1.L + dcp.beta)*Delta0*dcp.eps)
                    
//                     sqrt(Power(Delta0,2) - 1.L) + Delta0

                    1 + (alpha_01*alpha_e0*dcp.eps*Power(dcp.Om0,2))/(alpha_e1*dcp.eps + alpha_01*dcp.Om0) + sqrt((alpha_01*alpha_e0*dcp.eps*Power(dcp.Om0,2)*(2*alpha_e1*dcp.eps + alpha_01*dcp.Om0*(2 + alpha_e0*dcp.eps*dcp.Om0)))/Power(alpha_e1*dcp.eps + alpha_01*dcp.Om0,2))                    
                )
        );
        
    XGOmegas_w2 = XGO_gamma1 * XGO_gamma2 / dcp.w2/ dcp.Om0;
    
    if(XGOmegas_w2 < 0.)
    {
         XGOmegas_w2=0.;
//         std::stringstream mess;
//         
//         mess << "XGOmegas_w2 < 0.";
//         mess << "\nw1 = " << w1;
//         mess << "\n" << alpha_e0 << "\n" <<  dcp.eps << "\n" << alpha_e1 << "\n" << alpha_01 << "\n" << dcp.Om0 << "\n" << alpha_e0 / (alpha_e1 + alpha_01*dcp.Om0/dcp.eps);
//         
//         printerror(mess.str());
//         exit(1);
    }
    
    if(XGOmegas_w2 != XGOmegas_w2)
    {
        std::stringstream mess;
        
        mess << "XGOmegas_w2 is nan";
        mess << "\nw1 = " << w1;
        mess << "\n" << alpha_e0 << "\n" <<  dcp.eps << "\n" << alpha_e1 << "\n" << alpha_01 << "\n" << dcp.Om0 << "\n" << alpha_e0 / (alpha_e1 + alpha_01*dcp.Om0/dcp.eps)
                          << "\n  XGO_gamma1= " << XGO_gamma1 << ", XGO_gamma2= " << XGO_gamma2
                  << "\n  w1= " << w1 << "\n  w2= " << dcp.w2 
                  << "\nD= " << Delta << ", D0 = " << Delta0 
                  << "\n  Om0= " << dcp.Om0 << ", eps= " <<  dcp.eps
                  << "\n" << alpha_e0  << "\t" << alpha_e1 << "\t" << alpha_01
                  << "\n" << 1 + (alpha_01*alpha_e0*dcp.eps*Power(dcp.Om0,2))/(alpha_e1*dcp.eps + alpha_01*dcp.Om0) + sqrt((alpha_01*alpha_e0*dcp.eps*Power(dcp.Om0,2)*(2*alpha_e1*dcp.eps + alpha_01*dcp.Om0*(2 + alpha_e0*dcp.eps*dcp.Om0)))/Power(alpha_e1*dcp.eps + alpha_01*dcp.Om0,2))     
                  << "\n  XGOmegas_w2= " << XGOmegas_w2 << "\n---\n";
        
        
        printerror(mess.str());
        exit(1);
    }
    
    if(dbg>6)
    {
        std::cout << "---\nXGOmegas_w2 here:"
                  << "  XGO_gamma1= " << XGO_gamma1 << ", XGO_gamma2= " << XGO_gamma2
                  << "\n  w1= " << w1 << "\n  w2= " << dcp.w2 
                  << "\nD= " << Delta << ", D0 = " << Delta0 
                  << "\n  Om0= " << dcp.Om0 << ", eps= " <<  dcp.eps
                  << "\n" << alpha_e0  << "\t" << alpha_e1 << "\t" << alpha_01
                  << "\n  XGOmegas_w2= " << XGOmegas_w2 << "\n---\n";
    }
    return;
}

//----------------------------------------------------------------------------------------
void DCintegrand::set_XGOmegas_w1()
{
    double aa = dcp.Om0*dcp.w2/(dcp.eps*dcp.Om0*dcp.Om0*w1);
    
    double bb =
    1./(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2);
    
    XGOmegas_w1_dbg_A =
    8/(alpha_e1*dcp.eps*(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2));
    
    XGOmegas_w1_dbg_B =
    - 2*(-(alpha_e0*dcp.eps*dcp.Om0) + alpha_e2*dcp.eps*dcp.Om0*dcp.w2)*(1/(Power(alpha_e1,2)*Power(dcp.eps,2)) + Power(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2,-2));
    
    XGOmegas_w1_dbg_C =
    -(2*(-2 - alpha_e0*dcp.eps*dcp.Om0 + alpha_e2*dcp.eps*dcp.Om0*dcp.w2)*(-3 - (alpha_01*dcp.Om0)/(alpha_e1*dcp.eps) - (alpha_e2*dcp.eps)/(alpha_e2*dcp.eps + alpha_02*dcp.Om0) + (alpha_12*dcp.Om0*dcp.w2)/(alpha_e1*dcp.eps) + (alpha_e0*dcp.eps)/(-(alpha_e0*dcp.eps) + alpha_02*dcp.Om0*dcp.w2) - (alpha_e1*dcp.eps)/(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2) + 
            (alpha_02*(-(alpha_e0*dcp.Om0) + alpha_e2*dcp.Om0*dcp.w2))/(alpha_e0*alpha_e2*dcp.eps)))/(alpha_e1*dcp.eps*(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2));
            
    XGOmegas_w1_dbg_D =  
    2*((alpha_e0*dcp.Om0 - alpha_e2*dcp.Om0*dcp.w2)/(alpha_e0*alpha_e1*alpha_e2*Power(dcp.eps,2)*dcp.Om0*dcp.Om0*dcp.w2 + alpha_01*alpha_e0*alpha_e2*dcp.eps*Power(dcp.Om0,2)*dcp.Om0*dcp.w2 - alpha_12*alpha_e0*alpha_e2*dcp.eps*dcp.Om0*Power(dcp.Om0*dcp.w2,2)) + 
          (2 - alpha_e0*dcp.eps*dcp.Om0 + alpha_e2*dcp.eps*dcp.Om0*dcp.w2)*(1/(alpha_e1*dcp.eps) + 1/(-(alpha_e1*dcp.eps) - alpha_01*dcp.Om0 + alpha_12*dcp.Om0*dcp.w2)) - (1/(alpha_e0*dcp.eps*dcp.Om0 - alpha_02*dcp.Om0*dcp.Om0*dcp.w2) - 1/(alpha_e2*dcp.eps*dcp.Om0*dcp.w2 + alpha_02*dcp.Om0*dcp.Om0*dcp.w2))/(alpha_e1*dcp.eps))*
        (-((alpha_e0*dcp.Om0 - alpha_e2*dcp.Om0*dcp.w2)/(alpha_e0*alpha_e1*alpha_e2*Power(dcp.eps,2)*dcp.Om0*dcp.Om0*dcp.w2 + alpha_01*alpha_e0*alpha_e2*dcp.eps*Power(dcp.Om0,2)*dcp.Om0*dcp.w2 - alpha_12*alpha_e0*alpha_e2*dcp.eps*dcp.Om0*Power(dcp.Om0*dcp.w2,2))) + 
          (1/(alpha_e0*dcp.eps*dcp.Om0 - alpha_02*dcp.Om0*dcp.Om0*dcp.w2) - 1/(alpha_e2*dcp.eps*dcp.Om0*dcp.w2 + alpha_02*dcp.Om0*dcp.Om0*dcp.w2))/(alpha_e1*dcp.eps));
        
    XGOmegas_w1_dbg_E =
    -(4*(-(alpha_e0*dcp.eps*dcp.Om0) + alpha_e2*dcp.eps*dcp.Om0*dcp.w2)*(Power(alpha_e0*dcp.eps*dcp.Om0 - alpha_e2*dcp.eps*dcp.Om0*dcp.w2,2)*(1 + Power(alpha_e0,2)*Power(dcp.eps,2)*Power(dcp.Om0,2) - alpha_02*alpha_e0*dcp.eps*Power(dcp.Om0,2)*dcp.Om0*dcp.w2 + Power(alpha_e2,2)*Power(dcp.eps,2)*Power(dcp.Om0*dcp.w2,2) + 
               alpha_02*alpha_e2*dcp.eps*dcp.Om0*Power(dcp.Om0*dcp.w2,2)) - 2*dcp.eps*(Power(alpha_e0,2)*dcp.eps*Power(dcp.Om0,2) - alpha_02*alpha_e0*Power(dcp.Om0,2)*dcp.Om0*dcp.w2 + alpha_e2*(alpha_e2*dcp.eps + alpha_02*dcp.Om0)*Power(dcp.Om0*dcp.w2,2)) - 
            dcp.Om0*dcp.Om0*dcp.w2*(-(alpha_e0*dcp.eps*(2*alpha_e2*dcp.eps + alpha_02*dcp.Om0)) + alpha_02*(alpha_e2*dcp.eps + alpha_02*dcp.Om0)*dcp.Om0*dcp.w2)*
             (2 + ((1 + alpha_e0*dcp.eps*dcp.Om0 - alpha_e2*dcp.eps*dcp.Om0*dcp.w2)*(Power(alpha_e0,2)*dcp.eps*Power(dcp.Om0,2) - alpha_02*alpha_e0*Power(dcp.Om0,2)*dcp.Om0*dcp.w2 + alpha_e2*(alpha_e2*dcp.eps + alpha_02*dcp.Om0)*Power(dcp.Om0*dcp.w2,2)))/(alpha_e0*dcp.Om0 - alpha_e2*dcp.Om0*dcp.w2))))/
        (alpha_e0*alpha_e1*alpha_e2*Power(dcp.eps,3)*Power(dcp.Om0,2)*(alpha_e2*dcp.eps + alpha_02*dcp.Om0)*Power(dcp.Om0*dcp.w2,2)*(alpha_e0*dcp.eps - alpha_02*dcp.Om0*dcp.w2)*(alpha_e1*dcp.eps + alpha_01*dcp.Om0 - alpha_12*dcp.Om0*dcp.w2));
    
        double cc = XGOmegas_w1_dbg_A + XGOmegas_w1_dbg_B
                     + XGOmegas_w1_dbg_C + XGOmegas_w1_dbg_D + XGOmegas_w1_dbg_E;
    
        XGOmegas_w1 = aa * bb * cc;
        
    if(dbg>6)
    {
        std::cout << "---\nXGOmegas_w1 here:"
                  << "  w1= " << w1 << "\n  w2= " << dcp.w2 
                  << "\n  Om0= " << dcp.Om0 
                  << "\n  XGOmegas_w1= " << XGOmegas_w1 << "\n---\n";
    }
    return;
}

//----------------------------------------------------------------------------------------
std::pair<double, double> DCintegrand::Discriminant_w1_lim(double w1)
{
    double c[5];
    
//Code generated with Mathematica    
    c[0]= (Power(dcp.w2,2)*Power(dcp.beta,2)*Power(dcp.eps,3)*(-1 + Power(cst.mu_e0,2))*Power(dcp.Om0,4)*Power(cos(cst.phie),2)*(-(dcp.eps*(dcp.w2*(4 - 4*dcp.beta*cst.mu_e0) - 2*Power(-1 + dcp.beta*cst.mu_e0,2) + Power(dcp.w2,2)*(-2 + Power(dcp.beta,2)*(1 + Power(cst.mu_e0,2))))) - 4*(-1 + dcp.w2)*dcp.w2*(-1 + dcp.beta*cst.mu_e0)*dcp.Om0 + 
       Power(dcp.w2,2)*Power(dcp.beta,2)*dcp.eps*(-1 + Power(cst.mu_e0,2))*cos(2*cst.phie)))/2.;
    
    c[1]= Power(dcp.w2,2)*dcp.beta*Power(dcp.eps,2)*Power(dcp.Om0,4)*cos(cst.phie)*(-(sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(Power(dcp.beta,3)*Power(dcp.eps,2)*cst.mu_e0*(-1 + Power(cst.mu_e0,2)) + 4*(-1 + dcp.w2)*dcp.beta*cst.mu_e0*dcp.Om0*(-dcp.eps + dcp.w2*dcp.Om0) - 2*(-1 + dcp.w2)*dcp.Om0*((-1 + dcp.w2)*dcp.eps + 2*dcp.w2*dcp.Om0) + 
          Power(dcp.beta,2)*dcp.eps*((-1 + dcp.w2)*dcp.eps*(-1 + Power(cst.mu_e0,2)) + (2*Power(dcp.w2,2) - 2*Power(cst.mu_e0,2) + dcp.w2*(-1 + Power(cst.mu_e0,2)))*dcp.Om0))*cos(cst.phi1)) - 
     dcp.beta*(-1 + Power(cst.mu_e0,2))*(dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.w2 + dcp.beta*cst.mu_e0) - (-1 + dcp.w2)*dcp.w2*dcp.Om0)*cos(cst.phi1 - 2*cst.phie) + 
        2*(Power(dcp.eps,2)*(-1 + dcp.w2 + dcp.beta*cst.mu_e0)*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + dcp.eps*((-1 + cst.mu_01)*(-1 + dcp.beta*cst.mu_e0) + Power(dcp.w2,2)*(1 - dcp.beta*cst.mu_01*cst.mu_e0) + dcp.w2*(-3 + cst.mu_01 + dcp.beta*cst.mu_e0 + dcp.beta*cst.mu_01*cst.mu_e0))*dcp.Om0 + dcp.w2*(-1 + dcp.w2 + cst.mu_01 - dcp.w2*cst.mu_01)*Power(dcp.Om0,2))*cos(cst.phie) - 
        Power(dcp.w2,2)*dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*dcp.Om0*cos(cst.phi1 + 2*cst.phie)));
    
    c[2]= Power(dcp.w2,2)*dcp.eps*Power(dcp.Om0,4)*(-4*dcp.beta*dcp.Om0*cos(cst.phi1)*(sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(Power(dcp.eps,2)*(-1 + dcp.w2 + dcp.beta*cst.mu_e0)*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + dcp.eps*((-1 + cst.mu_01)*(-1 + dcp.beta*cst.mu_e0) + Power(dcp.w2,2)*(1 - dcp.beta*cst.mu_01*cst.mu_e0) + dcp.w2*(-3 + cst.mu_01 + dcp.beta*cst.mu_e0 + dcp.beta*cst.mu_01*cst.mu_e0))*dcp.Om0 + 
           dcp.w2*(-1 + dcp.w2 + cst.mu_01 - dcp.w2*cst.mu_01)*Power(dcp.Om0,2)) + dcp.beta*dcp.eps*(-1 + Power(cst.mu_01,2))*(-1 + Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.w2 + dcp.beta*cst.mu_e0) + dcp.w2*dcp.Om0)*cos(cst.phi1 - cst.phie))*cos(cst.phie) + 
     (Power(dcp.beta,2)*dcp.eps*(-1 + Power(cst.mu_e0,2))*(2*Power(dcp.eps,2) + Power(dcp.beta,2)*Power(dcp.eps,2) - Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2) - 4*dcp.beta*Power(dcp.eps,2)*cst.mu_01*cst.mu_e0 - Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_e0,2) + 3*Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2)*Power(cst.mu_e0,2) + 4*dcp.eps*dcp.Om0 - 4*dcp.w2*dcp.eps*dcp.Om0 - 4*dcp.eps*cst.mu_01*dcp.Om0 - 
          4*dcp.beta*dcp.eps*cst.mu_01*cst.mu_e0*dcp.Om0 + 4*dcp.w2*dcp.beta*dcp.eps*cst.mu_01*cst.mu_e0*dcp.Om0 + 4*dcp.beta*dcp.eps*Power(cst.mu_01,2)*cst.mu_e0*dcp.Om0 + 2*Power(dcp.Om0,2) - 4*dcp.w2*Power(dcp.Om0,2) + 2*Power(dcp.w2,2)*Power(dcp.Om0,2) - 4*cst.mu_01*Power(dcp.Om0,2) + 4*dcp.w2*cst.mu_01*Power(dcp.Om0,2) + 2*Power(cst.mu_01,2)*Power(dcp.Om0,2) - 2*Power(dcp.w2,2)*Power(cst.mu_01,2)*Power(dcp.Om0,2) + 
          4*dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + (-1 + dcp.w2 + cst.mu_01)*dcp.Om0)*cos(cst.phi1 - cst.phie) + Power(dcp.beta,2)*Power(dcp.eps,2)*(-1 + Power(cst.mu_01,2))*(-1 + Power(cst.mu_e0,2))*cos(2*(cst.phi1 - cst.phie)))*Power(cos(cst.phie),2))/2. + 
     (-1 + Power(cst.mu_01,2))*Power(dcp.Om0,2)*Power(cos(cst.phi1),2)*(dcp.eps*(2*dcp.w2*(-1 + dcp.beta*cst.mu_e0) + Power(-1 + dcp.beta*cst.mu_e0,2) + Power(dcp.w2,2)*(1 + Power(dcp.beta,2)*(-3 + 2*Power(cst.mu_e0,2)))) - 2*(-1 + dcp.w2)*dcp.w2*(-1 + dcp.beta*cst.mu_e0)*dcp.Om0 + 3*Power(dcp.w2,2)*Power(dcp.beta,2)*dcp.eps*(-1 + Power(cst.mu_e0,2))*cos(2*cst.phie)));
    
    c[3]= 2*Power(dcp.w2,2)*Power(dcp.Om0,5)*cos(cst.phi1)*(-((-1 + Power(cst.mu_01,2))*dcp.Om0*cos(cst.phi1)*(Power(dcp.eps,2)*(-1 + dcp.w2 + dcp.beta*cst.mu_e0)*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + dcp.eps*((-1 + cst.mu_01)*(-1 + dcp.beta*cst.mu_e0) + Power(dcp.w2,2)*(1 - dcp.beta*cst.mu_01*cst.mu_e0) + dcp.w2*(-3 + cst.mu_01 + dcp.beta*cst.mu_e0 + dcp.beta*cst.mu_01*cst.mu_e0))*dcp.Om0 + dcp.w2*(-1 + dcp.w2 + cst.mu_01 - dcp.w2*cst.mu_01)*Power(dcp.Om0,2) + 
          dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.w2 + dcp.beta*cst.mu_e0) + dcp.w2*dcp.Om0)*cos(cst.phi1 - cst.phie))) - 2*Power(dcp.w2,2)*dcp.beta*dcp.eps*Power(1 - Power(cst.mu_01,2),1.5)*sqrt(1 - Power(cst.mu_e0,2))*Power(dcp.Om0,2)*Power(cos(cst.phi1),2)*cos(cst.phie) + 
     dcp.beta*dcp.eps*(sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(Power(dcp.eps,2)*Power(-1 + dcp.beta*cst.mu_01*cst.mu_e0,2) + 2*dcp.eps*(-1 + dcp.w2 + cst.mu_01)*(-1 + dcp.beta*cst.mu_01*cst.mu_e0)*dcp.Om0 - (-1 + dcp.w2)*(-1 + cst.mu_01)*(-1 + dcp.w2 + cst.mu_01 + dcp.w2*cst.mu_01)*Power(dcp.Om0,2)) + 
        2*dcp.beta*dcp.eps*(-1 + Power(cst.mu_01,2))*(-1 + Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + (-1 + dcp.w2 + cst.mu_01)*dcp.Om0)*cos(cst.phi1 - cst.phie) + Power(dcp.beta,2)*Power(dcp.eps,2)*Power(1 - Power(cst.mu_01,2),1.5)*Power(1 - Power(cst.mu_e0,2),1.5)*Power(cos(cst.phi1 - cst.phie),2))*cos(cst.phie));
    
    c[4]= (Power(dcp.w2,2)*(-1 + Power(cst.mu_01,2))*Power(dcp.Om0,6)*Power(cos(cst.phi1),2)*(2*Power(dcp.eps,2) + Power(dcp.beta,2)*Power(dcp.eps,2) - Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2) - 4*dcp.beta*Power(dcp.eps,2)*cst.mu_01*cst.mu_e0 - Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_e0,2) + 3*Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2)*Power(cst.mu_e0,2) + 4*dcp.eps*dcp.Om0 - 
       4*dcp.w2*dcp.eps*dcp.Om0 - 4*dcp.eps*cst.mu_01*dcp.Om0 - 4*dcp.beta*dcp.eps*cst.mu_01*cst.mu_e0*dcp.Om0 + 4*dcp.w2*dcp.beta*dcp.eps*cst.mu_01*cst.mu_e0*dcp.Om0 + 4*dcp.beta*dcp.eps*Power(cst.mu_01,2)*cst.mu_e0*dcp.Om0 + 2*Power(dcp.Om0,2) - 4*dcp.w2*Power(dcp.Om0,2) + Power(dcp.w2,2)*Power(dcp.Om0,2) - 4*cst.mu_01*Power(dcp.Om0,2) + 4*dcp.w2*cst.mu_01*Power(dcp.Om0,2) + 2*Power(cst.mu_01,2)*Power(dcp.Om0,2) - Power(dcp.w2,2)*Power(cst.mu_01,2)*Power(dcp.Om0,2) + 
       Power(dcp.w2,2)*(-1 + Power(cst.mu_01,2))*Power(dcp.Om0,2)*cos(2*cst.phi1) + 4*dcp.beta*dcp.eps*sqrt(1 - Power(cst.mu_01,2))*sqrt(1 - Power(cst.mu_e0,2))*(dcp.eps*(-1 + dcp.beta*cst.mu_01*cst.mu_e0) + (-1 + dcp.w2 + cst.mu_01)*dcp.Om0)*cos(cst.phi1 - cst.phie) + Power(dcp.beta,2)*Power(dcp.eps,2)*cos(2*(cst.phi1 - cst.phie)) - 
       Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2)*cos(2*(cst.phi1 - cst.phie)) - Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_e0,2)*cos(2*(cst.phi1 - cst.phie)) + Power(dcp.beta,2)*Power(dcp.eps,2)*Power(cst.mu_01,2)*Power(cst.mu_e0,2)*cos(2*(cst.phi1 - cst.phie))))/2.;
    
    double f=c[4], df=0.;
    
    for(int i=3; i>=0; i--)
    {
        df= df*w1+f;
        f= f*w1 + c[i];
    }
    
    return std::make_pair(f, df);    
}

//----------------------------------------------------------------------------------------

double Gsoft_ur(const double w1, void* userdata)
{
    DCparams* dcp = reinterpret_cast<DCparams*>(userdata);
    
    double g = dcp->eps;
    double o0 = dcp->Om0;
    
    double d = 1.-w1*o0/g;
    double z = sqrt(1.-1./(w1*o0*o0));
    double X = 1. + 2.*o0*o0*w1*(1.+z);
    
    double t1 = o0*(w1-4.*g*g*d)*(w1+3.*g*g*(1.+d*d));
    double t2 = -2.*Power(w1*o0,3)*log(w1/4./g/g);
    double t3 = o0*log(X)*(z*(6.*Power(g,4)*d*(1.+d*d)-2.*g*g*(1.-5*d+d*d)*w1-w1*w1/2.)
                          -3.*g*g*w1*d*log(X));
    double t4 = log(d)*(7.*Power(g,3)*(3.*d-1.)+6.*g*Power(w1*o0,2)+5./2.*Power(w1*o0,3)
                        +3*g*g*w1*o0*d*log(d));
    
    double brace = t1+t2+t3+t4;
    
    return 3./32./Power(g,6)/Power(o0,3)/d/d*brace;//notice I multiplied for dOm1/dw1
}
//----------------------------------------------------------------------------------------

double DCintegrand::h_RadCorr(double y)
{
    double f;
    if(splineval(dcp.DiLogSPL, exp(-2.*y), f))
    {
        printerror("h_RadCorr went wrong");
        exit(1);
    }
    return log(2.*sinh(y)) - 0.5*y 
           + (M_PI*M_PI/6. - f)/2./y;
}
//----------------------------------------------------------------------------------------

double DCintegrand::line23_RadCorr(double k, double t, double y)
{
    double round = 4.*k + 3.*t + 2.
                   + (t*t + 2.*t - 24.)/k + 2.*(k*k-12)/t
                   + 16/k/t - 8.*(t-2)/k/k;
                   
    double square = round * y / sinh(2.*y) // remember that csch = 1/sinh
                    + 1. + 3./t - 7./k/t + (3.*t + 16.)/2./k + (3.*t-16.)/2./k/k
                    + (2.*k - t*t -k*k*t)/(2.*k*k*t*(k-1.))
                    - (2.*k*k + t)/(k-1.)/(k-1.)/2./t;
                    
    return square * log(fabs(k));
}
//----------------------------------------------------------------------------------------

double DCintegrand::line4_RadCorr(double k, double t)
{
     return (t+2.)/2./t/(k-1.) - 2.*(t-4.)/k/k - (3.*t+22.)/2./k + 8./k/t;
    
//     return (-2*(-4 + t))/Power(k,2) + (2 + k)/(2.*k*(-1 + t)) - (2*(-4 + k))/Power(t,2) + 
//    16/(k*t) - (22 + 3*k)/(2.*t) + (2 + t)/(2.*(-1 + k)*t) - (22 + 3*t)/(2.*k);
}
//----------------------------------------------------------------------------------------

double DCintegrand::line5_RadCorr(double k, double t)
{
    double round  = (k*k + k -3)/t + 2/k + t/k/k + k + t/2. - 1.;
    
    return round * G0_RadCorr(k);
}
//----------------------------------------------------------------------------------------

double DCintegrand::G0_RadCorr(double z)
{
    double f;
    if(z<-1000.)
    {
        f = -M_PI*M_PI/6. -0.5*Power(log(-z), 2)-1./z;
    }
    else if (z>1000.)
    {
        f = M_PI*M_PI/3. -0.5*Power(log(z), 2)-1./z;
    }
    else
    {
        if(splineval(dcp.DiLogSPL, (1.-z), f))
        {
            std::stringstream mess;
            mess << "interpolation in G0 went wrong\nz = " << z;
            printerror(mess.str());
            exit(1);
        }
    }
    
    return -2./z*(f - M_PI*M_PI/6.);
}
//----------------------------------------------------------------------------------------
