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

#include "setupfunctions.h"
#include "DCfunctions.h"

//#define W1_TOL 1.e-5
#define W1_CORRECTION 1.e-10
#define TOLERANCE 1.e-2
#define MAXITERATIONS 100
#define WMINSLACK 0.999

#if REALSIZE == 16
#include "cubaq.h"
#elif REALSIZE == 10
#include "cubal.h"
#else
#include "cuba.h"
#endif

//---------------------------------------------------------------------------------------
static int Integrand(const int *ndim, const cubareal xx[],
                     const int *ncomp, cubareal ff[], void *dcpar)
{
    if(vrb>6)
    {
        std::cout << "-------------------------------------------------\n";
        std::cout << "Starting evaluation of the integrand\n";
    }

    DCintegrand dcint(dcpar);
    if(vrb>6)
    {
        std::cout << "DCintegrand has been initialized\n";
    }
    
    if(dcint.set_constellation(xx))
    {
        std::cerr << "ERROR occurred in dcint.set_constellation\n";
        return -999;//value used to abort integration in cuba
    }
            
    if(dcint.set_integrand())
    {
        std::cerr << "ERROR occurred in dcint.set_integrand\n";
        return -999;//value used to abort integration in cuba
    }
    
    ff[0] = dcint.get_integrand();
    
  return 0;
}

//---------------------------------------------------------------------------------------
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

    Normalization = 512.*M_PI*M_PI*dcp.Om0/(9.*dcp.w2);
    
    if(dbg>3)
    {
        std::cerr << "Constructor ends\n";
    }
}

//---------------------------------------------------------------------------------------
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

//=============================================================================
//  SET phi1
//=============================================================================
    cst.phi1 = xx[0] * 2. * M_PI;

//=============================================================================
//  SET mu_01
//=============================================================================    
//I never touch mu_01 boundaries. However this might very much change in the future.
    mu_01_min = -1.;
    mu_01_max =  1.;
    
    cst.mu_01 = (mu_01_max - mu_01_min) * xx[1] + mu_01_min;
    
//=============================================================================
//  SET mu_e0
//=============================================================================
    double w_crit = (1.+dcp.beta)/(1.-dcp.beta + 2.*dcp.Om0/dcp.eps);
    
    if(dcp.w2 < std::min(1., w_crit))//Nothing fancy happens here
    {
        mu_e0_min = -1.;
        mu_e0_max =  1.;
    }
    else if (dcp.w2 < std::max(1., w_crit))//I restrict the boundaries imposing positive w1_numerator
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
    
    cst.mu_e0 = (mu_e0_max - mu_e0_min) * xx[2] + mu_e0_min;

//=============================================================================
//  SET phie
//=============================================================================    

    phie_min = 0.;
    phie_max = M_PI;
    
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
            
            if(phie_max_val < 0.)//I have to find the new max, otherwise all azimuthal angles are allowed
            {
                if(find_phie_limit(dcp, cst.mu_e0, phie_max, phie_max_val))
                {
                    std::cerr << "find_phie_limit failed\n";
                    return true;
                }
            }

        }//else I leave the dirty work to mue
    }
    
    cst.phie = (phie_max - phie_min) * xx[3] + phie_min;
    
//=============================================================================
//  SET mu_02
//============================================================================= 

    mu_02_min = -1.;
    mu_02_max = 1.;

    if(dcp.is_bruteforce)
    {
        is_negw1expected = true;
        cst.mu_02 = (mu_02_max - mu_02_min) * xx[4] + mu_02_min;
        return false;
    }

//In case we are considering the forward region, mu_02 is constrained by the energy condition
    if(dcp.intdom == "frw")
    {

        if(dbg>3)
        {
            std::cerr << "inside frw condition\n";
        }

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

//if c==0. then a + b mu >= 0 
        if(c==0. && b>0)
        {
            mu_02_min = std::max(-1., -a/b);
        }
        else if(c==0. && b<0)
        {
            mu_02_max = std::min(1., -a/b);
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
            if(b>0) mu_02_min = std::max(-1., -a/b);
            else if(b<0) mu_02_max = std::min( 1., -a/b);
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
                    printerror("mu_p < mu_m. Something is wrong 1");
                    std::cout << std::setprecision(50)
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
            if(b>0.) mu_02_min = std::max(-a/b,-1.);
            if(b<0.) mu_02_max = std::min(-a/b, 1.);
            
            if(dbg>4)
                {
                    std::cerr << "    initial mu_02_min = " << mu_02_min 
                        << ", mu_02_max = " << mu_02_max << std::endl;
                }
            
//if Discriminant <= 0 this is the only condition.
//else I might have to enlarge the domain.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
                double mu_m, mu_p;
                
                if( Disc2 < a*b*a*b/4. )
                {
                    mu_m =   (-a*b - sqrt(Disc2))/(b*b + c*c) 
                           + std::min(W1_CORRECTION, sqrt(Disc2)/(b*b + c*c)/10.);
                    mu_p =   (-a*b + sqrt(Disc2))/(b*b + c*c) 
                           - std::min(W1_CORRECTION, sqrt(Disc2)/(b*b + c*c)/10.);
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
                    printerror("mu_p < mu_m. Something is wrong 2");
                    std::cout << std::setprecision(50)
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
            std::cerr << "end of frw condition\n";
        }
    }
//For the backscattering region mu_02 is constrained by the denominator
/*    else if(dcp.intdom == "bkw")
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
        else if(c>0)
        {
        
            if(dbg>3)
            {
                std::cerr << "    inside c>0 condition\n";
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
            
            if(mu_02_max < -1. || mu_02_min > 1.)//no valid points
            {
                mu_02_min = mu_02_max = 64.;
                //they are set to a strange number for debugging purposes
                
                if(vrb>3)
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
                std::cerr << "    inside c<0 condition\n";
            }
            if(b>0.) mu_02_max = std::min(-a/b, 1.);
            if(b<0.) mu_02_min = std::max(-a/b,-1.);
            
            if(dbg>3)
            {
                std::cout << mu_02_min << "\t" << mu_02_max << "\n";
            }
            
//if Discriminant <= 0 this is the only condition.
//else I might have to enlarge the domain.
            double Disc2 = c*c*(b*b + c*c - a*a);
            if(Disc2 > 0.)
            {
                double mu_m = (-a*b - sqrt(Disc2))/(b*b + c*c);
                double mu_p = (-a*b + sqrt(Disc2))/(b*b + c*c);
                
                if(dbg>3)
                {
                    std::cout << mu_m << "\t" << mu_p << "\n";
                }
                
                if(mu_m < mu_02_min || mu_02_max<=-1.)
                {
                    if(-1. <= mu_p && mu_p < mu_02_min)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    
                    mu_02_min = std::max(-1., mu_m);
                }
                if(mu_p > mu_02_max || mu_02_min>=1.)
                {
                    if(mu_02_max < mu_m && mu_m <= 1.)
                    {
//there are 2 separate subdomains, see above.
                        is_negw1expected = true;
                    }
                    
                    mu_02_max = std::min(1., mu_p);
                }
                
                if(dbg>3)
                {
                    std::cout << mu_02_min << "\t" << mu_02_max << "\n";
                }
            }//if Disc > 0.
            else if(mu_02_max < -1. || mu_02_min > 1.)//no valid points
            {
                mu_02_min = mu_02_max = 64.;
                //they are set to a strange number for debugging purposes
                
                if(vrb>3)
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
    }*/
    else
    {
        printerror("frw is the only possible option");
        return true;
    }
    
    if(dbg>3)
    {
        std::cerr << "about to set mu_02\n";
    }

    if(mu_02_max < mu_02_min)
    {
        printerror("mu_02_max < mu_02_min");
        std::cout << std::setprecision(15) << "w2 = " << dcp.w2 << std::endl;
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
        return true;
    }

    cst.mu_02 = (mu_02_max - mu_02_min) * xx[4] + mu_02_min;
    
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

//---------------------------------------------------------------------------------------
bool DCintegrand::set_integrand()
{
    if(mu_02_min == mu_02_max && (mu_02_max == 32. || mu_02_max == 16. || mu_02_max == 64.))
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
    if(!theta_H)
    {
        integrand = 0.;
        return false;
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
    
    if(integrand < 0.)
    {
        printerror("integrand is negative");
        std::cerr << "Jacobian= " << Jacobian
                  << ",\tX= " << X
                  << ",\tG= " << G
                  << ",\tOmegas= " << Omegas << std::endl;
      
        std::cerr << "\t\t\t\t\tphie= " << cst.phie << std::endl;
        std::cerr << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
        std::cerr << "  mu_e0_min= " << mu_e0_min << ",\t" 
                  << "mu_e0_max= " << mu_e0_max << ",\t"
                  << "mu_e0= "     << cst.mu_e0 << std::endl;
        std::cerr << "  mu_01_min= " << mu_01_min << ",\t" 
                  << "mu_01_max= " << mu_01_max << ",\t"
                  << "mu_01= "     << cst.mu_01 << std::endl;
        std::cerr << "  mu_02_min= " << mu_02_min << ",\t" 
                  << "mu_02_max= " << mu_02_max << ",\t"
                  << "mu_02= "     << cst.mu_02 << std::endl;
        std::cerr << "w1= " << w1 << std::endl;
                  
                  
        return true;
    }
    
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
// NO! X and G can be both negative!
//    else if(X < 0.)
//    {
//        printerror("X is negative");
//        return true;
//    }
    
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
        
    if(dbg>6)
    {
        printf("---\nG here:\n  eps = %f\n  alpha_e1 = %f\n  alpha_01 = %f\n  alpha_12 = %f\n  Om0 = %f\n  w2 = %f\n---\n",
              dcp.eps, alpha_e1, alpha_01, alpha_12, dcp.Om0, dcp.w2);
    }

    if(G!=G)
    {
        printerror("G is NaN");
        return true;
    }
// NO! X and G can be both negative!
//    else if(G < 0.)
//    {
//        printerror("G is negative");
//        return true;
//    }
    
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
    
    double j_mu_e0 = mu_e0_max - mu_e0_min;
    double j_mu_01 = mu_01_max - mu_01_min;
    double j_mu_02 = mu_02_max - mu_02_min;
    
    Jacobian = j_phi1 * j_phie * j_mu_e0 * j_mu_01 * j_mu_02;
    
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

//w1 is not only bounded from below: it must also not exceed the total energy 
//of the initial system.
    double w1_max =   1.
                    + 1./sqrt(1.-dcp.beta*dcp.beta) /dcp.Om0
                    - dcp.w2 
                    - 1./dcp.Om0;
     
    if(w1!=w1)
    {
        printerror("w1 is NaN");        
        return true;
    }
    else if(w1 < dcp.wmin * WMINSLACK)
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
            printerror("w1 < wmin");
            
                        
            std::cerr << std::setprecision(15) 
                      << "w1 = " << w1 << std::endl
                      << "numerator= " << alpha_e0 * dcp.eps
                                          - dcp.w2 * alpha_e2 * dcp.eps
                                          - dcp.w2 * alpha_02 * dcp.Om0
                      << ", denominator= " << alpha_e1 * dcp.eps
                                              + alpha_01 * dcp.Om0
                                              - dcp.w2 * alpha_12 * dcp.Om0
                      << std::endl;
            printf("  alpha_e0 = %f\n  alpha_e1 = %f\n  alpha_e2 = %f\n  alpha_01 = %f\n  alpha_02 = %f\n  alpha_12 = %f\n  Om0 = %f\n  w2 = %.15f\n",
                    alpha_e0, alpha_e1, alpha_e2, alpha_01, alpha_02, alpha_12, dcp.Om0, dcp.w2);
            
            std::cerr << "\t\t\t\t\tphie= " << cst.phie << std::endl;
            std::cerr << "\t\t\t\t\tphi1= " << cst.phi1 << std::endl;
            std::cerr << "  mu_e0_min= " << mu_e0_min << ",\t" 
                      << "mu_e0_max= " << mu_e0_max << ",\t"
                      << "mu_e0= "     << cst.mu_e0 << std::endl;
            std::cerr << "  mu_01_min= " << mu_01_min << ",\t" 
                      << "mu_01_max= " << mu_01_max << ",\t"
                      << "mu_01= "     << cst.mu_01 << std::endl;
            std::cerr << std::setprecision(15) 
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
                      
            std::cerr << "\neps= " << dcp.eps << "\tbeta= " << dcp.beta  
            << "\na= " << a
            << "\nb= " << b                   
            << "\nc= " << c
                    
            << "\n\nA= " << b*b + c*c
            << "\nB= " << 2.*a*b
            << "\nC= " << a*a*(1.- c*c/a/a)
                   << std::endl;
            
            return true;
        }
    }
    else if(w1 < dcp.wmin)
    {
        theta_H = false;
    }
    else if(w1 >= w1_max)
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
            printerror("w1 > w1_max");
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

//---------------------------------------------------------------------------------------
bool DCintegrator(DCparams dcpar, double *H_w2, double *error,
                  double *probability, int *fail)
{
//initialize H_w2 to 0
    *H_w2 = 0.;

//declare CUBA variables    
    int comp, nregions, neval;
    double integral[1], err[1], prob[1];

//Integrate the forward region
    dcpar.intdom = "frw";

//Call CUBA bla bla bla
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

    if(dcpar.is_cuhre)
    {
        int NDIM = 5;//number of dimensions of the integral
        int NCOMP = 1;//number of components of the integrand. 1 since it's a scalar
        int NVEC = 1;//number of points to be evaluated in a single go by the integrand function. Used to vectorize the code. Not used at the moment, we will see if it might help
        double EPSREL = 1.e-3;//requested relative precision. Let's be conservative.
        double EPSABS = 1.e-6;//requested absolute precision. Let's be conservative.
        int VERBOSE = std::min(std::max(vrb-2,0),3);
        int FLAGS = 0;//too complicate, read CUBA documentation. I think 0 is fine in most cases.
        int MINEVAL = 0;
        int MAXEVAL = 100000000;
        //    int MAXEVAL = 50000;//minimum and maximum amount of evaluations
        int KEY = 0;//cuhre cubature rule set to default.
        char STATEFILE[] = "";//don't store internal state
        void *SPIN = NULL;//CUBA takes the trash out like a big boy.

        Cuhre(NDIM, NCOMP, Integrand, &dcpar, NVEC,
                EPSREL, EPSABS, VERBOSE | FLAGS,
                MINEVAL, MAXEVAL, KEY,
                STATEFILE, SPIN,
                &nregions, &neval, fail, integral, err, prob);
        if(*fail)
        {
            if(*fail == -99) return true;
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
    else
    {
        int NDIM = 5;//number of dimensions of the integral
        int NCOMP = 1;//number of components of the integrand. 1 since it's a scalar
        int NVEC = 1;//number of points to be evaluated in a single go by the integrand function. Used to vectorize the code. Not used at the moment, we will see if it might help
        double EPSREL = 1.e-3;//requested relative precision. Let's be conservative.
        double EPSABS = 1.e-6;//requested absolute precision. Let's be conservative.
        int VERBOSE = std::min(std::max(vrb-2,0),3);
        //int FLAGS = 0;//too complicate, read CUBA documentation. I think 0 is fine in most cases.
        int FLAGS = 8;//to save statefile
        int SEED = 0;//0=Sobol, !0=Pseudo-random chosen with FLAGS
        int MINEVAL = 10000000;
        int MAXEVAL = 100000000;
        //    int MAXEVAL = 50000;//minimum and maximum amount of evaluations
        int NNEW = 1000;
        int NMIN = 2;
        double FLATNESS = 10.;
        char STATEFILE[] = "output/teststatefile";//don't store internal state
        void *SPIN = NULL;//CUBA takes the trash out like a big boy.
        
        Suave(NDIM, NCOMP, Integrand, &dcpar, NVEC,
                EPSREL, EPSABS, VERBOSE | FLAGS, SEED,
                MINEVAL, MAXEVAL, NNEW, NMIN, FLATNESS,
                STATEFILE, SPIN,
                &nregions, &neval, fail, integral, err, prob);
        
        if(*fail)
        {
            if(*fail >= 0) return true;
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

    *H_w2 = integral[0];
    *error = err[0];
    *probability = prob[0];

    return false;
}

//---------------------------------------------------------------------------------------
std::tuple<double, double> w1_mu02_a(const double mue, const DCparams dcp)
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
    
    return std::make_tuple(w1, w1p);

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
std::tuple<double, double> w1_mu02_b(const double mue, const DCparams dcp)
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
    
    return std::make_tuple(w1, w1p);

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
    
    std::tuple<double, double> w1_a, w1_b;
    
    for(int i=0; i<MAXITERATIONS; i++)
    {
        if(dbg>7)
        {
            std::cout << "i= " << i << "\tproposed_mue= " << proposed_mue;
        }
        w1_a = w1_mu02_a(proposed_mue, dcp);
        w1_b = w1_mu02_b(proposed_mue, dcp);
        
        if(std::get<0>(w1_a) >= 0. || std::get<0>(w1_b) >= 0.)//move positive braket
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
        
        double test_1 = proposed_mue - std::get<0>(w1_a)/std::get<1>(w1_a);
        double test_2 = proposed_mue - std::get<0>(w1_b)/std::get<1>(w1_b);
        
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
        
        if(fabs(mue_neg - mue_pos) <= TOLERANCE) break;
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool find_mue_braket(const DCparams dcp, double &mue_l, double &mue_r)
{  
    std::tuple<double, double> w1_a_m, w1_b_m;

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
        
        if(std::get<0>(w1_a_m) > 0.)
        {
            mue_l = mue_l_a;
            mue_r = mue_r_a;
            
            break;
        }
        else if(std::get<0>(w1_b_m) > 0.)
        {
            mue_l = mue_l_b;
            mue_r = mue_r_b;
            
            mue_m_a = mue_m_b;
            
            break;
        }
        
        if(std::get<1>(w1_a_m) > 0.) mue_l_a = mue_m_a;
        else mue_r_a = mue_m_a;
        
        if(std::get<1>(w1_b_m) > 0.) mue_l_b = mue_m_b;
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

//--------------------------------------------------------------------------------------------------
double Power(double base, double exp)
{
    if(exp==2) return base*base;
    else if(exp==3) return base*base*base;
    else if(exp==4) return base*base*base*base;
    else return pow(base, exp);    
}

//--------------------------------------------------------------------------------------------------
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
    
    for(int i=0; i<MAXITERATIONS; i++)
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
            || (flag && fabs(b-c)<TOLERANCE)
            || (!flag && fabs(c-d)<TOLERANCE)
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
            phie_neg = s + TOLERANCE*0.5;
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
        
        if(fabs(a-b)<TOLERANCE)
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

//--------------------------------------------------------------------------------------------------












