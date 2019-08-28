#include <iostream>
#include <getopt.h>
#include <vector>
#include <cmath>
#include <sstream>
#include <time.h>
#include <fstream>
#include <string.h>
#include <iomanip>

#include "setupfunctions.h"
#include "DCfunctions.h"
#include "adaptivesampling.h"
#include "Patterson.h"

extern const double DC_FUN_W2SOFT, DC_FUN_eHARD;
extern const double DC_FUN_EPSREL, DC_FUN_EPSABS;

int dbg = 0;
int vrb = 1;

//flags specify mode in which the program has to run
bool is_singlew2 = false;
bool is_log_w = false;
bool do_zoom = false;
bool do_zoom_l = false;

int n_moment_energy = 0;
int n_moment_mu01 = 0;
int n_moment_mu02 = 0;

int Y00n0 = 0;
int Yn000 = 0;

bool is_suave = false;
bool is_vegas = false;
bool is_bruteforce = false;
bool is_patterson = false;
bool is_conditionalKernel_mu02 = false;
bool is_conditionalKernel_mue0 = false;
bool is_doppler_regime = false;
bool remove_radiative_corrections = false;
bool add_radiative_corrections = false;
bool is_w1_soft_removed = false;

bool is_thermal_e = false;
bool is_thermal_g = false;   
bool has_induced_effects = false;

std::vector<SplineSet> DiLogSPL;


int main(int argc, char *argv[])
{
/*******************************************************************************
    INITIALIZATION
*******************************************************************************/
    time_t start_time;
    start_time = time(0);

//If something fails a flag is raised, data already computed is stored,
//and the program terminates with an error.
  
    bool do_error_exit= false;
    
    runparams rp;
    
//Command line parameters handling
    int opt;
    while((opt = getopt(argc, argv, "d:v:wf:SplVkKbrRsDiZzy:Y:m:o:t:eh")) != -1) {
        switch(opt){
            case 'd': //debugging option.
                dbg = atoi(optarg);
                break;
                
            case 'v': // verbosity level. 0= output suppressed
                vrb = atoi(optarg);
                break;
                
            case 'w': //single w2 read from file
                is_singlew2 = true;
                break;
                
            case 'f':
                rp.f_name = optarg;
                rp.is_parsefile=true;
                break;
                
            case 'l':
                is_log_w = true;
                break;
                
            case 'S':
                is_suave = true;
                break;
                
            case 'V':
                is_vegas = true;
                break;
                
            case 'Z':
                do_zoom = true;
                break;
                
            case 'z':
                do_zoom_l = true;
                break;
                
            case 'b':
                is_bruteforce = true;
                break;
                
            case 'p':
                is_patterson = true;
                break;
                
            case 'k':
                is_conditionalKernel_mu02 = true;
                break;
                
            case 'K':
                is_conditionalKernel_mue0 = true;
                break;
                
            case 'r':
                remove_radiative_corrections = true;
                break;
                
            case 'R':
                add_radiative_corrections = true;
                break;
                
            case 's':
                is_w1_soft_removed = true;
                break;
                
            case 'D':
                is_doppler_regime = true;
                break;
                
            case 'i':
                has_induced_effects = true;
                break;
                
            case 'm':
                n_moment_energy = atoi(optarg);
                break;
                
            case 'Y':
                Y00n0 = atoi(optarg);
                break;
                
            case 'y':
                Yn000 = atoi(optarg);
                break;
                
            case 'o':
                n_moment_mu01 = atoi(optarg);
                break;
                
            case 't':
                n_moment_mu02 = atoi(optarg);
                break;
            
            case 'e':
                rp.is_experimental = true;
                break;
                
            case 'h':
                std::cout << "Calculates DC scattering emissivity (a.k.a. single photon kernel).\n"
                          << "Usage: DCcalc [OPTIONS]\n"
                          << "  -f <file> \tParameter file name\n"
                          << "  -w \t\tIntegrates the emissivity for a single w2 value\n"
                          << "  -l \t\tUse logarithmically spaced w2\n"
                          << "  -S \t\tUse SUAVE integration routine (default= Cuhre)\n"
                          << "  -V \t\tUse VEGAS integration routine (default= Cuhre)\n"
                          << "  -b \t\tUse is_bruteforce mu_02 domain (UNRELIABLE RESULTS)\n"
                          << "  -p \t\tUse Patterson integration scheme for innermost integral\n"
                          << "  -k \t\tUse Conditional Kernel mu02 approach\n"
                          << "  -K \t\tUse Conditional Kernel mue0 approach\n"
                          << "  -D \t\tUse Doppler regime approximated expression\n"
                          << "  -i \t\tConsider induced effects\n"
                          << "  -r \t\tRemove radiative correction divergence\n"
                          << "  -R \t\tAdd full radiative corrections\n"
                          << "  -s \t\tRemove soft w1 divergence\n"
                          << "  -Z \t\tZooms around Om_min\n"
                          << "  -z \t\tZoom restricted to the left of Om_min\n"
                          << "  -m <int>  \tCalculate n-th energy moment (not normalized)\n"
                          << "  -o <int>  \tCalculate n-th mu01 moment (not normalized)\n"
                          << "  -t <int>  \tCalculate n-th mu02 moment (not normalized)\n"
                          << "  -y <int>  \tCalculate Hn000\n"
                          << "  -Y <int>  \tCalculate H00n0\n"
                          << "  -d <int>  \tDebug level\n"
                          << "  -v <int>  \tVerbosity level\n"
                          << "  -e \t\tExperimental mode automatically overwrite output file\n"
                          << "  -h \t\tShow this help text and exit\n";
                return 0;
        }
    }
    
    if(is_conditionalKernel_mue0 && is_conditionalKernel_mu02)
    {
        printerror("cannot use both mu_e0 and mu_02 conditional kernel at once, choose one");
        return 1;
    }
    
    if(is_suave && is_vegas)
    {
        printerror("cannot use both VEGAS and SUAVE integration strategies at once, choose one");
        return 1;
    }
    
    if((is_conditionalKernel_mu02||is_conditionalKernel_mue0)
       && is_doppler_regime)
    {    
         printerror("Doppler regime not yet supported with conditional kernel");
         return 1;
    }
    
    if((is_conditionalKernel_mu02||is_conditionalKernel_mue0)
       && (remove_radiative_corrections ||
           add_radiative_corrections || is_w1_soft_removed))
    {    
         printerror("Radiative correction cannot be used with conditional kernel");
         return 1;
    }
    
    if((remove_radiative_corrections ||
           add_radiative_corrections) && is_w1_soft_removed)
    {    
         printerror("Choose only one normalization scheme");
         return 1;
    }
    
//Greeting message
    if(vrb>0)
    {
        std::cout << "======================================================================\n";
        std::cout << "                                DCcalc                                \n";
        printfineline();
        
        if(is_singlew2) std::cout << "Running in single w2 mode\n";
        
        if(is_conditionalKernel_mu02) std::cout << "Using the mu02 Conditional Kernel parametrization\n";
        else if(is_conditionalKernel_mue0) std::cout << "Using the mue0 Conditional Kernel parametrization\n";
        else std::cout << "Using the standard parametrization\n";
        
        if(is_bruteforce) std::cout << "The integration boundaries are set via Heaviside Theta\n";
        
        if(is_suave) std::cout << "Using SUAVE";
        else if(is_vegas) std::cout << "Using VEGAS";
        else std::cout << "Using Cuhre";
        if(is_patterson) std::cout << "+Patterson";
        std::cout << " integration scheme\n\n";
    }
    
//Creation of output files
    std::ifstream if_runpars;    
    std::ofstream of_1phKern;    
    
    if(rp.preparefiles(if_runpars, of_1phKern))
    {
        std::cerr << "ERROR occurred in rp.preparefiles\n";
        return 1;
    }

    if(vrb>0)
    {
        std::cout << "Setup completed\n";
/*        std::cout << "Elapsed time: "
        << (time(0)-start_time)/3600 << "h "
        << ((time(0)-start_time)%3600)/60 << "m "
        << (((time(0)-start_time)%3600)%60 ) << "s.\n";*/
        
        std::cout << "The run parameters are\n";
        std::cout << std::setprecision(15);
        if(is_thermal_e)
        {
            std::cout << "  theta_e = " << rp.dcpar.theta_e << std::endl;
        }
        else
        {
            std::cout << "  eps     = " << rp.dcpar.eps  << std::endl;
            std::cout << "  beta    = " << rp.dcpar.beta << std::endl;
            std::cout << "  p       = " << rp.dcpar.p_mom << std::endl;
        }
        if(is_thermal_g)
        {
            std::cout << "  theta_g = " << rp.dcpar.theta_g << std::endl;
        }
        else
        {
            std::cout << "  Om0     = " << rp.dcpar.Om0  << std::endl;
        }
        std::cout << "  w2      = " << rp.dcpar.w2   << std::endl;
        std::cout << "  Ommin   = " << (is_thermal_g ?
                                        rp.dcpar.Ommin :
                                        rp.dcpar.wmin*rp.dcpar.Om0
                                       ) << std::endl;
        std::cout << "  wmin    = " << rp.dcpar.wmin << std::endl;
        std::cout << "  number of sample points = " << rp.num_points << std::endl;
        std::cout << "  number of iterations = " << rp.iterations << std::endl;
        
        printthickline();
        std::cout << "Now computing the integrals\n";
        printfineline();
    }
    
    
/*******************************************************************************
    COMPUTATION
*******************************************************************************/
    start_time=time(0);

//The output is saved in these vectors
    std::vector <double> v_w2;
    std::vector <double> v_H_w2;
    std::vector <double> v_error;
    std::vector <double> v_probability;
    std::vector <int> v_fail;
    
//I prepare the points that need to be sampled next
    std::vector <double> new_w2_batch;
    
    if(is_singlew2)
    {
        rp.iterations = 1;
        new_w2_batch.push_back(rp.dcpar.w2);
    }
    else
    {
//I don't want to end up integrating a single point,
//therefore I keep w2 clear of the extremes by an amount shy*wmin
        double w2_min;
        if(is_conditionalKernel_mu02 || is_conditionalKernel_mue0) w2_min = 0.4;
        else if(is_thermal_g)//for thermal particles w2 is actually Omega2
        {
            if(is_thermal_e) w2_min=std::min(rp.dcpar.theta_g/100., rp.dcpar.theta_e/100.);
            else w2_min = rp.dcpar.theta_g/100.;
        }
        else w2_min = rp.shy * rp.dcpar.wmin;

//w2 is not only bounded from below: it must also not exceed w_max.
//If w_crit < 1, w_max is given by the total energy of the initial system,
//otherwise w_max = w_crit
        
        double w_max_constellations = (1.+rp.dcpar.beta)
                                       /(1.-rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);
                                       
        double w_max_energy =   1. + rp.dcpar.eps /rp.dcpar.Om0 - 1./rp.dcpar.Om0;
        
        double w_crit = 0.5*(1. + rp.dcpar.eps*rp.dcpar.beta - rp.dcpar.eps)/rp.dcpar.Om0;
        
        double w2_max;
        
        if(is_thermal_g)//for thermal photons w2 is actually Omega2
        {
            if(is_thermal_e) w2_max= rp.dcpar.theta_g*20. + rp.dcpar.theta_e*10.;
            else w2_max = rp.dcpar.theta_g*20.;
        }
        else if(is_thermal_e) w2_max= 1. + rp.dcpar.theta_e*10./rp.dcpar.Om0;
        else if(w_crit < 1.) w2_max = w_max_energy - 0.0001;
        else w2_max = w_max_constellations - 0.0001;        
        
        if(do_zoom)
        {
            double temp_min = (1.-rp.dcpar.beta)
                                       /(1.+rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);
                                       
//             w2_min = std::max(w2_min, 0.95*temp_min);
//             
//             w2_max = w_max_constellations > 1.0005*temp_min? 1.0005*temp_min : 2.*w_max_constellations-temp_min;
//             w2_min = w_max_constellations > 1.0005*temp_min? 0.9995*temp_min : 2.*temp_min - w_max_constellations;
            
            w2_min = std::max(w2_min, 0.995*temp_min);
            w2_max = 1.0005*temp_min;

            rp.num_points = 200;
            rp.iterations = 1;
        }
        else if(do_zoom_l)
        {
            w2_max = (1.-rp.dcpar.beta)
                                       /(1.+rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);

            w2_min = std::max(w2_min, 0.995*w2_max);

            rp.num_points = 100;
            rp.iterations = 1;
        }
                        
        if(vrb>0)
        {
            std::cout << "w_crit = " << w_crit
                      << "\nw_max_constellations = " << w_max_constellations
                      << "\nw_max_energy = " << w_max_energy
                      << "\nHence w2 in [" << w2_min << ", " << w2_max << "]\n";
        }
        
        if(!is_log_w)
        {
            for(int i=0; i< rp.num_points; i++)
    //        for(int i=rp.num_points -1; i>= 0; i--)
            {
                double w2 = (w2_max - w2_min)/(double(rp.num_points) - 1.) * double(i) 
                            + w2_min;
                new_w2_batch.push_back(w2);
            }
        }
        else if(do_zoom || do_zoom_l)
        {
            double fine = (w2_max-w2_min);
            double spacing = pow(fine, 1./(double(rp.num_points) - 1.));
            for(int i=0; i< 2.*rp.num_points; i++)
            {
                double w2 = w2_max - fine * pow(spacing,i);
                new_w2_batch.push_back(w2);
            }
        }   
        else
        {
            double spacing = pow(w2_min/w2_max, 1./(double(rp.num_points) - 1.));
            for(int i=0; i< rp.num_points; i++)
            {
                double w2 = w2_max * pow(spacing,i);
                new_w2_batch.push_back(w2);
            }
        }
    }

//Here I do a trick. If the integral is 0, I sostitute it with a finite number
//to make the adaptive sampling work.
//It is fine cause I keep track of the modified entries, and I put them back to
//0 in the end.
    std::vector <int> modified_entries;

//I loop over the number of iterations
    int iter = 0;
    int counter = 1;
    int total_iterations = rp.num_points * pow(5./3., rp.iterations-1);
    while(true)
    {
//I loop over the new batch of points and perform the integration
        for(int i = 0; i< new_w2_batch.size(); i++)
        {
            rp.dcpar.w2 = new_w2_batch[i];
            double H_w2 = 0.;
            double error = 0.;
            double probability = 0.;
            int fail = 0; 
            
            if(rp.dcpar.w2<DC_FUN_W2SOFT && rp.dcpar.eps > DC_FUN_eHARD)
            {
                double w1_a= 1.;
                double w1_b= 4.*rp.dcpar.eps*rp.dcpar.eps/(1+4*rp.dcpar.eps*rp.dcpar.Om0);
                H_w2 = Integrate_using_Patterson_adaptive(w1_a, w1_b,
                                                  DC_FUN_EPSREL, DC_FUN_EPSABS,
                                                  &Gsoft_ur,
                                                  &rp.dcpar
                                                 );
            }
            else if(DCintegrator(rp.dcpar, &H_w2, &error, &probability, &fail))
            {
                std::cerr << "ERROR occurred in DCintegrator\n";
                do_error_exit = true;
                goto restore_value;
            }
            
            std::cout << "[" << counter << "/" << total_iterations << "(approx)]      \r";
            counter++;
            
            if(H_w2==0.)
            {
                modified_entries.push_back(v_H_w2.size());
                H_w2 = 1.e12;
            }
            
//sampled values are saved in the vector
            v_H_w2.push_back(H_w2);
            v_error.push_back(error);
            v_probability.push_back(probability);
            v_fail.push_back(fail);
        }

//append the batch to the output vector
        v_w2.insert(v_w2.end(), new_w2_batch.begin(), new_w2_batch.end());

//I increase iter and break the loop if needed
        iter++;
        if(iter>= rp.iterations) break;
        
//I prepare the new batch using adaptive sampling
        bool fail;    
        
        new_w2_batch = adaptive_sampling(v_w2, v_H_w2, is_log_w, true, fail);
        
        if(fail)
        {
            std::cerr << "ERROR occurred in adaptive_sampling\n";
            do_error_exit = true;
            goto restore_value;
        }
    }
    
    restore_value://In case something went wrong program comes here to print what we have
    
//I restore the 0s
    for(int i = 0; i < modified_entries.size(); i++)
    {
        v_H_w2[ modified_entries[i] ] = 0.;
    }
    
    if(vrb>0)
    {
        printfineline();
        std::cout << "Computation completed\n";
        std::cout << "Elapsed time: "
        << (time(0)-start_time)/3600 << "h "
        << ((time(0)-start_time)%3600)/60 << "m "
        << (((time(0)-start_time)%3600)%60 ) << "s.\n";
    }
    
    
/*******************************************************************************
    OUTPUT
*******************************************************************************/
    
//We save the output vectors in the file
    if(vrb>0)
    {
        printthickline();
        std::cout << "Now writing output in: " << rp.get_of_name() << "\n";
    }
    
//Write header
    of_1phKern << "# Renormalized Gould function w*H(w)\n"
               << "# ^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^\n"
               << "# Run parameters are:\n";
    if(is_thermal_e) of_1phKern <<   "#   theta_e = " << rp.dcpar.theta_e;
    else             of_1phKern <<   "#   eps     = " << rp.dcpar.eps
                                << "\n#   beta    = " << rp.dcpar.beta;
    if(is_thermal_g) of_1phKern << "\n#   theta_g = " << rp.dcpar.theta_g;
    else             of_1phKern << "\n#   Om0     = " << rp.dcpar.Om0;
    of_1phKern << "\n#   wmin    = " << rp.dcpar.wmin
               << (is_thermal_g ? 
            "\n#\n# 1:Om_2\t\t2:I_4(Om_2)\t\t3:error\t\t\t4:probability\t5:fail\n#\n" :
            "\n#\n# 1:w_2\t\t2:w_2*H(w_2)\t\t3:error\t\t\t4:probability\t5:fail\n#\n");
    
    for(int i = 0; i < v_w2.size(); i++)
    {
        of_1phKern << std::fixed << std::setprecision(10)
                   << (is_thermal_g ? v_w2[i] : v_w2[i]/rp.dcpar.theta_g) << "\t"
                           //if the photons are thermal we want to plot x_2 rather than w2
                   << std::scientific << v_H_w2[i]
                   << "\t" << v_error[i]
                   << std::fixed << "\t" << v_probability[i]
                   << "\t" << v_fail[i] << std::endl;
    }
    
    of_1phKern.close();

    if(do_error_exit)
    {
        printthickline();
        std::cout << "\nCode terminates with error\n";
        printthickline();
        return 1;
    }
    
    if(vrb>0)
    {
        printthickline();
        std::cout << "\n\n";
    }

    return 0;
}
