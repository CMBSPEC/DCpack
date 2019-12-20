#include <iostream>
#include <time.h>
#include <vector>
#include <string.h>
#include <cmath>
#include <sstream>
#include <fstream>
#include <iomanip>

#include "runmodes.h"
#include "DCfunctions.h"
#include "adaptivesampling.h"
#include "Patterson.h"
#include "GenericFunctions.h"

extern bool is_singlew2, is_log_w, do_zoom, do_zoom_l;

extern bool is_conditionalKernel_mu02, is_conditionalKernel_mue0;
extern bool is_thermal_g, is_thermal_e;

extern int label_photons;

extern const double DC_FUN_W2SOFT, DC_FUN_eHARD;
extern const double DC_FUN_EPSREL, DC_FUN_EPSABS;

//========================================================================================
// STANDARD
//========================================================================================
bool runmode_standard(runparams &rp)
{
//If something fails a flag is raised, data already computed is stored,
//and the program terminates with an error.
    bool do_error_exit= false;
    
//Creation of output files   
    std::ofstream of_1phKern; 
    
    if(rp.preparefiles(of_1phKern))
    {
        std::cerr << "ERROR occurred in rp.preparefiles\n";
        return 1;
    }
    
//Print setup status
    if(vrb>0) printsetup(rp);  
    
//========================================================================================
// SETTING UP THE SAMPLING
//========================================================================================    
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
            
        if(label_photons==1) w2_max= std::min(w2_max, 
                                              (1.+(rp.dcpar.eps-1.)/rp.dcpar.Om0)/2.);
        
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
    
//========================================================================================
// COMPUTATION
//======================================================================================== 
    time_t start_time;
    start_time = time(0);    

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
    
//========================================================================================
// CLEANING UP BEFORE THE OUTPUT
//========================================================================================    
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

//========================================================================================
// OUTPUT
//========================================================================================    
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
    of_1phKern << "\n#   wmin    = " << rp.dcpar.wmin << ", Om_min = " << rp.dcpar.Ommin
               << (is_thermal_g ? 
            "\n#\n# 1:x_2\t\t2:I_4(Om_2)\t\t3:error\t\t\t4:probability\t5:fail\n#\n" :
            "\n#\n# 1:w_2\t\t2:w_2*H(w_2)\t\t3:error\t\t\t4:probability\t5:fail\n#\n");
    
    for(int i = 0; i < v_w2.size(); i++)
    {
        of_1phKern << std::fixed << std::setprecision(10)
                   << (is_thermal_g ? v_w2[i]/rp.dcpar.theta_g : v_w2[i]) << "\t"
                           //if the photons are thermal we want to plot x_2 rather than w2
                   << std::scientific << v_H_w2[i]
                   << "\t" << v_error[i]
                   << std::fixed << "\t" << v_probability[i]
                   << "\t" << v_fail[i] << std::endl;
    }
    
    of_1phKern.close();
    
    return false;
}

//========================================================================================
// GENERATE SCRIPTS
//========================================================================================
bool runmode_generate_scripts(runparams& rp)
{
// Create folder for distributed computation script and runfiles, and output
    rp.f_name = remove_extension(rp.f_name);
    
    std::string folderpath= "runfiles_"+rp.f_name+"/";    
    
    create_dir_if_doesnt_exist(folderpath, true);
    
    create_dir_if_doesnt_exist("output/OUTPUT_"+rp.f_name+"/",true);

// Create script and runfile
    if(vrb>0) std::cout << "Creating script and runfiles\n";
    
    int np_per_thread= rp.num_Om0/rp.num_threads;
    
    std::ofstream scriptfile, parfile;
    
    scriptfile.open(folderpath+"script.batch");
    scriptfile << "cd ..\n\n";
    
    if(rp.num_Om0 % rp.num_threads > 0) np_per_thread++;

    int np_per_tranche = rp.num_p/rp.tranches;
    int reminder_start = std::min(rp.num_p % rp.tranches, rp.node_num-1);
    int reminder_end = std::min(rp.num_p % rp.tranches, rp.node_num);
    
    int num_p_tranche_start= (np_per_tranche*(rp.node_num-1))+reminder_start;
    int num_p_tranche_end= ((rp.tranches==rp.node_num) ? rp.num_p :
                                                         np_per_tranche*rp.node_num + reminder_end);
    
    for(int i= num_p_tranche_start; i< num_p_tranche_end; i++)
    {
        int index= 0;
    
        for(int j=0; j < rp.num_threads; j++)
        {
            std::string fname = folderpath+"p_" + itoa_with_padding(i,4)
                                          +"_Om0_" + itoa_with_padding(j,3);
            parfile.open(fname+".ini");
            
            parfile << "table path = " << "output/OUTPUT_"+rp.f_name+"/\n";
            parfile << "table ofile name = p_" + itoa_with_padding(i, 4)
                                      +"_Om0_" + itoa_with_padding(j, 3) + ".ini\n\n";
            
            parfile << "p_min = " << rp.p_min << "\n"
                    << "p_max = " << rp.p_max << "\n"
                    << "num_p = " << rp.num_p << "\n"
//             parfile << "p_ind_min = " << num_p_tranche_start << "\n"
//                     << "p_ind_max = " << num_p_tranche_end << "\n";
                    << "p_ind = " << i << "\n\n";
                    
            parfile << "om0_min = " << rp.om0_min << "\n"
                    << "om0_max = " << rp.om0_max << "\n"
                    << "num_om0 = " << rp.num_Om0 << "\n";
                    
            parfile << "om0_ind_min = " << index << "\n";
            index+=np_per_thread;
            parfile << "om0_ind_max = " << std::min(index, rp.num_Om0) << "\n\n";
                    
            parfile << "wmin = " << rp.dcpar.wmin << "\n";
            
            parfile << "num_w2 = " << rp.num_points << "\n";
            
            parfile.close();
                    
            scriptfile <<  "./DCcalc multithread-split -f " + fname + ".ini"
                                                   + " >> " + fname + ".log &\n";
        }
        
        scriptfile << "\necho waiting for DCCalc\n"
                   << "wait\n\n"
                   << "echo done\necho formatting files\n"
                   << "cd output/OUTPUT_" + rp.f_name + "\n"
                   << "rm p_" +itoa_with_padding(i,4) + ".dat\n"
                   << "cat p_" + itoa_with_padding(i,4) + "_Om0_* >> "
                   << "p_" +itoa_with_padding(i,4) + ".dat\n"
                   << "rm p_" + itoa_with_padding(i,4) + "_Om0_*\n\n"
                   << "cd ../../\n"
                   << "echo done\n"
                   << "\n#------------------------------------------------\n";
    }
    
// make runfile executable
    change_to_executable(folderpath+"script.batch");
    
    return false;
}

//========================================================================================
// MULTITHREAD SPLIT
//========================================================================================
bool runmode_multithread_split(runparams& rp)
{
    label_photons = 1;
    
    std::string fname = rp.table_opath + rp.table_ofile;

    std::ofstream ofile;
    ofile.open(fname);
    
    for(int Om0_ind = rp.Om0_ind_min; Om0_ind < rp.Om0_ind_max; Om0_ind++)
    {
        bool header= Om0_ind==0 ? true : false;
        
        if(thread_split(Om0_ind, rp, ofile, header))
        {
            printerror("in thread_split");
            return true;
        }
    }
    
    ofile.close();
    
    return false;
}

//----------------------------------------------------------------------------------------
bool thread_split(int Om0_ind, runparams& rp, std::ofstream &ofile, bool header)
{
// determine electron energy ----------------------------------------------------------
    if(rp.num_p == 1 && rp.p_min == rp.p_max) rp.dcpar.p_mom = rp.p_min;
    else if(rp.num_p == 1)
    {
        printerror("with a single p p_min and p_max have to coincide");
        return true;
    }
    else if(rp.p_min == 0)
    {
        printerror("linear sampling in p not implemented");
    }
    else rp.dcpar.p_mom = rp.p_min * pow(rp.p_max/rp.p_min, double(rp.p_ind)/double(rp.num_p-1));
    
    if(rp.deduce_eps_beta())
    {
        printerror("in runparams::deduce_eps_beta");
        return true;
    }
    
// determine photon energy ------------------------------------------------------------
    if(rp.num_Om0 == 1 && rp.om0_min == rp.om0_max) rp.dcpar.Om0 = rp.om0_min;
    else if(rp.num_Om0 == 1)
    {
        printerror("with a single Om0 om0_min and om0_max have to coincide");
        return true;
    }
    else if(rp.om0_min == 0)
    {
        printerror("linear sampling in p not implemented");
    }
    else rp.dcpar.Om0 = rp.om0_min * pow(rp.om0_max/rp.om0_min, 
                                         double(Om0_ind)/double(rp.num_Om0-1));
    
    if(rp.deduce_eps_beta())
    {
        printerror("in runparams::deduce_eps_beta");
        return true;
    }
    
  
//========================================================================================
// SETTING UP THE SAMPLING
//========================================================================================    
//The output is saved in these vectors
    std::vector <double> v_w2;
    std::vector <double> v_H_w2;
    std::vector <double> v_error;
    std::vector <double> v_probability;
    std::vector <int> v_fail;
    
//w2 is not only bounded from below: it must also not exceed w_max.
//If w_crit < 1, w_max is given by the total energy of the initial system,
//otherwise w_max = w_crit
        
    double w_max_constellations = (1.+rp.dcpar.beta)
                                    /(1.-rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);
                                       
    double w_max_energy =   1. + rp.dcpar.eps /rp.dcpar.Om0 - 1./rp.dcpar.Om0;
        
    double w_crit = 0.5*(1. + rp.dcpar.eps*rp.dcpar.beta - rp.dcpar.eps)/rp.dcpar.Om0;
        
    double w2_max = w_crit < 1. ? w_max_energy : w_max_constellations;
        
    if(label_photons==1) w2_max= std::min(w2_max, 
                                              (1.+(rp.dcpar.eps-1.)/rp.dcpar.Om0)/2.);

    double spacing = pow(w2_max/rp.dcpar.wmin, 1./(double(rp.num_points) - 1.));
    
    if(header)
    {
        ofile << "# p = " << std::setprecision(12) << std::scientific << sqrt(rp.dcpar.eps*rp.dcpar.eps-1.)
              << "\n# Om0 | \tw2\t\tH_w2\t\tprobability ...\n";
              
//         for(int i=0; i< rp.num_points; i++)
//             ofile << rp.dcpar.wmin *pow(spacing,i) /(1.+(rp.dcpar.eps-1.)/rp.dcpar.Om0)/2.
//                   << "\t";
//                   
//         ofile << std::endl;
    }
    ofile << std::setprecision(6) << std::scientific << rp.dcpar.Om0;
    
    for(int i=0; i< rp.num_points; i++)
    {
        rp.dcpar.w2 = rp.dcpar.wmin * pow(spacing,i);
    
        double H_w2 = 0.;
        double error = 0.;
        double probability = 0.;
        int fail = 0;
        
        if(DCintegrator(rp.dcpar, &H_w2, &error, &probability, &fail))
        {
            printerror("in DCintegrator");
            return true;
        }
        
        ofile << "\t" << std::scientific << rp.dcpar.w2 /*/(1.+(rp.dcpar.eps-1.)/rp.dcpar.Om0)/2.*/
              << "\t" << H_w2 << "\t" << std::fixed << probability;
    }
    
    ofile << "\n";
    
    return false;
}








