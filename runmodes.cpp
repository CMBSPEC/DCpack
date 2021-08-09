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
#include "InterpolateTables.h"

extern bool is_singlew2, is_log_w, do_zoom, do_zoom_l;

extern bool is_conditionalKernel_mu02, is_conditionalKernel_mue0;
extern bool is_thermal_g, is_thermal_e;

extern int label_photons;

extern const double DC_FUN_W2SOFT, DC_FUN_eHARD;
extern const double DC_FUN_EPSREL, DC_FUN_EPSABS;

const double p_crit_2_solutions = 0.174155;
const double p_crit_change_solutions = 0.188043;
const double p_crit_no_solutions = 0.189340;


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

            rp.num_w2 = 200;
            rp.iterations = 1;
        }
        else if(do_zoom_l)
        {
            w2_max = (1.-rp.dcpar.beta)
                                       /(1.+rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);

            w2_min = std::max(w2_min, 0.995*w2_max);

            rp.num_w2 = 100;
            rp.iterations = 1;
        }
            
        if(label_photons==1) w2_max /= 2.;
        
        if(vrb>0)
        {
            std::cout << "w_crit = " << w_crit
                      << "\nw_max_constellations = " << w_max_constellations
                      << "\nw_max_energy = " << w_max_energy
                      << "\nHence w2 in [" << w2_min << ", " << w2_max << "]\n";
        }
        
        if(!is_log_w)
        {
            for(int i=0; i< rp.num_w2; i++)
    //        for(int i=rp.num_points -1; i>= 0; i--)
            {
                double w2 = (w2_max - w2_min)/(double(rp.num_w2) - 1.) * double(i) 
                            + w2_min;
                new_w2_batch.push_back(w2);
            }
        }
        else if(do_zoom || do_zoom_l)
        {
            double fine = (w2_max-w2_min);
            double spacing = pow(fine, 1./(double(rp.num_w2) - 1.));
            for(int i=0; i< 2.*rp.num_w2; i++)
            {
                double w2 = w2_max - fine * pow(spacing,i);
                new_w2_batch.push_back(w2);
            }
        }   
        else
        {
            double spacing = pow(w2_min/w2_max, 1./(double(rp.num_w2) - 1.));
            for(int i=0; i< rp.num_w2; i++)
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
    int total_iterations = rp.num_w2 * pow(5./3., rp.iterations-1);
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
            
            if((rp.dcpar.w2*rp.dcpar.Om0) < ((rp.dcpar.Om0 + rp.dcpar.eps -1.)*DC_FUN_W2SOFT)
               && rp.dcpar.eps > rp.dcpar.Om0
               && (rp.dcpar.eps > DC_FUN_eHARD || rp.dcpar.Om0 > 100.)                 
              )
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
    
    int num_total_p = rp.num_p;

    int np_per_tranche = num_total_p/rp.tranches;
    int reminder_start = std::min(num_total_p % rp.tranches, rp.node_num-1);
    int reminder_end = std::min(num_total_p % rp.tranches, rp.node_num);
    
    int num_p_tranche_start= (np_per_tranche*(rp.node_num-1))+reminder_start;
    int num_p_tranche_end= ((rp.tranches==rp.node_num) ? num_total_p :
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
                    << "num_p = "   << rp.num_p << "\n"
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
            
            parfile << "num_w2 = " << rp.num_w2 << "\n";
            
            parfile.close();
                    
            scriptfile <<  "./DCcalc multithread-split -f " + fname + ".ini"
                                                   + " >> " + fname + ".log &\n";
        }
        
        scriptfile << "\necho waiting for DCCalc\n"
                   << "wait\n\n"
                   << "echo done\necho formatting files\n"
                   << "cd output/OUTPUT_" + rp.f_name + "\n"
                   
                   << "rm p_" +itoa_with_padding(i,4) + ".dat\n"
                   << "rm p_" +itoa_with_padding(i,4) + "_lOmCSm.dat\n"
                   << "rm p_" +itoa_with_padding(i,4) + "_gOmCSm.dat\n"
                   
//                    << "if [ -f p_" + itoa_with_padding(i,4) + "_Om0_* ]; then\n"
                   << "cat p_" + itoa_with_padding(i,4) + "_Om0_* >> "
                   << "p_" +itoa_with_padding(i,4) + ".dat\n" 
//                    << "fi\n"
                   << "rm p_" + itoa_with_padding(i,4) + "_Om0_*\n\n"
                   
//                    << "if [ -f below_p_" + itoa_with_padding(i,4) + "_Om0_* ]; then\n"
                   << "cat below_p_" + itoa_with_padding(i,4) + "_Om0_* >> "
                   << "p_" +itoa_with_padding(i,4) + "_lOmCSm.dat\n" 
//                    << "fi\n"
                   << "rm below_p_" + itoa_with_padding(i,4) + "_Om0_*\n\n"
                   
//                    << "if [ -f above_p_" + itoa_with_padding(i,4) + "_Om0_* ]; then\n"
                   << "cat above_p_" + itoa_with_padding(i,4) + "_Om0_* >> "
                   << "p_" +itoa_with_padding(i,4) + "_gOmCSm.dat\n" 
//                    << "fi\n"
                   << "rm above_p_" + itoa_with_padding(i,4) + "_Om0_*\n\n"
                   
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
    
// open output file -------------------------------------------------------------------
    std::ofstream ofile1, ofile2, ofile3;
    
// determine electron energy ----------------------------------------------------------
    int num_total_p = rp.num_p;
    if(num_total_p == 1 && rp.p_min == rp.p_max)
    {
        rp.dcpar.p_mom = rp.p_min;
        ofile1.open(rp.table_opath + rp.table_ofile);
    }
    else if(num_total_p == 1)
    {
        printerror("with a single p p_min and p_max have to coincide");
        return true;
    }
    else if(rp.p_min == 0)
    {
        printerror("linear sampling in p not implemented");
    }
    else
    {
        rp.dcpar.p_mom = rp.p_min * pow(rp.p_max/rp.p_min,
                                        double(rp.p_ind)/double(rp.num_p-1));
        ofile1.open(rp.table_opath +        rp.table_ofile);
        ofile2.open(rp.table_opath + "below_" + rp.table_ofile);
        ofile3.open(rp.table_opath + "above_" + rp.table_ofile);
    }
    
    if(rp.deduce_eps_beta())
    {
        printerror("in runparams::deduce_eps_beta");
        return true;
    }
    
//open error message file -------------------------------------------------------------
    std::string efname = rp.table_opath + "ERR_" + rp.table_ofile;
    
    std::ofstream efile(efname);
    
    rp.dcpar.efile = &efile;
    
//perform the calculation
    for(int Om0_ind = rp.Om0_ind_min; Om0_ind < rp.Om0_ind_max; Om0_ind++)
    {
        bool header= Om0_ind==0 ? true : false;
        
        int bak_num_om= rp.num_Om0;
        
        double delta= 4. + rp.dcpar.eps*(4.-7.*rp.dcpar.eps+2.*rp.dcpar.p_mom)
                             + rp.dcpar.p_mom*(4.+9.*rp.dcpar.p_mom);
            
        double om_crit= (2.-rp.dcpar.eps+3.*rp.dcpar.p_mom + sqrt(delta))/4.;
        
        if(om_crit > 9./10.*rp.om0_max)
        {
            if(rp.determine_photon_energy(Om0_ind,0))
            {
                printerror("in determine_photon_energy");
                return true;
            }
        }
        else if(Om0_ind < ((2*rp.num_Om0)/3))
        {
            rp.num_Om0= ((2*rp.num_Om0)/3);
            if(rp.determine_photon_energy(Om0_ind,1))
            {
                printerror("in determine_photon_energy");
                return true;
            }
        }
        else
        {
            rp.num_Om0 -= ((2*bak_num_om)/3);
            
            if(rp.determine_photon_energy(Om0_ind - ((2*bak_num_om)/3),2))
            {
                printerror("in determine_photon_energy");
                return true;
            }
        }
        
        rp.num_Om0= bak_num_om;
        
        double w2_max = rp.get_w2_max();
        double w_max_constellations = (1.+rp.dcpar.beta)
                                    /(1.-rp.dcpar.beta + 2.*rp.dcpar.Om0/rp.dcpar.eps);
                            
        if(w_max_constellations < w2_max)
        {
            if(!ofile2.is_open())
            {
                std::stringstream mess;
                mess << "ofile2 is closed\np= " << rp.dcpar.p_mom 
                     << "\no= " << rp.dcpar.Om0
                     << "\nw2_max= " << w2_max
                     << "\nw2_max_const= " << w_max_constellations;
                printerror(mess.str());
                return true;
            }
            if(!ofile3.is_open())
            {
                printerror("ofile3 is closed");
                return true;
            }
            
            rp.num_w2 /= 2;
            if(thread_split(rp.dcpar.wmin, w_max_constellations, rp, ofile2, header, efile)) // before the cusp
            {
                printerror("in thread_split below cusp");
                return true;
            }
            
            if(thread_split(w_max_constellations, w2_max, rp, ofile3, header, efile)) // after the cusp
            {
                printerror("in thread_split above cusp");
                return true;
            }
            rp.num_w2 *= 2;
        }
        else
        {
            if(!ofile1.is_open())
            {
                printerror("ofile1 is closed");
                return true;
            }
            if(thread_split(rp.dcpar.wmin, w2_max, rp, ofile1, header, efile))
            {
                printerror("in thread_split");
                return true;
            }
        }
        
    }
    
    ofile1.close();
    if(rp.p_ind < rp.num_p && num_total_p != 1)
    {
        ofile2.close();
        ofile3.close();
    }  
    efile.close();
    
//if error message file is empty it is deleted
    std::ifstream checkefile(efname);
    if(is_empty(checkefile)) delete_file(efname);
    else checkefile.close();
    
    return false;
}

//----------------------------------------------------------------------------------------
bool thread_split(double w2min, double w2max, runparams& rp, std::ofstream &ofile, bool header,
                  std::ofstream &efile)
{
//========================================================================================
// SETTING UP THE SAMPLING
//========================================================================================
    int num_log = int(rp.num_w2*.66);
    int num_int = rp.num_w2 - num_log;
    
    double loglintransition = (w2max+w2min)/2.;
    
    double log_spacing = pow(loglintransition/w2min, 1./(double(num_log) - 1.));
    double lin_spacing = (w2max-loglintransition)/double(num_int);
    
    if(header)
    {
        ofile << "# p = " << std::setprecision(12) << std::scientific << sqrt(rp.dcpar.eps*rp.dcpar.eps-1.)
              << "\n# Om0 | \tw2\t\tH_w2\t\tprobability ...\n";
    }
    ofile << std::setprecision(6) << std::scientific << rp.dcpar.Om0;
    
    for(int i=0; i< rp.num_w2; i++)
    {
        if(i < num_log) rp.dcpar.w2= w2min * pow(log_spacing,i);
        else rp.dcpar.w2= loglintransition + lin_spacing*(i-num_log+1);        
        
        double H_w2 = 0.;
        double error = 0.;
        double probability = 0.;
        int fail = 0;
        
        if((rp.dcpar.w2*rp.dcpar.Om0) < ((rp.dcpar.Om0 + rp.dcpar.eps -1.)*DC_FUN_W2SOFT)
               && rp.dcpar.eps > rp.dcpar.Om0
               && (rp.dcpar.eps > DC_FUN_eHARD || rp.dcpar.Om0 > 100.)                 
              )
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
            probability = 2.;
            printerror("in DCintegrator", efile);
            return true;
        }
        
        ofile << "\t" << std::scientific << rp.dcpar.w2
              << "\t" << H_w2 << "\t" << std::fixed << probability;
    }
    
    ofile << "\n";
    
    return false;
}


//========================================================================================
// INTERPOLATE TABLES
//========================================================================================
bool runmode_interpolate_tables(runparams& rp)
{
    std::cout << "define table:\n";
        
    interp_tables tab;
    
//     time_t start_time;
//     start_time = time(0);  
    
//     for (int i= 0; i< 10000000; i++)
//     {
//         double p= 0.001;
//         double om= 0.001;
//         double w2= .001;
//         double wH;
//         
//         tab.get_wH(p,om,w2,wH);
//     }
    
    
//     printfineline();
//     std::cout << "Computation completed\n";
//     std::cout << "Elapsed time: "
//     << (time(0)-start_time)/3600 << "h "
//     << ((time(0)-start_time)%3600)/60 << "m "
//     << (((time(0)-start_time)%3600)%60 ) << "s.\n";
    
    while(false)
    {
        double p= 2.e-4 * pow(.9/2.e-4, rand()/(double)RAND_MAX);
//         double p= .00788;
        double om= 2.e-4 * pow(.9/2.e-4, rand()/(double)RAND_MAX);
//         double om= .42 * pow(.98/.42, rand()/(double)RAND_MAX);
//         double om= .74;
        double w2= 2.e-4 * pow(1./2./2.e-4, rand()/(double)RAND_MAX);
//         double w2= .47;
        
        double wH;
        
//         std::cout << tab.test() << std::endl;
        
//         std::cout << "table defined\n";
        
//         std::cout << "Interpolating\n";
        
        tab.get_wH(p,om,w2,wH);
               
        
        rp.dcpar.w2 = w2;
        rp.dcpar.Om0= om;
        rp.dcpar.p_mom= p;
        rp.deduce_eps_beta();
        
        rp.dcpar.wmin = 1.e-4;
        
        double H_w2 = 0.;
        double error = 0.;
        double probability = 0.;
        int fail = 0;
        
        label_photons=1;
        
        if(DCintegrator(rp.dcpar, &H_w2, &error, &probability, &fail))
        {
            probability = 2.;
            printerror("in DCintegrator");
            return true;
        }
        
        std::cout << p << " " << om << " " << w2 << " * " << wH << " " << H_w2 << "\t" << std::fixed << probability ;
        if(fabs(wH/H_w2-1.) > 1.e-3) std::cout << " !!! ATTENZIONE !!! " << wH/H_w2-1.;
        
//         std::cout << std::endl;
    
        std::cin.get();
    }
    
    if(false)
    {
        
    //     std::ofstream ofile("test_p0.08.dat");
        std::ofstream ofile("test.dat");
        
        for(int i= 0; i<10000; i++)
        {
    //         double p= .1 * pow(.9/.1, rand()/(double)RAND_MAX);
            double p= 2.e-4 * pow(.1/2.e-4, rand()/(double)RAND_MAX);
    //         double p= .00419;
            
    //         double om= .1 * pow(.9/.1, rand()/(double)RAND_MAX);
            double om= 2.e-4 * pow(.1/2.e-4, rand()/(double)RAND_MAX);
    //         double om= .72;
            
            double eps= sqrt(p*p +1.);
            double w_crit = 0.5*(1. + p - eps)/om;
            double w2_max = w_crit < 1. ? 
                            1. + eps / om - 1./om : // wmax energy
                            (eps+p)/(eps-p + 2.*om); // w_max_constellations
            
            double w2= 2.e-4 * pow(w2_max/2.e-4, rand()/(double)RAND_MAX);
            
            double wH;
            
    //         std::cout << tab.test() << std::endl;
            
    //         std::cout << "table defined\n";
            
    //         std::cout << "Interpolating\n";
            
            tab.get_wH(p,om,w2,wH);
                
            
            rp.dcpar.w2 = w2;
            rp.dcpar.Om0= om;
            rp.dcpar.p_mom= p;
            rp.deduce_eps_beta();
            
            rp.dcpar.wmin = 1.e-4;
            
            double H_w2 = 0.;
            double error = 0.;
            double probability = 0.;
            int fail = 0;
            
            label_photons=1;
            
            if(DCintegrator(rp.dcpar, &H_w2, &error, &probability, &fail))
            {
                probability = 2.;
                printerror("in DCintegrator");
                return true;
            }
            
            if(probability < 1.e-18)
            ofile << p << " " << om << " " << w2 << "  " << wH/H_w2-1. << "  " << wH << "  " << H_w2 << " " << probability << "\n" /*<< std::fixed << probability*/ ;
            
            if(!(i%100))
            {
                std::cout << "file updated" << std::endl;
                ofile.flush();
            }
            
    //         if(wH/H_w2-1. > 3.e-2) std::cout << " !!! ATTENZIONE !!! " << wH/H_w2-1.;
            
    //         std::cout << std::endl;
        
    //         std::cin.get();
        }
        
        ofile.close();
    }
    
    
    if(true)
    {
        std::ifstream ifile("../Results/OUTPUT_omega1/p0.001_Om1..dat");
        std::ofstream ofile("../Results/OUTPUT_omega1/p0.001_Om1._Low.dat");
        
        std::string input; 
        std::getline(ifile,input);
        std::getline(ifile,input);
        std::getline(ifile,input);
        for(int i=0; i<4; i++)
        {ifile >> input;
        std::cout << input << std::endl;}
        
        double p= -1.+pow(std::stod(input),2);
        
        std::cout << "e= " << input;
        std::cout << "\np= " << p;
        
        std::getline(ifile,input);
        std::getline(ifile,input);
        
        for(int i=0; i<4; i++) ifile >> input;
        double om= std::stod(input);
        
        std::cout << "\nom= " << input;
        
        std::getline(ifile,input);
        std::getline(ifile,input);
        std::getline(ifile,input);
        std::getline(ifile,input);
        std::getline(ifile,input);
        
        while(true)
        {
            double w2;
            ifile >> w2;
            
            if(ifile.eof()) break;
            
            ofile << w2 << "\t"; 
            
            double wH=0.;
            
            if(tab.check_p_om_w(p,om,w2))
            {
                if(tab.get_wH(p,om,w2,wH))
                {
                    return true;
                }
            }
            
            ifile >> w2;// wH_tot
            std::getline(ifile,input);
            
            ofile << w2 << "\t"; //tot
            
            ofile << wH << "\t" << w2-wH << "\n";            
        }
 
        
        
        ifile.close();
        ofile.close();
    }
    
// Cannot be used I need the whole thing not only the low energy emissivity
//     if(true)
//     {
//         std::ifstream ifile("output/OUTPUT_omega1/CS_p0.5_Om1.dat");
//         std::ofstream ofile("output/OUTPUT_omega1/p0.5_Om1.dat_2");
//         
//         std::string input; 
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         for(int i=0; i<4; i++)
//         {ifile >> input;
//         std::cout << input << std::endl;}
//         
//         double p= -1.+pow(std::stod(input),2);
//         
//         std::cout << "e= " << input;
//         std::cout << "\np= " << p;
//         
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         
//         for(int i=0; i<4; i++) ifile >> input;
//         double om= std::stod(input);
//         
//         std::cout << "\nom= " << input;
//         
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         std::getline(ifile,input);
//         
//         while(true)
//         {
//             double w2;
//             ifile >> w2;
//             
//             if(ifile.eof()) break;
//             
//             ofile << w2 << "\t"; 
//             
//             double wH=0.;
//             
//             if(tab.check_p_om_w(p,om,w2))
//             {
//                 if(tab.get_wH(p,om,w2,wH))
//                 {
//                     return true;
//                 }
//             }
//             
//             ifile >> w2;// wH_tot
//             std::getline(ifile,input);
//             
// //             ofile << w2 << "\t"; //tot
//             
//             ofile << wH << /*"\t" << w2-wH << */"\n";            
//         }
//  
//         
//         
//         ifile.close();
//         ofile.close();
//     }
    
    
    return false;
}

//========================================================================================
// THERMAL AVERAGE
//========================================================================================
bool runmode_thermal_average(runparams& rp)
{
    std::cout << "define table:\n";
        
    interp_tables tab;
    
    std::cout << "select temperature:\ntheta_e= ";
    double theta_e;
    std::cin >> theta_e;
    
    std::cout << "select omega0:\nomega_0= ";
    double om0;
    std::cin >> om0;
    
    double xmin = 1.e-1, xmax = 15.;
    double numx = 50;
    
    double ln_p_min = log(sqrt(theta_e*xmin));
    double ln_p_max = log(sqrt(theta_e*xmax));
    
    double del_ln_p = (ln_p_max-ln_p_min)/(numx-1);
    
    double eps= sqrt(pow(exp(ln_p_max),2) +1.);
    double w_crit = 0.5*(1. + exp(ln_p_max) - eps)/om0;
    double w2_max = w_crit < 1. ? 
                    1. + eps / om0 - 1./om0 : // wmax energy
                    (eps+exp(ln_p_max))/(eps-exp(ln_p_max) + 2.*om0); // w_max_constellations
    
    std::stringstream name;
    name << "output/ThermalAvg_om_" << om0 << "_The_" << theta_e << ".dat";
                    
    std::ofstream ofile(name.str());
    
    double w2= 0.01;
        
    double wH_term = 0.;
    
    for(int i_w; i_w < 200; i_w++)
    {
//         double w2= 2.e-4 * pow(w2_max/2.e-4, i_w/99.);
//         double w2= 2.e-4 + (w2_max-2.e-4)*(i_w/199.);
        double w2= 2.e-4 + (.6-2.e-4)*(i_w/199.);
        
        double Norm= 0.;
        for(int i=0; i<numx; i++)
        {
            double p = exp(del_ln_p*i + ln_p_min);            
            double f = MaxwellJuttner(p, theta_e);        
            Norm += p*p*p * f;
        }
        Norm *= del_ln_p;
        
        double wH_term = 0.;
        
        for(int i=0; i<numx; i++)
        {
            double p = exp(del_ln_p*i + ln_p_min);
                            
            if(tab.check_p_om_w(p,om0,w2))
            {
                double f = MaxwellJuttner(p, theta_e);
           
                double wH;
                tab.get_wH(p,om0,w2,wH);
                
                wH_term += p*p*p * f * wH / Norm;
//                 wH_term += p*p*p * f;
            }
            // else w2 > wmax/2 hence wH = 0.;
        }
        
        double wH = 0.;
        if(tab.check_p_om_w(0.,om0,w2)) tab.get_wH(0.,om0,w2,wH);
        
        ofile << w2 << "\t" << wH_term*del_ln_p << "\t" << wH << std::endl;
    }
                    
    ofile.close();
    
    return false;
}

//========================================================================================
// GAUNT FACTOR
//========================================================================================
bool runmode_Gaunt_factor(runparams& rp)
{
//     bool is_customSED = true;
    bool is_customSED = false;
    
    std::cout << "define table:\n";
        
    interp_tables tab;
    
    double theta_e = 1.e-3;
    double theta_g = 1.e-3;
    double mu = 0.;
    
    if(is_customSED)
    {
        theta_e= theta_g = 0.01;
    }
    else
    {
        std::cout << "select electron temperature:\ntheta_e= ";
        std::cin >> theta_e;
        theta_g = theta_e;
    }
//     
//     std::cout << "select photon temperature:\ntheta_g= ";
//     std::cin >> theta_g;
    
// determine electron thermal average boundaries --------------------------------------
    double xemin = 1.e-3, xemax = 30.;
    double numxe = 500.;
    
    double ln_p_min = log(sqrt(theta_e*xemin));
    double ln_p_max = log(sqrt(theta_e*xemax));
    
    double del_ln_p = (ln_p_max-ln_p_min)/(numxe-1);
    
// determine MaxwellJuttner normalization ---------------------------------------------
    double Norm= 0.;
    for(int i=0; i<numxe; i++)
    {
        double p = exp(del_ln_p*i + ln_p_min);            
        double f = MaxwellJuttner(p, theta_e);        
        Norm += p*p*p * f;
    }
    Norm *= del_ln_p;
    
// determine photon thermal average boundaries ----------------------------------------
    double numxg = 2000.;
    double xgmax = 40.;
    double xmin = 1.e-4;
    
    double ln_x0_min = log(xmin);
    double ln_x0_max = log(xgmax);
    
    double del_ln_x0 = (ln_x0_max-ln_x0_min)/(numxg-1);
        
    double Norm_pl= 0.;
    for(int i_x0= 0; i_x0 < numxg; i_x0++)
    {
        double x0 = exp(del_ln_x0*i_x0 + ln_x0_min);
        
        double om0 = x0 * theta_g;
        
        Norm_pl += pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0, mu));
        
//         std::cout << x0 << " " << pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0, mu)) << "\n";
    }
    Norm_pl*=del_ln_x0;
    
    std::cout << theta_g << " " << Norm_pl << std::endl;
    
    
// open output file -------------------------------------------------------------------
    std::stringstream name;
    std::string nameadd= "";
    if(is_customSED) nameadd= "_QS";
    name << "output/GauntFactor_Thg_" << theta_g << "_The_" << theta_e << "_mu_" << mu << nameadd << ".dat";
//     name << "output/GauntFactor_Thg_" << theta_g << "_The_" << theta_e << "_mu_" << mu << nameadd << "_2x2.dat";
    
//     name << "output/single_x2.dat";
                    
    std::ofstream ofile(name.str());
 
// input for stationary state ---------------------------------------------------------
    std::ifstream ifile("SoftPhotons/Quasi-stationary-Solution.The_0.01_stim.dat");
    if(!ifile.is_open())
    {
        printerror("SoftPhotons/Quasi-stationary-Solution.The_0.01_stim.dat cannot be open");
        exit(1);
    }
        
    std::string header;
    for(int i= 0; i<2; i++) getline(ifile, header);
    
    std::vector<double> xQS, appQS, numQS;
    while(true)
    {
        double temp;
        ifile >> temp;
        
        if(ifile.eof()) break;
        
        std::cout << temp << " ";
        
        xQS.push_back(temp);
        
        ifile >> temp;
        appQS.push_back(temp);
        
        std::cout << temp << " ";
        
        ifile >> temp;
        numQS.push_back(temp);  
        
        std::cout << temp << "\n";
        
        for(int i=3; i<8; i++)
        {
            ifile >> temp;
//             std::cout << temp << std::endl;
        }
//         exit(1);
    }
    ifile.close();
    
    
// cycle over points for plot ---------------------------------------------------------
    int num_x2 = is_customSED? xQS.size()-1 : 200;
    int first_ix2= is_customSED? 300 : 0;
    
    for(int i_x2= first_ix2; i_x2 < num_x2; i_x2++)
    {
        double x2= is_customSED? xQS[i_x2] : 1.e-3 *pow(22./1.e-3,i_x2/199.);
        
    // forward process -------------------------------------------------------------
        double ln_x0_min = log(x2+xmin);
//         double ln_x0_min = log(2.*x2);
        double ln_x0_max = log(xgmax);
        
        double del_ln_x0 = (ln_x0_max-ln_x0_min)/(numxg-1);
        
        std::cout<< del_ln_x0 << std::endl;
        
    // integral over x0 ------------------------------------------------------------
        double gaunt = 0.;
        double gauntnum = 0.;
        double gauntconst = 0.;
        double gaunt_aprx = 0.;
        double gaunt_aprx_th = 0.;
        
        numxg = is_customSED? xQS.size()-1 : numxg;
        for(int i_x0= is_customSED? i_x2 : 0; i_x0 < numxg; i_x0++)
        {
            double x0 = is_customSED? xQS[i_x0] : exp(del_ln_x0*i_x0 + ln_x0_min);
            
            if(is_customSED) del_ln_x0 = (log(xQS[i_x0+1])-log(x0));
            
//             std::cout << del_ln_x0 << " " << xQS[i_x0+1] << " " << x0 << std::endl;
            
//             exit(1);z
//             x0 = 12.;
            
            double om0 = x0 * theta_g;
            double w2 = x2/x0;
            
//             std::cout << "\n* " << w2 << " " << x2 << " " << x0 << " " << om0 << std::endl<< std::endl;
            
            
            double wH_term = 0.;
            double p3_f, wH;
            
            double gaunt_therm_aprx = 0.;
        
            for(int i_p=0; i_p<numxe; i_p++)
            {
                double p = exp(del_ln_p*i_p + ln_p_min);
                p3_f = p*p*p * MaxwellJuttner(p, theta_e)/Norm;
            
                if(tab.check_p_om_w(p,om0,w2))
                {
                    tab.get_wH(p,om0,w2,wH);
                    
                    wH_term += p3_f * wH;
    //                 wH_term += p*p*p * f;
                }
                
                gaunt_therm_aprx += p3_f * DC_Gaunt_inverse_AR(om0, sqrt(p*p+1.));
                
//                 else w2 > wmax/2 hence wH = 0.;
                
//                 ofile << p << "\t" << pow(x0,5) * Planckian(x0) * (1.+Planckian(x0-x2)) << "\t" << p*p*p * f / Norm << "\t" << wH << std::endl;
            }
            
            gaunt_therm_aprx *= w2>.5 ? 0. : w2*H_Gould(w2);
            double gaunt_therm_aprx_th = w2>.5 ? 0. : w2*H_Gould(w2) 
                                                      * DC_Gaunt_th_inverse(om0, theta_e);
//             exit(1);
            
//             ofile << x0 << "\t" << pow(x0,5) * Planckian(x0) /** (1.+Planckian(x0-x2))*/ << "\t" << wH_term * del_ln_p << std::endl;
            
            if(!is_customSED)
            {
                gaunt += pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0-x2, mu)) 
                     * wH_term * del_ln_p;
                     
//                 std::cout << mu << ", " << 
//                             pow(x0,5) << ", " <<
//                             Planckian(x0, mu) << ", " <<
//                             (1.+Planckian(x0-x2, mu)) << ", " <<
//                             wH_term << ", " <<
//                             del_ln_p << ", " <<
//                             del_ln_x0 << std::endl;
            
                gaunt_aprx += pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0-x2, mu))
                            * gaunt_therm_aprx * del_ln_p;
                            
                gaunt_aprx_th += pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0-x2, mu))
                                * gaunt_therm_aprx_th;
            }
            else
            {
                mu= appQS[i_x0];
//                 mu= 0;
                gaunt += pow(x0,5) * Planckian(x0, mu) * (1.+ (x0-x2 < xQS[0]? 0 : Planckian(x0-x2, mu))) 
                     * wH_term * del_ln_p * del_ln_x0;
                     
//                 std::cout << mu << ", " << 
//                             pow(x0,5) << ", " <<
//                             Planckian(x0, mu) << ", " <<
//                             (1.+Planckian(x0-x2, mu)) << ", " <<
//                             wH_term << ", " <<
//                             del_ln_p << ", " <<
//                             del_ln_x0 << std::endl;
                     
                mu= numQS[i_x0];
                
//                 mu=0;
                gauntnum += pow(x0,5) * Planckian(x0, mu) * (1.+(x0-x2 < xQS[0]? 0 : Planckian(x0-x2, mu))) 
                     * wH_term * del_ln_p * del_ln_x0;
                     
//                 std::cout << mu << ", " << 
//                             pow(x0,5) << ", " <<
//                             Planckian(x0, mu) << ", " <<
//                             (1.+Planckian(x0-x2, mu)) << ", " <<
//                             wH_term << ", " <<
//                             del_ln_p << ", " <<
//                             del_ln_x0 << std::endl<< std::endl;
                     
                mu= appQS[appQS.size()-1];
                
//                 std::cout << " mu " << mu 
//                           << " " << Planckian(x0, mu) * (1.+(x0-x2 < xQS[0]? 0 : Planckian(x0-x2, mu))) 
//                           << " " << Planckian(x0, 0) * (1.+(x0-x2 < xQS[0]? 0 : Planckian(x0-x2, 0))) 
//                           << " " << exp(-mu)
//                           << std::endl;
                
//                 mu=0;
                gauntconst += pow(x0,5) * Planckian(x0, mu) * (1.+(x0-x2 < xQS[0]? 0 : Planckian(x0-x2, mu))) 
                     * wH_term * del_ln_p * del_ln_x0;
            }
            
        }
        
    // backward process ------------------------------------------------------------
        //It should not be a thing if I did my math right
//         ln_om_min = log(xmin);
        
//         ofile.close();
//         exit(1);
        
        if(!is_customSED)
        ofile << x2 << "\t" << gaunt*del_ln_x0 << "\t" 
                            << gaunt_aprx*del_ln_x0 << "\t" 
                            << gaunt_aprx_th*del_ln_x0 << "\t"
                            << DC_Gaunt_CosmoTherm(x2, theta_e, theta_g) << "\t"
                            /*<< wH */<< std::endl;
        else
        ofile << x2 << "\t" << DC_Gaunt_CosmoTherm(x2, theta_e, theta_g) * exp(-appQS[appQS.size()-1]*1.01472) << "\t"
                            << gaunt << "\t"
//                             << gauntnum << "\t"
                            << gauntconst << "\t"
                            /*<< wH */<< std::endl;
    }
        
// close output file ------------------------------------------------------------------
    ofile.close();
    
    return false;
}

//========================================================================================
// GAUNT FACTOR SOFT
//========================================================================================
bool runmode_Gaunt_factor_soft(runparams& rp)
{
// run parameters, they should be fine, but might need to be modified -----------------
    double pmin= 1.e-2, pmax= 1.e4;
    double omin= 1.e-8, omax= 1.e4;
    
    double themin= 2.e-7, themax= 1.e-3;
    double thgmin= 2.e-7, thgmax= 1.e-3;
    
    double nump= 200, numo= 400;
    double numthe= 300, numthg= 300;
    
// determine electron thermal average boundaries --------------------------------------
    double xemin = 1.e-3, xemax = 30.;
    double numxe = 500.;

// determine photon thermal average boundaries ----------------------------------------
    double numxg = 500.;
    double xgmin= .1, xgmax = 40.;
    double xmin = 1.e-4;
    
// other parameters needed, do not touch ----------------------------------------------
    rp.dcpar.w2= 1.e-5;
    rp.dcpar.wmin = 1.e-6;
    
// vectors to store the stuff ---------------------------------------------------------
    std::vector<double> ps, omegas, gaunts;
    auto vector_index = [numo](int i_p, int i_om)
    {
        int ind = i_p*numo + i_om;    
        return ind;
    };
    
    auto is_double_diff = [](double a, double b)
    {
        return std::fabs(a-b)/(a+b) > 1.e-5;
    };
    
// try to open the dirac delta file and choose runmode accordingly --------------------
    std::ifstream ifile("output/Gaunt_soft.dat");
    if(ifile.is_open()) // running in thermal average mode
    {
        printfineline();
        std::cout << "Running in thermal average mode\n";
        
    // Reading file
        std::string header;
        for(int i= 0; i<7; i++) getline(ifile, header);
        
        double input;
        ifile >> input; // get rid of the first 0
        
        for(int io=0; io<numo; io++)
        {
            double o = omin * pow(omax/omin, double(io)/double(numo-1));
            ifile >> input;
            if(is_double_diff(input,o))
            {
                std::stringstream mess;
                mess << "calculated and retrieved omega don't match\nnew= " << o
                     << ",\told= " << input;
                printerror(mess.str());
                return true;
            }
            omegas.push_back(o);
        }
        
        for(int ip=0; ip<nump; ip++)
        {
            double p = pmin * pow(pmax/pmin, double(ip)/double(nump-1));
            
            ifile >> input;
            if(is_double_diff(input,p))
            {
                std::stringstream mess;
                mess << "calculated and retrieved p don't match\nnew= " << p
                     << ",\told= " << input;
                printerror(mess.str());
                return true;
            }
            
            ps.push_back(p);
            
            for(int io=0; io<numo; io++)
            {
                ifile >> input;
                gaunts.push_back(input);
            }
        }
        ifile.close();
        
    // thermally average electrons ----------------------------------------------------
        std::ofstream ofile("output/Gaunt_soft_the.dat");
    
        ofile << "# Soft w2 exact gaunt factor as a function of (theta_e,omega)\n";
        ofile << "# the file is structured as:\n";
        ofile << "# 0, omega_0, ..., omega_N\n";
        ofile << "# theta_e_0, G(theta_e_0,o_0), ..., G(theta_e_0,o_N)\n";
        ofile << "# ...\n";
        ofile << "# theta_e_M, ...\n#\n";
        
        ofile << "0";
        for(int io=0; io<numo; io++)
        {
            ofile << "\t" << omegas[io];
        }
        ofile << std::endl;
        
        for(int it=0; it<numthe; it++)
        {
            std::cout << "\rthe: " << it+1 << "/" << numthe;
            
            double theta_e = themin * pow(themax/themin, double(it)/double(numthe-1));
            
            ofile << theta_e;
            
            double ln_p_min = log(sqrt(theta_e*xemin));
            double ln_p_max = log(sqrt(theta_e*xemax));
    
            double del_ln_p = (ln_p_max-ln_p_min)/(numxe-1);
    
        // determine MaxwellJuttner normalization -------------------------------------
            double Norm= 0.;
            for(int i=0; i<numxe; i++)
            {
                double p = exp(del_ln_p*i + ln_p_min);            
                double f = MaxwellJuttner(p, theta_e);        
                Norm += p*p*p * f;
            }
            Norm *= del_ln_p;
            
            
            for(int io=0; io<numo; io++)
            {
                double wH_term = 0.;
                double p3_f;
            
                for(int ip=0; ip<numxe; ip++)
                {
                    double p = exp(del_ln_p*ip + ln_p_min);
                    p3_f = p*p*p * MaxwellJuttner(p, theta_e)/Norm;
                
                    int i_p = std::max(0., floor(log(p/pmin)/log(pmax/pmin) * (nump-1)));
                    
                    if(p > pmax)
                    {
                        std::stringstream mess;
                        mess << "table run out of p's. Required p= " << p << ", maximum p= " << pmax;
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    if((p < ps[i_p] || p > ps[i_p+1]) && p>=ps[0])
                    {
                        std::stringstream mess;
                        mess << "p was not retrieved correctly, index= " 
                             <<i_p << ": " << ps[i_p] << " !< " << p << " !< " <<ps[i_p+1];                        
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    double x= p-ps[i_p];
                    
                    double gaunt =   gaunts[vector_index(i_p,   io)]*(1.-x) 
                                   + gaunts[vector_index(i_p+1, io)]*x;
                    
                    wH_term += p3_f * gaunt;
                    
                    
    //                 else w2 > wmax/2 hence wH = 0.;
                    
    //                 ofile << p << "\t" << pow(x0,5) * Planckian(x0) * (1.+Planckian(x0-x2)) << "\t" << p*p*p * f / Norm << "\t" << wH << std::endl;
                }
                
                ofile << "\t" << wH_term * del_ln_p;
            }
            ofile << std::endl;        
        }
        
        ofile.close();
        
    // thermally average photons ------------------------------------------------------
        ofile.open("output/Gaunt_soft_thg.dat");
    
        ofile << "# Soft w2 exact gaunt factor as a function of (theta_g,p)\n";
        ofile << "# the file is structured as:\n";
        ofile << "# 0, p_0, ..., p_N\n";
        ofile << "# theta_g_0, G(theta_g_0,p_0), ..., G(theta_g_0,p_N)\n";
        ofile << "# ...\n";
        ofile << "# theta_g_M, ...\n#\n";
        
        ofile << "0";
        for(int ip=0; ip<numo; ip++)
        {
            ofile << "\t" << ps[ip];
        }
        ofile << std::endl;
        
        for(int it=0; it<numthe; it++)
        {
            std::cout << "\rthg: " << it+1 << "/" << numthg;
            
            double theta_g = thgmin * pow(thgmax/thgmin, double(it)/double(numthg-1));
            
            ofile << theta_g;
            
            double ln_x0_min = log(xgmin);
            double ln_x0_max = log(xgmax);
            
            double del_ln_x0 = (ln_x0_max-ln_x0_min)/(numxg-1);
        
        // integral over x0 ------------------------------------------------------------

            for(int ip=0; ip<nump; ip++)
            {
                double wH_term = 0.;
                double o5_nplnpl;
            
                for(int i_x0= 0; i_x0 < numxg; i_x0++)
                {
                    double x0 = exp(del_ln_x0*i_x0 + ln_x0_min);
                    
                    double om0 = x0 * theta_g;
                    double mu= 0.;
            
                    o5_nplnpl = pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0, mu));
                    
                    int i_o = std::max(0., floor(log(om0/omin)/log(omax/omin) * (numo-1)));
            
                    if(om0 > omax)
                    {
                        std::stringstream mess;
                        mess << "table run out of omega's. Required om= " << om0 << ", maximum om= " << omax;
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    if((om0 < omegas[i_o] || om0 > omegas[i_o+1]) && om0>=omegas[0])
                    {
                        std::stringstream mess;
                        mess << "om0 was not retrieved correctly, index= " 
                             <<i_o << ": " << omegas[i_o] << " !< " << om0 << " !< " <<omegas[i_o+1];                        
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    double x= om0-omegas[i_o];
                    
                    double gaunt =   gaunts[vector_index(ip, i_o  )]*(1.-x) 
                                   + gaunts[vector_index(ip, i_o+1)]*x;
                    
                    wH_term += o5_nplnpl * gaunt;
                    
                }
                
                ofile << "\t" << wH_term * del_ln_x0;
            }
            ofile << std::endl;        
        }
        
        ofile.close();
        
    // gould limit photon thermal average ---------------------------------------------
        
        double Gaunt= 0.;
        double o2_c= 1.e-4;
        double thg_c= 1.e-7;
        double p_c= 1.e-4;
        
        double ln_x0_min = log(2.*o2_c*thg_c);
        double ln_x0_max = log(xgmax);
            
        double del_ln_x0 = (ln_x0_max-ln_x0_min)/(numxg-1);
        double wH_term = 0.;
        double o5_nplnpl;
                
        for(int i_x0= 0; i_x0 < numxg; i_x0++)
        {
            double x0 = exp(del_ln_x0*i_x0 + ln_x0_min);
            
            double om0 = x0 * thg_c;
            double w2= o2_c/om0;

            double mu= 0.;
    
            o5_nplnpl = pow(x0,5) * Planckian(x0, mu) * (1.+Planckian(x0*(1-w2), mu));
            
        // determine omega index ------------------------------------------------------
            int i_o = std::max(0., floor(log(om0/omin)/log(omax/omin) * (numo-1)));
    
            if(om0 > omax)
            {
                std::stringstream mess;
                mess << "table run out of omega's. Required om= " << om0 << ", maximum om= " << omax;
                printerror(mess.str());
                
                return true;
            }
            
            if((om0 < omegas[i_o] || om0 > omegas[i_o+1]) && om0>=omegas[0])
            {
                std::stringstream mess;
                mess << "om0 was not retrieved correctly, index= " 
                        <<i_o << ": " << omegas[i_o] << " !< " << om0 << " !< " <<omegas[i_o+1];                        
                printerror(mess.str());
                
                return true;
            }
        
        // determine p index ----------------------------------------------------------
            int i_p = std::max(0., floor(log(p_c/pmin)/log(pmax/pmin) * (nump-1)));
                    
            if(p_c > pmax)
            {
                std::stringstream mess;
                mess << "table run out of p's. Required p= " << p_c << ", maximum p= " << pmax;
                printerror(mess.str());
                
                return true;
            }
            
            if((p_c < ps[i_p] || p_c > ps[i_p+1]) && p_c>=ps[0])
            {
                std::stringstream mess;
                mess << "p was not retrieved correctly, index= " 
                        <<i_p << ": " << ps[i_p] << " !< " << p_c << " !< " <<ps[i_p+1];                        
                printerror(mess.str());
                
                return true;
            }
            
            double xo= om0-omegas[i_o];
            double xp= p_c-ps[i_p];
            
            double gaunt =   (  
                                gaunts[vector_index(i_p  , i_o)]*(1.-xp) 
                              + gaunts[vector_index(i_p+1, i_o)]*xp
                             ) * (1.-xo)
                           + (
                                gaunts[vector_index(i_p  , i_o+1)]*(1.-xp) 
                              + gaunts[vector_index(i_p+1, i_o+1)]*xp
                             ) * xo;
            
            wH_term += o5_nplnpl * gaunt * H_Gould(w2);
            
        }
        
        Gaunt = wH_term * del_ln_x0;
        
    // custom stationary state solution -----------------------------------------------
    {
        ofile.open("output/Gaunt_soft_stationary_state_Th0.01.dat");
        double thQS= 0.01;
    
        ofile << "# Theta= 0.01\n";
        ofile << "# x2\tCosmoTherm\tApprox\tNumerical\n";

        ifile.open("SoftPhotons/Quasi-stationary-Solution.The_0.01_stim.dat");
        if(!ifile.is_open())
        {
            printerror("SoftPhotons/Quasi-stationary-Solution.The_0.01_stim.dat cannot be open");
            exit(1);
        }
        
        for(int i= 0; i<1; i++) getline(ifile, header);
        
        std::vector<double> xQS, appQS, numQS;
        while(true)
        {
            double temp;
            ifile >> temp;
            
            if(ifile.eof()) break;
            
            xQS.push_back(temp);
            
            ifile >> temp;
            appQS.push_back(temp);
            
            ifile >> temp;
            numQS.push_back(temp);            
        }
        ifile.close();
        
        
    // determine MaxwellJuttner normalization -------------------------------------
        double Norm= 0.;
        double ln_p_min = log(sqrt(thQS*xemin));
        double ln_p_max = log(sqrt(thQS*xemax));

        double del_ln_p = (ln_p_max-ln_p_min)/(numxe-1);
        
        for(int i=0; i<numxe; i++)
        {
            double p = exp(del_ln_p*i + ln_p_min);            
            double f = MaxwellJuttner(p, thQS);        
            Norm += p*p*p * f;
        }
        Norm *= del_ln_p;
        
        
        for(int i_x2= 0; i_x2 < xQS.size(); i_x2++)
        {
            double x2= xQS[i_x2];
        }
        ofile.close();
    }
        
        
        
        
        for(int it=0; it<numthe; it++)
        {
            
            
            /*for(int io=0; io<numo; io++)
            {
                double wH_term = 0.;
                double p3_f;
            
                for(int ip=0; ip<numxe; ip++)
                {
                    double p = exp(del_ln_p*ip + ln_p_min);
                    p3_f = p*p*p * MaxwellJuttner(p, theta_e)/Norm;
                
                    int i_p = std::max(0., floor(log(p/pmin)/log(pmax/pmin) * (nump-1)));
                    
                    if(p > pmax)
                    {
                        std::stringstream mess;
                        mess << "table run out of p's. Required p= " << p << ", maximum p= " << pmax;
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    if((p < ps[i_p] || p > ps[i_p+1]) && p>=ps[0])
                    {
                        std::stringstream mess;
                        mess << "p was not retrieved correctly, index= " 
                             <<i_p << ": " << ps[i_p] << " !< " << p << " !< " <<ps[i_p+1];                        
                        printerror(mess.str());
                        
                        return true;
                    }
                    
                    double x= p-ps[i_p];
                    
                    double gaunt =   gaunts[vector_index(i_p,   io)]*(1.-x) 
                                   + gaunts[vector_index(i_p+1, io)]*x;
                    
                    wH_term += p3_f * gaunt;
                    
                    
    //                 else w2 > wmax/2 hence wH = 0.;
                    
    //                 ofile << p << "\t" << pow(x0,5) * Planckian(x0) * (1.+Planckian(x0-x2)) << "\t" << p*p*p * f / Norm << "\t" << wH << std::endl;
                }
                
                ofile << "\t" << wH_term * del_ln_p;
            }
            ofile << std::endl;  */      
        }
        
        ofile.close();
        
    }
    else // running in dirac delta mode
    {
        printfineline();
        std::cout << "Running in dirac delta mode\n";
        
        ifile.close();
        
        std::ofstream ofile("output/Gaunt_soft.dat");
    
        ofile << "# Soft w2 exact gaunt factor as a function of (p,omega)\n";
        ofile << "# the file is structured as:\n";
        ofile << "# 0, omega_0, ..., omega_N\n";
        ofile << "# p_0, G(p_0,o_0), ..., G(p_0,o_N)\n";
        ofile << "# ...\n";
        ofile << "# p_M, ...\n#\n";
        
        ofile << std::setprecision(6);
        
        ofile << "0";
        for(int io=0; io<numo; io++)
        {
            double o = omin * pow(omax/omin, double(io)/double(numo-1));
            ofile << "\t" << o;
        }
        ofile << std::endl;
        
        for(int ip=0; ip<nump; ip++)
        {
            std::cout << "\r" << ip+1 << "/" << nump;
            
            rp.dcpar.p_mom = pmin * pow(pmax/pmin, double(ip)/double(nump-1));
            rp.deduce_eps_beta();
            ofile << rp.dcpar.p_mom;
            
            for(int io=0; io<numo; io++)
            {
                rp.dcpar.Om0 = omin * pow(omax/omin, double(io)/double(numo-1));
                
                double H_w2 = 0.;
                double error = 0.;
                double probability = 0.;
                int fail = 0;
            
                if((rp.dcpar.w2*rp.dcpar.Om0) < ((rp.dcpar.Om0 + rp.dcpar.eps -1.)*DC_FUN_W2SOFT)
                && rp.dcpar.Om0 < 50.
                && rp.dcpar.eps > DC_FUN_eHARD                 
                )
                {
                    double w1_a= 1.;
                    double w1_b= /*rp.dcpar.eps / rp.dcpar.Om0*/ 4.*rp.dcpar.eps*rp.dcpar.eps/(1+4*rp.dcpar.eps*rp.dcpar.Om0);
                    
                    H_w2 = Integrate_using_Patterson_adaptive(w1_a, w1_b,
                                                    DC_FUN_EPSREL, 1.e-60,
                                                    &Gsoft_ur,
                                                    &rp.dcpar
                                                    );
                }
                else if(DCintegrator(rp.dcpar, &H_w2, &error, &probability, &fail))
                {
                    probability = 2.;
                    printerror("in DCintegrator");
                    return true;
                }
                
                ofile << "\t" << H_w2;
            }
            ofile << std::endl;        
        }
        
        ofile.close();
    }

    std::cout << "\rDone. Have a great day :)" << std::endl;
    
    return false;
}

//========================================================================================
// CONSOLIDATE TABLES
//========================================================================================
bool runmode_consolidate_tables(runparams& rp)
{
    std::cout << "define table:\n";
        
    consolidate_table_data tabA("A"), tabBlow("Blow"), tabBhi("Bhi");

    tabA.consolidate();
    std::cout << "A: OK" << std::endl << std::endl;
    tabBlow.consolidate();
    std::cout << "Bh: OK" << std::endl << std::endl;
    tabBhi.consolidate();
    std::cout << "Bl: OK" << std::endl << std::endl;
    
    return false;
}




















