#include <iostream>
#include <string.h>
#include <time.h>
#include <vector>

#include "setupfunctions.h"
#include "runmodes.h"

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

int label_photons = 0;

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
bool is_inverse_process = false;
bool start_at_2w2 = false;
bool scatter_out = false;

std::vector<SplineSet> DiLogSPL; //Dilogarithm is needed for radiative corrections.

std::string mode;


int main(int argc, char *argv[])
{
//Initialization
    runparams rp;
    
//Command line parameters handling
    if(getoptions(argc, argv, rp)) return 1;
    
//Greeting message
    if(vrb>0) printgreetings();
    
//read_input
    if(rp.read_input()) exit_failure();
    
//Calculations
    if(mode=="generate-scripts")
    {
        if(runmode_generate_scripts(rp)) exit_failure();
    }
    else if(mode=="multithread-split")
    {
        if(runmode_multithread_split(rp)) exit_failure();
    }
    else if(mode=="interpolate-tables")
    {
        if(runmode_interpolate_tables(rp)) exit_failure();
    }
    else if(mode=="consolidate-tables")
    {
        if(runmode_consolidate_tables(rp)) exit_failure();
    }
    else if(mode=="thermal-average")
    {
        if(runmode_thermal_average(rp)) exit_failure();
    }
    else if(mode=="gaunt-factor")
    {
        if(runmode_Gaunt_factor(rp)) exit_failure();
    }
    else if(mode=="gaunt-factor-soft")
    {
        if(runmode_Gaunt_factor_soft(rp)) exit_failure();
    }
    else
    {
        if(runmode_standard(rp)) exit_failure();
    }
    
//Exit
    if(vrb>0) print_graceful_exit();
    return 0;
}
