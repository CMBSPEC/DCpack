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

int dbg = 0;
int vrb = 1;

int main(int argc, char *argv[])
{
/************************************************
    INITIALIZATION
************************************************/
    time_t start_time;
    start_time = time(0);

    runparams rp;
    
//flags specify mode in which the program has to run
    bool is_singlew2 = false;
    
//Command line parameters handling
    int opt;
    while((opt = getopt(argc, argv, "d:v:wf:h")) != -1) {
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
                
            case 'h':
                std::cout << "Calculates DC scattering emissivity (a.k.a. single photon kernel).\n"
                          << "Usage: DCcalc [OPTIONS]\n"
                          << "  -f <file> \tParameter file name\n"
                          << "  -w \t\tIntegrates the emissivity for a single w2 value\n"
                          << "  -d <int>  \tDebug level\n"
                          << "  -v <int>  \tVerbosity level\n"
                          << "  -h\t\tShow this help text and exit\n";
                return 1;
        }
    }
    
//Greeting message
    if(vrb>0)
    {
        std::cout << "======================================================================\n";
        std::cout << "                                DCcalc                                \n";
        printfineline();
        
        if(is_singlew2) std::cout << "Running in single w2 mode\n\n";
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
        std::cout << "  eps  = " << rp.dcpar.eps  << std::endl;
        std::cout << "  beta = " << rp.dcpar.beta << std::endl;
        std::cout << "  Om0  = " << rp.dcpar.Om0  << std::endl;
        std::cout << "  w2   = " << rp.dcpar.w2   << std::endl;
        std::cout << "  wmin = " << rp.dcpar.wmin << std::endl;
        std::cout << "  number of sample points = " << rp.num_points << std::endl;
        
        printthickline();
        std::cout << "Now computing the integrals\n";
    }
    start_time=time(0);

//To keep main tidy the function DCintegrator deals with all preliminary calculations
//and calls CUBA.
//The output is saved in the variable H_w2
    std::vector <double> v_H_w2;
    std::vector <double> v_w2;
    
//I don't want to end up integrating a single point,
//therefore I keep w2 clear of the extremes by an amount shy*wmin
    double w2_min = rp.shy * rp.dcpar.wmin;
    
//w2 is not only bounded from below: it must also not exceed the total energy 
//of the initial system.
    double w2_max = is_singlew2 ? 
                    rp.dcpar.w2 :
                      1.
                    + 1./sqrt(1.-rp.dcpar.beta*rp.dcpar.beta) /rp.dcpar.Om0
                    - rp.shy * rp.dcpar.wmin
                    - 1./rp.dcpar.Om0;
                    
//I start from w2_max and work my way down
//the loop starts with the value that were se _before_ the loop, and update them
//at the end.
//This prevent some code repetition due to the single w2 mode.
    rp.dcpar.w2 = w2_max;
    
    int count = is_singlew2?
                1 :
                rp.num_points;    
    
    for(int i= count; i>0; i--)
    {
        double H_w2 = 0.;
        
        if(DCintegrator(rp.dcpar, &H_w2))
        {
            std::cerr << "ERROR occurred in DCintegrator\n";
            return 1;
        }        
        
//sample point and values are saved in two vectors
        v_H_w2.push_back(H_w2);
        v_w2.push_back(rp.dcpar.w2);
        
//if we are running in single w2 mode we exit the loop
        if(is_singlew2) break;
        
//sample point is updated for the next round
        rp.dcpar.w2 =   (w2_max - w2_min)/(double(count) - 1.) * (double(i) - 2.) 
                      + w2_min;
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
    
//We save the output vectors in the file
    if(vrb>0)
    {
        printthickline();
        std::cout << "Now writing output in: " << rp.get_of_name() << "\n";
    }
    
    for(int i = 0; i < v_w2.size(); i++)
    {
        of_1phKern << v_w2[i] << "\t" << v_H_w2[i] << std::endl;
    }
    
    of_1phKern.close();

    if(vrb>0)
    {
        printthickline();
    }

    return 0;
}
