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
    
        if(vrb>0)
    {
        std::cout << "=================================================\n";
    }

    runparams rp;
    
//Command line parameters handling
    int opt;
    while((opt = getopt(argc, argv, "v:d:hf:")) != -1) {
        switch(opt){
            case 'd': //debugging option.
                dbg = atoi(optarg);
                break;
                
            case 'v': // verbosity level. 0= output suppressed
                vrb = atoi(optarg);
                break;
                
            case 'f':
                rp.f_name = optarg;
                rp.is_parsefile=true;
                break;
                
            case 'h':
                std::cout << "Calculates DC scattering emissivity (a.k.a. single photon kernel).\n"
                          << "Usage: [XXX] [OPTION...]\n"
                          << "  -d\tDebug\n  -f <file> \toutput file name\n";
                return 1;
        }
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
        std::cout << "-------------------------------------------------\n";
        std::cout << "Setup completed\n";
        std::cout << "Elapsed time: "
        << (time(0)-start_time)/3600 << "h "
        << ((time(0)-start_time)%3600)/60 << "m "
        << (((time(0)-start_time)%3600)%60 ) << "s.\n";
        
        std::cout << "The run parameters are\n";
        std::cout << "  eps  = " << rp.dcpar.eps  << std::endl;
        std::cout << "  beta = " << rp.dcpar.beta << std::endl;
        std::cout << "  Om0  = " << rp.dcpar.Om0  << std::endl;
        std::cout << "  w2   = " << rp.dcpar.w2   << std::endl;
        std::cout << "  wmin = " << rp.dcpar.wmin << std::endl;
        
        std::cout << "\n=================================================\n";
        std::cout << "Now computing the integrals\n";
    }
    start_time=time(0);

//To keep main tidy the function DCintegrator deals with all preliminary calculations
//and calls CUBA.
//The output is saved in the variable H_w2
    double H_w2;
    if(DCintegrator(rp.dcpar, &H_w2))
    {
        std::cerr << "ERROR occurred in DCintegrator\n";
        return 1;
    }

    if(vrb>0)
    {
        std::cout << "-------------------------------------------------\n";
        std::cout << "Calculation completed\n";
        std::cout << "Elapsed time: "
        << (time(0)-start_time)/3600 << "h "
        << ((time(0)-start_time)%3600)/60 << "m "
        << (((time(0)-start_time)%3600)%60 ) << "s.\n";
//        std::cout << "Now computing the integrals:";
    }
    
//... very important output ...

    std::cout << rp.is_parsefile << rp.dcpar.eps << std::endl;
    
    of_1phKern << "pippo";
    
    of_1phKern.close();

    return 0;
}
