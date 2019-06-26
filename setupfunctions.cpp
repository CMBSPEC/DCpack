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

//---------------------------------------------------------------------------------------

bool runparams::preparefiles(std::ifstream & if_runpars, std::ofstream & of_1phKern)
{
//if we are reading the parameters from file, we do it now
    if(is_parsefile)
    {
//Open the input file
        if_runpars.open(f_name.c_str());
        if (!if_runpars.is_open())
        {
            printerror("unable to open input file");
            return true;
        }
    
//Read the input file and initialize runpar variables
        if (parserplaceholder(if_runpars))
        {
//            printerror("unable to open input file");
            return true;
        }
    }
    else if(vrb>1) std::cout << "No input file. The parameters will be set to the defaul values\n";
    
//Create output file.
//Its name is the same as the input file prepended by OUTPUT_
    f_name = remove_extension(f_name);
    
    of_sstr << "output/OUTPUT_" << f_name;
    
    if(dcpar.n_moment_energy>0)
    {
        switch(dcpar.n_moment_energy){
            case 1: 
                of_sstr << "_1st_moment";
                break;
            case 2:
                of_sstr << "_2nd_moment";
                break;
            case 3:
                of_sstr << "_3nd_moment";
                break;
            default:
                of_sstr << "_" << dcpar.n_moment_energy << "th_moment";
                break;
        }
    }
    
    if(dcpar.n_moment_mu01>0)
    {
        switch(dcpar.n_moment_mu01){
            case 1: 
                of_sstr << "_1st_mu01_moment";
                break;
            case 2:
                of_sstr << "_2nd_mu01_moment";
                break;
            case 3:
                of_sstr << "_3nd_mu01_moment";
                break;
            default:
                of_sstr << "_" << dcpar.n_moment_mu01 << "th_mu01_moment";
                break;
        }
    }
    
    if(dcpar.n_moment_mu02>0)
    {
        switch(dcpar.n_moment_mu02){
            case 1: 
                of_sstr << "_1st_mu02_moment";
                break;
            case 2:
                of_sstr << "_2nd_mu02_moment";
                break;
            case 3:
                of_sstr << "_3nd_mu02_moment";
                break;
            default:
                of_sstr << "_" << dcpar.n_moment_mu02 << "th_mu02_moment";
                break;
        }
    }
    
    if(dcpar.is_suave)
    {
        of_sstr << "_SUAVE";
    }
    if(dcpar.is_vegas)
    {
        of_sstr << "_VEGAS";
    }
    
    if(dcpar.is_patterson)
    {
        of_sstr << "_Patterson";
    }
    
    if(dcpar.is_conditionalKernel_mu02)
    {
        of_sstr << "_CondKernMU02";
    }
    if(dcpar.is_conditionalKernel_mue0)
    {
        of_sstr << "_CondKernMUe0";
    }
    
    if(dcpar.is_bruteforce)
    {
        of_sstr << "_BruteForce";
    }
    
    if(dcpar.is_doppler_regime)
    {
        of_sstr << "_Doppler";
    }
    
    if(dcpar.has_radiative_corrections)
    {
        of_sstr << "_RadCorr";
    }
    
    if(dcpar.is_w1_soft_removed)
    {
        of_sstr << "_RemSoftW1";
    }
    
    if(dcpar.Y00n0 > 0 || dcpar.Yn000 > 0)
    {
        of_sstr << "_H" << dcpar.Yn000 << "0" << dcpar.Y00n0 << "0";
    }
    
    of_sstr << ".dat";

//If a file with the same name already exists the program stops
//unless we run in experimental mode
    std::ifstream f(of_sstr.str().c_str());
    if(f.good() && !is_experimental)
    {
        printerror("an output file with the same name already exist (you are welcome ;))");
        return true;
    }

//Open the ofile
    of_1phKern.open(of_sstr.str().c_str());
    if (!of_1phKern.is_open())
    {
        printerror("unable to open output file");
        std::cerr << of_sstr.str().c_str() << std::endl;
        return true;
    }
    
    return false;
}
//---------------------------------------------------------------------------------------

bool runparams::parserplaceholder(std::ifstream & if_runpars)
{
    std::string fuffa;
    for(int i=0; i<2; i++){ //get rid of the first two line of description
        getline(if_runpars,fuffa);
    }
    
    if_runpars >> fuffa;
    if(fuffa == "epsilon")
    {
        if_runpars >> dcpar.eps;
        dcpar.beta = sqrt(1. - 1./dcpar.eps/dcpar.eps);
    }
    else if(fuffa == "beta")
    {
        if_runpars >> dcpar.beta;
        dcpar.eps= 1./sqrt(1.-dcpar.beta*dcpar.beta);
    }
    else if(fuffa == "p_momentum")
    {
        if_runpars >> dcpar.p_mom;
        dcpar.eps= sqrt(dcpar.p_mom*dcpar.p_mom +1.);
        dcpar.beta= dcpar.p_mom/sqrt(1.+dcpar.p_mom*dcpar.p_mom);
    }
    else goto hasfailed;
    
    if_runpars >> fuffa;
    if(fuffa!= "omega0") goto hasfailed;
    if_runpars >> dcpar.Om0;
    
    if_runpars >> fuffa;
    if(fuffa!= "w2") goto hasfailed;
    if_runpars >> dcpar.w2;
    
    if_runpars >> fuffa;
    if(fuffa == "wmin")
    {
        if_runpars >> dcpar.wmin;
    }
    else if(fuffa == "Ommin")
    {
        if_runpars >> dcpar.wmin;
        dcpar.wmin = dcpar.wmin/dcpar.Om0;
    }
    else goto hasfailed;
    
    getline(if_runpars,fuffa);
    getline(if_runpars,fuffa);
    getline(if_runpars,fuffa);
    
    if_runpars >> fuffa;
    if(fuffa!= "sampling_points") goto hasfailed;
    if_runpars >> num_points;
    
    if_runpars >> fuffa;
    if(fuffa!= "iterations") goto hasfailed;
    if_runpars >> iterations;
    
    if_runpars >> fuffa;
    if(fuffa!= "shy") goto hasfailed;
    if_runpars >> shy;
        
    if(vrb>1)
    {
        std::cout << "The parameters will be read from file\n";
        std::cout << std::setprecision(15);
        std::cout << " -eps has been set to "    << dcpar.eps  << std::endl;
        std::cout << " -beta has been set to "   << dcpar.beta << std::endl;
        std::cout << " -p has been set to "   << dcpar.p_mom << std::endl;
        std::cout << " -omega0 has been set to " << dcpar.Om0 << std::endl;
        std::cout << " -w2 has been set to "     << dcpar.w2   << std::endl;
        std::cout << " -wmin has been set to "   << dcpar.wmin << std::endl;
        printfineline();
    }
        
    return false;
    
    hasfailed:
    if(dbg>1) std::cout << "fuffa =" << fuffa << "XXX" << std::endl;
    printerror("The input file has the wrong structure");
    std::cerr << "  Last token read = " << fuffa << std::endl;
    return true;
}
//---------------------------------------------------------------------------------------

std::string runparams::get_of_name()
{
    return of_sstr.str(); //.c_str()
}
//---------------------------------------------------------------------------------------

void printerror(std::string errmsg)
{
    std::stringstream text;
    
    text << "ERROR: " << errmsg << std::endl << std::endl;
    
    std::cerr << text.str();
}
//---------------------------------------------------------------------------------------

void printfineline()
{
    std::cout << "----------------------------------------------------------------------\n";
}
//---------------------------------------------------------------------------------------

void printthickline()
{
    std::cout << "\n======================================================================\n";
}
//---------------------------------------------------------------------------------------

std::string remove_extension(const std::string& filename) {
    size_t lastdot = filename.find_last_of(".txt")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    lastdot = filename.find_last_of(".dat")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    lastdot = filename.find_last_of(".ini")-3;
    if (lastdot == filename.length()-4) return filename.substr(0, lastdot); 
    
    return filename;
//If the extension of your file was anything else you automatically lost the right
//to complain about the bad formatting that was generated.
}











