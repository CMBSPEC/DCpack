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

extern bool is_singlew2, is_log_w, do_zoom, do_zoom_l;

extern bool is_suave, is_vegas, is_bruteforce, is_patterson;
extern bool is_conditionalKernel_mu02, is_conditionalKernel_mue0;
extern bool is_doppler_regime;
extern bool remove_radiative_corrections, add_radiative_corrections, is_w1_soft_removed;
extern bool is_thermal_g, is_thermal_e;

extern int n_moment_energy, n_moment_mu01, n_moment_mu02;

extern int Y00n0, Yn000;
extern std::vector<SplineSet> DiLogSPL;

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
    
    if(n_moment_energy>0)
    {
        switch(n_moment_energy){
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
                of_sstr << "_" << n_moment_energy << "th_moment";
                break;
        }
    }
    
    if(n_moment_mu01>0)
    {
        switch(n_moment_mu01){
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
                of_sstr << "_" << n_moment_mu01 << "th_mu01_moment";
                break;
        }
    }
    
    if(n_moment_mu02>0)
    {
        switch(n_moment_mu02){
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
                of_sstr << "_" << n_moment_mu02 << "th_mu02_moment";
                break;
        }
    }
    
    if(is_suave)
    {
        of_sstr << "_SUAVE";
    }
    if(is_vegas)
    {
        of_sstr << "_VEGAS";
    }
    
    if(is_patterson)
    {
        of_sstr << "_Patterson";
    }
    
    if(is_conditionalKernel_mu02)
    {
        of_sstr << "_CondKernMU02";
    }
    if(is_conditionalKernel_mue0)
    {
        of_sstr << "_CondKernMUe0";
    }
    
    if(is_bruteforce)
    {
        of_sstr << "_BruteForce";
    }
    
    if(is_doppler_regime)
    {
        of_sstr << "_Doppler";
    }
    
    if(remove_radiative_corrections)
    {
        of_sstr << "_RemRadCorr";
    }
    
    if(add_radiative_corrections)
    {
        of_sstr << "_AddRadCorr";
    }
    
    if(is_w1_soft_removed)
    {
        of_sstr << "_RemSoftW1";
    }
    
    if(Y00n0 > 0 || Yn000 > 0)
    {
        of_sstr << "_H" << Yn000 << "0" << Y00n0 << "0";
    }
    
    if(is_log_w)
    {
        of_sstr << "_Log";
    }
    if(is_singlew2)
    {
        of_sstr << "_SingleW2";
    }
    if(do_zoom)
    {
        of_sstr << "_Zoom";
    }
    else if(do_zoom_l)
    {
        of_sstr << "_ZoomLeft";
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
    
//If we add the radiative corrections we load the Dilogarithm from file and interpolate it
    if(add_radiative_corrections)
    {
        std::ifstream if_dilog;
        
        if_dilog.open("Data/DiLog.dat");
        if (!if_dilog.is_open())
        {
            printerror("unable to open Data/DiLog.dat");
            return true;
        }
        
        std::vector <double> vx, vy;
        
        while(true)
        {
            double x, y;
            if_dilog >> x;
            if(if_dilog.eof()) break;
            if_dilog >> y;

            vx.push_back(x);
            vy.push_back(y);        
        }
        if_dilog.close();
        
        DiLogSPL = spline(vx, vy);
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
    else if(fuffa == "Te_in_K" || fuffa == "theta_e" || fuffa == "z_for_e")
    {
        if_runpars >> dcpar.theta_e;
        
        if(fuffa=="z_for_e") dcpar.theta_e = (dcpar.theta_e+1.) * 2.7255 //z to Kelvin
                                           *8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        if(fuffa=="Te_in_K") dcpar.theta_e*=8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        
        dcpar.p_mom = dcpar.beta = dcpar.eps = nan("");
        is_thermal_e = true;
    }
    else goto hasfailed;
    
    if_runpars >> fuffa;
    if(fuffa == "omega0") if_runpars >> dcpar.Om0;
    else if(fuffa == "Tg_in_K" || fuffa == "theta_g" || fuffa == "z_for_g")
    {
        if_runpars >> dcpar.theta_g;
        
        if(fuffa=="z_for_g") dcpar.theta_g = (dcpar.theta_g+1.) * 2.7255 //z to Kelvin
                                           *8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        if(fuffa=="Tg_in_K") dcpar.theta_g*=8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        
        dcpar.Om0 = nan("");
        is_thermal_g = true;
    }
    else goto hasfailed;
    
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
        if(is_thermal_g)
        {
            if_runpars >> dcpar.Ommin;
            dcpar.wmin = nan("");
        }
        else
        {
            if_runpars >> dcpar.wmin;
            dcpar.wmin = dcpar.wmin/dcpar.Om0;
            dcpar.Ommin = nan("");
        }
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
//----------------------------------------------------------------------------------------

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

//----------------------------------------------------------------------------------------
// SPLINE INTERPOLATION ROUTINE
// Credits to helium.
// http://stackoverflow.com/questions/1204553/are-there-any-good-libraries-for-solving-cubic-splines-in-c
//----------------------------------------------------------------------------------------

std::vector<SplineSet> spline(std::vector<double> &x, std::vector<double> &y)
{
    int n = y.size()-1;
    std::vector<double> a;
    a.insert(a.begin(), y.begin(), y.end());
    std::vector<double> b(n);
    std::vector<double> d(n);
    std::vector<double> h;

    for(int i = 0; i < n; ++i)
        h.push_back(x[i+1]-x[i]);

    std::vector<double> alpha;
    for(int i = 0; i < n; ++i)
        alpha.push_back( 3*(a[i+1]-a[i])/h[i] - 3*(a[i]-a[i-1])/h[i-1]  );

    std::vector<double> c(n+1);
    std::vector<double> l(n+1);
    std::vector<double> mu(n+1);
    std::vector<double> z(n+1);
    l[0] = 1;
    mu[0] = 0;
    z[0] = 0;

    for(int i = 1; i < n; ++i)
    {
        l[i] = 2 *(x[i+1]-x[i-1])-h[i-1]*mu[i-1];
        mu[i] = h[i]/l[i];
        z[i] = (alpha[i]-h[i-1]*z[i-1])/l[i];
    }

    l[n] = 1;
    z[n] = 0;
    c[n] = 0;

    for(int j = n-1; j >= 0; --j)
    {
        c[j] = z [j] - mu[j] * c[j+1];
        b[j] = (a[j+1]-a[j])/h[j]-h[j]*(c[j+1]+2*c[j])/3;
        d[j] = (c[j+1]-c[j])/3/h[j];
    }

    std::vector<SplineSet> output_set(n);
    for(int i = 0; i < n; ++i)
    {
        output_set[i].a = a[i];
        output_set[i].b = b[i];
        output_set[i].c = c[i];
        output_set[i].d = d[i];
        output_set[i].x = x[i];
    }
    return output_set;
}

//----------------------------------------------------------------------------------------
// Spline evaluation routine
//----------------------------------------------------------------------------------------
bool splineval(std::vector <SplineSet> coeff, double x, double &y){
    if(x> coeff[coeff.size()-1].x){
        std::stringstream mess;
        
        mess << "ERROR: Spline interpolation failed. Requested value is bigger than upper boundary.\n";
        mess << " --->  Requested value= " << x << ", upper boundary= " << coeff[coeff.size()-1].x << std::endl;
        std::cerr << mess.str();
        return true;
    }
    int i = coeff.size()-1;
    while(x<coeff[i].x && i>=0) i--;
    if(i<0){
        std::stringstream mess;
        
        mess << "ERROR: Spline interpolation failed. Requested value is smaller than lower boundary.\n";
        mess << " --->  Requested value= " << x << ", lower boundary= " << coeff[0].x << std::endl;
        std::cerr << mess.str();
        return true;
    }
    if(x==coeff[i].x){return coeff[i].a;}
    else{
        double dd = x-coeff[i].x;
        y = coeff[i].a + coeff[i].b *dd + coeff[i].c *dd*dd + coeff[i].d *dd*dd*dd;
    }
    return false;
}









