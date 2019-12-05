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
extern bool has_induced_effects;
extern bool is_inverse_process;
extern bool start_at_2w2;
extern bool scatter_out;

extern int label_photons;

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
    
    if(has_induced_effects)
    {
        of_sstr << "_Induc";
    }
    
    if(is_inverse_process)
    {
        of_sstr << "_Inverse";
    }
    
    if(start_at_2w2)
    {
        of_sstr << "_2w2";
    }
    
    if(scatter_out)
    {
        of_sstr << "_Scatter";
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
    
    if(label_photons==1)
    {
        of_sstr << "_LabelLow";
    }
    else if(label_photons==2)
    {
        of_sstr << "_LabelHigh";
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
void printgreetings()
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

//---------------------------------------------------------------------------------------
void printsetup(runparams &rp)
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

//---------------------------------------------------------------------------------------
bool getoptions(int argc, char *const  argv[], runparams &rp)
{
        int opt;
    while((opt = getopt(argc, argv, "abcd:Def:hHikKlL:m:o:prRsSt:v:Vwy:Y:Zz")) != -1) {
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
                
            case 'c':
                is_inverse_process = true;
                break;
                
            case 'H':
                start_at_2w2 = true;
                break;
                
            case 'a':
                scatter_out = true;
                break;
                
            case 'L':
                label_photons = atoi(optarg);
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
                          << "  -c \t\tCalculate inverse process\n"
                          << "  -H \t\tStart Om0 integration at 2xOm2\n"
                          << "  -a \t\tScAtter out of phase space\n"
                          << "  -r \t\tRemove radiative correction divergence\n"
                          << "  -R \t\tAdd full radiative corrections\n"
                          << "  -s \t\tRemove soft w1 divergence\n"
                          << "  -Z \t\tZooms around Om_min\n"
                          << "  -z \t\tZoom restricted to the left of Om_min\n"
                          << "  -L <int>  \tLabel photons, 1 -> low, 2 -> high\n"
                          << "  -m <int>  \tCalculate n-th energy moment (not normalized)\n"
                          << "  -o <int>  \tCalculate n-th mu01 moment (not normalized)\n"
                          << "  -t <int>  \tCalculate n-th mu02 moment (not normalized)\n"
                          << "  -y <int>  \tCalculate Hn000\n"
                          << "  -Y <int>  \tCalculate H00n0\n"
                          << "  -d <int>  \tDebug level\n"
                          << "  -v <int>  \tVerbosity level\n"
                          << "  -e \t\tExperimental mode automatically overwrite output file\n"
                          << "  -h \t\tShow this help text and exit\n";
                exit(0);
        }
    }
    
    if(is_conditionalKernel_mue0 && is_conditionalKernel_mu02)
    {
        printerror("cannot use both mu_e0 and mu_02 conditional kernel at once, choose one");
        return true;
    }
    
    if(is_suave && is_vegas)
    {
        printerror("cannot use both VEGAS and SUAVE integration strategies at once, choose one");
        return true;
    }
    
    if((is_conditionalKernel_mu02||is_conditionalKernel_mue0)
       && is_doppler_regime)
    {    
         printerror("Doppler regime not yet supported with conditional kernel");
         return true;
    }
    
    if((is_conditionalKernel_mu02||is_conditionalKernel_mue0)
       && (remove_radiative_corrections ||
           add_radiative_corrections || is_w1_soft_removed))
    {    
         printerror("Radiative correction cannot be used with conditional kernel");
         return true;
    }
    
    if((remove_radiative_corrections ||
           add_radiative_corrections) && is_w1_soft_removed)
    {    
         printerror("Choose only one normalization scheme");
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









