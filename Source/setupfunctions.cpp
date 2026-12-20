// Function to set up DCcalc
// Andrea Ravenni

#include <iostream>
#include <getopt.h>
#include <vector>
#include <cmath>
#include <sstream>
#include <time.h>
#include <fstream>
#include <string.h>
#include <iomanip>

#include "DCpack.h"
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

extern std::string mode;

//---------------------------------------------------------------------------------------
bool runparams::preparefiles(std::ofstream & of_1phKern)
{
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

//----------------------------------------------------------------------------------------
bool runparams::read_input()
{
    // For the photon split, -f is the saved spectrum itself.
    if(mode=="interpolate-tables") return false;

    //if we are reading the parameters from file, we do it now
    if(!is_parsefile)
    {
        if(vrb>1) std::cout << "No input file. The parameters will be set to the defaul values\n";
        return false;
    }

    std::vector<std::string> valid_lines;
    
    if(parser_read_file(f_name, valid_lines))
    {
        printerror("in parser_read file");
        return true;
    }
            
    if(mode=="generate-scripts")
    {
        if(parser_generate_scripts(valid_lines))
        {
            printerror("in parser_generate_scripts");
            return true;
        }
    }
    else if(mode=="multithread-split")
    {
        if(parser_multithread_split(valid_lines))
        {
            printerror("in parser_multithread_split");
            return true;
        }
    }
    else
    {
        if(parser_standard(valid_lines))
        {
            printerror("in parser_standard");
            return true;
        }
    }
    
    return false;
}

//---------------------------------------------------------------------------------------
bool runparams::parser_standard(std::vector<std::string> valid_lines)
{
    bool print_line= false;
    
    bool has_eps = parser_read(valid_lines, "epsilon", dcpar.eps, print_line);
    bool has_beta = parser_read(valid_lines, "beta", dcpar.beta, print_line);
    bool has_p = parser_read(valid_lines, "p_momentum", dcpar.p_mom, print_line);
    bool has_Te = parser_read(valid_lines, "Te_in_K", dcpar.theta_e, print_line);
    bool has_ze = parser_read(valid_lines, "z_for_e", dcpar.theta_e, print_line);
    bool has_thetae = parser_read(valid_lines, "theta_e", dcpar.theta_e, print_line);
    
    int check= has_eps + has_beta + has_p + has_Te + has_ze + has_thetae;
    
    if(check==0)
    {
        printerror("in runparams::parser_standard: electron energy not specified");
        return true;
    }
    else if(check>1)
    {
        printerror("in runparams::parser_standard: conflicting electron energies");
        return true;
    }
    
    if(has_eps)
    {
        if(deduce_beta()) 
        {
            printerror("in deduce_beta");
            return true;
        }
    }
    else if(has_beta)
    {
        if(deduce_eps())
        {
            printerror("in deduce_eps");
            return true;
        }
    }
    else if(has_p)
    {
        if(deduce_eps_beta())
        {
            printerror("in deduce_eps_beta");
            return true;
        }
    }
    else if(has_Te || has_thetae || has_ze)
    {
        if(has_ze) dcpar.theta_e = (dcpar.theta_e+1.) * 2.7255 //z to Kelvin
                                           *8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        if(has_Te) dcpar.theta_e*=8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        
        dcpar.p_mom = dcpar.beta = dcpar.eps = nan("");
        is_thermal_e = true;
    }
    
    bool has_Om0    = parser_read(valid_lines, "omega0",  dcpar.Om0,     print_line);
    bool has_zg     = parser_read(valid_lines, "z_for_g", dcpar.theta_g, print_line);
    bool has_thetag = parser_read(valid_lines, "theta_g", dcpar.theta_g, print_line);
    bool has_Tg     = parser_read(valid_lines, "Tg_in_K", dcpar.theta_g, print_line);
    
    check= has_Om0 + has_zg + has_Tg;
    if(check==0)
    {
        printerror("in runparams::parser_standard: photon energy not specified");
        return true;
    }
    else if(check>1)
    {
        printerror("in runparams::parser_standard: conflicting photon energies");
        return true;
    }
    
    if(has_Tg || has_thetag || has_zg)
    {
        if(has_zg) dcpar.theta_g = (dcpar.theta_g+1.) * 2.7255 //z to Kelvin
                                           *8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        if(has_thetag) dcpar.theta_g*=8.617333262145e-5/0.51099894e6;//Kelvin to m_e
        
        dcpar.Om0 = nan("");
        is_thermal_g = true;
    }
    
    if(!parser_read(valid_lines, "w2", dcpar.w2, print_line)) return true;
    
    bool has_Ommin = parser_read(valid_lines, "Ommin", dcpar.Ommin, print_line);
    bool has_wmin = parser_read(valid_lines, "wmin", dcpar.wmin, print_line);

    check= has_Ommin + has_wmin;
    if(check==0)
    {
        printerror("in runparams::parser_standard: photon minimal energy not specified");
        return true;
    }
    else if(check>1)
    {
        printerror("in runparams::parser_standard: conflicting photon minimal energies");
        return true;
    }
    
    if(has_Ommin && is_thermal_g) dcpar.wmin = nan("");
    else if(has_Ommin)
    {
        dcpar.wmin /= dcpar.Om0;
        dcpar.Ommin = nan("");
    }
    
    if(!parser_read(valid_lines, "sampling_points", num_w2)) return true;
    if(!parser_read(valid_lines, "iterations", iterations)) return true;
    if(!parser_read(valid_lines, "shy", shy)) return true;
    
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
}

//----------------------------------------------------------------------------------------
bool runparams::parser_generate_scripts(std::vector<std::string> valid_lines)
{
    if(!parser_read(valid_lines, "p_min", p_min)) return true;
    if(!parser_read(valid_lines, "p_max", p_max)) return true;
    if(!parser_read(valid_lines, "num_p",   num_p)) return true;
    
    if(!parser_read(valid_lines, "om0_min", om0_min)) return true;
    if(!parser_read(valid_lines, "om0_max", om0_max)) return true;
    if(!parser_read(valid_lines, "num_om0", num_Om0)) return true;
    
    if(!parser_read(valid_lines, "wmin", dcpar.wmin)) return true;
    
    if(!parser_read(valid_lines, "num_w2", num_w2)) return true;
    
    if(!parser_read(valid_lines, "number of threads", num_threads)) return true;
    if(!parser_read(valid_lines, "number of nodes", tranches)) return true;
    if(!parser_read(valid_lines, "this node number", node_num)) return true;
    
    return false;
}

//----------------------------------------------------------------------------------------
bool runparams::parser_multithread_split(std::vector<std::string> valid_lines)
{
    if(!parser_read(valid_lines, "p_min", p_min)) return true;
    if(!parser_read(valid_lines, "p_max", p_max)) return true;
    if(!parser_read(valid_lines, "num_p",    num_p)) return true;
    if(!parser_read(valid_lines, "p_ind", p_ind)) return true;
    
    if(!parser_read(valid_lines, "om0_min", om0_min)) return true;
    if(!parser_read(valid_lines, "om0_max", om0_max)) return true;
    if(!parser_read(valid_lines, "num_om0", num_Om0)) return true;
    if(!parser_read(valid_lines, "om0_ind_min", Om0_ind_min)) return true;
    if(!parser_read(valid_lines, "om0_ind_max", Om0_ind_max)) return true;
    
    if(!parser_read(valid_lines, "wmin", dcpar.wmin)) return true;
    
    if(!parser_read(valid_lines, "num_w2", num_w2)) return true;
    
    if(!parser_read(valid_lines, "table path", table_opath)) return true;
    if(!parser_read(valid_lines, "table ofile name", table_ofile)) return true;

    return false;
}

//----------------------------------------------------------------------------------------
bool runparams::deduce_beta()
{
    if(!std::isfinite(dcpar.eps) || dcpar.eps < 1.) return true;

    // For gamma-only input, factor the difference of squares.
    dcpar.p_mom = std::sqrt(dcpar.eps - 1.) * std::sqrt(dcpar.eps + 1.);
    dcpar.beta = dcpar.p_mom / dcpar.eps;
    return false;    
}

bool runparams::deduce_eps()
{
    if(!(dcpar.beta >= 0. && dcpar.beta < 1.)) return true;

    dcpar.eps = 1. / std::sqrt((1. - dcpar.beta) * (1. + dcpar.beta));
    dcpar.p_mom = dcpar.eps * dcpar.beta;
    return false;
}

bool runparams::deduce_eps_beta()
{
    if(!std::isfinite(dcpar.p_mom) || dcpar.p_mom < 0.) return true;

    dcpar.eps = std::hypot(1., dcpar.p_mom);
    dcpar.beta = dcpar.p_mom / dcpar.eps;
    return false;
}

bool runparams::determine_photon_energy(int Om0_ind, int region)
{
    if(num_Om0 == 1 && om0_min == om0_max) dcpar.Om0 = om0_min;
    else if(num_Om0 == 1)
    {
        printerror("with a single Om0 om0_min and om0_max have to coincide");
        return true;
    }
    else if(om0_min == 0)
    {
        printerror("linear sampling in p not implemented");
    }
    else
    {
        double A, B;
        if(region == 0)
        {
            A= om0_min;
            B= om0_max;
        }
        else if(region == 1)
        {
            double delta= 4. + dcpar.eps*(4.-7.*dcpar.eps+2.*dcpar.p_mom)
                             + dcpar.p_mom*(4.+9.*dcpar.p_mom);
            
            double om_crit= (2.-dcpar.eps+3.*dcpar.p_mom + sqrt(delta))/4.;
            
            A= om0_min;
            B= om_crit * .9999;
        }
        else if(region == 2)
        {
            double delta= 4. + dcpar.eps*(4.-7.*dcpar.eps+2.*dcpar.p_mom)
                             + dcpar.p_mom*(4.+9.*dcpar.p_mom);
            
            double om_crit= (2.-dcpar.eps+3.*dcpar.p_mom + sqrt(delta))/4.;
            
            A= om_crit * 1.0001;
            B= om0_max;
        }
        else
        {
            printerror("unexpected region");
            return true;
        }
        dcpar.Om0 = A * pow(B/A, double(Om0_ind)/double(num_Om0-1));
    }
    
    return false;
}

double runparams::get_w2_max()
{
    double w_max_constellations = (1.+dcpar.beta)
                                    /(1.-dcpar.beta + 2.*dcpar.Om0/dcpar.eps);
                                       
    const double kinetic = electron_kinetic_energy(dcpar.p_mom, dcpar.eps);
    double w_max_energy = 1. + kinetic / dcpar.Om0;
        
    double w_crit = 0.5*(dcpar.p_mom - kinetic)/dcpar.Om0;
        
    double w2_max = w_crit < 1. ? w_max_energy : w_max_constellations;
        
    if(label_photons==1) w2_max /= 2.;
    
    return w2_max;
}

//----------------------------------------------------------------------------------------
void printgreetings()
{
    std::cout << "======================================================================\n";
    std::cout << "                         DCcalc (" DCpackVersion ")\n";
    printfineline();
    
    if(is_singlew2) std::cout << "Running in single w2 mode\n";
    if(mode=="generate-scripts") 
    {
        std::cout << "Running in generate-scripts mode\n";
        printthickline();
        return;
    }
    else if(mode=="multithread-split")
    {
        std::cout << "Running in multithread-split mode\n";
        printthickline();
        return;
    }
    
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
    std::cout << "  number of sample points = " << rp.num_w2 << std::endl;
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
                std::cout << DCpackVersion << "\n"
                          << "Calculates DC scattering emissivity (a.k.a. single photon kernel).\n"
                          << "Usage: DCcalc [OPTIONS] mode\n\n"
                          << "  mode == 'generate-scripts', 'multithread-split'\n\n"
                          << "  -f <spectrum.dat> interpolate-tables  Split a saved total spectrum\n"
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
    
    for (int index = optind; index < argc; index++)
    {
        mode = argv[index];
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




//----------------------------------------------------------------------------------------
std::string runparams::get_of_name()
{
    return of_sstr.str(); //.c_str()
}

//----------------------------------------------------------------------------------------
void exit_failure()
{
    printthickline();
    std::cout << "\nCode terminates with errors\n";
    printthickline();
    exit(1);
}

//----------------------------------------------------------------------------------------
void print_graceful_exit()
{
    printthickline();
    std::cout << "\n\n";
}










