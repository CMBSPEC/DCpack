// Function to set up DCcalc
// Andrea Ravenni

#ifndef SETUPFUNC
#define SETUPFUNC

#include <sstream>
#include <fstream>

#include "GenericFunctions.h"
#include "parser.h"

extern int dbg;
extern int vrb;



struct DCparams
{
    double eps  = 1.005037815259212;
    double beta = 0.1;
    double p_mom = eps * beta;
    double Om0  = 0.3;
    double w2   = 0.8;
    double wmin = 1.e-6;
    double Ommin;
    double theta_e, theta_g;
    
    std::ofstream *efile;
};

class runparams
{
  public:
    DCparams dcpar;
    
    std::string f_name = "defaultoutputfile.dat";
    bool is_parsefile=false;
    bool is_experimental=false;
    
//I don't want to end up integrating a single point,
//therefore I keep w2 clear of the extremes by an amount shy*wmin
    double shy = 2.;
    
//number of sample points to produce the plots
    int num_w2 = 10;
//number of iterations to produce the plots
    int iterations = 1;
    
//number of threads for tables calculation
    int num_threads = 1;

//number of parameters points for tables calculation
    int num_Om0= 100;
    int Om0_ind_min= 0;
    int Om0_ind_max= num_Om0-1;
    
    int num_p= 1;
    int p_ind= 0;
//number of nodes and node selection for table calculation
    int tranches=1;
    int node_num=1;
    
//initial and final energies for tables calculation
    double p_min, p_max, om0_min, om0_max;
    
//output table location path
    std::string table_opath;
    std::string table_ofile;
    
    bool deduce_eps();
    bool deduce_beta();
    bool deduce_eps_beta();
    
    bool determine_photon_energy(int i, int region);
    double get_w2_max();
    
    bool preparefiles(std::ofstream & of_1phKern);
    bool preparescriptfiles();
    
    bool read_input();
    
    std::string get_of_name();
    
  private:
    std::stringstream of_sstr;
    
    bool parser_standard(std::vector<std::string> valid_lines);
    bool parser_generate_scripts(std::vector<std::string> valid_lines);
    bool parser_multithread_split(std::vector<std::string> valid_lines);
};

void printgreetings();
void printsetup(runparams &rp);
void exit_failure();
void print_graceful_exit();

bool getoptions(int argc, char*const argv[], runparams& rp);

#endif
