#ifndef SETUPFUNC
#define SETUPFUNC

extern int dbg;
extern int vrb;

struct SplineSet{
    double a;
    double b;
    double c;
    double d;
    double x;
};

struct DCparams
{
    double eps  = 1.005037815259212;
    double beta = 0.1;
    double p_mom;
    double Om0  = 0.3;
    double w2   = 0.8;
    double wmin = 1.e-6;
    double Ommin;
    double theta_e, theta_g;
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
    int num_points = 10;
//number of iterations to produce the plots
    int iterations = 1;
    
    bool preparefiles(std::ifstream & if_runpars, std::ofstream & of_1phKern);
    
    std::string get_of_name();
    
  private:
    std::stringstream of_sstr;
    
    bool parserplaceholder(std::ifstream & if_runpars);

};

void printgreetings();
void printsetup(runparams &rp);

bool getoptions(int argc, char*const argv[], runparams& rp);

void printerror(std::string errmsg);
void printfineline();
void printthickline();

std::string remove_extension(const std::string& filename);

std::vector<SplineSet> spline(std::vector<double> &x, std::vector<double> &y);

bool splineval(std::vector <SplineSet> coeff, double x, double &y);


#endif
