#ifndef SETUPFUNC
#define SETUPFUNC

extern int dbg;
extern int vrb;

struct DCparams
{
    double eps  = 1.1547005383792517;
    double beta = 0.5;
    double Om0  = 0.1;
    double w2   = 0.8;
    double wmin = 1.e-3;
    
    std::string intdom;
};

class runparams
{
  public:
    DCparams dcpar;
    std::string f_name = "defaultoutputfilename.dat";
    bool is_parsefile=false;
    
    bool preparefiles(std::ifstream & if_runpars, std::ofstream & of_1phKern);
    
  private:
    std::stringstream of_sstr;
    
    bool parserplaceholder(std::ifstream & if_runpars);

};

void printerror(std::string errmsg);




#endif
