#ifndef DCFUNC
#define DCFUNC

extern int dbg;
extern int vrb;

class runparams;
struct DCparams;

void pippo();

//int CUBAIntegrandInterface(const int *ndim, const cubareal xx[],
//                const int *ncomp, cubareal ff[],
//                void *userdata);

struct constellation
{
    double phie, phi1;
    double mu_e0, mu_01, mu_02;
};

class DCintegrand
{
  public:
    DCintegrand(void *userdata);
    bool set_constellation(const double xx[]);
    bool set_integrand();
    //the integrand takes already into account the 2pi factor 
    //from the trivial phi2 integration, and the jacobian.
    double get_integrand();
        
    double get_mu02_min();
    double get_mu02_max();
    
    double set_integrand_ExternalIntegrator(double mu02);

  private:
    DCparams dcp;
    constellation cst;
    
    long double integrand, Jacobian;
    long double Normalization; //Normalize the DC emissivity by the Lightmann limit emissivity
    
    long double G, Omegas;
    bool set_G();
    bool set_Omegas();
    bool set_Jacobian();
    
    long double X;
    double XGOmegas_w1;
    double XGOmegas_w1_dbg_A, XGOmegas_w1_dbg_B, XGOmegas_w1_dbg_C, XGOmegas_w1_dbg_D, XGOmegas_w1_dbg_E;
    double XGOmegas_w2;
    bool set_X();
    void set_XGOmegas_w1();
    void set_XGOmegas_w2();
    
    
    long double rho, A, B, a, b, c, x, z;
    void set_auxiliaryvariables();
    
    long double alpha_e0, alpha_e1, alpha_e2;
    long double alpha_01, alpha_02, alpha_12;
    void set_alphas();
    
    long double w1;
    bool set_w1();
    
    double moment;
    void set_moment();
    
    double phie_min, phie_max;
    
    double mu_e0_min, mu_e0_max;
    double mu_01_min, mu_01_max;
    long double mu_02_min, mu_02_max;
    
    bool is_negw1expected = false;
    
    bool theta_H = false;
    
};

bool DCintegrator(DCparams, double *, double *, double *, int *);

double DCint_ExternalInt_forwarder(double mu02, void* context);

std::tuple<double, double> w1_mu02_a(const double mue, const DCparams dcp);
std::tuple<double, double> w1_mu02_b(const double mue, const DCparams dcp);

double w1_mu02_a(const double phie, const DCparams dcp, const double mue);
double w1_mu02_b(const double phie, const DCparams dcp, const double mue);

bool find_mue_limit(const DCparams dcp, double mue_pos, double &mue_neg);
bool find_mue_braket(const DCparams dcp, double &mue_l, double &mue_r);

bool find_phie_limit(const DCparams dcp, const double mue, double &phie_neg, double phie_neg_val);

double Power(double base, double exp);
double Power(double base, int exp);


#endif
