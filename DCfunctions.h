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

  private:
    DCparams dcp;
    constellation cst;
    
    double integrand, Jacobian;
    double Normalization; //Normalize the DC emissivity by the Lightmann limit emissivity
    
    double X, G, Omegas;
    bool set_X();
    bool set_G();
    bool set_Omegas();
    bool set_Jacobian();
    
    double rho, A, B, a, b, c, x, z;
    void set_auxiliaryvariables();
    
    double alpha_e0, alpha_e1, alpha_e2;
    double alpha_01, alpha_02, alpha_12;
    void set_alphas();
    
    double w1;
    bool set_w1();
    
    double moment;
    void set_moment();
    
    double phie_min;
    double phie_max;
    
    double mu_e0_min;
    double mu_e0_max;
    double mu_01_min;
    double mu_01_max;
    double mu_02_min;
    double mu_02_max;
    
    bool is_negw1expected = false;
    
    bool theta_H = false;
    
};

bool DCintegrator(DCparams, double *, double *, double *, int *);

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
