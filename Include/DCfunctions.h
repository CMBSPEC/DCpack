// Functions to calculate the exact differential Double Compton cross section
// Andrea Ravenni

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
    
    double sq_1me0, sq_1m01, sq_1m02;
};

class DCintegrand
{
  public:
    DCintegrand(void *userdata, short ndim, const double xx[]);
    
    bool set_constellation(const double xx[]);
    bool set_constellation_w2_soft(const double xx[]);
    
    bool set_integrand_standard_parametrization();
    bool set_integrand_conditional_kernel();
    bool set_integrand_w2_soft();
    //the integrand takes already into account the 2pi factor 
    //from the trivial phi2 integration, and the jacobian.
    double get_integrand();
    
    bool set_statistical_factor();
    double get_statistical_factor();
        
    double get_mu02_min();
    double get_mu02_max();
    
    bool ask_is_conditional_kernel();
    
    bool ask_is_w2_small();
    bool ask_is_o2_small();
    
    double set_integrand_ExternalIntegrator(double mu02);
    std::pair<double, double> Discriminant_w1_lim(double w1);

  private:
    DCparams dcp;
    constellation cst;
    
    long double integrand, Jacobian;
    long double Normalization; //Normalize the DC emissivity by the Lightmann limit emissivity
    long double Norm_cs;
    
    long double G, Omegas;
    bool set_G_standard_parametrization();
    bool set_G_conditional_kernel();
    bool set_Omegas();
    bool set_Jacobian();
    bool set_Jacobian_w2_soft();
    
    long double X;
    double XGOmegas_w1;
    double XGOmegas_w1_dbg_A, XGOmegas_w1_dbg_B, XGOmegas_w1_dbg_C, XGOmegas_w1_dbg_D, XGOmegas_w1_dbg_E;
    double XGOmegas_w2;
    bool set_X();
    void set_XGOmegas_w1();
    void set_XGOmegas_w2();
    void set_XGOmegas_w2_3int();
    
    long double rho, A, B, a, b, c, x, z;
    void set_auxiliaryvariables();
    
    double F;
    
    long double alpha_e0, alpha_e1, alpha_e2;
    long double alpha_01, alpha_02, alpha_12;
    void set_alphas();
    void set_alphas_w2_soft();
    
    long double Xcs, Gcs;
    long double alpha_02_cs, alpha_e2_cs;
    
    bool set_Xcs();
    bool set_Gcs();
    void set_alpha_cs();
    
    long double w1;
    std::vector<long double> mu_of_w1;
    long double A1_mu, A2_mu;
    bool set_w1();
    bool set_mu02();
    bool set_mue0();
    
    bool set_mu02_cs();
    std::vector<long double> mu_of_w1_cs;
    long double A1_mu_cs, A2_mu_cs;
    
    double moment;
    void set_moment();

    long double w1_max;
    double w1_min;
    
    double phie_min, phie_max;
    
    double mu_e0_min, mu_e0_max;
    double mu_01_min, mu_01_max;
    long double mu_02_min, mu_02_max;
    double p_min, p_max;
    double Om0_min, Om0_max;
    
    bool set_cst_phie_value_and_boundaries(double xx4);
    bool set_cst_mue0_value_and_boundaries(double xx4);
    bool set_cst_mu02_value_and_boundaries(double xx4);
    bool set_cst_w1_value_and_boundaries(double xx4);
    
    bool is_negw1expected = false;
    
    bool theta_H = false;
    bool theta_H_cs = true;
    
    double h_RadCorr(double y);
    double line23_RadCorr(double k, double t, double y);
    double line4_RadCorr(double k, double t);
    double line5_RadCorr(double k, double t);
    double G0_RadCorr(double z);

};

//========================================================================================
double H_Gould(double w2);

//----------------------------------------------------------------------------------------
double DC_Gaunt_inverse(double o, double e);
double DC_Gaunt_inverse_AR(double o, double e);
double DC_Gaunt_th_inverse(double o, double t);

double DC_Gaunt_CosmoTherm(double x, double te, double tg);

//========================================================================================

bool DCintegrator(DCparams, double *, double *, double *, int *);

double DCint_ExternalInt_forwarder(double mu02, void *context);

std::pair<double, double> w1limits_forwarder_pair(double w1, void *context);
double w1limits_forwarder_double(double w1, void *context);

std::pair<double, double> w1_mu02_a(const double &mue, const DCparams &dcp);
std::pair<double, double> w1_mu02_b(const double &mue, const DCparams &dcp);

double w1_mu02_a(const double &phie, const DCparams &dcp, const double &mue);
double w1_mu02_b(const double &phie, const DCparams &dcp, const double &mue);

bool find_mue_limit(const DCparams &dcp, double mue_pos, double &mue_neg);
bool find_mue_braket(const DCparams &dcp, double &mue_l, double &mue_r);

bool find_phie_limit(const DCparams &dcp, const double mue, double &phie_neg, double phie_neg_val);

double Gsoft_ur(const double w1, void *userdata);

#endif
