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

class DCintegrand
{
  public:
    DCintegrand(void *userdata);
    bool finddomain();
    bool set_integrand();
    //the integrand takes already into account the 2pi factor 
    //from the trivial phi2 integration, and the jacobian.
    double get_integrand();

  private:
    DCparams dcp;
    double phie, phi1;
    double mu_e0 = 0.;
    double mu_01 = -0.9;
    double mu_02 = -0.9;
    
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
    
};






#endif
