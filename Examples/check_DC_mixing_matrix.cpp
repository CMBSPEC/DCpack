// Standalone check and example. Run from the DCpack root.
// c++ -std=c++11 -O3 -IInclude Source/DC_mixing_matrix.cpp Examples/check_DC_mixing_matrix.cpp -o /tmp/dc_fits
// /tmp/dc_fits

#include "DC_mixing_matrix.h"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <vector>

using namespace std;
namespace dc = DC_mixing_matrix;

void check(bool ok, const char *what)
{
    if(!ok) throw runtime_error(what);
}

bool close(double value, double expected, double tolerance=1.e-12)
{
    return abs(value-expected)<=tolerance*abs(expected);
}

// Integrate Eq. (5.7) by Simpson's rule. Use ae_over_theta directly even at theta_gamma=0.
double energy_integral(double theta_gamma, double lo, double hi)
{
    const int n=4096;
    const double dy=(hi-lo)/n;
    vector<double> y(n+1);
    for(int i=0; i<=n; ++i) y[i]=lo+i*dy;

    vector<dc::Coefficients> rates;
    dc::setup_coefficients(y,theta_gamma,rates);
    double integral=0.0;
    for(int i=0; i<=n; ++i)
    {
        const double w=(i==0 || i==n) ? 1.0 : (i%2 ? 4.0 : 2.0);
        integral+=w*rates[i].H_DC*rates[i].ae_over_theta*y[i]/(-expm1(-y[i]));
    }
    return integral*dy/3.0;
}

int main()
{
    const double theta_gamma=0.02;
    const double above=nextafter(150.0,151.0);
    const vector<double> y={0.0,5.0,10.0,10.5,11.0,20.0,100.0,125.0,150.0,151.0,5.0};
    vector<dc::Coefficients> rates;
    dc::setup_coefficients(y,theta_gamma,rates);
    check(rates.size()==y.size(),"grid size");
    cout << "# theta_gamma = " << theta_gamma << "\n# y   H_DC   a_e   a_e/theta_gamma\n";
    cout << setprecision(12);
    for(size_t i=0; i<rates.size(); ++i)
    {
        const dc::Coefficients &r=rates[i];
        cout << y[i] << " " << r.H_DC << " " << r.a_e << " " << r.ae_over_theta << "\n";
        check(close(r.H_DC,dc::H_DC(y[i],theta_gamma)) &&
              close(r.a_e,dc::a_e(y[i],theta_gamma)) &&
              close(r.ae_over_theta,dc::ae_over_theta(y[i],theta_gamma)),"grid and scalar disagree");
        check(close(r.a_e,theta_gamma*r.ae_over_theta),"temperature scaling");
    }

    // Independent NumPy evaluation of the manuscript polynomials and Chebyshev sums.
    check(close(rates[1].H_DC,0.01062105763720617) && close(rates[1].a_e,0.2159849249909711),"Table 1");
    check(close(rates[3].H_DC,2.033518135046996e-6) && close(rates[3].a_e,0.4240802403880673),"join");
    check(close(rates[5].H_DC,9.2067302266347e-14) && close(rates[5].a_e,0.6445813699613606),"Wien tail");
    check(close(rates[6].H_DC,3.60867492268523e-81) && close(rates[6].a_e,1.084255219560282),"y=100");
    check(close(rates[7].H_DC,1.269908501996371e-102) && close(rates[7].a_e,1.116029755411484),"y=125");
    check(close(rates[8].H_DC,3.958529135325481e-124) && close(rates[8].a_e,1.136908878485111),"y=150");
    check(dc::H_DC(above,theta_gamma)==0.0,"first frequency above 150");
    check(rates[9].H_DC==0.0 && rates[9].a_e==0.0 && rates[9].ae_over_theta==0.0,"above cutoff");
    check(rates.back().H_DC==rates[1].H_DC,"grid truncated at cutoff");
    check(dc::ae_over_theta(150.0,0.0)>0.0 && dc::ae_over_theta(above,0.0)==0.0,"cold cutoff");
    check(dc::H_DC(numeric_limits<double>::max(),0.03)==0.0,"large finite frequency");
    check(dc::H_DC(0,0)==1.0 && close(dc::ae_over_theta(0,0),3.579736267392906),"soft limit");
    check(dc::a_e(100,0)==0.0 && dc::ae_over_theta(100,0)>0.0,"cold limit");

    // The cutoff is on the thermal grid, including when T_gamma and T_z differ.
    for(double r : {0.75,1.0,1.25})
    {
        const double theta_z=0.02/r;
        for(double y0 : {0.0,5.0,10.5,125.0,150.0})
            check(close(dc::H_DC_Tz(r*y0,theta_z,r),pow(r,5)*dc::H_DC(y0,0.02)),"T_z emissivity");
        check(dc::H_DC_Tz(151.0*r,theta_z,r)==0.0,"T_z soft cutoff");
    }

    // The tabulated integral covers 1e-4 to 10. The last column is a fraction of the full rate.
    const double theta[]={0.001,0.01,0.02,0.03};
    const double direct[]={16.0537863,12.9096686,10.4541569,8.6767830};
    const double fit[]={16.0538115,12.9096845,10.4541528,8.6767941};
    const double tail_ppm[]={120.57,81.84,60.33,48.00};
    cout << "# theta_gamma   integral   error_ppm   tail_ppm\n";
    for(int i=0; i<4; ++i)
    {
        const double low=energy_integral(theta[i],1.e-4,10.0);
        const double high=energy_integral(theta[i],10.0,11.0)+energy_integral(theta[i],11.0,dc::y_cutoff);
        const double ppm=1.e6*(low/direct[i]-1.0);
        const double tail=1.e6*high/(low+high);
        cout << theta[i] << " " << low << " " << ppm << " " << tail << "\n";
        check(abs(low-fit[i])<5.1e-8 && abs(ppm)<1.6,"Table 2 integral");
        check(abs(tail-tail_ppm[i])<0.02,"Table 2 tail fraction");
    }

    const double nan=numeric_limits<double>::quiet_NaN();
    for(double bad : {-0.01,numeric_limits<double>::infinity(),nan})
    {
        try { dc::setup_coefficients({1.0,bad},theta_gamma,rates); check(false,"invalid y accepted"); }
        catch(const domain_error &) {}
        check(rates.size()==y.size() && rates[0].H_DC==dc::H_DC(0,theta_gamma),"grid modified");
    }
    for(double bad : {-0.001,0.031,nan})
    {
        try { dc::coefficients(1.0,bad); check(false,"invalid theta_gamma accepted"); }
        catch(const domain_error &) {}
    }
    dc::setup_coefficients({},0.0,rates);
    check(rates.empty(),"empty grid");
    cout << "# All checks passed.\n";
}
