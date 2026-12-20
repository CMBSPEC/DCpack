// Nonuniform-grid example and conservation checks for the double Compton operator.
// From the DCpack root, compile and run with
// c++ -std=c++11 -O3 -IInclude Source/DC_mixing_matrix.cpp Examples/check_DC_operator.cpp -o /tmp/dc_matrix
// /tmp/dc_matrix
// Optionally define DC_WITH_CSPACK and link with CSpack to exercise its integration weights.

#include "DC_mixing_matrix.h"
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
#ifdef DC_WITH_CSPACK
#include "CSpack_weights.h"
#endif

using namespace std;
namespace dc = DC_mixing_matrix;

void check(bool ok, const char *what)
{
    if(!ok) throw runtime_error(what);
}

vector<double> grid(size_t n, double lo, double hi, double warp=0.0)
{
    vector<double> y(n);
    for(size_t i=0; i<n; ++i)
    {
        const double t=double(i)/(n-1);
        y[i]=lo*pow(hi/lo,t+warp*sin(6.283185307179586*t));
    }
    y.front()=lo;
    y.back()=hi;
    return y;
}

vector<double> Y_over_G(const vector<double> &y)
{
    vector<double> d(y.size());
    for(size_t i=0; i<y.size(); ++i) d[i]=y[i]/tanh(0.5*y[i])-4.0;
    return d;
}

double weighted_sum(const vector<double> &x, const vector<double> &y)
{
    double value=0.0;
    for(size_t i=0; i<x.size(); ++i) value+=x[i]*y[i];
    return value;
}

// Test whole columns, not only one spectrum. M-M_soft must conserve hard photon number.
// Applied to a photon column, the electron row has coefficient w_j E_j.
void check_columns(const dc::MixingMatrix &m)
{
    const size_t n=m.y.size();
    for(size_t j=0; j<n; ++j)
    {
        check(m.B[j]>=0 && m.M[j][j]==-m.B[j],"diagonal");
        double num=0, energy=m.w[j]*m.E[j], scaleN=0, scaleE=0;
        for(size_t i=0; i<n; ++i)
        {
            const double x=m.w[i]*m.M[i][j], xt=m.w[j]*m.M[j][i];
            check(abs(x-xt)<=1.e-13*(abs(x)+abs(xt)),"weighted symmetry");
            const double soft=m.w[i]*m.M_soft[i][j];
            num+=(x-soft)/m.y[i];
            scaleN+=(abs(x)+abs(soft))/m.y[i];
            energy+=x;
            scaleE+=abs(x);
        }
        check(abs(num)<=2.e-12*scaleN,"hard photon number column");
        check(abs(energy)<=2.e-12*scaleE,"energy column");
    }
    const auto equilibrium=m.apply(vector<double>(n,0.13),0.13);
    check(equilibrium.matter==0.0,"nonzero equilibrium heating");
    for(size_t i=0; i<n; ++i)
        check(equilibrium.photons[i]==0.0 && equilibrium.soft[i]==0.0,"nonzero equilibrium rate");
}

void check_balance(const dc::MixingMatrix &m, const dc::Response &r)
{
    double num=0.0, energy=r.matter, scaleN=0.0, scaleE=0.0;
    for(size_t i=0; i<m.y.size(); ++i)
    {
        const double dN=m.w[i]*r.hard[i]/m.y[i], dE=m.w[i]*r.photons[i];
        num+=dN;
        energy+=dE;
        scaleN+=abs(dN);
        scaleE+=abs(dE);
    }
    check(abs(num)<=1.e-11*scaleN,"hard number integral");
    check(abs(energy)<=1.e-11*scaleE,"matter plus photon energy");
}

// Eq. (9.7). Test the conversion to unscaled variables using independent, arbitrary units.
void check_block(const dc::MixingMatrix &m)
{
    const double kappa=1.7e-6, Tg=2.5e5, ratio=0.37, delta_e=-0.04;
    const size_t n=m.y.size();
    const auto block=m.coupled_matrix(kappa,Tg,ratio);
    vector<double> d(n), state(n+1);
    state[n]=delta_e*Tg;
    for(size_t i=0; i<n; ++i)
    {
        const double y=m.y[i];
        d[i]=cos(0.7*y)/(1+y);
        const double G=y*exp(y)/pow(expm1(y),2);
        state[i]=G*d[i];
    }
    const auto r=m.apply(d,delta_e);
    check_balance(m,r);
    for(size_t i=0; i<n; ++i)
        check(abs(weighted_sum(block[i],state)*pow(m.y[i],3)/kappa-r.photons[i])<2.e-11,
              "unscaled photon block");
    check(abs(weighted_sum(block[n],state)/(kappa*ratio)-r.matter)<2.e-12,"unscaled electron block");
}

//==================================================================================================
// Compare all stored quantities with an independent single-temperature setup.
//==================================================================================================
void check_state(const dc::MixingMatrix &m, const dc::MixingMatrix &reference)
{
    check(m.theta_gamma==reference.theta_gamma && m.order==reference.order,"temperature or order");
    check(m.y==reference.y && m.w==reference.w,"grid or quadrature changed");
    check(m.M==reference.M && m.M_soft==reference.M_soft,"stale photon matrix");
    check(m.B==reference.B && m.E==reference.E && m.E_soft==reference.E_soft,"stale loss or column");
    check(m.rates.size()==m.y.size(),"missing fits");
    for(size_t i=0; i<m.y.size(); ++i)
    {
        const auto rate=dc::coefficients(m.y[i],m.theta_gamma);
        check(m.rates[i].H_DC==rate.H_DC && m.rates[i].a_e==rate.a_e &&
              m.rates[i].ae_over_theta==rate.ae_over_theta,"stale coefficient");
    }
}

void check_updates()
{
    dc::Mdc_representation op;
    try { op.update_temperature(0.0); check(false,"uninitialised update"); }
    catch(const logic_error &) {}

    const auto y=grid(63,1.e-5,150.0,0.04);
    vector<double> w(y.size());
    for(size_t i=0; i<w.size(); ++i) w[i]=0.2*y[i];
    op.init(y,w,0.0,3);
    dc::MixingMatrix reference;
    dc::compute_mixing_matrix(y,0.0,w,reference,3);
    check_state(op.data(),reference);

    op.update_temperature(0.02);
    dc::compute_mixing_matrix(y,0.02,w,reference,3);
    check_state(op.data(),reference);
    const double *row=op.data().M[0].data();
    check(op.Get_Mdc(0.02)[0].data()==row,"repeated temperature rebuilt the matrix");
    const auto r=op.apply(Y_over_G(y),0.13);
    check_balance(op.data(),r);
    check(op.coupled_matrix(0.4,1.5,0.25)==reference.coupled_matrix(0.4,1.5,0.25),"coupled block");

    // A failed update must leave the working matrix intact.
    try { op.update_temperature(0.031); check(false,"temperature out of range"); }
    catch(const domain_error &) {}
    try { op.set_temperature_grid({0.01,0.01}); check(false,"duplicate temperatures"); }
    catch(const invalid_argument &) {}
    try { op.init({1.0,0.1},0.02); check(false,"unsorted grid"); }
    catch(const invalid_argument &) {}
    check_state(op.data(),reference);

    // Interpolate, cross a knot in both directions, then leave the tabulated range.
    dc::MixingMatrix cold, lo, hi, hot;
    dc::compute_mixing_matrix(y,0.0,w,cold,3);
    dc::compute_mixing_matrix(y,0.019,w,lo,3);
    dc::compute_mixing_matrix(y,0.021,w,hi,3);
    dc::compute_mixing_matrix(y,0.023,w,hot,3);
    op.set_temperature_grid({0.0,0.019,0.021,0.023});
    check_state(op.data(),dc::interpolate(lo,hi,0.02));
    check_columns(op.data());
    dc::Matrix copy;
    op.Get_Mdc(0.021,copy);
    check_state(op.data(),hi);
    op.update_temperature(0.022);
    check(copy==hi.M,"returned matrix copy changed");
    check_state(op.data(),dc::interpolate(hi,hot,0.022));
    op.update_temperature(0.0205);
    check_state(op.data(),dc::interpolate(lo,hi,0.0205));
    op.update_temperature(0.01);
    check_state(op.data(),dc::interpolate(cold,lo,0.01));
    op.update_temperature(0.0);
    check_state(op.data(),cold);
    op.update_temperature(0.03);
    dc::compute_mixing_matrix(y,0.03,w,reference,3);
    check_state(op.data(),reference);

    op.update_temperature(0.02);
    op.set_temperature_grid({});
    dc::compute_mixing_matrix(y,0.02,w,reference,3);
    check_state(op.data(),reference);

    // Reinitialisation must drop the old weights, stencils and temperature grid.
    op.set_temperature_grid({0.019,0.021});
    const auto y2=grid(39,1.e-4,100.0);
    op.init(y2,0.019);
    op.update_temperature(0.02);
    dc::compute_mixing_matrix(y2,0.02,reference);
    check_state(op.data(),reference);
    check_columns(op.data());
}

//==================================================================================================
// Nonuniform grid and manuscript benchmarks
//==================================================================================================
int main()
{
    check_updates();

    // This grid is nonuniform in both y and ln y. Supply the same dy weights as the host code.
    auto y=grid(1000,1.e-5,150.0,0.04);
    vector<double> w;
#ifdef DC_WITH_CSPACK
    CSpack_weights::Integral_weights_logx(y,w);
#else
    w.resize(y.size());
    for(size_t i=0; i<y.size(); ++i)
        w[i]=0.5*(y[min(i+1,y.size()-1)]-y[i==0 ? 0 : i-1]);
#endif
    dc::Mdc_representation op;
    cout << setprecision(10) << "# order  soft energy  hard energy  matter\n";
    for(int order : {1,3})
    {
        op.init(y,w,0.02,order);
        const auto &m=op.data();
        const auto r=op.apply(Y_over_G(y),0.0);
        cout << order << " " << weighted_sum(w,r.soft) << " " << weighted_sum(w,r.hard) << " " << r.matter << "\n";
        check_balance(m,r);
        check_columns(m);
        check_block(m);
        check(m.E_soft.back()==0.0 && m.B.back()>0.0,"hard endpoint was discarded");
    }

    // Reproduce the Sec. 9 log-grid benchmark at 80 intervals per decade.
    const auto knots=grid(641,1.e-6,100.);
    const auto d=Y_over_G(knots);
    dc::Mdc_representation log_grid(knots,0.02);
    const auto &m=log_grid.data();
    const auto spectrum=log_grid.apply(d,0.0);
    check_balance(m,spectrum);
    check(abs(weighted_sum(m.w,spectrum.soft)-17.03290648)<2.e-7,"linear grid soft energy");
    check(abs(spectrum.matter+1.53399033)<2.e-7,"linear grid matter");
    const auto te=m.apply(vector<double>(knots.size(),0.0),1.0);
    check_balance(m,te);
    check(abs(weighted_sum(m.w,te.soft)-0.209100)<1.e-6 &&
          abs(weighted_sum(m.w,te.hard)+0.187099)<1.e-6 &&
          abs(te.matter+0.022001)<1.e-6,"electron temperature column");

    log_grid.set_temperature_grid({0.019,0.021});
    const auto interp=log_grid.apply(d,0.0);
    check_columns(m);
    check_balance(m,interp);
    double error=0.0, peak=0.0;
    for(size_t i=0; i<knots.size(); ++i)
    {
        error=max(error,abs(interp.photons[i]-spectrum.photons[i]));
        peak=max(peak,abs(spectrum.photons[i]));
    }
    cout << "# temperature interpolation, peak error (%) " << 100*error/peak << "\n";
    check(error/peak<0.00035 && abs(interp.matter/spectrum.matter-1.0)<0.00083,
          "temperature interpolation");
    log_grid.init(knots,0.0,3);
    const auto cold=m.apply(d,0.0);
    check_balance(m,cold);
    check(abs(weighted_sum(m.w,cold.soft)-26.52123)<2.e-5 && cold.matter==0.0,"Gould energy");
    log_grid.update_temperature(0.02);
    const auto hot=m.apply(d,0.0);
    // Independent pointwise quadratures of the production and gain-minus-loss integrals.
    check(abs(hot.photons[480]-5.11103539049)<3.e-5 &&
          abs(hot.photons[560]+3.27714727450)<3.e-5,"spectrum at y=1 and y=10");
    check(abs(weighted_sum(m.w,hot.soft)-17.02962)<2.e-5 &&
          abs(weighted_sum(m.w,hot.hard)+15.49593)<2.e-5 &&
          abs(hot.matter+1.53369)<1.e-5,"thermal energy");

    // A photon above the soft cutoff may still participate as a hard photon.
    log_grid.init(grid(241,1.e-5,160.0),0.02);
    check(m.E_soft.back()==0.0 && m.B.back()>0.0,"hard tail above soft cutoff");

    // A truncated grid must keep the full P_s normalisation, including the omitted tail.
    log_grid.init({1.0,2.0,2.01},0.02);
    check(m.E_soft[0]>0 && m.E_soft[0]<1.e-3 && m.E_soft[1]==0.0,"partial support");
    try { log_grid.init({1.,1.,2.},0.02); check(false,"duplicate allowed"); }
    catch(const invalid_argument &) {}
    try { log_grid.init({1.,2.},{1.,-1.},0.02); check(false,"negative weight allowed"); }
    catch(const invalid_argument &) {}
    cout << "# Operator checks passed.\n";
}
