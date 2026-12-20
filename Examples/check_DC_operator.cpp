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
#include <limits>
#include <stdexcept>
#include <utility>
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
    vector<double> Delta_n_over_G(y.size());
    for(size_t i=0; i<y.size(); ++i) Delta_n_over_G[i]=y[i]/tanh(0.5*y[i])-4.0;
    return Delta_n_over_G;
}

double weighted_sum(const vector<double> &x, const vector<double> &y)
{
    double value=0.0;
    for(size_t i=0; i<x.size(); ++i) value+=x[i]*y[i];
    return value;
}

// Test whole columns, not only one spectrum. M-M_soft must conserve hard photon number.
// Only the full operator has a nonzero electron row. Pure emissivity is an external source.
void check_columns(const dc::MixingMatrix &m)
{
    const size_t n=m.y.size();
    for(size_t j=0; j<n; ++j)
    {
        check(m.B[j]>=0 && m.M[j][j]==-m.B[j],"diagonal");
        double num=0.0, scaleN=0.0, scaleE=0.0;
        double energy=m.mode==dc::Mode::full ? m.w[j]*m.E[j] : 0.0;
        for(size_t i=0; i<n; ++i)
        {
            const double x=m.w[i]*m.M[i][j], xt=m.w[j]*m.M[j][i];
            if(m.mode!=dc::Mode::emissivity_Y)
                check(abs(x-xt)<=1.e-13*(abs(x)+abs(xt)),"weighted symmetry");
            const double soft=m.w[i]*m.M_soft[i][j];
            num+=(x-soft)/m.x[i];
            scaleN+=(abs(x)+abs(soft))/m.x[i];
            energy+=x;
            scaleE+=abs(x);
        }
        check(abs(num)<=2.e-12*scaleN,"hard photon number column");
        if(m.mode!=dc::Mode::emissivity_only) check(abs(energy)<=2.e-12*scaleE,"energy column");
    }
    // A common temperature shift has Delta n_i = G_i Theta_e at every frequency.
    const double Theta_e=0.13;
    const vector<double> Delta_n_over_G(n,Theta_e);
    const auto equilibrium=m.apply(Delta_n_over_G,Theta_e);
    check(equilibrium.matter==0.0,"nonzero equilibrium heating");
    for(size_t i=0; i<n; ++i)
        check(equilibrium.photons[i]==0.0 && equilibrium.soft[i]==0.0,"nonzero equilibrium rate");
}

void check_balance(const dc::MixingMatrix &m, const dc::Response &r)
{
    double num=0.0, energy=r.matter, scaleN=0.0, scaleE=0.0;
    for(size_t i=0; i<m.y.size(); ++i)
    {
        const double dN=m.w[i]*r.hard[i]/m.x[i], dE=m.w[i]*r.photons[i];
        num+=dN;
        energy+=dE;
        scaleN+=abs(dN);
        scaleE+=abs(dE);
    }
    check(abs(num)<=1.e-11*scaleN,"hard number integral");
    if(m.mode!=dc::Mode::full) check(r.matter==0.0,"unexpected electron exchange");
    if(m.mode!=dc::Mode::emissivity_only)
        check(abs(energy)<=1.e-11*scaleE,"matter plus photon energy");
}

// Eq. (9.7). Test the conversion to unscaled variables using independent, arbitrary units.
void check_block(const dc::MixingMatrix &m)
{
    const double kappa=1.7e-6, Tz=2.5e5, ratio=0.37, Theta_e=-0.04;
    const size_t n=m.y.size();
    const auto block=m.coupled_matrix(kappa,Tz,ratio);
    if(m.mode!=dc::Mode::full)
        for(double entry : block[n]) check(entry==0.0,"electron feedback in simplified block");
    vector<double> Delta_n_over_G(n), state(n+1);
    state[n]=Theta_e*Tz*m.Tg_Tz;
    for(size_t i=0; i<n; ++i)
    {
        const double y=m.y[i];
        Delta_n_over_G[i]=cos(0.7*y)/(1+y);
        const double G=y*exp(y)/pow(expm1(y),2);
        state[i]=G*Delta_n_over_G[i];
    }
    const auto r=m.apply(Delta_n_over_G,Theta_e);
    check_balance(m,r);
    for(size_t i=0; i<n; ++i)
        check(abs(weighted_sum(block[i],state)*pow(m.x[i],3)/kappa-r.photons[i])<2.e-11,
              "unscaled photon block");
    check(abs(weighted_sum(block[n],state)/(kappa*ratio)-r.matter)<2.e-12,"unscaled electron block");
}

//==================================================================================================
// Compare all stored quantities with an independent single-temperature setup.
//==================================================================================================
void check_state(const dc::MixingMatrix &m, const dc::MixingMatrix &reference)
{
    check(m.mode==reference.mode && m.Y_energy==reference.Y_energy,"mode or Y shape");
    check(m.theta_gamma==reference.theta_gamma && m.order==reference.order,"temperature or order");
    check(m.Tg_Tz==reference.Tg_Tz && m.x==reference.x,"reference temperature or grid");
    check(m.y==reference.y && m.w==reference.w,"grid or quadrature changed");
    check(m.M==reference.M && m.M_soft==reference.M_soft,"stale photon matrix");
    check(m.B==reference.B && m.E==reference.E && m.E_soft==reference.E_soft,"stale loss or column");
    check(m.rates.size()==m.y.size(),"missing fits");
    for(size_t i=0; i<m.y.size(); ++i)
    {
        auto rate=dc::coefficients(m.y[i],m.theta_gamma);
        if(m.mode!=dc::Mode::full) rate.a_e=rate.ae_over_theta=0.0;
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
// Change the reference temperature without changing the physical DC problem.
//==================================================================================================
void check_scaled(double value, double expected, const char *what)
{
    check(abs(value-expected)<=2.e-11*max(abs(expected),1.e-20),what);
}

void check_reference_grid(double Tg_Tz, double theta_z, int order, dc::Mode mode=dc::Mode::full)
{
    const double r=Tg_Tz, theta_gamma=r*theta_z, Theta_e=-0.017;
    auto x=grid(81,1.e-5,140.0,0.035);
    vector<double> y(x.size()), wx(x.size()), wy(x.size());
#ifdef DC_WITH_CSPACK
    CSpack_weights::Integral_weights_logx(x,wx);
#else
    for(size_t i=0; i<x.size(); ++i) wx[i]=0.2*x[i];
#endif
    for(size_t i=0; i<x.size(); ++i)
    {
        y[i]=x[i]/r;
        wy[i]=wx[i]/r;
    }

    dc::Mdc_representation ref(mode), thermal(mode);
    ref.init_Tz(x,wx,theta_z,r,order);
    thermal.init(y,wy,theta_gamma,order);
    const auto &m=ref.data();
    const auto &g=thermal.data();
    check(m.x==x && m.y==y && m.w==wx && m.theta_gamma==theta_gamma,"reference grid");
    check_columns(m);
    check_block(m);

    const auto Delta_n_over_G=Y_over_G(y);
    const auto a=ref.apply(Delta_n_over_G,Theta_e);
    const auto b=thermal.apply(Delta_n_over_G,Theta_e);
    check_balance(m,a);
    for(size_t i=0; i<x.size(); ++i)
    {
        check_scaled(m.H_DC_Tz(i),pow(r,5)*g.rates[i].H_DC,"emissivity on x grid");
        check_scaled(m.rates[i].a_e,g.rates[i].a_e,"electron energy fraction");
        check_scaled(m.rates[i].ae_over_theta,g.rates[i].ae_over_theta,"cold-limit fit");
        check_scaled(m.B[i],pow(r,5)*g.B[i],"reference loss term");
        check_scaled(m.E[i],pow(r,5)*g.E[i],"reference temperature column");
        check_scaled(m.E_soft[i],pow(r,5)*g.E_soft[i],"reference soft column");
        check_scaled(a.photons[i],pow(r,5)*b.photons[i],"photon scaling");
        check_scaled(a.soft[i],pow(r,5)*b.soft[i],"production scaling");
        // The difference F - F_soft can vanish even for two large terms.
        const double scale=abs(a.photons[i])+abs(a.soft[i]);
        check(abs(a.hard[i]-pow(r,5)*b.hard[i])<=2.e-11*scale,"redistribution scaling");
    }
    check_scaled(a.matter,pow(r,6)*b.matter,"matter scaling");

    // The unscaled (Delta n, Delta T_e) block must agree in physical units on either grid.
    const auto block=ref.coupled_matrix(1.7e-6,2.5e5,0.37);
    const auto physical=thermal.coupled_matrix(1.7e-6*r*r,2.5e5*r,0.37*pow(r,4));
    for(size_t i=0; i<block.size(); ++i)
        for(size_t j=0; j<block.size(); ++j)
            check_scaled(block[i][j],physical[i][j],"physical block depends on T_z");
}

void check_reference_updates()
{
    const auto x=grid(61,1.e-5,18.0,0.025);
    dc::Mdc_representation op(x,0.02,3);
    dc::MixingMatrix original=op.data();
    op.init_Tz(x,0.02,1.0,3);
    check_state(op.data(),original);

    // Change T_gamma/T_z at fixed theta_gamma, including a shift close to machine precision.
    op.set_temperature_grid({0.019,0.021});
    for(double r : {1.25,0.875,1.0+1.e-12,1.0})
    {
        const double theta_z=0.02/r;
        op.update_Tz(theta_z,r);
        dc::Mdc_representation lo, hi;
        lo.init_Tz(x,0.019/r,r,3);
        hi.init_Tz(x,0.021/r,r,3);
        // Use exactly the selected knots even if dividing by r and multiplying back rounds.
        lo.update_temperature(0.019);
        hi.update_temperature(0.021);
        check_state(op.data(),dc::interpolate(lo.data(),hi.data(),theta_z*r));

        // Subtract the shifted blackbody before projecting onto G(y).
        vector<double> Delta_n_z(x.size());
        for(size_t i=0; i<x.size(); ++i)
        {
            const long double y=(long double)x[i]/r;
            const long double Gy=y*exp(y)/pow(expm1(y),2);
            Delta_n_z[i]=1.0L/expm1(y)-1.0L/expm1((long double)x[i])+0.003L*Gy;
        }
        const auto Delta_n_over_G=op.data().Delta_n_over_G_from_Tz(Delta_n_z);
        for(double value : Delta_n_over_G)
            check(abs(value-0.003)<2.e-14,"blackbody shift relative to T_z");
        const double *row=op.data().M[0].data();
        op.update_Tz(theta_z,r);
        check(op.data().M[0].data()==row,"repeated reference temperature rebuilt the matrix");
    }

    op.set_temperature_grid({});
    check_state(op.data(),original);
    for(double bad : {0.0,-1.0,numeric_limits<double>::quiet_NaN(),numeric_limits<double>::infinity()})
    {
        try { op.update_Tz(0.02,bad); check(false,"invalid ratio allowed"); }
        catch(const domain_error &) {}
        check_state(op.data(),original);
    }
    try { op.update_Tz(0.02,2.0); check(false,"thermal temperature outside the fit"); }
    catch(const domain_error &) {}
    check_state(op.data(),original);
    op.update_Tz(0.01,1.2);
    try { dc::interpolate(op.data(),original,0.015); check(false,"mixed reference grids"); }
    catch(const invalid_argument &) {}
}

//==================================================================================================
// Compare the four prescriptions on the same grid and distortion.
//==================================================================================================
void check_modes()
{
    using dc::Mode;
    const auto y=grid(151,1.e-5,160.0,0.018);
    const auto Delta_n_over_G=Y_over_G(y);
    const double theta=0.02, Theta_e=0.07;
    const size_t n=y.size();
    dc::Mdc_representation op(Mode::emissivity_only);
    op.init(y,theta,3);
    const auto &m=op.data();

    const auto local=op.apply(Delta_n_over_G,Theta_e);
    const double emitted=weighted_sum(m.w,local.soft);
    check(emitted>0.0 && local.matter==0.0,"prescribed emissivity");
    for(size_t i=0; i<n; ++i)
    {
        const double K=dc::H_DC(y[i],theta)*y[i]/(-expm1(-y[i]));
        check_scaled(local.soft[i],K*(Theta_e-Delta_n_over_G[i]),"diagonal source");
        check(m.E[i]==K && m.B[i]==K && m.E_soft[i]==K,"emission coefficient");
        check(local.hard[i]==0.0 && local.photons[i]==local.soft[i],"unexpected redistribution");
        for(size_t j=0; j<n; ++j)
            check(m.M[i][j]==(i==j ? -K : 0.0),"emission matrix");
    }
    check(m.E[n-2]>0.0 && m.E.back()==0.0,"local cutoff or missing high-frequency bin");

    op.set_mode(Mode::emissivity_Y);
    const auto compensated=op.apply(Delta_n_over_G,Theta_e);
    check(compensated.soft==local.soft && compensated.matter==0.0,"Y source changed the emission");
    check_balance(m,compensated);
    check_scaled(weighted_sum(m.w,compensated.hard),-emitted,"Y energy");
    check(m.Y_energy.front()<0.0 && m.Y_energy.back()>0.0,"Y signs");
    for(size_t i=0; i<n; ++i)
        check_scaled(compensated.hard[i],-emitted*m.Y_energy[i],"Y compensation");
    // Independently project the usual Y shape onto the number-conserving subspace.
    vector<double> number(n), shape(n);
    for(size_t i=0; i<n; ++i)
    {
        number[i]=pow(y[i],3)*exp(y[i])/pow(expm1(y[i]),2);
        shape[i]=number[i]*Delta_n_over_G[i];
    }
    const double correction=weighted_sum(m.w,shape)/weighted_sum(m.w,number);
    for(size_t i=0; i<n; ++i) shape[i]=y[i]*(shape[i]-correction*number[i]);
    const double norm=weighted_sum(m.w,shape);
    for(size_t i=0; i<n; ++i)
        check_scaled(m.Y_energy[i],shape[i]/norm,"discrete Y shape");

    const auto temperature=op.apply(vector<double>(n,0.0),1.0);
    check_balance(m,temperature);
    check(temperature.soft==m.E_soft,"Y production column");
    for(size_t i=0; i<n; ++i)
        check(abs(temperature.photons[i]-m.E[i])<=2.e-15*(abs(m.E_soft[i])+abs(temperature.hard[i])),
              "Y temperature column");

    op.set_mode(Mode::gould);
    const auto gould=op.apply(Delta_n_over_G,Theta_e);
    check_balance(m,gould);
    check(gould.photons==op.apply(Delta_n_over_G,0.0).photons && gould.matter==0.0,
          "Gould electron feedback");
    check(weighted_sum(m.w,gould.soft)>0.0 && gould.soft!=local.soft,"missing pair redistribution");

    // At finite temperature the Gould conditional distribution stays fixed. Each production
    // row therefore scales with H_DC alone. At zero the exact cold pair kernel is recovered.
    const size_t k=100;
    const auto row=m.M_soft[k];
    const double H=m.rates[k].H_DC;
    op.update_temperature(0.01);
    const double ratio=m.rates[k].H_DC/H;
    check(abs(ratio-1.0)>0.01 && abs(row[k])>0.1,"Gould thermal normalisation");
    for(size_t j=0; j<n; ++j)
        check(abs(m.M_soft[k][j]-ratio*row[j])<1.e-12*abs(row[k]),"Gould pair shape changed");
    op.update_temperature(0.0);
    dc::MixingMatrix cold;
    dc::compute_mixing_matrix(y,0.0,cold,3);
    check(m.M==cold.M && m.M_soft==cold.M_soft,"Gould cold kernel");

    op.set_mode(Mode::full);
    op.update_temperature(theta);
    const auto full=op.apply(Delta_n_over_G,Theta_e);
    check(full.matter!=0.0 && full.photons!=gould.photons,"missing thermal exchange");
    check_balance(m,full);

    cout << setprecision(10) << "# mode  soft energy  hard energy  matter\n";
    for(const auto &entry : {make_pair("emissivity_only",local),make_pair("emissivity_Y",compensated),
                             make_pair("gould",gould),make_pair("full",full)})
        cout << entry.first << " " << weighted_sum(m.w,entry.second.soft) << " "
             << weighted_sum(m.w,entry.second.hard) << " " << entry.second.matter << "\n";
}

void check_mode_updates()
{
    using dc::Mode;
    const auto x=grid(71,1.e-5,90.0,0.04);
    dc::Mdc_representation op;
    op.init(x,0.02);
    op.set_temperature_grid({0.019,0.021});
    for(Mode mode : {Mode::gould,Mode::emissivity_Y,Mode::emissivity_only,Mode::full})
    {
        op.set_mode(mode);
        check(op.mode()==mode && op.data().mode==mode,"mode not selected");
        dc::MixingMatrix lo, hi, direct;
        dc::compute_mixing_matrix(x,0.019,lo,1,mode);
        dc::compute_mixing_matrix(x,0.021,hi,1,mode);
        dc::compute_mixing_matrix(x,0.020,direct,1,mode);
        const auto mid=dc::interpolate(lo,hi,0.020);
        check_block(mid);
        const bool pair=mode==Mode::gould || mode==Mode::full;
        check_state(op.data(),pair ? mid : direct);
        op.update_temperature(0.021);
        check_state(op.data(),hi);
        op.update_temperature(0.020);
        check_state(op.data(),pair ? mid : direct);
        try { op.update_temperature(-0.01); check(false,"negative temperature allowed"); }
        catch(const domain_error &) {}
        check_state(op.data(),pair ? mid : direct);

        op.update_Tz(0.016,1.25);
        check(op.data().mode==mode && op.data().Tg_Tz==1.25,"lost mode on grid update");
        check_block(op.data());
        op.update_Tz(0.020,1.0);
        check_state(op.data(),pair ? mid : direct);
    }
    dc::MixingMatrix local;
    dc::compute_mixing_matrix(x,0.021,local,1,Mode::emissivity_only);
    try { dc::interpolate(op.data(),local,0.0205); check(false,"mixed modes accepted"); }
    catch(const invalid_argument &) {}
}

//==================================================================================================
// Nonuniform grid and manuscript benchmarks
//==================================================================================================
int main()
{
    check_modes();
    check_mode_updates();
    for(auto mode : {dc::Mode::emissivity_only,dc::Mode::emissivity_Y,dc::Mode::gould})
        check_reference_grid(1.25,0.016,3,mode);
    check_updates();
    check_reference_updates();
    check_reference_grid(1.25,0.016,1);
    check_reference_grid(0.875,0.024,3);
    check_reference_grid(1.125,0.0,3);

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
    const auto Delta_n_over_G=Y_over_G(knots);
    dc::Mdc_representation log_grid(knots,0.02);
    const auto &m=log_grid.data();
    const auto spectrum=log_grid.apply(Delta_n_over_G,0.0);
    check_balance(m,spectrum);
    check(abs(weighted_sum(m.w,spectrum.soft)-17.03290648)<2.e-7,"linear grid soft energy");
    check(abs(spectrum.matter+1.53399033)<2.e-7,"linear grid matter");
    const auto te=m.apply(vector<double>(knots.size(),0.0),1.0);
    check_balance(m,te);
    check(abs(weighted_sum(m.w,te.soft)-0.209100)<1.e-6 &&
          abs(weighted_sum(m.w,te.hard)+0.187099)<1.e-6 &&
          abs(te.matter+0.022001)<1.e-6,"electron temperature column");

    log_grid.set_temperature_grid({0.019,0.021});
    const auto interp=log_grid.apply(Delta_n_over_G,0.0);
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
    const auto cold=m.apply(Delta_n_over_G,0.0);
    check_balance(m,cold);
    check(abs(weighted_sum(m.w,cold.soft)-26.52123)<2.e-5 && cold.matter==0.0,"Gould energy");
    log_grid.update_temperature(0.02);
    const auto hot=m.apply(Delta_n_over_G,0.0);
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
