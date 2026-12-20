//==================================================================================================
// Equilibrium fits used in the double Compton mixing matrix.
// See Appendix C (fits) and Section 9 (matrix) of Double Compton Equilibrium, December 2026.
//==================================================================================================

#include "DC_mixing_matrix.h"

#include <algorithm>
#include <cmath>
#include <utility>
#include <stdexcept>

namespace DC_mixing_matrix {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double I4 = 4.0*pi*pi*pi*pi/15.0;
constexpr double A0 = 2.0*pi*pi/3.0-3.0;
constexpr int N = 13;

//==================================================================================================
// Thermal fits, Appendix C
//==================================================================================================
// Table 1. Factor out exp(-2y) and theta_gamma before joining the fits.
struct Scaled
{
    double H, ae;
};

Scaled rational(double y, double s)
{
    const double PH = (1.0+1.7*y)*(1.0+s*(0.120438-0.0022421*s))
                    + y*y*(1.7234+0.26547*s
                    + y*(1.2071+s*(0.26889-0.032304*s)
                    + y*(0.64920+0.17659*s
                    + y*(0.17306+0.012186*s
                    + y*(0.14691*10.5/I4+0.029412*s)))));
    const double QH = (1.0+0.2*y)*(1.0+s*(0.545222+0.043148*s))
                    + y*y*(0.14691+s*(0.099135+0.011474*s)
                    + y*(s*(0.022175+0.010626*s)
                    + y*(0.00024813*s*s)));
    const double Pe = (1.0+0.46697*y)*(1.0-s*(0.00897344+0.035592*s))
                    + y*y*(0.099199+0.053884*s
                    + y*(0.11271+0.059994*s
                    + y*(0.14576+0.10678*s
                    + y*(0.00089048*127.0/(35.0*A0)+0.00018492*s))));
    const double Qe = (1.0+0.46697*y)*(1.0+s*(0.326555-0.082704*s))
                    + y*y*(0.36541+0.30060*s
                    + y*(0.14515+s*(0.098032+0.017078*s)
                    + y*(0.00089048+s*(0.015170+0.0083317*s))));
    return {PH/QH, A0*Pe/Qe};
}

#include "DC_wien_coefficients.inc"

// Clenshaw recurrence for sum_k c[k] T_k(x), including the full constant term.
double chebyshev(const double *c, double x)
{
    double b1=0.0, b2=0.0;
    for(int k=N-1; k>0; --k)
    {
        const double b = c[k]+2.0*x*b1-b2;
        b2=b1;
        b1=b;
    }
    return c[0]+x*b1-b2;
}

void project_temperature(const double c[N][N], double r, double *out)
{
    for(int k=0; k<N; ++k)
    {
        double column[N];
        for(int j=0; j<N; ++j) column[j]=c[j][k];
        out[k]=chebyshev(column, r);
    }
}

void check_temperature(double theta_gamma)
{
    if(!(0.0<=theta_gamma && theta_gamma<=0.03))
        throw domain_error("DC_mixing_matrix requires 0 <= theta_gamma <= 0.03");
}

//--------------------------------------------------------------------------------------------------
// x^3/kappa_DC_z = (T_gamma/T_z)^5 y^3/kappa_DC_gamma since kappa_DC scales as T^2.
//--------------------------------------------------------------------------------------------------
double emissivity_scale(double Tg_Tz)
{
    const double r2=Tg_Tz*Tg_Tz, r5=r2*r2*Tg_Tz;
    if(!(r5>0.0 && isfinite(r5))) throw domain_error("Invalid DC temperature ratio T_gamma/T_z");
    return r5;
}

void check_y(double y)
{
    if(y<0.0 || !isfinite(y))
        throw domain_error("DC_mixing_matrix requires finite y >= 0");
}

// Temperature data are local to a single scalar or grid call. Prepare the tail only if needed.
class Fit
{
    const double theta;
    bool ready;
    double H[N], ae[N];

    Scaled wien(double y)
    {
        if(!ready)
        {
            const double r=2.0*log1p(300.0*theta)/log(10.0)-1.0;
            project_temperature(H_tail, r, H);
            project_temperature(ae_tail, r, ae);
            ready=true;
        }

        const double z=2.0*log10(y/10.0)-1.0;
        return {y*y*y*y*exp(chebyshev(H,z)), y*exp(chebyshev(ae,z))};
    }

    Scaled scaled(double y)
    {
        if(y<=10.0) return rational(y,theta/0.03);
        if(y>=11.0) return wien(y);

        const Scaled low=rational(y,theta/0.03), high=wien(y);
        const double w=(y-10.0)*(y-10.0)*(23.0-2.0*y);
        return {(1.0-w)*low.H+w*high.H, (1.0-w)*low.ae+w*high.ae};
    }

public:
    explicit Fit(double theta_gamma) : theta(theta_gamma), ready(false)
    {
        check_temperature(theta_gamma);
    }

    Coefficients evaluate(double y)
    {
        if(y>y_cutoff) return {0.0, 0.0, 0.0};
        const Scaled values=scaled(y);
        return {exp(-2.0*y)*values.H, theta*values.ae, values.ae};
    }
};

} // anonymous namespace

//==================================================================================================
// Equilibrium coefficients
//==================================================================================================
Coefficients coefficients(double y, double theta_gamma)
{
    check_y(y);
    return Fit(theta_gamma).evaluate(y);
}

double H_DC(double y, double theta_gamma) { return coefficients(y,theta_gamma).H_DC; }
double a_e(double y, double theta_gamma) { return coefficients(y,theta_gamma).a_e; }
double ae_over_theta(double y, double theta_gamma) { return coefficients(y,theta_gamma).ae_over_theta; }

double H_DC_Tz(double x, double theta_z, double Tg_Tz)
{
    const double scale=emissivity_scale(Tg_Tz);
    return scale*H_DC(x/Tg_Tz,theta_z*Tg_Tz);
}

double MixingMatrix :: H_DC_Tz(size_t i) const
{
    return emissivity_scale(Tg_Tz)*rates.at(i).H_DC;
}

void setup_coefficients(const vector<double> &yarr, double theta_gamma,
                        vector<Coefficients> &rates)
{
    Fit fit(theta_gamma);
    for(double y : yarr) check_y(y);  // Leave existing rates intact if a grid point is invalid.
    rates.resize(yarr.size());
    for(size_t i=0; i<yarr.size(); ++i) rates[i]=fit.evaluate(yarr[i]);
}

//==================================================================================================
// Ordered pair integration (Secs. 7 and 9). Only complete pairs s <= v, u=v+s <= y_max enter.
//==================================================================================================
namespace {

// Four-point Gauss-Legendre rule on [0,1]. Split at knots in both hard photon frequencies.
constexpr double xg[] = {0.06943184420297371, 0.33000947820757187,
                         0.66999052179242813, 0.93056815579702629};
constexpr double wg[] = {0.17392742256872693, 0.32607257743127307,
                         0.32607257743127307, 0.17392742256872693};

//--------------------------------------------------------------------------------------------------
// exp(2s) P_tilde_s(v)/I4. The common scaling cancels in the normalised probability.
// At theta=0 this times exp(-2s) is already H_DC P_s for the exact Gould limit.
//--------------------------------------------------------------------------------------------------
double pair_weight(double s, double v, double theta)
{
    const double u=v+s, m=v+0.5*s;
    const double w=s/u, z=w*(1.0-w);
    const double g=(1.0+z*(-3.0+z*(1.5-z)))/(1.0-w);
    const double em=exp(-m), t=m/(-expm1(-m));
    const double den=1.0+2.1*theta*t*(1.0+em-t*em);  // 1 + 2.1 theta m (1+2n_m-G_m)
    return u*u*u*u*g*exp(s-v)/(I4*expm1(-u)*expm1(-v)*den*den);
}

double normalisation(double s, double theta)
{
    // Integrate on the full thermal support, independently of the supplied grid.
    // v-s=64 x^3 resolves the soft endpoint. The remaining exponential tail is negligible.
    double sum=0.0;
    constexpr int panels=64;
    for(int j=0; j<panels; ++j)
        for(int l=0; l<4; ++l)
        {
            const double x=(j+xg[l])/panels;
            sum+=wg[l]*x*x*pair_weight(s,s+64.0*x*x*x,theta);
        }
    return sum*(192.0/panels);
}

//--------------------------------------------------------------------------------------------------
// Combined interpolation weights for a single event. At most two cubic stencils and one
// production bin. Merge overlapping bins before taking the outer product.
//--------------------------------------------------------------------------------------------------
struct Event
{
    size_t index[9];
    double r[9];
    int count=0;

    void add(size_t i, double value)
    {
        for(int j=0; j<count; ++j)
            if(index[j]==i) { r[j]+=value; return; }
        index[count]=i;
        r[count++]=value;
    }
};

//--------------------------------------------------------------------------------------------------
// Piecewise Lagrange basis on each grid interval. Interpolate q*Delta n(q)/G(q) in physical
// frequency, and deposit with the same basis. This preserves constants and linear q.
//--------------------------------------------------------------------------------------------------
struct Interval
{
    size_t first;
    int order;
    double inverse[4];

    Interval(const vector<double> &y, size_t j, int degree) : first(j), order(degree)
    {
        if(order==3) first=min(j>0 ? j-1 : 0, y.size()-4);
        for(int m=0; m<=order; ++m)
        {
            double p=1.0;
            for(int n=0; n<=order; ++n)
                if(n!=m) p*=y[first+m]-y[first+n];
            inverse[m]=1.0/p;
        }
    }

    void deposit(Event &event, const vector<double> &y, double q, double factor) const
    {
        for(int m=0; m<=order; ++m)
        {
            double p=inverse[m];
            for(int n=0; n<=order; ++n)
                if(n!=m) p*=q-y[first+n];
            event.add(first+m,factor*y[first+m]*p);
        }
    }

    // Add factor*y_i*[L_i(v)-L_i(u)]/(u-v) without subtracting almost equal values.
    // For a linear interval these slopes are exactly +1/dy and -1/dy.
    void difference(Event &event, const vector<double> &y, double v, double u, double factor) const
    {
        for(int m=0; m<=order; ++m)
        {
            double p=inverse[m], slope=0.0;
            for(int n=0; n<=order; ++n)
                if(n!=m)
                {
                    slope=slope*(u-y[first+n])+p;
                    p*=v-y[first+n];
                }
            event.add(first+m,-factor*y[first+m]*slope);
        }
    }
};

void add_pair(MixingMatrix &out, size_t k, const Event &event, double W, double a)
{
    // Accumulate w_i M_ij in one triangle. E is computed directly, even for small a.
    out.E_soft[k]+=W*a;
    for(int p=0; p<event.count; ++p)
    {
        const size_t i=event.index[p];
        const double Wr=W*event.r[p];
        out.E[i]+=a*Wr;
        if(i!=k) out.M_soft[k][i]-=Wr;
        for(int q=p+1; q<event.count; ++q)
        {
            const size_t j=event.index[q];
            out.M[min(i,j)][max(i,j)]-=Wr*event.r[q];
        }
    }
}

void integrate_pairs(MixingMatrix &out, const vector<Interval> &basis, size_t k)
{
    const auto &y=out.y;
    const auto &rate=out.rates[k];
    const double s=y[k], a=rate.a_e;
    // In Gould mode only the conditional pair distribution is cold. The fitted H_DC
    // uses the actual radiation temperature. At zero use the exact Gould product.
    const double theta=out.mode==Mode::gould ? 0.0 : out.theta_gamma;
    const double factor=out.theta_gamma==0.0 ? exp(-2.0*s) : rate.H_DC/normalisation(s,theta);
    const double scale=out.w[k]*factor*s/(-expm1(-s)); // w_k H_DC (G_s/n_s) divided by the norm
    const double end=y.back()-s;
    size_t j=k, h=upper_bound(y.begin(),y.end(),2.0*s)-y.begin()-1;
    double left=s;
    while(left<end && j+1<y.size() && h+1<y.size())
    {
        // Merge the two sorted sequences of knots y_j and y_h-s in a single sweep.
        const double stop=min(y[j+1],y[h+1]-s);
        while(left<stop)
        {
            if(left-s>745.0) return;  // exp(s-v) underflows beyond this point
            // Subdivide unusually wide cells to resolve the exponential and the low-v end.
            const double right=min(stop,left+min(1.0,0.5*left));
            const double width=right-left;
            if(width<=0.0) throw range_error("DC quadrature interval is below machine resolution");
            for(int l=0; l<4; ++l)
            {
                const double v=left+xg[l]*width, u=v+s;
                Event event;
                event.add(k,1.0);
                if(basis[j].first==basis[h].first)
                    basis[j].difference(event,y,v,u,1.0-a);
                else if(h==j+1)
                {
                    // Split the difference at the shared knot to avoid 1/s cancellation.
                    const double t=min(1.0,max(0.0,(y[h]-v)/s));
                    basis[j].difference(event,y,v,y[h],(1.0-a)*t);
                    basis[h].difference(event,y,y[h],u,(1.0-a)*(1.0-t));
                }
                else
                {
                    basis[j].deposit(event,y,v,(1.0-a)/s);
                    basis[h].deposit(event,y,u,-(1.0-a)/s);
                }
                const double W=scale*width*wg[l]*pair_weight(s,v,theta);
                add_pair(out,k,event,W,a);
            }
            left=right;
        }
        if(y[j+1]<=stop) ++j;
        if(y[h+1]-s<=stop) ++h;
    }
}

// Compensated sums are useful for the diagonal and the almost cancelling hard photon terms.
struct Sum
{
    double value=0.0, error=0.0;
    void add(double x)
    {
        const double a=x-error, next=value+a;
        error=(next-value)-a;
        value=next;
    }
};

//==================================================================================================
// Emission and absorption with a prescribed electron temperature
//==================================================================================================
bool pair_redistribution(Mode mode)
{
    switch(mode)
    {
        case Mode::emissivity_only:
        case Mode::emissivity_Y: return false;
        case Mode::gould:
        case Mode::full:         return true;
    }
    throw invalid_argument("Unknown DC mixing matrix mode");
}

void setup_rates(MixingMatrix &out)
{
    setup_coefficients(out.y,out.theta_gamma,out.rates);
    if(out.mode!=Mode::full)
        for(auto &rate : out.rates) rate.a_e=rate.ae_over_theta=0.0;
}

//--------------------------------------------------------------------------------------------------
// Y = G [y coth(y/2) - 4]. Replace 4 by its discrete number-weighted mean and normalise
// the resulting y^3 Y shape to unit energy with the solver's dx weights.
//--------------------------------------------------------------------------------------------------
vector<double> normalised_Y(const vector<double> &y, const vector<double> &w)
{
    const size_t n=y.size();
    vector<double> y2G(n), shape(n);
    Sum number, moment;
    for(size_t i=0; i<n; ++i)
    {
        const double q=y[i], t=q/(-expm1(-q));
        y2G[i]=q*exp(-q)*t*t;

        // Subtract 2 before centring to retain precision in the Rayleigh-Jeans limit.
        const double q2=q*q;
        shape[i]=q<0.01 ? q2*(1.0/6.0-q2/360.0+q2*q2/15120.0) : q/tanh(0.5*q)-2.0;
        number.add(w[i]*y2G[i]);
        moment.add(w[i]*y2G[i]*shape[i]);
    }
    if(!(number.value>0.0 && isfinite(number.value)))
        throw domain_error("DC frequency grid does not resolve the Y distortion");

    const double mean=moment.value/number.value;
    Sum energy;
    for(size_t i=0; i<n; ++i)
    {
        shape[i]=y[i]*y2G[i]*(shape[i]-mean);
        energy.add(w[i]*shape[i]);
    }
    if(!(energy.value>0.0 && isfinite(energy.value)))
        throw domain_error("DC frequency grid does not resolve the Y energy moment");
    for(double &value : shape) value/=energy.value;
    return shape;
}

//--------------------------------------------------------------------------------------------------
// E_soft is the local emission coefficient. In the Y approximation the hard photons supply
// the energy of this source through one outer product. The resulting matrix need not be symmetric.
//--------------------------------------------------------------------------------------------------
void setup_emissivity_matrix(MixingMatrix &out)
{
    const size_t n=out.y.size();
    Sum energy;
    for(size_t i=0; i<n; ++i)
    {
        out.B[i]=out.E[i]=out.E_soft[i];
        out.M[i][i]=out.M_soft[i][i]=-out.E_soft[i];
        energy.add(out.w[i]*out.E_soft[i]);
    }
    if(out.mode==Mode::emissivity_only) return;

    if(out.Y_energy.empty()) out.Y_energy=normalised_Y(out.y,out.w);
    for(size_t i=0; i<n; ++i)
    {
        const double Y=out.Y_energy[i];
        out.E[i]-=Y*energy.value;
        for(size_t j=0; j<n; ++j) out.M[i][j]=Y*out.w[j]*out.E_soft[j];
        out.M[i][i]-=out.E_soft[i];
        out.B[i]=-out.M[i][i];
    }
}

//==================================================================================================
// Pair redistribution on a nonuniform grid
//==================================================================================================
void finish_rows(MixingMatrix &out)
{
    const size_t n=out.y.size();
    for(size_t i=0; i<n; ++i)
    {
        Sum total, soft;
        total.add(out.E[i]);
        soft.add(out.E_soft[i]);
        for(size_t j=0; j<n; ++j)
            if(i!=j)
            {
                total.add(out.M[i][j]);
                soft.add(out.M_soft[i][j]);
            }
        out.B[i]=total.value;
        out.M[i][i]=-out.B[i];
        out.M_soft[i][i]=-soft.value;
    }
}

void check_grid(const vector<double> &y, int order)
{
    if(order!=1 && order!=3) throw invalid_argument("DC interpolation order must be 1 or 3");
    if(y.size()<=size_t(order)) throw invalid_argument("Too few frequencies for DC interpolation");
    for(size_t i=0; i<y.size(); ++i)
        if(!(isfinite(y[i]) && y[i]>0.0 && (!i || y[i]>y[i-1])))
            throw invalid_argument("DC frequencies must be finite, positive and strictly increasing");
}

//--------------------------------------------------------------------------------------------------
// Integrate dy = y d ln y with half weights at the endpoints.
//--------------------------------------------------------------------------------------------------
vector<double> log_weights(const vector<double> &y, int order)
{
    check_grid(y,order);
    vector<double> w(y.size(),0.0);
    for(size_t j=1; j<y.size(); ++j)
    {
        const double dl=0.5*log1p((y[j]-y[j-1])/y[j-1]);
        w[j-1]+=y[j-1]*dl;
        w[j]+=y[j]*dl;
    }
    return w;
}

} // anonymous namespace

//==================================================================================================
// Grid setup. The Lagrange stencils are independent of temperature.
//==================================================================================================
struct FrequencyGrid
{
    vector<double> x, y, w;
    int order;
    double Tg_Tz, scale;
    Mode mode;
    vector<Interval> basis;

    FrequencyGrid(const vector<double> &xarr, const vector<double> &Int_wi, int degree,
                  double ratio, Mode selection)
        : x(xarr), y(xarr), w(Int_wi), order(degree), Tg_Tz(ratio),
          scale(emissivity_scale(ratio)), mode(selection)
    {
        for(double &yi : y) yi/=Tg_Tz;
        check_grid(y,order);
        if(w.size()!=y.size()) throw invalid_argument("One integration weight required per frequency");
        for(double wi : w)
            if(!(isfinite(wi) && wi>0.0)) throw invalid_argument("DC requires positive finite integration weights");

        if(!pair_redistribution(mode)) return;
        basis.reserve(y.size()-1);
        for(size_t j=0; j+1<y.size(); ++j) basis.emplace_back(y,j,order);
    }

    void update_emissivity(MixingMatrix &out, double theta_gamma) const;
    MixingMatrix compute(double theta_gamma) const;
};

// Local emission does not require both hard photon frequencies to lie on the grid.
// Reuse the allocated matrices and the Y shape when only the temperature changes.
void FrequencyGrid :: update_emissivity(MixingMatrix &out, double theta_gamma) const
{
    check_temperature(theta_gamma);
    out.theta_gamma=theta_gamma;
    setup_rates(out);
    for(size_t i=0; i<y.size(); ++i)
        out.E_soft[i]=scale*out.rates[i].H_DC*y[i]/(-expm1(-y[i]));
    setup_emissivity_matrix(out);
}

//--------------------------------------------------------------------------------------------------
// Assemble w_i M_ij in the upper triangle. The cutoff applies to the soft photon only.
//--------------------------------------------------------------------------------------------------
MixingMatrix FrequencyGrid :: compute(double theta_gamma) const
{
    const size_t n=y.size();
    MixingMatrix out;
    check_temperature(theta_gamma);
    out.mode=mode;
    out.Tg_Tz=Tg_Tz;
    out.x=x;
    out.order=order;
    out.y=y;
    out.w=w;
    out.M.assign(n,vector<double>(n,0.0));
    out.M_soft.assign(n,vector<double>(n,0.0));
    out.B.resize(n);
    out.E.assign(n,0.0);
    out.E_soft.assign(n,0.0);

    if(!pair_redistribution(mode))
    {
        update_emissivity(out,theta_gamma);
        return out;
    }

    out.theta_gamma=theta_gamma;
    setup_rates(out);
    for(size_t k=0; k<n && y[k]<=y_cutoff && 2.0*y[k]<y.back(); ++k)
        integrate_pairs(out,basis,k);

    // The common 1/Tg_Tz in the dy weights cancels between the event and its output row.
    // Retain dx weights for the energy integral and convert both photon channels to x units.
    for(size_t i=0; i<n; ++i)
    {
        out.E[i]=scale*(out.E[i]/w[i]);
        out.E_soft[i]=scale*(out.E_soft[i]/w[i]);
        for(size_t j=0; j<n; ++j) out.M_soft[i][j]=scale*(out.M_soft[i][j]/w[i]);
        for(size_t j=i+1; j<n; ++j)
        {
            out.M[j][i]=scale*(out.M[i][j]/w[j]);
            out.M[i][j]=scale*(out.M[i][j]/w[i]);
        }
    }
    finish_rows(out);
    return out;
}

//==================================================================================================
// Single-temperature setup and interpolation
//==================================================================================================
void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           const vector<double> &Int_wi, MixingMatrix &result, int order, Mode mode)
{
    result=FrequencyGrid(yarr,Int_wi,order,1.0,mode).compute(theta_gamma);
}

void compute_mixing_matrix(const vector<double> &yarr, double theta_gamma,
                           MixingMatrix &result, int order, Mode mode)
{
    compute_mixing_matrix(yarr,theta_gamma,log_weights(yarr,order),result,order,mode);
}

MixingMatrix interpolate(const MixingMatrix &lower, const MixingMatrix &upper, double theta_gamma)
{
    if(lower.mode!=upper.mode) throw invalid_argument("Cannot interpolate different DC modes");
    if(lower.y.empty() || lower.Tg_Tz!=upper.Tg_Tz || lower.x!=upper.x || lower.y!=upper.y ||
       lower.w!=upper.w || lower.order!=upper.order)
        throw invalid_argument("DC interpolation requires the same grids, ratio, weights and order");
    if(!(lower.theta_gamma<upper.theta_gamma && lower.theta_gamma<=theta_gamma &&
         theta_gamma<=upper.theta_gamma))
        throw domain_error("DC interpolation requires two bracketing temperatures");
    if(theta_gamma==lower.theta_gamma) return lower;
    if(theta_gamma==upper.theta_gamma) return upper;
    const double t=(theta_gamma-lower.theta_gamma)/(upper.theta_gamma-lower.theta_gamma);
    const auto blend=[t](double x,double y) { return (1.0-t)*x+t*y; };
    MixingMatrix out=lower;
    out.theta_gamma=theta_gamma;

    // The three local fits are inexpensive. Evaluate them at the requested temperature.
    setup_rates(out);
    if(!pair_redistribution(out.mode))
    {
        for(size_t i=0; i<out.y.size(); ++i)
            out.E_soft[i]=blend(lower.E_soft[i],upper.E_soft[i]);
        setup_emissivity_matrix(out);
        return out;
    }

    // Interpolate the independent triangle and reconstruct the diagonal after the E update.
    for(size_t i=0; i<out.y.size(); ++i)
    {
        out.E[i]=blend(lower.E[i],upper.E[i]);
        out.E_soft[i]=blend(lower.E_soft[i],upper.E_soft[i]);
        for(size_t j=0; j<out.y.size(); ++j)
        {
            out.M_soft[i][j]=blend(lower.M_soft[i][j],upper.M_soft[i][j]);
            if(j>i)
            {
                out.M[i][j]=blend(lower.M[i][j],upper.M[i][j]);
                out.M[j][i]=out.M[i][j]*out.w[i]/out.w[j];
            }
        }
    }
    finish_rows(out);
    return out;
}

//==================================================================================================
// Double Compton mixing matrix at a variable radiation temperature
//==================================================================================================
Mdc_representation :: Mdc_representation(Mode mode)
{
    set_mode(mode);
}

void Mdc_representation :: set_mode(Mode selection)
{
    if(selection==current.mode) return;
    if(!grid)
    {
        pair_redistribution(selection);  // Check the mode even before a grid is supplied.
        current.mode=selection;
        return;
    }
    rebuild(current.theta_gamma,current.Tg_Tz,selection);
}

Mdc_representation :: Mdc_representation(const vector<double> &yarr, double theta_gamma, int order)
{
    init(yarr,theta_gamma,order);
}

Mdc_representation :: Mdc_representation(const vector<double> &yarr, const vector<double> &Int_wi,
                                         double theta_gamma, int order)
{
    init(yarr,Int_wi,theta_gamma,order);
}

void Mdc_representation :: init(const vector<double> &yarr, double theta_gamma, int order)
{
    init(yarr,log_weights(yarr,order),theta_gamma,order);
}

void Mdc_representation :: init(const vector<double> &yarr, const vector<double> &Int_wi,
                                double theta_gamma, int order)
{
    init_Tz(yarr,Int_wi,theta_gamma,1.0,order);
}

//--------------------------------------------------------------------------------------------------
// Keep the solver grid fixed in x. Only a change of T_gamma/T_z moves the thermal grid.
//--------------------------------------------------------------------------------------------------
void Mdc_representation :: init_Tz(const vector<double> &xarr, double theta_z, double Tg_Tz, int order)
{
    init_Tz(xarr,log_weights(xarr,order),theta_z,Tg_Tz,order);
}

void Mdc_representation :: init_Tz(const vector<double> &xarr, const vector<double> &Int_wi,
                                  double theta_z, double Tg_Tz, int order)
{
    Mdc_representation next;
    next.grid=make_shared<FrequencyGrid>(xarr,Int_wi,order,Tg_Tz,current.mode);
    next.current=next.grid->compute(theta_z*Tg_Tz);
    swap(*this,next);
}

void Mdc_representation :: update_Tz(double theta_z, double Tg_Tz)
{
    const double theta_gamma=theta_z*Tg_Tz;
    if(Tg_Tz==data().Tg_Tz)
    {
        update_temperature(theta_gamma);
        return;
    }

    rebuild(theta_gamma,Tg_Tz,current.mode);
}

// Preserve the requested knots. Cached matrices belong to a single mode and thermal grid.
void Mdc_representation :: rebuild(double theta_gamma, double Tg_Tz, Mode selection)
{
    Mdc_representation next;
    next.grid=make_shared<FrequencyGrid>(grid->x,grid->w,grid->order,Tg_Tz,selection);
    next.theta_grid=theta_grid;
    next.current=next.at_temperature(theta_gamma);
    swap(*this,next);
}

const MixingMatrix &Mdc_representation :: data() const
{
    if(!grid) throw logic_error("Initialise the DC mixing matrix first");
    return current;
}

//--------------------------------------------------------------------------------------------------
// Store two adjacent temperatures. When moving one interval up or down, reuse the shared endpoint.
//--------------------------------------------------------------------------------------------------
MixingMatrix Mdc_representation :: at_temperature(double theta_gamma)
{
    check_temperature(theta_gamma);
    if(!pair_redistribution(grid->mode) || theta_grid.empty() ||
       theta_gamma<theta_grid.front() || theta_gamma>theta_grid.back())
        return grid->compute(theta_gamma);

    const auto right=lower_bound(theta_grid.begin(),theta_grid.end(),theta_gamma);
    if(*right==theta_gamma)
    {
        if(!lower.y.empty() && lower.theta_gamma==theta_gamma) return lower;
        if(!upper.y.empty() && upper.theta_gamma==theta_gamma) return upper;
        return grid->compute(theta_gamma);
    }

    const double lo=*(right-1), hi=*right;
    if(lower.theta_gamma==hi || upper.theta_gamma==lo) swap(lower,upper);
    if(lower.y.empty() || lower.theta_gamma!=lo)
        lower=(!current.y.empty() && current.theta_gamma==lo) ? current : grid->compute(lo);
    if(upper.y.empty() || upper.theta_gamma!=hi)
        upper=(!current.y.empty() && current.theta_gamma==hi) ? current : grid->compute(hi);
    return interpolate(lower,upper,theta_gamma);
}

void Mdc_representation :: set_temperature_grid(const vector<double> &temperatures)
{
    const double theta_gamma=data().theta_gamma;
    if(temperatures==theta_grid) return;
    if(temperatures.size()==1) throw invalid_argument("Specify at least two DC temperatures");
    for(size_t i=0; i<temperatures.size(); ++i)
    {
        check_temperature(temperatures[i]);
        if(i && temperatures[i]<=temperatures[i-1])
            throw invalid_argument("DC temperatures must be strictly increasing");
    }

    // Local emissivity is inexpensive. Retain the knots for a later switch to a pair mode.
    if(!pair_redistribution(current.mode))
    {
        theta_grid=temperatures;
        return;
    }

    // A direct result at a knot or outside the new grid can be retained as it stands.
    if(!temperatures.empty() && theta_grid.empty() &&
       (theta_gamma<=temperatures.front() || theta_gamma>=temperatures.back()
        || binary_search(temperatures.begin(),temperatures.end(),theta_gamma)))
    {
        theta_grid=temperatures;
        return;
    }

    // Re-evaluate the current matrix whenever the interpolation scheme changes.
    Mdc_representation next;
    next.grid=grid;
    next.theta_grid=temperatures;
    next.current=next.at_temperature(theta_gamma);
    swap(*this,next);
}

void Mdc_representation :: update_temperature(double theta_gamma)
{
    if(theta_gamma==data().theta_gamma) return;
    if(pair_redistribution(current.mode)) current=at_temperature(theta_gamma);
    else grid->update_emissivity(current,theta_gamma);
}

const Matrix &Mdc_representation :: Get_Mdc(double theta_gamma)
{
    update_temperature(theta_gamma);
    return current.M;
}

void Mdc_representation :: Get_Mdc(double theta_gamma, Matrix &Mdc)
{
    Mdc=Get_Mdc(theta_gamma);
}

Response Mdc_representation :: apply(const vector<double> &Delta_n_over_G, double Theta_e) const
{
    return data().apply(Delta_n_over_G,Theta_e);
}

Matrix Mdc_representation :: coupled_matrix(double kappa_DC_z, double T_z, double U_z_over_CV) const
{
    return data().coupled_matrix(kappa_DC_z,T_z,U_z_over_CV);
}

//==================================================================================================
// Application to a spectrum and conversion to physical variables
//==================================================================================================
namespace {

double G(double y)
{
    const double den=-expm1(-y);
    const double value=y*exp(-y)/(den*den);
    if(!(value>0.0 && isfinite(value)))
        throw overflow_error("G is outside floating point range. Use the scaled DC operator");
    return value;
}

} // anonymous namespace

vector<double> MixingMatrix :: Delta_n_over_G_from_Tz(const vector<double> &Delta_n_z) const
{
    if(y.empty() || Delta_n_z.size()!=y.size())
        throw invalid_argument("DC matrix and spectrum sizes disagree");

    vector<double> Delta_n_over_G(y.size());
    for(size_t i=0; i<y.size(); ++i)
    {
        // n_Pl(y) - n_Pl(x). Use expm1 for a small temperature shift and keep exponents negative.
        const double shift=y[i]*(Tg_Tz-1.0);
        const double diff=shift>=0.0 ? -exp(-y[i])*expm1(-shift) : exp(-x[i])*expm1(shift);
        const double blackbody_shift=diff/(expm1(-x[i])*expm1(-y[i]));
        Delta_n_over_G[i]=(Delta_n_z[i]-blackbody_shift)/G(y[i]);
    }
    return Delta_n_over_G;
}

Response MixingMatrix :: apply(const vector<double> &Delta_n_over_G, double Theta_e) const
{
    const size_t n=y.size();
    if(!n || Delta_n_over_G.size()!=n) throw invalid_argument("DC matrix and spectrum sizes disagree");
    Response result;
    result.photons.resize(n);
    result.soft.resize(n);
    result.hard.resize(n);
    // Apply the two simple sources in linear time. They have a prescribed temperature
    // difference but no feedback into the electron equation.
    if(!pair_redistribution(mode))
    {
        Sum energy;
        for(size_t i=0; i<n; ++i)
        {
            result.soft[i]=E_soft[i]*(Theta_e-Delta_n_over_G[i]);
            energy.add(w[i]*result.soft[i]);
        }
        for(size_t i=0; i<n; ++i)
        {
            if(mode==Mode::emissivity_Y) result.hard[i]=-Y_energy[i]*energy.value;
            result.photons[i]=result.soft[i]+result.hard[i];
        }
        result.matter=0.0;
        return result;
    }

    Sum heat;
    for(size_t i=0; i<n; ++i)
    {
        Sum full, production;
        for(size_t j=0; j<n; ++j)
        {
            const double diff=Delta_n_over_G[j]-Delta_n_over_G[i];
            full.add(M[i][j]*diff);
            production.add(M_soft[i][j]*diff);
        }
        full.add(E[i]*(Theta_e-Delta_n_over_G[i]));
        production.add(E_soft[i]*(Theta_e-Delta_n_over_G[i]));
        heat.add(w[i]*E[i]*(Delta_n_over_G[i]-Theta_e));
        result.photons[i]=full.value;
        result.soft[i]=production.value;
        result.hard[i]=full.value-production.value;
    }
    result.matter=heat.value;
    return result;
}

Matrix MixingMatrix :: coupled_matrix(double kappa_DC_z, double T_z, double U_z_over_CV) const
{
    const double T_gamma=T_z*Tg_Tz;   // Theta_e = Delta T_e/T_gamma
    const size_t n=y.size();
    if(!n || !isfinite(kappa_DC_z) || kappa_DC_z<0.0 || !isfinite(T_gamma) || T_gamma<=0.0 ||
       !isfinite(U_z_over_CV) || U_z_over_CV<=0.0)
        throw invalid_argument("Invalid DC matrix, prefactor, temperature or heat capacity");
    Matrix block(n+1,vector<double>(n+1));
    vector<double> Gy(n);
    for(size_t j=0; j<n; ++j) Gy[j]=G(y[j]);
    for(size_t i=0; i<n; ++i)
    {
        const double prefactor=kappa_DC_z/(x[i]*x[i]*x[i]);
        for(size_t j=0; j<n; ++j) block[i][j]=prefactor*M[i][j]/Gy[j];
        block[i][n]=prefactor*E[i]/T_gamma;
    }

    // Only the full model exchanges energy with the electrons. A prescribed Theta_e
    // in the photon source does not imply a matching term in the electron equation.
    if(mode==Mode::full)
    {
        Sum heat;
        for(size_t i=0; i<n; ++i)
        {
            block[n][i]=kappa_DC_z*U_z_over_CV*w[i]*E[i]/Gy[i];
            heat.add(w[i]*E[i]);
        }
        block[n][n]=-kappa_DC_z*U_z_over_CV*heat.value/T_gamma;
    }
    return block;
}

} // namespace DC_mixing_matrix
