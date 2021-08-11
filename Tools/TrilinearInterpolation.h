// Trilinear interpolation routine
// Andrea Ravenni

#ifndef TRILININTERP
#define TRILININTERP
//very closely follows the Wikipedia page 
//https://en.wikipedia.org/wiki/Trilinear_interpolation

class trilinear_interpolation
{
  public:  
    double x0, x1, y0, y1, z0, z1;
    double c000, c001, c010, c011, c100, c101, c110, c111;
    
    bool interpolate(double x, double y, double z, double &result);
    void interpolate_normalized_variables(double x, double y, double z, double &result);
    
  private:
    double xd, yd, zd;
    double c00, c01, c10, c11;
    double c0, c1;
    
    bool set_internal_variables(double x, double y, double z);
    void interp_quad();
    void interp_bi();
    double interp(double a0, double a1);
};

#endif
