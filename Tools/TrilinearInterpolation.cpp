// Trilinear interpolation routine
// Andrea Ravenni

#include "TrilinearInterpolation.h"
#include "GenericFunctions.h"

bool trilinear_interpolation::interpolate(double x, double y, double z, double& result)
{
    if(set_internal_variables(x,y,z))
    {
        printerror("in trilinear_interpolation::set_internal_variables");
        return true;
    }
    
    interp_quad();
    interp_bi();
    result = interp(c0, c1);
    
    return false;    
}

//----------------------------------------------------------------------------------------
void trilinear_interpolation::interpolate_normalized_variables(double x,double y,double z,
                                                               double& result)
{
    xd= x;
    yd= y;
    zd= z;
    
    interp_quad();
    interp_bi();
    result = interp(c0, c1);
    
    return;
}

//----------------------------------------------------------------------------------------
bool trilinear_interpolation::set_internal_variables(double x, double y, double z)
{
    xd= (x-x0)/(x1-x0);
    yd= (y-y0)/(y1-y0);
    zd= (z-z0)/(z1-z0);
    
    if(xd!=xd)
    {
        printerror("xd is nan");
        return true;
    }
    if(yd!=yd)
    {
        printerror("yd is nan");
        return true;
    }
    if(zd!=zd)
    {
        printerror("zd is nan");
        return true;
    }
    
    return false;
}

//----------------------------------------------------------------------------------------
void trilinear_interpolation::interp_quad()
{
    c00= interp(c000, c100);
    c01= interp(c001, c101);
    c10= interp(c010, c110);
    c11= interp(c011, c111);
    
    xd= yd;// interp always uses xd, hence I prepare the ground for the next one
    
    return;
}

//----------------------------------------------------------------------------------------
void trilinear_interpolation::interp_bi()
{
    c0= interp(c00, c10);
    c1= interp(c01, c11);
    
    xd= zd;// interp always uses xd, hence I prepare the ground for the next one
    
    return;
}

//----------------------------------------------------------------------------------------
double trilinear_interpolation::interp(double a0, double a1)
{
    return a0*(1.-xd) + a1*xd;
}


















