// Adaptive sampling for 1d plots
// Andrea Ravenni

#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <cmath>

#include "adaptivesampling.h"

#define ADPT_SAMP_TOLERANCE 1.e-2

bool compare_angles(const sample &a, const sample &b)
{
    return a.angle < b.angle;
}
//---------------------------------------------------------------------------------------

bool compare_xs(const point &a, const point &b)
{
    return a.x < b.x;
}
//---------------------------------------------------------------------------------------

std::vector <double> adaptive_sampling(const std::vector <double> xs, 
                                       const std::vector <double> ys,
                                       bool is_log_x,
                                       bool is_log_y,
                                       bool &fail)
{
    std::vector <double> new_xs;
    
//I check if the input is valid
    if(xs.size() != ys.size())
    {
        std::cout << "input vector sizes differ\n";
        fail = true;
        return new_xs;
    }
    
//I sort the input by increasing x
    std::vector <point> old_points;
    
    for(int i=0; i< xs.size(); i++)
    {
        point t;
        
        t.x = is_log_x ? log(fabs(xs[i])) : xs[i];
        t.y = is_log_y ? log(fabs(ys[i])) : ys[i];
        
        old_points.push_back(t);    
    }
    
//    std::cout << "  " << xs.size() << " " << old_points.size() << std::endl;
    
    std::sort(old_points.begin(), old_points.end(), compare_xs);

//I fill the vector with all points and angles
    std::vector <sample> samples;
    for(int i=1; i< old_points.size()-1; i++)
    {
        sample t;
        
        t.here = old_points[i];
        
        t.left = old_points[i-1];
        t.right = old_points[i+1];
        
        double lx = t.left.x - t.here.x;
        double rx = t.right.x - t.here.x;
        
        double ly = t.left.y - t.here.y;
        if(fabs(ly/t.here.y) <= ADPT_SAMP_TOLERANCE) ly = 0.;
        double ry = t.right.y - t.here.y;
        if(fabs(ry/t.here.y) <= ADPT_SAMP_TOLERANCE) ry = 0.;
        
        double cosine = (rx*lx + ry*ly)
                          /sqrt(lx*lx + ly*ly)
                          /sqrt(rx*rx + ry*ry);
        
        t.angle = (cosine <= -1.) ?
                  M_PI :
                  acos(cosine);
                      
        if(t.angle != t.angle)
        {
            std::cout << "angle #" << i << " not well defined\n"
                      << t.left.y << "\t" << t.here.y << "\t" << t.right.y << "\n" 
                      << t.left.x << "\t" << t.here.x << "\t" << t.right.x << "\n"
                      << lx << " " << ly << " " << rx << " " << ry << "\n"
                      << cosine << " " << t.angle << "\n---\n";
            
            fail = true;
            return new_xs;
        }

        samples.push_back(t);
    }
    
//I sort the vector from the smaller angle to the bigger one
    std::sort(samples.begin(), samples.end(), compare_angles);

    int count = samples.size()/3;
    
//    std::cout << "  " << count << std::endl;
    
    for(int i=0; i< count; i++)
    {
        double left_mid_point =  (samples[i].left.x  + 2.*samples[i].here.x)/3.;
        double right_mid_point = (samples[i].right.x + 2.*samples[i].here.x)/3.; 
        
        new_xs.push_back(is_log_x ? exp(left_mid_point) : left_mid_point);
        new_xs.push_back(is_log_x ? exp(right_mid_point) : right_mid_point);
        
        if(samples[i].angle < 1) //If the angle is particularly sharp I add points
        {
            double left_mid_point =  (2.*samples[i].left.x  + 3.*samples[i].here.x)/5.;
            double right_mid_point = (2.*samples[i].right.x + 3.*samples[i].here.x)/5.; 
            
            new_xs.push_back(is_log_x ? exp(left_mid_point) : left_mid_point);
            new_xs.push_back(is_log_x ? exp(right_mid_point) : right_mid_point);
        }
    }
    
    fail = false;
    return new_xs;

}
//---------------------------------------------------------------------------------------

























