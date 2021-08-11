// Adaptive sampling for 1d plots
// Andrea Ravenni
// I thank Carlo A. Gottardo for useful discussion and feedback

#ifndef ADAPTIVESAMPLING
#define ADAPTIVESAMPLING

struct point
{
    double x;
    double y;
};

bool compare_xs(const point &a, const point &b);

struct sample
{
    point here;
    
    point left;
    point right;
    
    double angle;
};

bool compareangles(const sample &a, const sample &b);

std::vector <double> adaptive_sampling(const std::vector <double> xs, 
                                       const std::vector <double> ys,
                                       bool is_log_x,
                                       bool is_log_y,
                                       bool &fail);

#endif
