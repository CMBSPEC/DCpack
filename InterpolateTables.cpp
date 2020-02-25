#include <iostream>
#include <cmath>
#include <fstream>
#include <vector>

#include "GenericFunctions.h"
#include "Tools/TrilinearInterpolation.h"
#include "Tools/TricubicInterpolation.h"
#include "InterpolateTables.h"
#include <iomanip>

const int NUM_OM = 100;
const int NUM_W2 = 100;
const int NUM_P_BL = 66;
const int NUM_P_BTW = 4;
const int NUM_P_AB = 30;

const double P_MIN = 1.e-4;
const double P_MAX = 1.;
const double O_MIN = 1.e-4;
const double O_MAX = 10.;
const double W_MIN = 1.e-4;


interp_tables::interp_tables() : tabA("A"), tabBlow("Blow"), tabBhi("Bhi"), tabC("C"),
                                 tabD("D")
{
//     std::cout << "test tab " << tabA.is_ready << std::endl;
}

//----------------------------------------------------------------------------------------
bool interp_tables::get_wH(double p, double om0, double w2, double &wH)
{
    table_data *this_tab;
    
    if(p > P_MAX)
    {
        printerror("p too high for these tables");
        return true;
    } 
    
// depending on the w2, om0, and p, decide which table is needed ----------------------
// and sets the appropriate limits
    if(p > 0.189340)
    {
        this_tab = &tabD;
        
        p_min = 0.189340*1.0001;
        p_max = P_MAX;
        
        if(p < p_min) p = p_min;
        
        om_min = O_MIN;
        om_max = O_MAX;
        
        if(om0 < om_min) om0 = om_min;
        if(om0 > om_max)
        {
            printerror("om0 too high for these tables");
            return true;
        }            
            
        double eps= sqrt(p*p +1.);
        double w_crit = 0.5*(1. + p - eps)/om0;
        w2_max = w_crit < 1. ? 
                        1. + eps / om0 - 1./om0 : // wmax energy
                        (eps+p)/(eps-p + 2.*om0); // w_max_constellations
                        
        w2_min = W_MIN;
        w2_max /= 2.;
    }
    else if(p > 0.174155)
    {
        this_tab = &tabC;
        
        p_min = 0.174155*1.0001;
        p_max = 0.189340*0.9999;
        
        if(p < p_min) p = p_min;
        if(p > p_max) p = p_max;
        
        om_min = O_MIN;
        om_max = O_MAX;
        
        if(om0 < om_min) om0 = om_min;
        if(om0 > om_max)
        {
            printerror("om0 too high for these tables");
            return true;
        }
        
        double eps= sqrt(p*p +1.);
        double w_crit = 0.5*(1. + p - eps)/om0;
        w2_max = w_crit < 1. ? 
                        1. + eps / om0 - 1./om0 : // wmax energy
                        (eps+p)/(eps-p + 2.*om0); // w_max_constellations
                        
        w2_min = W_MIN;
        w2_max /= 2.;
    }
    else
    {
        p_min = P_MIN;
        p_max = 0.174155*0.9999; 
        
        if(p > p_max) p = p_max;
        if(p < p_min) p = p_min;
        
    // In this case I have to load A or Bi depending on om0 ------------------------
        double eps= sqrt(p*p +1.);
        
        double delta= 4. + eps*(4.-7.*eps-2.*p) + p*(-4.+9.*p);
        double om_crit= (2.-eps-3.*p + sqrt(delta))/4.;
        
        if(om0 < om_crit)
        {
            om_min = O_MIN;
            
            if(om0 < om_min) om0 = om_min;
            if(om0 > om_crit * 0.9999) om0 = om_crit * 0.9999;
            
            double w_crit = 0.5*(1. + p - eps)/om0;
            w2_max = w_crit < 1. ? 
                            1. + eps / om0 - 1./om0 : // wmax energy
                            (eps+p)/(eps-p + 2.*om0); // w_max_constellations
            w2_max /= 2.;
            
            this_tab = &tabA;
            
            om_max = om_crit * 0.9999;
            
            w2_min = W_MIN;
        }
    // In this case I have to load B1 or B2 depending on w2 ------------------------
        else
        {
            if(om0 < om_crit * 1.0001) om0 = om_crit * 1.0001;
            
            double w_min_constellations = (eps-p)/(eps+p + 2.*om0);
            
            if(w2 < w_min_constellations)
            {
                this_tab = &tabBlow;

                om_min = om_crit * 1.0001;
                om_max = O_MAX;
                
                w2_min = W_MIN;
                w2_max = w_min_constellations;
                
//                 printf("Blow\n");
            }
            else
            {
                this_tab = &tabBhi;
                
                om_min = om_crit * 1.0001;
                om_max = O_MAX;
                
                if(om0 > om_max)
                {
                    printerror("om0 too high for these tables");
                    return true;
                }
                
                w2_min = w_min_constellations;
                
                double w_crit = 0.5*(1. + p - eps)/om0;
                w2_max = w_crit < 1. ? 
                                1. + eps / om0 - 1./om0 : // wmax energy
                                (eps+p)/(eps-p + 2.*om0); // w_max_constellations
                w2_max /= 2.;
                
//                 printf("Blow\n");
            }
            
        }//table A or Bi
    }//table C, D, or A, Bi

// check if the table has been loaded already. If not, do it --------------------------
//     std::cout << "  load table\n";
    
    if(!this_tab->is_ready) 
    {
        if(this_tab->load_data())
        {
            printerror("in table_data::load_data");
            return true;
        }
        std::cout << "  table loaded" << std::endl;
    }
        
// Interpolate ------------------------------------------------------------------------
//     wH= this_tab->tricubic_interpolation(
//                     (this_tab->get_num_p() -1.) * log(p/p_min) / log(p_max/p_min),
//                     (this_tab->get_num_om()-1.) * log(om0/om_min) / log(om_max/om_min),
//                     (this_tab->get_num_w2()-1.) * log(w2/w2_min) / log(w2_max/w2_min)
//                                         );
        
        

// Determine indeces for interpolation ------------------------------------------------  
    double i_p_f, i_om_f, i_w2_f;

    double i_p =  modf((this_tab->get_num_p() -1.) * log(p/p_min) / log(p_max/p_min),
                       &i_p_f);
    double i_om = modf((this_tab->get_num_om()-1.) * log(om0/om_min) / log(om_max/om_min),
                       &i_om_f);
// w2 is sampled in loglin so it requires a bit more work
    double loglintransition = (w2_max+w2_min)/2.;
    double i_w2;
    
    int num_log = int(this_tab->get_num_w2()*.66);
    
    if(w2 < loglintransition) //log sampling
    {
        i_w2 = modf((num_log-1.) * log(w2/w2_min) / log(loglintransition/w2_min),
                       &i_w2_f);
        
    }
    else //linear sampling
    {
        int num_int = this_tab->get_num_w2() - num_log;
        
        i_w2 = modf((w2-loglintransition)/(w2_max-loglintransition) * num_int + num_log-1,
                    &i_w2_f);
    }
    
//     std::cout << "  define trilinear_interpolation\n";
    
//     std::cout << "    " << this_tab->get_num_om() << std::endl;
//     std::cout << "    " << om_min << std::endl;
//     std::cout << "    " << om_max << std::endl;
//     std::cout << "    " << om0 << std::endl;
    
    trilinear_interpolation intrp;
    
//     std::cout << "  set trilinear_interpolation\n";
    
    this_tab->set_trilinear_interpolation((int) i_p_f, (int) i_om_f, (int) i_w2_f, intrp);
    
//     std::cout << "  use trilinear_interpolation\n";
    
//     printf("v_p: %f, v_o: %f, v_w: %f\n", p, om0, w2);
//     printf("i_p: %f, i_o: %f, i_w: %f\n", i_p_f, i_om_f, i_w2_f);
//     printf("p:   %f, o:   %f, w:   %f\n", i_p, i_om, i_w2);
    
    
    intrp.interpolate_normalized_variables(i_p, i_om, i_w2, wH);
    
    return false;    
}

//----------------------------------------------------------------------------------------
bool interp_tables::check_p_om_w(double p, double om0, double w2)
{
    if(w2 < W_MIN) return false;
    
    double eps= sqrt(p*p +1.);
    double w_crit = 0.5*(1. + p - eps)/om0;
    w2_max = w_crit < 1. ? 
                    1. + eps / om0 - 1./om0 : // wmax energy
                    (eps+p)/(eps-p + 2.*om0); // w_max_constellations
                    
    return w2 < w2_max/2.;
}

//========================================================================================
table_data::table_data()
{
}

table_data::table_data(std::string region)
{
    is_ready= false;
    
//     std::cout << is_ready << " ";
    
//     std::cout << num_w2 << std::endl;
    
    if(region == "A" || region == "Blow" || region == "Bhi")
    {
        p_ind_i = 0;
        p_ind_f = NUM_P_BL -1;
        
        if      (region == "Blow")
        {
            name_append = "_lOmCSm";
            num_w2 = NUM_W2 /2;   
            num_om = NUM_OM - ((2*NUM_OM)/3);
        }
        else if (region == "Bhi")
        {
            name_append = "_gOmCSm";
            num_w2 = NUM_W2 /2;   
            num_om = NUM_OM - ((2*NUM_OM)/3);
        }
        else
        {
            num_w2 = NUM_W2;
            num_om = ((2*NUM_OM)/3);
        }
    }
    else if(region== "C")
    {
        p_ind_i = NUM_P_BL;
        p_ind_f = NUM_P_BL + NUM_P_BTW -1;
        
        num_w2 = NUM_W2;
        num_om = NUM_OM;
    }
    else if(region== "D")
    {
        p_ind_i = NUM_P_BL + NUM_P_BTW;
        p_ind_f = NUM_P_BL + NUM_P_BTW + NUM_P_AB -1;
        
        num_w2 = NUM_W2;
        num_om = NUM_OM;
    }
}

//----------------------------------------------------------------------------------------
bool table_data::load_data()
{
    double pp=0., tt=0.;
    
    std::string opath = "Data/Tables2/";
    
    for(int i= p_ind_i; i <= p_ind_f; i++)
    {
        std::ifstream file;
        file.open(opath+"p_" +itoa_with_padding(i,4) + name_append + ".dat");
        if(!file.is_open())
        {
            printerror("file \""+opath+"p_" + itoa_with_padding(i,4) + name_append + ".dat" + "\" could not be opened");
            return true;
        }
        
        if(name_append != "_lOmCSm" && name_append != "_gOmCSm")
        {
            std::string header;
            getline(file, header);
//             std::cout << "header here: " << header << std::endl;
            getline(file, header);
//             std::cout << "header here: " << header << std::endl;
        }
        
        while(true)
        {
            double dat, prob;
            file >> dat; // Omega0
            
            if(file.eof()) break;
            
//             std::cout << dat << "\n---------------" << std::endl;

            for(int col= 0; col < num_w2; col++)
            {                
                file >> dat; // w2
//                 std::cout << "\nw2: " << dat << std::endl;
                
                file >> dat; // H_w2
//                 std::cout << "\nwH: " << dat << std::endl;
                
                file >> prob; // probability
//                 std::cout << "\npr: " << dat << std::endl << std::endl;

//                 if(prob > 0.01)
                if(prob > 2.)
                {
                    data.push_back(0.);
                    pp++;
                }
                else 
                {
//                     std::cout << prob << std::endl;
                    data.push_back(dat);
                }
                tt++;
            }
        }
        
        file.close();
    }
    std::cout << "fail= " << (pp/tt) << "\n";
    
    is_ready = true;
    
    return false;
}

//----------------------------------------------------------------------------------------
int table_data::vector_index(int i_p, int i_om, int i_w)
{
    int ind = (i_p*num_om + i_om)*num_w2 + i_w;    
    return ind;
}

//----------------------------------------------------------------------------------------
double table_data::get_wH(int i_p, int i_om, int i_w)
{
//     std::cout << i_p << " " << i_om << " " << i_w << std::endl;
//     std::cout << data[vector_index(i_p, i_om, i_w)] << std::endl << std::endl;
    
    return data[vector_index(i_p, i_om, i_w)];
}

//----------------------------------------------------------------------------------------
void table_data::set_trilinear_interpolation(int i_p, int i_om, int i_w, trilinear_interpolation& intrp)
{
//     A.x0= (double) i_p;
//     A.x1= (double) i_p +1.;
//     A.y0= (double) i_om;
//     A.y1= (double) i_om+1.;
//     A.z0= (double) i_w;
//     A.z1= (double) i_w +1;
    
    intrp.c000= get_wH(i_p   , i_om   , i_w   );
    intrp.c001= get_wH(i_p   , i_om   , i_w +1);
    intrp.c010= get_wH(i_p   , i_om +1, i_w   );
    intrp.c011= get_wH(i_p   , i_om +1, i_w +1);
    intrp.c100= get_wH(i_p +1, i_om   , i_w   );
    intrp.c101= get_wH(i_p +1, i_om   , i_w +1);
    intrp.c110= get_wH(i_p +1, i_om +1, i_w   );
    intrp.c111= get_wH(i_p +1, i_om +1, i_w +1);
    
//     intrp.c000= 0.;
//     intrp.c001= 1.;
//     intrp.c010= 2.;
//     intrp.c011= 3.;
//     intrp.c100= 4.;
//     intrp.c101= 5.;
//     intrp.c110= 6.;
//     intrp.c111= 7.;
    
    
    return;
}

//----------------------------------------------------------------------------------------
double table_data::tricubic_interpolation(double p, double o, double w)
{
    double w0, w1, w2, w3;
    double o0, o1, o2, o3;
    double p0, p1, p2, p3;
    
    w= modf(w, &w1);
    o= modf(o, &o1);
    p= modf(p, &p1);
    
    w0= w1==0? 0 : w1-1;
    o0= o1==0? 0 : o1-1;
    p0= p1==0? 0 : p1-1;
    
    w2= w1+1;
    o2= o1+1;
    p2= p1+1;
    
    w3= w2==num_w2? w2 : w2+1;
    o3= o2==num_om? o2 : o2+1;
    p3= p2==(p_ind_f-p_ind_i+1)? p2 : p2+1;
    
    double pino[4][4][4]=
    {
        {
            {   
                get_wH(p0, o0, w0),
                get_wH(p0, o0, w1),
                get_wH(p0, o0, w2),
                get_wH(p0, o0, w3),
            },
            {
                get_wH(p0, o1, w0),
                get_wH(p0, o1, w1),
                get_wH(p0, o1, w2),
                get_wH(p0, o1, w3),
            },
            {
                get_wH(p0, o2, w0),
                get_wH(p0, o2, w1),
                get_wH(p0, o2, w2),
                get_wH(p0, o2, w3),
            },
            {
                get_wH(p0, o3, w0),
                get_wH(p0, o3, w1),
                get_wH(p0, o3, w2),
                get_wH(p0, o3, w3),
            }
        },
        {
            {   
                get_wH(p1, o0, w0),
                get_wH(p1, o0, w1),
                get_wH(p1, o0, w2),
                get_wH(p1, o0, w3),
            },
            {
                get_wH(p1, o1, w0),
                get_wH(p1, o1, w1),
                get_wH(p1, o1, w2),
                get_wH(p1, o1, w3),
            },
            {
                get_wH(p1, o2, w0),
                get_wH(p1, o2, w1),
                get_wH(p1, o2, w2),
                get_wH(p1, o2, w3),
            },
            {
                get_wH(p1, o3, w0),
                get_wH(p1, o3, w1),
                get_wH(p1, o3, w2),
                get_wH(p1, o3, w3),
            }
        },
        {
            {   
                get_wH(p2, o0, w0),
                get_wH(p2, o0, w1),
                get_wH(p2, o0, w2),
                get_wH(p2, o0, w3),
            },
            {
                get_wH(p2, o1, w0),
                get_wH(p2, o1, w1),
                get_wH(p2, o1, w2),
                get_wH(p2, o1, w3),
            },
            {
                get_wH(p2, o2, w0),
                get_wH(p2, o2, w1),
                get_wH(p2, o2, w2),
                get_wH(p2, o2, w3),
            },
            {
                get_wH(p2, o3, w0),
                get_wH(p2, o3, w1),
                get_wH(p2, o3, w2),
                get_wH(p2, o3, w3),
            }
        },
        {
            {   
                get_wH(p3, o0, w0),
                get_wH(p3, o0, w1),
                get_wH(p3, o0, w2),
                get_wH(p3, o0, w3),
            },
            {
                get_wH(p3, o1, w0),
                get_wH(p3, o1, w1),
                get_wH(p3, o1, w2),
                get_wH(p3, o1, w3),
            },
            {
                get_wH(p3, o2, w0),
                get_wH(p3, o2, w1),
                get_wH(p3, o2, w2),
                get_wH(p3, o2, w3),
            },
            {
                get_wH(p3, o3, w0),
                get_wH(p3, o3, w1),
                get_wH(p3, o3, w2),
                get_wH(p3, o3, w3),
            }
        }
    };
    
    
//     std::cout << "------------------\n" << p << " " << o << " " << w << std::endl;
//     
//     std::cout << pino[1][1][1] << " " << pino[1][1][2] << std::endl
//               << pino[1][2][1] << " " << pino[1][2][2] << std::endl
//               << pino[2][1][1] << " " << pino[2][1][2] << std::endl
//               << pino[2][2][1] << " " << pino[2][2][2] << std::endl << std::endl;
    
    return tricubicInterpolate(pino, p, o, w);
}

//========================================================================================
consolidate_table_data::consolidate_table_data(std::string region) : table_data(region)
{
}

//----------------------------------------------------------------------------------------
bool consolidate_table_data::load_data()
{
    for(int i= p_ind_i; i <= p_ind_f; i++)
    {
        std::ifstream file;
        file.open("Data/Tables/p_" +itoa_with_padding(i,4) + name_append + ".dat");
        if(!file.is_open())
        {
            printerror("file \"Data/Tables/p_" + itoa_with_padding(i,4) + name_append 
                       + ".dat" + "\" could not be opened");
            return true;
        }
        
//         std::cout << "Data/Tables/p_" +itoa_with_padding(i,4) + name_append + ".dat" << std::endl;
        
        if(name_append != "_lOmCSm" && name_append != "_gOmCSm")
        {
            getline(file, header1);
//             std::cout << "header here: " << header << std::endl;
            getline(file, header2);
//             std::cout << "header here: " << header << std::endl;
        }
        
        while(true)
        {
            double dat;
            file >> dat; // Omega0
            
            if(file.eof()) break;
            
            om0s.push_back(dat);
            
            
//             std::cout << dat << "\n---------------" << std::endl;

            for(int col= 0; col < num_w2; col++)
            {                
                file >> dat; // w2
//                 std::cout << "\nw2: " << dat << std::endl;
                
                w2s.push_back(dat);
                
                file >> dat; // H_w2
//                 std::cout << "\nwH: " << dat << std::endl;

                data.push_back(dat);
                
                file >> dat; // probability
//                 std::cout << "\npr: " << dat << std::endl << std::endl;

                probs.push_back(dat);
            }
        }
        
        file.close();
    }
    
    is_ready = true;
    
    return false;
}

//----------------------------------------------------------------------------------------
bool consolidate_table_data::consolidate()
{
    load_data();
    
    std::cout << "data loaded\n";
    
    for(int i_p= 0; i_p <= p_ind_f -p_ind_i; i_p++)
    {
        std::ofstream file;
        file.open("Data/NewTables/p_" +itoa_with_padding(i_p+p_ind_i,4) + name_append + ".dat");
        if(!file.is_open())
        {
            printerror("file \"Data/NewTables/p_" + itoa_with_padding(i_p+p_ind_i,4) + name_append + ".dat" + "\" could not be opened");
            return true;
        }
        
        if(name_append != "_lOmCSm" && name_append != "_gOmCSm")
        {
            file << header1 << std::endl;
            file << header2 << std::endl;
        }
        
//         std::cout << "file open, header ok\n";
        
        for(int i_o= 0; i_o < num_om; i_o++)
        {
            file << std::setprecision(6) << std::scientific << om0s[num_om*i_p + i_o];
            
            for(int i_w= 0; i_w < num_w2; i_w++)
            {
//                 std::cout << i_w << " " << num_w2 << std::endl;
//                 
//                 std::cout << probs.size() << std::endl;
//                 std::cout << vector_index(i_p, i_o, i_w)  << std::endl;
                
                double max_accepted_prob = 1.e-4;
                
                if(probs[vector_index(i_p, i_o, i_w)] > max_accepted_prob)
                {
//                     std::cout << "prob high" << std::endl;
                    
                    int i_o_m = i_o;
                    int i_o_p = i_o;
                    
                    while(probs[vector_index(i_p, i_o_m, i_w)] > max_accepted_prob)
                    {
                        i_o_m--;
                        if(i_o_m < 0)
                        {
                            while(probs[vector_index(i_p, i_o_p, i_w)] > max_accepted_prob)
                            {
                                i_o_p++;
                                if(i_o_p >= num_om)
                                {
                                    printerror("vabbè ciaone");
                                    exit(1);
                                }
                            }
                            
                            int i_o_pp = i_o_p;
                            do
                            {
                                i_o_pp++;
                                if(i_o_pp >= num_om)
                                {
                                    printerror("vabbè ciaone");
                                    exit(1);
                                }
                            }while(probs[vector_index(i_p, i_o_pp, i_w)] > max_accepted_prob);
                            
                            double extrapolate = std::max(0.,
                                            data[vector_index(i_p, i_o_p, i_w)] +
                                            (  data[vector_index(i_p, i_o_p+1, i_w)]
                                              -data[vector_index(i_p, i_o_p, i_w)]    )
                                            *(i_o-i_o_p)/double(i_o_pp-i_o_p));
                            
                            file << "\t" << std::scientific << w2s[vector_index(i_p, i_o, i_w)] 
                                 << "\t" << extrapolate 
                                 << "\t" << std::fixed << probs[vector_index(i_p, i_o, i_w)];
                                 
//                             std::cout << data[vector_index(i_p, i_o_p, i_w)] << "\t< "
//                     << extrapolate << "\t< " << data[vector_index(i_p, i_o_p+1, i_w)]
//                     
//                     << "\t| " << data[vector_index(i_p, i_o, i_w)]
//                                       << " " << (extrapolate-data[vector_index(i_p, i_o, i_w)])/data[vector_index(i_p, i_o, i_w)]
//                                       << "\t  " << i_o_p << " " << i_o << " " << i_o_p +1
//                                       << std::endl;
                                                                
                            
                            
                            goto fileupdated;
                        }
                    }
                    while(probs[vector_index(i_p, i_o_p, i_w)] > max_accepted_prob)
                    {
                        i_o_p++;
                        if(i_o_p >= num_om)
                        {
                            while(probs[vector_index(i_p, i_o_m, i_w)] > max_accepted_prob)
                            {
                                i_o_m--;
                                if(i_o_m < 0)
                                {
                                    printerror("vabbè ciaone");
                                    exit(1);
                                }
                            }
                            
                            int i_o_mm = i_o_m;
                            do
                            {
                                i_o_mm--;
                                if(i_o_mm < 0)
                                {
                                    printerror("vabbè ciaone");
                                    exit(1);
                                }
                            }while(probs[vector_index(i_p, i_o_mm, i_w)] > max_accepted_prob);
                            
                            double extrapolate = std::max(0.,
                                            data[vector_index(i_p, i_o_mm, i_w)] +
                                            (  data[vector_index(i_p, i_o_m, i_w)]
                                              -data[vector_index(i_p, i_o_mm, i_w)] )
                                            *(i_o-i_o_mm)/double(i_o_m-i_o_mm));
                            
                            file << "\t" << std::scientific << w2s[vector_index(i_p, i_o, i_w)] 
                                 << "\t" << extrapolate 
                                 << "\t" << std::fixed << probs[vector_index(i_p, i_o, i_w)];
                         
//                             std::cout << data[vector_index(i_p, i_o_mm, i_w)] << "\t< "
//                     << extrapolate << "\t< " << data[vector_index(i_p, i_o_m, i_w)]
//                     
//                     << "\t| " << data[vector_index(i_p, i_o, i_w)]
//                                       << " " << (extrapolate-data[vector_index(i_p, i_o, i_w)])/data[vector_index(i_p, i_o, i_w)]
//                                       << "\t  " << i_o_mm << " " << i_o << " " << i_o_m
//                                       << std::endl;

                         
                            goto fileupdated;
                        }
                    }
                    
                    double del= (i_o - i_o_m)/double(i_o_p - i_o_m);
                    
                    double v_m= data[vector_index(i_p, i_o_m, i_w)] * (1.-del);
                    double v_p= data[vector_index(i_p, i_o_p, i_w)] * del;
                    
                    file << "\t" << std::scientific << w2s[vector_index(i_p, i_o, i_w)] << "\t" << v_m+v_p 
                         << "\t" << std::fixed << probs[vector_index(i_p, i_o, i_w)];
                         
                    if(
                        std::min(data[vector_index(i_p, i_o_m, i_w)], data[vector_index(i_p, i_o_p, i_w)]) > (v_m+v_p)
                    ||  std::max(data[vector_index(i_p, i_o_m, i_w)], data[vector_index(i_p, i_o_p, i_w)]) < (v_m+v_p)
                    ||  i_o_m >= i_o
                    ||  i_o >= i_o_p
                    ||  i_o_m < 0
                    ||  i_o_p >= num_om
                    )     
                         
                    std::cout << data[vector_index(i_p, i_o_m, i_w)] << "\t< "
                    << v_m+v_p << "\t< " << data[vector_index(i_p, i_o_p, i_w)]
                    
                    << "\t| " << data[vector_index(i_p, i_o, i_w)]
                                      << " " << (v_m+v_p-data[vector_index(i_p, i_o, i_w)])/data[vector_index(i_p, i_o, i_w)]
                                      << "\t  " << i_o_m << " " << i_o << " " << i_o_p
                                      << std::endl;
                }
                else file << "\t" << std::scientific << w2s[vector_index(i_p, i_o, i_w)] << "\t" << data[vector_index(i_p, i_o, i_w)]
                         << "\t" << std::fixed << probs[vector_index(i_p, i_o, i_w)];
                
                fileupdated:;
            }
            
            file << "\n";
        }
        
        file.close();
    }
    
    return false;
}




