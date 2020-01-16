#include <iostream>
#include <cmath>

#include "InterpolateTables.h"

interp_tables::interp_tables()
{
    table_data tabA("A");
    table_data tabBlow("Blow");
    table_data tabBhi("Bhi");
    table_data tabC("C");
    table_data tabD("D");
}

//----------------------------------------------------------------------------------------
bool interp_tables::get_wH(double w2, double om0, double p, double &wH)
{
    table_data *this_tab;
// depending on the w2, om0, and p, decide which table is needed ----------------------
    if(p > 0.189340)
    {
        this_tab = &tabD;
        if(p < 0.189340*1.0001) p = 0.189340*1.0001;
    }
    else if(p > 0.174155)
    {
        this_tab = &tabC;
        if(p > 0.189340*0.9999) p = 0.189340*0.9999;
        if(p < 0.174155*1.0001) p = 0.174155*1.0001;
    }
    else
    {
        if(p > 0.174155*0.9999) p = 0.174155*0.9999;
        
    // In this case I have to load A or Bi depending on om0 ------------------------
        double eps= sqrt(p*p +1.);
        
        double w_crit = 0.5*(1. + p - eps)/om0;
        
        double w2_max = w_crit < 1. ? 
                        1. + eps / om0 - 1./om0 : // wmax energy
                        (eps+p)/(eps-p + 2.*om0); // w_max_constellations
        w2_max /= 2.;
        
        double w_min_constellations = (eps-p)/(eps+p + 2.*om0);
        
        if(w_min_constellations >= w2_max) this_tab = &tabA;
    // In this case I have to load B1 or B2 depending on w2 ------------------------
        else if(w2 < w_min_constellations) this_tab = &tabBlow;
        else                               this_tab = &tabBhi;
    }

// check if the table has been loaded already. If not, do it --------------------------
    if(!this_tab->is_ready) this_tab->load_data();

    
}

//========================================================================================
table_data::table_data(std::string region)
{
    is_ready= false;
    
    if(region == "A" || region == "Blow" || region == "Bhi")
    {
        p_ind_i = 0;
        p_ind_f = 3;
        
        if      (region == "Blow") name_append = "_lOmCSm";
        else if (region == "Bhi")  name_append = "_gOmCSm";
    }
    else if(region== "C")
    {
        p_ind_i = 4;
        p_ind_f = 7;
    }
    else if(region== "D")
    {
        p_ind_i = 8;
        p_ind_f = 12;
    }
}

//----------------------------------------------------------------------------------------
bool table_data::load_data(std::string reg)
{
    
}
