// Interpolation routine for the tabulated Double Compton cross section
// Andrea Ravenni

#ifndef INTERP_TABLES
#define INTERP_TABLES

#include <vector>
#include <string>

class trilinear_interpolation;

class table_data
{
  public:
    table_data();
    table_data(std::string region);
    bool is_ready;
    
    std::vector<double> ps;
    std::vector<double> om0s;
    
    bool load_data();

    int get_num_w2(){  return num_w2;  }
    int get_num_om(){  return num_om;  }
    int get_num_p() {  return p_ind_f-p_ind_i+1;  }
    
    void set_trilinear_interpolation(int i_p, int i_om, int i_w, 
                                     trilinear_interpolation &intrp);
    
    double tricubic_interpolation(double i_p, double i_om, double i_w);
    
  protected:
    int p_ind_i, p_ind_f;
    int num_w2, num_om;
    std::string name_append;
    std::vector<double> data;
    int vector_index(int i_p, int i_om, int i_w);
    double get_wH(int i_p, int i_om, int i_w);
};

//========================================================================================
class consolidate_table_data : table_data
{
  public:
    consolidate_table_data(std::string region);
      
    bool consolidate();
  
  private:
    bool write_data();
    bool load_data();
    
    std::vector<double> probs;
    std::vector<double> w2s;
    
    std::string header1, header2;
    
};

//========================================================================================

class interp_tables
{
  public:
    interp_tables();
      
    bool get_wH(double p, double om0, double w2, double &wH);
    bool check_p_om_w(double p, double om0, double w2);
    
    bool test(){ return tabA.is_ready; }

  private:
    table_data tabA, tabBlow, tabBhi, tabC, tabD;
    
    double p_min, p_max;
    double om_min, om_max;
    double w2_min, w2_max;
};

#endif
