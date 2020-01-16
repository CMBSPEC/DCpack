#ifndef INTERP_TABLES
#define INTERP_TABLES

class table_data
{
  public:
    table_data(std::string region);
    is_ready= false;
    
    std::vector<double> ps;
    std::vector<double> om0s;
    
    bool load_data();
    
  private:
    int p_ind_i, p_ind_f;
    std::string name_append;
}


class interp_tables
{
  public:
    interp_tables();
      
    bool get_wH(double w2, double om0, double p, double &wH);

  private:
    table_data tabA, tabBlow, tabBhi, tabC, tabD;
    
    
}



#endif
