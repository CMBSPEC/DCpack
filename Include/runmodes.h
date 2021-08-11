// DCcalc run modes
// Andrea Ravenni

#ifndef RUNMODE
#define RUNMODE

#include "setupfunctions.h"

bool runmode_standard(runparams &rp);
bool runmode_generate_scripts(runparams &rp);
bool runmode_multithread_split(runparams &rp);

bool thread_split(double w2min, double w2max, runparams &rp, std::ofstream &ofile, bool header,
                  std::ofstream &efile);

bool runmode_interpolate_tables(runparams &rp);

bool runmode_consolidate_tables(runparams &rp);

bool runmode_thermal_average(runparams &rp);

bool runmode_Gaunt_factor(runparams& rp);

bool runmode_Gaunt_factor_soft(runparams& rp);

#endif
