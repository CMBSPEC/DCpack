#ifndef RUNMODE
#define RUNMODE

#include "setupfunctions.h"

bool runmode_standard(runparams &rp);
bool runmode_generate_scripts(runparams &rp);
bool runmode_multithread_split(runparams &rp);

bool thread_split(int Om0_ind, runparams &rp, std::ofstream &ofile, bool header,
                  std::ofstream &efile);

#endif
