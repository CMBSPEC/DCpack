//========================================================================================
//
// Simple parser written by Boris Bolliet and Jens Chluba (Feb 2018).
// This was motivated by a parser from Class.
//
// Modified by Andrea Ravenni to actually use template (Dec 2019).
//
// Purpose: read parameters with given identifier from parameter file.
// It is assumed that the entry is written in the form 'id-string = entry'. 
// Lines starting with '#' and empty lines are omitted.
// For entries of the form 'id-string = entry entry2' currently the read functions 
// only account for the first entry.
//
//========================================================================================
// 23.04.2018: overcame problem with variable names appearing after '#' with was not at 
// beginning of line

#include <iostream>
#include <fstream>
#include <sstream>

#include "parser.h"


bool parser_read_file(std::string filename, std::vector<std::string> &pfc, bool show_lines)
{
    std::ifstream ifile(filename.c_str());
    
    if(!ifile)
    {
        std::cerr << " parser_read_file :: Error opening parameter file " 
             << filename << " Exiting. " << std::endl;
        return true;
    }

    do 
    {
        std::string line="";
        getline(ifile, line);
        // drop comment lines
        if(line[0]!='#' && line.length()>1)
        {
            pfc.push_back(line);
            // erase things after possible second '#'
            size_t pos=line.find('#');
            if(pos==std::string::npos) continue;
            pfc.back().erase(pos, line.length());
        }
    }
    while(!ifile.eof());
    
    ifile.close();
    
    if(show_lines) 
        for(int l=0; l<(int) pfc.size(); l++) std::cout << pfc[l] << std::endl;
    
    return false;
}


