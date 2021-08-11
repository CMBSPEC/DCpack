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

#ifndef PARSER
#define PARSER

#include <vector>
#include <string>

// stores valid input lines from file in a vector
bool parser_read_file(std::string filename, std::vector<std::string> &pfc,
                      bool show_lines=false);

// generic read of types like int, long int, double etc
template <class T>
bool parser_read(const std::vector<std::string> &pfc, std::string var_id, T &val, 
                 bool show_entry=false)
{
    bool found = false;
    
    for(int l=0; l<(int)pfc.size(); l++)
    {
        std::string str= pfc[l];
        size_t pos= str.find(var_id);
        
// continue if at end of string
        if(pos>=str.length()) continue;
     
// if string is found, continue search from positions on
        pos=str.find("=", pos);
// continue if at end of string
        if(pos>=str.length()) continue;        
        pos++;
        
        for(; pos<str.length(); pos++) if(str[pos]!=' ') break;
            
// now at position of entry and need to convert it (everything after entry is omitted)
        std::istringstream iss(str.substr(pos));
        iss >> val;
        found = true;
    }
    
    if(show_entry==1 && found==1) std::cout << " " << var_id << " = " << val << std::endl;
    
    return found;
}


#endif
