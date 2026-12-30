/**
  @file
  @brief Defines RichDEM version, git hash, compilation time. Used for
         program/app headers and for processing history entries.

  Richard Barnes (rbarnes@umn.edu), 2015
*/
#pragma once

#include <string>
#include <iostream>

///Version of RichDEM. CMake and the Python package's setup.py read it from here.
#define RICHDEM_VERSION "3.0.0rc1"

namespace richdem {

///Git hash of the program's source, or "NO HASH SPECIFIED!" if RichDEM was compiled
///without one. It and rd_compile_time() are defined in src/version.cpp, which is the only
///file compiled with RICHDEM_GIT_HASH and RICHDEM_COMPILE_TIME. Otherwise, every file
///which uses RichDEM would be recompiled whenever these changed.
std::string rd_hash();

///Date and time of when the program was compiled
std::string rd_compile_time();

///Git hash of program's source
const std::string git_hash = rd_hash();

///Date and time of when the program was compiled
const std::string compilation_datetime = rd_compile_time();

///Richdem vX.X.X
const std::string program_name = "RichDEM v" RICHDEM_VERSION;

///Richard Barnes
const std::string author_name  = "Richard Barnes";

///Richard Barnes © 2018
const std::string copyright    = "Richard Barnes © 2018";

///Richdem vX.X.X (hash=GIT HASH, compiled=COMPILATION DATE TIME)
const std::string program_identifier = program_name + " (hash=" + git_hash + ", compiled="+compilation_datetime + ")";

///Takes the program's command line arguments and prints to stdout a header with
///a variety of useful information for identifying the particulars of what was
///run.
inline std::string print_richdem_header(int argc, char **argv){
  std::string analysis;
  for(int i=0;i<argc;i++)
    analysis += std::string(argv[i])+" ";

  std::cout<<"c Program name       = " <<program_name        <<std::endl;
  std::cout<<"c Script compiled at = " <<rd_compile_time()     <<std::endl;
  std::cout<<"c Git hash           = " <<rd_hash()            <<std::endl;
  std::cout<<"c Copyright          = " <<copyright           <<std::endl;
  std::cout<<"a Analysis command   = " <<analysis            <<std::endl;

  return analysis;
}

}
