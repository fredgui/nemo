/*
 *  nemosub.cc
 *  Nemo2
 *
 *  Created by fred on 30.05.07.
 *  Copyright 2007 __MyCompanyName__. All rights reserved.
 *
 */

#include <iostream>
#include <sstream>
#include <string>
#include <map>
#include <time.h>
#include "fileparser.h"
#include "basicsimulation.h"
#include "tstring.h"
#include "Uniform.h"

class PBS_SC : public SimComponent {
  
public:
  PBS_SC () {
    set_paramset("pbs_cmd", false, NULL);
    add_parameter("pbs_jobname",STR,0,0,0,0);
    add_parameter("pbs_mail_opt",STR,0,0,0,0);
    add_parameter("pbs_mail_addr",STR,0,0,0,0);
    add_parameter("pbs_queue",STR,0,0,0,0);
    add_parameter("pbs_out_path",STR,0,0,0,0);
    add_parameter("pbs_resources",STR,0,0,0,0);
  }
  virtual ~PBS_SC() {}
  virtual bool setParameters (){return true;}
  virtual void loadFileServices ( FileServices* loader ){}
  virtual void loadStatServices ( StatServices* loader ){}
};

gsl_rng * RAND::r = 0;

void remove_pbs_params (map< string,string >& rec);

using namespace std;

int main (int argc, char **argv)
{
  RAND::init(time(NULL));
// ---- qsub script writer: ----  
  ParamManager theSim;
  PBS_SC PBS_Params;
  ParamSet* PBS = PBS_Params.get_paramset();
  theSim.add_paramset(PBS);
  
  FileParser Reader("");
  
  ifstream TEMPLATE("sub_template");
  ostringstream TMP;
  string PBS_cmd;
  
  if( !(TEMPLATE) ) fatal("could not open sub template!!\n");
  
  TMP << TEMPLATE.rdbuf();
  
  PBS_cmd = TMP.str();
  //remove trailing newline, replace with one space char
  if(PBS_cmd[ PBS_cmd.length() -1 ] == '\n') PBS_cmd[ PBS_cmd.length() -1 ] = ' ';
  
  TEMPLATE.close();
  
  if (argc == 1)
    theSim.build_records(Reader.getParsedParameters("Nemo2.ini"));
  else
    for (int i = 1; i < argc; ++i)
      theSim.build_records(Reader.getParsedParameters(argv[i]));
  
  list< map< string,string > > sims = theSim.get_simRecords();
  list< map< string,string > >::iterator currentSim = sims.begin();
  
  map< string,string > pMap;
  map< string,string >::iterator param;
  
  string filename, jobname;
  ofstream FH;
  string codename;
  
  //codename begins with 2 letters, followed by 3 digits:
  unsigned char cap_nocap = (RAND::RandBool() ? 65 : 97);
  unsigned char char_code[5] = {'\0','\0','\0','\0','\0'};
  char_code[0] = cap_nocap + RAND::Uniform(26);
  char_code[1] = (RAND::RandBool() ? 65 : 97) + RAND::Uniform(26);
  char_code[2] = (RAND::RandBool() ? 65 : 97) + RAND::Uniform(26);
  char_code[3] = (RAND::RandBool() ? 65 : 97) + RAND::Uniform(26);
  
  unsigned int num = RAND::Uniform(800);
  
  while(currentSim != sims.end()) {
     
    pMap = *currentSim;
    
    //set the parameters value for PBS_SC components
    theSim.set_parameters(pMap, true);
    
    filename = pMap["filename"];
    
    if(filename.size() > 15) filename = filename.substr(0, 15);
   
    codename = (const char*)char_code + tstring::dble2str(num);
    
    //the digit part gets incremented:
    num++;
    
    filename += codename;
    
    if(PBS->isSet("pbs_jobname"))
      jobname =  pMap["pbs_jobname"];
    else 
      jobname = filename;
    
    filename += ".ini";

    filename = "jobs/init/" + filename;

    //remove the PBS parameters from the simulation, they are not handled by Nemo
    remove_pbs_params(pMap);
 
//----------------------------------------
//--- writing the parameters to the init file:
    FH.open(filename.c_str(),ios::out | ios::trunc);
    
    if(!FH){
      error("nemosub: %s: open failed!!!\n",filename.c_str());
      continue;
    }
    FH<<"#pbs_codename = "<<codename<<endl;
    FH<<"#pbs_jobname = "<<jobname<<endl;
    
    for(param = pMap.begin(); param != pMap.end(); param++) {
      FH<<param->first<<" "<<param->second<<endl;
    }
    FH.close();
    
//---------------------------------------
//--- writing the qsub/bsub script:
    FH.open("sub000",ios::out | ios::trunc);
    if(!FH)
      fatal("sub000: open failed!!!\n");

#ifdef PBS
    FH<<"#PBS -S /bin/bash\n";//this is the default
    
    FH<<"#PBS -N "<<jobname<<endl;
    
    FH<<"#PBS -m "<<(PBS->isSet("pbs_mail_opt") ? PBS->getArg("pbs_mail_opt") : "ea")<<endl;
    FH<<"#PBS -M "<<(PBS->isSet("pbs_mail_addr") ? PBS->getArg("pbs_mail_addr") : "guillaum@zoology.ubc.ca")<<endl;
    FH<<"#PBS -q "<<(PBS->isSet("pbs_queue") ? PBS->getArg("pbs_queue") : "ice")<<endl;
    FH<<"#PBS -l "<<(PBS->isSet("pbs_resources") ? PBS->getArg("pbs_resources") : "nodes=1")<<endl;
#endif

#ifdef BSUB
    FH<<"#!/bin/sh"<<endl;
    FH<<"#BSUB -J "<<jobname<<endl;
    FH<<"#BSUB -eo jobs/"<<jobname<<".e%J"<<endl;
    FH<<"#BSUB -oo jobs/"<<jobname<<".o%J"<<endl;
    if(PBS->isSet("pbs_mail_addr"))
      FH<<"#BSUB -u "<< PBS->getArg("pbs_mail_addr") <<endl;
    FH<<"#BSUB -N"<<endl;
    FH<<"#BSUB -r"<<endl;
#endif


    FH<<PBS_cmd; //walltime and mem and Nemo cmd from the sub_template file


    FH<<" "<<filename<<endl;
    FH<<"rm -f "<<filename<<endl;
    FH.close();

    cout<<pMap["filename"]<<" "<<jobname<<" "<<filename<<endl;
    
#ifndef _DEBUG_

    string cmd =  "printf '" + pMap["filename"] + " " + jobname + " " + filename + " ' >> jobs/launched_jobs";

    system(cmd.c_str());

    //launch qsub   
#ifdef PBS
    if(system("qsub sub000 >> jobs/launched_jobs") != 0)
      fatal("could not launch qsub!!!\n");
#endif
#ifdef BSUB
    if(system("bsub < sub000 >> jobs/launched_jobs") != 0)
      fatal("could not launch bsub!!!\n");
#endif
#endif
    
    currentSim++;
  }

return 0;
}

void remove_pbs_params (map< string,string >& rec)
{
  rec.erase("pbs_jobname");
  rec.erase("pbs_mail_opt");
  rec.erase("pbs_mail_addr");
  rec.erase("pbs_queue");
  rec.erase("pbs_resources");
//  rec.erase("pbs_input_file");  
}
