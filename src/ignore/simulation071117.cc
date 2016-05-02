/**  $Id: simulation.cc,v 1.6 2007/06/06 22:33:18 freg Exp $
*
*  @file simulation.cc
*  Nemo2
*
*   Copyright (C) 2006 Frederic Guillaume
*   guillaum@zoology.ubc.ca
*
*   This file is part of Nemo
*
*   Nemo is free software; you can redistribute it and/or modify
*   it under the terms of the GNU General Public License as published by
*   the Free Software Foundation; either version 2 of the License, or
*   (at your option) any later version.
*
*   Nemo is distributed in the hope that it will be useful,
*   but WITHOUT ANY WARRANTY; without even the implied warranty of
*   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*   GNU General Public License for more details.
*
*   You should have received a copy of the GNU General Public License
*   along with this program; if not, write to the Free Software
*   Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA
*
*  created on @date 21.07.2004
*
*  @author fred
*/

#include <iostream>
#include <iomanip>
#include <sstream>
#include <time.h>
#include <cerrno>
#include "simulation.h"
#include "metapop.h"
#include "MPImanager.h"
#include "fileservices.h"
#include "statservices.h"
#include "binarydatasaver.h"
#include "binarydataloader.h"
#include "LCEmisc.h"
#include "LCEbreed.h"
#include "LCEdisperse.h"
#include "ttneutralgenes.h"
#include "ttdeletmutations_bitstring.h"
#include "ttdispersal.h"
#include "ttwolbachia.h"
#include "Uniform.h"
#include "output.h"
#include "version.h"

MPIenv *_myenv = 0;

#ifdef HAS_GSL
gsl_rng * RAND::r = 0;
#elif !defined(HAS_SPRNG)
long RAND::Seed1 = 0;
long RAND::Seed2 = 98280582;
#endif

SimRunner* SimManager::MainSim = NULL;

//----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
bool SimRunner::init()
{
  if( !(this->_paramSet.isSet("filename")) ) {
	error("parameter \"filename\" is not properly set!\n");
	return false;
  }
  
  _FileServices.setBasename(this->_paramSet.getArg("filename"));
  
  if(this->_paramSet.isSet("root_dir")) {
    _FileServices.setRootDir(this->_paramSet.getArg("root_dir"));
  }
  
  if( this->_paramSet.isSet("logfile") ) {
    _logfile = _paramSet.getArg("logfile");
  } else 
    _logfile = "nemo.log";
  
  printLogHeader();
  
  if( this->_paramSet.isSet("postexec_script") ) {
    _postexec_script = _paramSet.getArg("postexec_script");
    _do_postexec = true;
  } else
    _do_postexec = false;
  
  return true;
}
//----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
SimRunner::~SimRunner ()
{
//  message("SimRunner::~SimRunner\n");
  reset();
}
//----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void SimRunner::reset()
{
    //reset all the parameter to the "unset" state
    list<ParamSet*>::iterator current_paramset = this->_allParams.begin();
    while(current_paramset != this->_allParams.end()) {
	(*current_paramset)->reset();
	current_paramset++;
    }

    reset_services();
}
//----------------------------------------------------------------------------------------
// reset_services
// ----------------------------------------------------------------------------------------
void SimRunner::reset_services()
{
    _FileServices.reset();
    _StatServices.reset();
}
//----------------------------------------------------------------------------------------
// register_services
// ----------------------------------------------------------------------------------------
void SimRunner::register_services (SimComponent* cmpt)
{
    _FileServices.load(cmpt);
    _StatServices.load(cmpt);
}
//----------------------------------------------------------------------------------------
// build_pop
// ----------------------------------------------------------------------------------------
bool SimRunner::build_pop ()
{
    if( !(_thePop->init(this->build_currentTraits(), this->build_currentLifeCycle())) )
      return false;
  
    return true;
}
//----------------------------------------------------------------------------------------
// setup
// ----------------------------------------------------------------------------------------
bool SimRunner::setup (map< string,string >& simparams)
{
    //first reset all paramSets and services (clear the stat handlers)
    reset();

    _FileServices.set_pop_ptr(_thePop);
    _StatServices.set_pop_ptr(_thePop);

    //build the list of parameters from the record:
#ifdef _DEBUG_
    message("SimRunner::run:building current params\n");
#endif
    if(!this->build_currentParams(simparams)){
      error("SimRunner::run:couldn't build current params\n");
      return false;
    }
    
    //initialize the random generator:
	unsigned long seed;
	
	if(this->_paramSet.isSet("random_seed")) {
	  seed = (unsigned long) this->_paramSet.getValue("random_seed");
      cout<< "setting random seed from input value: "<< seed << endl;
    } else
	  seed =  2*time(0)+1;
	
    RAND::init(seed);
    
    //init the sim and pop params
    if( !(init()) || !(build_pop()) ) return false;
  
    //load the stats and files handlers of the Metapop:
    register_services(_thePop);
	
    map<trait_t, TraitPrototype* >::iterator trait = this->_currentTraits.begin();
    while(trait != this->_currentTraits.end()) {
	  register_services(trait->second);
	  trait++;
    }
	
    map< int, LifeCycleEvent* >::iterator LCE = this->_currentLifeCycle.begin();
    while(LCE != this->_currentLifeCycle.end()) {
	  register_services(LCE->second);
	  LCE++;
    }
	
    //StatServices: build the lists of stat recorders:
    if( !(_StatServices.init()) ) return false;

    return true;
}
//----------------------------------------------------------------------------------------
// run
// ----------------------------------------------------------------------------------------
bool SimRunner::run ( int ARGC, char **ARGV )
{  
  //initialize the MPI environment:
  //MPImanager *_my_mpi_manager = 0;
  
  _myenv = new MPIenv( ARGC, ARGV, _my_mpi_manager );    

  //--------------------------------------------------------------------
  if(_myenv->isMaster())
    cout<<"\n  N E M O "<<MAIN_VERSION<<"."<<MINOR_VERSION<<"."<<REVISION<<RELEASE
    <<"  "<<VERSION_DATE
    <<"\n  Copyright (C) 2006 - 2007 Frederic Guillaume"
    <<"\n  This is free software; see the source for copying"
    <<"\n  conditions. There is NO warranty; not even for "
    <<"\n  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE."
    <<"\n  Contact : guillaum@zoology.ubc.ca"
    <<"\n------------------------------------------------\n";
  //--------------------------------------------------------------------  
  
  //--------------------------------------------------------------------  
  //check for the presence of a metapop:
  if(_thePop == NULL) fatal("SimRunner::run: no population is attached at start up!\n");

  //attach the MPImanager to the pop:
  //_thePop->setMPImanager(_my_mpi_manager);
  
  //--------------------------------------------------------------------  
  //build the list of params from the components list
  this->build_allParams();
  
  //--------------------------------------------------------------------  
  //get the input parameters
  FileParser Reader("");
  if (ARGC == 1)
    build_records(Reader.getParsedParameters("Nemo2.ini"));
  else
    for (int i = 1; i < ARGC; ++i)
      build_records(Reader.getParsedParameters(ARGV[i]));

  //--------------------------------------------------------------------  
  //run the simulation
  bool status = run();
  
  _myenv->finish(_my_mpi_manager);
  
  delete _myenv;
  
  return status;
}
//----------------------------------------------------------------------------------------
// run
// ----------------------------------------------------------------------------------------
bool SimRunner::run ( )
{
  time_t t;
  unsigned int sim = 0, simnbre = _simRecords.size();

  list< map< string,string > >::iterator currentSim = _simRecords.begin();

  //first loop: perform all simulations contained in _simRecords:
  //---------------------------------------------------------------------------------------
  while(currentSim != _simRecords.end()) {

	sim++;
    
    //clear and build the lists of traits, LCEs, stats and files handlers, etc.
    if(!setup(*currentSim))  return false;
    
    //output a few info:
#ifdef _R_OUTPUT_
	if ( _myenv->isMaster() ) message(" [%i] ",sim);
#else

	if ( _myenv->isMaster() ) {
	    t = time(NULL);
	    strftime(_startTime, 20, "%d-%m-%Y %H:%M:%S", localtime(&t));
	    message("\n--- SIMULATION %i/%i ---- [ %s ]\n\n",sim,simnbre,_FileServices.getBaseFileName().c_str());
	}
#endif
    
	//init the file services:
	//->files check, false means the user wants to skip this simulation.
	//->save simparameters in log files
	if( !(_FileServices.init(this->_currentParams)) ) {
	    currentSim++;
	    continue;
	}

	clock_t start = clock();

	//run the simulation
	//-------------------------------------------------------------------------------------
	Replicate_LOOP( );

	clock_t stop = clock();

    t = time(NULL);
    
    strftime(_endTime, 20, "%d-%m-%Y %H:%M:%S", localtime(&t));
    
    _simElapsedTime = setElapsedTime(stop - start);

    if ( _myenv->isMaster() ) printLog();
    
#ifdef _R_OUTPUT_
    message(" done (CPU: %ss)",_simElapsedTime.c_str());
#else
  if ( _myenv->isMaster() ) {
    message("\n--- done (CPU time: %ss)\n",_simElapsedTime.c_str());
  }
#endif

    currentSim++;
  }
  //---------------------------------------------------------------------------------------
  if( _do_postexec && _myenv->isMaster() ) runPostExec();
  
  return true;
}
// ----------------------------------------------------------------------------------------
// Replicate_LOOP
// ----------------------------------------------------------------------------------------
void SimRunner::Replicate_LOOP()
{
  
#ifndef USE_MPI
  
  clock_t start;
  clock_t stop;
  time_t t;
  char t_buff[10];
  
  _meanReplElapsedTime = 0;
  _meanGenLength = 0;
  unsigned int currentGeneration = 0;
  
  for(_currentReplicate = 1; !(_currentReplicate > _replicates); ++_currentReplicate) {
    
	//build metapopulation for the current replicate (build first generation)
	_thePop->setPopulation(_currentReplicate, _replicates, _generations);
    
    t=time(0);
    //print some output:
    strftime(t_buff,10,"%H:%M:%S",localtime(&t));
    
#ifndef _R_OUTPUT_
#ifdef LOW_VERBOSE
    message("     replicate %i/%i [%s] \n",_currentReplicate, _replicates, t_buff);
#else
    message("\r     replicate %i/%i [%s] 1/%i                ",_currentReplicate, _replicates, t_buff, _generations);
    fflush(stdout);
#endif
#endif
    
    start = clock();
    //--------------------------- GENERATION LOOP ---------------------------
    
    _thePop->Cycle(t_buff);
    
    //-----------------------------------------------------------------------
    stop = clock();
    
    _meanReplElapsedTime += (stop - start);
    
    currentGeneration = _thePop->getCurrentGeneration();
    
    _meanGenLength += currentGeneration - 1;
    
    //call the file services to print the replicate stats in case of pop extinction 
    if( !_thePop->isAlive() && currentGeneration-1 < _generations ) {
      currentGeneration = _generations;
      _FileServices->notify();
    }
    
  } //END_REPLICATE_LOOP
  
#else
  //else ifndef USE_MPI
  //------------------------------- MPI REPLICATE LOOP ------------------------------------
  _currentReplicate = _my_mpi_manager->init( &_statHandler );
  while ( _currentReplicate <= _replicates )
    _my_mpi_manager->iterate( this, &_statHandler, &currentGeneration, &_currentReplicate );
  _my_mpi_manager->finish( &_statHandler, &currentGeneration, _currentReplicate );
  //------------------------------ /MPI REPLICATE LOOP ------------------------------------
#endif
  //endif USE_MPI
  
  if( !_thePop->isAlive() && _currentGeneration < _generations ) {
    _currentGeneration = _generations;
    _currentReplicate  = _replicates;
    _FileServices->notify();
  }
  
  _meanReplElapsedTime /= _replicates;
  _meanGenLength /= _replicates;
  
  //delete all individuals present in the population and delete the patches:
  _thePop->clear();
}


//----------------------------------------------------------------------------------------
// run_event
// ----------------------------------------------------------------------------------------
bool SimRunner::run_event (string& name)
{
    //before calling that fction, first set the params and call setup()!!
  
    LifeCycleEvent* event = this->get_current_event(name);

    if(event == NULL) {
	error("SimRunner::run_event:event \"%s\" not found in set events!\n",name.c_str());
	return false;
    }

    if( !(event->get_paramset()->isSet()) ) return false;//highly unlikely!!
  
    event->execute();

    return true;
}
//----------------------------------------------------------------------------------------
// step
// ----------------------------------------------------------------------------------------
bool SimRunner::step (unsigned int nb_gen)
{
    return true;
}
//----------------------------------------------------------------------------------------
// displayElapsedTime
// ----------------------------------------------------------------------------------------
std::string SimRunner::setElapsedTime(clock_t time)
{
  int e_time = time / CLOCKS_PER_SEC;
  int hour =  e_time / 3600;
  int minute =  ((e_time % 3600) / 60);
  int sec = (e_time % 3600) % 60;

  std::ostringstream out(ios::out);

  out.fill('0');
  out.width(2);
  out<<hour<<":";
  out.width(2);
  out<<minute<<":";
  out.precision(2);
  out.fill('0');
  out.width(2);
  out<<sec;

  return(out.str());
}

// ----------------------------------------------------------------------------------------
// SimRunner::printLogHeader()
// ----------------------------------------------------------------------------------------
void SimRunner::printLogHeader()
{
  ofstream FH;
  ifstream IF;
  
  IF.open(_logfile.c_str(),ios::in);
  if(IF){
    IF.close();
    return;
  }
  
  FH.open(_logfile.c_str(),ios::out);
  if(!FH) {
    error("could not create simulation logfile \"%s\"\n",_logfile.c_str());
    return;
  }
  
  FH<<"--- N E M O ---\n"
    <<"    LOGFILE\n\n\n";
  FH<<"| basename                                |      start time     |      stop time      | e-time CPU |"
	<<" repl done | rpl e-time | mean gen | version               | hostname             | output files \n";

  FH.close();
}
// ----------------------------------------------------------------------------------------
// SimRunner::printLog()
// ----------------------------------------------------------------------------------------
void SimRunner::printLog()
{
  ofstream FH(_logfile.c_str(),ios::app);
  
  if(!FH.is_open()){
    error("could not open simulation logfile \"%s\"\n",_logfile.c_str());
    return;
  }
  
  FH<<"| ";
  FH.width(40);
  FH.setf(ios::left,ios::adjustfield);
  FH << _FileServices.getBaseFileName( );
  
  FH <<"| "<< _startTime <<" | "<< _endTime <<" | ";
  
  FH.width(10);
  FH.setf(ios::right,ios::adjustfield);
  FH<< _simElapsedTime <<" | ";
  
  FH.width(9);
  FH << _replicates <<" | ";
  
  FH.width(10);
  FH << setElapsedTime( _meanReplElapsedTime ) << " | ";
  
  FH.width(8);
  FH << _meanGenLength <<" | ";
  
  FH<<" "<<MAIN_VERSION<<"."<<MINOR_VERSION<<"."<<REVISION<<RELEASE
    <<" "<<VERSION_DATE;
  
  FH<<" | ";
  FH.width(20);
  FH.setf(ios::left,ios::adjustfield);
  char* host;
  if( (host = getenv("HOST")) != NULL )
    FH << host << " |";
  else if ( (host = getenv("HOSTNAME")) != NULL )
    FH << host << " |";
  else
    FH << "-" << " |";

  FileServices::file_it file = _FileServices.getFirst(), last = _FileServices.getLast() ;
  
  for(;file != last; file++)
    FH << " \"" << (*file)->get_extension() << "\":" << (*file)->get_path();
  
  FH << std::endl;
  
  FH.close();
}

void SimRunner::runPostExec ( )
{
  ifstream script(_postexec_script.c_str(),ios::in);
  string cmd;
  
  if(!script.is_open()) {
	error("could not open post simulation shell script!\n");
	return;
  }
  
  message("Executing shell script \"%s\" ",_postexec_script.c_str());
  fflush(stdout);
  
  cmd = "sh " + _postexec_script;
  
  if(system(cmd.c_str()) < 0){
	error("execution of `sh %s' failed: %s\n",_postexec_script.c_str(),strerror(errno));
	return;
  }
  
  message("...done\n");
}
// ----------------------------------------------------------------------------------------
// loadDefaultTemplates
// ----------------------------------------------------------------------------------------
void SimManager::loadDefaultTemplates( SimRunner* sim ) 
{
  //add TraitPrototype
  sim->add_trait_template(new TProtoDispersal(FEM));
  sim->add_trait_template(new TProtoDispersal(MAL));
  sim->add_trait_template(new TProtoNeutralGenes());
  sim->add_trait_template(new TProtoDeletMutations_bitstring());
  sim->add_trait_template(new TProtoWolbachia());
  
  //add LifeCycleEvents  
  sim->add_LCE_template(new BinaryDataSaver());
  sim->add_LCE_template(new LCE_StatServiceNotifier());
  sim->add_LCE_template(new LCE_FileServicesNotifier());
  sim->add_LCE_template(new LCE_Regulation());
  sim->add_LCE_template(new LCE_Aging());
  sim->add_LCE_template(new LCE_Patch_Extinction());
  sim->add_LCE_template(new LCE_Breed());
  sim->add_LCE_template(new LCE_Breed_selection());
  sim->add_LCE_template(new LCE_Breed_Wolbachia());
  sim->add_LCE_template(new LCE_Disperse_ConstDisp());
  sim->add_LCE_template(new LCE_Disperse_EvolDisp());
  sim->add_LCE_template(new LCE_Disperse_OnePatch());
    
  sim->build_allParams();
  
}
