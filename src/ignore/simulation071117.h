/**  $Id: simulation.h,v 1.4 2006/08/04 00:51:16 freg Exp $
*
*  @file simulation.h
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


#ifndef SIMULATION_H
#define SIMULATION_H

#include <list>
#include <map>
#include <vector>
#include <string>
#include <time.h>
#include "basicsimulation.h"
#include "fileservices.h"
#include "statservices.h"
#include "metapop.h"


/**Performs the setup of the Metapop and SimComponents and runs the simulations. 
 * A SimRunner brings together the basic simulation components and a metapopulation on which they act. 
 * It perfoms the setups necessary to have a Metapop ready for the simulation and runs the different simulations
 * stored in its ParamManager base class. Also hosts the file and stat services. 
 **/
class SimRunner: public SimBuilder {
private:
    
  MPImanager*                      _my_mpi_manager;
  
  Metapop*                         _thePop;
  
  std::string                      _logfile;
  
  std::string                      _postexec_script;
  
  bool                             _do_postexec;
  
  char                             _startTime[20], _endTime[20];
  std::string                      _simElapsedTime;
  /**Clock counter, for logging.**/
  clock_t _meanReplElapsedTime;
  /**Generation counter, for logging.**/
  unsigned int _meanGenLength;
  
  //parameters:
  /**Number of generations to iterate.*/
  unsigned int _generations;
  /**Number of replicates to iterate.*/
  unsigned int _replicates;
  /**The current replicate in the replicate loop, starts at 1.*/
  unsigned int _currentReplicate;
  
public:
    
  FileServices					   _FileServices;
  
  StatServices					   _StatServices;

  /**Cstor.
    @callgraph **/
  SimRunner   (Metapop* pop) : _my_mpi_manager(0) {
    attach_pop(pop);
  }
  /**Dstror.
    @callgraph **/
                                   ~SimRunner            ( );
  /**Checks simulation parameters and init the FileServices with the base filename. @callgraph**/
  bool                             init                   ( );
  /**Performs the setup of the Metapop and the services.
    *Builds the list of the simulation parameters and load the components that have their ParamSet in the set state.
    *Builds the population with the selected TraitPrototype and LifeCycleEvent, register the various services and init 
    *the StatServices.
    *@param simparams the hashtable containing the parameters and their arguments parsed from the init file
    *@callgraph
    */
  bool                             setup                  (map< string,string >& simparams);
  /**Resets all the parameters to the unset state, resets the services.
    @callgraph**/
  void                             reset                  ( );
  /**Computes and prints the simulation's elapsed time to stdout. **/
  std::string                      setElapsedTime         (clock_t time);
  /**Register the FileHandler and StatHandler attached to the SimComponent. @param cmpt a SimComponent**/
  void                             register_services      (SimComponent* cmpt);
  /**Resets the FileServices and StatServices.
    @callgraph**/
  void                             reset_services         ( );
  /**Returns the FileServices. **/
  FileServices*			   get_FileServices       ( )                      {return &_FileServices;}
  /**Returns the StatServices. **/
  StatServices*			   get_StatServices       ( )                      {return &_StatServices;}
  /**Returns the complete list of the stat recorders. **/
  list<StatRecBase*>               get_allStats           ( )                      {return _StatServices.getAllStats();}
  /**First loop of the simulation, performs the simulations stored in the ParamManager base class. \callgraph*/
   /*! \callgraph **/
  bool                             run                    ( int ARGC, char **ARGV );  
  /**First loop of the simulation, performs the simulations stored in the ParamManager base class. \callgraph*/
   /*! \callgraph **/
  bool                             run                    ( );
  /**not yet fully functional. \callgraph */
   /*! \callgraph **/
  bool                             run_event              (string& name);
  /**not yet fully functional.*/
   /*! \callgraph **/
  bool                             step                   (unsigned int nb_gen);
  /**Attach a pop to the simulation. Adds it to the components list.
   * @param pop ptr to the pop object
   **/
  void                             attach_pop             (Metapop* pop) {_thePop = pop;this->_components.push_back(_thePop);}
  /**Accessor to the pop ptr. 
   * @return the pop ptr
   **/
  Metapop*                         get_pop                ( )                      {return _thePop;}
  /**Calls the Metapop init procedure with current traits and LCEs.  \callgraph*/
    /*!\callgraph 
    */
  bool                             build_pop              ( );
  
  void printLogHeader ();
  void printLog ();
  void runPostExec();
};

/**Global class exposing the current SimRunner throughout the code. **/
class SimManager {
  
  SimManager(){}

public:
  
  static SimRunner* MainSim;
  
  static void loadDefaultTemplates(SimRunner* sim);

  static SimRunner* setMainSim ( Metapop *pop ) {
    MainSim = new SimRunner( pop );
    loadDefaultTemplates( MainSim );
    return MainSim;
  }
    
  static SimRunner* getDefault ( ) {
    SimRunner *sim = new SimRunner( new Metapop() );
    loadDefaultTemplates( sim );
    return sim;
  }
  
};

#endif

