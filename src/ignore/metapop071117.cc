/** $Id: metapop.cc,v 1.9 2007/05/30 20:26:22 freg Exp $
*
*  @file metapop.cc
*  Nemo2
*
*  Copyright (C) 2006 Frederic Guillaume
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
*  Created on @date 07.08.2004
*
*  @author fred
*/

#include <time.h>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <dirent.h>
#include "Uniform.h"
#include "output.h"
#include "metapop.h"
#include "individual.h"
#include "lifecycleevent.h"
#include "simulation.h"

using namespace std;

extern MPIenv *_myenv;

// ----------------------------------------------------------------------------------------
// constructor
// ----------------------------------------------------------------------------------------
Metapop::Metapop() : _mpimgr(0), _statHandler(), _loader(), _source(0), _source_preserve(0), _source_load(0),
_source_replicates(0), _source_replicate_digits(0), _source_generation(0), _patchNbr(0), _patchK(0),
_patchKfem(0), _patchKmal(0), _generations(0), _replicates(0), _currentGeneration(0), _currentReplicate(0),
_currentAge(NONE), _meanReplElapsedTime(0), _meanGenLength(0)
{
  set_paramset("population");
  _paramSet->set_isRequired(true);
  _paramSet->add_param("patch_capacity",INT,false,false,0,0);
  _paramSet->add_param("patch_nbfem",INT,false,false,0,0);
  _paramSet->add_param("patch_nbmal",INT,false,false,0,0);
  _paramSet->add_param("patch_number",INT,false,false,0,0);
//  _paramSet->add_param("patch_init_size",INT,false,false,0,0);
  _paramSet->add_param("patch_optima",MAT,false,false,0,0);
  _paramSet->add_param("replicates",INT,true,false,0,0);
  _paramSet->add_param("generations",INT,true,false,0,0);
  _paramSet->add_param("source_pop",STR,false,false,0,0);
  _paramSet->add_param("source_preserve",BOOL,false,false,0,0);
  _paramSet->add_param("source_replicates",INT,false,false,0,0);
  _paramSet->add_param("source_replicate_digit",INT,false,false,0,0);
  _paramSet->add_param("source_generation",INT,false,false,0,0);
  _paramSet->add_param("source_trait", STR, false, false, 0, 0);
}
// ----------------------------------------------------------------------------------------
// destructor
// ----------------------------------------------------------------------------------------
Metapop::~Metapop()
{
#ifdef _DEBUG_
    if ( _myenv->isMaster() ) message("Metapop::~Metapop\n");
#endif
  clear();
}
// ----------------------------------------------------------------------------------------
// init_globs
// ----------------------------------------------------------------------------------------
bool Metapop::init(std::map< trait_t,TraitPrototype* >& traits,
                   std::map< int,LifeCycleEvent* >& LCEs)
{
  if( !(_paramSet->isSet()) ) {
	error("parameters in \"population\" are not properly set!\n");
	return false;
  }
  
  if(_paramSet->isSet("patch_number")) 
	_patchNbr = (unsigned int)_paramSet->getValue("patch_number");
  
  if(_paramSet->isSet("patch_capacity")) {
	
	if( _paramSet->isMatrix("patch_capacity") ) {
	  
      buildPopulation("patch_capacity");
	  
	} else if( !(_paramSet->isSet("patch_number")) ) {
	  
	  error("param \"patch_number\" is missing!\n");
	  return false;
      
	} else {
      _patchK = (unsigned int)_paramSet->getValue("patch_capacity");
      _patchKfem = _patchKmal = _patchK/2;
      buildPopulation();
	}
	
  } else if(_paramSet->isSet("patch_nbfem") && _paramSet->isSet("patch_nbmal")) {
	
	if( !(_paramSet->isMatrix("patch_nbfem")) && !(_paramSet->isMatrix("patch_nbmal")) ) {
	  
      if( !(_paramSet->isSet("patch_number")) ) {
		
		error("param \"patch_number\" is missing!\n");
		return false;
		
      } else {
		_patchKfem = (unsigned int)_paramSet->getValue("patch_nbfem");
		_patchKmal = (unsigned int)_paramSet->getValue("patch_nbmal");
		_patchK = _patchKfem + _patchKmal;
		buildPopulation();
      }
	  
	} else {
	  
      if( !(_paramSet->isMatrix("patch_nbfem")) && _paramSet->isMatrix("patch_nbmal") ) {
		_patchKfem = (unsigned int)_paramSet->getValue("patch_nbfem");
		buildPopulation(MAL,"patch_nbmal");
      } else if( _paramSet->isMatrix("patch_nbfem") && !(_paramSet->isMatrix("patch_nbmal")) ) {
		_patchKmal = (unsigned int)_paramSet->getValue("patch_nbmal");
		buildPopulation(FEM,"patch_nbfem");
      } else
		buildPopulation("patch_nbfem","patch_nbmal");
	}
	
  } else {
	error("population parameters are not properly set!\n");
	return false;
  }
  
  //-----------------------------------------------------------------
       
    
  //-----------------------------------------------------------------
 
  _replicates = (unsigned int)_paramSet->getValue("replicates");
  _generations = (unsigned int)_paramSet->getValue("generations");

  //-----------------------------------------------------------------
 
  if(_paramSet->isSet("patch_optima"))  setLocalOptima();
 
  //-----------------------------------------------------------------
  
  makePrototype(traits);
  
  setLifeCycle(LCEs);
  
  //-----------------------------------------------------------------
  //empty and clean the RecyclingPOOL, safer...
  purgeRecyclingPOOL();
  
  //-----------------------------------------------------------------
  //deal with source population:
  if(_paramSet->isSet("source_pop")) {
    
    _source_load = true;
    _source_name = _paramSet->getArg("source_pop");
    _source_preserve = _paramSet->isSet("source_preserve");
    _source_replicates = _paramSet->isSet("source_replicates") ? (unsigned int)_paramSet->getValue("source_replicates") : 0;
//     if(_source_replicates == 1) _source_replicates = 0;
    _source_replicate_digits = _paramSet->isSet("source_replicate_digit") ? (unsigned int)_paramSet->getValue("source_replicate_digit") : 1;
    _source_generation = _paramSet->isSet("source_generation") ? (unsigned int)_paramSet->getValue("source_generation") : 0;
    _source_trait = _paramSet->isSet("source_trait") ? _paramSet->getArg("source_trait") :  "";
    
  } else {
    _source = NULL;
    _source_preserve = false;
    _source_load = false;
    _source_replicates = 0;
    _source_generation = 0;
    _source_name = "";
    _source_trait = "";
  }
  
  
  return true;
}
// ----------------------------------------------------------------------------------------
// buildPopulation
// ----------------------------------------------------------------------------------------
void Metapop::buildPopulation()
{
  resetPatchArray();
  //set the population capacities:
  for(unsigned int i = 0; i < _patchNbr; ++i) _vPatch[i]->init(_patchKfem,_patchKmal, i);
  
}
// ----------------------------------------------------------------------------------------
// buildPopulation
// ----------------------------------------------------------------------------------------
void Metapop::buildPopulation(string param)
{
  double* size_array;
  TMatrix popK;
  
  _paramSet->getMatrix(param,&popK);
  
  _patchNbr = popK.get_dims(NULL);
  
  resetPatchArray();
  
  size_array = popK.get();
  
  for(unsigned int i = 0; i < _patchNbr; ++i)
	_vPatch[i]->init((unsigned int)size_array[i]/2,(unsigned int)size_array[i]/2,i);
}
// ----------------------------------------------------------------------------------------
// buildPopulation
// ----------------------------------------------------------------------------------------
void Metapop::buildPopulation(sex_t SEX, string param)
{
  double* size_array;
  TMatrix popK;
  
  _paramSet->getMatrix(param,&popK);
  
  _patchNbr = popK.get_dims(NULL);
  
  resetPatchArray();
  
  size_array = popK.get();
  
  if(SEX == FEM)
	for(unsigned int i = 0; i < _patchNbr; ++i)
      _vPatch[i]->init((unsigned int)size_array[i],_patchKmal,i);
  else
	for(unsigned int i = 0; i < _patchNbr; ++i)
      _vPatch[i]->init(_patchKfem,(unsigned int)size_array[i],i);
}
// ----------------------------------------------------------------------------------------
// buildPopulation
// ----------------------------------------------------------------------------------------
void Metapop::buildPopulation(string paramfem, string parammal)
{
  double *size_fem, *size_mal;
  TMatrix popKfem, popKmal;
  
  _paramSet->getMatrix(paramfem,&popKfem);
  _paramSet->getMatrix(parammal,&popKmal);
  
  if(popKfem.get_dims(NULL) != popKmal.get_dims(NULL))
	fatal("not same number of elements in females and males capacity matrices!\n");
  else
	_patchNbr = popKfem.get_dims(NULL);
  
  resetPatchArray();
  
  size_fem = popKfem.get();
  size_mal = popKmal.get();
    
  for(unsigned int i = 0; i < _patchNbr; ++i)
	_vPatch[i]->init((unsigned int)size_fem[i],(unsigned int)size_mal[i],i);
}

void Metapop::resetPatchArray()
{
  //reset the right number of patches for the new simulation
  if(_vPatch.size() > _patchNbr) {
	while(_vPatch.size() > _patchNbr) {
      delete _vPatch[0];
      _vPatch.pop_front();
	}
  } else while(_vPatch.size() < _patchNbr) _vPatch.push_back(new Patch());
}
// ----------------------------------------------------------------------------------------
// setLocalOptima
// ----------------------------------------------------------------------------------------
void Metapop::setLocalOptima()
{
  TMatrix optima;
  unsigned int dims[2]; 
  
  _paramSet->getMatrix("patch_optima",&optima);
  
  optima.get_dims(&dims[0]);
  
  unsigned int o_count = dims[0]; //nbr of local optima = nbr of traits = nbr of rows
  unsigned int p_count = dims[1]; //nbr of optima / traits, might be = to nbr of patches in the pop or less
  
  double *l_optima; //the local optima of a Patch
  l_optima = new double [o_count]; 
  
  for(unsigned int i = 0; i < _patchNbr; ++i) {
    if(p_count < _patchNbr) {//repetition of a pattern
      for(unsigned int j = 0; j < o_count; j++) {
        l_optima[j] = optima.get(j, i % p_count);
      }
    } else {//different values for each Patch
      for(unsigned int j = 0; j < o_count; j++) {
        l_optima[j] = optima.get(j, i);
      }
    }
    
    _vPatch[i]->set_localOptima(&l_optima[0], o_count);
  }
  
  delete [] l_optima;
}
// ----------------------------------------------------------------------------------------
// setLifeCycle
// ----------------------------------------------------------------------------------------
void Metapop::setLifeCycle(std::map< int,LifeCycleEvent* >& lifeCycle)
{
  map< int,LifeCycleEvent* >::iterator LCE = lifeCycle.begin();
  
  _theCycle.clear();
  while(LCE != lifeCycle.end()) {
	_theCycle.push_back(LCE->second);
	LCE->second->init(this);
	LCE++;
  }
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void Metapop::store_data ( BinaryStorageBuffer* saver )
{
  unsigned int *sizes[3];
  unsigned char separator[2] = {'@','P'};
  
  sizes[0] = new unsigned int [_patchNbr]; 
  sizes[1] = new unsigned int [_patchNbr]; 
  sizes[2] = new unsigned int [_patchNbr];
  
  for(unsigned int i = 0; i < _patchNbr; ++i) {
	sizes[0][i] = size(OFFSPRG,i);
	sizes[1][i] = size(FEM,ADULTS,i);
	sizes[2][i] = size(MAL,ADULTS,i);
  }
  //store the data, begin with pop separator and number of patches:
  saver->store(&separator, 2 * sizeof(unsigned char));
  
  saver->store(&_patchNbr, sizeof(unsigned int));
  //store the Patch sizes
  //offspring
  saver->store(sizes[0], _patchNbr * sizeof(unsigned int));
  //females adults
  saver->store(sizes[1], _patchNbr * sizeof(unsigned int));
  //males adults
  saver->store(sizes[2], _patchNbr * sizeof(unsigned int));
  
  int byte_count = saver->getByteLength();
  //record all individual informations: IDs, matings, etc.
  for(unsigned int i = 0; i < _patchNbr; ++i) {
	//first offspring:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM,OFFSx); ++j)
	  _vPatch[i]->get(FEM, OFFSx, j)->store_data(saver);	
    
	for(unsigned int j = 0; j < _vPatch[i]->size(MAL,OFFSx); ++j)
	  _vPatch[i]->get(MAL, OFFSx, j)->store_data(saver);	
    
	//then adults:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM, ADLTx); ++j)
	  _vPatch[i]->get(FEM, ADLTx, j)->store_data(saver);
    
    for(unsigned int j = 0; j < _vPatch[i]->size(MAL, ADLTx); ++j)
      _vPatch[i]->get(MAL, ADLTx, j)->store_data(saver);
  }
  
#ifdef _DEBUG_
    message("Metapop::store_data :stored %ikB of individual data (%i individuals)\n",
	    (saver->getByteLength()-byte_count)/1024, size());
#endif
  
    //records the trait sequences:
    map<trait_t, TraitPrototype *> traits = this->getTraitPrototypes();
    map<trait_t, TraitPrototype *>::iterator tt = traits.begin();
    //  trait_t type;
    separator[1] = 'T'; //trait separator = '@T'
  
    byte_count = saver->getByteLength();

    while(tt != traits.end()) {
	saver->store(&separator, 2 * sizeof(unsigned char));
	//store the trait type:
	saver->store((void*)tt->first.c_str(), TRAIT_T_MAX); 

	//then ask the prototype to store its data:
	tt->second->store_data(saver);
	//store the traits data:
	store_trait(tt->second->get_index(), saver);

	tt++;
    }
#ifdef _DEBUG_
    message("Metapop::store_data :stored %ikB of traits data\n",
	    (saver->getByteLength()-byte_count)/1024);
#endif
  
  for(unsigned int i = 0; i < 3; i++)
    delete [] sizes[i];
}
// ----------------------------------------------------------------------------------------
// BinaryDataSaver<P>::store_trait
// ----------------------------------------------------------------------------------------
void Metapop::store_trait (int trait_idx, BinaryStorageBuffer* saver)
{  
  for(unsigned int i = 0; i < _patchNbr; ++i) {
	//first offspring:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM, OFFSx); ++j) {
	  _vPatch[i]->get(FEM, OFFSx, j)->getTrait(trait_idx)->store_data(saver);	
    }
	
	for(unsigned int j = 0; j < _vPatch[i]->size(MAL, OFFSx); ++j) {
	  _vPatch[i]->get(MAL, OFFSx, j)->getTrait(trait_idx)->store_data(saver);	
    }
	//then adults:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM, ADLTx); ++j)
	  _vPatch[i]->get(FEM, ADLTx, j)->getTrait(trait_idx)->store_data(saver);
	
    for(unsigned int j = 0; j < _vPatch[i]->size(MAL, ADLTx); ++j)
      _vPatch[i]->get(MAL, ADLTx, j)->getTrait(trait_idx)->store_data(saver);
  }
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool Metapop::retrieve_data ( BinaryStorageBuffer* loader )
{
#ifdef _DEBUG_ 
    message("Metapop::retrieve_data, %iB of data read so far\n",loader->getBytesOut()); 
#endif
  unsigned int *sizes[3], dummy_int;
  unsigned char separator[2];

  sizes[0] = new unsigned int [_patchNbr]; 
  sizes[1] = new unsigned int [_patchNbr]; 
  sizes[2] = new unsigned int [_patchNbr];
  
  loader->read(&separator, 2 * sizeof(unsigned char));
  
  if(separator[0] != '@' || separator[1] != 'P') {
    error("Metapop::retrieve_data::wrong population seprarator\n");
    return false;
  }
    
  loader->read(&dummy_int, sizeof(unsigned int));
  
  if(dummy_int != _patchNbr) {
    error("Metapop::retrieve_data:number of Patch differ from parameter value\n");
    return false;
  }
  //get the Patch sizes
  //offspring
  loader->read(sizes[0], _patchNbr * sizeof(unsigned int));
  //females adults
  loader->read(sizes[1], _patchNbr * sizeof(unsigned int));
  //males adults
  loader->read(sizes[2], _patchNbr * sizeof(unsigned int));
  
  Individual* ind;
  unsigned int bytes_cnt = loader->getBytesOut();
  //retrieve all individual informations: IDs, matings, etc.
  for(unsigned int i = 0; i < _patchNbr; ++i) {
	//first, offspring:
	for(unsigned int j = 0; j < sizes[0][i]; ++j) {
      ind = this->getNewIndividual();
      ind->retrieve_data(loader);
	  _vPatch[i]->add(ind->getSex(), OFFSx, ind);	
    }
	//then adult females:
	for(unsigned int j = 0; j < sizes[1][i]; ++j) {
      ind = this->getNewIndividual();
      ind->retrieve_data(loader);
	  _vPatch[i]->add(FEM, ADLTx, ind);
    }
	//and adult males:
    for(unsigned int j = 0; j < sizes[2][i]; ++j) {
      ind = this->getNewIndividual();
      ind->retrieve_data(loader);
      _vPatch[i]->add(MAL, ADLTx, ind);
    }
	
  }
  
#ifdef _DEBUG_ 
  message("Metapop::retrieve_data::retrieved %ikB of ind data (%i individuals)\n",
          (loader->getBytesOut()-bytes_cnt)/1024, size()); 
#endif
  //retrieve traits sequences
  map<trait_t, TraitPrototype *>::iterator tt = _protoTraits.begin();
  
  char trait_name[6] = {'\0','\0','\0','\0','\0','\0'};
  
  unsigned int trait_cntr = 0;
  
  loader->read(&separator, 2 * sizeof(unsigned char));
  
  if(separator[0] != '@' || separator[1] != 'T') {
	error("Metapop::retrieve_data::wrong trait seprarator\n");
	return false;
  }
  
  bytes_cnt = loader->getBytesOut();
  
  do {
    //get the trait type:
    
    loader->read(&trait_name[0], TRAIT_T_MAX);
    string dummy_trait(trait_name);
    
    //get the prototype:
    if( (tt = _protoTraits.find(dummy_trait)) == _protoTraits.end() ) {
      error("Metapop::retrieve_data::trait in file not present in protoype\n");
      return false;
    }
    //then ask the prototype to retrieve its data:
    tt->second->retrieve_data(loader);
    
#ifdef _DEBUG_ 
    message("%iB of trait data read so far (trait %s)\n",loader->getBytesOut()-bytes_cnt,tt->first.c_str()); 
#endif
    
    //get the traits data:
    read_trait(tt->second->get_index(), loader);
    
	trait_cntr++;
    
	//get the next separator, should be present if right number of bytes have been read
	loader->read(&separator, 2 * sizeof(unsigned char));
    
    
  } while (separator[0] == '@' && separator[1] == 'T') ;
  
#ifdef _DEBUG_ 
  message("Metapop::retrieve_data::retrieved %ikB of trait data\n",(loader->getBytesOut()-bytes_cnt)/1024); 
#endif
  
  if(trait_cntr != _protoTraits.size()) error("Metapop::retrieve_data::could not load all traits in prototype!\n");
  
  if(separator[0] != '@') error("Metapop::retrieve_data::separator not found at end of pop record!\n");
  
  for(unsigned int i = 0; i < 3; i++)
    delete [] sizes[i];
  
  return true;
}
// ----------------------------------------------------------------------------------------
// read_trait
// ----------------------------------------------------------------------------------------
void Metapop::read_trait (int trait_idx, BinaryStorageBuffer* loader)
{ 
  for(unsigned int i = 0; i < _patchNbr; ++i) {
    
	//first offspring:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM, OFFSx); ++j){
	  _vPatch[i]->get(FEM, OFFSx, j)->getTrait(trait_idx)->retrieve_data(loader);	
    }
    
	for(unsigned int j = 0; j < _vPatch[i]->size(MAL, OFFSx); ++j){
	  _vPatch[i]->get(MAL, OFFSx, j)->getTrait(trait_idx)->retrieve_data(loader);	
    }
    
	//then adults:
	for(unsigned int j = 0; j < _vPatch[i]->size(FEM, ADLTx); ++j)
	  _vPatch[i]->get(FEM, ADLTx, j)->getTrait(trait_idx)->retrieve_data(loader);
    
    for(unsigned int j = 0; j < _vPatch[i]->size(MAL, ADLTx); ++j)
      _vPatch[i]->get(MAL, ADLTx, j)->getTrait(trait_idx)->retrieve_data(loader);
  }
}
// ----------------------------------------------------------------------------------------
// Replicate_LOOP
// ----------------------------------------------------------------------------------------
void Metapop::Replicate_LOOP()
{

#ifndef USE_MPI

  clock_t start;
  clock_t stop;
  time_t t;
  char t_buff[10];

  _meanReplElapsedTime = 0;
  _meanGenLength = 0;

  for(_currentReplicate = 1; !(_currentReplicate > _replicates); ++_currentReplicate) {
    
	//build metapopulation for the current replicate (new adult generation)
	setPopulation();
    
    t=time(0);
    //print some output:
    strftime(t_buff,10,"%H:%M:%S",localtime(&t));
    
  #ifndef _R_OUTPUT_
   #ifdef LOW_VERBOSE
    message("     replicate %i/%i [%s] \n",_currentReplicate,_replicates,t_buff);
   #else
    message("\r     replicate %i/%i [%s] 1/%i                ",_currentReplicate,_replicates,t_buff,_generations);
    fflush(stdout);
   #endif
  #endif
    
    start = clock();
    //--------------------------- GENERATION LOOP ---------------------------
    
    Cycle(t_buff);
    
    //-----------------------------------------------------------------------
    stop = clock();
    
    _meanReplElapsedTime += (stop - start);
    
    _meanGenLength += _currentGeneration - 1;
    //call the file services to print the replicate stats in case of pop extinction 
    if( !isAlive() && _currentGeneration-1 < _generations ) {
      _currentGeneration = _generations;
      SimManager::MainSim->get_FileServices()->notify();
    }

  } //END_REPLICATE_LOOP
  
#else
  //else ifndef USE_MPI
  //------------------------------- MPI REPLICATE LOOP ------------------------------------
  _currentReplicate = _mpimgr->init( &_statHandler );
  while ( _currentReplicate <= _replicates )
    _mpimgr->iterate( this, &_statHandler, &_currentGeneration, &_currentReplicate );
  _mpimgr->finish( &_statHandler, &_currentGeneration, _currentReplicate );
  //------------------------------ /MPI REPLICATE LOOP ------------------------------------
#endif
  //endif USE_MPI

 if( !isAlive() && _currentGeneration < _generations ) {
    _currentGeneration = _generations;
    _currentReplicate  = _replicates;
    SimManager::MainSim->get_FileServices()->notify();
  }
  
  _meanReplElapsedTime /= _replicates;
  _meanGenLength /= _replicates;
  
  //delete all individuals present in the population and delete the patches:
  clear();  
}
/***********************************************************************
 * Metapop::Cycle
 *
 * performs the generation loop for current replicate
 *
 */
void Metapop::Cycle(char* startTime)
{
  list< LifeCycleEvent* >::iterator LCE;
  
  // ------------------------------ CYCLE --------------------------------
  
  for(_currentGeneration = 1; !(_currentGeneration > _generations); _currentGeneration++) {
	
#if !defined(_R_OUTPUT_) && !defined(LOW_VERBOSE) && !defined(USE_MPI)
    if( !(_currentGeneration % 100) ){
      message("\r     replicate %i/%i [%s] %i/%i",_currentReplicate,_replicates
			  ,startTime,_currentGeneration,_generations);
	  fflush(stdout);
	}
#endif
    LCE = _theCycle.begin();
	
    while(LCE != _theCycle.end() && isAlive()) {
      (*LCE)->execute();
      _currentAge ^= (*LCE)->removeAgeClass();
      _currentAge |= (*LCE)->addAgeClass();
      LCE++;
    }
    
    if(!isAlive()) {
#if !defined(_R_OUTPUT_) && !defined(LOW_VERBOSE) && !defined(USE_MPI)
      message("\r     replicate %i/%i [%s] %i/%i -> Pop extinction !\n",_currentReplicate,_replicates
              ,startTime,_currentGeneration,_generations);
#endif
      _currentGeneration++;
      break;
    }
  }
  
  // --------------------------- END OF CYCLE --------------------------
  
}
/***********************************************************************
* Metapop::setPopulation
*/
void Metapop::setPopulation()
{
#ifdef _DEBUG_
  message("Metapop::setPopulation: ");
#endif
  
  for(unsigned int i = 0; i < _patchNbr; ++i)  _vPatch[i]->setForNewReplicate(this);
  
  _currentAge = NONE;
  
  age_t requiredAge = NONE;
  //find the age class required to start the life cycle with:
  for(list< LifeCycleEvent* >::iterator IT = _theCycle.begin();
      IT != _theCycle.end() && requiredAge == NONE;
      IT++)
    requiredAge = (*IT)->requiredAgeClass();
  
#ifdef _DEBUG_
  message("required age is: %i ",requiredAge);
#endif
  
  //load first generation from a source population
  if(_source_load) {
    
    if(_source_trait.size() != 0) {
      setPopulationFromGenotypeFile( _source_trait );
    } else
      setPopulationFromBinarySource();
    
    
  } else { //not source_load
    
    for(unsigned int i = 0; i < _patchNbr; ++i)
      _vPatch[i]->setNewGeneration( requiredAge, this );
    
    _currentAge = requiredAge;
    
  }
  
#ifdef _DEBUG_
  message("loaded age is: %i \n",_currentAge);
#endif
  
  if(_currentAge == NONE) warning("Metapop::setPopulation: generation 0 is empty!!\n");
}
// ----------------------------------------------------------------------------------------
// setPopulationFromGenotypeFile
// ----------------------------------------------------------------------------------------
void Metapop::setPopulationFromGenotypeFile( string trait )
{
  TraitPrototype* theTrait = getTraitPrototype(trait);
  theTrait->loadFileServices(<#* loader#>);
}
// ----------------------------------------------------------------------------------------
// setPopulationFromBinarySource
// ----------------------------------------------------------------------------------------
void Metapop::setPopulationFromBinarySource()
{
  //delete ind in recycler, needed when dealing with large source pop and lots of replicates:
  purgeRecyclingPOOL();
  
  Individual* new_ind;
  
  if(_currentReplicate == 1 ||
     _source_replicates >= _replicates || //load from a different source every replicate
     !((_currentReplicate - 1) % (_replicates/_source_replicates)) ) //change source every _source_replicates-nth replicates
    loadPopFromBinarySource();
  
  //load in preserve mode, i.e. make a copy of the saved pop
  if(_source_preserve) {
    
    Patch* src_patch;
    
    for(unsigned int i = 0; i < _patchNbr; ++i) {
      src_patch = _source->getPatchPtr(i);
      for(unsigned int j = 0; j < src_patch->size(FEM, OFFSx); ++j) {
        new_ind = _source->getNewIndividual();
        (*new_ind) = (*src_patch->get(FEM, OFFSx, j));
        _vPatch[i]->add(FEM , OFFSx, new_ind );
      }
      for(unsigned int j = 0; j < src_patch->size(MAL, OFFSx); ++j) {
        new_ind = _source->getNewIndividual();
        (*new_ind) = (*src_patch->get(MAL, OFFSx, j));
        _vPatch[i]->add(MAL , OFFSx, new_ind );
      }
      for(unsigned int j = 0; j < src_patch->size(FEM, ADLTx); ++j) {
        new_ind = _source->getNewIndividual();
        (*new_ind) = (*src_patch->get(FEM, ADLTx, j));
        _vPatch[i]->add( FEM, ADLTx, new_ind );
      }
      for(unsigned int j = 0; j < src_patch->size(MAL, ADLTx); ++j) {
        new_ind = _source->getNewIndividual();
        (*new_ind) = (*src_patch->get(MAL, ADLTx, j));
        _vPatch[i]->add( MAL, ADLTx, new_ind );
      }
    }
    
    if(size( ADULTS ) != 0)
      _currentAge |= ADULTS;
    
    if(size( OFFSPRG ) != 0)
      _currentAge |= OFFSPRG;
    
  } else {
    //load in non-preserve mode, i.e. use saved pop as a source of new individuals
    //individuals are drawn without replacement, sex and age are preserved.
    deque< Individual* > src_fem_pool;
    deque< Individual* > src_mal_pool;
    
    if( requiredAge & OFFSPRG ) {
      
      _source->getAllIndividuals(OFFSx, src_fem_pool, src_mal_pool);
      
      setPopulationFromSource(OFFSx, FEM, src_fem_pool);
      setPopulationFromSource(OFFSx, MAL, src_mal_pool);
      src_fem_pool.clear();
      src_mal_pool.clear();
      
      _currentAge |= OFFSPRG;
    }
    
    if( requiredAge & ADULTS ) {
      
      
      _source->getAllIndividuals(ADLTx, src_fem_pool, src_mal_pool);
      
      setPopulationFromSource(ADLTx, FEM, src_fem_pool);
      setPopulationFromSource(ADLTx, MAL, src_mal_pool);
      src_fem_pool.clear();
      src_mal_pool.clear();
      
      _currentAge |= ADULTS;
    }
    
  } //end else if source_preserve
  
}
// ----------------------------------------------------------------------------------------
// loadPopFromBinarySource
// ----------------------------------------------------------------------------------------
void Metapop::loadPopFromBinarySource( )
{
  
  Individual  *new_ind, *src_tmp;
  
  std::string filename;
  
  if(_source_replicates != 0) {
    //find the replicate string of the source file
    ostringstream rpl;
    rpl.fill('0');
    rpl.width(_source_replicate_digits);
    
    if(_source_replicates >= _replicates)
      rpl<< _currentReplicate;
    else if (_source_replicates != 1) //means we'll use one source for more than one replicate
      rpl<< ((_currentReplicate-1) / (_replicates/_source_replicates)) + 1;
    else
      rpl << 1;
    
    filename = _source_name + "_" + rpl.str() + ".bin";
    
  } else {
    
    filename = _source_name;
    
  }
  
  if(!(_source = _loader.extractPop(filename,_source_generation,SimManager::MainSim, this)))
    fatal("Metapop::loadPopFromBinarySource:could not extract pop from binary file \"%s\"\n",filename.c_str());
  
  if(_source_preserve) {
    
    //basic checks:
    if(_source->getPatchNbr() != _patchNbr)
      fatal("Metapop::loadPopFromBinarySource: preserve mode forbids difference in number of patches\n");
    
    if(_source->getPatchKFem() != _patchKfem || _source->getPatchKMal() != _patchKmal)
      fatal("Metapop::loadPopFromBinarySource: preserve mode forbids difference in Patch sizes\n");
    
    //check traits parameters (mainly sizes)
    new_ind = getNewIndividual();
    src_tmp = _source->getNewIndividual();
    
    if( (*new_ind) != (*src_tmp) )
      fatal("Metapop::loadPopFromBinarySource: preserve mode forbids difference in trait parameters\n");
    
    delete new_ind;
    delete src_tmp;
    
  } else {
    
    //check traits parameters:
    new_ind = getNewIndividual();
    src_tmp = _source->getNewIndividual();
    
    if((*new_ind) != (*src_tmp))
      error("Metapop::loadPopFromBinarySource: some trait parameters differ in non-preserve mode, building anyway!\n");
    
    delete new_ind;
    delete src_tmp;
  }
}
// ----------------------------------------------------------------------------------------
// setNewGenerationFromSource
// ----------------------------------------------------------------------------------------
void Metapop::setNewGenerationFromSource(age_idx AGE, sex_t SEX, deque<Individual*>& src_pool)
{
  unsigned int Ktot = 0;
  unsigned int ind_pos ;
  Individual* new_ind;
  
  for(unsigned int i = 0; i < _patchNbr; ++i) 
    Ktot += _vPatch[i]->get_K(SEX);
  
  if(src_pool.size() < Ktot)
    warning("Number of %s %s in source metapop (%i) not enough to fill current metapop (%i).\n",
            (SEX ? "female" : "male"), (AGE == OFFSx ? "offspring" : "adults"),
            src_pool.size(), Ktot);
  
  for(unsigned int i = 0; i < _patchNbr; ++i) {
    
    for(unsigned int j = 0, psize = _vPatch[i]->get_K(SEX); j < psize && src_pool.size() != 0; ++j) {
      
      new_ind = _source->getNewIndividual();
      
      ind_pos = RAND::Uniform( src_pool.size() );
      
      _vPatch[i]->add( SEX, AGE, &( (*new_ind) = *(src_pool[ ind_pos ]) ) );
      
      src_pool.erase( src_pool.begin() + ind_pos );
      
    }
  }
  
}
/** *********************************************************************
* Metapop::reset
* resets each Patch, all individuals are moved to the POOL
*/
void Metapop::reset()
{
  unsigned int i;

  for(i = 0; i < _patchNbr; ++i) {
    _vPatch[i]->flush(this);
    _vPatch[i]->reset_counters();
  }

//  for(i = 0; i < RecyclingPOOL.size(); ++i)  RecyclingPOOL[i]->reset();

}
// ----------------------------------------------------------------------------------------
// clear
// ----------------------------------------------------------------------------------------
void Metapop::clear()
{
  unsigned int i;
  
  for(i = 0; i < _vPatch.size(); ++i) delete _vPatch[i];
  
  _vPatch.clear();

  purgeRecyclingPOOL();
  
}
// ----------------------------------------------------------------------------------------
// getAllIndividuals
// ----------------------------------------------------------------------------------------
void Metapop::getAllIndividuals(age_idx AGE, deque<Individual*>& fem_pool, deque<Individual*>& mal_pool)
{
  
  for(unsigned int i = 0; i < _vPatch.size(); ++i) {
    
    for(unsigned int j = 0, psize = _vPatch[i]->size(MAL, AGE); j < psize; ++j)
      mal_pool.push_back( _vPatch[i]->get(MAL, AGE, j) );
    
    for(unsigned int j = 0, psize = _vPatch[i]->size(FEM, AGE); j < psize; ++j)
      fem_pool.push_back( _vPatch[i]->get(FEM, AGE, j) );
    
  }
  
}
