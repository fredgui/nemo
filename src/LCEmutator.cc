/**  $Id:$
 *
 *  @file LCEmutator.h
 *  Nemo2
 *
 *   Copyright (C) 2006-2015 Frederic Guillaume
 *   frederic.guillaume@ieu.uzh.ch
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
 *  created on @date 13.07.2015
 * 
 *  @author fred
 */

#include "LCEmutator.h"
#include "Uniform.h"

// ----------------------------------------------------------------------------------------
//                                          LCE_Mutator
// ----------------------------------------------------------------------------------------
LCE_Mutator::LCE_Mutator () : LifeCycleEvent("mutator", ""), _inFreq(0), _inIndividual(0),
_currentEvent(0)
{
  ParamUpdater< LCE_Mutator > * updater = new ParamUpdater< LCE_Mutator > (&LCE_Mutator::setParameters);
  
  add_parameter("mutator_linked_trait", STR, true, false, 0, 0, updater);
  add_parameter("mutator_at_locus", INT, true, false, 0, 0, updater);        //locus position
  add_parameter("mutator_at_generation", INT, true, false, 0, 0, updater);  //occurence/s
  add_parameter("mutator_is_periodic", BOOL, false, false, 0, 0, updater);    //time is a frequency
  add_parameter("mutator_in_patch", INT, true, false, 0, 0, updater); //in which patch to insert the mutation
  add_parameter("mutator_mutation_value", DBL, true, false, 0, 0, updater);     //size of the mutation
  add_parameter("mutator_mutation_number", INT, false, false, 0, 0, updater);//number of mutations inserted at each time step
  add_parameter("mutator_mutation_frequency", DBL, false, false, 0, 0, updater); //frequency of the mutation in the population

  //will need to ask for the sex and the age where mutations are inserted
  add_parameter("mutator_location_mode", STR, false, false, 0, 0, updater);   //'fix' 'random'
  add_parameter("mutator_insertion_mode", STR, false, false, 0, 0, updater);  //'fix' 'sweep'  
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Mutator::setParameters()
{
  if(!attach_trait(get_parameter("mutator_linked_trait")->getArg())) return false;
  
  _generations.clear();
  
  TMatrix tmp;
  
  if(_paramSet->isMatrix("mutator_at_generation") ) {
    
    if (_paramSet->isSet("mutator_is_periodic")) {
      warning("parameter \"mutator_is_periodic\" is set while \"mutator_at_generation\" contains multiple values, ignoring the former\n");
    }
    
    
    _paramSet->getMatrix("mutator_at_generation", &tmp);
    
    for(unsigned int i = 0; i < tmp.getNbCols(); i++)
      _generations.push_back((int)tmp.get(0, i));
    
  } else if ( _paramSet->isSet("mutator_is_periodic")) {
    
    unsigned int gen = (unsigned int)get_parameter_value("mutator_at_generation");
    
    unsigned int num_occurences = _popPtr->getGenerations() / gen;
    
    for (unsigned int i = 0, c_gen = gen; i < num_occurences; ++i) {
      _generations.push_back(c_gen);
      c_gen += gen;
    }
  } else {
    _generations.push_back((int)get_parameter_value("mutator_at_generation"));
  }
  
  _currentEvent = 0;
  
  
  
  _atLoci.clear();
  
  if(_paramSet->isMatrix("mutator_at_locus") ) {

    _paramSet->getMatrix("mutator_at_locus", &tmp);
    
    for(unsigned int i = 0; i < tmp.getNbCols(); i++)
      _atLoci.push_back(tmp.get(0, i) - 1);
    
  } else { 
    _atLoci.push_back(get_parameter_value("mutator_at_locus") - 1);
  }
  
  
  
  _mutation_value.clear();

  if(_paramSet->isMatrix("mutator_mutation_value") ) {
    
    _paramSet->getMatrix("mutator_mutation_value", &tmp);
    
    if (tmp.getNbCols() != _atLoci.size()) {
      return error("\"mutator_at_locus\" and \"mutator_mutation_value\" have different sizes, please correct this.\n");
    }
    
    for(unsigned int i = 0; i < tmp.getNbCols(); i++)
      _mutation_value.push_back(tmp.get(0, i));
    
  } else { 
    
    if (_atLoci.size() > 1) { //copy values for all loci
      for (unsigned int i = 0; i < _atLoci.size(); ++i) {
        _mutation_value.push_back(get_parameter_value("mutator_mutation_value"));
      }
    } else
      _mutation_value.push_back(get_parameter_value("mutator_mutation_value"));
  }
  
  
  
  
  if(get_parameter("mutator_mutation_number")->isSet())
    _inIndividual = (unsigned int)get_parameter_value("mutator_mutation_number");
  else
    _inIndividual = 1;
  
  
  
  
  _inPatch.clear();
  
  if (_paramSet->isMatrix("mutator_in_patch")) {
    
    _paramSet->getMatrix("mutator_in_patch", &tmp);
  
    for(unsigned int i = 0; i < tmp.getNbCols(); i++)
      _inPatch.push_back(tmp.get(0, i) - 1);

  } else _inPatch.push_back(get_parameter_value("mutator_in_patch") - 1);
  
  
  
  
  return true;
//  return updateParameters(); 
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Mutator::updateParameters()
{
  _insertionMode = get_parameter("mutator_insertion_mode")->getArg();
  
  TMatrix tmp;
  
  if (_paramSet->isSet("mutator_location_mode")) {
    string option = _paramSet->getArg("mutator_location_mode");
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// execute
// ----------------------------------------------------------------------------------------
void LCE_Mutator::execute ()
{
  if ( _popPtr->getCurrentGeneration() != _generations[_currentEvent] )  return;

  
  int* ind_array = new int[_inIndividual];
  
  //find individuals where to insert mutation
  Patch* patch = 0;
  Individual* ind = 0;
  
  for (unsigned int p=0; p < _inPatch.size(); ++p) {
    
    
    patch = _popPtr->getPatch(_inPatch[p]);
    
    
    if (_inIndividual > 0) {
      RAND::SampleSeq(0, patch->size(FEM, OFFSx), 1, _inIndividual, ind_array);
    } else {
      ind_array[0] = RAND::Uniform(patch->size(FEM, OFFSx));
    }
    
    
    for (unsigned int i=0; i < _inIndividual; ++i) {
      
      ind = patch->get(FEM, OFFSx, ind_array[i]);
      
      for (unsigned int j = 0; j < _atLoci.size() ; ++j) {
        ind->getTrait(_LCELinkedTraitIndex)->set_allele_value(_atLoci[j], RAND::RandBool(), _mutation_value[j]);
      }
      
    }
  }
  
  if( _currentEvent < _generations.size() - 1){
    _currentEvent++;
  }
  
  delete [] ind_array;
}

