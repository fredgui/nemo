/**  $Id: LCEcomposite.cc,v 1.21 2018/09/12 12:37:49 fred Exp $
 *
 *  @file LCEcomposite.cc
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
 *  created on @date 09.10.2007
 *
 *  @author fred
 */

#include "LCEcomposite.h"
#include <vector>
#include <numeric>
#include <algorithm>
#include <functional>
#include <valarray>

// ------------------------------------------------------------------------------

//                             LCE_Breed_Disperse/

// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::LCE_Breed_Disperse
// ----------------------------------------------------------------------------------------
LCE_Breed_Disperse::LCE_Breed_Disperse() : LifeCycleEvent("breed_disperse",""),_breed_disperse(0),
_num_colonizers(0), _growthRates(0), _dispersing_sex(FEM), _make_offspring(0), _get_numFemOffspring(0),
_get_numMalOffspring(0),_get_patchFecundity(0)
{
  ParamUpdater<LCE_Breed_Disperse>* updater = new ParamUpdater<LCE_Breed_Disperse>(&LCE_Breed_Disperse::setParameters);
  
  LCE_Disperse_base::addParameters("breed_disperse", updater);
  
  add_parameter("breed_disperse_dispersing_sex", STR, false, false, 0, 0, updater);
  add_parameter("breed_disperse_colonizers", INT,false,false,0,0, updater);
  add_parameter("breed_disperse_growth_model", INT, false, true, 1, 8, updater);
  add_parameter("breed_disperse_growth_rate", DBL, false, false, 0, 0, updater);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Disperse::setParameters ()
{
  if(!LCE_Breed_base::setParameters()) return false;
  
  LCE_Disperse_base::set_isForward(false);
  
  if(!LCE_Disperse_base::setBaseParameters("breed_disperse")) return false;
  
  _num_colonizers = (int)get_parameter_value("breed_disperse_colonizers");
  
  //some default settings, reset below depending on mating system
  _get_numFemOffspring = (_num_colonizers == -1 ?
                          &LCE_Breed_Disperse::numFemOffspring : 
                          &LCE_Breed_Disperse::numFemOffspring_colonizers);
  _get_numMalOffspring = &LCE_Breed_Disperse::numMalOffspring_notrandom;
  
  if(get_parameter("breed_disperse_dispersing_sex")->isSet()) {
    
    if (get_parameter("breed_disperse_dispersing_sex")->getArg() == "female") {
      _dispersing_sex = FEM;
    } else if (get_parameter("breed_disperse_dispersing_sex")->getArg() == "male") {
      _dispersing_sex = MAL;
    } else {
      error("the \"breed_disperse_dispersing_sex\" parameter only takes \"female\" or \"male\" as argument\n");
    }
    
  } else { //default
    _dispersing_sex = FEM;
  }
  
  //check mating system:  
  unsigned int model = this->getMatingSystem();
  
  if(model == 2 || model == 3) {
  
    return error("Polygyny and Monogamy are not implemented within the breed_disperse LCE.\n");

  } else if(model == 1) { //promiscuity/random mating
    
    _make_offspring = &LCE_Breed_Disperse::mate_random;
    
    _get_numMalOffspring = (_num_colonizers == -1 ?
                            &LCE_Breed_Disperse::numMalOffspring_random : 
                            &LCE_Breed_Disperse::numMalOffspring_random_colonizers);
    
  } else if(model == 4) { //selfing
    
    if(this->getMatingProportion() != 1)
      _make_offspring = &LCE_Breed_Disperse::mate_selfing;
    else
      _make_offspring = &LCE_Breed_Disperse::mate_full_selfing;
  
  } else if(model == 5) { //cloning
  
    _make_offspring = &LCE_Breed_Disperse::mate_cloning;
  
  } else if(model == 6) { //random mating among hermaphrodites (selfing = 1/N)
   
    _make_offspring = &LCE_Breed_Disperse::mate_random_hermaphrodite;

  }
  
  //check dispersal model:
  model = this->getDispersalModel();
  
  if(model == 2) //propagule-pool island model
    _breed_disperse = &LCE_Breed_Disperse::do_breed_disperse_propagule;
  else
    _breed_disperse = &LCE_Breed_Disperse::do_breed_disperse;
  
  //growth model
  if(_paramSet->isSet("breed_disperse_growth_model"))
    model = get_parameter_value("breed_disperse_growth_model");
  else 
    model = 1;
  
  switch (model) {
    case 1:
      _get_patchFecundity = &LCE_Breed_Disperse::instantGrowth;
      break;
    case 2:
      _get_patchFecundity = &LCE_Breed_Disperse::logisticGrowth;
      break;
    case 3:
      _get_patchFecundity = &LCE_Breed_Disperse::stochasticLogisticGrowth;
      break;
    case 4:
      _get_patchFecundity = &LCE_Breed_Disperse::conditionalLogisticGrowth;
      break;
    case 5:
      _get_patchFecundity = &LCE_Breed_Disperse::conditionalStochasticLogisticGrowth;
      break;
    case 6:
      _get_patchFecundity = &LCE_Breed_Disperse::fixedFecundityGrowth;
      break;
    case 7:
      _get_patchFecundity = &LCE_Breed_Disperse::stochasticFecundityGrowth;
      break;
    case 8:
      _get_patchFecundity = &LCE_Breed_Disperse::exponentialGrowth;
      break;
    default:
      _get_patchFecundity = &LCE_Breed_Disperse::instantGrowth;
      break;
  }
  //mean fecundity
  if(_mean_fecundity.get(0,0) == -1) //wasn't set
    if(model > 3 && model < 8) //4 - 7: conditional logistic growth, fecundity growth
      return error("parameter \"mean_fecundity\" is needed with growth models 4 to 7 in LCE breed_disperse\n");

  //growth rate
  if ((model > 1 && model < 6) || model == 8) {
    
    if(!_paramSet->isSet("breed_disperse_growth_rate")) {
    
      return error("parameter \"breed_disperse_growth_rate\" needs to be set\n");

    }
    
    if(_growthRates) delete [] _growthRates;
    _growthRates = new double [ _popPtr->getPatchNbr() ];
    
    if(_paramSet->isMatrix("breed_disperse_growth_rate")) {
      
      TMatrix tmp;
      
      _paramSet->getMatrix("breed_disperse_growth_rate", &tmp);
      
      if(tmp.getNbCols() != _popPtr->getPatchNbr()){
        return error("matrix argument to \"breed_disperse_growth_rate\" has wrong number of elements,\
              must equal the number of patches.\n");
      }
      
      for (unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
        _growthRates[i] = tmp.get(0, i);
      }
      
      
    } else { //not a matrix
      
      _growthRates[0] = get_parameter_value("breed_disperse_growth_rate");
      
      for (unsigned int i = 1; i < _popPtr->getPatchNbr(); i++) {
        _growthRates[i] = _growthRates[0];
      }
    }
    
    if(model == 8) { //exponential growth
      _NatT0.reset(1, _popPtr->getPatchNbr());
    }
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::execute
// ----------------------------------------------------------------------------------------
void LCE_Breed_Disperse::execute()
{
#ifdef _DEBUG_
  message("LCE_Breed_Disperse::execute (Patch nb: %i offsprg nb: %i adlt nb: %i "
          ,_popPtr->getPatchNbr(), _popPtr->size( OFFSPRG ), _popPtr->size( ADULTS ));
#endif
  
  if(_npatch != _popPtr->getPatchNbr()) {
    _npatch = _popPtr->getPatchNbr();
    if(!updateDispMatrix()) fatal("bailing out\n");
  }
  
  LCE_Disperse_base::reset_counters();
  
  (this->*_breed_disperse)();
  
#ifdef _DEBUG_
  unsigned int a = 0, b = 0, c = 0;
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++){
    a += _popPtr->getPatch(i)->nbEmigrant;
    b += _popPtr->getPatch(i)->nbImigrant;
    c += _popPtr->getPatch(i)->nbPhilopat;
  }
  message("immigrate: %f, emigrants: %i, imigrants: %i)\n",(double)b/(b+c), a, b);
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::do_breed_disperse
// ----------------------------------------------------------------------------------------
void LCE_Breed_Disperse::do_breed_disperse()
{
  Patch* patch;
  unsigned int nfem, nmal;
  
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
    if(patch->size(OFFSx) != 0) patch->flush(OFFSx, _popPtr);
    
    nfem = (this->* _get_numFemOffspring)(patch);
    nmal = (this->* _get_numMalOffspring)(patch);
    
    for(unsigned int j = 0; j < nfem; j++) 
      patch->add(FEM, OFFSx, 
                 LCE_Breed_base::makeOffspring( (this->*_make_offspring)(FEM, patch, i) )
                 );
    
    //the colonizer counter must be set now, not in get_parent(),
    //otherwise colonizers will be counted twice, once per parent
    if(patch->size(ADULTS) == 0) patch->nbKolonisers += nfem;

    for(unsigned int j = 0; j < nmal; j++) 
      patch->add(MAL, OFFSx, 
                 LCE_Breed_base::makeOffspring( (this->*_make_offspring)(MAL, patch, i) )
                 );

    if(patch->size(ADULTS) == 0) patch->nbKolonisers += nmal;
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::do_breed_disperse_propagule
// ----------------------------------------------------------------------------------------
void LCE_Breed_Disperse::do_breed_disperse_propagule()
{
  this->setIsland_PropagulePool_Matrix();
  do_breed_disperse();
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::exponentialGrowth
// ----------------------------------------------------------------------------------------
unsigned int LCE_Breed_Disperse::exponentialGrowth (Patch* patch, sex_t SEX)
{
  static unsigned int t0 = 0;
  unsigned int idx = patch->getID();
  unsigned int cGen = _popPtr->getCurrentGeneration();
  unsigned int nGen;
  unsigned int N;

  if(t0 == 0) { //mark starting generation of growth model, when first call (in first patch)
    t0 = cGen; //cGen can be zero
  }

  if(t0 == cGen) { // that means we have just set t0, in some other patch probably
    _NatT0.set(0, idx, patch->size(SEX, ADULTS)); //record initial patch size
  }

  if(patch->size(SEX, ADULTS) < patch->get_K(SEX)) {

    nGen = cGen - t0 + 1; //we're calculating the size at time = t+1

    N = _NatT0.get(0, idx)*exp(_growthRates[idx]*nGen);

  } else {
    N = patch->get_K(SEX);
  }

  return N;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_random
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_random(sex_t SEX, Patch *patch, unsigned int LocalPatch)
{
  return _popPtr->makeNewIndividual(get_parent(FEM, FEM, patch, LocalPatch), 
                                    get_parent(MAL, MAL, patch, LocalPatch),
                                    SEX, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_random_hermaphrodite
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_random_hermaphrodite(sex_t SEX, Patch *patch,
                                                          unsigned int LocalPatch)
{
  return _popPtr->makeNewIndividual(get_parent(FEM, FEM, patch, LocalPatch), 
                                    get_parent(FEM, _dispersing_sex, patch, LocalPatch),
                                    FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_selfing
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_selfing(sex_t SEX, Patch *patch, unsigned int LocalPatch)
{
  Individual *mom, *dad;
  //  cout << "--- choosing mum in patch "<<LocalPatch<<" ("<<patch->size(FEM, ADLTx)<<")\n";
  mom = get_parent(FEM, FEM, patch, LocalPatch);
  
  //  cout << "--- choosing dad \n";
  
  if( RAND::Uniform() > this->getMatingProportion() ) {
    //random mating
    do{
      dad = get_parent(FEM, _dispersing_sex, patch, LocalPatch);
    }while(dad == mom && _popPtr->getPatchNbr() != 1 && patch->size(FEM,ADLTx) != 1);
  } else
    dad = mom;
  
  //  cout << "--- make offspring by crossing "<<mom->getID()<<" with "<<dad->getID()<<endl;
  
  
  return _popPtr->makeNewIndividual(mom, dad, FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_full_selfing
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_full_selfing(sex_t SEX, Patch *patch, unsigned int LocalPatch)
{
  Individual *mom = get_parent(FEM, FEM, patch, LocalPatch);
  
  return _popPtr->makeNewIndividual(mom, mom, FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_cloning
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_cloning(sex_t SEX, Patch *patch, unsigned int LocalPatch)
{
  Individual *mom = get_parent(FEM, FEM, patch, LocalPatch);
  return LCE_Breed_base::breed_cloning(mom, mom, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::get_parent
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::get_parent(sex_t SEX, sex_t DispSex, Patch *local_patch,
                                           unsigned int LocalPatch)
{
  unsigned int SourcePatch = 0;
  Patch* src_patch;
    
  //this algorithm does not check for the availability of migrants in connected patches
  //it may thus hang if all connected patches are empty
  //one work around is to impose a maximum number of trials before it abandons the search

  do {
    
    SourcePatch = LCE_Disperse_base::getMigrationPatchBackward(DispSex, LocalPatch);
    src_patch = _popPtr->getPatchPtr(SourcePatch);
    
    
  } while (src_patch->size( SEX, ADLTx ) == 0);
  //redraw if source patch is empty; we don't use DispSex because it may be different from the SEX we want (e.g. DispSex = mal for pollen dispersal with hermaphrodites where SEX = fem)
    
  //set migrant counters for the stats
  if(LocalPatch != SourcePatch) {
    src_patch->nbEmigrant++;
    
    if( local_patch->size(ADLTx) != 0 ) // only count immigrants, not colonizers
      local_patch->nbImigrant++;
    
  } else
    src_patch->nbPhilopat++;
  
  //return a pointer to an individual randomly chosen from the source patch:
  return src_patch->get(SEX, ADLTx, RAND::Uniform( src_patch->size( SEX, ADLTx ) ) );
}
// ------------------------------------------------------------------------------

//                     LCE_Breed_Selection_Disperse/

// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::LCE_Breed_Selection_Disperse
// ----------------------------------------------------------------------------------------
LCE_Breed_Selection_Disperse::LCE_Breed_Selection_Disperse()
:  LifeCycleEvent("breed_selection_disperse",""), _breed_selection_disperse(0)
{
  add_parameter("breed_selection_disperse_fitness_threshold", DBL, false, true, 0, 1, 
                new ParamUpdater<LCE_Breed_Selection_Disperse> (&LCE_Breed_Selection_Disperse::setParameters) );
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Selection_Disperse::setParameters()
{
  if(!LCE_Breed_Disperse::setParameters()) return false;
  if(!LCE_Selection_base::setParameters()) return false;
  if(!LCE_Breed_Selection::setNonSelectedTraitTable()) return false;
  
  if(get_parameter("breed_selection_disperse_fitness_threshold")->isSet())
    _base_fitness = get_parameter_value("breed_selection_disperse_fitness_threshold");
  else
    _base_fitness = 0.05;
  
  unsigned int model = this->getDispersalModel();
  if(model == 2)
    _breed_selection_disperse = &LCE_Breed_Selection_Disperse::breed_selection_disperse_propagule;
  else
    _breed_selection_disperse = &LCE_Breed_Selection_Disperse::breed_selection_disperse;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::loadStatServices
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection_Disperse::loadStatServices ( StatServices* loader )
{
  LCE_Selection_base::loadStatServices(loader);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::LCE_Breed_Selection_Disperse
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection_Disperse::execute()
{
  int ind_count = 0;
  
#ifdef _DEBUG_
  message("LCE_Breed_Selection_Disperse::execute (mean fitness(adlt): %f, fit scale: %f, offsprg nb: %i, adlt nb: %i, "
          ,getMeanFitness(ADLTx), _scaling_factor, _popPtr->size( OFFSPRG ), _popPtr->size( ADULTS ));
  fflush(stdout);
#endif
  
  //  _scaling_factor = (_mean_fitness >= _base_fitness ? 1 : _base_fitness/_mean_fitness);
  
  if(_npatch != _popPtr->getPatchNbr()) {
    _npatch = _popPtr->getPatchNbr();
    if(!updateDispMatrix()) fatal("LCE_Breed_Selection_Disperse::execute: bailing out\n");
  }
  
  LCE_Selection_base::resetCounters();  
  LCE_Disperse_base::reset_counters();

  // check if change in local optima for quantitative traits
  LCE_Selection_base::checkChangeLocalOptima();
  
  (this->*_breed_selection_disperse)(&ind_count);
  
  LCE_Selection_base::setMeans(ind_count);
  
#ifdef _DEBUG_
  unsigned int a = 0, b = 0, c = 0;
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++){
    a += _popPtr->getPatch(i)->nbEmigrant;
    b += _popPtr->getPatch(i)->nbImigrant;
    c += _popPtr->getPatch(i)->nbPhilopat;
  }
  message("immigrate: %f, emigrants: %i, imigrants: %i, mean fitness(offsprg): %f)\n",(double)b/(b+c), a, b, _mean_fitness);
#endif
}  
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::breed_selection_disperse
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection_Disperse::breed_selection_disperse (int* counter)
{
  Patch* patch;
  unsigned int nfem, nmal;
  unsigned int patchNbr = _popPtr->getPatchNbr();
  
  for(unsigned int i = 0; i < patchNbr; i++) {
    
    patch = _popPtr->getPatch(i);
    
    if(patch->size(OFFSx) != 0) patch->flush(OFFSx, _popPtr);
    
    _mean_fitness = getMeanPatchFitness(ADLTx, i);
//-----------------------------------------------------------------------------
    if(_mean_fitness == 0) {
      warning("The mean adult fitness in patch %i is zero!", i+1);
      warning("The breed_selection_disperse LCE will stall with zero\n\
              fitness among reproducers. Please check the parameter values\n\
              of your trait(s) under selection: e.g. check the initial trait\n\
              values or initial allele frequencies, and selection params.\n");
      abort();
    }
//-----------------------------------------------------------------------------

    _scaling_factor = (_mean_fitness >= _base_fitness ? 1 : _base_fitness/_mean_fitness);
    
    // determine how many male and female offspring we need to produce
    nfem = (this->* _get_numFemOffspring)(patch);
    nmal = (this->* _get_numMalOffspring)(patch);
    
    // perform breeding
    do_breed(FEM, nfem, counter, patch, i);
    do_breed(MAL, nmal, counter, patch, i);
    
  } 
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::do_breed
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection_Disperse::breed_selection_disperse_propagule (int* counter)
{
  this->setIsland_PropagulePool_Matrix();
  breed_selection_disperse(counter);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection_Disperse::do_breed
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection_Disperse::do_breed(sex_t SEX, unsigned int size, int* counter, Patch* patch,
                                            unsigned int patchID)
{
//    int viab_count;
  Individual *new_ind;
  for(unsigned int j = 0; j < size; j++) {
//        viab_count = (*counter);
    do{
      new_ind = makeOffspringWithSelection( (this->*_make_offspring)(SEX, patch, patchID), patchID);
      (*counter)++;
//            if((*counter) - viab_count > 500) {
//              warning("it took more than %i trials to get a fit offspring.",(*counter) - viab_count);
//            }
    } while (new_ind == NULL);
    
    patch->add(SEX, OFFSx, new_ind);
  }
}
/* _/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/ */

//                                 LCE_Breed_Selection

// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection
// ----------------------------------------------------------------------------------------
LCE_Breed_Selection::LCE_Breed_Selection ( ) : LifeCycleEvent("breed_selection",""), 
_breed_selection(0), _nb_trait(0)
{
  add_parameter("breed_selection_fecundity_fitness", BOOL, false, false, 0, 0, 0);
//  get_parameter("mean_fecundity")->setIsRequired(true); //don't set here or it will be inherited by breed_selection_disperse
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Selection::setParameters ( )
{
  if( !LCE_Breed_base::setParameters( ) ||  !LCE_Selection_base::setParameters( ) )
    return false;
  
  unsigned int mating_system = get_parameter_value("mating_system");

  if(get_parameter("mating_isWrightFisher")->isSet()) {

    if(mating_system == 1)

      _breed_selection = &LCE_Breed_Selection::do_breed_selection_WrightFisher_2sex;

    else if (mating_system == 6)
    
      _breed_selection = &LCE_Breed_Selection::do_breed_selection_WrightFisher_1sex;

    else {
      return error("breed_selection::the Wright-Fisher population model with selection can only be set with\
 a random mating system: models 1 (2 sex random mating) or 6 (1 sex random mating)\n");
    }
    
  } else {

    // check mating system and mating options:
    if(getMeanFecundity(0) <= 0)
      return error("breed_selection::parameter \"mean_fecundity\" is not set!\n");

    if(get_parameter("breed_selection_fecundity_fitness")->isSet()){

      _breed_selection = &LCE_Breed_Selection::do_breed_selection_FecFitness ;

    } else {
      _breed_selection = &LCE_Breed_Selection::do_breed_selection_OffSurvival ;
    }
  }

  return setNonSelectedTraitTable();
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::setNonSelectedTraitTable
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Selection::setNonSelectedTraitTable() {

  _nb_trait = _popPtr->getIndividualProtoype()->getTraitNumber();

  _nonSelectedTraitIndices.clear();

#ifdef _DEBUG_
  cout << "@@@@ " << _nb_trait - _TraitIndices.size()<< " trait(s) not under selection\n";
#endif

  if (_nb_trait > _TraitIndices.size()) { //means we have some traits not under selection

    for (unsigned int i = 0; i < _nb_trait; ++i) {
      //check which trait is not under selection and add its index into the vector
      if (find(_TraitIndices.begin(), _TraitIndices.end(), i) == _TraitIndices.end()) {
        _nonSelectedTraitIndices.push_back(i);
      }
    }

    if(_nonSelectedTraitIndices.size() != _nb_trait - _TraitIndices.size())
      return error("LCE_Breed_Selection::setParameters:: trait not under selection was not found at initialization\n");

  }

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::loadStatServices
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::loadStatServices ( StatServices* loader )
{
  LCE_Selection_base::loadStatServices(loader);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::breed
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::execute ()
{
  Patch* current_patch;
  unsigned int ind_count;
  
  if(_popPtr->size(OFFSPRG) != 0) {
    warning("offspring containers not empty at time of breeding, flushing.\n");
    _popPtr->flush(OFFSx);
  }
  
#ifdef _DEBUG_
  message("LCE_Breed_Selection::execute\n");
#endif
  
  _scaling_factor = 1;
  _mean_fitness = 0;
  ind_count = 0;
  
  LCE_Selection_base::resetCounters();
  
  // check if change in local optima for quantitative traits
   LCE_Selection_base::checkChangeLocalOptima();

  for(unsigned int home = 0; home < _popPtr->getPatchNbr(); home++) {
    
    current_patch = _popPtr->getPatch(home);
    
    if( !checkMatingCondition(current_patch) ) continue;
    
    (this->* _breed_selection) (current_patch, home, &ind_count);
    
  }//end_for home
  
  LCE_Selection_base::setMeans(ind_count);
  
#ifdef _DEBUG_
  message("   (offsprg nb: %i adults nb: %i, mean fitness: %f)\n",_popPtr->size(OFFSPRG),
          _popPtr->size(ADULTS), _mean_fitness);
#endif
  
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::do_breed_selection_OffSurvival
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::do_breed_selection_OffSurvival (Patch* patch, unsigned int patchID, unsigned int *cntr)
{
  unsigned int nbBaby;
  //double mean_fec;
  Individual* FatherPtr;
  Individual* MotherPtr;
  Individual* NewOffsprg;
  
  for(unsigned int size = patch->size(FEM, ADLTx), indexOfMother = 0;
      indexOfMother < size;
      indexOfMother++) {
    
    MotherPtr = patch->get(FEM, ADLTx, indexOfMother);
    
    nbBaby = (unsigned int)MotherPtr->setFecundity( getFecundity(patchID) );
    
    (*cntr) += nbBaby;
    //-----------------------------------------------------------------------
    while(nbBaby != 0) {
      
      FatherPtr = this->getFatherPtr(patch, MotherPtr, indexOfMother);
      
      NewOffsprg = makeOffspringWithSelection( LCE_Breed_base::do_breed(MotherPtr, FatherPtr, patchID), patchID );
      
      if(NewOffsprg != NULL)
        patch->add(NewOffsprg->getSex(), OFFSx, NewOffsprg);
      
      nbBaby--;
      
    }//_END__WHILE;
  }//end_for indexOfMother
  
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::do_breed_selection_OffSurvival
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::do_breed_selection_FecFitness (Patch* patch, unsigned int patchID, unsigned int *cntr)
{
  unsigned int nbBaby;
  //double mean_fec;
  Individual* FatherPtr;
  Individual* MotherPtr;
  Individual* NewOffsprg;
  unsigned int cat;

  for(unsigned int size = patch->size(FEM, ADLTx), indexOfMother = 0;
      indexOfMother < size;
      indexOfMother++) {
    
    (this->*_setScalingFactor)(ADLTx, patchID); //from within LCE_selection_base
    
    MotherPtr = patch->get(FEM, ADLTx, indexOfMother);
        
    nbBaby = (unsigned int)MotherPtr->setFecundity( getFecundity(getMeanFecundity(patchID)*
                                                                 getFitness(MotherPtr, patchID)) );
        
    (*cntr) += nbBaby;
    //-----------------------------------------------------------------------
    while(nbBaby != 0) {
      
      
      FatherPtr = this->getFatherPtr(patch, MotherPtr, indexOfMother);
      
      NewOffsprg = LCE_Breed_base::makeOffspring( LCE_Breed_base::do_breed(MotherPtr, FatherPtr, patchID) );
      
      patch->add(NewOffsprg->getSex(), OFFSx, NewOffsprg);
      
      nbBaby--;
      
      cat = NewOffsprg->getPedigreeClass();
      
      _fitness[cat] += getFitness(NewOffsprg, patchID);
      _ind_cntr[cat]++;
      _survival[cat]++;
      
    }//_END__WHILE;
  }//end_for indexOfMother
  
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::do_breed_selection_WrightFisher_2sex
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::do_breed_selection_WrightFisher_2sex (Patch* patch, unsigned int patchID,
    unsigned int *cntr)
{
  //double mean_fec;
  Individual* FatherPtr = 0;
  Individual* MotherPtr = 0;
  Individual* NewOffsprg = 0;
  unsigned int size_parent[2] = {patch->size(MAL, ADLTx), patch->size(FEM, ADLTx)};//[MAL=0,FEM=1]
//  unsigned int *offspring_count[2] = {NULL, NULL};
  unsigned int size_offspring;

  // FEMALE fitness;  FEM = 1
//  valarray< double > fitness_fem(0.0, size_parent[FEM]);
//  setReproScaledFitness_sum(FEM, fitness_fem, size_parent[FEM], patch); //normalized probabilities = relative fitness

  // MALES fitness;   Mal = 0
//  valarray< double > fitness_mal(0.0, size_parent[MAL]);
//  setReproScaledFitness_sum(MAL, fitness_mal, size_parent[MAL], patch);

  gsl_ran_discrete_t* lookup_females = setReproScaledFitness_gsl(FEM, size_parent[FEM], patch);
  gsl_ran_discrete_t* lookup_males = setReproScaledFitness_gsl(MAL, size_parent[MAL], patch);

  for(unsigned int s = 0; s < 2; ++s) {

    //filling male and female offspring containers
    //-----------------------------------------------------------------------
    size_offspring = patch->get_K(sex_t(s));

//    if(offspring_count[FEM]) delete [] offspring_count[FEM];
//
//    if(offspring_count[MAL]) delete [] offspring_count[MAL];
//
//    //stores the index of mother for each offspring
//    offspring_count[FEM] = new unsigned int [ size_offspring ];
//
//    //stores the index of father for each offspring
//    offspring_count[MAL] = new unsigned int [ size_offspring ];
//
//    //randomly draw each mother and each father proportionally to their fitness:
//
//    RAND::MultinomialOnNormalizedValarray_scrambleOut(size_parent[FEM], size_offspring, fitness_fem,
//        offspring_count[FEM]);
//
//    RAND::MultinomialOnNormalizedValarray_scrambleOut(size_parent[MAL], size_offspring, fitness_mal,
//        offspring_count[MAL]);

    //make offspring by paring mothers and fathers

    for(unsigned int i = 0; i < size_offspring; ++i)
    {
//      MotherPtr = patch->get(FEM, ADLTx, offspring_count[FEM][i] );
//
//      FatherPtr = patch->get(MAL, ADLTx, offspring_count[MAL][i] );

      MotherPtr = patch->get(FEM, ADLTx, gsl_ran_discrete(RAND::r, lookup_females) );

      FatherPtr = patch->get(MAL, ADLTx, gsl_ran_discrete(RAND::r, lookup_males) );

      NewOffsprg = makeOffspring( do_breed(MotherPtr, FatherPtr, patchID) );

      NewOffsprg->setSex(sex_t(s));

      patch->add(sex_t(s), OFFSx, NewOffsprg);
    }//END FOR ind
  } //END FOR sex

//  if(offspring_count[FEM])
//    delete [] offspring_count[FEM];
//
//  if(offspring_count[MAL])
//    delete [] offspring_count[MAL];

  gsl_ran_discrete_free(lookup_males);
  gsl_ran_discrete_free(lookup_females);

}

// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::do_breed_selection_WrightFisher_2sex
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::do_breed_selection_WrightFisher_1sex (Patch* patch, unsigned int patchID,
    unsigned int *cntr)
{
  //WF pop with hermaphrodites
  Individual* FatherPtr = 0;
  Individual* MotherPtr = 0;
  Individual* NewOffsprg = 0;
  unsigned int size_parent = patch->size(FEM, ADLTx);
  unsigned int *offspring_count[2] = {NULL, NULL};
  unsigned int size_offspring;

  // FEMALE fitness
  valarray< double > fitness_fem(0.0, size_parent);
  setReproScaledFitness_sum(FEM, fitness_fem, size_parent, patch); //normalized probabilities = relative fitness

    //filling female offspring container only
    //-----------------------------------------------------------------------
    size_offspring = patch->get_K(FEM);

    //stores the index of mother for each offspring
    offspring_count[FEM] = new unsigned int [ size_offspring ];

    //stores the index of "father" for each offspring
    offspring_count[MAL] = new unsigned int [ size_offspring ];

    //randomly draw each mother and each father proportionally to their fitness:

    RAND::MultinomialOnNormalizedValarray_scrambleOut(size_parent, size_offspring, fitness_fem,
        offspring_count[FEM]);
    // second draw for second gamete
    RAND::MultinomialOnNormalizedValarray_scrambleOut(size_parent, size_offspring, fitness_fem,
        offspring_count[MAL]);

    //make offspring by paring mothers and fathers

    for(unsigned int i = 0; i < size_offspring; ++i)
    {
      MotherPtr = patch->get(FEM, ADLTx, offspring_count[FEM][i] );

      FatherPtr = patch->get(FEM, ADLTx, offspring_count[MAL][i] ); //this is a female too!

      NewOffsprg = makeOffspring( do_breed(MotherPtr, FatherPtr, patchID) );

      NewOffsprg->setSex(FEM);

      patch->add(FEM, OFFSx, NewOffsprg);
    }//END FOR ind

  if(offspring_count[FEM])
    delete [] offspring_count[FEM];

  if(offspring_count[MAL])
    delete [] offspring_count[MAL];
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::setReproScaledFitness_sum
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::setReproScaledFitness_sum      (sex_t SEX, valarray< double > &survival, unsigned int numReproFem, Patch* patch)
{
  _scaling_factor = 1; //we want the raw fitness before re-scaling
  for(unsigned int i = 0; i < numReproFem; ++i) {
    survival[i] = getFitness(patch->get(SEX, ADLTx, i), patch->getID());
  }

  double sum = survival.sum();

  survival /= sum;

}

gsl_ran_discrete_t* LCE_Breed_Selection::setReproScaledFitness_gsl (sex_t SEX, unsigned int numReproInd, Patch* patch)
{
  _scaling_factor = 1; //we want the raw fitness before re-scaling

  double *fitnessCache = new double[numReproInd];

  for(unsigned int i = 0; i < numReproInd; ++i) {
    fitnessCache[i] = getFitness(patch->get(SEX, ADLTx, i), patch->getID());
  }

  gsl_ran_discrete_t* table = gsl_ran_discrete_preproc(numReproInd, fitnessCache);

  delete [] fitnessCache;

  return table;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::makeOffspringWithSelection
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Selection::makeOffspringWithSelection (Individual* ind,
                                                             unsigned int natalpatch)
{
  if(!ind->getMother() || !ind->getFather())
    fatal("found NULL parent ptr in offspring (LCE_Breed_Selection::makeOffspringWithSelection)\n");

  //do inheritance of the traits under selection:
  for(unsigned int i = 0; i < _TraitIndices.size(); ++i)
    ind->createTrait(_TraitIndices[i], LCE_Breed_base::doInheritance(), true);
  
  //check if the individual survives
  double fitness = getFitness(ind, natalpatch);
  unsigned int cat = ind->getPedigreeClass();
  
  _fitness[cat] += fitness;
  _ind_cntr[cat]++;
  
  if( RAND::Uniform() > fitness ) {
    //this one dies
    _popPtr->recycle(ind);
    
    ind->getMother()->addMating(cat);
    if(cat!=4) ind->getFather()->addMating(cat);
    
    return NULL;
    
  } else {
    //it survived, we'll return it
    
    //update counters
    _survival[cat]++;
    
    ind->getMother()->DidHaveABaby(cat);
    if(cat!=4) ind->getFather()->DidHaveABaby(cat);
  }
  
  //compute inheritance and mutation of the traits not under selection:
  for(unsigned int i = 0; i < _nonSelectedTraitIndices.size(); i++)
      ind->createTrait(_nonSelectedTraitIndices[i], LCE_Breed_base::doInheritance(), true);
  
  return ind;
}


