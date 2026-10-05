/**
*
*  @file LCEbreed.cc
*  Nemo2
*
*   Copyright (C) 2006-2026 The Authors
*
*   This file is part of Nemo
*
*   Nemo is free software; you can redistribute it and/or modify
*   it under the terms of the GNU General Public License as published by
*   the Free Software Foundation; either version 3 of the License, or
*   (at your option) any later version.
*
*   Nemo is distributed in the hope that it will be useful,
*   but WITHOUT ANY WARRANTY; without even the implied warranty of
*   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*   GNU General Public License for more details.
*
*   You should have received a copy of the GNU General Public License
*   along with this program.  If not, see <https://www.gnu.org/licenses/>.
*
*  created on @date 07.07.2004
*
*  @author fred
*/
#include <deque>
#include "output.h"
#include "LCEbreed.h"
#include "individual.h"
#include "metapop.h"
#include "Uniform.h"
#include "simenv.h"
#include "tstring.h"
#include "tmatrix.h"

/* _/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/ */

//                             LCE_Breed_base/

// ----------------------------------------------------------------------------------------
// LCE_Breed_base
// ----------------------------------------------------------------------------------------
LCE_Breed_base::LCE_Breed_base ()
: LifeCycleEvent("", ""),
_mating_system(0), _mating_proportion(1), _mean_fecundity(), _sd_fecundity(0),
_do_inherit(0), _mating_males(0), _alpha_male(0),
//_growthRates(0),
MatingFuncPtr(0),
DoBreedFuncPtr(0), PopModelFuncPtr(0),
FecundityFuncPtr(0), CheckMatingConditionFuncPtr(0), GetOffsprgSex(0)

{
  ParamUpdater<LCE_Breed_base> * updater = new ParamUpdater<LCE_Breed_base> (&LCE_Breed_base::setMatingSystem);
  
  add_parameter("mating_system",INT,true,true,1,6, updater);
  add_parameter("mating_proportion",DBL,false,true,0,1,updater);
  add_parameter("mating_males",INT,false,false,0,0, updater);
  add_parameter("mating_isWrightFisher", BOOL, false, false, 0, 0, updater);

//  add_parameter("growth_model", INT, false, true, 1, 7, updater);
//  add_parameter("growth_rate", DBL, false, false, 0, 0, updater);
  
  updater = new ParamUpdater< LCE_Breed_base > (&LCE_Breed_base::setFecundity);
  add_parameter("mean_fecundity",DBL,false,false,0,0, updater);
  add_parameter("fecundity_dist_stdev",DBL,false,false,0,0, updater);
  add_parameter("fecundity_distribution",STR,false,false,0,0, updater);
  
  updater = new ParamUpdater< LCE_Breed_base > (&LCE_Breed_base::setSexRatio);
  add_parameter("sex_ratio_mode",STR,false,false,0,0, updater);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_base::setParameters ()
{
  return ( setMatingSystem() && setFecundity() && setSexRatio() );
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::setMatingSystem
// ----------------------------------------------------------------------------------------
bool LCE_Breed_base::setMatingSystem ()
{
  _mating_system = (int)this->get_parameter_value("mating_system");
  
  if(get_parameter("mating_proportion")->isSet())
    _mating_proportion = this->get_parameter_value("mating_proportion");
  else
    _mating_proportion = 1;
  
  if(_paramSet->isSet("mating_males"))
    _mating_males = (int)_paramSet->getValue("mating_males");
  else
    _mating_males = 1;
  
  //set the mating functions ptr:
  CheckMatingConditionFuncPtr = &LCE_Breed_base::checkNoSelfing;

  DoBreedFuncPtr = &LCE_Breed_base::breed;

  _do_inherit = true; //is true unless the mating system is cloning
  
  //by default, the population is not kept at constant size, ie not Wright-Fisher
  PopModelFuncPtr = &LCE_Breed_base::NonWrightFisherPopulation;

  if(get_parameter("mating_isWrightFisher")->isSet()) {

    // default case, changed for hermaphroditic populations
    PopModelFuncPtr = &LCE_Breed_base::WrightFisherPopulation_twoSex;

    // check if LCE aging is part of the life cycle and complain
    if( SIMenv::MainSim->get_LCE("aging")->get_parameter("aging")->isSet() )
      warning("the \"aging\" LCE is not compatible with \"mating_isWrightFisher\"\n\
>>>> \"aging\" will empty the population and may cause extinction!\n\
>>>> Remove \"aging\" form the life cycle if you want a Wright-Fisher population\n");

  } else {

    if( ! _paramSet->isSet("mean_fecundity") ) {

      // make sure this isn't called from breed_selection_disperse
      if(! SIMenv::MainSim->get_LCE("breed_selection_disperse")->get_parameter("breed_selection_disperse")->isSet())
        fatal("breed::parameter \"mean_fecundity\" must be set in non-Wright-Fisher populations.\n");

    }

  }

  // ----------- Set Mating System ---------------------------------------------

  // set pointers to the chosen mating functions, it will be used in execute()
  switch(_mating_system) {
    //random mating:
    case 1:
    {
      MatingFuncPtr = &LCE_Breed_base::RandomMating;
      break;
    }
    //polygyny:
    case 2:
    {
      if(_mating_proportion == 1)
        if(_mating_males == 1)
          MatingFuncPtr = &LCE_Breed_base::fullPolyginy;
        else
          MatingFuncPtr = &LCE_Breed_base::fullPolyginy_manyMales;
      else
        if(_mating_males == 1)
          MatingFuncPtr = &LCE_Breed_base::partialPolyginy;
        else
          MatingFuncPtr = &LCE_Breed_base::partialPolyginy_manyMales;
        
      CheckMatingConditionFuncPtr = &LCE_Breed_base::checkPolygyny;
      break;
    }
    //monogamy:
    case 3:
    {
      if(_mating_proportion == 1)
        MatingFuncPtr = &LCE_Breed_base::fullMonoginy;
      else 
        MatingFuncPtr = &LCE_Breed_base::partialMonoginy;
      
      break;
    }
    //selfing:
    case 4:
    {
      if(_mating_proportion == 1)
        MatingFuncPtr = &LCE_Breed_base::fullSelfing;
      else
        MatingFuncPtr = &LCE_Breed_base::partialSelfing;
      
      if(get_parameter("mating_isWrightFisher")->isSet()) {
        PopModelFuncPtr = &LCE_Breed_base::WrightFisherPopulation_hermaphrodites;
      }

      CheckMatingConditionFuncPtr = &LCE_Breed_base::checkSelfing;

      if(_popPtr->get_parameter("patch_capacity")->isSet()){

        warning("breed::\"mating_system 4\": number of females and males set from \"patch_capacity\"\n>>>>> It is better to use \"patch_nbfem ...\" and \"patch_nbmal 0\" to avoid adding males. \n");

      }

      break;
    }
    //cloning
    case 5:
    {
      if(_mating_proportion == 1)
        MatingFuncPtr = &LCE_Breed_base::fullSelfing;
      else
        MatingFuncPtr = &LCE_Breed_base::partialSelfing;
 
      if(get_parameter("mating_isWrightFisher")->isSet()) {
        PopModelFuncPtr = &LCE_Breed_base::WrightFisherPopulation_hermaphrodites;
      }

      CheckMatingConditionFuncPtr = &LCE_Breed_base::checkCloning;

      DoBreedFuncPtr = &LCE_Breed_base::breed_cloning;

      if(_popPtr->get_parameter("patch_capacity")->isSet()){

        warning("breed::\"mating_system 5\": number of females and males set from \"patch_capacity\"\n>>>>> It is better to use \"patch_nbfem ...\" and \"patch_nbmal 0\" to avoid adding males. \n");

      }

      break;
    }
    //random mating with hermaphrodites:
    case 6:
    {
      MatingFuncPtr = &LCE_Breed_base::random_hermaphrodite;
      if(get_parameter("mating_isWrightFisher")->isSet()) {
        PopModelFuncPtr = &LCE_Breed_base::WrightFisherPopulation_hermaphrodites;
      }

      CheckMatingConditionFuncPtr = &LCE_Breed_base::checkSelfing;

      if(_popPtr->get_parameter("patch_capacity")->isSet()){

        warning("breed::\"mating_system 6\": number of females and males set from \"patch_capacity\"\n>>>>> It is better to use \"patch_nbfem ...\" and \"patch_nbmal 0\" to avoid adding males. \n");

      }

      break;
    }
      
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::setSexRatio
// ----------------------------------------------------------------------------------------
bool LCE_Breed_base::setSexRatio ()
{
  // SEX-RATIO
  
  // by default, the gender is set randomly (Bernoulli trial)

  GetOffsprgSex = &LCE_Breed_base::getOffsprgSexRandom;

  // this can be changed to a fixed 1:1 male:female ratio
  if(get_parameter("sex_ratio_mode")->isSet()) {
    
    if(get_parameter("sex_ratio_mode")->getArg() == "fixed") {
  
      GetOffsprgSex = &LCE_Breed_base::getOffsprgSexFixed;
    
    } else if(get_parameter("sex_ratio_mode")->getArg() != "random") {
    
      return error("LCE breed: \"sex_ratio_mode\" parameter argument must be either \"fixed\" or \"random\".");
      
    }
    
  }

  // gender-setting function differs for selfing and cloning species
  // in those two cases, only one sex is modeled; females
    
    switch(_mating_system) {
      case 4: GetOffsprgSex = &LCE_Breed_base::getOffsprgSexSelfing;
        break;
      case 5: GetOffsprgSex = &LCE_Breed_base::getOffsprgSexCloning;
        break;
      case 6: GetOffsprgSex = &LCE_Breed_base::getOffsprgSexSelfing;
        break;
    }

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::setFecundity
// ----------------------------------------------------------------------------------------
bool LCE_Breed_base::setFecundity ()
{
  // FECUNDITY

  _mean_fecundity.reset(1,1,-1); // set it in the "unset" state with fecundity = -1
  
  if (get_parameter("mean_fecundity")->isMatrix()) {
    
    get_parameter("mean_fecundity")->getMatrix(&_mean_fecundity);
    
    if(_mean_fecundity.nrows() != 1) {
      return error("LCE breed: \"mean_fecundity\" accepts a single number or a single array with patch-specific values.\n");
    }
    
    if(_mean_fecundity.ncols() > _popPtr->getPatchNbr()) {
      return error("LCE breed: \"mean_fecundity\" accepts an array of max num patches in length.\n");
    }
    else if (_mean_fecundity.ncols() < _popPtr->getPatchNbr())
    {
      // recycle values provided in input until PtachNbr values are reached
      unsigned int npat = _mean_fecundity.ncols();
      
      TMatrix tmp(_mean_fecundity);
      
      _mean_fecundity.reset(1, _popPtr->getPatchNbr());
      
      for (unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
        _mean_fecundity.set(0, i, tmp.get(0 , i % npat));
      }
    }
  } else {
    //input parameter is not a matrix, copy value into the patch array:
    //mean fecundity will be set to -1 if parameter not set in input
    _mean_fecundity.reset(1, _popPtr->getPatchNbr(),get_parameter_value("mean_fecundity"));
  }

  
  // FECUNDITY DISTRIBUTION
  if(get_parameter("fecundity_distribution")->isSet()) {
    
    string dist = get_parameter("fecundity_distribution")->getArg();
    
    if( dist == "fixed" || dist == "fix" )
    
      FecundityFuncPtr = &LCE_Breed_base::getFixedFecundity;
    
    else if( dist == "poisson" )
      
      FecundityFuncPtr = &LCE_Breed_base::getPoissonFecundity;
    
    else if( dist == "normal" || dist == "lognormal" ) {

      if(get_parameter("fecundity_dist_stdev")->isSet())
      {
        _sd_fecundity = get_parameter_value("fecundity_dist_stdev");

      } else {

    	  return error("LCE breed: parameter \"fecundity_dist_stdev\" is missing for \"normal\" fecundity distribution\n");
      }

      if(dist == "normal")
        FecundityFuncPtr = &LCE_Breed_base::getGaussianFecundity;

      if(dist == "lognormal")
        FecundityFuncPtr = &LCE_Breed_base::getLogNormalFecundity;
      
    } else {
    	return error("LCE breed: unknown fecundity distribution parameter's argument!\n");
    }
  
  } else { //default distribution is Poisson:
    FecundityFuncPtr = &LCE_Breed_base::getPoissonFecundity;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::getOffsprgSexFixed
// ----------------------------------------------------------------------------------------
sex_t LCE_Breed_base::getOffsprgSexFixed  ()
{
  static bool sex = RAND::RandBool();
  sex ^= 1;
  return (sex_t)sex;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::makeOffspring
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_base::makeOffspring(Individual* ind)
{
  unsigned int cat = ind->getPedigreeClass();
  
  ind->getMother()->DidHaveABaby(cat);
  if(cat!=4) ind->getFather()->DidHaveABaby(cat);

  //the call to create will perform recombination and mutation
  return ind->create(doInheritance(), true);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::breed
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_base::breed(Individual* mother, Individual* father, unsigned int LocalPatch)
{
  return _popPtr->makeNewIndividual(mother, father, getOffsprgSex(), LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::breed_cloning
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_base::breed_cloning(Individual* mother, Individual* father, unsigned int LocalPatch)
{
  Individual *newind;
  
  if(mother == father) {
    newind = _popPtr->getNewIndividual();
    //cloning:
    (*newind) = (*mother); 
    
    newind->reset_counters();
    newind->setFather(NULL);
    newind->setFatherID(0);
    newind->setMother(mother);
    newind->setMotherID(mother->getID());
    newind->setIsSelfed(true);
    newind->setHome(LocalPatch);
    newind->setAge(0);
    _do_inherit = false;  
  } else {
    newind =  _popPtr->makeNewIndividual(mother, father, getOffsprgSex(), LocalPatch);
    _do_inherit = true;
  }
  
  return newind;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::NonWrightFisherPopulation
// ----------------------------------------------------------------------------------------
void LCE_Breed_base::NonWrightFisherPopulation ()
{
  Patch* patch;
  Individual* mother;
  Individual* father;
  Individual* NewOffsprg;
  unsigned int nbBaby;

#ifdef _DEBUG_
  message("LCE_Breed::execute::NonWrightFisherPopulation::mating system: %i; mean fecundity[0]: %f",
      _mating_system, _mean_fecundity.get(0,0));
#endif

  //because mean fecundity can be patch-specific, we have to check whether the patch number changed
  if (_mean_fecundity.ncols() != _popPtr->getPatchNbr()) LCE_Breed_base::setFecundity();

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
    if( !checkMatingCondition(patch) ) continue;
    
    for(unsigned int size = patch->size(FEM, ADLTx), indexOfMother = 0;
        indexOfMother < size;
        indexOfMother++)
    {
      mother = patch->get(FEM, ADLTx, indexOfMother);
      
      nbBaby = (unsigned int)mother->setFecundity( getFecundity(i) ) ; //allows for patch-specific fec
      //-----------------------------------------------------------------------
      while(nbBaby != 0) {
        
        father = this->getFatherPtr(patch, mother, indexOfMother);
        
        NewOffsprg = makeOffspring( do_breed(mother, father, i) );
        
        patch->add(NewOffsprg->getSex(), OFFSx, NewOffsprg);
        
        nbBaby--;
      }//_END__WHILE
      
    }
  }

#ifdef _DEBUG_
  message("done, new offsprg nb: %i \n",_popPtr->size( OFFSPRG ));
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::WrightFisherPopulation_twoSex
// ----------------------------------------------------------------------------------------
void LCE_Breed_base::WrightFisherPopulation_twoSex ()
{
  Patch* patch = 0;
  Individual* mother = 0;
  Individual* father = 0;
  Individual* NewOffsprg = 0;
  unsigned int indexOfMother = 0;
  unsigned int num_fem = 0, num_offsprg = 0;

#ifdef _DEBUG_
  message("LCE_Breed::execute::WrightFisherPopulation_twoSex::");
#endif

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {

    patch = _popPtr->getPatch(i);

    // no mating possible, the generation dies off without offspring
    if( !checkMatingCondition(patch) ) {
      patch->flush(ADLTx, _popPtr);
      continue;
    }

    // this is strictly for non-overlapping generations
    num_fem = patch->size(FEM, ADLTx);

    for(unsigned int s = 0; s < 2; ++s) {  //filling male and female offspring containers
      //-----------------------------------------------------------------------
      num_offsprg = patch->get_K(sex_t(s));

      // resize container if necessary, e.g. when carrying capacities change during a run
      // allows us to use set() instead of add(), to limit push-backs
      patch->resize(sex_t(s), OFFSx, num_offsprg);

      for(unsigned int c = 0; c < num_offsprg; ++c)
      {
        indexOfMother = RAND::Uniform(num_fem);

        mother = patch->get(FEM, ADLTx, indexOfMother );

        // choose the father depending on mating system
        father = this->getFatherPtr(patch, mother, indexOfMother);

        NewOffsprg = makeOffspring( do_breed(mother, father, i) );

        NewOffsprg->setSex(sex_t(s));

        patch->set(sex_t(s), OFFSx, c, NewOffsprg);
      }//END FOR ind
    } //END FOR sex

    // we do the generation change here directly
    // the adults are recycled in the current patch already, before breeding in the next patch
    // this keeps the number of individuals in memory close to N+K instead of 2N
    patch->flush(ADLTx, _popPtr);   //first move adults to recycling pool
    patch->move(FEM, OFFSx, ADLTx); //moves offspring to adult containers, resets offsprg size to 0
    patch->move(MAL, OFFSx, ADLTx);

  } //END FOR patch

#ifdef _DEBUG_
  message("done, new patch size: %i \n",_popPtr->size());
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::WrightFisherPopulation_hermaphrodites
// ----------------------------------------------------------------------------------------
void LCE_Breed_base::WrightFisherPopulation_hermaphrodites ()
{
  Patch* patch = 0;
  Individual* mother = 0;
  Individual* father = 0;
  Individual* NewOffsprg = 0;
  unsigned int indexOfMother = 0;
  unsigned int num_fem = 0, num_offsprg = 0;

#ifdef _DEBUG_
  message("LCE_Breed::execute::WrightFisherPopulation_hermaphrodites::");
#endif

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {

    patch = _popPtr->getPatch(i);

    // no mating possible, the generation dies off without offspring
    if( !checkMatingCondition(patch) ) {
      patch->flush(ADLTx, _popPtr);
      continue;
    }

    // this is strictly for non-overlapping generations
    num_fem = patch->size(FEM, ADLTx);

    //-----------------------------------------------------------------------
    // only one sex (female) is modeled, patch size is set by the female carrying capacity
    num_offsprg = patch->get_K(FEM);

    // resize container if necessary, e.g. when carrying capacities change during a run
    // allows us to use set() instead of add(), to limit push-backs
    patch->resize(FEM, OFFSx, num_offsprg);

    for(unsigned int c = 0; c < num_offsprg; ++c)
    {
      indexOfMother = RAND::Uniform(num_fem);

      mother = patch->get(FEM, ADLTx, indexOfMother );

      // choose the father depending on mating system (selfing, cloning, or random mating)
      father = this->getFatherPtr(patch, mother, indexOfMother);

      // do_breed() handles cloning
      NewOffsprg = makeOffspring( do_breed(mother, father, i) );

      NewOffsprg->setSex(FEM);

      patch->set(FEM, OFFSx, c, NewOffsprg);
    }//END FOR ind

    // we do the generation change here directly
    // flush both sexes, males possibly created at initialization do not reproduce
    patch->flush(ADLTx, _popPtr);   //first move adults to recycling pool
    patch->move(FEM, OFFSx, ADLTx); //moves offspring to adult containers, resets offsprg size to 0

  } //END FOR patch

#ifdef _DEBUG_
  message("done, new patch size: %i \n",_popPtr->size());
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::doAgingInWFpop
// ----------------------------------------------------------------------------------------
void LCE_Breed_base::doAgingInWFpop ()
{
  Patch* patch = 0;

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {

    patch = _popPtr->getPatch(i);

    if(patch->isEmpty()) {patch->set_isExtinct(true); continue;}

    // we do the generation change here directly
    patch->flush(ADLTx, _popPtr);   //first move adults to recycling pool
    patch->move(FEM, OFFSx, ADLTx); //moves offspring to adult containers, resets offsprg size to 0
    patch->move(MAL, OFFSx, ADLTx);
  }
}
// ----------------------------------------------------------------------------------------

//                             LCE_Breed

// ----------------------------------------------------------------------------------------
// LCE_Breed::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed::setParameters ( )
{
  return LCE_Breed_base::setParameters( );
}
// ----------------------------------------------------------------------------------------
// LCE_Breed::execute
// ----------------------------------------------------------------------------------------
void LCE_Breed::execute()
{
#ifdef _DEBUG_
  message("LCE_Breed::execute (Patch nb: %i offsprg nb: %i adlt nb: %i)\n"
          ,_popPtr->getPatchNbr(),_popPtr->size( OFFSPRG ),_popPtr->size( ADULTS ));
#endif

  if(_popPtr->size(OFFSPRG) != 0 && !isWrightFisher()) {
    warning("offspring containers not empty at time of breeding, flushing.\n");
    _popPtr->flush(OFFSx);
  }

  (this->* PopModelFuncPtr)(); // calls either 'NonWrightFisherPopulation' or 'WrightFisherPopulation'

}
// ----------------------------------------------------------------------------------------
// LCE_Breed::addAgeClass
// ----------------------------------------------------------------------------------------
age_t LCE_Breed::addAgeClass ( )
{
  age_t age = OFFSPRG;

  if(isWrightFisher()) age = NONE;

  return age;
}
// ----------------------------------------------------------------------------------------

//                             LCE_BreedAssortativeMating

// ----------------------------------------------------------------------------------------
// LCE_BreedAssortativeMating
// ----------------------------------------------------------------------------------------
LCE_BreedAssortativeMating::LCE_BreedAssortativeMating ( ) : LifeCycleEvent("breed_assortative",""),
    _assortative_value(0), _assortative_tolerance(0), assortative_value_with_tolerance(0),
    _assortative_predicate(0),_prop_non_assortative(0), MatingFuncPtr_base(0), AssortativeMatingFuncPtr(0)
{
  ParamUpdater<LCE_BreedAssortativeMating> * updater = new ParamUpdater<LCE_BreedAssortativeMating> (&LCE_BreedAssortativeMating::setParameters);

  add_parameter("breed_assortative_trait", STR, true, false, 0, 0, updater);     //the trait used for the assortment
  add_parameter("breed_assortative_tolerance", DBL, false, false, 0, 0, updater); //the threshold used for mating
  add_parameter("breed_assortative_condition", STR, false, false, 0, 0, updater); //the predicate used to test for assortment
  add_parameter("breed_assortative_value", DBL, false, false, 0, 0, updater); //the value matched by the difference b/n male and female

 // get_parameter("mating_system")->setIsRequired(false);

}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::setAssortativeMatingParams
// ----------------------------------------------------------------------------------------
bool LCE_BreedAssortativeMating::setParameters()
{
  if(!LCE_Breed_base::setParameters( )) return false;

  // trait link to query for the phenotypic value
  _LCELinkedTraitType = get_parameter("breed_assortative_trait")->getArg();
  _LCELinkedTraitIndex = _popPtr->getTraitIndex(_LCELinkedTraitType);

  if(_LCELinkedTraitIndex == -1)
    return error("assortative mating trait \"%s\" cannot be found in loaded traits\n",_LCELinkedTraitType.c_str());


  // value of trait difference b/n male and female to initiate mating, it is 0 by default
  if ( get_parameter("breed_assortative_value")->isSet() )
    _assortative_value = get_parameter_value("breed_assortative_value");
  else
    _assortative_value = 0;


  // tolerance value around the assortative value, it 0 by default
  if (get_parameter("breed_assortative_tolerance")->isSet()) {

    _assortative_tolerance = get_parameter_value("breed_assortative_tolerance");

  } else {

    _assortative_tolerance = 0;

  }

  assortative_value_with_tolerance = _assortative_value + _assortative_tolerance;

  string _assortative_test_condition;

  // predicate for the choice of mating
  if (get_parameter("breed_assortative_condition")->isSet()) {

    _assortative_test_condition = tstring::removeEnclosingChar(get_parameter("breed_assortative_condition")->getArg(), '"', '"', true) ;

    if(_assortative_test_condition == "==") {

      _assortative_predicate = std::equal_to<double>{};

    } else if (_assortative_test_condition == "!=") {

      _assortative_predicate = std::not_equal_to<double>{};

    } else if (_assortative_test_condition == ">") {

      _assortative_predicate = std::greater<double>{};

    } else if (_assortative_test_condition == "<") {

      _assortative_predicate = std::less<double>{};

    } else if (_assortative_test_condition == "<=") {

      _assortative_predicate = std::less_equal<double>{};

    } else if (_assortative_test_condition == ">=") {

      _assortative_predicate = std::greater_equal<double>{};

    } else
      return error("value for \"breed_assortative_condition\" could not be understood\n");

  } else {
    _assortative_predicate = std::equal_to<double>{};
  }

  if( get_parameter("mating_proportion")->isSet()) {
    // proportion of time mating is done at random
    _prop_non_assortative = get_parameter_value("mating_proportion");
  }
  else
    _prop_non_assortative = 0;

  // backup the mating function
  MatingFuncPtr_base = this->MatingFuncPtr;



  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::random_assortative
// ----------------------------------------------------------------------------------------
void LCE_BreedAssortativeMating::execute()
{
  Patch* patch;
  Individual* mother;
  Individual* father;
  Individual* NewOffsprg;
  deque<Individual*> randmales;
  unsigned int nbBaby;
  double fec, fec_factor;

#ifdef _DEBUG_
  message("LCE_BreedAssortativeMating::execute (Patch nb: %i offsprg nb: %i adlt nb: %i)\n"
          ,_popPtr->getPatchNbr(),_popPtr->size( OFFSPRG ),_popPtr->size( ADULTS ));
#endif

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {

    patch = _popPtr->getPatch(i);

    if( !checkMatingCondition(patch) ) continue;  // set to checkNoSelfing()

    randmales.clear();
    // randomize the males within the patch
    patch->getCopy(MAL, ADLTx, randmales);

    ScrambleContainer(randmales.size(), randmales);

    for(unsigned int size = patch->size(FEM, ADLTx), indexOfMother = 0;
        indexOfMother < size;
        indexOfMother++)
    {
      mother = patch->get(FEM, ADLTx, indexOfMother);

      nbBaby = (unsigned int)mother->setFecundity( fec ) ;

      if(nbBaby == 0) continue;  // skip this female

      // choose a male:
      if( RAND::Uniform() < _prop_non_assortative )
        father = non_assortative_mating(patch, mother, indexOfMother);
      else
        father = assortative_mating(randmales, mother, indexOfMother);

      if(father == NULL) continue; // move to the next female if mating wasn't possible

      for(unsigned int j = 0; j < nbBaby; ++j) {

        // LAMPREY SPECIFIC !!!
//       NewOffsprg = breed_lamprey(mother, father, i);
//
//        patch->add(NewOffsprg->getSex(), OFFSx, NewOffsprg);

      }
    }
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::random_assortative
// ----------------------------------------------------------------------------------------
Individual* LCE_BreedAssortativeMating::non_assortative_mating (Patch* patch, Individual* mother, unsigned int motherIndex)
{
  Individual* father = NULL;
  unsigned int cnt = 0;

  do {
    father = RandomMating(patch, mother, motherIndex);
    cnt++;
  } while( father->getTotMatings() != 0 && cnt < patch->size(MAL, ADLTx) );

  if(father->getTotMatings() != 0)
    return NULL;

  return father;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_base::random_assortative
// ----------------------------------------------------------------------------------------
Individual* LCE_BreedAssortativeMating::assortative_mating (deque<Individual*>& males, Individual* mother, unsigned int motherIndex)
{
  Individual* father = NULL;

  if(males.size() >= motherIndex+1)
    father = males[motherIndex];  // we model monogamy, the female mates with a single male, if they match
  else
    father = males[0]; // start from first males in the array if not enough males

  unsigned int cnt = 0;

//  cout<<" "<<motherIndex<<" - LCE_BreedAssortativeMating::assortative_mating\n";
  double fem_trait_value = ((double*)mother->getTraitValue(_LCELinkedTraitIndex))[0]; //works for quanti trait only
//  cout<<"     female trait value: "<<fem_trait_value<<endl;
  double mal_trait_value = ((double*)father->getTraitValue(_LCELinkedTraitIndex))[0];
//  cout<<"     male trait value: "<<mal_trait_value<<endl;

  bool match = testAssortativeMatingCouple(fem_trait_value, mal_trait_value);

//  cout<<"     trait match: "<<std::boolalpha<<match<<" || mated: "<<(father->getTotMatings() != 0)<<endl;

  // these are Lamprey-specific conditions for strictly monogamous couples.
  while( (!match || father->getTotMatings() != 0) && cnt < males.size())
  {
    // the male doesn't match or the male has already reproduced, we need to change it
    if(males.size() > motherIndex+1)
      motherIndex++;
    else
      motherIndex = 0; //restart from the beginning

    father = males[motherIndex];

    mal_trait_value = ((double*)father->getTraitValue(_LCELinkedTraitIndex))[0];

    match = testAssortativeMatingCouple(fem_trait_value, mal_trait_value);

    cnt++;
  }
//  cout<<"   + match trials: "<<cnt<< ";  father: "<<motherIndex <<"("<<father->getID()<<")"<<endl;
//  cout<<"     male trait value: "<<mal_trait_value<<endl;
//  cout<<"     trait match: "<<std::boolalpha<<match<<" || mated: "<<(father->getTotMatings() != 0)<<endl;
  if( !match || father->getTotMatings() != 0) {
//  cout<<"  @@ FAIL\n";
    return NULL;  // no more matching mating partner available
  }

  return father;
}
// ----------------------------------------------------------------------------------------
// LCE_BreedAssortativeMating::testAssortativeMatingCouple
// ----------------------------------------------------------------------------------------
bool LCE_BreedAssortativeMating::testAssortativeMatingCouple (const double female_trait_value, const double male_trait_value)
{
  // we test the difference between the male and female values
  // to match with the predicate, we take diff = male - female
  // predicate tells how the male value must be relative to the female value:
  // "<=": males must be smaller or equal to the female to mate,
  //       thus, male - female <= 0 to match.
  double diff = male_trait_value - female_trait_value;

  // by default the assortative value is 0 (diff b/n female and male phenotype)
  if(abs(diff) <= (_assortative_value + _assortative_tolerance))
    diff = _assortative_value;

  return _assortative_predicate( diff, _assortative_value );
}
// ----------------------------------------------------------------------------------------
// LCE_BreedAssortativeMating::ScrambleContainer
// ----------------------------------------------------------------------------------------
inline void LCE_BreedAssortativeMating::ScrambleContainer (const int length, deque<Individual*>& array)
{
  unsigned int size = length, pos, last = length - 1, num = length -1;
  Individual* el;

  // with stop after 2 elements are left
  // this algo allows swapping an element with itself, which is fine
  for (unsigned int i = 0; i < num; i++) {
    pos = RAND::Uniform(size);
    el = array[last];
    array[last] = array[pos];
    array[pos] = el;
    size--; last--;
  }

   assert(size == 1); //we stopped before swapping the last (first) element with itself
}
