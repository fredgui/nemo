/**
 *
 *  @file LCEcomposite.cc
 *  Nemo2
 *
 *   Copyright (C) 2006-2026 The Authors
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

#include "simenv.h"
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
LCE_Breed_Disperse::LCE_Breed_Disperse() : LifeCycleEvent("breed_disperse",""),_breed_disperse(0), _T0_exp_growth(0),
_dispersing_sex(FEM), _make_offspring(0), _get_numFemOffspring(0),_get_numMalOffspring(0),_get_patchFecundity(0)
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
  
  if(get_parameter("breed_disperse_colonizers")->isSet()) {
    if(get_parameter("breed_disperse_colonizers")->isMatrix()) {

      TMatrix tmp;

      get_parameter("breed_disperse_colonizers")->getMatrix(&tmp);

      if(tmp.nrows() > 2)
        return error("breed_disperse_colonizers::matrix should have at most two rows, one for each sex\n");

      if(tmp.ncols() > _npatch)
        return error("breed_disperse_colonizers::matrix or array can have at most as many columns (elements) as the number of patches\n");

      if(LCE_Breed_base::getMatingSystem() != 4
          && LCE_Breed_base::getMatingSystem() != 5
          && LCE_Breed_base::getMatingSystem() != 6) {

        // only for mating systems with two sexes

        _num_colonizers.reset(2, _npatch);

        _num_colonizers.copy_recycle(tmp);

      } else {
        // mating system has one sex only

        if(tmp.nrows() == 2)
          return error("breed_disperse_colonizers::argument is a matrix with 2 rows when an array is expected, check parameter or the mating system.\n");

        _num_colonizers.reset(1, _npatch);

        _num_colonizers.copy_recycle(tmp);
      }

    } else {

      if(LCE_Breed_base::getMatingSystem() != 4
          && LCE_Breed_base::getMatingSystem() != 5
          && LCE_Breed_base::getMatingSystem() != 6) {
        // set sex-specific values in each patch
        _num_colonizers.reset(2, _npatch, get_parameter_value("breed_disperse_colonizers"));

      } else {
        _num_colonizers.reset(1, _npatch, get_parameter_value("breed_disperse_colonizers"));
      }
    }

  } else {
    _num_colonizers.reset();

  }
  //some default settings, reset below depending on mating system
  _get_numFemOffspring = (_num_colonizers.length() == 0 ?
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
    
  } else { //default depends on mating system
    // males are the dispersing sex for random mating, female dispersal is always checked, male dispersal is optional
    if(this->getMatingSystem() == 1)
      _dispersing_sex = MAL;
    else // all others use females only, since monogamy and polygyny are not allowed here
      _dispersing_sex = FEM;
  }
  
  //check mating system:  
  unsigned int model = this->getMatingSystem();
  
  if(model == 2 || model == 3) {
  
    return error("Polygyny and Monogamy are not implemented within the breed_disperse LCE.\n");

  } else if(model == 1) { //promiscuity/random mating
    
    _make_offspring = &LCE_Breed_Disperse::mate_random;
    
    _get_numMalOffspring = (_num_colonizers.length() == 0 ?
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

  //growth rate ---------------------------------------------------------------

  _growthRates.reset();

  if ((model > 1 && model < 6) || model == 8) {
    
    if(!_paramSet->isSet("breed_disperse_growth_rate")) {
    
      return error("parameter \"breed_disperse_growth_rate\" needs to be set\n");

    }
    
    _growthRates.reset(1, _popPtr->getPatchNbr() );
    
    if(_paramSet->isMatrix("breed_disperse_growth_rate")) {
      
      TMatrix tmp;
      
      _paramSet->getMatrix("breed_disperse_growth_rate", &tmp);
      
      if(tmp.ncols() > _popPtr->getPatchNbr()){
        return error("breed_disperse_growth_rate::number of elements in array must be < or = to the number of patches.\n");
      }
      
      _growthRates.copy_recycle(tmp);
      
    } else { //not a matrix
      
      _growthRates.set_row(0, get_parameter_value("breed_disperse_growth_rate"));
      
    }
    
    if(model == 8) { //exponential growth
      // reset counters
      _N_at_T0.reset(1, _popPtr->getPatchNbr());
      _T0_exp_growth = _popPtr->getCurrentGeneration();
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
  
  // swap parents and offspring in WF populations
  if(isWrightFisher()) LCE_Breed_base::doAgingInWFpop();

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
  
//  cout << endl;

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
    if(patch->size(OFFSx) != 0) patch->flush(OFFSx, _popPtr);

    nfem = (this->* _get_numFemOffspring)(patch);
    nmal = (this->* _get_numMalOffspring)(patch);

//    cout << ">>> patch "<<i<<" (size="<<patch->size(ADULTS)<<") nfem = "<<nfem<<"; nmal = "<<nmal<<endl;
    // we want the catch the cases with empty (extinct) patches to avoid hanging time
    if(patch->size(FEM, ADLTx) == 0) {

      if(nfem) do_breed_disperse_in_empty_patch(FEM, patch, i, nfem);
      if(nmal) do_breed_disperse_in_empty_patch(MAL, patch, i, nmal);

    } else if (patch->size(MAL, ADLTx) == 0 && this->getMatingSystem() == 1) {

      if(nfem) do_breed_disperse_in_empty_patch(FEM, patch, i, nfem);
      if(nmal) do_breed_disperse_in_empty_patch(MAL, patch, i, nmal);

    } else {

      if(nfem) do_breed_disperse_in_patch(FEM, patch, i, nfem);
      if(nmal) do_breed_disperse_in_patch(MAL, patch, i, nmal);

    }
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::do_breed_disperse_in_patch
// ----------------------------------------------------------------------------------------
void LCE_Breed_Disperse::do_breed_disperse_in_patch (sex_t SEX, Patch* patch, unsigned int ID, unsigned int num_offsprg)
{
  Individual* newind;

  vector<double> disp_rate_connected_fem = LCE_Disperse_base::getConnectedRates(FEM, ID);
  vector<double> disp_rate_connected_mal = LCE_Disperse_base::getConnectedRates(MAL, ID);

  double disp_table_fem[disp_rate_connected_fem.size()];
  double disp_table_mal[disp_rate_connected_mal.size()];

  for(unsigned int i = 0; i < disp_rate_connected_fem.size(); ++i){
    disp_table_fem[i] = disp_rate_connected_fem[i];
  }

  for(unsigned int i = 0; i < disp_rate_connected_mal.size(); ++i){
    disp_table_mal[i] = disp_rate_connected_mal[i];
  }

  gsl_ran_discrete_t* gsltable_fem = gsl_ran_discrete_preproc(disp_rate_connected_fem.size(), disp_table_fem);
  gsl_ran_discrete_t* gsltable_mal = gsl_ran_discrete_preproc(disp_rate_connected_mal.size(), disp_table_mal);


  for(unsigned int j = 0; j < num_offsprg; j++) {

    newind = (this->*_make_offspring)(SEX, patch, ID, gsltable_fem, gsltable_mal);

    // it is possible that a null pointer is returned when connected patches are extinct and no migration is possible
    if(!newind) continue;

    patch->add(SEX, OFFSx, LCE_Breed_base::makeOffspring( newind ));

  }

  gsl_ran_discrete_free(gsltable_fem);
  gsl_ran_discrete_free(gsltable_mal);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::do_breed_disperse_in_empty_patch
// ----------------------------------------------------------------------------------------
void LCE_Breed_Disperse::do_breed_disperse_in_empty_patch (sex_t SEX, Patch* patch, unsigned int ID, unsigned int num_offsprg)
{
  Individual* newind;

//  cout<<"---- do_breed_disperse_in_empty_patch ----\n";
//
//  cout<<"         ---- patch "<<ID<<" ----\n";
  // check that the connected patches are not also empty
  vector<double> disp_rate_connected_fem = LCE_Disperse_base::getConnectedRates(FEM, ID);
  vector<double> disp_rate_connected_mal = LCE_Disperse_base::getConnectedRates(MAL, ID);

  // set local patch disp rate (philopatry) to zero, it is empty
//  disp_rate_connected_fem[0] = 0;
//  disp_rate_connected_mal[0] = 0;

  double disp_table_fem[disp_rate_connected_fem.size()];
  double disp_table_mal[disp_rate_connected_mal.size()];

  unsigned int size, c_size_fem = 0;
  vector< double > connected_patches = LCE_Disperse_base::getConnectedPatches(FEM, ID);

//  cout<<"\t - female dispersal:\n";
  // copy vector into table, and count size of connected patches
  for(unsigned int i = 0; i < disp_rate_connected_fem.size(); ++i){
    size = _popPtr->size(FEM, ADLTx, (unsigned int)connected_patches[i]);
    if( size )
      disp_table_fem[i] = disp_rate_connected_fem[i];
    else
      disp_table_fem[i] = 0;

//    cout<<"\t > "<<(unsigned int)connected_patches[i]<<": "
//        <<size<<" adlt female ("<<disp_table_fem[i]<<")"<<endl;

    c_size_fem += size;
  }

  /// "males" (dispersing sex matrix)
  unsigned int c_size_mal = 0;

  // use the dispersal matrices for the dispersing sex
  connected_patches = LCE_Disperse_base::getConnectedPatches(_dispersing_sex, ID);

//  cout<<"\t - male dispersal:\n";
  // the sex patch size to check depends on the mating system; male for random mating, fem otherwise
  sex_t sex2check = (this->getMatingSystem() == 1 ? MAL : FEM);

  for(unsigned int i = 0; i < disp_rate_connected_mal.size(); ++i){
    size = _popPtr->size(sex2check, ADLTx, (unsigned int)connected_patches[i]);

    if(size)
      disp_table_mal[i] = disp_rate_connected_mal[i];
    else
      disp_table_mal[i] = 0;

//    cout<<"\t > "<<(unsigned int)connected_patches[i]<<": "
//        <<size<<" adlt "<<(sex2check == MAL? "male" :"female")
//        <<"("<<disp_table_mal[i]<<")"<<endl;

    c_size_mal += size;
  }

//  cout<<"\t - size of connected patch; fem = "<<c_size_fem<<", mal = "<<c_size_mal<<endl;
  // no reproduction can happen if all connected patches are empty as well
  if( c_size_fem == 0 ) return;

  // check for the dispersing sex, which is male under random mating
  if( c_size_mal == 0 ) return;

  // these allocations are costly but there isn't an easy workaround when the number of connected patches varies dynamically
  gsl_ran_discrete_t* gsltable_fem = gsl_ran_discrete_preproc(disp_rate_connected_fem.size(), disp_table_fem);
  gsl_ran_discrete_t* gsltable_mal = gsl_ran_discrete_preproc(disp_rate_connected_mal.size(), disp_table_mal);

//  cout<<"\t  generating "<<num_offsprg<<" offspring:  ";
  for(unsigned int j = 0; j < num_offsprg; j++) {

    newind = (this->*_make_offspring)(SEX, patch, ID, gsltable_fem, gsltable_mal);

    // it is possible that a null pointer is returned when patches are extinct and no migration is possible
    if(!newind) continue;

//    cout<<j+1<<" ";

    patch->add(SEX, OFFSx, LCE_Breed_base::makeOffspring( newind ));
    patch->nbKolonisers++;

  }

//  cout<< "\n\t - num colonizers: "<<patch->nbKolonisers<<endl;

  gsl_ran_discrete_free(gsltable_fem);
  gsl_ran_discrete_free(gsltable_mal);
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
//  static unsigned int t0 = 0;
  unsigned int idx = patch->getID();
  unsigned int cGen = _popPtr->getCurrentGeneration();
  unsigned int nGen;
  unsigned int N;

//  if(t0 == 0) { //mark starting generation of growth model, when first call (in first patch)
//    t0 = cGen; //cGen can be zero
//  }

  if(_T0_exp_growth == cGen) { // that means we have just (re)set t0
    _N_at_T0.set(0, idx, patch->size(SEX, ADULTS)); //record initial patch size
  }

  // patch grows until K; a growth rate of 0 is interpreted as exponential growth is off
  if(patch->size(SEX, ADULTS) < patch->get_K(SEX) && _growthRates.get(0,idx) != 0) {

    nGen = cGen - _T0_exp_growth + 1; //we're calculating the size at time = t+1

    N = _N_at_T0.get(0, idx)*exp(_growthRates.get(0,idx)*nGen);

  } else {
    N = patch->get_K(SEX);
  }

  return N;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_random
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_random(sex_t SEX, Patch *patch, unsigned int LocalPatch,
    gsl_ran_discrete_t* rate_fem, gsl_ran_discrete_t* rate_mal)
{
  Individual* p1 = get_parent(FEM, FEM, patch, LocalPatch, rate_fem);
  Individual* p2 = get_parent(MAL, MAL, patch, LocalPatch, rate_mal);

  if(! (p1 && p2)) return NULL;

  return _popPtr->makeNewIndividual(p1, p2, SEX, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_random_hermaphrodite
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_random_hermaphrodite(sex_t SEX, Patch *patch,
    unsigned int LocalPatch, gsl_ran_discrete_t* rate_fem, gsl_ran_discrete_t* rate_mal)
{
  Individual* p1 = get_parent(FEM, FEM, patch, LocalPatch, rate_fem);
  Individual* p2 = get_parent(FEM, _dispersing_sex, patch, LocalPatch,
                                (_dispersing_sex == MAL ? rate_mal : rate_fem));

  if(! (p1 && p2)) return NULL;

  return _popPtr->makeNewIndividual(p1, p2, FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_selfing
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_selfing(sex_t SEX, Patch *patch, unsigned int LocalPatch,
    gsl_ran_discrete_t* rate_fem, gsl_ran_discrete_t* rate_mal)
{
  Individual *mom, *dad;
  //  cout << "--- choosing mum in patch "<<LocalPatch<<" ("<<patch->size(FEM, ADLTx)<<")\n";
  mom = get_parent(FEM, FEM, patch, LocalPatch, rate_fem);
  
  //  cout << "--- choosing dad \n";
  
  if( RAND::Uniform() > this->getMatingProportion() ) {
    //random mating
    do{
      dad = get_parent(FEM, _dispersing_sex, patch, LocalPatch,
          (_dispersing_sex == MAL ? rate_mal : rate_fem));
    }while(dad == mom && _popPtr->getPatchNbr() != 1 && patch->size(FEM, ADLTx) > 1);
  } else
    dad = mom;
  
  //  cout << "--- make offspring by crossing "<<mom->getID()<<" with "<<dad->getID()<<endl;
  
  if(! (mom && dad)) return NULL;
  
  return _popPtr->makeNewIndividual(mom, dad, FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_full_selfing
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_full_selfing(sex_t SEX, Patch *patch, unsigned int LocalPatch,
    gsl_ran_discrete_t* rate_fem, gsl_ran_discrete_t* rate_mal)
{
  Individual *mom = get_parent(FEM, FEM, patch, LocalPatch, rate_fem);

  if(!mom) return NULL;
  
  return _popPtr->makeNewIndividual(mom, mom, FEM, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::mate_cloning
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::mate_cloning(sex_t SEX, Patch *patch, unsigned int LocalPatch,
    gsl_ran_discrete_t* rate_fem, gsl_ran_discrete_t* rate_mal)
{
  Individual *mom = get_parent(FEM, FEM, patch, LocalPatch, rate_fem);

  if(!mom) return NULL;

  return LCE_Breed_base::breed_cloning(mom, mom, LocalPatch);
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Disperse::get_parent
// ----------------------------------------------------------------------------------------
Individual* LCE_Breed_Disperse::get_parent(sex_t SEX, sex_t DispSex, Patch *local_patch,
    unsigned int LocalPatch, gsl_ran_discrete_t* rates)
{
  unsigned int SourcePatch = 0;
  Patch* src_patch;

  //first check if individuals are available in other patches:
  if(local_patch->size(SEX, ADLTx) == _popPtr->size(SEX, ADLTx)) {
    
    //other patches are empty, force philopatry:
    SourcePatch = LocalPatch;
    src_patch = local_patch;
    
  } else  {

    // find immigrants from the connected patches

    unsigned int index;

    do {

      index = getMigrationIndexGSLdiscrete(rates);

      SourcePatch = LCE_Disperse_base::getReducedDispersalPatchID(DispSex, LocalPatch, index);

      src_patch = _popPtr->getPatchPtr(SourcePatch);  // checked version of getPatch, safe to use if SourcePatch if outside range

    } while (src_patch->size( SEX, ADLTx ) == 0);

  }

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
    _base_fitness = 0.01;
  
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

  // swap parents and offspring in WF populations
  if(LCE_Breed_base::isWrightFisher()) LCE_Breed_base::doAgingInWFpop();
  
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
  
  //-----------------------------------------------------------------------------
  // mean fitness may be too close or == zero because selection is too strong or mean phenotype is too far from optimum
  // this is a problem in starting populations
  if( _popPtr->getCurrentGeneration() == 1 && getMeanFitness(ADLTx) < 1e-08 && _popPtr->size(ADLTx) != 0) {
    warning("The mean adult fitness in the initial generation is too close to zero, the simulation may hang indefinitely!");
    warning("The breed_selection_disperse LCE will stall with zero fitness among reproducers.\n\
             Please check the parameter values of your trait(s) under selection:\n\
             e.g. check the initial trait and allelic values or initial allele \n\
                  frequencies, and the selection parameters.\n");
    abort();
  }
  //-----------------------------------------------------------------------------

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
    if(patch->size(OFFSx) != 0) patch->flush(OFFSx, _popPtr);

    // compute per-patch scaling factor (needed by linear selection to set mean trait values)
    (this->*_setScalingFactor)(ADLTx, i);

    _mean_fitness = getMeanPatchFitness(ADLTx, i);

    // catch the case of zero fitness in a population with one patch during a run
    if( _mean_fitness == 0 && _popPtr->size(ADLTx) != 0 && _popPtr->getPatchNbr() == 1) {
      warning("The mean adult fitness in patch %i is zero! The simulation may hang indefinitely", i+1);
      warning("The breed_selection_disperse LCE will stall with zero\n\
                  fitness among reproducers. Please check the parameter values\n\
                  of your trait(s) under selection:\n\
                  e.g. check the change in local optimum, allele frequencies,\n\
                  or selection parameters.\n");
      abort();
    }

    //@TODO breed_selection_disperse fix override of fitness scaling_factor set for linear selection
    if(_mean_fitness != 0) {

      if(_mean_fitness < _base_fitness) {
        warning("breed_selection_disperse::mean fitness is below the minimum fitness threshold set to %f, I'm resetting the fitness scaling factor to %f",
            _base_fitness, _base_fitness/_mean_fitness);
        _scaling_factor = _base_fitness/_mean_fitness;

      } else
        _scaling_factor = 1;
    }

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

//  cout<<"---- LCE_Breed_Selection_Disperse::do_breed ----\n";
//
//   cout<<"         ---- patch "<<patchID<<" ----\n";
//
//   if(patch->size(SEX, ADLTx) == 0)
//     cout<<"         @@@@@ EXTINCTION PATCH @@@@@\n";

  vector<double> disp_rate_connected_fem = LCE_Disperse_base::getConnectedRates(FEM, patchID);
  vector<double> disp_rate_connected_mal = LCE_Disperse_base::getConnectedRates(MAL, patchID);

  double disp_table_fem[disp_rate_connected_fem.size()];
  double disp_table_mal[disp_rate_connected_mal.size()];

  /// females
  // check that the connected patches are not empty
  unsigned int csize, c_size_fem = 0;
  vector< double > connected_patches = LCE_Disperse_base::getConnectedPatches(FEM, patchID);

  // set p(mother is local) = 0 if local patch is empty of females
//  if(patch->size(FEM, ADLTx) == 0) {
//    disp_rate_connected_fem[0] = 0;
//  }

//   cout<<"\t - female dispersal:\n";

  for(unsigned int i = 0; i < disp_rate_connected_fem.size(); ++i){

    csize = _popPtr->size(FEM, ADLTx, (unsigned int)connected_patches[i]);

    if(csize)
      disp_table_fem[i] = disp_rate_connected_fem[i];
    else
      disp_table_fem[i] = 0;

//    cout<<"\t > "<<(unsigned int)connected_patches[i]<<": "
//        <<csize<<" adlt female ("<<disp_table_fem[i]<<")"<<endl;

    c_size_fem += csize;
  }

  // no reproduction can happen if local and all connected patches are empty
  if( c_size_fem == 0 ) return;

  /// males
  unsigned int c_size_mal = 0;

  // use the dispersal matrices for the dispersing sex
  connected_patches = LCE_Disperse_base::getConnectedPatches(_dispersing_sex, patchID);

  // the sex patch size to check depends on the mating system; male for random mating, fem otherwise
  sex_t sex2check = (this->getMatingSystem() == 1 ? MAL : FEM);

//  cout<<"\t - male dispersal:\n";

  for(unsigned int i = 0; i < disp_rate_connected_mal.size(); ++i){
    csize = _popPtr->size(sex2check, ADLTx, (unsigned int)connected_patches[i]);

    if(csize)
      disp_table_mal[i] = disp_rate_connected_mal[i];
    else
      disp_table_mal[i] = 0;

//    cout<<"\t > "<<(unsigned int)connected_patches[i]<<": "
//        <<csize<<" adlt "<<(sex2check == MAL? "male" :"female")
//        <<" ("<<disp_table_mal[i]<<")"<<endl;

    c_size_mal += csize;
  }

  // same about males,
  // or females in connected patches following the male dispersal matrix in case of hermaphroditism and differentiated dispersal
  if( c_size_mal == 0 ) return;

//  cout<<"\t - size of connected patch; fem = "<<c_size_fem<<", mal = "<<c_size_mal<<endl;

  gsl_ran_discrete_t* gsltable_fem = gsl_ran_discrete_preproc(disp_rate_connected_fem.size(), disp_table_fem);
  gsl_ran_discrete_t* gsltable_mal = gsl_ran_discrete_preproc(disp_rate_connected_mal.size(), disp_table_mal);

//  cout<<"\t  generating "<<size<<" offspring\n ";

  for(unsigned int j = 0, viab_count; j < size; j++) {
        viab_count = (*counter);
    do{

      // 1. choose the parents and create the offspring object (by recycling)
      new_ind = (this->*_make_offspring)(SEX, patch, patchID, gsltable_fem, gsltable_mal);

      if(new_ind) {
      // 2. compute inheritance of the traits and survival of the offspring
        new_ind = makeOffspringWithSelection(new_ind , patchID);
        (*counter)++;
      }

      viab_count++;

      if( viab_count - (*counter) > 100) {
        warning("it took more than %i trials to get a fit offspring.",viab_count - (*counter));
      }

    } while (new_ind == NULL);
    
    patch->add(SEX, OFFSx, new_ind);
    if(patch->size(ADLTx) == 0) patch->nbKolonisers++;
  }

//  cout << "done\n";

  gsl_ran_discrete_free(gsltable_fem);
  gsl_ran_discrete_free(gsltable_mal);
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
 a random mating system: models 1 (2-sex random mating) or 6 (1-sex random mating)\n");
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

  // compute per-patch scaling factor (needed by linear selection to set mean trait values)
  (this->*_setScalingFactor)(ADLTx, patchID);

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

  (this->*_setScalingFactor)(ADLTx, patchID); // @TODO fitness cached when computing fitness scaling factor?

  for(unsigned int size = patch->size(FEM, ADLTx), indexOfMother = 0;
      indexOfMother < size;
      indexOfMother++) {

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
  unsigned int size_offspring;

  // compute per-patch scaling factor (needed by linear selection to set mean trait values)
  (this->*_setScalingFactor)(ADLTx, patchID);

  gsl_ran_discrete_t* lookup_females = setReproScaledFitness_gsl(FEM, size_parent[FEM], patch);
  gsl_ran_discrete_t* lookup_males   = setReproScaledFitness_gsl(MAL, size_parent[MAL], patch);

  for(unsigned int s = 0; s < 2; ++s) {

    size_offspring = patch->get_K(sex_t(s));

    patch->resize(sex_t(s), OFFSx, size_offspring);

    //make offspring by pairing mothers and fathers

    for(unsigned int i = 0; i < size_offspring; ++i)
    {
      MotherPtr = patch->get(FEM, ADLTx, RAND::Discrete(lookup_females) ); // gsl_ran_discrete(RAND::r, lookup_females) );

      FatherPtr = patch->get(MAL, ADLTx, RAND::Discrete(lookup_males) ); // gsl_ran_discrete(RAND::r, lookup_males) );

      NewOffsprg = makeOffspring( do_breed(MotherPtr, FatherPtr, patchID) );

      NewOffsprg->setSex(sex_t(s));

      patch->set(sex_t(s), OFFSx, i, NewOffsprg);
    }//END FOR ind

  } //END FOR sex

  // we do the generation change here directly
  patch->flush(ADLTx, _popPtr);   //first move adults to recycling pool
  patch->move(FEM, OFFSx, ADLTx); //moves offspring to adult containers, resets offsprg size to 0
  patch->move(MAL, OFFSx, ADLTx);

  gsl_ran_discrete_free(lookup_males);
  gsl_ran_discrete_free(lookup_females);

}

// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::do_breed_selection_WrightFisher_1sex
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::do_breed_selection_WrightFisher_1sex (Patch* patch, unsigned int patchID,
    unsigned int *cntr)
{
  //WF pop with hermaphrodites
  Individual* FatherPtr = 0;
  Individual* MotherPtr = 0;
  Individual* NewOffsprg = 0;
  unsigned int size_parent = patch->size(FEM, ADLTx);
  unsigned int size_offspring;

  // compute per-patch scaling factor (needed by linear selection to set mean trait values)
  (this->*_setScalingFactor)(ADLTx, patchID);

  // FEMALE fitness

  gsl_ran_discrete_t* lookup_females = setReproScaledFitness_gsl(FEM, size_parent, patch);

  //filling female offspring container only
  //-----------------------------------------------------------------------
  size_offspring = patch->get_K(FEM);

  patch->resize(FEM, OFFSx, size_offspring);

  //make offspring by pairing mothers and fathers
  for(unsigned int i = 0; i < size_offspring; ++i)
  {
    MotherPtr = patch->get(FEM, ADLTx, RAND::Discrete(lookup_females) ); // gsl_ran_discrete(RAND::r, lookup_females) );

    FatherPtr = patch->get(FEM, ADLTx, RAND::Discrete(lookup_females) ); // gsl_ran_discrete(RAND::r, lookup_females) );

    NewOffsprg = makeOffspring( do_breed(MotherPtr, FatherPtr, patchID) );

    NewOffsprg->setSex(FEM);

    patch->set(FEM, OFFSx, i, NewOffsprg); // we use set() instead of add() for efficiency

  }//END FOR ind

  // we do the generation change here directly
  patch->flush(ADLTx, _popPtr);
  patch->move(FEM, OFFSx, ADLTx);

  gsl_ran_discrete_free(lookup_females);

}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::setReproScaledFitness_sum
// ----------------------------------------------------------------------------------------
void LCE_Breed_Selection::setReproScaledFitness_sum      (sex_t SEX, valarray< double > &survival, unsigned int numReproInd, Patch* patch)
{
  _scaling_factor = 1; //we want the raw fitness before re-scaling
  for(unsigned int i = 0; i < numReproInd; ++i) {
    survival[i] = getFitness(patch->get(SEX, ADLTx, i), patch->getID());
  }

  double sum = survival.sum();

  survival /= sum;

}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Selection::setReproScaledFitness_gsl
// ----------------------------------------------------------------------------------------
gsl_ran_discrete_t* LCE_Breed_Selection::setReproScaledFitness_gsl (sex_t SEX, unsigned int numReproInd, Patch* patch)
{
  _scaling_factor = 1; //we want the raw fitness before re-scaling

  double fitnessCache[numReproInd];

  for(unsigned int i = 0; i < numReproInd; ++i) {
    fitnessCache[i] = getFitness(patch->get(SEX, ADLTx, i), patch->getID());
    if(fitnessCache[i] < 0) fitnessCache[i] = 0; // clamp for gsl_ran_discrete
  }

  gsl_ran_discrete_t* table = gsl_ran_discrete_preproc(numReproInd, fitnessCache);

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
  bool not_survived = (RAND::Uniform() > fitness);
  
  if( not_survived ) {

    //this one dies
    _popPtr->recycle(ind);
    
    // update realized fecundity counters
    ind->getMother()->addMating(cat);
    if(cat!=4) ind->getFather()->addMating(cat);
    
    updateFitnessCounters(fitness, ind->getPedigreeClass(), !not_survived);

    return NULL;
    
  } else {
    //it survived, we'll return it

    ind->getMother()->DidHaveABaby(cat);
    if(cat!=4) ind->getFather()->DidHaveABaby(cat);
  }
  
  //compute inheritance and mutation of the traits not under selection:
  for(unsigned int i = 0; i < _nonSelectedTraitIndices.size(); i++)
      ind->createTrait(_nonSelectedTraitIndices[i], LCE_Breed_base::doInheritance(), true);
  
  updateFitnessCounters(fitness, ind->getPedigreeClass(), !not_survived);

  return ind;
}


