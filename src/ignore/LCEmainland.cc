/** $Id: LCEmainland.cc,v 1.7 2006/06/16 02:25:05 fguillaume Exp $
*
*  @file LCEmainland.cc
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
*  created on @date 30.12.2005
* 
*  @author fred
*/

#include <stdlib.h>
#include <string>
#include <iomanip>
#include <sstream>
#include <cmath>
#include "LCEmainland.h"
#include "metapop.h"
#include "individual.h"
#include "stathandler.cc"
#include "Uniform.h"
#include "ttquanti.h"
#include <gsl/gsl_blas.h>

using namespace std;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_Disperse_MainlandIsland ********

LCE_Disperse_MainlandIsland::~LCE_Disperse_MainlandIsland() 
{
   if(_selection_matrix != NULL) delete _selection_matrix;
   if(_gsl_selection_matrix != NULL) gsl_matrix_free( _gsl_selection_matrix );
   if(_diffs != NULL) gsl_vector_free(_diffs);
   if(_res1 != NULL) gsl_vector_free(_res1);
}
// ----------------------------------------------------------------------------------------
void LCE_Disperse_MainlandIsland::loadStatServices ( StatServices* loader )
{
  if(_stats == NULL) _stats = new LCE_MainlandIslandSH(this);
  loader->attach(_stats);
}
// ----------------------------------------------------------------------------------------
void LCE_Disperse_MainlandIsland::init(Metapop* popPtr)
{
  LifeCycleEvent::init(popPtr);
  
  _trait_nb = (dynamic_cast<TProtoQuanti*> (_popPtr->getTraitPrototype(_LCELinkedTraitType)) )->get_nb_traits();
  _immigr_rate = _paramSet->getValue("disperse_mainland_rate");
  _kfem = popPtr->getPatchKFem();
  _kmal = popPtr->getPatchKMal();
  
  _source_name = _paramSet->getArg("disperse_mainland_source");
  _source_replicates = _paramSet->isSet("disperse_mainland_source_replicates") ? 
    (unsigned int)_paramSet->getValue("disperse_mainland_source_replicates") : 0;
//  if(_source_replicates == 1) _source_replicates = 0;
  _source_replicate_digits = _paramSet->isSet("disperse_mainland_source_replicate_digits") ? 
    (unsigned int)_paramSet->getValue("disperse_mainland_source_replicate_digits") : 1;
  
  if(this->_popPtr->getPatchNbr() > 1) warning("more than one Patch in population with mainland dispersal!\n");
  
  _island_patch = this->_popPtr->getPatch(0);
  _local_optima = _island_patch->getLocalOptima();

  if(_selection_matrix == NULL) _selection_matrix = new TMatrix();
  _paramSet->getMatrix("disperse_mainland_selection_matrix",_selection_matrix);
  
  //inversing the matrix:
  _selection_matrix->inverse();
  
  if(_gsl_selection_matrix != NULL) gsl_matrix_free( _gsl_selection_matrix );
  _gsl_selection_matrix = gsl_matrix_alloc(_trait_nb,_trait_nb);
  _selection_matrix->get_gsl_matrix(_gsl_selection_matrix);
  
  //allocate the vectors used for the fitness function:
  if(_diffs != NULL) gsl_vector_free(_diffs);
  _diffs = gsl_vector_alloc(_trait_nb);
  
  if(_res1 != NULL) gsl_vector_free(_res1);
  _res1 = gsl_vector_alloc(_trait_nb);
  
  _max_fitness = 0;
  
//#ifdef _DEBUG_
//  message("LCE_Disperse_MainlandIsland::init: selection mat. w11=%.5f w22=%.5f w12=%.5f\n",_w11,_w22,_w12);
//#endif
}
// ----------------------------------------------------------------------------------------
void LCE_Disperse_MainlandIsland::execute( )
{
#ifdef _DEBUG_
  message("LCE_Disperse_MainlandIsland::execute\n");
#endif
  Individual *new_ind;
  register unsigned int ind_count = 0, viab_count = 0;
 
  if(_popPtr->getCurrentGeneration() == 1) loadMainland(_popPtr->getCurrentReplicate(), _popPtr->getReplicates());
  
  if(_island_patch->size(PDISPx) != 0) _island_patch->flush(PDISPx, this->_popPtr);
  
  _island_patch->reset_counters();  
//  _island_patch->assign(FEM, PDISPx, _kfem);
//  _island_patch->assign(MAL, PDISPx, _kmal);

  _mean_fitness = 0;
  _max_fitness = 0;
  _locals_fit = 0;
  _hybrid_fit = 0;
  _immigr_fit = 0;
  _nb_locals = 0;
  _nb_hybrids = 0;
  _nb_immigr = 0;
  _surv_hybrids = 0;
  _surv_locals = 0;
  _surv_immigr = 0;
  _scale = 1;
  
  for(unsigned int i = 0; i < _kfem; ++i) {
    
    viab_count = ind_count;
    do{
      new_ind = breed(FEM,_scale);
      ind_count++;
      if(ind_count - viab_count > 500) {
        _scale = 1.0 / _max_fitness;
        if(_scale * (_mean_fitness/ind_count) < 0.0001) _scale = 1 / (_mean_fitness/ind_count);
        //          cout<<" rescaled fitness by: "<<_scale<<" ("<<_mean_fitness/ind_count<<")";
      }
    }while(new_ind == NULL);
    _island_patch->add(FEM, PDISPx, new_ind);
}

  for(unsigned int i = 0; i < _kmal; ++i) {
    
    viab_count = ind_count;
    do{
      new_ind = breed(MAL,_scale);
      ind_count++;
      if(ind_count - viab_count > 500){
        _scale = 1.0 / _max_fitness;
        if(_scale * (_mean_fitness/ind_count) < 0.0001) _scale = 1 / (_mean_fitness/ind_count);
      }
    }while(new_ind == NULL);
    _island_patch->add(MAL, PDISPx, new_ind);
  }

  _mean_fitness /= ind_count;

//adults death:
  _island_patch->flush(ADLTx, this->_popPtr);
  
  //regulation:
  while(_island_patch->size(FEM, PDISPx) != 0)
    _island_patch->move(FEM, PDISPx, ADLTx, 0);
  
  while(_island_patch->size(MAL, PDISPx) != 0)
    _island_patch->move(MAL, PDISPx, ADLTx, 0);
    
  //set stats:
  _locals_fit /= _nb_locals;
  _hybrid_fit /= _nb_hybrids;
  _immigr_fit /= _nb_immigr;
  _OD1 = 1.0 - _hybrid_fit/_locals_fit;
  _OD2 = 1.0 - (_surv_hybrids/_nb_hybrids)/(_surv_locals/_nb_locals);
  _freq_hybrids = _surv_hybrids/(_kmal + _kfem);
  _freq_locals = _surv_locals/(_kmal + _kfem);
  _freq_immigr = _surv_immigr/(_kmal + _kfem);
  
  
#ifdef _DEBUG_
  message("LCE_MainlandIsland::execute: ind_count %i, fitness mean %f, max %f, scaled max %f, scale %f\n"
		  ,ind_count,_mean_fitness,_max_fitness,_max_fitness*_scale,_scale);
#endif    
}
// ----------------------------------------------------------------------------------------
Individual* LCE_Disperse_MainlandIsland::breed(sex_t sex, double scaling_factor)
{
//#ifdef _DEBUG_
//  message("LCE_Disperse_MainlandIsland::breed:");
//#endif
  Individual *mother, *father, *newind;
  bool fem_imm, mal_imm;
  
  if(RAND::Uniform() <= _immigr_rate) {
    fem_imm = true;
    _island_patch->nbImigrant++;
    mother = _source[RAND::Uniform(_srce_size)];
  } else {
    fem_imm = false;
    _island_patch->nbPhilopat++;
    mother = _island_patch->get(FEM, ADLTx, RAND::Uniform( _island_patch->size(FEM,ADLTx) ) );
  }
  
  if(RAND::Uniform() <= _immigr_rate) {
    mal_imm = true;
    _island_patch->nbImigrant++;
    father = _source[RAND::Uniform(_srce_size)];
  } else {
    mal_imm = false;
    _island_patch->nbPhilopat++;
    father = _island_patch->get(MAL, ADLTx, RAND::Uniform( _island_patch->size(MAL,ADLTx) ) );
  }
  //use the home tag as origin of parents tag: 0=one is resident, 1=both are immigrants
  newind = this->_popPtr->makeOffsprg(mother,father,sex,(mal_imm && fem_imm));

  //use the is_self tag as the hybrid tag (0=not hybrid, 1=is hybrid):
  newind->setIsSelfed(mal_imm ^ fem_imm);

  _fitness = getFitness(newind);
  
  _mean_fitness += _fitness;
  
  _max_fitness = _fitness > _max_fitness ? _fitness : _max_fitness;
  
  if(mal_imm ^ fem_imm) { //this is a hybrid
    _hybrid_fit += _fitness;
    _nb_hybrids++;
  } else if( !(mal_imm && fem_imm) ) { //this is a local
    _locals_fit += _fitness;
    _nb_locals++;
  } else {
    _immigr_fit += _fitness;
    _nb_immigr++;
  }
  
  //check survival:
  if( RAND::Uniform() > _fitness * scaling_factor ) {
    this->_popPtr->recycle(newind);
    newind = NULL;
  }
  //update counters
  if(newind != NULL) {
    if( (mal_imm ^ fem_imm) ) { 
      _surv_hybrids++;
    } else if( !(mal_imm && fem_imm) ) { 
      _surv_locals++;
    } else {
      _surv_immigr++; 
    }
  }
  //#ifdef _DEBUG_
//  message("offsprg fitness = %.5f\n",_fitness);
//#endif
  return newind;
}
// ----------------------------------------------------------------------------------------
double LCE_Disperse_MainlandIsland::getFitness(Individual* ind)
{
  double res2;
  double* phenot = (double*)ind->getTraitValue(_LCELinkedTraitIndex);
  
  for(unsigned int i = 0; i < _trait_nb; i++)
    gsl_vector_set(_diffs, i, phenot[i] - _local_optima[i]);

  //(diff)T * W * diff:  
  //right partial product:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix, _diffs, 0.0, _res1);
  //left product:
  gsl_blas_ddot(_diffs, _res1, &res2);

  return exp( -0.5 * res2 );
}
// ----------------------------------------------------------------------------------------
void LCE_Disperse_MainlandIsland::loadMainland (unsigned int c_repl, unsigned int repls)
{
  
    if(c_repl == 1 || //first replicate, we have to load the mainland
       _source_replicates >= repls || //load from a different source every replicate
       !((c_repl - 1) % (repls/_source_replicates)) ) //change source every _source_replicates-nth replicates
    {
      
      std::string filename;
      
      if(_source_replicates != 0) {
        //find the replicate string of the source file
        ostringstream rpl;
        rpl.fill('0');
        rpl.width(_source_replicate_digits);
        
        if(_source_replicates >= repls)
          rpl<< c_repl;
        else
          rpl<< ((c_repl-1) / (repls/_source_replicates)) + 1;
        
        filename = _source_name + "_" + rpl.str() + ".bin";
        
      } else {
        
        filename = _source_name;
        
      }
      
//      message("load mainland from %s\n",filename.c_str());
      if( !(_mainland = _loader.extractPop(filename, 0, _current_sim, _popPtr)) )
        fatal("LCE_Disperse_MainlandIsland::init::could not extract mainland from binary file \"%s\"\n", filename.c_str());
      
      _source.clear();
      //get a copy of all individuals' pointers
      _mainland->getAllIndividuals(ADLTx, _source, _source);
      
      if(_source.size() == 0)  _mainland->getAllIndividuals(OFFSx, _source, _source);
      if(_source.size() == 0) 
        fatal("LCE_Disperse_MainlandIsland:: mainland is empty \"%s\"\n", filename.c_str());
      
      _srce_size = _source.size();
      
      for(unsigned int i = 0; i < _srce_size; ++i)
        _source[i]->setTraitValue(_LCELinkedTraitIndex);
      
    } else //we don't have to load a new mainland
      return;
  
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_Mainland ********
LCE_Mainland::~LCE_Mainland() 
{
  if(_selection_matrix != NULL) delete _selection_matrix;
  if(_gsl_selection_matrix != NULL) gsl_matrix_free( _gsl_selection_matrix );
  if(_diffs != NULL) gsl_vector_free(_diffs);
  if(_res1 != NULL) gsl_vector_free(_res1);
}

// ----------------------------------------------------------------------------------------
void LCE_Mainland::loadStatServices ( StatServices* loader )
{
   if(_stats == NULL) _stats = new LCE_MainlandSH(this);
   loader->attach(_stats);
}
// ----------------------------------------------------------------------------------------
void LCE_Mainland::init(Metapop* popPtr)
{
  LifeCycleEvent::init(popPtr);
  
  _trait_nb = (dynamic_cast<TProtoQuanti*> (_popPtr->getTraitPrototype(_LCELinkedTraitType)) )->get_nb_traits();
  _kfem = popPtr->getPatchKFem();
  _kmal = popPtr->getPatchKMal();
  _thePatch = popPtr->getPatch(0);
  _local_optima = _thePatch->getLocalOptima();
  if(_local_optima == NULL)
    fatal("LCE_Mainland::init: no local optimum, \"patch_optima\" is not set properly!!!\n");
  
  if(_selection_matrix == NULL) _selection_matrix = new TMatrix();
  _paramSet->getMatrix("mainland_selection_matrix",_selection_matrix);
  
  //inversing the matrix:
  _selection_matrix->inverse();
  
  if(_gsl_selection_matrix != NULL) gsl_matrix_free( _gsl_selection_matrix );
  _gsl_selection_matrix = gsl_matrix_alloc(_trait_nb,_trait_nb);
  _selection_matrix->get_gsl_matrix(_gsl_selection_matrix);

  //allocate the vectors used for the fitness function:
  if(_diffs != NULL) gsl_vector_free(_diffs);
  _diffs = gsl_vector_alloc(_trait_nb);
  
  if(_res1 != NULL) gsl_vector_free(_res1);
  _res1 = gsl_vector_alloc(_trait_nb);

//#ifdef _DEBUG_
//  message("LCE_Mainland::init: selection mat. w11=%.5f w22=%.5f w12=%.5f\n",_w11,_w22,_w12);
//#endif
}
// ----------------------------------------------------------------------------------------
void LCE_Mainland::execute( )
{
#ifdef _DEBUG_
  message("LCE_Mainland::execute (Patch nb: %i offsprg nbr: %i adults nbr: %i)\n"
		  ,this->_popPtr->getPatchNbr(),(int)this->_popPtr->size( OFFSPRG ),(int)this->_popPtr->size( ADULTS ));
#endif
  Individual *new_ind;
  register unsigned int ind_count = 0;
  
  _thePatch->reset_counters();
//  _thePatch->_vPostdispFem.assign(_kfem, 0);
//  _thePatch->_vPostdispMal.assign(_kmal, 0);
  
  if(_thePatch->size(OFFSx) != 0) _thePatch->flush(OFFSPRG, this->_popPtr);
  
  _mean_fitness = 0;
  
  for(unsigned int i = 0; i < _kfem; ++i) {
    do{
      new_ind = breed(FEM);
      ind_count++;
    }while(new_ind == NULL);
    _thePatch->add(FEM, PDISPx, new_ind);
    _thePatch->nbPhilopat++;
  }
  
  for(unsigned int i = 0; i < _kmal; ++i) {
    do{
      new_ind = breed(MAL);
      ind_count++;
    }while(new_ind == NULL);
    _thePatch->add(MAL, PDISPx, new_ind);
    _thePatch->nbPhilopat++;
  }
  
  _mean_fitness /= ind_count;
  
  if(_thePatch->size(MAL,PDISPx) != _kmal)
    error("LCE_Disperse_MainlandIsland::execute::not right number of males after dispersal (%i)",_thePatch->size(MAL,PDISPx));
  if(_thePatch->size(FEM,PDISPx) != _kfem)
    error("LCE_Disperse_MainlandIsland::execute::not right number of  females after dispersal(%i)",_thePatch->size(FEM,PDISPx));
  
  //adults death:
  _thePatch->flush(ADULTS, this->_popPtr);
  
  //regulation:
  //_thePatch->_vFemales.assign(_kfem,0);
  while(_thePatch->size(FEM, PDISPx) != 0)
    _thePatch->move(FEM, PDISPx, ADLTx, 0);
  
  //_thePatch->_vMales.assign(_kmal,0);
  while(_thePatch->size(MAL, PDISPx) != 0)
    _thePatch->move(MAL, PDISPx, ADLTx, 0);
  
//  _thePatch->_vPostdispFem.clear();
//  _thePatch->_vPostdispMal.clear();
  
  this->_popPtr->setCurrentAge(ADULTS);
#ifdef _DEBUG_
  message("LCE_Mainland::execute (pop size: %i offsprg nbr: %i adults nbr: %i), ind_count %i, mean fitness %f\n"
		  ,this->_popPtr->size(),(int)this->_popPtr->size( OFFSPRG ),(int)this->_popPtr->size( ADULTS ),ind_count,_mean_fitness);
#endif  
}
// ----------------------------------------------------------------------------------------
Individual* LCE_Mainland::breed(sex_t sex)
{
//#ifdef _DEBUG_
//  message("LCE_Disperse_MainlandIsland::breed:");
//#endif
  Individual *mother, *father, *newind;

  mother = _thePatch->get(FEM, ADLTx, RAND::Uniform( _thePatch->size(FEM,ADLTx) ) );
  father = _thePatch->get(MAL, ADLTx, RAND::Uniform( _thePatch->size(MAL,ADLTx) ) );

  newind = this->_popPtr->makeOffsprg(mother,father,sex,0);

  _fitness = getFitness(newind);
  
  _mean_fitness += _fitness;
  
//#ifdef _DEBUG_
//  message("offsprg fitness = %.5f, offsprg = 0x%x\n",_fitness,newind);
//#endif
  
  if(!(RAND::Uniform() > _fitness)) {
    mother->DidHaveABaby(0);
    father->DidHaveABaby(0);
  } else {
    mother->addMating(0);
    this->_popPtr->recycle(newind);
    newind = NULL;
  }
  
  return newind;
}
// ----------------------------------------------------------------------------------------
double LCE_Mainland::getFitness(Individual* ind)
{
  double res2;
  double* phenot = (double*)ind->getTraitValue(_LCELinkedTraitIndex);
  
  for(unsigned int i = 0; i < _trait_nb; i++)
    gsl_vector_set(_diffs, i, phenot[i] - _local_optima[i]);
  
  //(diff)T * W * diff:  
  //right partial product:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix, _diffs, 0.0, _res1);
  //left product:
  gsl_blas_ddot(_diffs, _res1, &res2);

  return exp( -0.5 * res2 );
}

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool LCE_MainlandIslandSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-LCE_MainlandIslandSH::setStatRecorders ");
#endif
  if(token.compare("fitness") == 0) {
    add("Mean population fitness","fitness",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getMeanFitness,0,0,0);
    add("Max  population fitness","fitness.max",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getMaxFitness,0,0,0);
    add("Fitness scaling factor","fitness.scale",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getFitnessScale,0,0,0);
    add("Mean immigr fitness","fitness.immigr",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getMeanImmigrFitness,0,0,0);
    add("Mean hybrids fitness","fitness.hybrids",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getMeanHybridFitness,0,0,0);
    add("Mean locals fitness","fitness.locals",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getMeanLocalsFitness,0,0,0);
    add("Immigr frequence","freq.immigr",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getImmigrFreq,0,0,0);
    add("Hybrids frequence","freq.hybrids",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getHybridFreq,0,0,0);
    add("Locals frequence","freq.locals",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getLocalFreq,0,0,0);
    add("Outbreeding Depression","OD.fitness",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getOD1,0,0,0);
    add("Outbreeding Depression","OD.survival",FLAT,ADULTS,0,&LCE_MainlandIslandSH::getOD2,0,0,0);
    
  } else return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_MainlandIslandSH::setStats
// ----------------------------------------------------------------------------------------
void LCE_MainlandIslandSH::setStats()
{
  double ind_cnt_hyb = 0, ind_cnt_loc = 0;//, hybrids = 0, locals = 0, hybrid_b = 0, local_b = 0;
  Patch* patch;
  Individual *ind;
  _locals_fit = 0;
  _hybrid_fit = 0;
  _OD = 0;
  
  for(unsigned int i = 0; i < _pop->getPatchNbr(); i++) {
    patch = _pop->getPatch(i);
    for(unsigned int j = 0, size = patch->size(FEM,ADLTx); j < size; j++) {
      ind = patch->get(FEM,ADLTx,j);
      if(ind->getIsSelfed()) {//remember the is_selfed flag is used as a is_hybrid flag!!
        _hybrid_fit += _event->getFitness(ind);
        ind_cnt_hyb++;
      } else if( ind->getHome() == 0 ){
        _locals_fit += _event->getFitness(ind);
        ind_cnt_loc++;
      }
//      hybrid_b += ind->getFecWithOtherPatchMate();
//      hybrids += (ind->getMatings(0) != 0);
//      local_b += ind->getFecWithHomePatchMate();
//      locals += (ind->getMatings(1) != 0);
    }
    for(unsigned int j = 0, size = patch->size(MAL,ADLTx); j < size; j++) {
      ind = patch->get(MAL,ADLTx,j);
      if(ind->getIsSelfed()) {//remember the is_selfed flag is used as a is_hybrid flag!!
        _hybrid_fit += _event->getFitness(ind);
        ind_cnt_hyb++;
      }else if( ind->getHome() == 0 ){
        _locals_fit += _event->getFitness(ind);
        ind_cnt_loc++;
      }
    }
  }
  
//  hybrid_b = (hybrids != 0 ? hybrid_b/hybrids : nanf("NULL"));
//  local_b = (locals != 0 ? local_b/locals : nanf("NULL"));
  _hybrid_fit = (ind_cnt_hyb != 0 ? _hybrid_fit/ind_cnt_hyb : nanf("NULL"));
  _locals_fit = (ind_cnt_loc != 0 ? _locals_fit/ind_cnt_loc : nanf("NULL"));
//  _OD = (local_b != 0 ? 1.0 - (hybrid_b/local_b) : nanf("NULL"));
}

// ----------------------------------------------------------------------------------------
// LCE_MainlandSH::setStatsRecorders
// ----------------------------------------------------------------------------------------
bool LCE_MainlandSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-LCE_MainlandSH::setStatRecorders ");
#endif
  if(token.compare("fitness") == 0) {
    add("Mean population fitness","fitness",FLAT,ADULTS,0,&LCE_MainlandSH::getMeanFitness,0,0,0);
  } else return false;
  
  return true;
}
