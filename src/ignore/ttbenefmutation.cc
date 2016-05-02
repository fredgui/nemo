/**  $Id: ttbenefmutations_bitstring.cc,v 1.5 2007/03/21 18:52:08 freg Exp $
*
*  @file ttbenefmutations_bitstring.cc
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
*  Created on @date 05.08.2004
*  @author fred
*/

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <iomanip>
#include <fstream>
#include <list>
#include "ttbenefmutation.h"
#include "Uniform.h"
#include "stathandler.cc"
#include "output.h"

float** TTBenefMutation::_effects = NULL;
void    TTBenefMutation::set_effects (float** fx) {_effects = fx;}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                          ******** TProtoDeletMutations ********/

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoBenefMutation::TProtoBenefMutation () 
: _nb_locus(0),_init_freq(0), _mut_rate(0),  //_fitness_model(0), _fitness_scaling_factor(1), 
_recomb_rate(0), _strength(0), _dominance(0), //_continuous_effects(0), _viability_func_ptr(0), 
_stats(0), _writer(0), _effects(0)
{
  set_paramset("benefmutations");
  get_paramset()->set_isRequired(false);
  
  add_parameter("benef_loci",INT,true,false,0,0);
//  add_parameter("benef_fitness_model",INT,true,true,1,2);
  add_parameter("benef_mutation_rate",DBL,true,true,0,1);
  add_parameter("benef_recombination_rate",DBL,false,true,0,0.5);
  add_parameter("benef_selection_coef",DBL,true,true,0,1);
  add_parameter("benef_dominance_coef",DBL,true,true,0,1);
  add_parameter("benef_init_freq",DBL,false,true,0,1);
//  add_parameter("benef_continuous_effects",BOOL,false,false,0,0);
  
  add_parameter("benef_save_genotype",BOOL,false,false,0,0);
  add_parameter("benef_genot_dir",STR,false,false,0,0);
  add_parameter("benef_genot_logtime",INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoBenefMutation::TProtoBenefMutation (const TProtoBenefMutation& T) 
: _nb_locus(T._nb_locus), //_fitness_model(T._fitness_model), _fitness_scaling_factor(T._fitness_scaling_factor), 
_init_freq(0), _mut_rate(0), _recomb_rate(0), _strength(0), _dominance(0), 
//_continuous_effects(T._continuous_effects), _viability_func_ptr(T._viability_func_ptr),
_stats(0), _writer(0), _effects(0)
{
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoBenefMutation::~TProtoBenefMutation ()
{
  if(_stats != NULL)      {delete _stats;     _stats = NULL;}
  if(_writer != NULL)     {delete _writer;   _writer = NULL;} 
  if(_effects != NULL)    {
	delete [] _effects[0];
	delete [] _effects[1];
    delete [] _effects;
    _effects = NULL;
  }
  if(_init_freq != NULL) delete [] _init_freq;
  if(_mut_rate != NULL) delete [] _mut_rate;
  if(_recomb_rate != NULL) delete [] _recomb_rate;
  if(_strength != NULL) delete [] _strength;
  if(_dominance != NULL) delete [] _dominance;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TProtoBenefMutation::init ()
{  
  TMatrix* mat = new TMatrix();
  double dummy;
  
  _nb_locus = (int)get_parameter_value("benef_loci");
  
  if(_mut_rate != NULL)
    delete [] _mut_rate;
  _mut_rate = new double [_nb_locus];
  
  
  if(get_parameter("benef_mutation_rate")->is_matrix()) {
    get_parameter("benef_mutation_rate")->get_matrix(mat);
    mat->getRowView(0, _nb_locus, _mut_rate);
  } else {
    dummy = get_parameter_value("benef_mutation_rate");
    memset(_mut_rate,dummy,_nb_locus * sizeof(double));
  }
  
  if(_recomb_rate != NULL)
    delete [] _recomb_rate;
  _recomb_rate = new double [_nb_locus];
  
  if(get_parameter("benef_recombination_rate")->isSet()) {
    if(get_parameter("benef_recombination_rate")->is_matrix()) {
      get_parameter("benef_recombination_rate")->get_matrix(mat);
      mat->getRowView(0, _nb_locus, _mut_rate);
    } else {
      dummy = get_parameter_value("benef_recombination_rate");
      memset(_recomb_rate,dummy,_nb_locus * sizeof(double));
    }
  } else
    memset(_recomb_rate,0.5f,_nb_locus * sizeof(double));
  
//  if(_strength != NULL)
//    delete [] _strength;
//  _strength = new double [_nb_locus];
//
//  if(_dominance != NULL)
//    delete [] _dominance;
//  _dominance = new double [_nb_locus];
  
  if(_effects != NULL) {
	delete [] _effects[0];
	delete [] _effects[1];
    delete [] _effects;
  }
  
  _effects = new float* [2];
  _effects[0] = new float [_nb_locus]; //will store hs
  _effects[1] = new float [_nb_locus]; //will store s
  
  if(get_parameter("benef_selection_coef")->is_matrix()) {
    get_parameter("benef_selection_coef")->get_matrix(mat);
    mat->getRowView(0, _nb_locus, _effects[1]);
  } else {
    dummy = get_parameter_value("benef_selection_coef");
    memset(_effects[1], dummy, _nb_locus * sizeof(double));
  }
  
  if(get_parameter("benef_dominance_coef")->is_matrix()) {
    get_parameter("benef_dominance_coef")->get_matrix(mat);
    mat->getRowView(0, _nb_locus, _effects[0]);
  } else {
    dummy = get_parameter_value("benef_dominance_coef");
    memset(_effects[0], dummy, _nb_locus * sizeof(double));
  }
  for(unsigned int i = 0; i < _nb_locus; ++i)
    effects[0] *= effects[1];
  
  if(_init_freq != NULL)
    delete [] _init_freq;
  _init_freq = new double [_nb_locus];
  
  if(get_parameter("benef_init_freq")->isSet()) {
    if(get_parameter("benef_init_freq")->is_matrix()) {
      get_parameter("benef_init_freq")->get_matrix(mat);
      mat->getRowView(0, _nb_locus, _init_freq);
    } else {
      dummy = get_parameter_value("benef_init_freq");
      memset(_init_freq, dummy, _nb_locus * sizeof(double));
    }
  } else
    memset(_init_freq, 0, _nb_locus * sizeof(double));
  
  //set the TTDeletMutations global var:
  TTBenefMutation::set_effects(_effects);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoBenefMutation::loadStatServices ( StatServices* loader ) 
{
  if(_stats != NULL) 
    delete _stats;
  
  _stats = new TTBenefMutationSH(this);
  
  loader->attach(_stats);
}// ----------------------------------------------------------------------------------------
 // loadFileServices
 // ----------------------------------------------------------------------------------------
void TProtoBenefMutation::loadFileServices  (FileServices* loader)
{ 
  //writer
  if(get_parameter("benef_save_genotype")->isSet()) {
    
    if(_writer == NULL) _writer = new TTBenefMutationFH(this);
    
    Param* param = get_parameter("benef_genot_logtime");
    
    int logtime = (param->isSet() ? (int)param->get_value() : 0);
    
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    _writer->set(true, (logtime != 0), 1, logtime, 0, get_parameter("benef_genot_dir")->get_arg(),this);
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTBenefMutation* TProtoBenefMutation::hatch ( )
{
  TTBenefMutation* new_trait = new TTBenefMutation();
  
  new_trait->set_nb_locus(_nb_locus);
  new_trait->set_init_freq(_init_freq);
  new_trait->set_dominance(_dominance);
  new_trait->set_strength(_strength);
  new_trait->set_mut_rate(_mut_rate);
  new_trait->set_recomb_rate(_recomb_rate);
  
  return new_trait;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TProtoBenefMutation::store_data (BinaryStorageBuffer* saver)
{
  saver->store(&_nb_locus,sizeof(int));
  //store all bool on 1 byte
  char dummy = _continuous_effects;
  saver->store(&dummy, 1);
  if(_continuous_effects) {
    saver->store(_effects[0],_nb_locus * sizeof(float));
    saver->store(_effects[1],_nb_locus * sizeof(float));
  }
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool TProtoBenefMutation::retrieve_data (BinaryStorageBuffer* reader)
{
  unsigned int dummy_int;
  reader->read(&dummy_int,sizeof(int));
  if(dummy_int != _nb_locus ){
    error("TProtoDeletMutations::retrieve_data:nb locus in file differ from parameter value!\n");
    _nb_locus = dummy_int;
  }
  
  char dummy_bool;
  reader->read(&dummy_bool, 1);
  if(dummy_bool != _continuous_effects) {
    error("TProtoDeletMutations::retrieve_data:effects in file differ from parameter value!\n");
    _continuous_effects = dummy_bool;
  }
  
  if(_continuous_effects) {
    reader->read(_effects[0],_nb_locus * sizeof(float));
    reader->read(_effects[1],_nb_locus * sizeof(float));
    TTBenefMutation::set_effects(_effects);
  }
  return true;
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTDeletMutations ********/

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTBenefMutation& TTBenefMutation::operator=(const TTrait& T)
{
  const TTBenefMutation& TD = dynamic_cast<const TTBenefMutation&> (T);
  if(this != &TD) {
    
    _nb_locus = TD._nb_locus;
    _init_freq = TD._init_freq;
    _mut_rate = TD._mut_rate;
    _recomb_rate = TD._recomb_rate;
    //deallocate any previous sequence memory:
    reset();
    //allocate sequence memory:
    init();
    //copy sequence:
    sequence[0]->copy(*TD.sequence[0]);
    sequence[1]->copy(*TD.sequence[1]);
    
    set_value();
  }
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTBenefMutation::operator==(const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;
  
  const TTBenefMutation& TD = dynamic_cast<const TTBenefMutation&> (T);
  if(this != &TD) {
    if(_nb_locus != TD._nb_locus) return false; //the only really important...
    if(_mut_rate != TD._mut_rate) return false;
    if(_recomb_rate != TD._recomb_rate) return false;
    if(_strength != TD._strength) return false;
    if(_dominance != TD._dominance) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTBenefMutation::operator!=(const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// set_viability_func_ptr
// ----------------------------------------------------------------------------------------
void TTBenefMutation::set_viability_func_ptr (unsigned int f_model, bool is_cont ) {  
  switch(f_model) {
    case 1:
    {
      if(is_cont)
        _viability_func_ptr = &TTBenefMutation::viability_multi_continuous;
      else
        _viability_func_ptr = &TTBenefMutation::viability_multi;
      break;
    }
    case 2:
    {
      if(is_cont)
        _viability_func_ptr = &TTBenefMutation::viability_epist_continuous;
      else
        _viability_func_ptr = &TTBenefMutation::viability_epist;
      break;
    }
  }
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTBenefMutation::init ()
{  
  if(sequence[0] != NULL) fatal("TTBenefMutation::init::sequence[0] is not NULL !\n"); 
  if(sequence[1] != NULL) fatal("TTBenefMutation::init::sequence[1] is not NULL !\n");
  
  sequence[0] = new bitstring(_nb_locus);
  sequence[1] = new bitstring(_nb_locus);

  _htz = new bitstring(_nb_locus);
  _hmz = new bitstring(_nb_locus);
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTBenefMutation::reset ()
{
  if(sequence[0] != NULL) delete sequence[0];
  if(sequence[1] != NULL) delete sequence[1];

  sequence[0] = NULL;
  sequence[1] = NULL; 
  
  if(_htz != NULL) delete _htz;
  _htz = 0;
  
  if(_hmz != NULL) delete _hmz;
  _hmz = 0;
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTBenefMutation::init_sequence ()
{
  if(sequence[0] == NULL) sequence[0] = new bitstring(_nb_locus);
  if(sequence[1] == NULL) sequence[1] = new bitstring(_nb_locus);
  
  sequence[0]->reset();
  sequence[1]->reset();
  
  for(unsigned int i = 0; i < _nb_locus; i++) {
    
    if(RAND::Uniform() < _init_freq[i])
      sequence[0]->set(i);
    
    if(RAND::Uniform() < _init_freq[i])
      sequence[1]->set(i);
  }
  
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTBenefMutation::inherit (TTrait* mother, TTrait* father)
{   
  bitstring** mother_seq = (bitstring**)mother->get_sequence();
  bitstring** father_seq = (bitstring**)father->get_sequence();
  
  bool flipper = RAND::RandBool();
  unsigned int prev = 0;
  
  //mother's gamete:
  for(unsigned int i = 0; i < _nb_locus; ) {
     //we skip homozygous loci
    while(!(RAND::Uniform() < _recomb_rate[i++]) && i < _nb_locus);
    
    (*sequence[0]).copy(*mother_seq[ flipper ], prev, i);
    
    flipper = !flipper; 
      
    prev = i;
  }
  
  flipper = RAND::RandBool();
  //father's gamete:
  for(unsigned int i = 0; i < _nb_locus; ) {
    
    while(!(RAND::Uniform() < _recomb_rate[i++]) && i < _nb_locus);
    
    (*sequence[1]).copy(*father_seq[ flipper ], prev, i);
    
    flipper = !flipper; 

    prev = i;
  }
  
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTBenefMutation::mutate ()
{
  for(unsigned int i = 0; i < _nb_locus; ++i) {
    if(RAND::Uniform() < _mut_rate[i])
      if(!sequence[0][i]) sequence[0]->set(i);
      else sequence[1]->set(i);
  }
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTBenefMutation::set_value ( )
{
  (*_htz) = *sequence[0] ^ *sequence[1];
  (*_hmz) = *sequence[0] & *sequence[1];
  _phenotype = viability_multi_continuous();
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTBenefMutation::viability_multi_continuous()
{
  //w = (1-s)^hmz * (1-hs)^htz
  double fitness = 1.0;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    //_effects[0] stores hs, _effects[1] stores s
    fitness *= (1.0f + (*_hmz)[i]*_effects[1][i]) * (1.0f + (*_htz)[i]*_effects[0][i]);
  
  return fitness;
}
// ----------------------------------------------------------------------------------------
// viability_epist
// ----------------------------------------------------------------------------------------
double TTBenefMutation::viability_epist_continuous()
{
  //w = 1 - s(hmz + h*htz)
  double fitness = 1.0;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
      fitness += (*_hmz)[i]*_effects[1][i] + (*_htz)[i]*_effects[0][i];
  
  return fitness;
}
// ----------------------------------------------------------------------------------------
void TTBenefMutation::store_data (BinaryStorageBuffer* saver)
{
  size_t wnb = sequence[0]->nb_words();
  size_t bytes = sizeof(bitstring::_ul);
  
  for(size_t i = 0; i < wnb; i++) 
    saver->store(sequence[0]->getword_atIdx(i), bytes);

  for(size_t i = 0; i < wnb; i++) 
    saver->store(sequence[1]->getword_atIdx(i), bytes);
}
// ----------------------------------------------------------------------------------------
bool TTBenefMutation::retrieve_data (BinaryStorageBuffer* reader)
{
  size_t wnb = sequence[0]->nb_words();
  size_t bytes = wnb * sizeof(bitstring::_ul);
  bitstring::_ul *srce = new bitstring::_ul [wnb];
  
  reader->read(srce, bytes); 
  sequence[0]->set_data(srce,wnb);
  
  reader->read(srce, bytes);
  sequence[1]->set_data(srce,wnb);
  
  return true;
}

// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTBenefMutation::show_up ()
{
  set_value();
  std::cout<<"\n  Trait type: benef"
  <<"\n       value: "<<_phenotype;
  <<"\n    sequence: "<<std::endl;
  cout<<"0: ";
 for(unsigned int i = 0; i < _nb_locus && i < 64; i++)
   cout<<(*sequence[0])[i];
 cout<<"\n1: ";
 for(unsigned int i = 0; i < _nb_locus && i < 64; i++)
   cout<<(*sequence[1])[i];
 cout<<endl;
}



/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** StatHandler ********/

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTBenefMutationSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTBenefMutationSH::setStatRecorders ");
#endif
  if(token.compare("benefstats") == 0 || token.compare("benef") == 0) {
    
    setStatsForDeletMutations();
	
  } else if(token.compare("heterosis") == 0) {
	
    add("Heterosis","heterosis",FLAT,ADULTS,0,&TTBenefMutationSH::getInbreedingCosts,0,0,0);
	
  } else if(token.compare("Btheta") == 0) {
	
    add("Inbred Fecundity","b.theta",FLAT,ADULTS,1,0,&TTBenefMutationSH::getMeanFecWithPatchMate,0,0);
	
  } else if(token.compare("Balpha") == 0) {
	
    add("Outbred Fecundity","b.alpha",FLAT,ADULTS,0,0,&TTBenefMutationSH::getMeanFecWithPatchMate,0,0);
	
  } else if(token.compare("load") == 0) {
	
    add("Genetic Load","load",FLAT,ADULTS,0,&TTBenefMutationSH::getLoad,0,0,0);
	
  } else if(token.compare("viability") == 0) {
	
    add("Offspring Viability","off.viab",FLAT,ADULTS,0,&TTBenefMutationSH::getMeanOffsprgViability,0,0,0);
    //      add("Viability","adults","adlt.viab",FLAT,ADULTS,0,&TTBenefMutationSH::getMeanViability,0,0,0);
    add("Outbreds Viability","viab.outb",FLAT,ADULTS,0,0,0,&TTBenefMutationSH::getViability,&TTBenefMutationSH::setViability);
    add("Inbreds Viability","viab.outw",FLAT,ADULTS,1,0,0,&TTBenefMutationSH::getViability,0);
    add("Half Sibs Viability","viab.hsibs",FLAT,ADULTS,2,0,0,&TTBenefMutationSH::getViability,0);
    add("Full Sibs Viability","viab.fsibs",FLAT,ADULTS,3,0,0,&TTBenefMutationSH::getViability,0);
    add("Selfed Viability","viab.self",FLAT,ADULTS,4,0,0,&TTBenefMutationSH::getViability,0);
    add("Outbred btw Proportion","prop.outb",FLAT,OFFSPRG,0,0,0,&TTBenefMutationSH::getSibProportions,0);
    add("Outbred wtn Proportion","prop.outw",FLAT,OFFSPRG,1,0,0,&TTBenefMutationSH::getSibProportions,0);
    add("Half Sibs Proportion","prop.hsibs",FLAT,OFFSPRG,2,0,0,&TTBenefMutationSH::getSibProportions,0);
    add("Full Sibs Proportion","prop.fsibs",FLAT,OFFSPRG,3,0,0,&TTBenefMutationSH::getSibProportions,0);
    add("Selfed Proportion","prop.self",FLAT,OFFSPRG,4,0,0,&TTBenefMutationSH::getSibProportions,0);
    
  } else if(token.compare("survival") == 0) {
  
    add("Outbreds Survival","surv.outb",FLAT,ADULTS,0,0,0,&TTBenefMutationSH::getMeanOffspringSurvival,0);
    add("Inbreds Survival","surv.outw",FLAT,ADULTS,1,0,0,&TTBenefMutationSH::getMeanOffspringSurvival,0);
    add("Half Sibs Survival","surv.hsibs",FLAT,ADULTS,2,0,0,&TTBenefMutationSH::getMeanOffspringSurvival,0);
    add("Full Sibs Survival","surv.fsibs",FLAT,ADULTS,3,0,0,&TTBenefMutationSH::getMeanOffspringSurvival,0);
    add("Selfed Survival","surv.self",FLAT,ADULTS,4,0,0,&TTBenefMutationSH::getMeanOffspringSurvival,0);
    
  } else if(token.compare("meanviab") == 0) {
    
    add("Offspring Viability","off.viab",FLAT,OFFSPRG,0,&TTBenefMutationSH::getMeanOffsprgViability,0,0,0);
    add("Adults Viability","adlt.viab",FLAT,ADULTS,0,&TTBenefMutationSH::getMeanViability,0,0,0);
    
  } else if(token.compare("lethalequiv") == 0) {
	
    add("Lethal Equivalents","lethequ",FLAT,(ADULTS | OFFSPRG),0,&TTBenefMutationSH::getLethalEquivalents,0,0,0);
    
  } else
	return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
void TTBenefMutationSH::setStatsForDeletMutations()
{
  
  add("Delet freq","off.delfreq",FLAT,OFFSPRG,0,&TTBenefMutationSH::getOffsprgMeanDeletAllFreq,0,0,&TTBenefMutationSH::setOffsprgDeletStats);
  add("Delet Hmz","off.delhmz",FLAT,OFFSPRG,0,&TTBenefMutationSH::getOffsprgMeanDeletAllHmz,0,0,0);
  add("Delet Htz","off.delhtz",FLAT,OFFSPRG,0,&TTBenefMutationSH::getOffsprgMeanDeletAllHtz,0,0,0);
  //add("Delet Nbr","off.delnb",FLAT,OFFSPRG,0,&TTBenefMutationSH::getOffsprgDeletAllPerGenome,0,0,0);
  add("Fixed Mutations - Global","off.delfix",FLAT,OFFSPRG,0,&TTBenefMutationSH::getFixedDeletLoci,0,0,0);
  add("Fixed Mutations - Local","off.delfixp",FLAT,OFFSPRG,0,&TTBenefMutationSH::getFixedDeletLociPerPatch,0,0,0);
  add("Segregating Mutations - Global","off.delsegr",FLAT,OFFSPRG,0,&TTBenefMutationSH::getSegregatingDeletLoci,0,0,0);
  add("Segregating Mutations - Local","off.delsegrp",FLAT,OFFSPRG,0,&TTBenefMutationSH::getSegregatingDeletLociPerPatch,0,0,0);
  //add("Delet Fst","off.delfst",FLAT,OFFSPRG,0,&TTBenefMutationSH::getOffsprgDeletFst,0,0,0);
  add("Lethal Equivalents","lethequ",FLAT,OFFSPRG,0,&TTBenefMutationSH::getLethalEquivalents,0,0,0);
  
  //add("Delet freq","adults","adlt.delfreq",FLAT,ADULTS,0,&TTBenefMutationSH::getAdultMeanDeletAllFreq,0,0,0);
  //add("Delet Hmz","adults","adlt.delhmz",FLAT,ADULTS,0,&TTBenefMutationSH::getMeanDeletAllHmz,0,0,0);
  //add("Delet Htz","adults","adlt.delhtz",FLAT,ADULTS,0,&TTBenefMutationSH::getMeanDeletAllHtz,0,0,0);
  //add("Delet Nbr","adults","adlt.delnb",FLAT,ADULTS,0,&TTBenefMutationSH::getAdultsDeletAllPerGenome,0,0,0);
  add("Heterosis","heterosis",FLAT,ADULTS,0,&TTBenefMutationSH::getInbreedingCosts,0,0,0);
  add("Genetic Load","load",FLAT,ADULTS,0,&TTBenefMutationSH::getLoad,0,0,0);
  add("Offspring Viability","off.viab",FLAT,OFFSPRG,0,0,0,&TTBenefMutationSH::getViability,0);
}
// ----------------------------------------------------------------------------------------
void TTBenefMutationFH::FHwrite()
{ /**The file format is FSTAT-like. The file extension is ".del".*/
  int nb_locus = this->_FHLinkedTrait->get_nb_locus();
  int patchNbr = get_pop_ptr()->getPatchNbr();
  bitstring** seq;
  Patch* current_patch;
  Individual *ind;

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + get_extension();

  #ifdef _DEBUG_
  message("TTNeutralGenesFH::FHwrite (%s)\n",filename.c_str());
  #endif

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open DELET output file!!\n");

  FILE<<patchNbr<<" "<<nb_locus<<" "<<2<<" "<<1<<"\n";

  if(_FHLinkedTrait->get_iscontinuous()){
    float *s = _FHLinkedTrait->get_s_continous();
    float *hs = _FHLinkedTrait->get_hs_continous();
    for(int i = 0; i < nb_locus; i++)
      FILE<< s[i] << " " ;
    FILE<< endl;
    for(int i = 0; i < nb_locus; i++)
      FILE<< hs[i] << " " ;
    FILE<< endl;
  }    

  for (int i = 0; i < patchNbr; ++i) {
  
  current_patch = get_pop_ptr()->getPatch(i);
  
  for (unsigned int j = 0, size = current_patch->size(FEM, OFFSx); j < size; ++j) {
     
    FILE<<i+1<<" ";
    ind = current_patch->get(FEM, OFFSx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
      FILE<<(int)((*seq[0])[k]+1)<<(int)((*seq[1])[k]+1)<<" ";
    
    FILE << OFFSPRG << " " << FEM << " " << ind->getID()<<endl;
  }
  
  for (unsigned int j = 0, size = current_patch->size(MAL, OFFSx); j < size; ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(MAL, OFFSx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
       FILE<<(int)((*seq[0])[k]+1)<<(int)((*seq[1])[k]+1)<<" ";
    
    FILE << OFFSPRG << " " << MAL << " " << ind->getID()<<endl;
  }
  
  for (unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(FEM, ADLTx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(int k = 0; k < nb_locus; ++k)
       FILE<<(int)((*seq[0])[k]+1)<<(int)((*seq[1])[k]+1)<<" ";
    
    FILE << ADULTS << " " << FEM << " " << ind->getID()<<endl;
  }
  
  for (unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(MAL, ADLTx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
      FILE<<(int)((*seq[0])[k]+1)<<(int)((*seq[1])[k]+1)<<" ";
    
    FILE << ADULTS << " " << MAL << " " << ind->getID()<<endl;
  }
}

FILE.close();

}
