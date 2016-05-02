/**  $Id: ttdeletmutations_bitstring.cc,v 1.12 2008/11/21 02:17:03 freg Exp $
*
*  @file ttdeletmutations_bitstring.cc
*  Nemo2
*
*   Copyright (C) 2006-2011 Frederic Guillaume
*   frederic.guillaume@env.ethz.ch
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
#include <sstream>
#include <iomanip>
#include <fstream>
#include <list>
#include "ttdeletmutations_bitstring.h"
#include "Uniform.h"
#include "output.h"

float** TTGeneric::_effects = NULL;
void    TTGeneric::set_effects (float** fx) {_effects = fx;}

// ------------------------------------------------------------------------------

//                          TProtoDeletMutations/

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoGeneric::TProtoGeneric () 
: _nb_locus(0), _fitness_model(0), _mutation_model(0), _fitness_scaling_factor(1), _init_freq(0),
_mut_rate(0), _recomb_rate(0), _strength(0), _dominance(0), _continuous_effects(0), 
_viability_func_ptr(0), _stats(0), _writer(0), _effects(0)
{
  set_paramset("gene", false, this);
  
  add_parameter("loci",INT,true,false,0,0);
  add_parameter("fitness_model",INT,true,true,1,2);
  add_parameter("mutation_rate",DBL,true,true,0,1);
  add_parameter("mutation_model",INT,false,true,1,2);
  add_parameter("allele_effect",DBL,false,false,0,0);
  add_parameter("dominance_effect",DBL,true,true,0,1);
  add_parameter("recombination_rate",DBL,false,true,0,0.5);
  add_parameter("init_freq",DBL,false,true,0,1);
  add_parameter("effects_distribution",STR,false,false,0,0);
  add_parameter("effects_mean",DBL,true,false,0,1);
  add_parameter("effects_dist_param1",DBL,false,false,0,0);
  add_parameter("effects_dist_param2",DBL,false,false,0,0);
  add_parameter("fitness_scaling_factor",DBL,false,false,0,0);
  //for back compatibility:
  add_parameter("sel_coef",DBL,false,true,0,1);
  add_parameter("dom_coef",DBL,false,true,0,1);
  
  add_parameter("save_genotype",BOOL,false,false,0,0);
  add_parameter("genot_dir",STR,false,false,0,0);
  add_parameter("genot_logtime",INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoGeneric::TProtoGeneric (const TProtoGeneric& T) 
: _nb_locus(T._nb_locus), _fitness_model(T._fitness_model), _mutation_model(T._mutation_model), 
_fitness_scaling_factor(T._fitness_scaling_factor), _init_freq(T._init_freq), _mut_rate(T._mut_rate), 
_recomb_rate(T._recomb_rate), _strength(T._strength), _dominance(T._dominance), _continuous_effects(T._continuous_effects),
_viability_func_ptr(T._viability_func_ptr), _stats(0), _writer(0), _effects(0)
{
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoGeneric::~TProtoGeneric ()
{
  if(_stats != NULL)      {delete _stats;     _stats = NULL;}
  if(_writer != NULL)     {delete _writer;   _writer = NULL;} 
  if(_effects != NULL)    {
	delete [] _effects[0];
	delete [] _effects[1];
    delete [] _effects;
    _effects = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoGeneric::setParameters ()
{  
  _nb_locus = (int)get_parameter_value("loci");
  _mut_rate = get_parameter_value("mutation_rate");
  _fitness_model = (int)get_parameter_value("fitness_model");
  
  //effects and dominance parameters:
  _strength = get_parameter_value("effects_mean");
  _dominance = get_parameter_value("dominance_effect");

    
  if(_effects != NULL) {
	delete [] _effects[0];
	delete [] _effects[1];
    delete [] _effects;
  }
  _effects = NULL;
  
 //recombination
  if( get_parameter("recombination_rate")->isSet() )
    _recomb_rate = get_parameter_value("recombination_rate");
  else
    _recomb_rate = 0.5;
  //mutation model
  if( get_parameter("mutation_model")->isSet() )
    _mutation_model = (unsigned int)get_parameter_value("mutation_model");
  else
    _mutation_model = 1;
  
  if( (_init_freq = get_parameter_value("init_freq")) == -1.0)  _init_freq = 0;
  
  if( (_fitness_scaling_factor = get_parameter_value("fitness_scaling_factor")) == -1.0)
	_fitness_scaling_factor = 1.0;
    
  TTGeneric::set_recomb_template(_nb_locus);

  if(! setEffectDistroParameters() ) return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setEffectDistroParameters
// ----------------------------------------------------------------------------------------
bool TProtoGeneric::setEffectDistroParameters()
{
  string distro = _paramSet->getArg("effects_distribution");
  _dist_p1 = get_parameter_value("effects_dist_param1");
  _dist_p2 = get_parameter_value("effects_dist_param2");
  
  _continuous_effects = true;
  
  if(distro.empty() || distro.compare("constant") == 0) {
  
    _continuous_effects = false;
    
    _set_effects_func = 0;
  
  } else if(distro.compare("exponential") == 0) {
    
    _set_effects_func = &TProtoGeneric::set_effects_exp;
    
  } else if(distro.compare("gamma") == 0) {
  
    _set_effects_func = &TProtoGeneric::set_effects_gamma;
    //check params:
    if(_dist_p1 == -1) {
      error("missing parameter 1 (shape) of the gamma distribution for the deleterious mutation effects.");
      return false;
    }
      
    if(_dist_p2 == -1)
      _dist_p2 = _strength / _dist_p1; //mean of gamma == _strength = a*b with a == shape == _dist_p1
  
  } else if(distro.compare("lognormal") == 0) {
    
    _set_effects_func = &TProtoGeneric::set_effects_lognorm;
    //check params:
    if(_dist_p1 == -1) {
      error("missing parameter 1 (mu) of the log-normal distribution for the deleterious mutation effects.");
      return false;
    }
    if(_dist_p2 == -1) {
      error("missing parameter 2 (sigma) of the log-normal distribution for the deleterious mutation effects.");
      return false;
    }
    
  } else {
    error("Deleterious effects distribution \"%s\" not implemented.",distro.c_str());
    return false;
  }
  
  if(_continuous_effects) set_effects();

  return true;
}
// ----------------------------------------------------------------------------------------
// set_effects
// ----------------------------------------------------------------------------------------
void TProtoGeneric::set_effects()
{ 
  if(_effects != NULL) {
    delete [] _effects[0];
    delete [] _effects[1];
    delete [] _effects;
  }
  
  _effects = new float* [2];
  _effects[0] = new float [_nb_locus];
  _effects[1] = new float [_nb_locus];
  
  float dom;
  double k = -1.0*log(2*_dominance) / _strength;
  
  for(unsigned int i = 0; i < _nb_locus; ++i){
    
    do{
      _effects[1][i] = (this->*_set_effects_func)(); //homozygote effect: s
    }while(_effects[1][i] > 1); //truncate distribution
    
	dom = exp(-1.0*_effects[1][i]*k)/2.0; //scaling of h on s
	_effects[0][i] = dom * _effects[1][i]; //heterozygote effect: hs
  }
  //set the TTDeletMutations global var:
  TTGeneric::set_effects(_effects);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoGeneric::loadStatServices ( StatServices* loader ) 
{
  if(_stats != NULL) 
    delete _stats;
  
  _stats = new TTGenericSH(this);
  
  loader->attach(_stats);
}// ----------------------------------------------------------------------------------------
 // loadFileServices
 // ----------------------------------------------------------------------------------------
void TProtoGeneric::loadFileServices  (FileServices* loader)
{ 
  //writer
  if(get_parameter("save_genotype")->isSet()) {
    
    if(_writer == NULL) _writer = new TTDeletMutBitstrFH(this);
    
    Param* param = get_parameter("genot_logtime");
    
    int logtime = (param->isSet() ? (int)param->getValue() : 0);
    
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    _writer->set(true, (logtime != 0), 1, logtime, 0, get_parameter("genot_dir")->getArg(),this);
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTGeneric* TProtoGeneric::hatch ( )
{
  TTGeneric* new_trait = new TTGeneric();
  
  new_trait->set_nb_locus(_nb_locus);
  new_trait->set_init_freq(_init_freq);
  new_trait->set_fitness_model(_fitness_model);
  new_trait->set_fitness_scaling_factor(_fitness_scaling_factor);
  new_trait->set_dominance(_dominance);
  new_trait->set_strength(_strength);
  new_trait->set_continuous_effects(_continuous_effects);
  new_trait->set_viability_func_ptr(_fitness_model, _continuous_effects);
  new_trait->set_mut_rate(_mut_rate);
  new_trait->set_recomb_rate(_recomb_rate);
  new_trait->set_inherit_func_ptr(_recomb_rate);
  new_trait->set_mutation_func_ptr(_mutation_model);
  
  return new_trait;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TProtoGeneric::store_data (BinaryStorageBuffer* saver)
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
bool TProtoGeneric::retrieve_data (BinaryStorageBuffer* reader)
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
    TTGeneric::set_effects(_effects);
  }
  return true;
}

// ------------------------------------------------------------------------------

//                             TTDeletMutations/

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTGeneric& TTGeneric::operator=(const TTrait& T)
{
  const TTGeneric& TD = dynamic_cast<const TTGeneric&> (T);
  if(this != &TD) {
    
    _nb_locus = TD._nb_locus;
    _fitness_model = TD._fitness_model;
    _fitness_scaling_factor = TD._fitness_scaling_factor;
    _init_freq = TD._init_freq;
    _mut_rate = TD._mut_rate;
    _recomb_rate = TD._recomb_rate;
    _strength = TD._strength;
    _dominance = TD._dominance;
    _continuous_effects = TD._continuous_effects;
    _viability_func_ptr = TD._viability_func_ptr;
    _inherit_func_ptr = TD._inherit_func_ptr;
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
bool TTGeneric::operator==(const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;
  
  const TTGeneric& TD = dynamic_cast<const TTGeneric&> (T);
  if(this != &TD) {
    if(_nb_locus != TD._nb_locus) return false; //the only really important...
    if(_fitness_model != TD._fitness_model) return false;
    if(_mut_rate != TD._mut_rate) return false;
    if(_recomb_rate != TD._recomb_rate) return false;
    if(_strength != TD._strength) return false;
    if(_dominance != TD._dominance) return false;
    if(_continuous_effects != TD._continuous_effects) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTGeneric::operator!=(const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// set_viability_func_ptr
// ----------------------------------------------------------------------------------------
void TTGeneric::set_viability_func_ptr (unsigned int f_model, bool is_cont ) {  
  switch(f_model) {
    case 1:
    {
      if(is_cont)
        _viability_func_ptr = &TTGeneric::viability_multi_continuous;
      else
        _viability_func_ptr = &TTGeneric::viability_multi;
      break;
    }
    case 2:
    {
      if(is_cont)
        _viability_func_ptr = &TTGeneric::viability_epist_continuous;
      else
        _viability_func_ptr = &TTGeneric::viability_epist;
      break;
    }
  }
}
// ----------------------------------------------------------------------------------------
// set_mutation_func_ptr
// ----------------------------------------------------------------------------------------
void TTGeneric::set_mutation_func_ptr (unsigned int m_model ) {  
  switch(m_model) {
    case 1:
      _mutation_func_ptr = &TTGeneric::mutate_noredraw;
      break;
    case 2:
      _mutation_func_ptr = &TTGeneric::mutate_redraw;
      break;
  }
}
// ----------------------------------------------------------------------------------------
// set_inherit_func_ptr
// ----------------------------------------------------------------------------------------
void TTGeneric::set_inherit_func_ptr (double r_rate) 
{
  _inherit_func_ptr = (r_rate >= 0.5 ? &TTGeneric::inherit_free : &TTGeneric::inherit_low);
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTGeneric::init ()
{  
  if(sequence[0] != NULL) fatal("TTGeneric::init::sequence[0] is not NULL !\n"); 
  if(sequence[1] != NULL) fatal("TTGeneric::init::sequence[1] is not NULL !\n");
  
  sequence[0] = new bitstring(_nb_locus);
  sequence[1] = new bitstring(_nb_locus);

  _htz = new bitstring(_nb_locus);
  _hmz = new bitstring(_nb_locus);
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTGeneric::reset ()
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
void TTGeneric::init_sequence ()
{
  if(sequence[0] == NULL) sequence[0] = new bitstring(_nb_locus);
  
  if(sequence[1] == NULL) sequence[1] = new bitstring(_nb_locus);
  
  unsigned int nb_mut, locus;
  
  sequence[0]->reset();
  sequence[1]->reset();
    
  if(_init_freq != 0) {
    
	nb_mut = (unsigned int)(_init_freq*_nb_locus*2);
    
    for(unsigned int i = 0; i < nb_mut; i++) {
      
      do {
        locus = RAND::Uniform( _nb_locus );
        //check if the locus is not already homozygote:
      } while( (*sequence[0])[ locus ] && (*sequence[1])[ locus ] );
      
      if((*sequence[0])[ locus ])
        sequence[1]->set(locus);
      else
        sequence[0]->set(locus);
    }
    
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTGeneric::inherit_free (TTrait* mother, TTrait* father)
{   
  bitstring** mother_seq = (bitstring**)mother->get_sequence();
  bitstring** father_seq = (bitstring**)father->get_sequence();
  
  bitstring htz(_nb_locus);

  htz = *mother_seq[0] ^ *mother_seq[1]; //set bits to true at deleterious heterozygote loci
  
  bool flipper = RAND::RandBool();
  unsigned int prev = 0;
  //mother's gamete:
  for(unsigned int i = 0; i < _nb_locus; ) {

//    if(htz[i]) flipper = flipper ^ RAND::RandBool();
//    (*sequence[0])[i] = (*mother_seq[ flipper ])[i];
    
    prev = i;
    //we skip homozygous loci
    while(!htz[i++] && i < _nb_locus);
    
    (*sequence[0]).copy(*mother_seq[ flipper ], prev, i);
    
    flipper = flipper ^ RAND::RandBool(); 
    
  }
  
  htz = *father_seq[0] ^ *father_seq[1];
  
  flipper = RAND::RandBool();
  //father's gamete:
  for(unsigned int i = 0; i < _nb_locus; ) {
    
//    if(htz[i]) flipper = flipper ^ RAND::RandBool();
//    (*sequence[1])[i] = (*father_seq[ flipper ])[i];

    prev = i;
    
    while(!htz[i++] && i < _nb_locus);
    
    (*sequence[1]).copy(*father_seq[ flipper ], prev, i);
    
    flipper = flipper ^ RAND::RandBool(); 

  }
  
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTGeneric::inherit_low (TTrait* mother, TTrait* father)
{   
  bitstring** mother_seq = (bitstring**)mother->get_sequence();
  bitstring** father_seq = (bitstring**)father->get_sequence();
  unsigned int rs, rSize, tmp;
  unsigned int nbRec, prev;

  memcpy(_rSites, _recomb_template, _nb_locus*sizeof(unsigned int));
  memset(_sites, 0, _nb_locus);
  
  //create mother's gamete:
  do {
    nbRec = RAND::Poisson( _nb_locus * _recomb_rate );
  } while ( nbRec > _nb_locus -1);
  
  rSize = _nb_locus - 1;
  
  for(unsigned int i = 0; i < nbRec; i++) {
    rs = RAND::Uniform(rSize);
    rSize--;
    tmp = _rSites[rs];
    _rSites[rs] = _rSites[rSize];
    _sites[tmp] = 1;
  }
  
  bool flipper = RAND::RandBool();
  
  if(nbRec == 0) {
    
    sequence[0]->copy(*mother_seq[flipper]);
  
  } else {
    
    for(unsigned int i = 0; i < _nb_locus;) {
      
      prev = i;
      
      while(!_sites[i++] && i < _nb_locus);
      
      sequence[0]->copy( *mother_seq[flipper], prev, i);
      
      flipper = !flipper;
      
    }
  }
  
  //father's gamete:
  memcpy(_rSites, _recomb_template, _nb_locus*sizeof(unsigned int));
  memset(_sites, 0, _nb_locus);
  
  do {
    nbRec = RAND::Poisson( _nb_locus * _recomb_rate );
  } while ( nbRec > _nb_locus -1);

  rSize = _nb_locus - 1;
  
  for(unsigned int i = 0; i < nbRec; i++) {
    rs = RAND::Uniform(rSize);
    rSize--;
    tmp = _rSites[rs];
    _rSites[rs] = _rSites[rSize];
    _sites[tmp] = 1;
  }
  
  flipper = RAND::RandBool();
  
  if(nbRec == 0) {
 
    sequence[1]->copy( *father_seq[flipper] );
    
  } else {
    
    for(unsigned int i = 0; i < _nb_locus;) {
      
      prev = i;
      
      while(!_sites[i++] && i < _nb_locus);
      
      sequence[1]->copy( *father_seq[flipper], prev, i);
      
      flipper = !flipper;
      
    }
  }
}
// ----------------------------------------------------------------------------------------
// mutate_redraw
// ----------------------------------------------------------------------------------------
void TTGeneric::mutate_redraw ()
{
  unsigned int NbMut, mutLocus;
  
  NbMut = RAND::Poisson(2*_nb_locus*_mut_rate);
  
  if( (int)_nb_hmz_mutations - (int)NbMut < 0 ) NbMut -= _nb_hmz_mutations;
  
  while(NbMut != 0) {  
	
	do { 
      mutLocus = RAND::Uniform( _nb_locus );
      //check if the locus is not already homozygote:
    } while( (*sequence[0])[mutLocus] && (*sequence[1])[mutLocus] );
    
    if((*sequence[0])[mutLocus])
      sequence[1]->set(mutLocus);
    else
      sequence[0]->set(mutLocus);
    
	NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTGeneric::mutate_noredraw ()
{
  unsigned int NbMut;
  
  NbMut = RAND::Poisson(2*_nb_locus*_mut_rate);
  
  while(NbMut != 0) {  
    
    sequence[RAND::RandBool()]->set(  RAND::Uniform( _nb_locus ) );
    
	NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTGeneric::set_value ( )
{
  set_nb_mutations();
  set_nb_hmz_mutations();
  set_nb_htz_mutations();
  _phenotype = (this->*_viability_func_ptr)();
}
// ----------------------------------------------------------------------------------------
// set_nb_mutations
// ----------------------------------------------------------------------------------------
void TTGeneric::set_nb_mutations ()
{
  _nb_mutations = sequence[0]->count() + sequence[1]->count();
}
// ----------------------------------------------------------------------------------------
// set_nb_htz_mutations
// ----------------------------------------------------------------------------------------
void TTGeneric::set_nb_htz_mutations ()
{
  (*_htz) = *sequence[0] ^ *sequence[1];
  _nb_htz_mutations = _htz->count();
}
// ----------------------------------------------------------------------------------------
// set_nb_hmz_mutations
// ----------------------------------------------------------------------------------------
void TTGeneric::set_nb_hmz_mutations ()
{
  (*_hmz) = *sequence[0] & *sequence[1];
  _nb_hmz_mutations = _hmz->count();
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTGeneric::viability_multi()
{
  //w = (1+s)^hmz * (1+hs)^htz
  return ( pow( 1.0 + _strength, (double)_nb_hmz_mutations ) *
		   pow( 1.0 + (_dominance * _strength), (double)_nb_htz_mutations) *
		   _fitness_scaling_factor );
}
// ----------------------------------------------------------------------------------------
// viability_epist
// ----------------------------------------------------------------------------------------
double TTGeneric::viability_addit()
{
  //w = 1 + s(hmz + h*htz)
  return 1.0 + _strength * (_nb_hmz_mutations + _dominance * _nb_htz_mutations) * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTGeneric::viability_multi_continuous()
{
  //w = (1+s)^hmz * (1+hs)^htz
  double fitness = 1.0;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    //_effects[0] stores hs, _effects[1] stores s
    fitness *= (1.0f + (*_hmz)[i]*_effects[1][i]) * (1.0f + (*_htz)[i]*_effects[0][i]);
  
  return fitness * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
// viability_epist
// ----------------------------------------------------------------------------------------
double TTGeneric::viability_addit_continuous()
{
  //w = 1 + s(hmz + h*htz)
  double fitness = 1.0;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
      fitness += (*_hmz)[i]*_effects[1][i] + (*_htz)[i]*_effects[0][i];
  
  return fitness * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TTGeneric::store_data (BinaryStorageBuffer* saver)
{
  size_t wnb = sequence[0]->nb_words();
  size_t bytes = sizeof(bitstring::_ul);
  
  for(size_t i = 0; i < wnb; i++) 
    saver->store(sequence[0]->getword_atIdx(i), bytes);

  for(size_t i = 0; i < wnb; i++) 
    saver->store(sequence[1]->getword_atIdx(i), bytes);
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool TTGeneric::retrieve_data (BinaryStorageBuffer* reader)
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
void TTGeneric::show_up ()
{
  set_nb_mutations();
  set_nb_hmz_mutations();
  set_nb_htz_mutations();
  set_value();
  std::cout<<"\n  Trait type: delet"
  <<"\n       value: "<<*(double*)getValue()
  <<"\nnb mutations: "<<get_nb_mutations()
  <<"\n  nb hmz mut: "<<get_nb_hmz_mutations()
  <<"\n  nb htz mut: "<<get_nb_htz_mutations()
  <<"\n    sequence: "<<std::endl;
  cout<<"0: ";
 for(unsigned int i = 0; i < _nb_locus && i < 64; i++)
   cout<<(*sequence[0])[i];
 cout<<"\n1: ";
 for(unsigned int i = 0; i < _nb_locus && i < 64; i++)
   cout<<(*sequence[1])[i];
 cout<<endl;
}



// ------------------------------------------------------------------------------

//                             StatHandler/

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTGenericSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTGenericSH::setStatRecorders ");
#endif
  if(token.compare("delet") == 0) {
    
    setStatsForDeletMutations(ALL);
	
  }else if(token.compare("adlt.delet") == 0) {
      
    setStatsForDeletMutations(ADULTS);
      
    
  }else if(token.compare("off.delet") == 0) {
    
    setStatsForDeletMutations(OFFSPRG);
        
	
  } else if(token.compare("viability") == 0) {
    
    setViabStats(ALL);
	
  } else if(token.compare("off.viability") == 0) {
    
    setViabStats(OFFSPRG);
    
  } else if(token.compare("adlt.viability") == 0) {
	
    setViabStats(ADULTS);
    
//  } else if(token.compare("heterosis") == 0) {
//	
//    add("Heterosis","heterosis",FLAT,ADULTS,0,
//        &TTGenericSH::getHeterosis,0,0,0);
//	
//  } else if(token.compare("Btheta") == 0) {
//	
//    add("Inbred Fecundity","b.theta",FLAT,ADULTS,1,0,
//        &TTGenericSH::getMeanFecWithPatchMate,0,0);
//	
//  } else if(token.compare("Balpha") == 0) {
//	
//    add("Outbred Fecundity","b.alpha",FLAT,ADULTS,0,0,
//        &TTGenericSH::getMeanFecWithPatchMate,0,0);
//	
//  } else if(token.compare("load") == 0) {
//	
//    add("Genetic Load","load",FLAT,ADULTS,0,
//        &TTGenericSH::getLoad,0,0,0);
//    
  } else if(token.compare("meanviab") == 0) {
    
    add("Offspring Viability","off.viab",FLAT,OFFSPRG, static_cast<unsigned int> (OFFSx),
        0,0,&TTGenericSH::getMeanViability,0);
    add("Adults Viability","adlt.viab",FLAT,ADULTS, static_cast<unsigned int> (ADLTx),
        0,0,&TTGenericSH::getMeanViability,0);
    
//  } else if(token.compare("lethalequiv") == 0) {
//	
//    add("Lethal Equivalents","lethequ",FLAT,(ADULTS | OFFSPRG),0,
//        &TTGenericSH::getLethalEquivalents,0,0,0);
    
  } else
	return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
void TTGenericSH::setStatsForDeletMutations(age_t AGE)
{
  if(AGE == ALL) {
    setStatsForDeletMutations(OFFSPRG); setStatsForDeletMutations(ADULTS);
    return;
  }
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  void (TTGenericSH::* setter) () = (AGE == ADULTS ?
                                            &TTGenericSH::setAdultDeletStats :
                                            &TTGenericSH::setOffsprgDeletStats);
    
  add("Frequency of deleterious alleles",     prefix + "delfreq",  FLAT, AGE,0,
      &TTGenericSH::getDeletAllFreq,0,0,
      setter);
  
  add("Homozygosity of delet. allele",        prefix + "delhmz",  FLAT, AGE,0,
      &TTGenericSH::getDeletAllHmz,0,0,0);
  
  add("Heterozygosity of delet. allele",      prefix + "delhtz",  FLAT, AGE,0,
      &TTGenericSH::getDeletAllHtz,0,0,0);
  
  add("Fixed Delet Mutations - Global",       prefix + "delfix",  FLAT, AGE,0,
      &TTGenericSH::getFixedDeletLoci,0,0,0);
  
  add("Fixed Delet Mutations - Local",        prefix + "delfixp",  FLAT, AGE,0,
      &TTGenericSH::getFixedDeletLociPerPatch,0,0,0);
  
  add("Segregating Delet Mutations - Global", prefix + "delsegr",  FLAT, AGE,0,
      &TTGenericSH::getSegregatingDeletLoci,0,0,0);
  
  add("Segregating Delet Mutations - Local",  prefix + "delsegrp",  FLAT, AGE,0,
      &TTGenericSH::getSegregatingDeletLociPerPatch,0,0,0);
  
  add("Delet Fst",                            prefix + "delfst",  FLAT, AGE,0,
      &TTGenericSH::getFst,0,0,0);

  add("Lethal Equivalents",                   prefix + "lethequ",  FLAT, AGE,0,
      &TTGenericSH::getLethalEquivalents,0,0,0);
  
  add("Heterosis",                         "heterosis",  FLAT, ADULTS,0,
      &TTGenericSH::getHeterosis,0,0,0);
  add("Genetic Load",                           "load",  FLAT, ADULTS,0,
      &TTGenericSH::getLoad,0,0,0);
  
}
// ----------------------------------------------------------------------------------------
void TTGenericSH::setViabStats(age_t AGE)
{
  if(AGE == ALL) {
    setViabStats(OFFSPRG); setViabStats(ADULTS);
    return;
  }
  
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  void (TTGenericSH::* setter) () = (AGE == ADULTS ?
                                            &TTGenericSH::setAdultViab :
                                            &TTGenericSH::setOffsprgViab);  
  
  add("Average Viability",       prefix + "viab", FLAT, AGE, 0,
      &TTGenericSH::getMeanViability,0,0,
      setter);
  
  add("Outbreds Viability",      prefix + "viab.outb", FLAT, AGE, 0,0,0,
      &TTGenericSH::getViability,0);
  
  add("Inbreds Viability",       prefix + "viab.outw", FLAT, AGE, 1,0,0,
      &TTGenericSH::getViability,0);
  
  add("Half Sibs Viability",     prefix + "viab.hsib", FLAT, AGE, 2,0,0,
      &TTGenericSH::getViability,0);
  
  add("Full Sibs Viability",     prefix + "viab.fsib", FLAT, AGE, 3,0,0,
      &TTGenericSH::getViability,0);
  
  add("Selfed Viability",        prefix + "viab.self", FLAT, AGE, 4,0,0,
      &TTGenericSH::getViability,0);
  
  add("Outbred btw Proportion",  prefix + "prop.outb", FLAT, AGE, 0,0,0,
      &TTGenericSH::getSibProportions,0);
  
  add("Outbred wtn Proportion",  prefix + "prop.outw", FLAT, AGE, 1,0,0,
      &TTGenericSH::getSibProportions,0);
  
  add("Half Sibs Proportion",    prefix + "prop.hsibs", FLAT, AGE, 2,0,0,
      &TTGenericSH::getSibProportions,0);
  
  add("Full Sibs Proportion",    prefix + "prop.fsibs", FLAT, AGE, 3,0,0,
      &TTGenericSH::getSibProportions,0);
  
  add("Selfed Proportion",       prefix + "prop.self", FLAT, AGE, 4,0,0,
      &TTGenericSH::getSibProportions,0);
}
// ----------------------------------------------------------------------------------------
void TTDeletMutBitstrFH::FHwrite()
{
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
  
  //FILE<<patchNbr<<" "<<nb_locus<<" "<<2<<" "<<1<<"\n";
  
  FILE<<"pop ";
  
  for(int i = 0; i < nb_locus; i++)
    FILE<<"loc"<<i+1<<" ";
  
  FILE<<"age sex ped origin"<<endl;
  
  if(_FHLinkedTrait->get_iscontinuous()){
    float *s = _FHLinkedTrait->get_s_continous();
    float *hs = _FHLinkedTrait->get_hs_continous();
    FILE<<"NA ";
    for(int i = 0; i < nb_locus; i++)
      FILE<< s[i] << " " ;
    FILE<<"NA NA NA NA"<< endl;
    
    FILE<<"NA ";
    for(int i = 0; i < nb_locus; i++)
      FILE<< hs[i] << " " ;
    FILE<<"NA NA NA NA"<< endl;
  }    
  
  for (int i = 0; i < patchNbr; ++i) {
    
  current_patch = get_pop_ptr()->getPatch(i);
  
  for (unsigned int j = 0, size = current_patch->size(FEM, OFFSx); j < size; ++j) {
     
    FILE<<i+1<<" ";
    ind = current_patch->get(FEM, OFFSx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
      FILE<<(int)((*seq[0])[k])<<(int)((*seq[1])[k])<<" ";
    
    FILE << OFFSPRG << " " << FEM << " " << ind->getPedigreeClass() << " " << ind->getHome()<<endl;
  }
  
  for (unsigned int j = 0, size = current_patch->size(MAL, OFFSx); j < size; ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(MAL, OFFSx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
       FILE<<(int)((*seq[0])[k])<<(int)((*seq[1])[k])<<" ";
    
    FILE << OFFSPRG << " " << MAL << " "  << ind->getPedigreeClass() << " " << ind->getHome()<<endl;
  }
  
  for (unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(FEM, ADLTx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(int k = 0; k < nb_locus; ++k)
       FILE<<(int)((*seq[0])[k])<<(int)((*seq[1])[k])<<" ";
    
    FILE << ADULTS << " " << FEM << " " << ind->getPedigreeClass() << " " << ind->getHome()<<endl;
  }
  
  for (unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
    
    FILE<<i+1<<" ";
    ind = current_patch->get(MAL, ADLTx, j);
    seq = (bitstring**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    
    for(int k = 0; k < nb_locus; ++k)
      FILE<<(int)((*seq[0])[k])<<(int)((*seq[1])[k])<<" ";
    
    FILE << ADULTS << " " << MAL << " " << ind->getPedigreeClass() << " " << ind->getHome()<<endl;
  }
}

FILE.close();

}
// ----------------------------------------------------------------------------------------
// FHread
// ----------------------------------------------------------------------------------------
void TTDeletMutBitstrFH::FHread (string& filename)
{
  unsigned int nb_locus = _FHLinkedTrait->get_nb_locus();
  unsigned int patchNbr = _pop->getPatchNbr();
    
  ifstream FILE(filename.c_str(),ios::in);
  
  if(!FILE) fatal("could not open input file");
  
  unsigned int pop, genot, all0, all1, age, sex, ped, origin;
  age_idx agex;
  Individual *ind;
  unsigned char* seq[2];
  int lnbr = 2;
  seq[0] = new unsigned char[nb_locus];
  seq[1] = new unsigned char[nb_locus];
  
  while(FILE>>pop) {
    
    if(pop > patchNbr)
      fatal("Patch number found in file exceeds number of patches in the population.\n");
    
    for(unsigned int i = 0; i < nb_locus; ++i) {
      FILE>>genot;
      
      all0 = genot/10;
      all1 = genot%10;
      
      if(all0 <= 2)
        seq[0][i] = all0 - 1;
      else {
        error("in DELET input file at line %i, locus %i : \
              first allele value %d is greater than 2!\n", lnbr, i+1, all0);
        fatal("Please check the input file.\n");
      }
      
      if(all1 <= 2)
        seq[1][i] = all1 - 1;
      else {
        error("in DELET input file at line %i, locus %i : \
              second allele value %i is greater than 2!\n", lnbr, i+1, all1);
        fatal("Please check the input file.\n");
      }
    }
    
    FILE >> age >> sex >> ped >> origin;
    
    agex = (age == ADULTS ? ADLTx : OFFSx);
    
    ind = _pop->makeNewIndividual(0, 0, static_cast<sex_t> (sex), origin - 1);
    ind->setPedigreeClass((unsigned char)ped);
    ind->getTrait(_FHLinkedTraitIndex)->set_sequence((void**)seq);
    _pop->getPatch(pop-1)->add(static_cast<sex_t> (sex), agex, ind);
    
    lnbr++;
    
  }
  
  FILE.close();  
  
  delete [] seq[0];
  delete [] seq[1];
}

