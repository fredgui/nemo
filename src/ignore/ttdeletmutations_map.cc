/**  $Id: ttdeletmutations_map.cc,v 1.2 2014-01-24 10:53:01 fred Exp $
*
*  @file ttdeletmutations_map.cc
*  Nemo2
*
*   Copyright (C) 2010 Frederic Guillaume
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
*  Created on @date 01.06.2010
*  @author fred
*/

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <fstream>
#include <list>
#include "ttdeletmutations_map.h"
#include "Uniform.h"
#include "output.h"


/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                          ******** TProtoDeletMutations ********/

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations_map::TProtoDeletMutations_map () 
: _nb_mut(0), _fitness_model(0), _mutation_model(0), _dominance_model(1), _fitness_scaling_factor(1), _init_freq(0),
_mut_rate(0), _map_length(0), _strength(0), _dominance(0), _continuous_effects(0), 
_viability_func_ptr(0), _stats(0), _writer(0), _reader(0), _effects(0)
{
  set_paramset("delet", false, this);
  
//  add_parameter("delet_loci",INT,true,false,0,0);
  
//  ParamUpdater< TProtoDeletMutations_map > * updater;
//  updater = new ParamUpdater<TProtoDeletMutations_map> (&TProtoDeletMutations_map::setParameters);
  add_parameter("delet_mutation_rate",DBL,true,true,0,1, 0);
  add_parameter("delet_map_length",INT,true,false,0,0, 0);
  add_parameter("delet_reverse_mutation_rate",DBL,false,true,0,1, 0);
  add_parameter("delet_mutation_model",INT,false,true,1,2, 0);
  add_parameter("delet_init_freq",DBL,false,true,0,1, 0);
  
//  updater = new ParamUpdater<TProtoDeletMutations_map> (&TProtoDeletMutations_map::setSelectionParameters);
  add_parameter("delet_fitness_model",INT,true,true,1,2, 0);
  add_parameter("delet_effects_distribution",STR,false,false,0,0, 0);
  add_parameter("delet_effects_mean",DBL,true,false,0,1, 0);
  add_parameter("delet_effects_dist_param1",DBL,false,false,0,0, 0);
  add_parameter("delet_effects_dist_param2",DBL,false,false,0,0, 0);
  add_parameter("delet_dominance_mean",DBL,true,true,0,1, 0);
  add_parameter("delet_fitness_scaling_factor",DBL,false,false,0,0, 0);
  add_parameter("delet_dominance_model", INT, false, true, 1, 2, 0);
  //for back compatibility:
  add_parameter("delet_sel_coef",DBL,false,true,0,1, 0);
  add_parameter("delet_dom_coef",DBL,false,true,0,1, 0);
  //output parameters:
  add_parameter("delet_save_genotype",BOOL,false,false,0,0);
  add_parameter("delet_genot_dir",STR,false,false,0,0);
  add_parameter("delet_genot_logtime",INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations_map::TProtoDeletMutations_map (const TProtoDeletMutations_map& T) 
: _nb_mut(T._nb_mut), _fitness_model(T._fitness_model), _mutation_model(T._mutation_model), _dominance_model(T._dominance_model),
_fitness_scaling_factor(T._fitness_scaling_factor), _init_freq(T._init_freq), _mut_rate(T._mut_rate), 
_map_length(T._map_length), _strength(T._strength), _dominance(T._dominance), _continuous_effects(T._continuous_effects),
_viability_func_ptr(T._viability_func_ptr), _stats(0), _writer(0), _reader(0), _effects(0)
{
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations_map::~TProtoDeletMutations_map ()
{
  if(_stats != NULL)      {delete _stats;     _stats = NULL;}
  if(_reader)             {delete _reader;    _reader= NULL;}
  if(_writer != NULL)     {delete _writer;   _writer = NULL;} 
//  if(_effects != NULL)    {
//	delete [] _effects[0];
//	delete [] _effects[1];
//    delete [] _effects;
//    _effects = NULL;
//  }
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoDeletMutations_map::setParameters ()
{  
//  _nb_mut = (int)get_parameter_value("delet_loci");
  _mut_rate = get_parameter_value("delet_mutation_rate");
  _fitness_model = (int)get_parameter_value("delet_fitness_model");
  
  //recombination
//  if( get_parameter("delet_recombination_rate")->isSet() )
//    _map_length = get_parameter_value("delet_recombination_rate");
//  else
//    _map_length = 0.5;
  
  //mutation model
  if( get_parameter("delet_mutation_model")->isSet() )
    _mutation_model = (unsigned int)get_parameter_value("delet_mutation_model");
  else
    _mutation_model = 1;
  
  if( (_init_freq = get_parameter_value("delet_init_freq")) == -1.0)
    _init_freq = 0;
  
  if( (_mut_rate_reverse = get_parameter_value("delet_reverse_mutation_rate")) == -1.0)
    _mut_rate_reverse = 0;

  //selection parameters:
  if(!setSelectionParameters()) return false;
  
//  TTDeletMutations_map::set_recomb_template(_nb_mut);
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setSelectionParameters
// ----------------------------------------------------------------------------------------
bool TProtoDeletMutations_map::setSelectionParameters ()
{
  //effects and dominance parameters:
  _strength = get_parameter_value("delet_effects_mean");
  _dominance = get_parameter_value("delet_dominance_mean");
  _dist_p1 = get_parameter_value("delet_effects_dist_param1");
  _dist_p2 = get_parameter_value("delet_effects_dist_param2");
  
  _dominance_model = (int)get_parameter_value("delet_dominance_model");
  if(_dominance_model == -1) _dominance_model = 1; //1 means continuous; 2 means constant
  
  if(get_parameter("delet_sel_coef")->isSet())
    _strength = get_parameter_value("delet_sel_coef");
  if(get_parameter("delet_dom_coef")->isSet())
    _dominance = get_parameter_value("delet_dom_coef");
  
  string distro = _paramSet->getArg("delet_effects_distribution");
  
  _continuous_effects = true;
  
  if(distro.empty() || distro.compare("constant") == 0) {
  
    _continuous_effects = false;
    
    _set_effects_func = 0;
  
  } else if(distro.compare("exponential") == 0) {
    
    _set_effects_func = &TProtoDeletMutations_map::set_effects_exp;
    
  } else if(distro.compare("gamma") == 0) {
  
    _set_effects_func = &TProtoDeletMutations_map::set_effects_gamma;
    //check params:
    if(_dist_p1 == -1) {
      error("missing parameter 1 (shape) of the gamma distribution for the deleterious mutation effects.");
      return false;
    }
      
    if(_dist_p2 == -1)
      _dist_p2 = _strength / _dist_p1; //mean of gamma == _strength = a*b with a == shape == _dist_p1
  
  } else if(distro.compare("lognormal") == 0) {
    
    _set_effects_func = &TProtoDeletMutations_map::set_effects_lognorm;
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
  
  if( (_fitness_scaling_factor = get_parameter_value("delet_fitness_scaling_factor")) == -1.0)
	_fitness_scaling_factor = 1.0;
  
//  if(_continuous_effects) set_effects();
  
  return true;
}
// ----------------------------------------------------------------------------------------
// set_effects
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations_map::set_effects()
{ 
//  if(_effects != NULL) {
//    delete [] _effects[0];
//    delete [] _effects[1];
//    delete [] _effects;
//  }
//  
//  _effects = new float* [2];
//  _effects[0] = new float [_nb_mut];
//  _effects[1] = new float [_nb_mut];
  
  float dom;
  double k = -1.0*log(2*_dominance) / _strength;
  
  for(unsigned int i = 0; i < _nb_mut; ++i){
    
    do{
      _effects[1][i] = (this->*_set_effects_func)(); //homozygote effect: s
    }while(_effects[1][i] > 1); //truncate distribution
    
    if(_dominance_model == -1)
      dom = exp(-1.0*_effects[1][i]*k)/2.0; //scaling of h on s
    else dom = _dominance;
    
	_effects[0][i] = dom * _effects[1][i]; //heterozygote effect: hs
  }
  //set the TTDeletMutations global var:
//  TTDeletMutations_map::set_effects(_effects);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations_map::loadStatServices ( StatServices* loader ) 
{
  if(_stats != NULL) 
    delete _stats;
  
  _stats = new TTDeletMutMapSH(this);
  
  loader->attach(_stats);
}// ----------------------------------------------------------------------------------------
 // loadFileServices
 // ----------------------------------------------------------------------------------------
void TProtoDeletMutations_map::loadFileServices  (FileServices* loader)
{ 
  // --- THE READER ---
  //always add the reader:
  if(_reader) delete _reader;
  _reader = new TTDeletMutMapFH(this);
  //set to read mode:
  _reader->set_isInputHandler(true);
  //attach to file manager:
  loader->attach_reader(_reader);
  
  //writer
  if(get_parameter("delet_save_genotype")->isSet()) {
    
    if(_writer == NULL) _writer = new TTDeletMutMapFH(this);
    
    Param* param = get_parameter("delet_genot_logtime");
    
    int logtime = (param->isSet() ? (int)param->getValue() : 0);
    
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    _writer->set(true, (logtime != 0), 1, logtime, 0, get_parameter("delet_genot_dir")->getArg(),this);
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTDeletMutations_map* TProtoDeletMutations_map::hatch ( )
{
  TTDeletMutations_map* new_trait = new TTDeletMutations_map();
  
  new_trait->set_nb_mut(_nb_mut);
  new_trait->set_init_freq(_init_freq);
  new_trait->set_fitness_model(_fitness_model);
  new_trait->set_fitness_scaling_factor(_fitness_scaling_factor);
  new_trait->set_dominance(_dominance);
  new_trait->set_strength(_strength);
  new_trait->set_continuous_effects(_continuous_effects);
  new_trait->set_viability_func_ptr(_fitness_model, _continuous_effects);
  new_trait->set_mut_rate(_mut_rate);
  new_trait->set_map_length(_map_length);
  new_trait->set_inherit_func_ptr(_map_length);
  new_trait->set_mutation_func_ptr(_mutation_model);
  
  return new_trait;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations_map::store_data (BinaryStorageBuffer* saver)
{
  saver->store(&_nb_mut,sizeof(int));
  //store all bool on 1 byte
  char dummy = _continuous_effects;
  saver->store(&dummy, 1);
//  if(_continuous_effects) {
//    saver->store(_effects[0],_nb_mut * sizeof(float));
//    saver->store(_effects[1],_nb_mut * sizeof(float));
//  }
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool TProtoDeletMutations_map::retrieve_data (BinaryStorageBuffer* reader)
{
  unsigned int dummy_int;
  reader->read(&dummy_int,sizeof(int));
  if(dummy_int != _nb_mut ){
    error("TProtoDeletMutations::retrieve_data:nb locus in file differ from parameter value!\n");
    _nb_mut = dummy_int;
  }
  
  char dummy_bool;
  reader->read(&dummy_bool, 1);
  if(dummy_bool != _continuous_effects) {
    error("TProtoDeletMutations::retrieve_data:effects in file differ from parameter value!\n");
    _continuous_effects = dummy_bool;
  }
  
//  if(_continuous_effects) {
//    reader->read(_effects[0],_nb_mut * sizeof(float));
//    reader->read(_effects[1],_nb_mut * sizeof(float));
//    TTDeletMutations_map::set_effects(_effects);
//  }
  return true;
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTDeletMutations ********/

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTDeletMutations_map& TTDeletMutations_map::operator=(const TTrait& T)
{
  const TTDeletMutations_map& TD = dynamic_cast<const TTDeletMutations_map&> (T);
  if(this != &TD) {
    
    _nb_mut = TD._nb_mut;
    _fitness_model = TD._fitness_model;
    _fitness_scaling_factor = TD._fitness_scaling_factor;
    _init_freq = TD._init_freq;
    _mut_rate = TD._mut_rate;
    _map_length = TD._map_length;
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
//    sequence[0]->copy(*TD.sequence[0]);
//    sequence[1]->copy(*TD.sequence[1]);
    
    set_value();
  }
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTDeletMutations_map::operator==(const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;
  
  const TTDeletMutations_map& TD = dynamic_cast<const TTDeletMutations_map&> (T);
  if(this != &TD) {
    if(_map_length != TD._map_length) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTDeletMutations_map::operator!=(const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// set_viability_func_ptr
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_viability_func_ptr (unsigned int f_model, bool is_cont ) {  
  switch(f_model) {
    case 1:
    {
      if(is_cont)
        _viability_func_ptr = &TTDeletMutations_map::viability_multi_continuous;
      else
        _viability_func_ptr = &TTDeletMutations_map::viability_multi;
      break;
    }
    case 2:
    {
      if(is_cont)
        _viability_func_ptr = &TTDeletMutations_map::viability_epist_continuous;
      else
        _viability_func_ptr = &TTDeletMutations_map::viability_epist;
      break;
    }
  }
}
// ----------------------------------------------------------------------------------------
// set_mutation_func_ptr
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_mutation_func_ptr (unsigned int m_model ) {  
  if(_mut_rate_reverse == 0) {
    switch(m_model) {
      case 1:
        _mutation_func_ptr = &TTDeletMutations_map::mutate_noredraw;
        break;
      case 2:
        _mutation_func_ptr = &TTDeletMutations_map::mutate_redraw;
        break;
    }
  } else {
    _mutation_func_ptr =  &TTDeletMutations_map::mutate_reverse;
  }
}
// ----------------------------------------------------------------------------------------
// set_inherit_func_ptr
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_inherit_func_ptr (double r_rate) 
{
  if(_map_length == 0)
    _inherit_func_ptr = &TTDeletMutations_map::inherit_0;
  else
    _inherit_func_ptr = &TTDeletMutations_map::inherit;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::init ()
{  
  _sequence[0].clear();
  _sequence[1].clear();
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::reset ()
{ 
  _sequence[0].clear();
  _sequence[1].clear();
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_sequence(SEQ* seq)
{
  reset(); init();
  _sequence[0].copy(seq[0]);
  _sequence[1].copy(seq[1]);
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::init_sequence ()
{
  
  _sequence[0].clear();
  _sequence[1].clear();
  
  if(_init_freq != 0) { //this is a number of mutations
    
    SEQ::pos_type locus;
    SEQ::MUT mutation();
    
    for(unsigned int i = 0; i < _init_freq; i++) {
      mutation.set_pos( RAND::Uniform() * _map_length );
      set_effects( mutation.effect() );
      _sequence[ RAND::RandBool() ].insert( mutation );
    }
    
//    _sequence[0].sort();
//    _sequence[1].sort();
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::inherit_0 (TTrait* mother, TTrait* father)
{   
  SEQ* mother_seq = mother->getSequence();
  SEQ* father_seq = father->getSequence();
  _sequence[0].copy( *mother_seq[RAND::RandBool()] );
  _sequence[1].copy( *father_seq[RAND::RandBool()] );
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::inherit (TTrait* mother, TTrait* father)
{   
  SEQ* mother_seq = mother->getSequence();
  SEQ* father_seq = father->getSequence();
  
  _rSites.clear();
    
  //create mother's gamete:
  //draw number of crossing over:
  nbRec = RAND::Poisson( _map_length );
  
  if(nbRec == 0) {
    //no recombination, copy one random chromosome
    _sequence[0].copy( mother_seq[ RAND::RandBool() ] );
  
  } else {
    
    for(unsigned int i = 0; i < nbRec; i++) {
      _rSites.push_back( RAND::Uniform() * _map_length );
    }
    
    sort(_rSites.begin(), _rSites.end());
    
    _rSites.push_back( _map_length );
    //count end of chromosome as last recombination event
    nbRec++;
    
    recombine((const SEQ&) mother_seq, nbRec, 0); 
    
  }
  
  //father's gamete:
  _rSites.clear();
  
  //draw number of crossing over:
  nbRec = RAND::Poisson( _map_length );

  if(nbRec == 0) {
 
    _sequence[1].copy( father_seq[ RAND::RandBool() ] );
    
  } else {
    
    for(unsigned int i = 0; i < nbRec; i++) {
      _rSites.push_back( RAND::Uniform() * _map_length );
    }
    
    sort(_rSites.begin(), _rSites.end());
    
    //add last possible position on chromosome, not counted as crossing over.
    _rSites.push_back( _map_length );
    
    recombine((const SEQ&) father_seq, nbRec, 1); 
    
  }
}
// ----------------------------------------------------------------------------------------
// recombine
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::recombine (const SEQ& seq, unsigned int nCO, unsigned int chrmsm)
{ 
  SEQ::MUT mut;
  SEQ::pos_type from, to;
  unsigned int mut_ix[2], i;
  int size[2];
  bool flipper;
  
  flipper = RAND::RandBool();
  mut_ix[0] = mut_ix[1] = 0;
  size[0] = seq[ 0 ].size();
  size[1] = seq[ 1 ].size();
  
  if(size[0] + size[1] == 0) return;
  
  from = 0;
  to = _rSites[0];
  
  i = 0;
  while( i <= nCO ) {
    
    if( size[ flipper ] == 0 ){
      //nothing to copy, we move to the next event
      from = to;
      to = _rSites[++i];
      flipper = !flipper;
      continue;
    }
    
    if( seq[ flipper ][  mut_ix[ flipper ] ] > to ) {
      //nothing to copy, we move to the next event
      from = to;
      to = _rSites[++i];
      flipper = !flipper;
      continue;
      
    }
    
    //we have some mutations to incorporate into the recombinant chrms
    while( mother_seq[ flipper ][  mut_ix[ flipper ] ] <= to && size[ flipper ] > 0) {
      //construct a mutation recorder:
      mut = mother_seq[ flipper ][  mut_ix[ flipper ] ];
       
      //now we incorporate the mutation into the local chromosome
      _sequence[ chrmsm ].insert(mut);
      
      mut_ix[ flipper ]++;
      size[ flipper ]--;
    }
    
    from = to;
    to = _rSites[++i];
    flipper = !flipper;
  }
  
}
// ----------------------------------------------------------------------------------------
// set_effects
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_effects (double* fx)
{
  double k, dom;
  
  do{
      fx[1] = (this->*_set_effects_func)(); //homozygote effect: s
    }while(fx[1] > 1); //truncate distribution

  if(_dominance_model == -1) {
    k = -1.0*log(2*_dominance) / _strength;
    dom = exp(-_effects[1][i]*k)/2.0; //scaling of h on s
  }
    else dom = _dominance;
  
	fx[0] = dom * fx[1]; //heterozygote effect: hs
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::mutate ()
{
  unsigned int NbMut;
  SEQ::pos_type locus;
  SEQ::MUT new_mut;
  double effects[2];
  
  NbMut = RAND::Poisson(_genomic_mut_rate);
  
  while(NbMut != 0) {  
	
    new_mut.set_pos( RAND::Uniform( _map_length ) );
    
    set_effects(new_mut.effect());
    
    _sequence[ RAND::RandBool() ].insert(new_mut);
    
	NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// mutate_reverse
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::mutate_reverse ()
{
  unsigned int locus, tot_mut, NbMut;

  mutate();
  
  if( (tot_mut = _sequence[0].size + _sequence[1].size) > 0) {
    
    NbMut = min(tot_mut, RAND::Poisson(_mut_rate_reverse*tot_mut));
    
    while(NbMut > 0) {  
      
      chrms = RAND::RandBool();
      
      locus = RAND::Uniform( _sequence[ chrms ].size );
        
      if(_sequence[ chrms ].size > 0)
        _sequence[ chrms ].erase( 0, locus );
      else
        _sequence[ !chrms ].erase( 0, locus );

      NbMut--;
    }
  }
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_value ( )
{
  set_nb_mutations();
  _phenotype = (this->*_viability_func_ptr)();
}
// ----------------------------------------------------------------------------------------
// set_nb_mutations
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::set_nb_mutations ()
{
  _nb_mutations = _sequence[0].size + _sequence[1].size;
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTDeletMutations_map::viability()
{
  //w = (1-s)^hmz * (1-hs)^htz
  double fitness = 1.0;
  
//  for(unsigned int i = 0; i < _nb_mut; ++i)
//    //_effects[0] stores hs, _effects[1] stores s
//    fitness *= (1.0f - (*_hmz)[i]*_effects[1][i]) * (1.0f - (*_htz)[i]*_effects[0][i]);
  
  return fitness * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::store_data (BinaryStorageBuffer* saver)
{
//  size_t wnb = sequence[0]->nb_words();
//  size_t bytes = sizeof(bitstring::_ul);
//  
//  for(size_t i = 0; i < wnb; i++) 
//    saver->store(sequence[0]->getword_atIdx(i), bytes);
//
//  for(size_t i = 0; i < wnb; i++) 
//    saver->store(sequence[1]->getword_atIdx(i), bytes);
}
// ----------------------------------------------------------------------------------------
bool TTDeletMutations_map::retrieve_data (BinaryStorageBuffer* reader)
{
//  size_t wnb = sequence[0]->nb_words();
//  size_t bytes = wnb * sizeof(bitstring::_ul);
//  bitstring::_ul *srce = new bitstring::_ul [wnb];
//  
//  reader->read(srce, bytes); 
//  sequence[0]->set_data(srce,wnb);
//  
//  reader->read(srce, bytes);
//  sequence[1]->set_data(srce,wnb);
//  
//  return true;
}

// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTDeletMutations_map::show_up ()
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
 for(unsigned int i = 0; i < _nb_mut && i < 64; i++)
   cout<<(*sequence[0])[i];
 cout<<"\n1: ";
 for(unsigned int i = 0; i < _nb_mut && i < 64; i++)
   cout<<(*sequence[1])[i];
 cout<<endl;
}



/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** StatHandler ********/

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTDeletMutMapSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTDeletMutMapSH::setStatRecorders ");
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

  } else if(token.compare("meanviab") == 0) {
    
    add("Offspring Viability","off.viab",FLAT,OFFSPRG, static_cast<unsigned int> (OFFSx),
        0,0,&TTDeletMutMapSH::getMeanViability,0);
    add("Adults Viability","adlt.viab",FLAT,ADULTS, static_cast<unsigned int> (ADLTx),
        0,0,&TTDeletMutMapSH::getMeanViability,0);
    
  } else
	return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
void TTDeletMutMapSH::setStatsForDeletMutations(age_t AGE)
{
  if(AGE == ALL) {
    setStatsForDeletMutations(OFFSPRG); setStatsForDeletMutations(ADULTS);
    return;
  }
  
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  void (TTDeletMutMapSH::* setter) () = (AGE == ADULTS ?
                                            &TTDeletMutMapSH::setAdultDeletStats :
                                            &TTDeletMutMapSH::setOffsprgDeletStats);

  add("Frequency of deleterious alleles", prefix + "delfreq",  FLAT, AGE,0,
      &TTDeletMutMapSH::getDeletAllFreq,0,0,
      setter);
  
  add("Homozygosity of delet. allele", prefix + "delhmz",  FLAT, AGE,0,
      &TTDeletMutMapSH::getDeletAllHmz,0,0,0);
  
  add("Heterozygosity of delet. allele", prefix + "delhtz",  FLAT, AGE,0,
      &TTDeletMutMapSH::getDeletAllHtz,0,0,0);
  
  add("Fixed Delet Mutations - Global", prefix + "delfix",  FLAT, AGE,0,
      &TTDeletMutMapSH::getFixedDeletLoci,0,0,0);
  
  add("Fixed Delet Mutations - Local", prefix + "delfixp",  FLAT, AGE,0,
      &TTDeletMutMapSH::getFixedDeletLociPerPatch,0,0,0);
  
  add("Segregating Delet Mutations - Global", prefix + "delsegr",  FLAT, AGE,0,
      &TTDeletMutMapSH::getSegregatingDeletLoci,0,0,0);
  
  add("Segregating Delet Mutations - Local",  prefix + "delsegrp",  FLAT, AGE,0,
      &TTDeletMutMapSH::getSegregatingDeletLociPerPatch,0,0,0);
  
  add("Delet Fst", prefix + "delfst",  FLAT, AGE,0,
      &TTDeletMutMapSH::getFst,0,0,0);
  
  add("Lethal Equivalents", prefix + "lethequ",  FLAT, AGE,0,
      &TTDeletMutMapSH::getLethalEquivalents,0,0,0);
  
  add("Heterosis", "heterosis",  FLAT, ADULTS,0,
      &TTDeletMutMapSH::getHeterosis,0,0,0);
  
  add("Genetic Load", "load",  FLAT, ADULTS,0,
      &TTDeletMutMapSH::getLoad,0,0,0);
  
}
// ----------------------------------------------------------------------------------------
void TTDeletMutMapSH::setViabStats(age_t AGE)
{
  if(AGE == ALL) {
    setViabStats(OFFSPRG); setViabStats(ADULTS);
    return;
  }
  
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  void (TTDeletMutMapSH::* setter) () = (AGE == ADULTS ?
                                            &TTDeletMutMapSH::setAdultViab :
                                            &TTDeletMutMapSH::setOffsprgViab);

  add("Average Viability",       prefix + "viab", FLAT, AGE, 0,
      &TTDeletMutMapSH::getMeanViability,0,0,
      setter);
  
  add("Outbreds Viability",      prefix + "viab.outb", FLAT, AGE, 0,0,0,
      &TTDeletMutMapSH::getViability,0);
  
  add("Inbreds Viability",       prefix + "viab.outw", FLAT, AGE, 1,0,0,
      &TTDeletMutMapSH::getViability,0);
  
  add("Half Sibs Viability",     prefix + "viab.hsib", FLAT, AGE, 2,0,0,
      &TTDeletMutMapSH::getViability,0);
  
  add("Full Sibs Viability",     prefix + "viab.fsib", FLAT, AGE, 3,0,0,
      &TTDeletMutMapSH::getViability,0);
  
  add("Selfed Viability",        prefix + "viab.self", FLAT, AGE, 4,0,0,
      &TTDeletMutMapSH::getViability,0);
  
  add("Outbred btw Proportion",  prefix + "prop.outb", FLAT, AGE, 0,0,0,
      &TTDeletMutMapSH::getSibProportions,0);
  
  add("Outbred wtn Proportion",  prefix + "prop.outw", FLAT, AGE, 1,0,0,
      &TTDeletMutMapSH::getSibProportions,0);
  
  add("Half Sibs Proportion",    prefix + "prop.hsibs", FLAT, AGE, 2,0,0,
      &TTDeletMutMapSH::getSibProportions,0);
  
  add("Full Sibs Proportion",    prefix + "prop.fsibs", FLAT, AGE, 3,0,0,
      &TTDeletMutMapSH::getSibProportions,0);
  
  add("Selfed Proportion",       prefix + "prop.self", FLAT, AGE, 4,0,0,
      &TTDeletMutMapSH::getSibProportions,0);
}
// ----------------------------------------------------------------------------------------
void TTDeletMutMapFH::FHwrite()
{
  int nb_locus = this->_FHLinkedTrait->get_nb_mut();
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
    FILE<<"-1 ";
    for(int i = 0; i < nb_locus; i++)
      FILE<< s[i] << " " ;
    FILE<<"-1 -1 -1 -1"<< endl;
    
    FILE<<"-1 ";
    for(int i = 0; i < nb_locus; i++)
      FILE<< hs[i] << " " ;
    FILE<<"-1 -1 -1 -1"<< endl;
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
void TTDeletMutMapFH::FHread (string& filename)
{
  unsigned int nb_locus = _FHLinkedTrait->get_nb_mut();
  unsigned int patchNbr = _pop->getPatchNbr();
  TTDeletMutations_map* trait;
  
  ifstream FILE(filename.c_str(),ios::in);
  
  if(!FILE) fatal("could not open FSTAT input file \"%s\"\n",filename.c_str());
  
  unsigned int genot, age, sex, ped, origin, xline = 0;
  int pop;
  age_idx agex;
  Individual *ind;
  unsigned char all0, all1;
  bitstring *seq[2];  
  seq[0] = new bitstring(nb_locus);
  seq[1] = new bitstring(nb_locus);

  double* effects[2];
  int lnbr = 2;
  
  effects[0] = new double [nb_locus];
  effects[1] = new double [nb_locus];
  
  cout<<"file state: "<<FILE<<endl;
 
  string str;
  for (unsigned int i = 0; i < nb_locus+5; ++i) {
    FILE>>str;
  }
  cout<<"str: "<<str<<endl;
  while(FILE>>pop) {
    //FILE;
    cout<<"pop "<<pop<<endl;
    if(pop > (int)patchNbr)
      fatal("Patch number found in file exceeds number of patches in the population.\n");
    
    if(pop == -1) {
      
      for(unsigned int i = 0; i < nb_locus; ++i) {
        FILE>>effects[xline][i];
      }
      
      for(unsigned int i = 0; i < 4; ++i)
        FILE>>str;
      
      cout<<"read effects line "<<xline<<" last was "<<effects[xline][nb_locus-1]<<endl;
      xline++;
    }
    else {
    
      for(unsigned int i = 0; i < nb_locus; ++i) {
        FILE>>genot;
        
        all0 = (unsigned char) genot/10;
        all1 = (unsigned char) genot%10;
        
        if(all0 <= 2) {
          if(all0) seq[0]->set(i);
        } else {
          error("in DELET input file at line %i, locus %i : \
                first allele value %d is greater than 2!\n", lnbr, i+1, all0);
          fatal("Please check the input file.\n");
        }
        
        if(all1 <= 2){
          if(all1) seq[1]->set(i);
        } else {
          error("in DELET input file at line %i, locus %i : \
                second allele value %i is greater than 2!\n", lnbr, i+1, all1);
          fatal("Please check the input file.\n");
        }
      }
      
      FILE >> age >> sex >> ped >> origin;
      
      message("age %i sex %i ped %i origin %i\n", age , sex , ped , origin);
      
      agex = (age == ADULTS ? ADLTx : OFFSx);
      
      ind = _pop->makeNewIndividual(0, 0, static_cast<sex_t> (sex), origin - 1);
      ind->setPedigreeClass((unsigned char)ped);
      ind->setAge(age);
      trait = dynamic_cast<TTDeletMutations_map*> (ind->getTrait(_FHLinkedTraitIndex));
      trait->set_sequence(seq);
      
      ind->show_up();
      
      _pop->getPatch(pop-1)->add(static_cast<sex_t> (sex), agex, ind);
    }
    lnbr++;
    
  }
  cout<<"pop size after loading: "<<_pop->size()<<endl;
  FILE.close();  
  
  delete seq[0];
  delete seq[1];
  delete [] effects[0];
  delete [] effects[1];
}

