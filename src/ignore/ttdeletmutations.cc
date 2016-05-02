/**  $Id: ttdeletmutations.cc,v 1.8 2007/04/09 22:54:05 freg Exp $
*
*  @file ttdeletmutations.cc 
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
#include <iostream>
#include <iomanip>
#include <fstream>
#include "ttdeletmutations.h"
#include "Uniform.h"
#include "stathandler.cc"
#include "output.h"

float** TTDeletMutations::_effects = NULL;
void    TTDeletMutations::set_effects (float** fx) {_effects = fx;}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                          ******** TProtoDeletMutations ********/

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations::TProtoDeletMutations () 
: _nb_locus(0), _fitness_model(0), _fitness_scaling_factor(1), _init_freq(0), _mut_rate(0), 
_strength(0), _dominance(0), _continuous_effects(0), _viability_func_ptr(0), _stats(0), _writer(0),
_effects(0)
{
  set_paramset("deletmutations");
  get_paramset()->set_isRequired(false);
  
  add_parameter("delet_loci",INT,true,false,0,0);
  add_parameter("delet_fitness_model",INT,true,true,1,2);
  add_parameter("delet_mutation_rate",DBL,true,true,0,1);
  add_parameter("delet_sel_coef",DBL,true,true,0,1);
  add_parameter("delet_dom_coef",DBL,true,true,0,1);
  add_parameter("delet_init_freq",DBL,false,true,0,1);
  add_parameter("delet_continuous_effects",BOOL,false,false,0,0);
  add_parameter("delet_fitness_scaling_factor",DBL,false,false,0,0);
  
  add_parameter("delet_save_genotype",BOOL,false,false,0,0);
  add_parameter("delet_genot_dir",STR,false,false,0,0);
  add_parameter("delet_genot_logtime",INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations::TProtoDeletMutations (const TProtoDeletMutations& T) 
: _nb_locus(T._nb_locus), _fitness_model(T._fitness_model), _fitness_scaling_factor(T._fitness_scaling_factor), 
_init_freq(T._init_freq), _mut_rate(T._mut_rate), _strength(T._strength), _dominance(T._dominance), 
_continuous_effects(T._continuous_effects), _viability_func_ptr(T._viability_func_ptr), _stats(0), _writer(0),
_effects(0)
{
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoDeletMutations::~TProtoDeletMutations ()
{
  message("~TProtoDeletMutations()\n");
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
// init
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations::init ()
{  
  _nb_locus = (int)get_parameter_value("delet_loci");
  _mut_rate = get_parameter_value("delet_mutation_rate");
  _strength = get_parameter_value("delet_sel_coef");
  _dominance = get_parameter_value("delet_dom_coef");
  _continuous_effects = get_parameter("delet_continuous_effects")->isSet();
  _fitness_model = (int)get_parameter_value("delet_fitness_model");
  
  if( (_init_freq = get_parameter_value("delet_init_freq")) == -1.0)
    _init_freq = 0;

  if( (_fitness_scaling_factor = get_parameter_value("delet_fitness_scaling_factor")) == -1.0)
	_fitness_scaling_factor = 1.0;
  
  switch(_fitness_model) {
	case 1:
	{
	  if(_continuous_effects)
		_viability_func_ptr = &TTDeletMutations::viability_multi_continuous;
	  else
		_viability_func_ptr = &TTDeletMutations::viability_multi;
	  break;
	}
	case 2:
	{
	  if(_continuous_effects)
		_viability_func_ptr = &TTDeletMutations::viability_epist_continuous;
	  else
		_viability_func_ptr = &TTDeletMutations::viability_epist;
	  break;
	}
  }
  
  if(_effects != NULL) {
	delete [] _effects[0];
	delete [] _effects[1];
    delete [] _effects;
  }
  _effects = NULL;
  
  if(_continuous_effects) set_effects();
}
// ----------------------------------------------------------------------------------------
// set_effects
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations::set_effects()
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
  
  for(int i = 0; i < _nb_locus; ++i){
	_effects[1][i] = -1.0 * _strength * log(1.0 - RAND::Uniform()); //homozygote effect: s
	dom = exp(-1.0*_effects[1][i]*k)/2.0; //scaling of h on s
	_effects[0][i] = dom * _effects[1][i]; //heterozygote effect: hs
  }
  //set the TTDeletMutations global var:
  TTDeletMutations::set_effects(_effects);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations::loadStatServices ( StatServices* loader ) 
{
  if(_stats != NULL) 
    delete _stats;
  
  _stats = new TTDeletMutationsSH(this);
  
  loader->attach(_stats);
}// ----------------------------------------------------------------------------------------
 // loadFileServices
 // ----------------------------------------------------------------------------------------
void TProtoDeletMutations::loadFileServices  (FileServices* loader)
{ 
  //writer
  if(get_parameter("delet_save_genotype")->isSet()) {
    
    if(_writer == NULL) _writer = new TTDeletMutationsFH(this);
    
    Param* param = get_parameter("delet_genot_logtime");
    
    int logtime = (param->isSet() ? (int)param->get_value() : 0);
    
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    _writer->set(true, (logtime != 0), 1, logtime, 0, get_parameter("delet_genot_dir")->get_arg(),this);
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTDeletMutations* TProtoDeletMutations::hatch ( )
{
  TTDeletMutations* new_trait = new TTDeletMutations();
  
  new_trait->set_nb_locus(_nb_locus);
  new_trait->set_init_freq(_init_freq);
  new_trait->set_fitness_model(_fitness_model);
  new_trait->set_fitness_scaling_factor(_fitness_scaling_factor);
  new_trait->set_dominance(_dominance);
  new_trait->set_strength(_strength);
  new_trait->set_viability_func_ptr(_viability_func_ptr);
  new_trait->set_continuous_effects(_continuous_effects);
  new_trait->set_mut_rate(_mut_rate);
  
  return new_trait;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TProtoDeletMutations::store_data (BinaryStorageBuffer* saver)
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
bool TProtoDeletMutations::retrieve_data (BinaryStorageBuffer* reader)
{
  int dummy_int;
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
    TTDeletMutations::set_effects(_effects);
  }
  return true;
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTDeletMutations ********/

// ----------------------------------------------------------------------------------------
// Destructor
// ----------------------------------------------------------------------------------------
TTDeletMutations::~TTDeletMutations()
{  
  if(sequence != NULL) {
    
	delete [] sequence[0];
	
	delete [] sequence[1];
	
	delete [] sequence;
	
	sequence = NULL;
  }
  
}
// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTDeletMutations& TTDeletMutations::operator=(const TTrait& T)
{
  const TTDeletMutations& TD = dynamic_cast<const TTDeletMutations&> (T);
  if(this != &TD) {
    
    _nb_locus = TD._nb_locus;
    _fitness_model = TD._fitness_model;
    _fitness_scaling_factor = TD._fitness_scaling_factor;
    _init_freq = TD._init_freq;
    _mut_rate = TD._mut_rate;
    _strength = TD._strength;
    _dominance = TD._dominance;
    _continuous_effects = TD._continuous_effects;
    _viability_func_ptr = TD._viability_func_ptr;
    //deallocate any previous sequence memory:
    reset();
    //allocate squence memory:
    init();
    //copy sequence:
    memcpy(sequence[0],TD.sequence[0],_nb_locus);
    memcpy(sequence[1],TD.sequence[1],_nb_locus);
    
    set_nb_htz_mutations();
    set_nb_hmz_mutations();
    _nb_mutations = _nb_htz_mutations + 2*_nb_hmz_mutations;
    set_value();
  }
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTDeletMutations::operator==(const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;

  const TTDeletMutations& TD = dynamic_cast<const TTDeletMutations&> (T);
  if(this != &TD) {
    if(_nb_locus != TD._nb_locus) return false; //the only really important...
    if(_fitness_model != TD._fitness_model) return false;
    if(_mut_rate != TD._mut_rate) return false;
    if(_strength != TD._strength) return false;
    if(_dominance != TD._dominance) return false;
    if(_continuous_effects != TD._continuous_effects) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTDeletMutations::operator!=(const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTDeletMutations::init ()
{  
  if(sequence != NULL) fatal("TTDeletMutations::init::sequence is not NULL !\n");

  sequence = new unsigned char* [2];
  sequence[0] = new unsigned char[_nb_locus]; //this strand stores the heterozygotes (state 1)
  sequence[1] = new unsigned char[_nb_locus]; //this one, tells if the locus is homozygote (state 1)
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTDeletMutations::reset ()
{
  if(sequence != NULL) {
  
	delete [] sequence[0];
	
	delete [] sequence[1];
	
	delete [] sequence;
	
	sequence = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTDeletMutations::init_sequence ()
{
  if(sequence == NULL) {
	sequence = new unsigned char* [2];
	sequence[0] = new unsigned char[_nb_locus];
	sequence[1] = new unsigned char[_nb_locus];
  }
  
  for(int i = 0; i < _nb_locus; i++) 
	sequence[0][i] = sequence[1][i] = 0;
  
  unsigned int nb_mut, locus;
  unsigned char strand;
  
  if(_init_freq == -1.0)
	nb_mut = RAND::Uniform(_nb_locus*2);
  else
	nb_mut = (unsigned int)(_init_freq*_nb_locus*2);

  for(unsigned int i = 0; i < nb_mut; i++) {
	locus = RAND::Uniform(_nb_locus);
    //check if the locus is not already homozygote:
	while(sequence[1][locus])
	  locus = RAND::Uniform(_nb_locus);
    
	strand = sequence[0][locus]; //is 0 if no mut (we already checked for homozgte), 1 otherwise
	sequence[strand][locus] = 1; //add a mut to the right strand
	sequence[0][locus] ^= strand; //reset the hetero strand, becomes 0 if was 1, remains 1 if was 0
  
  }

  _nb_mutations = nb_mut;
  
  set_nb_htz_mutations();
  set_nb_hmz_mutations();
//  check_double_true();
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTDeletMutations::inherit (TTrait* mother, TTrait* father)
{
  if(mother->get_type() != _type || father->get_type() != _type) 
	fatal("TTDeletMutations::inherit::wrong parent's trait _type \n");
   
  unsigned char** mother_seq = (unsigned char**)mother->get_sequence();
  unsigned char** father_seq = (unsigned char**)father->get_sequence();
  
  unsigned char nbMut;

  //reset the mutation counter:
  _nb_mutations = 0;
  
  for(int i = 0; i < _nb_locus; ++i) {
	
//	nbMut = (mother_seq[0][i] & RAND::RandBool()) | mother_seq[1][i];
//	
//	nbMut += (father_seq[0][i] & RAND::RandBool()) | father_seq[1][i];
	
	nbMut =  ( !(mother_seq[0][i] | mother_seq[1][i]) ? 0 : mother_seq[1][i] ? 1 : (mother_seq[0][i] & RAND::RandBool()) );
	
	nbMut += ( !(father_seq[0][i] | father_seq[1][i]) ? 0 : father_seq[1][i] ? 1 : (father_seq[0][i] & RAND::RandBool()) );

	sequence[0][i] = nbMut % 2;
	sequence[1][i] = nbMut >> 1;
	
	_nb_mutations += nbMut;
  }
//  check_double_true();
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTDeletMutations::mutate ()
{
  unsigned int NbMut, mutLocus;
  unsigned char strand;
  
  //set_nb_mutations(); <- already set in inherit()!!
  
  NbMut = RAND::Poisson(2*_nb_locus*_mut_rate);
  //reduce the number of mut to proceed to the max possible mut:
  if( NbMut > (2 * _nb_locus) - _nb_mutations ) NbMut = (2 * _nb_locus) - _nb_mutations;
  
  while(NbMut != 0) {
	mutLocus = RAND::Uniform( _nb_locus);
	//find a locus which is not a deleterious homozygote:
	while(sequence[1][mutLocus])
	  mutLocus = RAND::Uniform( _nb_locus);
	//choose the strand, will be 1 if already heterozygote, 0 if no mutation present at the locus
	strand = sequence[0][mutLocus];
	//set the flag:
	sequence[strand][mutLocus] = 1;
	//reset the heterozygous flag, becomes 0 if was 1, remains 1 if was 0
	sequence[0][mutLocus] ^= strand;
	//we added a mutation, increment the counter:
	_nb_mutations++;
	NbMut--;
  }
  set_nb_htz_mutations();
  set_nb_hmz_mutations();
//  check_double_true();
}
// ----------------------------------------------------------------------------------------
// set_nb_mutations
// ----------------------------------------------------------------------------------------
void TTDeletMutations::set_nb_mutations ()
{
  _nb_mutations = 0;
  
  for(int i = 0; i < _nb_locus; ++i)
	_nb_mutations += sequence[0][i] + sequence[1][i]*2;
}
// ----------------------------------------------------------------------------------------
// set_nb_htz_mutations
// ----------------------------------------------------------------------------------------
void TTDeletMutations::set_nb_htz_mutations ()
{
  _nb_htz_mutations = 0;
  
  for(int i = 0; i < _nb_locus; ++i)
	_nb_htz_mutations += sequence[0][i];
}
// ----------------------------------------------------------------------------------------
// set_nb_hmz_mutations
// ----------------------------------------------------------------------------------------
void TTDeletMutations::set_nb_hmz_mutations ()
{
  _nb_hmz_mutations = 0;
  
  for(int i = 0; i < _nb_locus; ++i)
	_nb_hmz_mutations += sequence[1][i];
}
// ----------------------------------------------------------------------------------------
// check_double_true
// ----------------------------------------------------------------------------------------
void TTDeletMutations::check_double_true ()
{
  
  for(int i = 0; i < _nb_locus; ++i)
	if( sequence[1][i] && sequence[0][i])
      fatal("TTDeletMutations::check_double_true::true (%i)!!!\n0:%s\n1:%s\n",i,(const char*)sequence[0],(const char*)sequence[1]);
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTDeletMutations::viability_multi()
{
  //w = (1-s)^hmz * (1-hs)^htz
  return ( pow( 1.0 - _strength, (double)_nb_hmz_mutations ) *
		   pow( 1.0 - (_dominance * _strength), (double)_nb_htz_mutations) *
		   _fitness_scaling_factor );
}
// ----------------------------------------------------------------------------------------
// viability_epist
// ----------------------------------------------------------------------------------------
double TTDeletMutations::viability_epist()
{
  //w = 1 - s(hmz + h*htz)
  return 1.0 - _strength * (_nb_hmz_mutations + _dominance * _nb_htz_mutations) * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
// viability_multi
// ----------------------------------------------------------------------------------------
double TTDeletMutations::viability_multi_continuous()
{
  //w = (1-s)^hmz * (1-hs)^htz
  double fitness = 1.0;
  
  for(int i = 0; i < _nb_locus; ++i)
	fitness *= (1.0f - sequence[0][i]*_effects[0][i]) * (1.0f - sequence[1][i]*_effects[1][i]);
  
  return fitness * _fitness_scaling_factor;
}
// ----------------------------------------------------------------------------------------
// viability_epist
// ----------------------------------------------------------------------------------------
double TTDeletMutations::viability_epist_continuous()
{
  //w = 1 - s(hmz + h*htz)
  double fitness = 1.0;
  
  for(int i = 0; i < _nb_locus; ++i)
	fitness -= sequence[0][i]*_effects[0][i] + sequence[1][i]*_effects[1][i];
  
  return fitness * _fitness_scaling_factor;
}

// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTDeletMutations::show_up ()
{
  message("\
Trait's type: delet\n\
       value: %d\n\
        loci: %i\n\
nb mutations: %i\n\
  nb hmz mut: %i\n\
  nb htz mut: %i\n\
    sequence: \n",get_value(),_nb_locus,get_nb_mutations(),get_nb_hmz_mutations(),get_nb_htz_mutations());
  cout<<"value: "<<get_value()<<"\nloci: "<<_nb_locus<<"\nnb mutations: "<<get_nb_mutations()<<endl;
  for(int i = 0; (i < _nb_locus && i < 16); i++)
	message("%i ",(int)sequence[0][i]);
  message("\n");
  for(int i = 0; (i < _nb_locus && i < 16); i++)
	message("%i ",(int)sequence[1][i]);
  message("\n");
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** StatHandler ********/

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTDeletMutationsSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTDeletMutationsSH::setStatRecorders ");
#endif
  if(token.compare("deletstats") == 0 || token.compare("delet") == 0) {
    
    setStatsForDeletMutations();
	
  } else if(token.compare("heterosis") == 0) {
	
      add("Heterosis","heterosis",FLAT,ADULTS,0,&TTDeletMutationsSH::getInbreedingCosts,0,0,0);
	
  } else if(token.compare("Btheta") == 0) {
	
      add("Inbred Fecundity","b.theta",FLAT,ADULTS,1,0,&TTDeletMutationsSH::getMeanFecWithPatchMate,0,0);
	
  } else if(token.compare("Balpha") == 0) {
	
      add("Outbred Fecundity","b.alpha",FLAT,ADULTS,0,0,&TTDeletMutationsSH::getMeanFecWithPatchMate,0,0);
	
  } else if(token.compare("load") == 0) {
	
      add("Genetic Load","load",FLAT,ADULTS,0,&TTDeletMutationsSH::getLoad,0,0,0);
	
  } else if(token.compare("viability") == 0) {
	
      add("Offspring Viability","off.viab",FLAT,ADULTS,0,&TTDeletMutationsSH::getMeanOffsprgViability,0,0,0);
	  //      add("Viability","adults","adlt.viab",FLAT,ADULTS,0,&TTDeletMutationsSH::getMeanViability,0,0,0);
      add("Outbreds Viability","viab.outb",FLAT,ADULTS,0,0,0,&TTDeletMutationsSH::getViability,&TTDeletMutationsSH::setViability);
      add("Inbreds Viability","viab.outw",FLAT,ADULTS,1,0,0,&TTDeletMutationsSH::getViability,0);
      add("Half Sibs Viability","viab.hsibs",FLAT,ADULTS,2,0,0,&TTDeletMutationsSH::getViability,0);
      add("Full Sibs Viability","viab.fsibs",FLAT,ADULTS,3,0,0,&TTDeletMutationsSH::getViability,0);
      add("Selfed Viability","viab.self",FLAT,ADULTS,4,0,0,&TTDeletMutationsSH::getViability,0);
	  add("Outbred btw Proportion","prop.outb",FLAT,OFFSPRG,0,0,0,&TTDeletMutationsSH::getSibProportions,0);
	  add("Outbred wtn Proportion","prop.outw",FLAT,OFFSPRG,1,0,0,&TTDeletMutationsSH::getSibProportions,0);
	  add("Half Sibs Proportion","prop.hsibs",FLAT,OFFSPRG,2,0,0,&TTDeletMutationsSH::getSibProportions,0);
	  add("Full Sibs Proportion","prop.fsibs",FLAT,OFFSPRG,3,0,0,&TTDeletMutationsSH::getSibProportions,0);
	  add("Selfed Proportion","prop.self",FLAT,OFFSPRG,4,0,0,&TTDeletMutationsSH::getSibProportions,0);
	  
	  
	  
  } else if(token.compare("meanviab") == 0) {
    
      add("Offspring Viability","off.viab",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getMeanOffsprgViability,0,0,0);
      add("Adults Viability","adlt.viab",FLAT,ADULTS,0,&TTDeletMutationsSH::getMeanViability,0,0,0);
    
  } else if(token.compare("lethalequiv") == 0) {
	
      add("Lethal Equivalents","lethequ",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getLethalEquivalents,0,0,0);
    
  } else
	return false;

  return true;
}
// ----------------------------------------------------------------------------------------
void TTDeletMutationsSH::setStatsForDeletMutations()
{
  
    add("Delet freq","off.delfreq",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getOffsprgMeanDeletAllFreq,0,0,&TTDeletMutationsSH::setOffsprgDeletStats);
    add("Delet Hmz","off.delhmz",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getOffsprgMeanDeletAllHmz,0,0,0);
    add("Delet Htz","off.delhtz",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getOffsprgMeanDeletAllHtz,0,0,0);
    //add("Delet Nbr","off.delnb",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getOffsprgDeletAllPerGenome,0,0,0);
    add("Fixed Mutations - Global","off.delfix",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getFixedDeletLoci,0,0,0);
    add("Fixed Mutations - Local","off.delfixp",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getFixedDeletLociPerPatch,0,0,0);
    add("Segregating Mutations - Global","off.delsegr",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getSegregatingDeletLoci,0,0,0);
    add("Segregating Mutations - Local","off.delsegrp",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getSegregatingDeletLociPerPatch,0,0,0);
    //add("Delet Fst","off.delfst",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getOffsprgDeletFst,0,0,0);
    add("Lethal Equivalents","lethequ",FLAT,OFFSPRG,0,&TTDeletMutationsSH::getLethalEquivalents,0,0,0);

    //add("Delet freq","adults","adlt.delfreq",FLAT,ADULTS,0,&TTDeletMutationsSH::getAdultMeanDeletAllFreq,0,0,0);
    //add("Delet Hmz","adults","adlt.delhmz",FLAT,ADULTS,0,&TTDeletMutationsSH::getMeanDeletAllHmz,0,0,0);
    //add("Delet Htz","adults","adlt.delhtz",FLAT,ADULTS,0,&TTDeletMutationsSH::getMeanDeletAllHtz,0,0,0);
    //add("Delet Nbr","adults","adlt.delnb",FLAT,ADULTS,0,&TTDeletMutationsSH::getAdultsDeletAllPerGenome,0,0,0);
    add("Heterosis","heterosis",FLAT,ADULTS,0,&TTDeletMutationsSH::getInbreedingCosts,0,0,0);
    add("Genetic Load","load",FLAT,ADULTS,0,&TTDeletMutationsSH::getLoad,0,0,0);
	add("Offspring Viability","off.viab",FLAT,OFFSPRG,0,0,0,&TTDeletMutationsSH::getViability,0);
}
// ----------------------------------------------------------------------------------------
void TTDeletMutationsFH::FHwrite()
{ /**The file format is FSTAT-like. The file extension is ".del".*/
  int nb_locus = _trait->get_nb_locus();
  int patchNbr = get_pop_ptr()->getPatchNbr();
  unsigned char** seq;
  Patch* current_patch;
  Individual *ind;
  
  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + get_extension();
  
#ifdef _DEBUG_
  message("TTNeutralGenesFH::FHwrite (%s)\n",filename.c_str());
#endif
  
  ofstream FILE (filename.c_str(), ios::out);
  
  if(!FILE) fatal("could not open DELET output file!!\n");
  
  FILE<<patchNbr<<" "<<nb_locus<<" "<<2<<" "<<1<<"\n";
  

  if(_trait->get_iscontinuous()){
    float *s = _trait->get_s_continous();
    float *hs = _trait->get_hs_continous();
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
	  seq = (unsigned char**)ind->getTrait(_TTidx)->get_sequence();
	  
      for(int k = 0; k < nb_locus; ++k)
        FILE << (seq[0][k] ? "12" : seq[1][k] ? "22" : "11") << " ";

	  FILE << OFFSPRG << " " << FEM << " " << ind->getID()<<endl;
	}
    
    for (unsigned int j = 0, size = current_patch->size(MAL, OFFSx); j < size; ++j) {
	  
	  FILE<<i+1<<" ";
	  ind = current_patch->get(MAL, OFFSx, j);
	  seq = (unsigned char**)ind->getTrait(_TTidx)->get_sequence();
	  
      for(int k = 0; k < nb_locus; ++k)
        FILE << (seq[0][k] ? "12" : seq[1][k] ? "22" : "11") << " ";
      
	  FILE << OFFSPRG << " " << MAL << " " << ind->getID()<<endl;
	}
    
	for (unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
      
      FILE<<i+1<<" ";
	  ind = current_patch->get(FEM, ADLTx, j);
	  seq = (unsigned char**)ind->getTrait(_TTidx)->get_sequence();
	  
      for(int k = 0; k < nb_locus; ++k)
        FILE << (seq[0][k] ? "12" : seq[1][k] ? "22" : "11") << " ";
      
	  FILE << ADULTS << " " << FEM << " " << ind->getID()<<endl;
    }
    
    for (unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
      
      FILE<<i+1<<" ";
	  ind = current_patch->get(MAL, ADLTx, j);
	  seq = (unsigned char**)ind->getTrait(_TTidx)->get_sequence();
	  
      for(int k = 0; k < nb_locus; ++k)
        FILE << (seq[0][k] ? "12" : seq[1][k] ? "22" : "11") << " ";
      
	  FILE << ADULTS << " " << MAL << " " << ind->getID()<<endl;
    }
  }
  
  FILE.close();
  
}

