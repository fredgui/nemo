/**  $Id: modifier_with_mutation.cc,v 1.4 2013-02-01 10:00:43 fred Exp $
 *
 *  @file modifier_with_mutation.cc
 *  Nemo-mod
 *
 *   Copyright (C) 2010-11 Frederic Guillaume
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
 *  created on @date 17.06.2010
 * 
 *  @author fred
 */

#include "modifier.h"
#include "Uniform.h"
#include "stathandler.cc"
#include "output.h"

bool mutIsWithinRange(double mut);

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TProtoModifier_mut ******

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoModifier_mut::TProtoModifier_mut() 
: _mut_rate(0), _rho_mut_rate(0), _rho_stdev(0), _rho_cor(0), _beta1(0), _beta2(0), _c(0),
  _r(0), _R(0), _p(0), _stats(0), _writer(0)
{
  _type = "modmu";
  set_paramset("modifier", false, this);
  
  add_parameter("modmut_noise_frequency", DBL, false, true, 0, 1);
  add_parameter("modmut_mutation_rate",DBL,true,true,0,1);
  add_parameter("modmut_rho_mutation_rate",DBL,true,true,0,1);
  add_parameter("modmut_rho_mutation_cor",DBL,false,true,0,1);
  add_parameter("modmut_rho_mutation_stdev",DBL,false,true,0,1);
  add_parameter("modmut_recombination_rates",MAT,true,true,0,0.5);
  add_parameter("modmut_init_freq",MAT,true,true,0,1);
  add_parameter("modmut_alpha",MAT,true,true,0,1);
  add_parameter("modmut_delta_alpha",MAT,true,true,0,1);
  add_parameter("modmut_rho",MAT,true,true,0,1);
  add_parameter("modmut_beta1",DBL,true,true,0,1);
  add_parameter("modmut_c",DBL,true,true,0,1);
  add_parameter("modmut_n",DBL,true,false,0,0);
  add_parameter("modmut_save", BOOL, false, false, 0, 0);
  add_parameter("modmut_dir", STR, false, false, 0, 0);
  add_parameter("modmut_logtime", INT, false, false, 0, 0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoModifier_mut::TProtoModifier_mut(const TProtoModifier_mut& T)
: _mut_rate(T._mut_rate), _rho_mut_rate(T._rho_mut_rate), _rho_stdev(T._rho_stdev), 
  _rho_cor(T._rho_cor), _beta1(T._beta1), _beta2(T._beta2), _c(T._c),_r(T._r), 
  _R(T._R), _p(T._p), _stats(0), _writer(0)
{ 
  _init_freq[0] = T._init_freq[0];
  _init_freq[1] = T._init_freq[1];
  _init_freq[2] = T._init_freq[2];
  _alpha[0] = T._alpha[0];
  _alpha[1] = T._alpha[1];
  _delta_alpha[0] = T._delta_alpha[0];
  _delta_alpha[1] = T._delta_alpha[1];
  _rho[0] = T._rho[0];
  _rho[1] = T._rho[1];
  _n[0] = T._n[0];
  _n[1] = T._n[1];
  
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoModifier_mut::~TProtoModifier_mut() 
{
  if(_stats) delete _stats;
  if(_writer) delete _writer;
}

// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoModifier_mut::setParameters ()
{
  TMatrix tmp;
  
  _mut_rate = get_parameter_value("modmut_mutation_rate");
  _rho_mut_rate = get_parameter_value("modmut_rho_mutation_rate");
  
  get_parameter("modmut_recombination_rates")->getMatrix(&tmp);
  _r = tmp.get(0, 0); _R = tmp.get(0, 1);
  
  get_parameter("modmut_init_freq")->getMatrix(&tmp);
  _init_freq[0] = tmp.get(0, 0);  _init_freq[1] = tmp.get(0, 1); //  _init_freq[2] = tmp.get(0, 2); 

  get_parameter("modmut_alpha")->getMatrix(&tmp);
  _alpha[0] = tmp.get(0, 0); _alpha[1] = tmp.get(0, 1);
  
  get_parameter("modmut_delta_alpha")->getMatrix(&tmp);
  _delta_alpha[0] = tmp.get(0, 0); _delta_alpha[1] = tmp.get(0, 1);

  get_parameter("modmut_rho")->getMatrix(&tmp);
  _rho[0] = tmp.get(0, 0); _rho[1] = tmp.get(0, 1);
  
  _beta1 = get_parameter_value("modmut_beta1");
  _beta2 = 1 - _beta1;
  
  _c = get_parameter_value("modmut_c");
  

  if (get_parameter("modmut_n")->isMatrix()) {

    get_parameter("modmut_n")->getMatrix(&tmp);
    _n[0] = tmp.get(0, 0); _n[1] = tmp.get(0, 1); 

  } else {
    _n[0] = get_parameter_value("modmut_n");
    _n[1] = _n[0];
  }
  
  if(get_parameter("modmut_noise_frequency")->isSet())
    _p = get_parameter_value("modmut_noise_frequency");
  else
    _p = -1;
  
  if(get_parameter("modmut_rho_mutation_stdev")->isSet())
    _rho_stdev = get_parameter_value("modmut_rho_mutation_stdev");
  else 
    _rho_stdev = 0.2;
  
  if(get_parameter("modmut_rho_mutation_cor")->isSet())
    _rho_cor = get_parameter_value("modmut_rho_mutation_cor");
  else 
    _rho_cor = 0.0;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoModifier_mut::loadStatServices ( StatServices* loader )
{
  //allocate the stat handler
  if(_stats == NULL)
    _stats = new TTModifier_mutSH(this);
  if(_stats != NULL) loader->attach(_stats);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoModifier_mut::loadFileServices ( FileServices* loader )
{
  if ( get_parameter("modmut_save")->isSet() ) {
  
    if (!_writer) _writer = new TTModifier_mutFH(this);
    
    _writer->set(true, true, 1, (int)get_parameter_value("modmut_logtime"), 0, 
                 get_parameter("modmut_dir")->getArg(), this);

    loader->attach(_writer);

  } else {
    
    if (_writer) {
      delete _writer;
      _writer = NULL;
    }
    
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTModifier_mut* TProtoModifier_mut::hatch ( )
{
  TTModifier_mut* new_trait = new TTModifier_mut();
  
  new_trait->set_mut_rate(_mut_rate);
  new_trait->set_rho_params(_rho_mut_rate, _rho_stdev, _rho_cor);
  new_trait->set_init_freq(_init_freq);
  new_trait->set_alpha(_alpha);
  new_trait->set_delta_alpha(_delta_alpha);
  new_trait->set_rho(_rho);
  new_trait->set_beta1(_beta1);
  new_trait->set_c(_c);
  new_trait->set_n(_n);
  new_trait->set_r(_r);
  new_trait->set_R(_R);
  new_trait->set_noise_params(_p);
  
  return new_trait;
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_mut ******

// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TTModifier_mut::TTModifier_mut (const TTModifier_mut& T) : _mut_rate(T._mut_rate), _rho_mut_rate(T._rho_mut_rate),
_rho_stdev(T._rho_stdev), _rho_cor(T._rho_cor), _beta1(T._beta1), _beta2(T._beta2), _c(T._c),
_r(T._r), _R(T._R), _p(T._p), _inheritFuncPtr(T._inheritFuncPtr), _phenotype(T._phenotype)
{ 
  _init_freq[0] = T._init_freq[0];
  _init_freq[1] = T._init_freq[1];
  _alpha[0] = T._alpha[0];
  _alpha[1] = T._alpha[1];
  _delta_alpha[0] = T._delta_alpha[0];
  _delta_alpha[1] = T._delta_alpha[1];
  _init_rho[0] = T._init_rho[0];
  _init_rho[1] = T._init_rho[1];
  _n[0] = T._n[0];
  _n[1] = T._n[1];
  _invn[0] = T._invn[0];
  _invn[1] = T._invn[1];
}
// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTModifier_mut& TTModifier_mut::operator= (const TTrait& T)
{
  const TTModifier_mut& TD = dynamic_cast<const TTModifier_mut&> (T);
  
  if(this != &TD) {
    _mut_rate = TD._mut_rate;
    _rho_mut_rate = TD._rho_mut_rate;
    _sequence[0] = TD._sequence[0];
    _sequence[1] = TD._sequence[1];
    _rho[0] = TD._rho[0];
    _rho[1] = TD._rho[1];
    _phenotype = TD._phenotype;
    _p = TD._p;
    _inheritFuncPtr = TD._inheritFuncPtr;
    _n[0] = TD._n[0];
    _n[1] = TD._n[1];
    _invn[0] = TD._invn[0];
    _invn[1] = TD._invn[1];
  }
  
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTModifier_mut::operator== (const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTModifier_mut::operator!= (const TTrait& T)
{
  if( !((*this) == T) )
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTModifier_mut::set_noise_params (double val)
{
  if(val > 0) {
    _p = val;
    _inheritFuncPtr = &TTModifier_mut::inherit_Noise;
  } else {
    _p = -1;
    _inheritFuncPtr = &TTModifier_mut::inherit_noNoise;
  }
  
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTModifier_mut::set_value ( )
{
  _phenotype = fitness();
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTModifier_mut::init_sequence ()
{
  _rho[0] = _init_rho[0];
  _rho[1] = _init_rho[1];
  if(_p == -1) {
    _sequence[0] = RAND::Uniform() > _init_freq[0]; //allele 1 is '0', init freq given for allele 1
    _sequence[1] = RAND::Uniform() > _init_freq[1];
  } else {
    _sequence[0] = RAND::Uniform() > _p; //_p is proba to be wild-type, i.e. allele 0
    _sequence[1] = _sequence[0];
  }
}
// ----------------------------------------------------------------------------------------
// inherit_noNoise
// ----------------------------------------------------------------------------------------
void TTModifier_mut::inherit_noNoise (TTrait* mother, TTrait* father)
{
  unsigned char* prog[2];
  prog[0] = (unsigned char*)mother->get_sequence();
  prog[1] = (unsigned char*)father->get_sequence();
  
  double* rho[2];
  rho[0] = (dynamic_cast<TTModifier_mut*> (mother))->get_rho();
  rho[1] = (dynamic_cast<TTModifier_mut*> (father))->get_rho();
  
  bool rec[2];
  bool start = RAND::RandBool();
  
  rec[0] =  RAND::Uniform() < _r;
  rec[1] =  RAND::Uniform() < _R;
  
  _rho[0] = rho[start][0];
  _rho[1] = rho[start][1];
  
  if(rec[0] + rec[1] == 0) {
   
    _sequence[0] = prog[start][0];
    _sequence[1] = prog[start][1];
    
  } else {

    start ^= rec[0];
    _sequence[0] = prog[start][0];
    start ^= rec[1];
    _sequence[1] = prog[start][1]; 
  
  }
 
}
// ----------------------------------------------------------------------------------------
// inherit_Noise
// ----------------------------------------------------------------------------------------
void TTModifier_mut::inherit_Noise (TTrait* mother, TTrait* father)
{
  double* rho[2];
  rho[0] = (dynamic_cast<TTModifier_mut*> (mother))->get_rho();
  rho[1] = (dynamic_cast<TTModifier_mut*> (father))->get_rho();
  
  bool start = RAND::RandBool();
  
  _rho[0] = rho[start][0];
  _rho[1] = rho[start][1];
  
  _sequence[0] = (RAND::Uniform() > _p); //_p is proba to be wild-type, i.e. allele 0
  _sequence[1] = _sequence[0];
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTModifier_mut::mutate ()
{
  double efx[2];
  double mut[2];
  
  if(RAND::Uniform() < _rho_mut_rate) {
    
    do{
      RAND::BivariateGaussian(_rho_stdev, _rho_stdev, _rho_cor, &efx[0], &efx[1]);
    
      mut[0] = _rho[0] + efx[0];
      mut[1] = _rho[1] + efx[1];
      
    }while(!mutIsWithinRange(mut[0]) || !mutIsWithinRange(mut[1]));
    
    _rho[0] = mut[0];
    _rho[1] = mut[1];
    
  }
  
  if(_p == -1 && _mut_rate != 0) { //only for non-noisy phenotypes
    _sequence[0] ^= (RAND::Uniform() < _mut_rate);
    _sequence[1] ^= (RAND::Uniform() < _mut_rate);
  }
}
// ----------------------------------------------------------------------------------------
bool mutIsWithinRange(double mut)
{
  return (mut <= 1 && mut >= 0);
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTModifier_mut::show_up ()
{
  message("\n  Trait type: modifier\n\
          fitness: %f\n\
          genotype: %d %d %u %u\n",*(double*)getValue(),_rho[0], _rho[1],
          (unsigned int)_sequence[0],(unsigned int)_sequence[1]);
  }


/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_mutSH ******

// ----------------------------------------------------------------------------------------
// setStatRecorders
// ----------------------------------------------------------------------------------------
bool TTModifier_mutSH::setStatRecorders (string& token) 
{
  
  if(token == "adlt.mod") {
    add("", "adlt.RhoA",  FLAT, ADULTS, 0, 0, 0, &TTModifier_mutSH::getRho, &TTModifier_mutSH::setAdltAlleleFreq);
    add("", "adlt.RhoB",  FLAT, ADULTS, 1, 0, 0, &TTModifier_mutSH::getRho, 0);
    add("", "adlt.fA1",   FLAT, ADULTS, 0, 0, 0, &TTModifier_mutSH::getFreq,0);
    add("", "adlt.fB1",   FLAT, ADULTS, 1, 0, 0, &TTModifier_mutSH::getFreq,0);
    add("", "adlt.T1",    FLAT, ADULTS, 0, 0, 0, &TTModifier_mutSH::getAdltPhenot, 0);
    add("", "adlt.T2",    FLAT, ADULTS, 1, 0, 0, &TTModifier_mutSH::getAdltPhenot, 0);
  } else if(token == "off.mod") {
    add("", "off.RhoA",  FLAT, OFFSPRG, 0, 0, 0, &TTModifier_mutSH::getRho, &TTModifier_mutSH::setOffAlleleFreq);
    add("", "off.RhoB",  FLAT, OFFSPRG, 1, 0, 0, &TTModifier_mutSH::getRho, 0);
    add("", "off.fA1",   FLAT, OFFSPRG, 0, 0, 0, &TTModifier_mutSH::getFreq,0);
    add("", "off.fB1",   FLAT, OFFSPRG, 1, 0, 0, &TTModifier_mutSH::getFreq,0);
    add("", "off.T1",    FLAT, OFFSPRG, 0, 0, 0, &TTModifier_mutSH::getOffPhenot, 0);
    add("", "off.T2",    FLAT, OFFSPRG, 1, 0, 0, &TTModifier_mutSH::getOffPhenot, 0);
  } else
    return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setAlleleFreq
// ----------------------------------------------------------------------------------------
void TTModifier_mutSH::setAlleleFreq (age_idx AGE)
{
  unsigned int nb_patch = _pop->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTModifier_mut* trait;
  double meanA = 0, meanB = 0, meanRhoA = 0, meanRhoB = 0;
  unsigned int Fcnt = 0, Mcnt = 0;
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _pop->getPatch(i);
    
    if( (msize = patch->size(MAL, AGE)) + (fsize = patch->size(FEM, AGE)) == 0) continue;
    
    Fcnt += fsize;
    Mcnt += msize;
    
    for(unsigned int f = 0; f < fsize; ++f) {
      trait = dynamic_cast<TTModifier_mut*> (patch->get(FEM, AGE, f)->getTrait(_SHLinkedTraitIndex));
      meanA += (double)(*(unsigned char*)trait->get_allele(0, 0));
      meanB += (double)(*(unsigned char*)trait->get_allele(1, 0));
      meanRhoA += trait->get_rho()[0];
      meanRhoB += trait->get_rho()[1];
    }
    
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = dynamic_cast<TTModifier_mut*> (patch->get(MAL, AGE, m)->getTrait(_SHLinkedTraitIndex));
      meanA += (double)(*(unsigned char*)trait->get_allele(0, 0));
      meanB += (double)(*(unsigned char*)trait->get_allele(1, 0));
      meanRhoA += trait->get_rho()[0];
      meanRhoB += trait->get_rho()[1];
    }
  }
  
  _frequencies[0] = ((Fcnt + Mcnt) != 0 ? meanA / (Fcnt + Mcnt) : nanf("NULL"));
  _frequencies[1] = ((Fcnt + Mcnt) != 0 ? meanB / (Fcnt + Mcnt) : nanf("NULL"));
  _rho[0] = ((Fcnt + Mcnt) != 0 ? meanRhoA / (Fcnt + Mcnt) : nanf("NULL"));
  _rho[1] = ((Fcnt + Mcnt) != 0 ? meanRhoB / (Fcnt + Mcnt) : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getMeanPhenotype
// ----------------------------------------------------------------------------------------
double TTModifier_mutSH::getMeanPhenotype (unsigned int t, age_idx AGE)
{
  unsigned int nb_patch = _pop->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTModifier_mut* trait;
  double mean = 0;
  unsigned int Fcnt = 0, Mcnt = 0;
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _pop->getPatch(i);
    
    if( (msize = patch->size(MAL, AGE)) + (fsize = patch->size(FEM, AGE)) == 0) continue;
    
    Fcnt += fsize;
    Mcnt += msize;

    for(unsigned int f = 0; f < fsize; ++f) {
      trait = dynamic_cast<TTModifier_mut*> ( patch->get(FEM, AGE, f)->getTrait(_SHLinkedTraitIndex) );
      mean += trait->phenot(t);
    }
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = dynamic_cast<TTModifier_mut*> ( patch->get(MAL, AGE, m)->getTrait(_SHLinkedTraitIndex) );
      mean += trait->phenot(t);
    }
  }
  return ((Fcnt + Mcnt) != 0 ? mean / (Fcnt + Mcnt) : nanf("NULL"));
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_mutFH ******

// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTModifier_mutFH::FHwrite  ()
{
  ofstream FH(get_filename().c_str(), ios::out);
  
  if(!FH) fatal("could not open Modifier_mut output file!!\n");
  
  FH << "pop A B rho1 rho2 P1 P2 W age sex" <<endl;
  
  
  Patch* patch;
  
  for(unsigned int i = 0, nb_patch = _pop->getPatchNbr(); i < nb_patch; ++i) {
    
    patch = _pop->getPatch(i);
    
    print(FH, patch, OFFSx);
    print(FH, patch, ADLTx);
    
  }
    
  FH.close();
}
// ----------------------------------------------------------------------------------------
// print
// ----------------------------------------------------------------------------------------
void TTModifier_mutFH::print (ofstream& FH, Patch* patch, age_idx age)
{
  TTModifier_mut* trait;
  Individual* ind;

  unsigned int msize = patch->size(MAL, age);
  unsigned int fsize = patch->size(FEM, age);
  
  for(unsigned int f = 0; f < fsize; ++f) {
    
    ind = patch->get(FEM, age, f);
    
    trait = dynamic_cast<TTModifier_mut*> ( ind->getTrait(_FHLinkedTraitIndex) );
    
    FH << patch->getID()+1 <<" "<< (unsigned int)*(unsigned char*)trait->get_allele(0, 0)<<" "<<
    (unsigned int)*(unsigned char*)trait->get_allele(1, 0) <<" "<< trait->get_rho(0) <<" "<< trait->get_rho(1) <<" "
    << trait->phenot(0) <<" "<< trait->phenot(1) <<" "<< trait->fitness() <<" "<< (int)ind->getAge() <<" "
    << (int)ind->getSex()<<endl;
  }
  
  for(unsigned int m = 0; m < msize; ++m) {
    
    ind = patch->get(MAL, age, m);
    
    trait = dynamic_cast<TTModifier_mut*> ( ind->getTrait(_FHLinkedTraitIndex) );
    
    FH << patch->getID()+1 <<" "<< (unsigned int)*(unsigned char*)trait->get_allele(0, 0)<<" "<<
    (unsigned int)*(unsigned char*)trait->get_allele(1, 0) <<" "<< trait->get_rho(0) <<" "<< trait->get_rho(1) <<" "
    << trait->phenot(0) <<" "<< trait->phenot(1) <<" "<< trait->fitness() <<" "<< (int)ind->getAge() <<" "
    << (int)ind->getSex() << endl;
  }
  
}


