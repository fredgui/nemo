/*
 *  modifier.cc
 *  Nemo-mod
 *
 *  Created by fred on 17.06.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */

#include "modifier.h"
#include "Uniform.h"
#include "stathandler.cc"
#include "output.h"

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TProtoModifier ******

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoModifier::TProtoModifier() 
: _mut_rate(0), _rho(0), _delta_rho(0), _beta1(0), _beta2(0), _c(0), _n(0), _invn(0), _r(0),
  _R(0), _stats(0)
{
  _type = "modif";
  set_paramset("modifier", false, this);
  
  add_parameter("mod_mutation_rate",DBL,true,true,0,1);
  add_parameter("mod_recombination_rates",MAT,true,true,0,0.5);
  add_parameter("mod_init_freq",MAT,true,true,0,1);
  add_parameter("mod_alpha",MAT,true,true,0,1);
  add_parameter("mod_delta_alpha",MAT,true,true,0,1);
  add_parameter("mod_rho",DBL,true,true,0,1);
  add_parameter("mod_delta_rho",DBL,true,true,-1,1);
  add_parameter("mod_beta1",DBL,true,true,0,1);
  add_parameter("mod_c",DBL,true,true,0,1);
  add_parameter("mod_n",DBL,true,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoModifier::TProtoModifier(const TProtoModifier& T)
: _mut_rate(T._mut_rate), _rho(T._rho), _delta_rho(T._delta_rho), _beta1(T._beta1),  
  _beta2(T._beta2), _c(T._c), _n(T._n), _invn(T._invn), _r(T._r), _R(T._R), _stats(0)
{ 
  _init_freq[0] = T._init_freq[0];
  _init_freq[1] = T._init_freq[1];
  _init_freq[2] = T._init_freq[2];
  _alpha[0] = T._alpha[0];
  _alpha[1] = T._alpha[1];
  _delta_alpha[0] = T._delta_alpha[0];
  _delta_alpha[1] = T._delta_alpha[1];

  _paramSet = new ParamSet( *(T._paramSet) ) ;
}

TProtoModifier::~TProtoModifier() {if(_stats) delete _stats;}

// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoModifier::setParameters ()
{
  TMatrix tmp;
  
  _mut_rate = get_parameter_value("mod_mutation_rate");
  
  get_parameter("mod_recombination_rates")->getMatrix(&tmp);
  _r = tmp.get(0, 0); _R = tmp.get(0, 1);
  
  get_parameter("mod_init_freq")->getMatrix(&tmp);
  _init_freq[0] = tmp.get(0, 0);  _init_freq[1] = tmp.get(0, 1);  _init_freq[2] = tmp.get(0, 2); 

  get_parameter("mod_alpha")->getMatrix(&tmp);
  _alpha[0] = tmp.get(0, 0); _alpha[1] = tmp.get(0, 1);
  
  get_parameter("mod_delta_alpha")->getMatrix(&tmp);
  _delta_alpha[0] = tmp.get(0, 0); _delta_alpha[1] = tmp.get(0, 1);

  _rho = get_parameter_value("mod_rho");
  _delta_rho = get_parameter_value("mod_delta_rho");
  _beta1 = get_parameter_value("mod_beta1");
  _beta2 = 1 - _beta1;
  _c = get_parameter_value("mod_c");
  _n = get_parameter_value("mod_n");
  _invn = 1.0/_n;
  
  setFitnessTable();
  
  return true;
}
// ----------------------------------------------------------------------------------------
// resource
// ----------------------------------------------------------------------------------------
double TProtoModifier::resource (unsigned int loc, unsigned int all) 
{ //allele 0 contributes alpha to the trait
  return _alpha[loc] + all*_delta_alpha[loc];
}
// ----------------------------------------------------------------------------------------
// allocate
// ----------------------------------------------------------------------------------------
double TProtoModifier::allocate (unsigned int all) 
{ //all is 0 (M1) or 1 (M2); allele 0 allocates rho*gene product
  return _rho + all*_delta_rho;
}
// ----------------------------------------------------------------------------------------
// phenot
// ----------------------------------------------------------------------------------------
double TProtoModifier::phenot (unsigned int M, unsigned int A, unsigned int B, unsigned int t)
{
  double p[2]; 
  p[0] = 1-allocate(M); //this is allcation of A to trait 1
  p[1] = 1 - p[0];
  return p[t]*resource(0, A) + p[!t]*resource(1, B); //t is 0 or 1
}
// ----------------------------------------------------------------------------------------
// w
// ----------------------------------------------------------------------------------------
double TProtoModifier::w            (double x) 
{ //the fitness function
  return 1-_c*pow(1.0 - pow(x,_invn), _n);
}
// ----------------------------------------------------------------------------------------
// fitness
// ----------------------------------------------------------------------------------------
double TProtoModifier::fitness      (unsigned int M, unsigned int A, unsigned int B)
{ //total fitness
  return _beta1*w(phenot(M,A,B,0)) + _beta2*w(phenot(M,A,B,1));
}

// ----------------------------------------------------------------------------------------
// setFitnessTable
// ----------------------------------------------------------------------------------------
void TProtoModifier::setFitnessTable ()
{
  vector<double> W;
  
  W.push_back(fitness(0,0,0)); //M1A1B1
  W.push_back(fitness(0,0,1)); //M1A1B2
  W.push_back(fitness(0,1,0)); //M1A2B1
  W.push_back(fitness(0,1,1)); //M1A2B2
  W.push_back(fitness(1,0,0)); //M2A1B1
  W.push_back(fitness(1,0,1)); //M2A1B2
  W.push_back(fitness(1,1,0)); //M2A2B1
  W.push_back(fitness(1,1,1)); //M2A2B2
  
  cout<<endl<<"------  FITNESS TABLE  ------"<<endl;
  cout<<"----    M1    -    M2    ----"<<endl;
  cout<<"A1B1 "<<W[0]<<" - "<<W[4]<<endl;
  cout<<"A1B2 "<<W[1]<<" - "<<W[5]<<endl;
  cout<<"A2B1 "<<W[2]<<" - "<<W[6]<<endl;
  cout<<"A2B2 "<<W[3]<<" - "<<W[7]<<endl;
  
  vector<double>::const_iterator max = max_element(W.begin(), W.end());
  _max_fitness = *max;
  _fitness_scaling_factor = 1.0/_max_fitness;
  cout <<"fitness scaling factor = "<<_fitness_scaling_factor<<endl;
  cout <<"rho = "<<_rho<<endl;
  
  _fitness_table[0][0][0] = fitness(0,0,0)*_fitness_scaling_factor; //M1A1B1
  _fitness_table[0][0][1] = fitness(0,0,1)*_fitness_scaling_factor; //M1A1B2
  _fitness_table[0][1][0] = fitness(0,1,0)*_fitness_scaling_factor; //M1A2B1
  _fitness_table[0][1][1] = fitness(0,1,1)*_fitness_scaling_factor; //M1A2B2
  _fitness_table[1][0][0] = fitness(1,0,0)*_fitness_scaling_factor; //M2A1B1
  _fitness_table[1][0][1] = fitness(1,0,1)*_fitness_scaling_factor; //M2A1B2
  _fitness_table[1][1][0] = fitness(1,1,0)*_fitness_scaling_factor; //M2A2B1
  _fitness_table[1][1][1] = fitness(1,1,1)*_fitness_scaling_factor; //M2A2B2
  
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoModifier::loadStatServices ( StatServices* loader )
{
  //allocate the stat handler
  if(_stats == NULL)
    _stats = new TTModifierSH(this);
  if(_stats != NULL) loader->attach(_stats);
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTModifier* TProtoModifier::hatch ( )
{
  TTModifier* new_trait = new TTModifier();
  
  new_trait->set_mut_rate(_mut_rate);
  new_trait->set_init_freq(_init_freq);
//  new_trait->set_alpha(_alpha);
//  new_trait->set_delta_alpha(_delta_alpha);
//  new_trait->set_delta_rho(_delta_rho);
//  new_trait->set_rho(_rho);
//  new_trait->set_beta1(_beta1);
//  new_trait->set_c(_c);
//  new_trait->set_n(_n);
  new_trait->set_r(_r);
  new_trait->set_R(_R);
//  new_trait->set_fitness_scaling_factor(_fitness_scaling_factor);
  new_trait->set_proto(this);
  
  return new_trait;
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier ******

// ----------------------------------------------------------------------------------------

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTModifier& TTModifier::operator= (const TTrait& T)
{
  const TTModifier& TD = dynamic_cast<const TTModifier&> (T);
  
  if(this != &TD) {
    _mut_rate = TD._mut_rate;
    _sequence[0] = TD._sequence[0];
    _sequence[1] = TD._sequence[1];
    _sequence[2] = TD._sequence[2];
    _phenotype = TD._phenotype;
  }
  
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTModifier::operator== (const TTrait& T)
{
  if(_type.compare(T.get_type()) != 0) return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTModifier::operator!= (const TTrait& T)
{
  if( !((*this) == T) )
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
void TTModifier::set_value ( )
{
  _phenotype = _myProto->getFitness(_sequence);
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTModifier::init_sequence ()
{
  _sequence[0] = RAND::Uniform() > _init_freq[0]; //allele 1 is '0', init freq given for allele 1
  _sequence[1] = RAND::Uniform() > _init_freq[1];
  _sequence[2] = RAND::Uniform() > _init_freq[2];
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTModifier::inherit (TTrait* mother, TTrait* father)
{
  unsigned char* prog[2];
  prog[0] = (unsigned char*)mother->get_sequence();
  prog[1] = (unsigned char*)father->get_sequence();

  bool rec[2];
  bool start = RAND::RandBool();
  
  rec[0] =  RAND::Uniform() < _r;
  rec[1] =  RAND::Uniform() < _R;
  
  if(rec[0] + rec[1] == 0) {
   
    _sequence[0] = prog[start][0];
    _sequence[1] = prog[start][1];
    _sequence[2] = prog[start][2]; 
    
  } else {

    _sequence[0] = prog[start][0];
    start ^= rec[0];
    _sequence[1] = prog[start][1];
    start ^= rec[1];
    _sequence[2] = prog[start][2]; 
  
  }
 
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTModifier::mutate ()
{
  _sequence[1] ^= (RAND::Uniform() < _mut_rate);
  _sequence[2] ^= (RAND::Uniform() < _mut_rate);
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTModifier::show_up ()
{
  message("\n  Trait type: modifier\n\
          fitness: %f\n\
          genotype: %u %u %u\n",*(double*)getValue(),(unsigned int)_sequence[0],
          (unsigned int)_sequence[1],(unsigned int)_sequence[2]);
  }
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifierSH ******

// ----------------------------------------------------------------------------------------
bool TTModifierSH::setStatRecorders (string& token) 
{
  
  if(token == "adlt.mod") {
    add("", "adlt.fM2", FLAT, ADULTS, 0, &TTModifierSH::getModFreq,0,0,&TTModifierSH::setAdltAlleleFreq);
    add("", "adlt.fA2", FLAT, ADULTS, 0, &TTModifierSH::getAFreq,0,0,0);
    add("", "adlt.fB2", FLAT, ADULTS, 0, &TTModifierSH::getBFreq,0,0,0);
    add("", "adlt.T1",  FLAT, ADULTS, 0, 0, 0, &TTModifierSH::getAdltPhenot, 0);
    add("", "adlt.T2",  FLAT, ADULTS, 1, 0, 0, &TTModifierSH::getAdltPhenot, 0);
    add("", "adlt.Rho",  FLAT, ADULTS, 0, &TTModifierSH::getAdltRho, 0, 0, 0);
  } else if(token == "off.mod") {
    add("", "off.fM2", FLAT, OFFSPRG, 0, &TTModifierSH::getModFreq,0,0,&TTModifierSH::setOffAlleleFreq);
    add("", "off.fA2", FLAT, OFFSPRG, 0, &TTModifierSH::getAFreq,0,0,0);
    add("", "off.fB2", FLAT, OFFSPRG, 0, &TTModifierSH::getBFreq,0,0,0);
    add("", "off.T1",  FLAT, OFFSPRG, 0, 0, 0, &TTModifierSH::getOffPhenot, 0);
    add("", "off.T2",  FLAT, OFFSPRG, 1, 0, 0, &TTModifierSH::getOffPhenot, 0);
    add("", "off.Rho",  FLAT, OFFSPRG, 0, &TTModifierSH::getOffRho, 0, 0, 0);
  } else
    return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setAlleleFreq
// ----------------------------------------------------------------------------------------
void TTModifierSH::setAlleleFreq (age_idx AGE)
{
  unsigned int nb_patch = _pop->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTrait* trait;
  double meanM = 0, meanA = 0, meanB = 0;
  unsigned int Fcnt = 0, Mcnt = 0;
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _pop->getPatch(i);
    
    if( (msize = patch->size(MAL, AGE)) + (fsize = patch->size(FEM, AGE)) == 0) continue;
    
    Fcnt += fsize;
    Mcnt += msize;
    
    for(unsigned int f = 0; f < fsize; ++f) {
      trait = patch->get(FEM, AGE, f)->getTrait(_SHLinkedTraitIndex);
      meanM += (double)(*(unsigned char*)trait->get_allele(0, 0));
      meanA += (double)(*(unsigned char*)trait->get_allele(1, 0));
      meanB += (double)(*(unsigned char*)trait->get_allele(2, 0));
    }
    
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = patch->get(MAL, AGE, m)->getTrait(_SHLinkedTraitIndex);
      meanM += (double)(*(unsigned char*)trait->get_allele(0, 0));
      meanA += (double)(*(unsigned char*)trait->get_allele(1, 0));
      meanB += (double)(*(unsigned char*)trait->get_allele(2, 0));
    }
  }
  
  _frequencies[0] = ((Fcnt + Mcnt) != 0 ? meanM / (Fcnt + Mcnt) : nanf("NULL")) ;
  _frequencies[1] = ((Fcnt + Mcnt) != 0 ? meanA / (Fcnt + Mcnt) : nanf("NULL"));
  _frequencies[2] = ((Fcnt + Mcnt) != 0 ? meanB / (Fcnt + Mcnt) : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getMeanPhenotype
// ----------------------------------------------------------------------------------------
double TTModifierSH::getMeanPhenotype (unsigned int t, age_idx AGE)
{
  unsigned int nb_patch = _pop->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTModifier* trait;
  double mean = 0;
  unsigned int Fcnt = 0, Mcnt = 0;
  unsigned char seq[3];
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _pop->getPatch(i);
    
    if( (msize = patch->size(MAL, AGE)) + (fsize = patch->size(FEM, AGE)) == 0) continue;
    
    Fcnt += fsize;
    Mcnt += msize;

    for(unsigned int f = 0; f < fsize; ++f) {
      trait = dynamic_cast<TTModifier*> ( patch->get(FEM, AGE, f)->getTrait(_SHLinkedTraitIndex) );
      trait->get_sequence(seq);
      mean += _SHLinkedTrait->phenot(seq[0], seq[1], seq[2], t);
    }
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = dynamic_cast<TTModifier*> ( patch->get(MAL, AGE, m)->getTrait(_SHLinkedTraitIndex) );
      trait->get_sequence(seq);
      mean += _SHLinkedTrait->phenot(seq[0], seq[1], seq[2], t);
    }
  }
  return ((Fcnt + Mcnt) != 0 ? mean / (Fcnt + Mcnt) : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getRho
// ----------------------------------------------------------------------------------------
double TTModifierSH::getMeanRho ( )
{
  return _frequencies[0]*(_SHLinkedTrait->getRho()+_SHLinkedTrait->getDeltaRho())
        + (1-_frequencies[0])*_SHLinkedTrait->getRho(); 
}

