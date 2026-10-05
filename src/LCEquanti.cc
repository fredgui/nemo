/**
 *
 *  @file LCEquanti.cc
 *  Nemo2
 *
 *   Copyright (C) 2011-2026 The Authors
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
 *  created on @date 17.08.2011
 * 
 *  @author fred
 */

#include "LCEquanti.h"
#include "ttquanti.h"
#include "ttneutralgenes.h"
#include "utils.h"
#include "output.h"

// ----------------------------------------------------------------------------------------

//                          LCE_QuantiInit

// ----------------------------------------------------------------------------------------
LCE_QuantiInit::LCE_QuantiInit ( ) : LifeCycleEvent("quanti_init","quant"), _doByTraitValue(0),
  _doByAlleleFreq(0), _nTraits(0), _nLoci(0), _QuantiProto(0)
 {
   add_parameter("quanti_init_trait_values",MAT,0,0,0,0);
   add_parameter("quanti_init_freq",MAT,0,0,0,0);
 }
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_QuantiInit::setParameters ( )
{
  TMatrix pat_mat;

  // setting default values
  unsigned int patchNbr = _popPtr->getPatchNbr();
  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );
  
  _nTraits = _QuantiProto -> get_num_traits();
  _nLoci   = _QuantiProto->get_num_locus();

  _doByAlleleFreq = false;
  _doByTraitValue = false;
  
  // checking user's options
  if(_paramSet->isSet("quanti_init_trait_values")) {
  
    if(!get_parameter("quanti_init_trait_values")->isMatrix()) {
      fatal("\"quanti_init_trait_values\" accepts only a matrix as argument.\n");
    }

    _paramSet->getMatrix("quanti_init_trait_values", &pat_mat);
  
    _doByTraitValue = setSpatialMatrix("quanti_init_trait_values", "num of quanti traits", &pat_mat, &_init_values, _nTraits, patchNbr);
  
  }
  
  if(_paramSet->isSet("quanti_init_freq")) {
    
    if (_QuantiProto->get_allele_model() > 2) {
      error("quanti_init::allelic model of quanti trait incompatible with initialization by allele frequency.\n");
      error("quanti_init::allelic model must be di-allelic instead of continuous.\n");
      return false;
    }
    _paramSet->getMatrix("quanti_init_freq", &pat_mat);
        
    _doByAlleleFreq = setSpatialMatrix("quanti_init_freq", "num of quanti trait loci", &pat_mat, &_init_freq, _nLoci, patchNbr);
    
  }
  
  if (_doByTraitValue && _doByAlleleFreq) {
    warning("quanti_init::trying to initialize quanti traits both by trait values and allele frequencies.");
    warning("quanti_init::forcing initialization by allele frequencies.\n");
    _doByTraitValue = false;
  }
  
  if (!_doByAlleleFreq && !_doByTraitValue) {
    error("quanti_init::either \"quanti_init_trait_values\" or \"quanti_init_freq\" are missing.\n");
  }
  
  return (_doByTraitValue || _doByAlleleFreq);
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::execute
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::execute ( )
{
  if(!(_popPtr->getCurrentGeneration() == 1)) return;

  unsigned int patchNbr = _popPtr->getPatchNbr();

  if (_doByTraitValue) {
    
    double values[_nTraits];
    
    for (unsigned int i = 0; i < patchNbr ; i++) { 
      
      _init_values.getRowView(i, _nTraits, &values[0]);
      
      _QuantiProto->set_init_values(&values[0], _nTraits); // the individuals use the proto to set the init values

      init_trait_value(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, &values[0]);
      init_trait_value(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, &values[0]);
      init_trait_value(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, &values[0]);
      init_trait_value(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, &values[0]);
    }
  }
  
  if (_doByAlleleFreq) {

#ifdef _DEBUG_
    message("--- Initializing trait QUANT by frequency ---\n");
#endif

    double ifreq[_nLoci];

    const TMatrix allele_val = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") )->get_diallele_values();

    for (unsigned int i = 0; i < patchNbr ; i++) { 

      _init_freq.getRowView(i, _nLoci, &ifreq[0]);

      init_allele_freq(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, &ifreq[0], allele_val);
      init_allele_freq(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, &ifreq[0], allele_val);
      init_allele_freq(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, &ifreq[0], allele_val);
      init_allele_freq(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, &ifreq[0], allele_val);
    }
  }

}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_trait_value
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::init_trait_value(sex_t SEX, age_idx age, unsigned int size, unsigned int deme,
    double *values)
{ 
  TTrait* trait;

  for (unsigned int i = 0; i < size ; i++) {
    trait = _popPtr->get(SEX, age, i, deme)->getTrait(_LCELinkedTraitIndex);
    trait->init_sequence(); // this function reads the init values from the trait prototype
    trait->set_value();
  }

}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_allele_freq
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::init_allele_freq(sex_t SEX, age_idx age, unsigned int size, unsigned int deme,
    double *ifreq, const TMatrix& all_val)
{ 
  if(!size) return;
  
  Individual* ind;
  TTQuanti* trait;


  if(size == 1) {  // just one individual in a patch

    unsigned int allele;

    for(unsigned a = 0; a < 2; a++) {
      for(unsigned l = 0; l < _nLoci; ++l) {

        if(RAND::Uniform() < ifreq[l])
          allele = 0;
        else
          allele = 1;

        ind = _popPtr->get(SEX, age, 0, deme);
        trait = static_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele_bit(l, a, bool(allele));
      }
    }

  } else {

    unsigned int num_A, num_a;

    for(unsigned a = 0; a < 2; a++) {
      for(unsigned l = 0; l < _nLoci; ++l) {

        num_A = (unsigned int)(size * ifreq[l]);

        num_a = size - num_A;

        int ind_A[num_A];
        int ind_a[num_a];

        RAND::SampleSeqWithReciprocal(0, size, 1, num_A, &ind_A[0], num_a, &ind_a[0]); //sample individuals within deme, without replacement

        for (unsigned int i = 0; i < num_A ; i++) {
          ind = _popPtr->get(SEX, age, ind_A[i], deme);
          trait = static_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
          trait->set_allele_bit(l, a, 0);
        }

        for (unsigned int i = 0; i < num_a ; i++) {
          ind = _popPtr->get(SEX, age, ind_a[i], deme);
          trait = static_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
          trait->set_allele_bit(l, a, 1);
        }
      }
    }
  }
  
  for (unsigned int i = 0; i < size; ++i) {
    _popPtr->get(SEX, age, i, deme)->setTraitValue(_LCELinkedTraitIndex);
  }
  
}
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------

//                          LCE_QuantiModifier

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
LCE_QuantiModifier::LCE_QuantiModifier ( ) : LifeCycleEvent("quanti_modifier","quant"),
    _QuantiProto(0),
    _next_occurrence(0),
    _is_permanent(0),
    _age_flag(0),
    _get_VA_func_ptr(0)
 {
  ParamUpdater<LCE_QuantiModifier> *updater = new ParamUpdater<LCE_QuantiModifier>(&LCE_QuantiModifier::setParameters);

  add_parameter("quanti_modifier_at_generation", INT, true, false, 0, 0, NULL);
  add_parameter("quanti_modifier_at_age", STR, true, false, 0, 0, updater);
  add_parameter("quanti_modifier_is_permanent", BOOL, false, false, 0, 0, updater);

//  add_parameter("quanti_modifier_target", STR, false, false, 0, 0, updater);  // what to affect
//  add_parameter("quanti_modifier_values", MAT, false, false, 0, 0, updater); // how to affect target

 }
// ----------------------------------------------------------------------------------------
// LCE_QuantiModifier::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_QuantiModifier::setParameters ( )
{
  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );

  if(!get_parameter("quanti_modifier_at_generation")->isMatrix()) {

    _occurrences.reset(1, 1, get_parameter_value("quanti_modifier_at_generation"));

  } else {

    get_parameter("quanti_modifier_at_generation")->getMatrix(&_occurrences);

    if(_occurrences.nrows()>1)
      return error("LCE quanti_modifier:: multiple generations must be provided in a 1D array, with a single row\n");

  }

  _next_occurrence = 0; //this is the index in the array

  string flag =  get_parameter("quanti_modifier_at_age")->getArg();

  std::for_each(flag.begin(), flag.end(), [](char& c){c = ::tolower(c);});

  if (flag == "adults" || flag == "adult" || flag == "4") {

    _age_flag = ADULTS;

  } else if (flag == "offsprings" || flag == "offspring" || flag == "1" ) {

    _age_flag = OFFSPRG;

  } else if (flag == "all" || flag == "7") {

    _age_flag = ALL;

  } else {

    fatal("LCE quanti_modifier:: targeted age class must be specified as \"adults\", \"offspring\", or \"all\" (%s)\n", flag.c_str());
  }

  if(get_parameter("quanti_modifier_is_permanent")->isSet())
    _is_permanent = true;
  else
    _is_permanent = false;

  //check for allele model
  if(_QuantiProto->get_dominance_model() == 0)
    _get_VA_func_ptr = &TTQuantiSH::getVaNoDominance;
  else
    _get_VA_func_ptr = &TTQuantiSH::getVaWithDominance;

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiModifier::execute
// ----------------------------------------------------------------------------------------
void LCE_QuantiModifier::execute()
{
  unsigned int gen = _popPtr->getCurrentGeneration();

  if(!(
       gen == _occurrences.get(0, _next_occurrence) ||
      (gen >= _occurrences.get(0, _next_occurrence) && _is_permanent)
     ))
    return;

  // update the next occurrence:
  if(!_is_permanent && _next_occurrence < _occurrences.ncols()-1)
    _next_occurrence++;


  // for now only implementing the heritability setting
  _h2 = _QuantiProto->get_heritability(); //may have been reset during a run

  // we have to make sure that the phenotype will be calculated with Ve
  // this is not guaranteed if Ve was not given in input
  _QuantiProto->set_trait_value_func_ptr(true);

  Patch *patch;

  // compute Va in each patch to set Ve to match the h2 required
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); ++i)
  {

    patch = _popPtr->getPatch(i);

    if(_age_flag & OFFSPRG) {
      setVefromVa(patch, OFFSx);
      setIndPhenotype(patch, FEM, OFFSx);
      setIndPhenotype(patch, MAL, OFFSx);
    }

    if(_age_flag & ADULTS) {
      setVefromVa(patch, ADLTx);
      setIndPhenotype(patch, FEM, ADLTx);
      setIndPhenotype(patch, MAL, ADLTx);
    }
  }

}
// ----------------------------------------------------------------------------------------
// LCE_QuantiModifier::setVefromVa
// ----------------------------------------------------------------------------------------
void LCE_QuantiModifier::setVefromVa(Patch* patch, age_idx AGE)
{
  vector<double> Va;

  Va = (_QuantiProto->get_stater()->*_get_VA_func_ptr)(patch, AGE);  // compute Va, and Vg

//  cout << "LCE_QuantiModifier::setVefromVa("<<AGE<<"):: Va/Ve = ";


  // set Ve to match h2 given computed value of Va
  // Vg has been set during the process, its value is accessible via the stater's interface
  for(unsigned int j = 0; j < _QuantiProto->get_num_traits(); ++j) {

//    cout << Va[j] <<"/"<< Va[j]/_h2[j] - _QuantiProto->get_stater()->getVg(j) <<" ";

    _QuantiProto->set_eVarianceSD( j, sqrt( Va[j]/_h2[j] - _QuantiProto->get_stater()->getVg(j) ) );
  }

//  cout<<endl;
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiModifier::setIndPhenotype
// ----------------------------------------------------------------------------------------
void LCE_QuantiModifier::setIndPhenotype (Patch* patch, sex_t SEX, age_idx AGE)
{
  for(unsigned int i = 0; i < patch->size(SEX, AGE); ++i)
  {
    patch->get(SEX, AGE, i)->setTraitValue(_LCELinkedTraitIndex);
  }
}


// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------

//                             LCE_Breed_Quanti

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// LCE_Breed::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Quanti::setParameters ( )
{

  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );

  if(_QuantiProto->get_heritability().size() == 0)
    return error("LCE breed_quanti:: the target heritability must be set with the quant trait parameter \"quanti_heritability\".\n");

  //check for allele model
  if(_QuantiProto->get_dominance_model() == 0)
    _get_VA_func_ptr = &TTQuantiSH::getVaNoDominance;
  else
    _get_VA_func_ptr = &TTQuantiSH::getVaWithDominance;

  if(!LCE_Breed_base::setParameters( )) return false;

  //by default, the population is not kept at constant size, ie not Wright-Fisher
  _myPopModelFuncPtr = &LCE_Breed_Quanti::NonWrightFisherPopulation;

  if(get_parameter("mating_isWrightFisher")->isSet())
    _myPopModelFuncPtr = &LCE_Breed_Quanti::WrightFisherPopulation;

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Quanti::execute
// ----------------------------------------------------------------------------------------
void LCE_Breed_Quanti::execute()
{
#ifdef _DEBUG_
  message("LCE_Breed_Quanti::execute (Patch nb: %i offsprg nb: %i adlt nb: %i)\n"
          ,_popPtr->getPatchNbr(),_popPtr->size( OFFSPRG ),_popPtr->size( ADULTS ));
#endif

  if(_popPtr->size(OFFSPRG) != 0) {
    warning("offspring containers not empty at time of breeding, flushing.\n");
    _popPtr->flush(OFFSx);
  }

  //because mean fecundity can be patch-specific, we have to check whether the patch number changed
  if (_mean_fecundity.ncols() != _popPtr->getPatchNbr()) LCE_Breed_base::setFecundity();

  // proceed with mating and breeding
  (this->* _myPopModelFuncPtr)(); // calls either 'NonWrightFisherPopulation' or 'WrightFisherPopulation'

}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Quanti::NonWrightFisherPopulation
// ----------------------------------------------------------------------------------------
void LCE_Breed_Quanti::NonWrightFisherPopulation ()
{
  Patch* patch;
  Individual* mother;
  Individual* father;
  Individual* NewOffsprg;
  unsigned int nbBaby;

#ifdef _DEBUG_
  message("LCE_Breed_Quanti::execute::NonWrightFisherPopulation::mating system: %i; mean fecundity[0]: %f",
      getMatingSystem(), _mean_fecundity.get(0,0));
#endif

  _h2 = _QuantiProto->get_heritability(); //may have been reset during a run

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

    }// for female

    // compute Va in each patch to set Ve to match the h2 required
    setVefromVa(patch,OFFSx);

    setIndPhenotype(patch, FEM, OFFSx);
    setIndPhenotype(patch, MAL, OFFSx);

  } //for patch

#ifdef _DEBUG_
  message("done, new offsprg nb: %i \n",_popPtr->size( OFFSPRG ));
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Quanti::WrightFisherPopulation
// ----------------------------------------------------------------------------------------
void LCE_Breed_Quanti::WrightFisherPopulation ()
{
  Patch* patch = 0;
  Individual* mother = 0;
  Individual* father = 0;
  Individual* NewOffsprg = 0;
  unsigned int indexOfMother = 0;
  unsigned int size = 0;

#ifdef _DEBUG_
  message("LCE_Breed::execute::WrightFisherPopulation::\n");
#endif


  _h2 = _QuantiProto->get_heritability(); //may have been reset during a run

  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {

    patch = _popPtr->getPatch(i);

    if( !checkMatingCondition(patch) ) continue;

    size = patch->size(FEM, ADLTx);

    for(unsigned int s = 0; s < 2; ++s) {  //filling male and female offspring containers
      //-----------------------------------------------------------------------
      for(unsigned int c = 0; c < patch->get_K(sex_t(s)); ++c)
      {
        indexOfMother = RAND::Uniform(size);

        mother = patch->get(FEM, ADLTx, indexOfMother );

        father = this->getFatherPtr(patch, mother, indexOfMother);

        NewOffsprg = makeOffspring( do_breed(mother, father, i) );

        NewOffsprg->setSex(sex_t(s));

        patch->add(sex_t(s), OFFSx, NewOffsprg);
      }//END FOR ind
    } //END FOR sex

    // compute Va in each patch to set Ve to match the h2 required
     setVefromVa(patch, OFFSx);

     setIndPhenotype(patch, FEM, OFFSx);
     setIndPhenotype(patch, MAL, OFFSx);

  } //END FOR patch

#ifdef _DEBUG_
  message("LCE_Breed::execute::WrightFisherPopulation::new offsprg nb: %i \n",_popPtr->size( OFFSPRG ));
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Quanti::setVefromVa
// ----------------------------------------------------------------------------------------
void LCE_Breed_Quanti::setVefromVa(Patch* patch, age_idx AGE)
{
  vector<double> Va;
  unsigned int setTime = _QuantiProto->get_h2_setTime();

  // use setTime as periodicity, Ve is updated at every generation by default
  if(setTime == 0 || !(_popPtr->getCurrentGeneration() % setTime))
  {

    Va = (_QuantiProto->get_stater()->*_get_VA_func_ptr)(patch, AGE);  // compute Va

//    cout << "LCE_Breed_Quanti::setVefromVa:: Va/Ve = ";

    // we have to make sure that the phenotype will be calculated with Ve
    // this is not guaranteed if Ve was not in input
    _QuantiProto->set_trait_value_func_ptr(true);

    // set Ve to match h2 given computed value of Va
    for(unsigned int j = 0; j < _QuantiProto->get_num_traits(); ++j) {

//      cout << Va[j] <<"/"<< Va[j] * (1 - _h2[j])/_h2[j] <<" ";

      _QuantiProto->set_eVarianceSD( j, sqrt(Va[j] * (1 - _h2[j])/_h2[j]) );
    }

//    cout<<endl;
  }

}
// ----------------------------------------------------------------------------------------
// LCE_Breed_Quanti::setIndPhenotype
// ----------------------------------------------------------------------------------------
void   LCE_Breed_Quanti::setIndPhenotype (Patch* patch, sex_t SEX, age_idx AGE)
{
  for(unsigned int i = 0; i < patch->size(SEX, AGE); ++i)
  {
    patch->get(SEX, AGE, i)->setTraitValue(_LCELinkedTraitIndex);
  }
}



