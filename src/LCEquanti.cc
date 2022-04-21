/** $Id: LCEquanti.cc,v 1.15 2018/09/12 12:37:49 fred Exp $
 *
 *  @file LCEquanti.cc
 *  Nemo2
 *
 *   Copyright (C) 2011 Frederic Guillaume
 *   frederic.guillaume@ieu.uzh.ch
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
 *  created on @date 17.08.2011
 * 
 *  @author fred
 */

#include "LCEquanti.h"
#include "ttquanti.h"
#include "ttneutralgenes.h"
#include "utils.h"
#include "output.h"

// ------------------------------------------------------------------------------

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
  unsigned int patchNbr = _popPtr->getPatchNbr();
  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );
  
  _nTraits = _QuantiProto -> get_nb_traits();
  _nLoci   = _QuantiProto->get_nb_locus();
  
  if(_paramSet->isSet("quanti_init_trait_values")) {
  
    if(!get_parameter("quanti_init_trait_values")->isMatrix()) {
      fatal("\"quanti_init_trait_values\" accepts only a matrix as argument.\n");
      return false;
    }
    _paramSet->getMatrix("quanti_init_trait_values", &pat_mat);
  
    _doByTraitValue = setSpatialMatrix("quanti_init_trait_values", "num of quanti traits", &pat_mat, &_init_values, _nTraits, patchNbr);
  
  }
  
  if(_paramSet->isSet("quanti_init_freq")) {
    
    if (_QuantiProto->get_allele_model() > 2) {
      error("allelic model of quanti trait incompatible with initialization by allele frequency.\n");
      error("allelic model must be di-allelic instead of continuous.\n");
      return false;
    }
    _paramSet->getMatrix("quanti_init_freq", &pat_mat);
        
    _doByAlleleFreq = setSpatialMatrix("quanti_init_freq", "num of quanti trait loci", &pat_mat, &_init_freq, _nLoci, patchNbr);
    
  }
  
  if (_doByTraitValue && _doByAlleleFreq) {
    warning("LCE_QuantiInit:: trying to init quanti traits both by trait values and allele frequencies.");
    warning("LCE_QuantiInit:: forcing initialization by allele frequencies.\n");
    _doByTraitValue = false;
  }
  
  if (!_doByAlleleFreq && !_doByTraitValue) {
    error("either \"quanti_init_trait_values\" or \"quanti_init_freq\" are missing for LCE quanti_init\n");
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
  
  double *values = NULL; 
  
  if (_doByTraitValue) {
    
    values = new double[_nTraits];
    
    for (unsigned int i = 0; i < patchNbr ; i++) { 
      
      _init_values.getRowView(i, _nTraits, values);  
      
      _QuantiProto->set_init_values(values, _nTraits); // the individuals use the proto to set the init values

      init_trait_value(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, values);
      init_trait_value(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, values);
      init_trait_value(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, values);
      init_trait_value(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, values);
    }
  }
  
  if (_doByAlleleFreq) {
    
    if(values) delete [] values;
    
    values = new double[_nLoci];
    
    double **allele_val = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") )->get_allele_values();
    
    for (unsigned int i = 0; i < patchNbr ; i++) { 
      
      _init_freq.getRowView(i, _nLoci, values);  
      
      init_allele_freq(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, values, allele_val);
      init_allele_freq(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, values, allele_val);
      init_allele_freq(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, values, allele_val);
      init_allele_freq(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, values, allele_val);
    }
  }
  
  if(values) delete [] values;
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_trait_value
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::init_trait_value(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double *values)
{ 
  Individual* ind;
  TTQuanti* trait;

  for (unsigned int i = 0; i < size ; i++) {
    ind = _popPtr->get(SEX, age, i, deme);
    trait = dynamic_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
//    trait->set_init_value(values);
    trait->init_sequence(); // this function reads the init values from the trait prototype
    trait->set_value();
  }

}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_allele_freq
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::init_allele_freq(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double *values, double **all_val)
{ 
  if(!size) return;
  
  Individual* ind;
  TTQuanti* trait;
  unsigned int num_A, num_a;
  unsigned int *ind_A = 0, *ind_a = 0;
  
  for(unsigned a = 0; a < 2; a++) {
    for(unsigned l = 0; l < _nLoci; l++) {

      num_A = (unsigned int)(size * values[l]);
      num_a = size - num_A;
      
      ind_A = new unsigned int [num_A];
      ind_a = new unsigned int [num_a];
      
      RAND::SampleSeqWithReciprocal(0, size, 1, num_A, (int*)ind_A, num_a, (int*)ind_a); //sample individuals within deme, without replacement
      
      for (unsigned int i = 0; i < num_A ; i++) {
        ind = _popPtr->get(SEX, age, ind_A[i], deme);
        trait = dynamic_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, all_val[l][0]);
      }
      for (unsigned int i = 0; i < num_a ; i++) {
        ind = _popPtr->get(SEX, age, ind_a[i], deme);
        trait = dynamic_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, all_val[l][1]);
      }
      
      delete [] ind_A;
      delete [] ind_a;
    }
  }
  
  for (unsigned int i = 0; i < size; ++i) {
    ind = _popPtr->get(SEX, age, i, deme);
    trait = dynamic_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
    trait->set_value();
  }
  
}



// ----------------------------------------------------------------------------------------

//                             LCE_Breed_Quanti

// ----------------------------------------------------------------------------------------
// LCE_Breed::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Breed_Quanti::setParameters ( )
{

  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );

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

  if(!(_popPtr->getCurrentGeneration()%_QuantiProto->get_h2_setTime())) // use setTime as periodicity
  {

    Va = (_QuantiProto->get_stater()->*_get_VA_func_ptr)(patch, AGE);  // compute Va

//    cout << "LCE_Breed_Quanti::setVefromVa:: Va/Ve = ";

    // we have to make sure that the phenotype will be calculated with Ve
    // this is not guaranteed if Ve was not in input
    _QuantiProto->set_trait_value_func_ptr(true);

    // set Ve to match h2 given computed value of Va
    for(unsigned int j = 0; j < _QuantiProto->get_nb_traits(); ++j) {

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
// ------------------------------------------------------------------------------

//                          LCE_NtrlInit

// ----------------------------------------------------------------------------------------
LCE_NtrlInit::LCE_NtrlInit ( ) : LifeCycleEvent("ntrl_init","ntrl"), _nLoci(0)
{
  add_parameter("ntrl_init_patch_freq",MAT,1,0,0,0);
}
// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_NtrlInit::setParameters ( )
{
  TMatrix pat_mat;
  unsigned int patchNbr = _popPtr->getPatchNbr();
  TProtoNeutralGenes* proto = dynamic_cast<TProtoNeutralGenes*> ( _popPtr->getTraitPrototype("ntrl") );
  
  if(proto->get_allele_num() > 2) {
    error("LCE ntrl_init only works for di-allelic neutral loci, sorry.\n\
            Please consider using an FSTAT input file for more complex cases.\n");
    return false;
  }
  
  _nLoci   = proto->get_locus_num();
  
  _paramSet->getMatrix("ntrl_init_patch_freq", &pat_mat);

  if( !setSpatialMatrix("ntrl_init_patch_freq", "num of neutral loci", &pat_mat, &_init_freq, _nLoci, patchNbr) )
    return false;

  return true;
} 
// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::execute
// ----------------------------------------------------------------------------------------
void LCE_NtrlInit::execute ( )
{
  if(!(_popPtr->getCurrentGeneration() == 1)) return;
  
  unsigned int patchNbr = _popPtr->getPatchNbr();
  
  double *values = new double[_nLoci];
  
  for (unsigned int i = 0; i < patchNbr ; i++) { 
    
    _init_freq.getRowView(i, _nLoci, values);  
    
    init_allele_freq(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, values);
    init_allele_freq(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, values);
    init_allele_freq(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, values);
    init_allele_freq(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, values);
  }
  
  if(values) delete [] values;
}

// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::init_allele_freq
// ----------------------------------------------------------------------------------------
void LCE_NtrlInit::init_allele_freq(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double *values)
{ 
  if(!size) return;
  
  Individual* ind;
  TTNeutralGenes* trait;
  unsigned int num_A, num_a;
  unsigned int *ind_A = 0, *ind_a = 0;
  
  for(unsigned a = 0; a < 2; a++) {
    for(unsigned l = 0; l < _nLoci; l++) {
      
      num_A = (unsigned int)(size * values[l]);  //number of '0' allele
      num_a = size - num_A;                      //number of '1' allele

      ind_A = new unsigned int [num_A];
      ind_a = new unsigned int [num_a];
      
      RAND::SampleSeqWithReciprocal(0, size, 1, num_A, (int*)ind_A, num_a, (int*)ind_a); //sample individuals within deme, without replacement
      
      for (unsigned int i = 0; i < num_A ; i++) {
        ind = _popPtr->get(SEX, age, ind_A[i], deme);
        trait = dynamic_cast<TTNeutralGenes*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, 0);
      }
      
      for (unsigned int i = 0; i < num_a ; i++) {
        ind = _popPtr->get(SEX, age, ind_a[i], deme);
        trait = dynamic_cast<TTNeutralGenes*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, 1);
      }
      
      delete [] ind_A;
      delete [] ind_a;
    }
  }
}

