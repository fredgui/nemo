/*
 *  LCEmodifier.cc
 *  Nemo-mod
 *
 *  Created by fred on 12.07.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */

#include "simenv.h"
#include "LCEmodifier.h"
#include "types.h"
#include "Uniform.h"

// ----------------------------------------------------------------------------------------
// execute
// ----------------------------------------------------------------------------------------
void LCEmodifier::execute()
{
  if(SIMenv::getCurrentGeneration() == 1) _proto->setParameters();
  
  double freq = getModifierFreq();
  
  if(freq > 0.5) {
    _proto->updateRho();
    _proto->setFitnessTable();
    updateModifierLocus();
  }
  
  if(freq > _fixation_threshold || freq == 0) insert_mutation();
}
// ----------------------------------------------------------------------------------------
// getModifierFreq
// ----------------------------------------------------------------------------------------
double LCEmodifier::getModifierFreq ()
{
  unsigned int nb_patch = _popPtr->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTrait* trait;
  double mean = 0;
  unsigned int Fcnt = 0, Mcnt = 0;
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _popPtr->getPatch(i);
    
    if( (msize = patch->size(MAL, ADLTx)) + (fsize = patch->size(FEM, ADLTx)) == 0) continue;
    
    Fcnt += fsize;
    Mcnt += msize;
    
    for(unsigned int f = 0; f < fsize; ++f) {
      trait = patch->get(FEM, ADLTx, f)->getTrait(_LCELinkedTraitIndex);
      mean += (double)(*(unsigned char*)trait->get_allele(0, 0));
    }
    
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = patch->get(MAL, ADLTx, m)->getTrait(_LCELinkedTraitIndex);
      mean += (double)(*(unsigned char*)trait->get_allele(0, 0));
    }
  }
  
  return ((Fcnt + Mcnt) != 0 ? mean / (Fcnt + Mcnt) : -1) ;  
  
}
// ----------------------------------------------------------------------------------------
// updateModifierLocus
// ----------------------------------------------------------------------------------------
void LCEmodifier::updateModifierLocus()
{
  unsigned int nb_patch = _popPtr->getPatchNbr(), fsize, msize;
  Patch* patch;
  TTModifier* trait;
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    
    patch = _popPtr->getPatch(i);
    
    if( (msize = patch->size(MAL, ADLTx)) + (fsize = patch->size(FEM, ADLTx)) == 0) continue;
    
    for(unsigned int f = 0; f < fsize; ++f) {
      trait = dynamic_cast<TTModifier*> ( patch->get(FEM, ADLTx, f)->getTrait(_LCELinkedTraitIndex) );
      trait->set_allele(0,0);
    }
    
    
    for(unsigned int m = 0; m < msize; ++m) {
      trait = dynamic_cast<TTModifier*> ( patch->get(MAL, ADLTx, m)->getTrait(_LCELinkedTraitIndex) );
      trait->set_allele(0,0);
    }
  }
  
}
// ----------------------------------------------------------------------------------------
// insert_mutation
// ----------------------------------------------------------------------------------------
void LCEmodifier::insert_mutation()
{
  Patch* patch = _popPtr->getPatch(RAND::Uniform(_popPtr->getPatchNbr()));
  TTModifier* trait;   
  trait = dynamic_cast<TTModifier*> ( patch->get(FEM, ADLTx, 
                                                 RAND::Uniform(patch->size(FEM, ADLTx))
                                                )->getTrait(_LCELinkedTraitIndex) );
  trait->set_allele(0,1);
}

