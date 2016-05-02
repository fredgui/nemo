/*
 *  LCEquanti.cc
 *  Nemo2
 *
 *  Created by fred on 03.08.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */

#include <cmath>
#include <deque>
#include "LCEquanti_single.h"
#include "metapop.h"
#include "Uniform.h"
#include "output.h"
#include "ttquanti_single.h"
#include "tstring.h"

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                          ******** LCE_QuantiInit ********

// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_QuantiInit::setParameters ( )
{
  TMatrix pat_mat;
  unsigned int patchNbr = _popPtr->getPatchNbr();
  unsigned int nLocus;
  TProtoQuanti* proto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant") );
  
  _nTraits = 1; //proto -> get_nb_traits();
  nLocus = proto->get_nb_locus();
  
  _paramSet->getMatrix("quanti_init_values", &pat_mat);
  
  unsigned int ncol = pat_mat.getNbCols(); //nbr of local optima = nbr of patch
 
  if( pat_mat.getNbRows() != 1 ) {
    error("\"quanti_init_values\" must have only one row.");
    return false;
  } 
  if(ncol > patchNbr) {
    error("The number of elements in \"quanti_init_values\" is greater than the number of patches, must be at least equal to this.");
    return false;
  }
  
  _init_values.reset(patchNbr, _nTraits);
  
  for(unsigned int i = 0; i < patchNbr; ++i) {
    
    if(ncol < patchNbr) {//repetition of a pattern
      
      _init_values.set(0, i, pat_mat.get(0, i % ncol) / (2*nLocus));
            
    } else {//different values for each Patch
      
      _init_values.set(0, i, pat_mat.get(0, i) / (2*nLocus));
      
    }
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::execute
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::execute ( )
{
  if(!(_popPtr->getCurrentGeneration() == 1)) return;
  
  unsigned int patchNbr = _popPtr->getPatchNbr();
  double value;
  
  for (unsigned int i = 0; i < patchNbr ; i++) { 
    
    value = _init_values.get(i, 0);
    
    init_value(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, value);
    init_value(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, value);
    init_value(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, value);
    init_value(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, value);
    
  }
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_value
// ----------------------------------------------------------------------------------------
void LCE_QuantiInit::init_value(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double value)
{ 
  Individual* ind;
  TTQuanti* trait;
  for(unsigned h = 0; h < _nTraits; h++)
    
    for (unsigned int i = 0; i < size ; i++) {
      ind = _popPtr->get(SEX, age, i, deme);
      trait = dynamic_cast<TTQuanti*> ( ind->getTrait(_LCELinkedTraitIndex) );
      trait->set_init_value(value);
      trait->init_sequence();
      trait->set_value();
    }
  
}

