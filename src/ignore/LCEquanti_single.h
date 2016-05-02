/*
 *  LCEquanti.h
 *  Nemo21
 *
 *  Created by fred on 03.08.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */
#ifndef LCEQUANTI_H
#define LCEQUANTI_H

#include "types.h"
#include "lifecycleevent.h"
#include "fileservices.h"
#include "statservices.h"

//LCE_QuantiInit
//
/**Set patch-specifiec initial genotypes values.*/
class LCE_QuantiInit : public virtual LifeCycleEvent
{
  
  TMatrix _init_values;
  unsigned int _nTraits;
public:
  
  LCE_QuantiInit ( ) : LifeCycleEvent("quanti_init","quant") {add_parameter("quanti_init_values",MAT,1,0,0,0);}
  
  virtual ~LCE_QuantiInit ( ) { }
  
  virtual void execute ();
  void init_value(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double values);
  
  virtual LifeCycleEvent* clone ( ) {return new LCE_QuantiInit();}
  
  virtual bool setParameters ();
  
  //SimComponent implementation:
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return 0;}
  
};

#endif
