/*
 *  LCEmodifier.h
 *  Nemo-mod
 *
 *  Created by fred on 12.07.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */
#ifndef LCEMODIFIER_H
#define LCEMODIFIER_H

#include "lifecycleevent.h"
#include "modifier.h"

using namespace std;

class LCEmodifier : public LifeCycleEvent {

private:
  
  TProtoModifier* _proto;
  double _fixation_threshold;
  
public:
  
  LCEmodifier() : LifeCycleEvent("modifier", "modif"),
                  _proto(0), _fixation_threshold(0) 
  {
    add_parameter("modifier_threshold", DBL, true, true, 0, 1, 0);
  }
  
  virtual ~LCEmodifier() {}
  
  double getModifierFreq();
  void updateModifierLocus();
  void insert_mutation();
  
  //implementations:
  virtual bool setParameters () 
  {
    _proto = dynamic_cast<TProtoModifier*> ( _popPtr->getTraitPrototype("modif") );
    _fixation_threshold = get_parameter_value("modifier_threshold");
    return true;
  }
  virtual void execute ();
  virtual LifeCycleEvent* clone ( ) {return new LCEmodifier();}
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return NONE;}
  virtual age_t addAgeClass ( ) {return NONE;}
  virtual age_t requiredAgeClass () {return ADULTS;}
};

#endif
