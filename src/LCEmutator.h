/**  $Id:$
 *
 *  @file LCEmutator.h
 *  Nemo2
 *
 *   Copyright (C) 2006-2015 Frederic Guillaume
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
 *  created on @date 13.07.2015
 * 
 *  @author fred
 */

#ifndef LCE_MUTATOR
#define LCE_MUTATOR

#include "lifecycleevent.h"
#include <vector>
//MUTATOR

class LCE_Mutator : public LifeCycleEvent
{
  
  vector< unsigned int > _inPatch; //each value refer to a different event?
  double _inFreq;
  unsigned int _inIndividual; //num of individuals in which to insert
  vector< unsigned int > _atLoci; //each value correspond to a different mutation
  vector< double > _mutation_value; //each value correspond to a different mutation
  
  
  vector< unsigned int > _generations;
  unsigned int _currentEvent; //the index of next 'insertion' in the generation table
  
  string _insertionMode; //'fix', 'sweep' //not sure about the difference here...
  
//  list< pair<unsigned int, unsigned int> > _mutation_record; //< gen in, gen out>
  
  
public:
  
  LCE_Mutator ( );
  virtual ~LCE_Mutator(){};
  
  
  //LifeCycleEvent interface:
  virtual bool setParameters ();
  bool         updateParameters ();
  virtual void execute ();
  virtual LifeCycleEvent* clone ( ) {return new LCE_Mutator();}
  
  //SimComponent interface:
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return 0;}
};

#endif
