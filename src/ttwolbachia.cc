/** $Id: ttwolbachia.cc,v 1.12 2014-04-08 14:30:49 fred Exp $
*
*
*  @file ttwolbachia.cc
*  Nemo2
*
*   Copyright (C) 2006-2011 Frederic Guillaume
*   frederic.guillaume@env.ethz.ch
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
*
*  @author fred
*/

#include <sstream>
#include "ttwolbachia.h"
#include "metapop.h"
#include "output.h"

// ----------------------------------------------------------------------------------------
// 
// ----------------------------------------------------------------------------------------
TProtoWolbachia::TProtoWolbachia () 
: _transmit_rate(0), _stats(0)
{
  set_paramset("wolbachia", false, this);
  add_parameter("wolbachia_transmission_rate",DBL,true,false,0,1);
}
// ----------------------------------------------------------------------------------------
// 
// ----------------------------------------------------------------------------------------
TProtoWolbachia::TProtoWolbachia (const TProtoWolbachia& TP) 
: _transmit_rate(TP._transmit_rate), _stats(0)
{
  _paramSet = new ParamSet( *(TP._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// 
// ----------------------------------------------------------------------------------------
TProtoWolbachia::~TProtoWolbachia() 
{
  if(_stats != NULL) delete _stats;
}
// ----------------------------------------------------------------------------------------
// TProtoWolbachia::loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoWolbachia::loadStatServices ( StatServices* loader )
{
  if(_stats != NULL)
    delete _stats;
  _stats = new TTWolbachiaSH(this);
  loader->attach(_stats);
}
// ----------------------------------------------------------------------------------------
// TTWolbachia::operator=
// ----------------------------------------------------------------------------------------
TTWolbachia& TTWolbachia::operator= (const TTrait& T)
{
  const TTWolbachia& TD = dynamic_cast<const TTWolbachia&> (T);
  if(this != &TD) {
    _is_infected = TD._is_infected;
//    _transmit_rate = TD._transmit_rate;
  }
  return *this;
}
// ----------------------------------------------------------------------------------------
// TTWolbachia::operator==
// ----------------------------------------------------------------------------------------
bool TTWolbachia::operator== (const TTrait& T)
{
  if(this->get_type().compare(T.get_type()) != 0) return false;
//  const TTWolbachia& TD = dynamic_cast<const TTWolbachia&> (T);
//  if(this != &TD) {
//    if(_transmit_rate != TD._transmit_rate) return false;
//  }
  return true;
}
// ----------------------------------------------------------------------------------------
// TTWolbachia::operator!=
// ----------------------------------------------------------------------------------------
bool TTWolbachia::operator!= (const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}

// ------------------------------------------------------------------------------

//                             TTWolbachiaSH

// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTWolbachiaSH::setStatRecorders(string& token)
{
  cout << "TTWolbachiaSH::setStatRecorders("<<token<<")\n";
  if(token.compare("wolbachia") == 0) {
    
	  add("Wolbachia female infection (offsprng)","off.fwoinf",OFFSPRG,1,0,0,&TTWolbachiaSH::getMeanOffsprgInfection,0,0);
	  add("Wolbachia male infection   (offsprng)","off.mwoinf",OFFSPRG,0,0,0,&TTWolbachiaSH::getMeanOffsprgInfection,0,0);
    //	  add("Wolbachia incompatible mating freq   ","off.incmating",OFFSPRG,0,&TTWolbachiaSH::getIcompatibleMatingFreq,0,0,0);
	  add("Wolbachia female infection (adults)  ","adlt.fwoinf",ADULTS,1,0,0,&TTWolbachiaSH::getMeanInfection,0,&TTWolbachiaSH::setInfectionStats);
	  add("Wolbachia male infection   (adults)  ","adlt.mwoinf",ADULTS,0,0,0,&TTWolbachiaSH::getMeanInfection,0,0);
    add("Wolbachia demic infection variance   ","wolb.infvar",ADULTS,0,0,&TTWolbachiaSH::getDemicInfectionVar,0,0,0);
    add("Wolbachia demic extinction rate      ","wolb.extrate",ADULTS,0,0,&TTWolbachiaSH::getDemicExtinctionRate,0,0,0);
    
  } else if(token.compare("wolbachia_perpatch") == 0) {
    
    ostringstream name, sub_name;
    
    //	for(unsigned int i = 0; i < _pop->getPatchNbr(); i++) {
    //	  _name<<"Wolbachia fem infctn: patch "<<i+1;
    //	  sub_name<<"off.p"<<i+1<<"fwoinf";
    //	  add(_name.str(),sub_name.str(),OFFSPRG,i,0,0,&TTWolbachiaSH::getMeanOffsprgFemaleInfection_perPatch,0);
    //	  _name.str("");
    //	  _name<<"Wolbachia mal infctn: patch "<<i+1;
    //	  sub_name.str("");
    //	  sub_name<<"off.p"<<i+1<<"mwoinf";
    //	  add(_name.str(),sub_name.str(),OFFSPRG,i,0,0,&TTWolbachiaSH::getMeanOffsprgMaleInfection_perPatch,0);
    //	  sub_name.str("");
    //	  _name.str("");
    //	}
    
    for(unsigned int i = 0; i < _pop->getPatchNbr(); i++) {
      name<<"Patch "<<i+1;
      sub_name<<"adlt.p"<<i+1<<"fwoinf";
      add(name.str(),sub_name.str(),ADULTS,i,0,0,&TTWolbachiaSH::getMeanFemaleInfection_perPatch,0,0);
      //	  sub_name.str("");
      //	  sub_name<<"adlt.p"<<i+1<<"mwoinf";
      //	  add(_name.str(),sub_name.str(),ADULTS,i,0,0,&TTWolbachiaSH::getMeanMaleInfection_perPatch,0);
      sub_name.str("");
      name.str("");
    }
    
  }else
    return false;
  
  return true;
}
