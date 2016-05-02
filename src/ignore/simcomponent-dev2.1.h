/** $Id: simcomponent.h,v 1.4 2008/08/21 23:12:37 freg Exp $ 
*
*  @file simcomponent.h
*  Nemo2
*
*   Copyright (C) 2006 Frederic Guillaume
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
*  created on @date 16.06.2005
* 
*  @author fred
*/

#ifndef SIMCOMPONENT_H
#define SIMCOMPONENT_H

#include <iostream>
#include <string>
#include "fileservices.h"
#include "statservices.h"
#include "param.h"
#include "binarystoragebuffer.h"

/**Interface to all basic components of a simulation (traits, life cycle events, pop, etc.\ ). 
 * Implements the interface to handle the files and stats handler and the parameters container.
 * Contains the components parameters.
 */
class SimComponent {
protected:
  /**The parameters container. */
  ParamSet* _paramSet;
  
public:
  
  SimComponent ( ) //: _paramSet(0)
  { cout << "calling SimComponent()\n"; }
  //**Dstor. Deletes the parameter container. */
  virtual ~SimComponent ( ) {} // {if(_paramSet != NULL) delete _paramSet;} -> done in SimComponent
  
  ///@name Services interface
  ///@{
  
  /**Loads the component's FileHandler onto the FileServices. 
    @param loader the file service **/
  virtual void loadFileServices ( FileServices* loader ) = 0;
  
  /**Loads the component's StatHandler onto the StatServices. 
     @param loader the stat service **/
  virtual void loadStatServices ( StatServices* loader ) = 0;
  ///@}

  ///@name Parameters handling
  ///@{  
  /**Sets a new ParamSet and name it. 
    @param name the name of the parameter container
    **/
  virtual void set_paramset (string name) {
//    cout<<"  SimComponent::set ParamSet: "<<name<<"("<<_paramSet<<")"<<endl;
    if(_paramSet != NULL) delete _paramSet;
    _paramSet = new ParamSet(); 
    _paramSet->set_name(name);
  }
  
  virtual void createParamSet () = 0;
  virtual bool setParameters () = 0;
  /**Reset the set of parameters from a another set.
    @param PSet the parameter set to copy parameters from. **/
  virtual void set_paramsetFromCopy (const ParamSet &PSet) = 0; 

  /**ParamSet accessor. **/
  virtual ParamSet*  get_paramset () = 0;
  
  /**Interface to add a parameter to the set.
     @param param The parameter to add to the set.*/
  virtual void add_parameter (Param* param) = 0;
  
  /**Interface to add a parameter to the set.
   * @param Name The param string name as read in the init file
   * @param Type The type of the argument (DBL=double, INT=integer, BOOL=boolean, STR=string, etc., see type.h)
   * @param isRequired True if the parameter is mandatory
   * @param isBounded True if the parameter takes bounded values as argument
   * @param low_bnd The lower value the argument can take
   * @param up_bnd The upper value the argument can take */
  virtual void add_parameter (std::string Name,param_t Type,bool isRequired,bool isBounded,double low_bnd,double up_bnd) = 0;
//  {_paramSet->add_param(Name,Type,isRequired,isBounded,low_bnd,up_bnd);}
  
  /**Param getter. Asks the ParamSet to return a pointer to Param \a name.
    @see ParamSet::get_param */
  virtual Param*    get_parameter       (std::string name)  = 0;
  
  /**Param value getter. Asks the ParamSet to return the value of Param \a name.
    @see ParamSet::getValue */
  virtual double    get_parameter_value (std::string name) = 0;
  ///}
  
};
/**Provides an interface to binary data saving and uploading.
   This interface is used to save and load data from binary data files.
   @see BinaryDataSaver and BinaryDataLoader
*/
class StorableComponent {
 
public:
  /**Interface to store the component data (e.g.\ gene values) into a binary buffer. **/
  virtual void store_data    ( BinaryStorageBuffer* saver  ) = 0;
  
  /**Interface to retrieve the same data from the binary buffer. **/
  virtual bool retrieve_data ( BinaryStorageBuffer* reader ) = 0;
  
  virtual ~StorableComponent ( ) { }
  
};


//template <class SC> class SimComponent : public virtual SimComponent  {
//  
//protected:
//  
//  ParamHandler< SC > * _paramHandler;
//  
//public:
//  
//  SimComponent () :_paramHandler(0)
//  {
//    cout << "calling SimComponent<  "<<typeid(this).name()<<"  >()\n"; 
//  }
//  virtual ~SimComponent () { if(_paramHandler) delete _paramHandler; _paramHandler = 0; }
// 
//  /**Sets a new ParamSet and name it. @param name the name of the parameter container**/
//  virtual void set_paramset    (string Name);
//  
//  virtual void add_paramset    ( ParamSet* paramSet );
//  virtual void add_paramset    ( ParamSet* paramSet, string Name, bool isRequired, SC* owner );
//  virtual void set_paramsetFromCopy (const ParamSet &PSet); 
//  virtual void set_paramsetFromCopy (const ParamHandler< SC > &PSet);  
//  virtual ParamHandler< SC > * get_paramHandler () {return _paramHandler;}
//  virtual ParamSet* get_paramset () {return _paramHandler;}
//  
//  virtual void add_parameter  ( Param< SC >* param );
//  virtual void add_parameter  ( string Name, param_t Type, bool isRequired, bool isBounded,
//                                double low_bnd, double up_bnd, bool (SC::* updater) (void) );
//  
//  virtual void add_parameter (Param* param) {}
//  
//  /**Interface to add a parameter to the set.
//   * @param Name The param string name as read in the init file
//   * @param Type The type of the argument (DBL=double, INT=integer, BOOL=boolean, STR=string, etc., see type.h)
//   * @param isRequired True if the parameter is mandatory
//   * @param isBounded True if the parameter takes bounded values as argument
//   * @param low_bnd The lower value the argument can take
//   * @param up_bnd The upper value the argument can take */
//  virtual void add_parameter (std::string Name,param_t Type,bool isRequired,bool isBounded,double low_bnd,double up_bnd)
//  {}
//  //  {_paramSet->add_param(Name,Type,isRequired,isBounded,low_bnd,up_bnd);}
//  
//  /**Param getter. Asks the ParamSet to return a pointer to Param \a name.
//   @see ParamSet::get_param */
//  virtual Param*    get_parameter       (std::string name) {return _paramHandler->get_param(name);}
//  
//  virtual double    get_parameter_value (std::string name) {return _paramHandler->getValue(name);}
//
//
//  
// };
////
//// DEFS
////
//template <class SC> void SimComponent< SC >::add_paramset ( ParamSet* paramSet )
//{
//  cout<<"  SimComponent<SC>::set ParamHandler: "<<paramSet->getName()<<"("<<_paramHandler<<"<-"<<paramSet<<")"<<endl;
//  if(_paramHandler) delete _paramHandler;
//  _paramHandler = static_cast< ParamHandler<SC>* > (paramSet);
//}
//                                                           
//template <class SC> void SimComponent< SC >::add_paramset ( ParamSet* paramSet, string Name, bool isRequired, SC* owner )
//{
//  _paramHandler->set_name(Name);
//  _paramHandler->set_isRequired(isRequired);
//  _paramHandler->set_owner(owner);
//}
//
//
//template <class SC> void SimComponent< SC >::set_paramset (string name) {}
////    cout<<"  SimComponent::set ParamSet: "<<name<<"("<<_paramSet<<")"<<endl;
////    if(_paramSet != NULL) delete _paramSet;
////    _paramSet = new ParamSet(); 
////    _paramSet->set_name(name);
////  }
//
//template <class SC> void SimComponent< SC >::set_paramsetFromCopy (const ParamSet &PSet) 
//{
////    if(_paramSet != NULL) delete _paramSet;
////    _paramSet = new ParamSet(PSet); 
//  
//  if(_paramHandler != NULL) delete _paramHandler;
//  _paramHandler = new ParamHandler< SC >( static_cast< const ParamHandler <SC> & > (PSet) ) ;
//  
//}
//
//template <class SC> void SimComponent< SC >::set_paramsetFromCopy (const ParamHandler< SC > &PSet) 
//{
//  if(_paramHandler != NULL) delete _paramHandler;
//  _paramHandler = new ParamHandler< SC >(PSet) ;
////  _paramSet = (ParamSet*) _paramHandler;
//}
//
//template <class SC> void SimComponent< SC >::add_parameter ( Param< SC >* param )
//{
//  cout<<"adding parameter:"<<endl;
//  cout<< _paramHandler->getName() << " + " << param->get_name() << endl;
//  _paramHandler->add_parameter( param );
//}
//
//
//template <class SC> void SimComponent< SC >::add_parameter (string Name, param_t Type, bool isRequired,
//                                                            bool isBounded, double low_bnd, double up_bnd,
//                                                            bool (SC::* updater) (void) )
//{
// _paramHandler->add_parameter(Name, Type, isRequired, isBounded, low_bnd, up_bnd, updater);
//}


#endif  //SIMCOMPONENT_H

