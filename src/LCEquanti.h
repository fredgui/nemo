/** $Id: LCEquanti.h,v 1.9 2018/09/28 14:50:35 fred Exp $
 *
 *  @file LCEquanti.h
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

#ifndef LCEQUANTI_H
#define LCEQUANTI_H

#include "LCEbreed.h"
#include "ttquanti.h"

//LCE_QuantiInit
//
/**Set patch-specifiec initial genotypes values.*/
class LCE_QuantiInit : public virtual LifeCycleEvent
{
  
  TMatrix _init_values, _init_freq;
  bool _doByTraitValue, _doByAlleleFreq;
  unsigned int _nTraits, _nLoci;
  TProtoQuanti* _QuantiProto;
  
public:
  
  LCE_QuantiInit ( );
  
  virtual ~LCE_QuantiInit ( ) { }
  
  virtual void execute ();
  void init_trait_value(sex_t SEX, age_idx AGE, unsigned int size, unsigned int deme, double *values);
  void init_allele_freq(sex_t SEX, age_idx AGE, unsigned int size, unsigned int deme, double *values, const TMatrix& all_val);
  
  virtual LifeCycleEvent* clone ( ) {return new LCE_QuantiInit();}
  
  virtual bool setParameters ();
  
  //SimComponent implementation:
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual bool resetParameterFromSource (std::string param, SimComponent* cmpt) {return false;}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return 0;}
  
};

//LCE_QuantiModifier
//
/**Set patch-specifiec initial genotypes values.*/
class LCE_QuantiModifier : public virtual LifeCycleEvent
{

  TProtoQuanti*        _QuantiProto;
  /*A vector storing the target heritability of the trait(s).*/
  vector<double>       _h2;
  /*An array to hold the multiple occurrences of the modifier.*/
  TMatrix              _occurrences;
  /*The index of the next time the modifier must be called.*/
  unsigned int         _next_occurrence;
  /*A flag to indicate whether the modifier is called at each generation.*/
  bool                 _is_permanent;
  /*A flag to indicate on which age class the modifier is applied.*/
  age_t                _age_flag;

  vector<double> (TTQuantiSH::* _get_VA_func_ptr) (Patch*, const age_idx);


public:

  LCE_QuantiModifier ( );

  virtual ~LCE_QuantiModifier ( ) { }

  virtual void execute ();

  void   setVefromVa (Patch* patch, age_idx AGE);

  void   setIndPhenotype (Patch* patch, sex_t SEX, age_idx AGE);


  virtual LifeCycleEvent* clone ( ) {return new LCE_QuantiModifier();}

  virtual bool setParameters ();

  //SimComponent implementation:
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual bool resetParameterFromSource (std::string param, SimComponent* cmpt) {return false;}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return 0;}

};

// Class LCE_Breed_Quanti
//
/**Implementation of the basic breeding and mating procedures, does not link to any trait.
   Individuals mate according to the mating system chosen. The mated adults
   are not removed from the population. The offspring containers are filled with the new generation. Note that
   they are first emptied if still containing offspring individuals when starting the breeding process.

   The population's age is set to \c ALL. The mating and realized fecundity counters of the reproducing
   males and females are updated.

   @see LCE_Breed_base
**/
class LCE_Breed_Quanti : public virtual LCE_Breed_base
{

  TProtoQuanti*        _QuantiProto;
  vector<double>       _h2;

  vector<double> (TTQuantiSH::* _get_VA_func_ptr) (Patch*, const age_idx);

  void (LCE_Breed_Quanti::*_myPopModelFuncPtr)(void);

public:

  LCE_Breed_Quanti ( ) : LifeCycleEvent("breed_quanti","quant"), _QuantiProto(0),
  _get_VA_func_ptr(0), _myPopModelFuncPtr(0) { }

  virtual ~LCE_Breed_Quanti   ( ) { }

  void   setVefromVa (Patch* patch, age_idx AGE);

  void   setIndPhenotype (Patch* patch, sex_t SEX, age_idx AGE);

  void   NonWrightFisherPopulation ();

  void   WrightFisherPopulation    ();

  ///@name Implementations
  ///@{
  virtual bool setParameters ();
  virtual void  execute ();

  virtual LifeCycleEvent* clone ( ) {return new LCE_Breed_Quanti();}

  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual bool resetParameterFromSource (std::string param, SimComponent* cmpt) {return false;}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return OFFSPRG;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  ///@}
};


#endif
