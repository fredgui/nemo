/**  $Id: ttdeletmutations_bitstring.h,v 1.3 2007/03/21 18:52:08 freg Exp $
*
*  @file ttdeletmutations_bitstring.h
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
*  Created on @date 22.03.2004
*  @author fred
*/

#ifndef TTBENEFMUTATION_H
#define TTBENEFMUTATION_H

#include "ttrait.h"
#include "types.h"
#include "stathandler.h"
#include "filehandler.h"
#include "datatable.h"
#include "metapop.h"
#include "bitstring.h"

class TTBenefMutationSH;
class TTBenefMutationFH;


/**Bitstring implementation of TTBenefMutation with recombination.*/ 
class TTBenefMutation : public TTrait {
private:
  ///@name Parameters
  ///@{
  unsigned int _nb_locus;
//  unsigned int _fitness_model;
//  double _fitness_scaling_factor;
  double* _init_freq;
  double* _mut_rate;
  double* _recomb_rate;
  double* _strength;
  double* _dominance;
//  bool   _continuous_effects;
//  double (TTBenefMutation::* _viability_func_ptr) (void);
//  void (TTBenefMutation::* _inherit_func_ptr) (TTrait*,TTrait*);
  ///@}
  //globs:
  static  float** _effects;
  static  unsigned int *_recomb_template, *_rSites;
  static  unsigned char *_sites;
  
  //counters:
  unsigned int _nb_mutations;
  unsigned int _nb_hmz_mutations;
  unsigned int _nb_htz_mutations;
  
  bitstring* sequence[2];
  bitstring *_htz, *_hmz;
  double _phenotype;
  
  trait_t _type;
  
  void            set_nb_mutations              ( );
  void            set_nb_htz_mutations          ( );
  void            set_nb_hmz_mutations          ( );
  
  
public:
  
    //'tors:
    TTBenefMutation () 
    : _nb_locus(0), //_fitness_model(0), _fitness_scaling_factor(1),
    _init_freq(0), _mut_rate(0), _recomb_rate(0), _strength(0), _dominance(0), _continuous_effects(0),// _viability_func_ptr(0), _inherit_func_ptr(0),
    _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {sequence[0] = sequence[1] = NULL;}
  
  TTBenefMutation(const TTBenefMutation& T) 
    : _nb_locus(T._nb_locus), //_fitness_model(0), _fitness_scaling_factor(T._fitness_scaling_factor), 
    _init_freq(0), _mut_rate(0), _recomb_rate(0), _strength(0), _dominance(0), 
    _continuous_effects(T._continuous_effects), //_viability_func_ptr(T._viability_func_ptr), _inherit_func_ptr(T._inherit_func_ptr),
    _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {sequence[0] = sequence[1] = NULL;}
  
  virtual ~TTBenefMutation() {reset();}
  
  ///@name Getters:
  ///@{
  unsigned int    get_nb_mutations              ( )                     {return _nb_mutations;}
  unsigned int    get_nb_mut_atLocus            (unsigned int loc)      {return (*sequence[0])[loc] + (*sequence[1])[loc];}
  unsigned int    get_nb_htz_mutations          ( )                     {return _nb_htz_mutations;}
  unsigned int    get_nb_hmz_mutations          ( )                     {return _nb_hmz_mutations;}
  bool            get_hmz_atLocus               (unsigned int loc)      {return (*sequence[0])[loc] & (*sequence[1])[loc];}
  bool            get_htz_atLocus               (unsigned int loc)      {return (*sequence[0])[loc] ^ (*sequence[1])[loc];}
  float**         get_effects                   ( )  const              {return _effects;}
  ///@}
  ///@name Setters:
  ///@{
  void            set_nb_locus                  (int val)               {_nb_locus = val;}
  void            set_mut_rate                  (double val)            {_mut_rate = val;}
  void            set_recomb_rate               (double val)            {_recomb_rate = val;}
  void            set_strength                  (double val)            {_strength = val;}
  void            set_dominance                 (double val)            {_dominance = val;}
//  void            set_viability_func_ptr        (unsigned int f_model, bool is_cont);
//  void            set_inherit_func_ptr          (double r_rate);
//  void            set_fitness_scaling_factor    (double val)            {_fitness_scaling_factor = val;}
  void            set_init_freq                 (double val)            {_init_freq = val;}
//  void            set_fitness_model             (int val)               {_fitness_model = val;}
//  void            set_continuous_effects        (bool val)              {_continuous_effects = val;}
  ///@}
//  double          viability_multi               ( );
//  double          viability_epist               ( );
//  double          viability_multi_continuous    ( );
//  double          viability_epist_continuous    ( );
  
  //glob setters:
  static void     set_effects                   (float** fx);
  static void     set_recomb_template           (unsigned int size);
  
  ///@name Implementations
  ///@{
  virtual void    init                          ( );
  virtual void    init_sequence                 ( );
  virtual void	  reset                         ( );
  virtual void*   set_trait                     (void* value)           {return NULL;}
  virtual void**  get_sequence                  ( )        const        {return (void**)&sequence[0];}
  virtual void*   get_allele                    (int loc, int all) const{return NULL;}
  virtual void    set_sequence                  (void** seq)            {}//&(sequence[0]) = (bitstring**)seq;}
  virtual trait_t get_type                      ( )        const        {return _type;}
  virtual void    inherit                       (TTrait* mother, TTrait* father);// { (this->*_inherit_func_ptr) ( mother, father );}
  virtual void    inherit_low                   (TTrait* mother, TTrait* father);
  virtual void    inherit_free                  (TTrait* mother, TTrait* father);
  virtual void    mutate                        ( );
  virtual void    set_value                     ( );
  virtual void*   get_value                     ( )                     {return &_phenotype;}
  virtual void    show_up                       ( );
  virtual TTBenefMutation*   clone             ( )                     {return new TTBenefMutation(*this);}
  virtual TTBenefMutation& operator=(const TTrait& T);
  virtual bool operator==(const TTrait& T);
  virtual bool operator!=(const TTrait& T);
  
  //implements StorableComponent:
  virtual void    store_data     (BinaryStorageBuffer* saver); //   {saver->store(sequence[0], _nb_locus); saver->store(sequence[1], _nb_locus);}
  virtual bool    retrieve_data  (BinaryStorageBuffer* reader); //  {reader->read(sequence[0], _nb_locus); reader->read(sequence[1], _nb_locus);return true;}
  ///@}
};

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

// @class TProtoBenefMutations

/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
/**Prototype class of the bitstring-deleterious mutations trait class.*/
class TProtoBenefMutation : public TraitPrototype {
public:  
  TProtoBenefMutation ();
  TProtoBenefMutation (const TProtoBenefMutation& T);
  ~TProtoBenefMutation ();
  
  int             get_nb_locus     ( )  {return _nb_locus;}
  double          get_mut_rate     ( )  {return _mut_rate;}
  double          get_recomb_rate  ( )  {return _recomb_rate;}
  double          get_strength     ( )  {return _strength;}
  double          get_dominance    ( )  {return _dominance;}
  bool            get_iscontinuous ( )  {return true;} //_continuous_effects;}
  
  void            set_effects      ( );
  float*         get_s_continous   ( )  {return _effects[1];}
  float*         get_hs_continous  ( )  {return _effects[0];}
  
  //implements TraitPrototype
  virtual   void                    init  ();
  
  virtual   TTBenefMutation*       hatch ();
  
  virtual   TProtoBenefMutation*   clone ()      {return new TProtoBenefMutation((*this));}
  
  virtual   trait_t                 get_type () const {return DELE;}
  //implements StorageComponent
  virtual   void                    store_data    (BinaryStorageBuffer* saver);
  
  virtual   bool                    retrieve_data (BinaryStorageBuffer* reader);
  //implements SimComponent
  virtual   void                    loadFileServices ( FileServices* loader );
  
  virtual   void                    loadStatServices ( StatServices* loader );
  
private:
    
  unsigned int _nb_locus;
//  unsigned int _fitness_model;
//  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _recomb_rate;
  double _strength;
  double _dominance;
//  bool   _continuous_effects;
//  double (TTBenefMutation::* _viability_func_ptr) (void);
  
  TTBenefMutationSH* _stats;
  TTBenefMutationFH* _writer;
  float** _effects;  
};

/**The StatHandler for TTBenefMutation*/ 
class TTBenefMutationSH : public TraitStatHandler<TProtoBenefMutation, TTBenefMutationSH> {
    
  double fecWithHomePatchMate, fecWithOtherPatchMate;
  //props and viability:
  double _SibProps[5], _viability[5];
  //0: outbred from migrants, 1: outbred from residants
  //2: inbred from half-sibs, 3: inbred from full-sibs
  //4: selfed offsprg
  
  double _deletHtzLoci[2], _deletHmzLoci[2], _fixLocPerPatch, _segrLocPerPatch;
  double _Hs_delet, _Ht_delet, _deletAllCount;
  //table to store the deleterious mutations freq by locus:
  double *_deletFreqTable;
  
  bool _isContinuousEffect;
  
public:
	
  TTBenefMutationSH ( TProtoBenefMutation* TP ) 
  : TraitStatHandler<TProtoBenefMutation, TTBenefMutationSH> ( TP ), _deletFreqTable(0)
  { _isContinuousEffect = true;} //TP->get_iscontinuous(); }
  
  virtual ~TTBenefMutationSH () {if(_deletFreqTable != 0) delete [] _deletFreqTable;}
  
  virtual bool setStatRecorders (std::string& token);
  
  void   setStatsForBenefMutations       ();
  void   setAdultsBenefStats             ();
  void   setOffsprgBenefStats            ();
  
  double getAdultBenefAllPerGenome       ();
  double getAdultMeanBenefAllFreq        ();
  double getAdultMeanBenefAllHmz         ();
  double getAdultMeanBenefAllHtz         ();
  double getOffsprgBenefAllPerGenome     ();
  double getOffsprgMeanBenefAllFreq      ();
  double getOffsprgMeanBenefAllHmz       ();
  double getOffsprgMeanBenefAllHtz       ();
  double getFixedBenefLoci               ();
  double getFixedBenefLociPerPatch       ()       {return _fixLocPerPatch;}
  double getSegregatingBenefLoci         ();
  double getSegregatingBenefLociPerPatch ()       {return _segrLocPerPatch;}
  
  void   setViability                    ();
  double getViability                    (unsigned int v) {return _viability[v];}
  double getMeanViability                ();
  double getMeanOffsprgViability         ();
  double getMeanOffspringSurvival        (unsigned int ped_class);
  
  double getSibProportions(unsigned int i)         {return _SibProps[i];}
  
};


/**The FileHandler associated with the TTBenefMutation trait.
* Used to save genotypes in a text file.*/ 
class TTBenefMutationFH : public TraitFileHandler<TProtoBenefMutation> {
  
public:
    
  TTBenefMutationFH (TProtoBenefMutation* TP) 
  : TraitFileHandler<TProtoBenefMutation> (TP,".del") { }
  
  virtual ~TTBenefMutationFH ( ) { }
   
  virtual void FHwrite  ();
};


#endif //TTBENEFMUTATION_H
