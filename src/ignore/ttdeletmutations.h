/**  $Id: ttdeletmutations.h,v 1.7 2007/03/21 19:27:06 freg Exp $
*
*  @file ttdeletmutations.h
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
*  Created on @date 05.08.2004
*  @author fred
*/
 

#ifndef TTDELETMUTATIONS_H
#define TTDELETMUTATIONS_H

#include "ttrait.h"
#include "types.h"
#include "filehandler.h"
#include "stathandler.h"
#include "datatable.h"
#include "metapop.h"

class TTDeletMutationsSH;
class TTDeletMutationsFH;

/**Trait dealing with deleterious mutations which value determines the individual viability.*/ 
class TTDeletMutations : public TTrait {
private:
  ///@name Parameters
  ///@{
  unsigned int    _nb_locus;
  unsigned int    _fitness_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _strength;
  double _dominance;
  bool   _continuous_effects;
  double (TTDeletMutations::* _viability_func_ptr) (void);
  ///@}
  //globs:
  static  float** _effects;

  //counters:
  unsigned int _nb_mutations;
  unsigned int _nb_hmz_mutations;
  unsigned int _nb_htz_mutations;
  
  unsigned char** sequence;
  double _phenotype;
  
  trait_t _type;
  
  void            set_nb_mutations              ( );
  void            set_nb_htz_mutations          ( );
  void            set_nb_hmz_mutations          ( );
  void            check_double_true();
  
public:
  
  //'tors:
  TTDeletMutations () 
    : _nb_locus(0), _fitness_model(0), _fitness_scaling_factor(1), _init_freq(0), 
    _mut_rate(0), _strength(0), _dominance(0), _continuous_effects(0), _viability_func_ptr(0), 
    _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), sequence(0),_phenotype(0), _type(DELE)
  {}
  TTDeletMutations(const TTDeletMutations& T) 
    : _nb_locus(T._nb_locus), _fitness_model(T._fitness_model), _fitness_scaling_factor(T._fitness_scaling_factor), 
    _init_freq(T._init_freq), _mut_rate(T._mut_rate), _strength(T._strength), _dominance(T._dominance), 
    _continuous_effects(T._continuous_effects), _viability_func_ptr(T._viability_func_ptr), 
    _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), sequence(0),_phenotype(0), _type(DELE)
  {}
  
  virtual ~TTDeletMutations();
  
  ///@name Getters:
  ///@{
  unsigned int    get_nb_mutations              ( )                     {return _nb_mutations;}
  unsigned int    get_nb_mut_atLocus            (unsigned int loc)      {return sequence[0][loc] + sequence[1][loc]*2;}
  unsigned int    get_nb_htz_mutations          ( )                     {return _nb_htz_mutations;}
  unsigned int    get_nb_hmz_mutations          ( )                     {return _nb_hmz_mutations;}
  bool            get_hmz_atLocus               (unsigned int loc)      {return sequence[1][loc];}
  bool            get_htz_atLocus               (unsigned int loc)      {return sequence[0][loc];}
  float**         get_effects                   ( )  const              {return _effects;}
  ///@}
  ///@name Setters:
  ///@{
  void            set_nb_locus                  (int val)               {_nb_locus = val;}
  void            set_mut_rate                  (double val)            {_mut_rate = val;}
  void            set_recomb_rate               (double val)            {_recomb_rate = val;}
  void            set_strength                  (double val)            {_strength = val;}
  void            set_dominance                 (double val)            {_dominance = val;}
  void            set_viability_func_ptr        (double (TTDeletMutations::* ptr) (void)) {_viability_func_ptr = ptr;}
  void            set_fitness_scaling_factor    (double val)            {_fitness_scaling_factor = val;}
  void            set_init_freq                 (double val)            {_init_freq = val;}
  void            set_fitness_model             (int val)               {_fitness_model = val;}
  void            set_continuous_effects        (bool val)              {_continuous_effects = val;}
  ///@}
  double          viability_multi               ( );
  double          viability_epist               ( );
  double          viability_multi_continuous    ( );
  double          viability_epist_continuous    ( );
  
  //glob setters:
  static void     set_effects                   (float** fx);
  
  ///@name Implementations
  ///@{
  virtual void    init                          ( );
  virtual void    init_sequence                 ( );
  virtual void	  reset                         ( );
  virtual void*   set_trait                     (void* value)           {return NULL;}
  virtual void**  get_sequence                  ( )        const        {return (void**)sequence;}
  virtual void*   get_allele                    (int loc, int all) const{return (!(loc<_nb_locus)||!(all<2)? NULL : (void*)&sequence[all][loc]);}
  virtual void    set_sequence                  (void** seq)            {sequence = (unsigned char**)seq;}
  virtual trait_t get_type                      ( )        const        {return _type;}
  virtual void    inherit                       (TTrait* mother, TTrait* father);
  virtual void    mutate                        ( );
  virtual void    set_value                     ( )                     {_phenotype = (this->*_viability_func_ptr)();}
  virtual void*   get_value                     ( )                     {return &_phenotype;}
  virtual void    show_up                       ( );
  virtual TTDeletMutations*   clone             ( )                     {return new TTDeletMutations(*this);}
  virtual TTDeletMutations& operator=(const TTrait& T);
  virtual bool operator==(const TTrait& T);
  virtual bool operator!=(const TTrait& T);

  //implements StorableComponent:
  virtual void    store_data     (BinaryStorageBuffer* saver)   {saver->store(sequence[0], _nb_locus); saver->store(sequence[1], _nb_locus);}
  virtual bool    retrieve_data  (BinaryStorageBuffer* reader)  {reader->read(sequence[0], _nb_locus); reader->read(sequence[1], _nb_locus);return true;}
  ///@}
};
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

// @class TProtoDeletMutations

/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
/**Prototype class of the deleterious mutations trait class.*/
class TProtoDeletMutations : public TraitPrototype {
public:
  TProtoDeletMutations ();
  TProtoDeletMutations (const TProtoDeletMutations& T);
  ~TProtoDeletMutations ();
  
  int             get_nb_locus                  ( )                     {return _nb_locus;}
  double          get_mut_rate                  ( )                     {return _mut_rate;}
  double          get_strength                  ( )                     {return _strength;}
  double          get_dominance                 ( )                     {return _dominance;}
  bool            get_iscontinuous ( )  {return _continuous_effects;}
  
  void            set_effects  ();
  float*         get_s_continous   ( )  {return _effects[1];}
  float*         get_hs_continous  ( )  {return _effects[0];}

  //implements TraitPrototype
  virtual   void                    init  ();
  
  virtual   TTDeletMutations*       hatch ();
  
  virtual   TProtoDeletMutations*   clone ()      {return new TProtoDeletMutations((*this));}
  
  virtual   trait_t                 get_type () const {return DELE;}
  //implements StorageComponent
  virtual   void                    store_data    (BinaryStorageBuffer* saver);
  
  virtual   bool                    retrieve_data (BinaryStorageBuffer* reader);
 //implements SimComponent
  virtual   void                    loadFileServices ( FileServices* loader );
  
  virtual   void                    loadStatServices ( StatServices* loader );
  
private:
    
  unsigned int _nb_locus;
  unsigned int _fitness_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _strength;
  double _dominance;
  bool   _continuous_effects;
  double (TTDeletMutations::* _viability_func_ptr) (void);
  
  TTDeletMutationsSH* _stats;
  TTDeletMutationsFH* _writer;
  float** _effects;  
};

/**The StatHandler for TTDeletMutations*/ 
class TTDeletMutationsSH : public StatHandler<TTDeletMutationsSH> {
  
  TProtoDeletMutations* _trait;
  int _TTidx;
  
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
	
    TTDeletMutationsSH(TProtoDeletMutations* TT) 
    : _trait(TT), _TTidx(TT->get_index()), _deletFreqTable(0) {}
  
  virtual ~TTDeletMutationsSH() {if(_deletFreqTable != 0) delete [] _deletFreqTable;}
  
  virtual bool setStatRecorders (std::string& token);
  
  void   setStatsForDeletMutations       ();
  void   setAdultsDeletStats             ();
  void   setOffsprgDeletStats            ();
  
  double getMeanFecWithPatchMate         (bool HOME);
  double getInbreedingCosts              ();
  double getLoad                         ();
  double getPatchLoad                    (unsigned int i);
  double getAdultDeletAllPerGenome       ();
  double getAdultMeanDeletAllFreq        ();
  double getAdultMeanDeletAllHmz         ();
  double getAdultMeanDeletAllHtz         ();
  double getOffsprgDeletHs               ();
  double getOffsprgDeletHt               ();
  double getOffsprgDeletFst              ();
  double getOffsprgDeletAllPerGenome     ();
  double getOffsprgMeanDeletAllFreq      ();
  double getOffsprgMeanDeletAllHmz       ();
  double getOffsprgMeanDeletAllHtz       ();
  double getLethalEquivalents            ();
  double getFixedDeletLoci               ();
  double getFixedDeletLociPerPatch       ()       {return _fixLocPerPatch;}
  double getSegregatingDeletLoci         ();
  double getSegregatingDeletLociPerPatch ()       {return _segrLocPerPatch;}
  
  void   setViability                    ();
  double getViability                    (unsigned int v) {return _viability[v];}
  double getMeanViability                ();
  double getMeanOffsprgViability         ();
  double getMeanOffspringSurvival        (unsigned int ped_class);
  double getBtheta                       ()        {return fecWithHomePatchMate;}
  double getBalpha                       ()        {return fecWithOtherPatchMate;}
  
  double getSibProportions(unsigned int i)         {return _SibProps[i];}

};


/**The FileHandler associated with the TTDeletMutations trait.
 * Used to save genotypes in a text file.*/ 
class TTDeletMutationsFH : public TraitFileHandler<TProtoDeletMutations> {
  
public:
    
  TTDeletMutationsFH (TProtoDeletMutations* TP) 
  : TraitFileHandler<TProtoDeletMutations> (TP,".del") { }
  
  virtual ~TTDeletMutationsFH ( ) { }
  
  virtual void FHwrite  ();
};

#endif //TTDELETMUTATIONS_H

