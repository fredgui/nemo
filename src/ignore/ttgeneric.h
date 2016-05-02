/**  $Id: ttdeletmutations_bitstring.h,v 1.9 2008/11/21 02:17:03 freg Exp $
*
*  @file ttdeletmutations_bitstring.h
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
*  Created on @date 22.03.2004
*  @author fred
*/

#ifndef TTGENERIC_H
#define TTGENERIC_H

#include "ttrait.h"
#include "types.h"
#include "stathandler.h"
#include "filehandler.h"
#include "datatable.h"
#include "metapop.h"
#include "bitstring.h"
#include "Uniform.h"

class TTGenericSH;
class TTGenericFH;


/**Implementation of a generic di-allelic trait with positive (beneficial), negative (deleterious), or neutral effect mutations.
   It is an extension of the previous deleterious mutation trait.*/ 
class TTGeneric : public TTrait {
private:
  ///@name Parameters
  ///@{
  unsigned int _nb_locus;
  unsigned int _fitness_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _recomb_rate;
  double _strength;
  double _dominance;
  bool   _continuous_effects;
  double (TTGeneric::* _viability_func_ptr) (void);
  void   (TTGeneric::* _inherit_func_ptr)   (TTrait*,TTrait*);
  void   (TTGeneric::* _mutation_func_ptr)  (void);
  ///@}
  //globs:
  static  float** _effects;
  static  unsigned char *_sites;
  
  //counters:
  unsigned int _nb_mutations;
  unsigned int _nb_hmz_mutations;
  unsigned int _nb_htz_mutations;
  
  bitstring* _sequence[2];
  bitstring *_htz, *_hmz;
  double _phenotype;
  
  trait_t _type;
  
  void            set_nb_mutations              ( );
  void            set_nb_htz_mutations          ( );
  void            set_nb_hmz_mutations          ( );
  
  
public:
  
    //'tors:
    TTGeneric () 
    : _nb_locus(0), _fitness_model(0), _fitness_scaling_factor(1), _init_freq(0), 
    _mut_rate(0), _recomb_rate(0), _strength(0), _dominance(0), _continuous_effects(0), _viability_func_ptr(0), _inherit_func_ptr(0),
    _mutation_func_ptr(0), _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {_sequence[0] = _sequence[1] = NULL;}
  
  TTGeneric(const TTGeneric& T) 
    : _nb_locus(T._nb_locus), _fitness_model(T._fitness_model), _fitness_scaling_factor(T._fitness_scaling_factor), 
    _init_freq(T._init_freq), _mut_rate(T._mut_rate), _recomb_rate(T._recomb_rate), _strength(T._strength), _dominance(T._dominance), 
    _continuous_effects(T._continuous_effects), _viability_func_ptr(T._viability_func_ptr), _inherit_func_ptr(T._inherit_func_ptr),
    _mutation_func_ptr(T._mutation_func_ptr), _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {_sequence[0] = _sequence[1] = NULL;}
  
  virtual ~TTGeneric() {reset();}
  
  ///@name Getters:
  ///@{
  unsigned int    get_nb_mutations              ( )                     {return _nb_mutations;}
  unsigned int    get_nb_mut_atLocus            (unsigned int loc)      {return (*_sequence[0])[loc] + (*_sequence[1])[loc];}
  unsigned int    get_nb_htz_mutations          ( )                     {return _nb_htz_mutations;}
  unsigned int    get_nb_hmz_mutations          ( )                     {return _nb_hmz_mutations;}
  bool            get_hmz_atLocus               (unsigned int loc)      {return (*_sequence[0])[loc] & (*_sequence[1])[loc];}
  bool            get_htz_atLocus               (unsigned int loc)      {return (*_sequence[0])[loc] ^ (*_sequence[1])[loc];}
  float**         get_effects                   ( )  const              {return _effects;}
  ///@}
  ///@name Setters:
  ///@{
  void            set_nb_locus                  (int val)               {_nb_locus = val;}
  void            set_mut_rate                  (double val)            {_mut_rate = val;}
  void            set_recomb_rate               (double val)            {_recomb_rate = val;}
  void            set_strength                  (double val)            {_strength = val;}
  void            set_dominance                 (double val)            {_dominance = val;}
  void            set_viability_func_ptr        (unsigned int f_model, bool is_cont);
  void            set_inherit_func_ptr          (double r_rate);
  void            set_mutation_func_ptr         (unsigned int m_model);
  void            set_fitness_scaling_factor    (double val)            {_fitness_scaling_factor = val;}
  void            set_init_freq                 (double val)            {_init_freq = val;}
  void            set_fitness_model             (int val)               {_fitness_model = val;}
  void            set_continuous_effects        (bool val)              {_continuous_effects = val;}
  ///@}
  double          viability_multi               ( );
  double          viability_epist               ( );
  double          viability_multi_continuous    ( );
  double          viability_epist_continuous    ( );
  void            mutate_redraw                 ( );
  void            mutate_noredraw               ( );
  void            inherit_low                   (TTrait* mother, TTrait* father);
  void            inherit_free                  (TTrait* mother, TTrait* father);
  
  //glob setters:
  static void     set_effects                   (float** fx);
  static void     set_recomb_template           (unsigned int size);
  
  ///@name Implementations
  ///@{
  virtual void    init                          ( );
  virtual void    init_sequence                 ( );
  virtual void	  reset                         ( );
  virtual void*   set_trait                     (void* value)           {return NULL;}
  virtual void**  get_sequence                  ( )        const        {return (void**)&_sequence[0];}
  virtual void*   get_allele                    (int loc, int all) const{return NULL;}
  virtual void    set_sequence                  (void** seq)            {}//&(_sequence[0]) = (bitstring**)seq;}
  virtual trait_t get_type                      ( )        const        {return _type;}
  virtual void    inherit                       (TTrait* mother, TTrait* father) { (this->*_inherit_func_ptr) ( mother, father );}
  virtual void    mutate                        ( )                     {(this->*_mutation_func_ptr)();}
  virtual void    set_value                     ( );
  virtual void*   getValue                     ( )                     {return &_phenotype;}
  virtual void    show_up                       ( );
  virtual TTGeneric*   clone             ( )                     {return new TTGeneric(*this);}
  virtual TTGeneric& operator=(const TTrait& T);
  virtual bool operator==(const TTrait& T);
  virtual bool operator!=(const TTrait& T);
  
  //implements StorableComponent:
  virtual void    store_data     (BinaryStorageBuffer* saver); //   {saver->store(_sequence[0], _nb_locus); saver->store(_sequence[1], _nb_locus);}
  virtual bool    retrieve_data  (BinaryStorageBuffer* reader); //  {reader->read(_sequence[0], _nb_locus); reader->read(_sequence[1], _nb_locus);return true;}
  ///@}
};

// ------------------------------------------------------------------------------

//  TProtoGenerications

// ------------------------------------------------------------------------------
/**Prototype class of the bitstring-deleterious mutations trait class.*/
class TProtoGeneric : public TraitPrototype {
public:  
  TProtoGeneric ();
  TProtoGeneric (const TProtoGeneric& T);
  ~TProtoGeneric ();
  
  int             get_nb_locus     ( )  {return _nb_locus;}
  double          get_mut_rate     ( )  {return _mut_rate;}
  double          get_recomb_rate  ( )  {return _recomb_rate;}
  double          get_strength     ( )  {return _strength;}
  double          get_dominance    ( )  {return _dominance;}
  bool            get_iscontinuous ( )  {return _continuous_effects;}
  
  void            set_effects         ( );
  double          set_effects_exp     ( )  {return RAND::Exponential(_strength);}
  double          set_effects_gamma   ( )  {return RAND::Gamma(_dist_p1, _dist_p2);}
  double          set_effects_lognorm ( )  {return RAND::LogNormal(_dist_p1, _dist_p2);}
  float*          get_s_continous     ( )  {return _effects[1];}
  float*          get_hs_continous    ( )  {return _effects[0];}
  
  //implements TraitPrototype
  virtual   void                    init  (){setParameters();};
  
  virtual   TTGeneric*       hatch ();
  
  virtual   TProtoGeneric*   clone ()      {return new TProtoGeneric((*this));}
  
  virtual   trait_t                 get_type () const {return DELE;}
  //implements StorageComponent
  virtual   void                    store_data    (BinaryStorageBuffer* saver);
  
  virtual   bool                    retrieve_data (BinaryStorageBuffer* reader);
  //implements SimComponent
  virtual   bool                    setParameters ( );
  
  virtual   void                    loadFileServices ( FileServices* loader );
  
  virtual   void                    loadStatServices ( StatServices* loader );
  
private:
    
  unsigned int _nb_locus;
  unsigned int _fitness_model;
  unsigned int _mutation_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _recomb_rate;
  double _strength;
  double _dominance;
  double _dist_p1; //parameter 1 of random effects distribution (mu or shape)
  double _dist_p2; //parameter 2 of random effects distribution (sigma or scale)
  bool   _continuous_effects;
  double (TTGeneric::* _viability_func_ptr) (void);
  double (TProtoGeneric::* _set_effects_func) (void);
  
  TTGenericBitstrSH* _stats;
  TTGenericBitstrFH* _writer;
  float** _effects;  
};

/**The StatHandler for TTGeneric*/ 
class TTGenericBitstrSH : public TraitStatHandler<TProtoGeneric, TTGenericBitstrSH> {
    
  double fecWithHomePatchMate, fecWithOtherPatchMate;
  //props and viability:
  double _SibProps[5], _viability[5], _meanViab;
  //0: outbred from migrants, 1: outbred from residants
  //2: inbred from half-sibs, 3: inbred from full-sibs
  //4: selfed offsprg
  
  double _deletHtzLoci, _deletHmzLoci, _fixLocPerPatch, _segrLocPerPatch;
  double _Ho, _Hs, _Ht, _Fst, _Hmz, _deletAllCount, _freq, _fixloc, _segrloc, _letheq;
  //table to store the deleterious mutations freq per locus:
  double *_deletFreqTable;
  
  bool _isContinuousEffect;
  
public:
	
  TTGenericBitstrSH ( TProtoGeneric* TP ) 
  : TraitStatHandler<TProtoGeneric, TTGenericBitstrSH> ( TP ), _deletFreqTable(0)
  { _isContinuousEffect = TP->get_iscontinuous(); }
  
  virtual ~TTGenericBitstrSH () {if(_deletFreqTable != 0) delete [] _deletFreqTable;}
  
  virtual bool setStatRecorders (std::string& token);
  
  void   setStatsForGenerications (age_t AGE);
  void   setViabStats           (age_t AGE);
  void   setDeletStats          (age_t AGE);
  void   setLethalEquivalents   (age_t AGE);
  void   setFst                 (age_t AGE);
  void   setAdultDeletStats              ()       {setDeletStats(ADULTS);}
  void   setOffsprgDeletStats            ()       {setDeletStats(OFFSPRG);}
  void   setViability        (age_idx agex);
  void   setAdultViab                    ()       {setViability(ADLTx);}
  void   setOffsprgViab                  ()       {setViability(OFFSx);}
  void   setMeanViability    (age_idx agex);
    
  
  double getMeanFecWithPatchMate(bool HOME);
  double getBtheta                       ()       {return fecWithHomePatchMate;}
  double getBalpha                       ()       {return fecWithOtherPatchMate;}
  double getHeterosis                    ();
  double getLoad                         ();
  double getPatchLoad      (unsigned int i);
  double getDeletAllFreq                 ()       {return _freq;}
  double getDeletAllHmz                  ()       {return _Hmz;}
  double getDeletAllHtz                  ()       {return _Ho;}
  double getFixedDeletLoci               ()       {return _fixloc;}
  double getFixedDeletLociPerPatch       ()       {return _fixLocPerPatch;}
  double getSegregatingDeletLoci         ()       {return _segrloc;}
  double getSegregatingDeletLociPerPatch ()       {return _segrLocPerPatch;}
  double getDeletAllPerGenome            ()       {return _deletAllCount;}
  double getHs                           ()       {return _Hs;}
  double getHt                           ()       {return _Ht;}
  double getFst                          ()       {return _Fst;}
  double getLethalEquivalents            ()       {return _letheq;}
  double getAdultsLetheq                 ()       {setDeletStats(ADULTS);  return _letheq;}
  double getOffsprgLetheq                ()       {setDeletStats(OFFSPRG); return _letheq;}
  
  double getViability      (unsigned int v)       {return _viability[v];}
  double getMeanViability                ()       {return _meanViab;}
  double getMeanViability  (unsigned int a)       {setMeanViability(static_cast<age_idx> (a)); return _meanViab;}
  
  double getSibProportions (unsigned int i)       {return _SibProps[i];}
  
};


/**The FileHandler associated with the TTGeneric trait.
* Used to save genotypes in a text file.*/ 
class TTGenericFH : public TraitFileHandler<TProtoGeneric> {
  
public:
    
  TTGenericFH (TProtoGeneric* TP) 
  : TraitFileHandler<TProtoGeneric> (TP,".del") { }
  
  virtual ~TTGenericFH ( ) { }
   
  virtual void FHwrite  ();
  virtual void FHread (string& filename);
};


#endif //TTGENERIC_H
