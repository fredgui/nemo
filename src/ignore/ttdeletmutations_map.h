/**  $Id: ttdeletmutations_map.h,v 1.1 2011-10-13 14:02:19 fred Exp $
*
*  @file ttdeletmutations_map.h
*  Nemo2
*
*   Copyright (C) 2010 Frederic Guillaume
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
*  Created on @date 01.06.2010
*  @author fred
*/

#ifndef TTDELETMUTATIONS_MAP_H
#define TTDELETMUTATIONS_MAP_H

#include "ttrait.h"
#include "types.h"
#include "stathandler.h"
#include "filehandler.h"
#include "datatable.h"
#include "metapop.h"
#include "bitstring.h"
#include "Uniform.h"
#include <algorithm>

using namespace std;

class TTDeletMutMapSH;
class TTDeletMutMapFH;


/*
   --- SEQ class: deleterious mutations on one chromosome and their effects
*/
class SEQ {
  
public:
  
  class MUT {
    friend class SEQ;
    pos_type pos;
    double efx[2];
  public:
    MUT() : pos(0) {efx[0]=efx[1]=0;}
    MUT(const MUT& mut) {pos = mut.pos; efx[0]=mut.efx[0]; efx[1]=mut.efx[1];}
    ~MUT () {}
    
    MUT& operator=(const MUT& mut) {pos = mut.pos; efx[0]=mut.efx[0]; efx[1]=mut.efx[1];}
    bool operator==(const MUT& mut) {return (pos == mut.pos);} //we are only concerned by the position here
    bool operator==(const pos_type& loc) {return (pos == loc);} //we are only concerned by the position here
    bool operator!=(const MUT& mut) {return (!( (*this) == mut ) );}
    bool operator>(const MUT& mut) {return pos > mut.pos;}
    bool operator<(const MUT& mut) {return pos < mut.pos;}
    bool operator>(const pos_type& loc) {return pos > loc;}
    bool operator<(const pos_type& loc) {return pos < loc;}
    
    void      set      (pos_type loc, double fx1, double fx2) {pos = loc; efx[0] = fx1; efx[1] = fex2;}
    void      set_pos  (pos_type loc)                         {pos = loc;}
    void      set_efx  (double fx1, double fx2)               {efx[0] = fx1; efx[1] = fex2;}
    pos_type  position ()                                     {return pos;}
    double*   effect   ()                                     {return &efx;}
  };

  class MUT_cmp : public binary_function<MUT, MUT, bool> {
  public:
    bool operator() (const MUT& m1, const MUT& m2) const { return m1.pos < m2.pos;}
  };
  
  friend class MUT;
  
  typedef double pos_type;
  typedef vector< MUT > CHRMS;
  typedef vector< MUT >::const_iterator CHRMS_IT;

  SEQ() : _size(0) {}
  SEQ(const SEQ& sequence) {copy(sequence);}
  ~SEQ() {}
  
  clear  ( ) {_cr.clear(); _size = 0;}
  
  add    (MUT& mutation) {_cr.push_back(mutation); _size++;}
 
  erase  (pos_type locus, int index) //providing the index avoids using the find()
       { 
         if(index >= 0) {
           _cr.erase(_cr.begin() + index);
         } else {
           CHRMS_IT pos = find(_cr.begin(), _cr.end(), locus);
           _cr.erase(pos);
         }
         _size--;
       }
  copy   (const SEQ& sequence) 
       {
         _cr.clear(); _cr.assign(sequence._cr.size());
         copy(sequence._cr.begin(), sequence._cr.end(), _cr.begin());
         _size = sequence._size;
       }
  
  insert (MUT mut) 
  {
    CHRMS_IT m_it = lower_bound(_cr.begin(), _cr.end(), mut);
    _cr.insert(m_it, mut);
  }
  
  SEQ& operator=(const SEQ&) {copy(sequence);}
  MUT operator[](size_t i) const {return _cr[i];}
  
private:
  
  CHRMS _cr;
  unsigned int _size;
  
};



/**
 
   --- Deleterious mutations trait
 
*/ 
class TTDeletMutations_map : public TTrait {
private:
  ///@name Parameters
  ///@{
  unsigned int _nb_mut;
  unsigned int _fitness_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _mut_rate_reverse;
  double _genomic_mut_rate;
//  double _genomic_mut_rate_reverse;
//  double _recomb_rate;
  double _map_length;
  double _strength;
  double _dominance;
  bool   _continuous_effects;
  double (TTDeletMutations_map::* _viability_func_ptr) (void);
  void   (TTDeletMutations_map::* _inherit_func_ptr)   (TTrait*,TTrait*);
  void   (TTDeletMutations_map::* _mutation_func_ptr)  (void);
  ///@}
  //globs:
//  static  float** _effects;
//  static  unsigned int *_recomb_template, *_rSites;
//  static  unsigned char *_sites;
  
  //counters:
//  unsigned int _nb_mutations;
//  unsigned int _nb_hmz_mutations;
//  unsigned int _nb_htz_mutations;
    
  double _phenotype;
  
  SEQ _sequence[2];

  vector< SEQ::pos_type > _rSites;
  
  trait_t _type;
  
//  void            set_nb_mutations              ( );
//  void            set_nb_htz_mutations          ( );
//  void            set_nb_hmz_mutations          ( );
  
  
public:
  
    //'tors:
    TTDeletMutations_map () 
    : _nb_mut(0), _fitness_model(0), _fitness_scaling_factor(1), _init_freq(0), _mut_rate(0), _mut_rate_reverse(0),
     _genomic_mut_rate(0), _map_length(0), _strength(0), _dominance(0), _continuous_effects(0),
     _viability_func_ptr(0), _inherit_func_ptr(0),_mutation_func_ptr(0), _nb_mutations(0), _nb_hmz_mutations(0), 
     _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {sequence[0] = sequence[1] = NULL;}
  
  TTDeletMutations_map(const TTDeletMutations_map& T) 
    : _nb_mut(T._nb_mut), _fitness_model(T._fitness_model), _fitness_scaling_factor(T._fitness_scaling_factor), 
    _init_freq(T._init_freq), _mut_rate(T._mut_rate), _mut_rate_reverse(T._mut_rate_reverse), _genomic_mut_rate(T._genomic_mut_rate), 
    _map_length(T._map_length), _strength(T._strength), _dominance(T._dominance), 
    _continuous_effects(T._continuous_effects), _viability_func_ptr(T._viability_func_ptr), _inherit_func_ptr(T._inherit_func_ptr),
    _mutation_func_ptr(T._mutation_func_ptr), _nb_mutations(0), _nb_hmz_mutations(0), _nb_htz_mutations(0), _htz(0), _hmz(0), _phenotype(0), _type(DELE)
  {sequence[0] = sequence[1] = NULL;}
  
  virtual ~TTDeletMutations_map() {reset();}
  
  ///@name Getters:
  ///@{
  SEQ* getSequence ()  {return &_sequence;}
//  unsigned int    get_nb_mutations              ( )                     {return _nb_mutations;}
//  unsigned int    get_nb_mut_atLocus            (unsigned int loc)      {return (*sequence[0])[loc] + (*sequence[1])[loc];}
//  unsigned int    get_nb_htz_mutations          ( )                     {return _nb_htz_mutations;}
//  unsigned int    get_nb_hmz_mutations          ( )                     {return _nb_hmz_mutations;}
//  bool            get_hmz_atLocus               (unsigned int loc)      {return (*sequence[0])[loc] & (*sequence[1])[loc];}
//  bool            get_htz_atLocus               (unsigned int loc)      {return (*sequence[0])[loc] ^ (*sequence[1])[loc];}
//  float**         get_effects                   ( )  const              {return _effects;}
  ///@}
  ///@name Setters:
  ///@{
  void            set_nb_mut                    (int val)               {_nb_mut = val;}
  void            set_mut_rate                  (double val)            {_mut_rate = val;}
  void            set_mut_rate_reverse          (double val)            {_mut_rate_reverse = val;}
  void            set_map_length                (double val)            {_map_length = val;}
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
  void            mutate_reverse                ( );
  void            inherit_0                     (TTrait* mother, TTrait* father);
  void            inherit_low                   (TTrait* mother, TTrait* father);
  void            inherit_free                  (TTrait* mother, TTrait* father);
  
  //void            set_sequence                  (bitstring** seq);
  //glob setters:
  void            set_effects                   (double* fx);
  
  ///@name Implementations
  ///@{
  virtual void    init                          ( );
  virtual void    init_sequence                 ( );
  virtual void	  reset                         ( );
  virtual void*   set_trait                     (void* value)           {return NULL;}
  virtual void**  get_sequence                  ( )        const        {return 0;}
  virtual void*   get_allele                    (int loc, int all) const{return NULL;}
  virtual void    set_sequence                  (void** seq)            {}
  virtual trait_t get_type                      ( )        const        {return _type;}
  virtual void    inherit                       (TTrait* mother, TTrait* father) { (this->*_inherit_func_ptr) ( mother, father );}
  virtual void    mutate                        ( )                     {(this->*_mutation_func_ptr)();}
  virtual void    set_value                     ( );
  virtual void*   getValue                     ( )                     {return &_phenotype;}
  virtual void    show_up                       ( );
  virtual TTDeletMutations_map*   clone             ( )                     {return new TTDeletMutations_map(*this);}
  virtual TTDeletMutations_map& operator=(const TTrait& T);
  virtual bool operator==(const TTrait& T);
  virtual bool operator!=(const TTrait& T);
  
  //implements StorableComponent:
  virtual void    store_data     (BinaryStorageBuffer* saver); //   {saver->store(sequence[0], _nb_mut); saver->store(sequence[1], _nb_mut);}
  virtual bool    retrieve_data  (BinaryStorageBuffer* reader); //  {reader->read(sequence[0], _nb_mut); reader->read(sequence[1], _nb_mut);return true;}
  ///@}
};

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

// @class TProtoDeletMutations

/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
/**Prototype class of the bitstring-deleterious mutations trait class.*/
class TProtoDeletMutations_map : public TraitPrototype {
public:  
  TProtoDeletMutations_map ();
  TProtoDeletMutations_map (const TProtoDeletMutations_map& T);
  ~TProtoDeletMutations_map ();
  
  int             get_nb_mut     ( )  {return _nb_mut;}
  double          get_mut_rate     ( )  {return _mut_rate;}
  double          get_map_length  ( )  {return _map_length;}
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
  bool   setSelectionParameters ();

  virtual   TTDeletMutations_map*       hatch ();
  
  virtual   TProtoDeletMutations_map*   clone ()      {return new TProtoDeletMutations_map((*this));}
  
  virtual   trait_t                 get_type () const {return DELE;}
  //implements StorageComponent
  virtual   void                    store_data    (BinaryStorageBuffer* saver);
  
  virtual   bool                    retrieve_data (BinaryStorageBuffer* reader);
  //implements SimComponent
  virtual   bool                    setParameters ( );
  
  virtual   void                    loadFileServices ( FileServices* loader );
  
  virtual   void                    loadStatServices ( StatServices* loader );
  
private:
    
  unsigned int _nb_mut;
  unsigned int _fitness_model;
  unsigned int _mutation_model;
  int _dominance_model;
  double _fitness_scaling_factor;
  double _init_freq;
  double _mut_rate;
  double _mut_rate_reverse;
  double _map_length;
  double _strength;
  double _dominance;
  double _dist_p1; //parameter 1 of random effects distribution (mu or shape)
  double _dist_p2; //parameter 2 of random effects distribution (sigma or scale)
  bool   _continuous_effects;
  double (TTDeletMutations_map::* _viability_func_ptr) (void);
  double (TProtoDeletMutations_map::* _set_effects_func) (void);
  
  TTDeletMutMapSH* _stats;
  TTDeletMutMapFH* _writer;
  TTDeletMutMapFH* _reader;
  float** _effects;  
};

/**The StatHandler for TTDeletMutations_map*/ 
class TTDeletMutMapSH : public TraitStatHandler<TProtoDeletMutations_map, TTDeletMutMapSH> {
    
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
	
  TTDeletMutMapSH ( TProtoDeletMutations_map* TP ) 
  : TraitStatHandler<TProtoDeletMutations_map, TTDeletMutMapSH> ( TP ), _deletFreqTable(0)
  { _isContinuousEffect = TP->get_iscontinuous(); }
  
  virtual ~TTDeletMutMapSH () {if(_deletFreqTable != 0) delete [] _deletFreqTable;}
  
  virtual bool setStatRecorders (std::string& token);
  
  void   setStatsForDeletMutations (age_t AGE);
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


/**The FileHandler associated with the TTDeletMutations_map trait.
* Used to save genotypes in a text file.*/ 
class TTDeletMutMapFH : public TraitFileHandler<TProtoDeletMutations_map> {
  
public:
    
  TTDeletMutMapFH (TProtoDeletMutations_map* TP) 
  : TraitFileHandler<TProtoDeletMutations_map> (TP,".del") { }
  
  virtual ~TTDeletMutMapFH ( ) { }
   
  virtual void FHwrite  ();
  virtual void FHread (string& filename);
};


#endif //TTDELETMUTATIONS_MAP_H
