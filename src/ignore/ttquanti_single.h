/** $Id: ttquanti.h,v 1.4 2010-12-10 14:17:36 fred Exp $
*
*  @file ttquanti.h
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
*  created on @date 14.11.2005
* 
*  @author fred
*/

#ifndef TTQUANTI_H
#define TTQUANTI_H

#include <cmath>
#include "ttrait.h"
#include "filehandler.h"
#include "stathandler.h"
#include "metapop.h"
#ifdef HAS_GSL
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_eigen.h>
#endif

class TTQuantiSH;
class TTQuantiFH;
class TTQFreqExtractor;
class TProtoQuanti;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/**
* @class TTQuanti
 */
/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
class TTQuanti: public TTrait {
  
public:
  
  TTQuanti () : _phenotype(0),_nb_locus(0),_mutation_sigma(0),
                _genomic_mutation_rate(0),_init_value(0),_myProto(0),
                _inherit(0), _eVariance(0)
  { }
  
  TTQuanti (const TTQuanti& T)  : _phenotype(0), _nb_locus(T._nb_locus),
    _mutation_sigma(T._mutation_sigma),_genomic_mutation_rate(T._genomic_mutation_rate),
    _init_value(T._init_value), _myProto(T._myProto),_inherit(T._inherit),_eVariance(T._eVariance)
  {
      
  }

  ~TTQuanti () {reset();}
  
  //implements TTrait:
  virtual   void            init ();
  virtual   void            init_sequence ();
  virtual   void            reset ();
  virtual   void            inherit (TTrait* mother, TTrait* father);
  virtual   void            mutate ();
  virtual   void*           set_trait (void* value)                 {return value;}
  virtual   void            set_sequence (void** seq)               {reset(); _sequence[0] = ((double**)seq)[0];_sequence[1] = ((double**)seq)[1];}
  virtual   void            set_value ();
  virtual   void*           getValue ()                             {return (void*)&_phenotype;}
  virtual   trait_t         get_type () const                       {return QUANT;}
  virtual   void**          get_sequence () const                   {return (void**)_sequence;}
  virtual   void*           get_allele (int loc, int all) const     {return (loc < (int)_nb_locus && all < 2 ? (void*)&_sequence[all][loc] : 0);}
  virtual   void            show_up  ();
  virtual   TTQuanti*       clone ()                                {return new TTQuanti(*this);}
  virtual   TTQuanti&       operator= (const TTrait& T);
  virtual   bool            operator== (const TTrait& T);
  virtual   bool            operator!= (const TTrait& T);
  
  double    get_genotype ( );
  
  //implements StorableComponent:
  virtual void store_data    ( BinaryStorageBuffer* saver  ) {saver->store(_sequence[0],_nb_locus*sizeof(double));
                                                              saver->store(_sequence[1],_nb_locus*sizeof(double));}
  virtual bool retrieve_data ( BinaryStorageBuffer* reader ) {reader->read(_sequence[0],_nb_locus*sizeof(double));
                                                              reader->read(_sequence[1],_nb_locus*sizeof(double));return true;}

  //accessors:
  void set_proto                  (TProtoQuanti* proto) {_myProto = proto;}
  void set_nb_locus               (unsigned int val)    {_nb_locus = val;}
  void set_mutation_sigma         (double val)          {_mutation_sigma = val;}
  void set_genomic_mutation_rate  (double val)          {_genomic_mutation_rate = val;}
  void set_init_value             (double val)          {_init_value = val; }
  void set_inherit_fptr           (void (TProtoQuanti::* val) (double*, double**)) {_inherit = val;}
  void set_eVariance              (double var)          {_eVariance = var;}

private:
    
  double *_sequence[2];
  double _phenotype;
  
  unsigned int _nb_locus;
  double _genomic_mutation_rate, _init_value;
  double _mutation_sigma;
  double _eVariance;

  TProtoQuanti* _myProto;
  void (TProtoQuanti::* _inherit) (double*, double**);

};

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/**
* @class TProtoQuanti
 */
/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
class TProtoQuanti : public TraitPrototype {

public:
  
  TProtoQuanti ();
  TProtoQuanti (const TProtoQuanti& T);
  ~TProtoQuanti ();
  
  unsigned int get_nb_locus() {return _nb_locus;}
  double       get_env_var () {return _eVariance;}

  void reset_recombination_pointers();
  bool setRecombinationMap ();
  bool set_recomb_table ();
  void recombine ();
  void inherit_free (double* seq, double** parent);
  void inherit_low  (double* seq, double** parent);
    
  //implements TraitPrototype:
  virtual   void            init     () { }
  virtual   TTQuanti*       hatch    ();
  virtual   TProtoQuanti*   clone    () {return new TProtoQuanti(*this);}
  virtual   trait_t         get_type () const {return QUANT;}
  
  //implementation of SimComponent:
  virtual bool setParameters();
  virtual void loadFileServices ( FileServices* loader );
  virtual void loadStatServices ( StatServices* loader );
  
  //implementation of StorableComponent:
  virtual void store_data    ( BinaryStorageBuffer* saver  ) {saver->store(&_nb_locus,sizeof(int));}
  virtual bool retrieve_data ( BinaryStorageBuffer* reader ) {reader->read(&_nb_locus,sizeof(int));return true;}
  
private:    
  
  unsigned int _nb_locus;
  
  //mutations:
  double _genomic_mutation_rate;
  double _mutation_sigma, _init_value;
  
  //recombination:
  double _recomb_rate;
  double _totRecombEventsMean;
  unsigned int *_recomb_map;
  unsigned int _nb_chromosome, _nbLociPerChrsm, _superChrsmLength;
  static unsigned int *_recLociPositionTable;
  static unsigned char *_recomb_positions;
  
  double _eVariance;

  friend class TTQuanti;
  
  TTQuantiSH* _stats;
  TTQuantiFH* _writer;
};
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/**
* @class TTQuantiSH
 */
/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
class TTQuantiSH : public TraitStatHandler<TProtoQuanti, TTQuantiSH> {

  double _mean,_var;
  double *_pmean, *_pvar;
  unsigned int _nb_trait;

public:

    TTQuantiSH(TProtoQuanti* TP) 
    : TraitStatHandler<TProtoQuanti, TTQuantiSH> (TP), 
     _mean(0), _var(0), _pmean(0), _pvar(0), _nb_trait(1)
  { }
  
  virtual ~TTQuantiSH() {resetPtrs( );}
  void  resetPtrs( );
  
  virtual void init ( );
  virtual bool      setStatRecorders (std::string& token);
    
  void              setAdultStats             ( ) {setStats(ADULTS);}
  void              setOffsprgStats           ( ) {setStats(OFFSPRG);}
  void              setStats                  (age_t AGE);
  double            getMean                   ( ) {return _mean;}
  double            getVar                    ( ) {return _var;}
  
  void              setAdultStatsPerPatch     ( ) {setStatsPerPatch(ADULTS);}
  void              setOffspringStatsPerPatch ( ) {setStatsPerPatch(OFFSPRG);}
  void              setStatsPerPatch          (age_t AGE);
  double            getMeanPerPatch           (unsigned int i) {return _pmean[i];}
  double            getVarPerPatch            (unsigned int i) {return _pvar[i];}
  
};

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/**
 * @class TTQuantiFH
 */
/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/

class TTQuantiFH : public TraitFileHandler<TProtoQuanti> {

  string _output_option;
  
public:
  TTQuantiFH(TProtoQuanti* T) : TraitFileHandler<TProtoQuanti>(T,".quanti") {}
  virtual ~TTQuantiFH(){}
  
  void setOutputOption (string opt) {_output_option = opt;}
  
  virtual void  FHwrite ();
  void print(ofstream& FH, age_idx Ax, bool print_gene, bool print_genotype);
  virtual void FHread (string& filename) {}
};

#endif

