/** $Id: ttquanti_double.h,v 1.3 2011-11-29 08:54:05 fred Exp $
*
*  @file ttquanti_double.h
*  Nemo2
*
*   Copyright (C) 2011 Frederic Guillaume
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
*  created on @date 17.08.2011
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
#include "datatable.h"
#ifdef HAS_GSL
#include <gsl/gsl_vector.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_eigen.h>
#endif

class TTQuantiSH;
class TTQuantiFH;
class TProtoQuanti;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/** A class to model quantitative traits
* @class TTQuanti
 */
/*_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\_\*/
class TTQuanti: public TTrait {
  
public:
  
  TTQuanti () : sequence(0),_phenotypes(0),_nb_locus(0),_nb_traits(0),_seq_length(0),
                _genomic_mutation_rate(0),_init_value(0),_doInitMutation(1),_myProto(0),
                _getMutationValues(0), _inherit(0),_eVariance(0)
  { }
  
  TTQuanti (const TTQuanti& T)  : sequence(0),_nb_locus(T._nb_locus),_nb_traits(T._nb_traits),
    _seq_length(T._seq_length),_genomic_mutation_rate(T._genomic_mutation_rate),_init_value(T._init_value),
    _doInitMutation(T._doInitMutation),_myProto(T._myProto),_getMutationValues(T._getMutationValues),
    _inherit(T._inherit),_eVariance(T._eVariance)
  {
      _phenotypes = new double [_nb_traits];
  }

  ~TTQuanti () {reset();}
  
  //implements TTrait:
  virtual   void            init ();
  virtual   void            init_sequence ();
  virtual   void            reset ();
  virtual   void            inherit (TTrait* mother, TTrait* father);
  virtual   void            mutate ();
  virtual   void*           set_trait (void* value)                 {return value;}
  virtual   void            set_sequence (void** seq)               {reset(); sequence = (double**)seq;}
  virtual   void            set_value ();
  virtual   void*           getValue ()                             {return _phenotypes;}
  virtual   trait_t         get_type () const                       {return QUANT;}
  virtual   void**          get_sequence () const                   {return (void**)sequence;}
  virtual   void*           get_allele (int loc, int all) const     {return (loc < (int)_seq_length && all < 2 ? (void*)&sequence[all][loc] : 0);}
  virtual   void            show_up  ();
  virtual   TTQuanti*       clone ()                                {return new TTQuanti(*this);}
  virtual   TTQuanti&       operator= (const TTrait& T);
  virtual   bool            operator== (const TTrait& T);
  virtual   bool            operator!= (const TTrait& T);
  
  double    get_genotype (unsigned int trait);
  
  //implements StorableComponent:
  virtual void store_data    ( BinaryStorageBuffer* saver  ) {saver->store(sequence[0],_seq_length*sizeof(double));
                                                              saver->store(sequence[1],_seq_length*sizeof(double));}
  virtual bool retrieve_data ( BinaryStorageBuffer* reader ) {reader->read(sequence[0],_seq_length*sizeof(double));
                                                              reader->read(sequence[1],_seq_length*sizeof(double));return true;}

  //accessors:
  void set_proto                  (TProtoQuanti* proto) {_myProto = proto;}
  void set_nb_locus               (unsigned int val)    {_nb_locus = val;}
  void set_nb_traits              (unsigned int val)    {_nb_traits = val;}
  void set_seq_length             (unsigned int val)    {_seq_length = val;}
  void set_genomic_mutation_rate  (double val)          {_genomic_mutation_rate = val;}
  void set_init_value             (double* val, bool doInit) { _init_value = val; _doInitMutation = doInit;}
  void set_init_value             (double* val) { _init_value = val;} //this is for the quanti_init LCE
  void set_mutation_fptr          (double* (TProtoQuanti::* val) (void) ) {_getMutationValues = val;}
  void set_inherit_fptr           (void (TProtoQuanti::* val) (double*, double**)) {_inherit = val;}
  void set_eVariance              (double var)          {_eVariance = var;}

private:
    
  double **sequence;
  double *_phenotypes;
  
  unsigned int _nb_locus, _nb_traits, _seq_length;
  double _genomic_mutation_rate, *_init_value;
  bool _doInitMutation;
  double _eVariance;

  TProtoQuanti* _myProto;
  double* (TProtoQuanti::* _getMutationValues) (void);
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
  
  unsigned int get_nb_traits() {return _nb_traits;}
  unsigned int get_nb_locus() {return _nb_locus;}
  unsigned int get_seq_length () {return _seq_length;}
  double       get_env_var () {return _eVariance;}
  double get_mutation_correlation() {return _mutation_correlation;}

  void reset_mutation_pointers();
  bool setMutationParameters ();
  bool setDiallelicMutationModel();
  bool setContinuousMutationModel();
  void set_mutation_matrix_decomposition ();
  
  double* getMutationEffectBivariateGaussian   ();
  double* getMutationEffectUnivariateGaussian  ();
  double* getMutationEffectUnivariateDiallelic ();
  double* getMutationEffectBivariateDiallelic  ();
  
  void reset_recombination_pointers();
  bool setRecombinationMap ();
  bool set_recomb_table ();
  void recombine ();
  void inherit_free (double* seq, double** parent);
  void inherit_low  (double* seq, double** parent);
    
  //implements TraitPrototype:
  virtual   void            init (){}
  virtual   TTQuanti*       hatch ();
  virtual   TProtoQuanti*   clone ()          {return new TProtoQuanti(*this);}
  virtual   trait_t         get_type () const {return QUANT;}
  
  //implementation of SimComponent:
  virtual bool setParameters();
  virtual void loadFileServices ( FileServices* loader );
  virtual void loadStatServices ( StatServices* loader );
  
  //implementation of StorableComponent:
  virtual void store_data    ( BinaryStorageBuffer* saver  ) {saver->store(&_seq_length,sizeof(int));}
  virtual bool retrieve_data ( BinaryStorageBuffer* reader ) {reader->read(&_seq_length,sizeof(int));return true;}
  
private:    
  
  unsigned int _nb_locus, _nb_traits, _seq_length, _allele_model;
  double _allele_value[2];
  
  //mutations:
  TMatrix *_mutation_matrix;
  gsl_matrix *_gsl_mutation_matrix, *_evect;
  gsl_vector *_eval, *_effects_multivar;
  gsl_vector *_ws;
  double _genomic_mutation_rate, _mutation_correlation;
  double *_mutation_sigma, *_init_value, _effects_bivar[2];
  bool _doInitMutation;
  
  //recombination:
  unsigned int *_recomb_map;
  double _recomb_rate, _totRecombEventsMean;
  unsigned int _nb_chromosome, *_chrsmFirstLocusPosition, _nbLociPerChrsm, _superChrsmLength;
  
  double _eVariance;

  double* (TProtoQuanti::* _mutation_func_ptr) (void);  

  static unsigned int *_recLociPositionTable;
  static unsigned char *_recomb_positions;
  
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

  double _meanP[2], _meanG[2], _Va[2], _Vb[2], _Vp[2], _covar, _eigval[2], _eigvect[2][2];
  double *_pmeanP[2], *_pmeanG[2], *_pVa[2], *_pVp[2], *_pcovar, *_peigval[2], *_peigvect[4];
  
  unsigned int _nb_trait;
  bool _eVar;
  
  gsl_matrix *_G, *_evec;
  gsl_vector *_eval;
  gsl_eigen_symmv_workspace *_ws;
  
  DataTable< double > _phenoTable, _genoTable;
  unsigned int _table_set_gen, _table_set_age, _table_set_repl;
public:

    TTQuantiSH(TProtoQuanti* TP) 
    : TraitStatHandler<TProtoQuanti, TTQuantiSH> (TP), 
    _pcovar(0), _nb_trait(0), _eVar(0), _G(0), _evec(0), _eval(0), _ws(0),
    _table_set_gen(999999), _table_set_age(999999), _table_set_repl(999999)
    {
      for (unsigned int i = 0; i < 2; i++) {
        _pVa[i] = 0;
        _pVp[i] = 0;
        _pmeanP[i] = 0;
        _pmeanG[i] = 0;
        _peigval[i] = 0;
        _peigvect[i] = 0;
      }
      _pcovar = 0;
      _peigvect[2] = 0;
      _peigvect[3] = 0;
    }
  
  virtual ~TTQuantiSH() {resetPtrs(_pop->getPatchNbr());}
  
  void  resetPtrs(unsigned int patchNbr);
  
  virtual void init ( );
  virtual bool      setStatRecorders (std::string& token);
  void addQuanti (age_t AGE);
  void addEigen (age_t AGE);
  void addQuantiPerPatch (age_t AGE);
  void addAvgPerPatch (age_t AGE);
  void addVarPerPatch (age_t AGE);
  void addCovarPerPatch (age_t AGE);
  void addEigenPerPatch (age_t AGE);
  
  void              setDataTables             (age_t AGE);
  void              setAdultStats             ( ) {setStats(ADULTS);}
  void              setOffsprgStats           ( ) {setStats(OFFSPRG);}
  void              setStats                  (age_t AGE);
  double            getMeanPhenot             (unsigned int i) {return _meanP[i];}
  double            getVa                     (unsigned int i) {return _Va[i];}
  double            getVb                     (unsigned int i) {return _Vb[i];}
  double            getVp                     (unsigned int i) {return _Vp[i];}
  double            getQst                    (unsigned int i) {return _Vb[i]/(_Vb[i]+2*_Va[i]);}
  double            getCovar                  ( )              {return _covar;}
  double            getEigenValue             (unsigned int i) {return _eigval[i];}
  double            getEigenVectorElt         (unsigned int v, unsigned int t) {return _eigvect[t][v];}
  
  double            getMeanPhenotPerPatch     (unsigned int i, unsigned int p) {return _pmeanP[i][p];}
  double            getVaPerPatch             (unsigned int i, unsigned int p) {return _pVa[i][p];}
  double            getVpPerPatch             (unsigned int i, unsigned int p) {return _pVp[i][p];}
  double            getCovarPerPatch          (unsigned int p) {return _pcovar[p];}
  double            getEigenValuePerPatch     (unsigned int i, unsigned int p) {return _peigval[i][p];}
  double            getEigenVectorEltPerPatch (unsigned int v, unsigned int p) {return _peigvect[v][p];}
  
};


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

