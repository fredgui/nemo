/*
 *  modifier.h
 *  Nemo-mod
 *
 *  Created by fred on 17.06.10.
 *  Copyright 2010 __MyCompanyName__. All rights reserved.
 *
 */
#ifndef TTMODIFIER_H
#define TTMODIFIER_H

#include "ttrait.h"
#include "types.h"
#include "filehandler.h"
#include "stathandler.h"
#include "metapop.h"
#include "binarystoragebuffer.h"
#include <cmath>

class TProtoModifier;
class TTModifierSH;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier ******

// ----------------------------------------------------------------------------------------
class TTModifier : public TTrait {
  
private:
  TProtoModifier* _myProto;
  
  trait_t _type;

  double _mut_rate;
  double _init_freq[3];
  
  //model parameters:
  double _alpha[2], _delta_alpha[2];
  double _rho, _delta_rho;
  double _beta1, _beta2;
  double _c, _n, _invn;
  double _r, _R; //recombination rates
  double _fitness_scaling_factor;
  //genotype (haploid)
  unsigned char _sequence[3];
  //phenotype should be the fitness here
  double _phenotype;
  
public:
  
  TTModifier () : _myProto(0), _mut_rate(0), _rho(0), _delta_rho(0), _beta1(0), _beta2(0), _c(0), _n(0),
                  _invn(0), _r(0), _R(0), _fitness_scaling_factor(0), _phenotype(0) {_type = "modif";}
  TTModifier (const TTModifier& T) : _myProto(T._myProto),_mut_rate(T._mut_rate), _rho(T._rho), _delta_rho(T._delta_rho), 
                                     _beta1(T._beta1), _beta2(T._beta2), _c(T._c), _n(T._n),_invn(T._invn),
                                     _r(T._r), _R(T._R), _fitness_scaling_factor(T._fitness_scaling_factor),
                                     _phenotype(T._phenotype)
  { 
    _init_freq[0] = T._init_freq[0];
    _init_freq[1] = T._init_freq[1];
    _init_freq[2] = T._init_freq[2];
    _alpha[0] = T._alpha[0];
    _alpha[1] = T._alpha[1];
    _delta_alpha[0] = T._delta_alpha[0];
    _delta_alpha[1] = T._delta_alpha[1];
  }
  
  virtual ~TTModifier(){}
  
  
  ///@name Setters
  ///@{
  void set_mut_rate                    (double val)        {_mut_rate = val;}
  void set_init_freq                   (double* val)       {_init_freq[0] = val[0];_init_freq[1] = val[1];_init_freq[2] = val[2];}
//  void set_alpha                       (double* val)       {_alpha[0] = val[0]; _alpha[1] = val[1];}
//  void set_delta_alpha                 (double* val)       {_delta_alpha[0] = val[0]; _delta_alpha[1] = val[1];}
//  void set_rho                         (double val)        {_rho = val;}
//  void set_delta_rho                   (double val)        {_delta_rho = val;}
//  void set_beta1                       (double val)        {_beta1 = val; _beta2 = 1.0 - val;}
//  void set_c                           (double val)        {_c = val; _cc = 1.0 - val;}
//  void set_n                           (double val)        {_n = val; _invn = 1.0/val;}
  void set_r                           (double val)        {_r = val;}
  void set_R                           (double val)        {_R = val;}
//  void set_fitness_scaling_factor      (double val)        {_fitness_scaling_factor = val;}
  void set_proto                       (TProtoModifier* T) {_myProto = T;}
  
  void get_sequence         (unsigned char* seq)          {
    seq[0] = _sequence[0];
    seq[1] = _sequence[1];
    seq[2] = _sequence[2];
   }
  unsigned char*  get_sequence         (char c)            {return _sequence;}
  void  set_allele                     (unsigned int l, unsigned char a) {_sequence[l] = a;}

//  
//  double resource (unsigned int loc) {return _alpha[loc] + _sequence[loc]*_delta_alpha[loc];}//allele 0 contributes alpha to the trait
//  double allocate (unsigned int all) {return _rho + all*_delta_rho;} //all is 0 (M1) or 1 (M2); allele 0 allocates rho*gene product
//  double phenot   (unsigned int t)   {
//    register double p[2];
//    p[0] = 1-allocate(_sequence[0]); //this is allcation of A to trait 1
//    p[1] = 1 - p[0];
//    return p[t]*resource(1) + p[!t]*resource(2); //t is 0 or 1
//  }
//  double w            (double x) {return _cc+_c*pow(1.0 - pow(1-x,_n), _invn);} //the fitness function
//  double fitness      (){return (_beta1*w(phenot(0)) + _beta2*w(phenot(1)))*_fitness_scaling_factor;} //total fitness
  ///@}
  ///@name Implementations
  ///@{
  virtual void    init                 ( )                 { _sequence[0] = 0; _sequence[1] = 0; _sequence[2] = 0; }
  virtual void    init_sequence        ( );
  virtual void    reset                ( )                 {init();}
  virtual void    inherit              (TTrait* mother, TTrait* father);
  virtual void    mutate               ( );
  virtual trait_t get_type             ( ) const           {return _type;}
  virtual void    set_value            ( );
  virtual void*   getValue             ( )                 {return &_phenotype;}
  virtual void**  get_sequence         ( ) const           {return (void**)&_sequence;}
  virtual void*   get_allele           (int loc, int all) const {return (void*)&_sequence[loc];}
  virtual void    set_sequence         (void** seq)        { }
  virtual void*   set_trait            (void* value)       {return value;}
  virtual void    show_up              ( );
  virtual TTModifier*  clone          ( )                 {return new TTModifier(*this);}
  virtual TTModifier& operator= (const TTrait& TP);
  virtual bool operator== (const TTrait& TP);
  virtual bool operator!= (const TTrait& TP);
  
  //implements StorableComponent: 
  virtual void    store_data       (BinaryStorageBuffer* saver)  {saver->store(&_sequence, 3 * sizeof(unsigned char));}
  virtual bool    retrieve_data    (BinaryStorageBuffer* reader) {reader->read(&_sequence, 3 * sizeof(unsigned char));return true;}
  ///@}
  
};
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TProtoModifier ******

// ----------------------------------------------------------------------------------------
class TProtoModifier : public TraitPrototype {
private:
  trait_t _type;
  
  double _mut_rate;
  double _init_freq[3];
  
  //model parameters:
  double _alpha[2], _delta_alpha[2];
  double _rho, _delta_rho;
  double _beta1, _beta2;
  double _c, _n, _invn;
  double _r, _R;
  double _max_fitness, _fitness_scaling_factor;
  double _fitness_table[2][2][2];
  
  TTModifierSH* _stats;
  
public:
  TProtoModifier();
  TProtoModifier(const TProtoModifier& T);
  virtual ~TProtoModifier();
  
  double resource (unsigned int loc, unsigned int all);
  double allocate (unsigned int all) ;
  double phenot   (unsigned int M, unsigned int A, unsigned int B, unsigned int t);
  double w            (double x) ;
  double fitness      (unsigned int M, unsigned int A, unsigned int B);
  void   setFitnessTable ();
  double getFitness  (unsigned char seq[3]) {return _fitness_table[(unsigned int)seq[0]][(unsigned int)seq[1]][(unsigned int)seq[2]];}
  void   updateRho   ( )  { _rho += _delta_rho; }
  double getRho      ( )  {return _rho;}
  double getDeltaRho ( )  {return _delta_rho;}
  
  //implements TraitPrototype:
  virtual   void              init (){}
  virtual   TTModifier*      hatch ();
  virtual   TProtoModifier*  clone () {return new TProtoModifier(*this);}
  virtual   trait_t       get_type () const {return _type;}
  //implements StorableComponent: 
  virtual void    store_data       (BinaryStorageBuffer* saver)  {}//saver->store(&_type, sizeof(trait_t));saver->store(&_gender, sizeof(sex_t));}
  virtual bool    retrieve_data    (BinaryStorageBuffer* reader) {return true;}//reader->read(&_type, sizeof(trait_t));reader->read(&_gender, sizeof(sex_t));return true;}
  //implements SimComponent:
  virtual bool setParameters();
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader );
  
  
};
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifierSH ******

// ----------------------------------------------------------------------------------------
class TTModifierSH : public TraitStatHandler<TProtoModifier, TTModifierSH> {
private:
  
  double _frequencies[3];

public:
  
  TTModifierSH (TProtoModifier* TP) : TraitStatHandler<TProtoModifier, TTModifierSH> ( TP ) {}
  virtual ~TTModifierSH() {}
  
//  virtual void init();
  virtual bool setStatRecorders(string& token);
  
  void   setAdltAlleleFreq () {setAlleleFreq(ADLTx);}
  void   setOffAlleleFreq  () {setAlleleFreq(OFFSx);}
  void   setAlleleFreq     (age_idx AGE);
  double getModFreq  () {return _frequencies[0];}
  double getAFreq    () {return _frequencies[1];}
  double getBFreq    () {return _frequencies[2];}
  double getMeanPhenotype (unsigned int t, age_idx AGE);
  double getAdltPhenot    (unsigned int t) {return getMeanPhenotype(t, ADLTx);}
  double getOffPhenot     (unsigned int t) {return getMeanPhenotype(t, OFFSx);}
  double getMeanRho       ( );
  double getAdltRho       ( ) {return getMeanRho();}
  double getOffRho        ( ) {return getMeanRho();}
};


/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_with_mutation ******

// ----------------------------------------------------------------------------------------
class TTModifier_mut : public TTrait {
  
private:
  
  trait_t _type;
  
  double _mut_rate, _rho_mut_rate, _rho_stdev, _rho_cor;
  double _init_freq[2];
  double _init_rho[2];
  
  //model parameters:
  double _alpha[2], _delta_alpha[2];
  double _beta1, _beta2;
  double _c, _n[2], _invn[2];
  double _r, _R; //recombination rates
  double _p; //stochastic switch freq
  void (TTModifier_mut::* _inheritFuncPtr) (TTrait*,TTrait*);
  //genotype (haploid)
  double _rho[2]; //, _delta_rho[2];
  unsigned char _sequence[2];
  //phenotype should be the fitness here
  double _phenotype;
  
public:
  
  TTModifier_mut () : _mut_rate(0), _rho_mut_rate(0),  _rho_stdev(0), _rho_cor(0), _beta1(0), 
  _beta2(0), _c(0), _r(0), _R(0), _p(0), _inheritFuncPtr(0), _phenotype(0)
  {_type = "modmu";}
  
  TTModifier_mut (const TTModifier_mut& T);
  
  virtual ~TTModifier_mut(){}
  
  
  //@name Setters
  //@{
  void set_mut_rate                    (double val)        {_mut_rate = val;}
  void set_rho_params                  (double m, double s, double c) {_rho_mut_rate = m; _rho_stdev = s; _rho_cor = c;}
  void set_init_freq                   (double* val)       {_init_freq[0] = val[0];_init_freq[1] = val[1];_init_freq[2] = val[2];}
  void set_alpha                       (double* val)       {_alpha[0] = val[0]; _alpha[1] = val[1];}
  void set_delta_alpha                 (double* val)       {_delta_alpha[0] = val[0]; _delta_alpha[1] = val[1];}
  void set_rho                         (double* val)       {_init_rho[0] = val[0];_init_rho[1] = val[1];}
//  void set_delta_rho                   (double* val)       {_delta_rho[0] = val[0];_delta_rho[1] = val[1];}
  void set_beta1                       (double val)        {_beta1 = val; _beta2 = 1.0 - val;}
  void set_n                           (double* val)       {_n[0] = val[0]; _invn[0] = 1.0/val[0]; _n[1] = val[1]; _invn[1] = 1.0/val[1];}
  void set_r                           (double val)        {_r = val;}
  void set_R                           (double val)        {_R = val;}
  void set_c                           (double val)        {_c = val;}
  void set_noise_params                (double val);//        {_p = val;}
  
  void get_sequence                    (unsigned char* seq) {
    seq[0] = _sequence[0];
    seq[1] = _sequence[1];
  }
  unsigned char*  get_sequence         (char c)            {return _sequence;}
  
  double* get_rho ( ) {return _rho;}
  
  double get_rho (unsigned int i) {return _rho[i];}
  
  void  set_allele                     (unsigned int l, unsigned char a) {_sequence[l] = a;}
  
  double resource (unsigned int loc) {return _alpha[loc] + _sequence[loc]*_delta_alpha[loc];}//allele 0 contributes alpha to the trait
  
  double allocate (unsigned int loc, unsigned int t) {return ( t ? _rho[loc] : 1-_rho[loc]);} // t = 0 is trait 1
  
  double phenot   (unsigned int trait)   {
    return allocate(0, trait)*resource(0) + allocate(1, trait)*resource(1); //resource(0) is for locus A
  }
  
  double w            (double x, unsigned int i) {return 1-_c*pow(1.0 - pow(x,_invn[i]), _n[i]);} //the fitness function
  
  double fitness      (){return _beta1*w(phenot(0), 0) + _beta2*w(phenot(1), 1);} //total fitness
  
  void    inherit_Noise          (TTrait* mother, TTrait* father);
  void    inherit_noNoise        (TTrait* mother, TTrait* father);
  //@}
  //@name Implementations
  //@{
  virtual void    init                 ( )                 { _sequence[0] = 0; _sequence[1] = 0; }
  virtual void    init_sequence        ( );
  virtual void    reset                ( )                 {init();}
  virtual void    inherit              (TTrait* mother, TTrait* father) {(this->*_inheritFuncPtr)(mother,father);}
  virtual void    mutate               ( );
  virtual trait_t get_type             ( ) const           {return _type;}
  virtual void    set_value            ( );
  virtual void*   getValue             ( )                 {return &_phenotype;}
  virtual void**  get_sequence         ( ) const           {return (void**)&_sequence;}
  virtual void*   get_allele           (int loc, int all) const {return (void*)&_sequence[loc];}
  virtual void    set_sequence         (void** seq)        { }
  virtual void*   set_trait            (void* value)       {return value;}
  virtual void    show_up              ( );
  virtual TTrait*  clone          ( )                 {return new TTModifier_mut(*this);}
  virtual TTModifier_mut& operator= (const TTrait& TP);
  virtual bool operator== (const TTrait& TP);
  virtual bool operator!= (const TTrait& TP);
  
  //implements StorableComponent: 
  virtual void    store_data       (BinaryStorageBuffer* saver)  {saver->store(&_rho,2*sizeof(double));saver->store(&_sequence, 2 * sizeof(unsigned char));}
  virtual bool    retrieve_data    (BinaryStorageBuffer* reader) {reader->read(&_rho,2*sizeof(double));reader->read(&_sequence, 2 * sizeof(unsigned char));return true;}
  //@}
  
};

class TTModifier_mutSH;
class TTModifier_mutFH;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

  //                               ****** TProtoModifier ******

  // ----------------------------------------------------------------------------------------
class TProtoModifier_mut : public TraitPrototype {
private:
  trait_t _type;
  
  double _mut_rate, _rho_mut_rate, _rho_stdev, _rho_cor;
  double _init_freq[3];
  
    //model parameters:
  double _alpha[2], _delta_alpha[2];
  double _rho[2];
  double _beta1, _beta2;
  double _c, _n[2];
  double _r, _R;
  double _p;
//  double _max_fitness;
//  double _fitness_table[2][2][2];
  
  TTModifier_mutSH* _stats;
  TTModifier_mutFH* _writer;
  
public:
  TProtoModifier_mut();
  TProtoModifier_mut(const TProtoModifier_mut& T);
  virtual ~TProtoModifier_mut();
  
//  double resource (unsigned int loc, unsigned int all);
//  double allocate (unsigned int all) ;
//  double phenot   (unsigned int M, unsigned int A, unsigned int B, unsigned int t);
//  double w            (double x) ;
//  double fitness      (unsigned int M, unsigned int A, unsigned int B);
//  void   setFitnessTable ();
//  double getFitness  (unsigned char seq[3]) {return _fitness_table[(unsigned int)seq[0]][(unsigned int)seq[1]][(unsigned int)seq[2]];}
//  void   updateRho   ( )  { _rho += _delta_rho; }
//  double getRho      ( )  {return _rho;}
//  double getDeltaRho ( )  {return _delta_rho;}
  
    //implements TraitPrototype:
  virtual   void              init (){}
  virtual   TTModifier_mut*      hatch ();
  virtual   TProtoModifier_mut*  clone () {return new TProtoModifier_mut(*this);}
  virtual   trait_t       get_type () const {return _type;}
    //implements StorableComponent: 
  virtual void    store_data       (BinaryStorageBuffer* saver)  {}//saver->store(&_type, sizeof(trait_t));saver->store(&_gender, sizeof(sex_t));}
  virtual bool    retrieve_data    (BinaryStorageBuffer* reader) {return true;}//reader->read(&_type, sizeof(trait_t));reader->read(&_gender, sizeof(sex_t));return true;}
                                                                               //implements SimComponent:
  virtual bool setParameters();
  virtual void loadFileServices ( FileServices* loader );
  virtual void loadStatServices ( StatServices* loader );
  
  
};


/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_mutSH ******

// ----------------------------------------------------------------------------------------
class TTModifier_mutSH : public TraitStatHandler<TProtoModifier_mut, TTModifier_mutSH> {
private:
  
  double _frequencies[2], _rho[2];
  
public:
  
  TTModifier_mutSH (TProtoModifier_mut* TP) : TraitStatHandler<TProtoModifier_mut, TTModifier_mutSH> ( TP ) {}
  virtual ~TTModifier_mutSH() {}
  
    //  virtual void init();
  virtual bool setStatRecorders(string& token);
  
  void   setAdltAlleleFreq () {setAlleleFreq(ADLTx);}
  void   setOffAlleleFreq  () {setAlleleFreq(OFFSx);}
  void   setAlleleFreq     (age_idx AGE);
  double getFreq           (unsigned int loc) {return _frequencies[loc];}
  double getMeanPhenotype  (unsigned int t, age_idx AGE);
  double getAdltPhenot     (unsigned int t) {return getMeanPhenotype(t, ADLTx);}
  double getOffPhenot      (unsigned int t) {return getMeanPhenotype(t, OFFSx);}
  double getRho            (unsigned int loc) {return _rho[loc];}
};

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                               ****** TTModifier_mutFH ******

// ----------------------------------------------------------------------------------------
class TTModifier_mutFH : public TraitFileHandler<TProtoModifier_mut> {  
  
public:
  
  TTModifier_mutFH (TProtoModifier_mut* TP) : 
  TraitFileHandler<TProtoModifier_mut> ( TP, ".txt" ) {}
  
  virtual ~TTModifier_mutFH() {}

  void print (ofstream& FH, Patch* patch, age_idx age);
  
  virtual void FHwrite  ();
  
  virtual void FHread (string& filename) {}
  

};


#endif
