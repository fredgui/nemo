/**
*  @file ttquanti_epistasis.h
*  Nemo2
*
*   Copyright (C) 2023 Frederic Guillaume
*   frederic.guillaume@helsinki.fi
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
*  created on @date 28.11.2023
* 
*  @author fred
*/

#ifndef TTQUANTI_EPISTASIS_H
#define TTQUANTI_EPISTASIS_H

#include "ttquanti.h"



// ------------------------------------------------------------------------------
/**
*  TProtoQuanti
 */
// ------------------------------------------------------------------------------
class TProtoQuantiEpistasis : public TProtoQuanti {

public:

  TProtoQuantiEpistasis                                          ();
  TProtoQuantiEpistasis                                          (const TProtoQuantiEpistasis& T);
  virtual ~TProtoQuantiEpistasis                                 ();

  //implements TraitPrototype:
  virtual void              reset                                () {TTProtoWithMap::reset();}
  virtual TTQuanti*         hatch                                ();
  virtual TProtoQuantiEpistasis* clone                           () {return new TProtoQuantiEpistasis(*this);}
  virtual trait_t           get_type                             () const {return QUANT;}

  //implementation of SimComponent:
  virtual bool              setParameters                        ();
  virtual void              loadFileServices                     ( FileServices* loader );
  virtual void              loadStatServices                     ( StatServices* loader );
  virtual bool              resetParameterFromSource             (std::string param, SimComponent* cmpt) {return false;}

  // PUBLIC MEMBERS
  bool                      setEpistasisParameters               ();
  double                    get_epistatic_mean                   () {return _epistatic_mean;}
  double                    get_epistatic_variance               () {return _epistatic_variance;}
  double                    get_epistatic_prop_large             () {return _epistatic_prop_large;}
  double                    get_epistatic_large_mean             () {return _epistatic_large_mean;}
  double                    get_epistatic_large_variance         () {return _epistatic_large_variance;}
  unsigned int              get_num_epi_coefs                    () {return _num_epi_coefs;}
  bool                      do_epistasis                         () {return _epistasis;}
  const vector< double >&   get_epi_coefs                        ()  const  {return _epistatic_coefs_matrix;}
  const TMatrix&            get_epi_coef_index                   ()  const  {return _epistatic_coefs_indices;}

private:

  // PRIVATE MEMBERS
  bool                      _epistasis;
  double                    _epistatic_mean,
                            _epistatic_variance,
                            _epistatic_prop_large,
                            _epistatic_large_mean,
                            _epistatic_large_variance;
  unsigned int              _num_epi_coefs;
  vector< double >          _epistatic_coefs_matrix;
  TMatrix                   _epistatic_coefs_indices;


};

// ------------------------------------------------------------------------------
/**
*  TTQuanti_continuous_full_pleio : universal pleiotropy
 */
// ------------------------------------------------------------------------------
class TTQuanti_continuous_full_pleio_epistasis : public TTQuanti_continuous {

  TProtoQuantiEpistasis*  _myEpistProto;

public:
  TTQuanti_continuous_full_pleio_epistasis() : TTQuanti_continuous(), _myEpistProto(0) {}

  TTQuanti_continuous_full_pleio_epistasis(const TTQuanti_continuous_full_pleio_epistasis& TT) :
    TTQuanti_continuous(TT), _myEpistProto(TT._myEpistProto) {}

  virtual ~TTQuanti_continuous_full_pleio_epistasis() {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_continuous_full_pleio_epistasis*      clone ()     {return new TTQuanti_continuous_full_pleio_epistasis(*this);}
  virtual void            show_up();

  //TTQuanti implementation:
  virtual double          get_additive_genotype (const unsigned int trait) const;
  virtual double          get_dominant_genotype (const unsigned int trait) const;
  virtual void            copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
                                                   unsigned int to_locus, const TTQuanti *parent);
  virtual void            copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
  double                  get_epistatic_genotype (const vector<double>& genotypes) const;
};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_full_pleio : pleiotropic di-allelic loci, max PD = 2
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_full_pleio_epistasis : public TTQuanti_diallelic {

  TProtoQuantiEpistasis*  _myEpistProto;

public:
  TTQuanti_diallelic_full_pleio_epistasis () : TTQuanti_diallelic(), _myEpistProto(0) {}

  TTQuanti_diallelic_full_pleio_epistasis (const TTQuanti_diallelic_full_pleio_epistasis& TT) :
    TTQuanti_diallelic(TT), _myEpistProto(TT._myEpistProto) {}

  virtual ~TTQuanti_diallelic_full_pleio_epistasis () {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_diallelic_full_pleio_epistasis*      clone ()     {return new TTQuanti_diallelic_full_pleio_epistasis(*this);}
  virtual void            show_up();

  //TTQuanti implementation:
  virtual double          get_additive_genotype (const unsigned int trait) const;
  virtual double          get_dominant_genotype (const unsigned int trait) const;
  virtual void            copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
                                                   unsigned int to_locus, const TTQuanti *parent);
  virtual void            copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
  double                  get_epistatic_genotype (const vector<double>& genotypes) const;
};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_continuous_no_pleio : multiple non-pleiotropic traits with epistasis
 */
// ------------------------------------------------------------------------------
class TTQuanti_continuous_no_pleio_epistasis : public TTQuanti_continuous {

  TProtoQuantiEpistasis*  _myEpistProto;

public:
  TTQuanti_continuous_no_pleio_epistasis() : TTQuanti_continuous(), _myEpistProto(0) {}

  TTQuanti_continuous_no_pleio_epistasis(const TTQuanti_continuous_no_pleio_epistasis& TT) :
    TTQuanti_continuous(TT), _myEpistProto(TT._myEpistProto) {}

  virtual ~TTQuanti_continuous_no_pleio_epistasis() {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_continuous_no_pleio_epistasis*      clone ()     {return new TTQuanti_continuous_no_pleio_epistasis(*this);}
  virtual void            show_up();

  //TTQuanti implementation:
  virtual double          get_additive_genotype (const unsigned int trait) const;
  virtual double          get_dominant_genotype (const unsigned int trait) const;
  virtual void            copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
                                                   unsigned int to_locus, const TTQuanti *parent);
  virtual void            copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
  double                  get_epistatic_genotype (const vector<double>& genotypes) const;
};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_no_pleio_epistasis : single or multiple non-pleiotropic traits, di-allelic
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_no_pleio_epistasis : public TTQuanti_diallelic {

  TProtoQuantiEpistasis*  _myEpistProto;

public:
  TTQuanti_diallelic_no_pleio_epistasis() : TTQuanti_diallelic(), _myEpistProto(0) {}

  TTQuanti_diallelic_no_pleio_epistasis(const TTQuanti_diallelic_no_pleio_epistasis& TT) :
    TTQuanti_diallelic(TT), _myEpistProto(TT._myEpistProto) {}

  virtual ~TTQuanti_diallelic_no_pleio_epistasis() {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_diallelic_no_pleio_epistasis*      clone ()     {return new TTQuanti_diallelic_no_pleio_epistasis(*this);}
  virtual void            show_up();

  //TTQuanti implementation:
  virtual double          get_additive_genotype (const unsigned int trait) const;
  virtual double          get_dominant_genotype (const unsigned int trait) const;
  virtual void            copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
                                                   unsigned int to_locus, const TTQuanti *parent);
  virtual void            copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);

  double                  get_epistatic_genotype (const vector<double>& genotypes) const;
};


#endif

