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
#include "ttquanti_bitstring.h"

// ------------------------------------------------------------------------------
/**
*  TTQuanti_continuous_full_pleio : universal pleiotropy
 */
// ------------------------------------------------------------------------------
class TTQuanti_continuous_full_pleio_epistasis : public TTQuanti_continuous {


public:
  TTQuanti_continuous_full_pleio_epistasis() : TTQuanti_continuous() {}

  TTQuanti_continuous_full_pleio_epistasis(const TTQuanti_continuous_full_pleio_epistasis& TT) :
    TTQuanti_continuous(TT) {}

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


public:
  TTQuanti_diallelic_full_pleio_epistasis () : TTQuanti_diallelic() {}

  TTQuanti_diallelic_full_pleio_epistasis (const TTQuanti_diallelic_full_pleio_epistasis& TT) :
    TTQuanti_diallelic(TT) {}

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

public:
  TTQuanti_continuous_no_pleio_epistasis() : TTQuanti_continuous() {}

  TTQuanti_continuous_no_pleio_epistasis(const TTQuanti_continuous_no_pleio_epistasis& TT) :
    TTQuanti_continuous(TT) {}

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

public:
  TTQuanti_diallelic_no_pleio_epistasis() : TTQuanti_diallelic() {}

  TTQuanti_diallelic_no_pleio_epistasis(const TTQuanti_diallelic_no_pleio_epistasis& TT) :
    TTQuanti_diallelic(TT) {}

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
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_bitstring_no_pleio_epistasis : non-pleiotropic di-allelic bitstring with epistasis
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring_no_pleio_epistasis : public TTQuanti_diallelic_bitstring {

public:
  TTQuanti_diallelic_bitstring_no_pleio_epistasis() : TTQuanti_diallelic_bitstring() {}

  TTQuanti_diallelic_bitstring_no_pleio_epistasis(const TTQuanti_diallelic_bitstring_no_pleio_epistasis& TT) :
    TTQuanti_diallelic_bitstring(TT) {}

  virtual ~TTQuanti_diallelic_bitstring_no_pleio_epistasis() {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_diallelic_bitstring_no_pleio_epistasis*      clone ()     {return new TTQuanti_diallelic_bitstring_no_pleio_epistasis(*this);}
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
*  TTQuanti_diallelic_bitstring_full_pleio_epistasis : pleiotropic di-allelic bitstring with epistasis
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring_full_pleio_epistasis : public TTQuanti_diallelic_bitstring {

public:
  TTQuanti_diallelic_bitstring_full_pleio_epistasis () : TTQuanti_diallelic_bitstring() {}

  TTQuanti_diallelic_bitstring_full_pleio_epistasis (const TTQuanti_diallelic_bitstring_full_pleio_epistasis& TT) :
    TTQuanti_diallelic_bitstring(TT) {}

  virtual ~TTQuanti_diallelic_bitstring_full_pleio_epistasis () {}

  //TTtrait implementation:
  virtual void            init_sequence ();
  virtual TTQuanti_diallelic_bitstring_full_pleio_epistasis*      clone ()     {return new TTQuanti_diallelic_bitstring_full_pleio_epistasis(*this);}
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

