/*
 *  @file ttquanti_bitstring.h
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
 *  created on @date 10.02.2023
 *
 *  @author fred
 *
 */

#ifndef TTQUANTI_BITSTRING_H_
#define TTQUANTI_BITSTRING_H_

#include "ttquanti.h"
#include "bitstring.h"

// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_bitstring
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring : public TTQuanti  {

public:

  TTQuanti_diallelic_bitstring () : TTQuanti(), _sequence(0) //, _get_additive_genotype_funcPtr(0),
//  _get_dominant_genotype_funcPtr(0)
  {
//    message("CONSTRUCTOR::TTQuanti_continuous::CONSTRUCTOR\n");
  }

  TTQuanti_diallelic_bitstring (const TTQuanti& T) : TTQuanti(T), _sequence(0)
/*
      _get_additive_genotype_funcPtr(0),
      _get_dominant_genotype_funcPtr(0)
*/
  {
//    _get_additive_genotype_funcPtr = dynamic_cast<const TTQuanti_diallelic_bitstring& >(T)._get_additive_genotype_funcPtr;
//    _get_dominant_genotype_funcPtr = dynamic_cast<const TTQuanti_diallelic_bitstring& >(T)._get_dominant_genotype_funcPtr;

//    message("COPY CONSTRUCTOR::TTQuanti_continuous::COPY CONSTRUCTOR\n");
  }

  virtual ~TTQuanti_diallelic_bitstring () {reset();}

  virtual bool              get_allele_bit (unsigned int position, unsigned int allele) const;
  virtual void              set_allele_bit (unsigned int position, unsigned int allele, bool value);
  void                      set_bit_sequence (const bitstring* inseq);
  const bitstring&          get_bit_sequence (bool chromosome) const
                               {return _sequence[chromosome];}
  void                      inherit_free (const TTrait* mother, const TTrait* father);

  //implements TTrait:
  virtual   void            reset ();
  virtual   void            init  ();
  virtual   void            set_sequence (void** seq);
  virtual   void**          get_sequence () const                   {
    error("calling TTQuanti_diallelic_bitstring::get_sequence()\n");
    return (void**)NULL;
  }
  virtual   unsigned int    get_allele (int loc, int all) const ;
  virtual   double          get_allele_value (int locus, int allele) const;
  virtual   void            set_allele_value (unsigned int locus, unsigned int allele, double value);

  virtual   TTQuanti_diallelic_bitstring&       operator= (const TTrait& T);
  virtual   bool            operator== (const TTrait& T);
  virtual   bool            operator!= (const TTrait& T);

  //implements StorableComponent:
  virtual   void            store_data    ( BinaryStorageBuffer* saver  );
  virtual   bool            retrieve_data ( BinaryStorageBuffer* reader );

  //implements TTQuanti:
  virtual double            get_full_genotype     (unsigned int trait);
//  virtual void              set_allele   (int locus, int allele, double value) {_sequence[allele][locus] = value;}
  virtual void              mutate_add            (unsigned int position, unsigned int allele, double value)
                               {_sequence[allele].set(position, bool(value));}
  virtual void              mutate_inplace        (unsigned int position, unsigned int allele, double value)
                               {_sequence[allele].flip(position);}

protected:

  bitstring *_sequence;

};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_bitstring_no_pleio : single or multiple non-pleiotropic traits, di-allelic
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring_no_pleio : public TTQuanti_diallelic_bitstring {

public:
  TTQuanti_diallelic_bitstring_no_pleio() : TTQuanti_diallelic_bitstring(),
  _get_additive_genotype_funcPtr(0),
  _get_dominant_genotype_funcPtr(0),
  _needs_htz(false), _needs_hmz(false) {
//    message("CONSTRUCTOR::TTQuanti_diallelic_bitstring_no_pleio::CONSTRUCTOR\n");
  }

  TTQuanti_diallelic_bitstring_no_pleio(const TTQuanti_diallelic_bitstring_no_pleio& TT) : TTQuanti_diallelic_bitstring(TT),
      _get_additive_genotype_funcPtr(TT._get_additive_genotype_funcPtr),
      _get_dominant_genotype_funcPtr(TT._get_dominant_genotype_funcPtr),
      _needs_htz(TT._needs_htz), _needs_hmz(TT._needs_hmz)
  {}
//  {message("COPY CONSTRUCTOR::TTQuanti_diallelic_bitstring_no_pleio::COPY CONSTRUCTOR\n");}

  virtual ~TTQuanti_diallelic_bitstring_no_pleio() {}

  //TTtrait implementation:
  virtual void init  ();
  virtual void init_sequence ();
  virtual TTQuanti_diallelic_bitstring_no_pleio*      clone ()     {return new TTQuanti_diallelic_bitstring_no_pleio(*this);}
  virtual void show_up();

  //TTQuanti implementation:
  virtual double get_additive_genotype (const unsigned int trait) const;
  virtual double get_dominant_genotype (const unsigned int trait) const;
  virtual void   copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
      unsigned int to_locus, const TTQuanti *parent);
  virtual void   copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
  // Specializations
  virtual double get_additive_genotype_distr_effects (const unsigned int trait) const;
  virtual double get_additive_genotype_equal_effects (const unsigned int trait) const;

  virtual double get_dominant_genotype_distr_effects (const unsigned int trait) const;
  virtual double get_dominant_genotype_equal_effects (const unsigned int trait) const;
  virtual double get_dominant_genotype_equal_effectsAndDom (const unsigned int trait) const;

  void set_optimised_genotyper_func_ptr (bool has_equal_effect, bool has_equal_dom);

private:
  // func pointer to get_additive and get_dominant genotype values to allow for specialisation
  double (TTQuanti_diallelic_bitstring_no_pleio::* _get_additive_genotype_funcPtr ) (const unsigned int) const;
  double (TTQuanti_diallelic_bitstring_no_pleio::* _get_dominant_genotype_funcPtr ) (const unsigned int) const;

  // flags for lazy allocation of scratch buffers
  bool _needs_htz, _needs_hmz;
  // scratch buffers for dominance genotype computation, allocated only when dominance is active
  mutable bitstring _htz, _hmz;
};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_bitstring_full_pleio : pleiotropic di-allelic loci, max PD = 2
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring_full_pleio : public TTQuanti_diallelic_bitstring {

public:
  TTQuanti_diallelic_bitstring_full_pleio () : TTQuanti_diallelic_bitstring() {}

  TTQuanti_diallelic_bitstring_full_pleio (const TTQuanti_diallelic_bitstring_full_pleio& TT) : TTQuanti_diallelic_bitstring(TT) {}

  virtual ~TTQuanti_diallelic_bitstring_full_pleio () {}

  //TTtrait implementation:
  virtual void init_sequence ();
  virtual TTQuanti_diallelic_bitstring_full_pleio*      clone ()     {return new TTQuanti_diallelic_bitstring_full_pleio(*this);}
  virtual void show_up();

  //TTQuanti implementation:
  virtual double get_additive_genotype (const unsigned int trait) const;
  virtual double get_dominant_genotype (const unsigned int trait) const;
  virtual void   copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
      unsigned int to_locus, const TTQuanti *parent);
  virtual void   copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
};
// ------------------------------------------------------------------------------
/**
*  TTQuanti_diallelic_bitstring_var_pleio : variable pleiotropic di-allelic loci, max PD = 2
 */
// ------------------------------------------------------------------------------
class TTQuanti_diallelic_bitstring_var_pleio : public TTQuanti_diallelic_bitstring {

public:
  TTQuanti_diallelic_bitstring_var_pleio () : TTQuanti_diallelic_bitstring() {}

  TTQuanti_diallelic_bitstring_var_pleio (const TTQuanti_diallelic_bitstring_var_pleio& TT) : TTQuanti_diallelic_bitstring(TT) {}

  virtual ~TTQuanti_diallelic_bitstring_var_pleio () {}

  unsigned int get_sequence_block_size (unsigned int from, unsigned int to);

  //TTtrait implementation:
  virtual void init_sequence ();
  virtual TTQuanti_diallelic_bitstring_var_pleio*      clone ()     {return new TTQuanti_diallelic_bitstring_var_pleio(*this);}
  virtual void show_up();

  //TTQuanti implementation:
  virtual double get_additive_genotype (const unsigned int trait) const;
  virtual double get_dominant_genotype (const unsigned int trait) const;
  virtual void   copy_sequence_block   (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
      unsigned int to_locus, const TTQuanti *parent);
  virtual void   copy_sequence_1locus  (sex_t SEX, unsigned int chromosome, unsigned int at,
                                                   const TTQuanti *parent);
};




#endif /* TTQUANTI_BITSTRING_H_ */
