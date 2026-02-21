/*
 * @file ttquanti_bitstring.cc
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
 */

#include "ttquanti_bitstring.h"
#include "Uniform.h"

// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_bitstring

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTQuanti_diallelic_bitstring& TTQuanti_diallelic_bitstring::operator= (const TTrait& T)
{
  const TTQuanti_diallelic_bitstring& TQ = dynamic_cast<const TTQuanti_diallelic_bitstring&>(T);

  assert(*this == TQ);  // to make sure that the sequences are of same length

  if(this != &TQ) {

    init();

    _sequence[0].copy(TQ._sequence[0]);
    _sequence[1].copy(TQ._sequence[1]);

    set_value();
  }

  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTQuanti_diallelic_bitstring::operator== (const TTrait& T)
    {
  if(this->get_type().compare(T.get_type()) != 0) return false;

  const TTQuanti_diallelic_bitstring& TQ = dynamic_cast<const TTQuanti_diallelic_bitstring&>(T);

  if(this != &TQ) {
    if(_myProto->get_num_locus() != TQ._myProto->get_num_locus()) return false;
    if(_myProto->get_num_traits() != TQ._myProto->get_num_traits()) return false;
    if(_myProto->get_seq_length() != TQ._myProto->get_seq_length()) return false;
    if(_myProto->get_pleiotropy_type() != TQ._myProto->get_pleiotropy_type()) return false;
  }
  return true;
    }
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTQuanti_diallelic_bitstring::operator!= (const TTrait& T)
{
  if(!((*this) == T) )
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// get_allele_bit
// ----------------------------------------------------------------------------------------
bool TTQuanti_diallelic_bitstring::get_allele_bit (unsigned int position, unsigned int allele) const
{
  assert(position < _myProto->get_seq_length() && allele < 2);

  return _sequence[allele][position];
}
// ----------------------------------------------------------------------------------------
// set_allele_bit
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring::set_allele_bit (unsigned int position, unsigned int allele, bool value)
{
  assert(position < (int)_myProto->get_seq_length() && allele < 2);

  _sequence[allele].set(position, value); // avoiding reference
}

// ----------------------------------------------------------------------------------------
// get_allele
// ----------------------------------------------------------------------------------------
unsigned int TTQuanti_diallelic_bitstring::get_allele (int position, int allele) const
{
  assert(position < (int)_myProto->get_seq_length() && allele < 2);

  return _sequence[allele][position];
}
// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring::get_allele_value (int position, int all) const
{
  // beware that get_diallele_value() expects a locus ID, not a sequence position!!!

  assert(position < (int)_myProto->get_seq_length() && all < 2);

  return _myProto->get_seq_diallele_value( position, (unsigned int)_sequence[all][position] );
}
// ----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring::set_allele_value (unsigned int position, unsigned int allele, double value)
{
//  assert(position);
  bool a = _sequence[allele][position];
  double refval1 = _myProto->get_seq_diallele_value( position, a );
  double refval2 = _myProto->get_seq_diallele_value( position, !a );

  if( refval1 != value && refval2 != value )
    fatal("trait quant::trying to set allele %i at position %i to value %f, which is not as set in the input allele table (%f, %f)\n",
        allele, position, value, refval1, refval2);

  if( refval1 != value )
    _sequence[allele].flip(position);
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring::init ()
{
  reset();

  _sequence = new bitstring [2];
  _sequence[0].reset(_myProto->get_seq_length());
  _sequence[1].reset(_myProto->get_seq_length());

  _phenotypes = new double [_myProto->get_num_traits()];
  _genotypic_values = new double [_myProto->get_num_traits()];

  memset(_phenotypes, 0.0, _myProto->get_num_traits()*sizeof(double));
  memset(_genotypic_values, 0.0, _myProto->get_num_traits()*sizeof(double));
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring::reset ()
{
  if(_sequence) {
    delete [] _sequence;
    _sequence = NULL;
  }

  if(_phenotypes) delete [] _phenotypes;
  _phenotypes = NULL;
  if(_genotypic_values) delete [] _genotypic_values;
  _genotypic_values = NULL;

}
// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_diallelic_bitstring::get_full_genotype (unsigned int trait)
{ //returns genotypic value that includes dominance effects if any
  return _myProto->get_genotypic_value(this, trait);
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring::store_data ( BinaryStorageBuffer* saver )
{
  size_t wnb = _sequence[0].nb_words();
  size_t bytes = sizeof(bitstring::_ul);

  for(size_t i = 0; i < wnb; i++)
    saver->store(_sequence[0].getword_atIdx(i), bytes);

  for(size_t i = 0; i < wnb; i++)
    saver->store(_sequence[1].getword_atIdx(i), bytes);
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
inline bool TTQuanti_diallelic_bitstring::retrieve_data ( BinaryStorageBuffer* reader )
{
  size_t wnb = _sequence[0].nb_words();
  size_t bytes = wnb * sizeof(bitstring::_ul);
  bitstring::_ul *srce = new bitstring::_ul [wnb];

  reader->read(srce, bytes);
  _sequence[0].set_data(srce,wnb);

  reader->read(srce, bytes);
  _sequence[1].set_data(srce,wnb);

  delete [] srce;

  return true;
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring::set_sequence(void** seq)
{
  error("Calling TTQuanti_diallelic_bitstring::set_sequence(), should be calling TTQuanti_diallelic_bitstring::set_bit_sequence()\n");
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring::set_bit_sequence (const bitstring* inseq)
{
  init();
  _sequence[0].copy(inseq[0]);
  _sequence[1].copy(inseq[1]);
}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_bitstring_no_pleio

// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_no_pleio::init ()
{
  TTQuanti_diallelic_bitstring::init();

  // allocate scratch buffers only when dominance optimisation needs them
  if(_needs_htz) _htz.reset(_myProto->get_seq_length());
  if(_needs_hmz) _hmz.reset(_myProto->get_seq_length());
}
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring_no_pleio::set_optimised_genotyper_func_ptr (bool has_equal_effect, bool has_equal_dom)
{
  if(has_equal_effect) {

    _get_additive_genotype_funcPtr = &TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype_equal_effects;

    if(has_equal_dom) {
      _get_dominant_genotype_funcPtr = &TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_equal_effectsAndDom;
      _needs_htz = true;
      _needs_hmz = true;
    } else {
      _get_dominant_genotype_funcPtr = &TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_equal_effects;
      _needs_htz = true;
    }

  } else {
    _get_additive_genotype_funcPtr = &TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype_distr_effects;
    _get_dominant_genotype_funcPtr = &TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_distr_effects;
  }
}
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype (const unsigned int trait) const
{
  return (this->*_get_additive_genotype_funcPtr)(trait);
}
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype_distr_effects (const unsigned int trait) const
{
  unsigned int L   = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map

  double genotype = 0;
  for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype_equal_effects (const unsigned int trait) const
{
  unsigned int L   = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map

  // bulk path: replace O(L) per-bit loop with two popcount calls over [pos, pos+L)
  unsigned int n0 = _sequence[0].count(pos, pos + L);
  unsigned int n1 = _sequence[1].count(pos, pos + L);
  return 2.0 * L * _myProto->get_equal_val_0()
      + (n0 + n1) * _myProto->get_equal_val_diff();
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype (const unsigned int trait) const
{
  return (this->*_get_dominant_genotype_funcPtr)(trait);
}
// ----------------------------------------------------------------------------------------
// Both the additive and dominance coefficient varies, no gain possible when dom coeff is constant
inline double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_distr_effects (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  unsigned int locID;

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    locID = _myProto->get_locus_ID(j, trait);
    genotype += _myProto->get_genotype_with_dominance(
        _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ) ,
        _myProto->get_seq_diallele_value( pos, _sequence[1][pos] ),
        locID,
        trait);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// The additive effects are constant across loci but the dominance coefficient varies
inline double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_equal_effects (const unsigned int trait) const
{
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  unsigned int locID;
  unsigned long word;

  // additive effects are equal across loci, only dominance varies
  double het_val = fabs(_myProto->get_equal_val_1() - _myProto->get_equal_val_0());

  double genotype = get_additive_genotype_equal_effects(trait); // includes add efx of all loci

  _htz.copy(_sequence[0]);
  _htz ^= _sequence[1];              // XOR: heterozygous loci have bit=1

  // Per-locus part (only heterozygous loci — iterate over set bits in htz)
  for (size_t w = pos/BITS_PER_WORD; w <= (pos+L-1)/BITS_PER_WORD; ++w) {
      word = *_htz.getword_atIdx(w);  // only heterozygous bits
      while (word) {
          unsigned int bit = __builtin_ctzl(word);   // find lowest set bit
          unsigned int locus = w * BITS_PER_WORD + bit;
          double k = _myProto->get_dominance(locus, trait);
          genotype += k * het_val;       // add dominance deviation at that locus
          word &= word - 1;  // clear lowest set bit
      }
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// Both the additive and dominance effects are constant across loci
inline double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype_equal_effectsAndDom (const unsigned int trait) const
{
  size_t L   = _myProto->get_num_locus(trait);
  size_t pos = _myProto->get_locus_seq_pos(0, trait);

  _htz.copy(_sequence[0]);
  _htz ^= _sequence[1]; // XOR: heterozygous loci have bit=1

  unsigned int n_htz  = _htz.count(pos, pos + L);

  _hmz.copy(_sequence[0]);
  _hmz &= _sequence[1];             // AND: homozygous derived loci have bit=1

  unsigned int n_hmz1 = _hmz.count(pos, pos + L);
  unsigned int n_hmz0 = L - n_htz - n_hmz1;  // remainder are homozygous ancestral

  double val_0 = _myProto->get_equal_val_0();
  double val_1 = _myProto->get_equal_val_1();
  double k     = _myProto->get_dominance(0, trait);  // uniform k

  return n_hmz0 * 2.0 * val_0
      + n_htz  * (val_0 + val_1 + k * fabs(val_1 - val_0))
      + n_hmz1 * 2.0 * val_1;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_no_pleio::copy_sequence_block (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus > from_locus);

  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  _sequence[SEX].copy(orig, from_locus, to_locus);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_no_pleio::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  _sequence[SEX][at] = orig[at];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_no_pleio::init_sequence ()
{
  //options:
  //0: no variation, all alleles set to 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.

  // initialize with 0 bit
  _sequence[0].reset();
  _sequence[1].reset();

  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else if (_myProto->get_doInitMutation() == 2) {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) { // process trait-wise
      // no need to set alleles to 0 since it was initialized that way

      if(i%2) { // odd locus
        _sequence[1][ i ].flip(); //set with the alternate/negative allele value
        _sequence[0][ i ].flip();
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring_no_pleio::show_up  ()
{
  message("\
          Trait's type: QUANTI (diallelic, no pleiotropy)\n\
          traits: %i\n\
          loci: %i\n\
          seq length: %i\n",_myProto->get_num_traits(),_myProto->get_num_locus()
          ,_myProto->get_seq_length());

  for(unsigned int i = 0; i < _myProto->get_num_traits(); i++)
    message("phenotype %i: %f\n",i+1,_phenotypes[i]);

  message("genotype:");

  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {

    message("\ntrait %i (%i loci):\nloci: ",i+1, _myProto->get_num_locus(i));

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
          message("%i, ", _myProto->get_locus_ID(j, i));
    }

    message("\n[0]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_bitstring_full_pleio

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_full_pleio::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus();          //number of loci
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map

  for(unsigned int j = 0; j < L; ++j) {
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
    pos += _myProto->get_num_traits(); // stride size on the genome (all loci affect each trait)
  }

  return genotype;
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_full_pleio::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus();                //number of loci
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position,


  for(unsigned int j = 0; j < L; ++j) {
    genotype += _myProto->get_genotype_with_dominance(
        _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ),
        _myProto->get_seq_diallele_value( pos, _sequence[1][pos] ),
        j,
        trait);
    pos += _myProto->get_num_traits(); // stride size on the genome (all loci affect each trait)
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_full_pleio::copy_sequence_block (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus > from_locus);

  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  size_t block_size = (to_locus - from_locus)*_myProto->get_num_traits();

  size_t start_pos = _myProto->get_locus_start_pos(from_locus);

  _sequence[SEX].copy(orig, start_pos, start_pos + block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_full_pleio::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  size_t pos = _myProto->get_locus_start_pos(at);

  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {
    _sequence[SEX][pos] = orig[pos];
    pos++;
  }

//  _sequence[SEX].copy(orig, start_pos, start_pos + _myProto->get_num_traits());
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_full_pleio::init_sequence ()
{
  //options:
  //0: no variation, all alleles set to 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  // initialize with 0 bit
  _sequence[0].reset();
  _sequence[1].reset();

  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else if (_myProto->get_doInitMutation() == 2) {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int t = 0; t < _myProto->get_num_traits(); ++t) {
      for(unsigned int i = 0; i < _myProto->get_num_locus(t); i++) { // process trait-wise
        // no need to set to 0 since it was initialized that way
        if(i%2) { // odd locus
          _sequence[1][ _myProto->get_locus_seq_pos(i, t) ].flip(); // = _myProto->get_allele_value(i, 1); //set with the alternate/negative allele value
          _sequence[0][ _myProto->get_locus_seq_pos(i, t) ].flip(); // = _myProto->get_allele_value(i, 1);
        }
      }

    }
  }
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring_full_pleio::show_up  ()
{
  message("\
          Trait's type: QUANTI (diallelic, full pleiotropy)\n\
          traits: %i\n\
          loci: %i\n\
          seq length: %i\n",_myProto->get_num_traits(),_myProto->get_num_locus()
          ,_myProto->get_seq_length());

  for(unsigned int i = 0; i < _myProto->get_num_traits(); i++)
    message("phenotype %i: %f\n",i+1,_phenotypes[i]);

  message("_sequence:");

  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {

    message("\nt%i (%i loci):\n[0]: ",i+1, _myProto->get_num_locus(i));

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}

// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_bitstring_var_pleio

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_var_pleio::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos;

  for(unsigned int j = 0; j < L; ++j) {
    pos = _myProto->get_locus_seq_pos(j, trait);
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
  }

  return genotype;
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_var_pleio::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos, locID;

  for(unsigned int j = 0; j < L; ++j) {
    pos = _myProto->get_locus_seq_pos(0, trait);
    locID = _myProto->get_locus_ID(j, trait);
    genotype += _myProto->get_genotype_with_dominance(
        _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ) ,
        _myProto->get_seq_diallele_value( pos, _sequence[1][pos] ),
        locID,
        trait);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// get_sequence_block_size
// ----------------------------------------------------------------------------------------
inline unsigned int TTQuanti_diallelic_bitstring_var_pleio::get_sequence_block_size (unsigned int from, unsigned int to)
{
  unsigned int size = 0;
  assert(to > from);

  for (unsigned int i = from; i < to; ++i) {

    size += _myProto->get_locus_PD(i);

  }
  return size; //number of values to read in the sequence, each one is a bit
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_var_pleio::copy_sequence_block (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus > from_locus);

  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  size_t block_size = get_sequence_block_size(from_locus, to_locus);

  size_t start_pos = _myProto->get_locus_start_pos(from_locus);

  _sequence[SEX].copy(orig, start_pos, start_pos + block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_var_pleio::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const bitstring& orig = dynamic_cast<const TTQuanti_diallelic_bitstring*>(parent)->get_bit_sequence((bool)chromosome);

  size_t pos = _myProto->get_locus_start_pos(at);

  for(unsigned int i = 0; i < _myProto->get_locus_PD(at); ++i) {
    _sequence[SEX][pos] = orig[pos];
    pos++;
  }

}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_var_pleio::init_sequence ()
{
  //options:
  //0: no variation, all alleles set to 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.

  // initialize with 0 bit
  _sequence[0].reset();
  _sequence[1].reset();

  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else if (_myProto->get_doInitMutation() == 2) {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int t = 0; t < _myProto->get_num_traits(); ++t) {
      for(unsigned int i = 0; i < _myProto->get_num_locus(t); i++) { // process trait-wise
        // no need to set to 0 since it was initialized that way

        if(i%2) { // odd locus
          _sequence[1][ _myProto->get_locus_seq_pos(i, t) ].flip(); // = _myProto->get_allele_value(i, 1); //set with the alternate/negative allele value
          _sequence[0][ _myProto->get_locus_seq_pos(i, t) ].flip(); // = _myProto->get_allele_value(i, 1);
        }
      }
    }
  }
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_bitstring_var_pleio::show_up  ()
{
  message("\
          Trait's type: QUANTI (diallelic, variable pleiotropy)\n\
          traits: %i\n\
          loci: %i\n\
          seq length: %i\n",_myProto->get_num_traits(),_myProto->get_num_locus()
          ,_myProto->get_seq_length());

  for(unsigned int i = 0; i < _myProto->get_num_traits(); i++)
    message("phenotype %i: %f\n",i+1,_phenotypes[i]);

  message("genotype:");

  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {

    message("\ntrait %i (%i loci):\nloci: ",i+1, _myProto->get_num_locus(i));

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
          message("%i, ", _myProto->get_locus_ID(j, i));
    }

    message("\n[0]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,", (double)_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}



