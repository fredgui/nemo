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
  assert(position < (int)_myProto->get_seq_length() && allele < 2);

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
inline double TTQuanti_diallelic_bitstring_no_pleio::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[0][pos] );
    genotype += _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
  }

  return genotype;
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_bitstring_no_pleio::get_dominant_genotype (const unsigned int trait) const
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
  //0: no variation, init value = one of each allele, mean value is average genotype
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){

    //  the bitstrings are initialized with 0, we flip one of the bits, randomly
    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {

      _sequence[RAND::RandBool()][ i ].flip(); // vary the position of + and - alleles among loci

    }

  } else  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) { // process trait-wise
      // no need to set to 0 since it was initialized that way
//      if (i % 2 == 0){
//        _sequence[0][ i ] = _myProto->get_allele_value(i, 0); //set with the positive allele value
//        _sequence[1][ i ] = _myProto->get_allele_value(i, 0);
//      }
      if(i%2) { // odd locus
        _sequence[1][ i ].flip(); // = _myProto->get_allele_value(i, 1); //set with the alternate/negative allele value
        _sequence[0][ i ].flip(); // = _myProto->get_allele_value(i, 1);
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
      message("%.3f,",_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,",_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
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

  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i)
    _sequence[SEX][pos] = orig[pos++];

//  _sequence[SEX].copy(orig, start_pos, start_pos + _myProto->get_num_traits());
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_full_pleio::init_sequence ()
{
  //options:
  //0: no variation, init value = one of each allele, mean value is average genotype
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){

    //  the bitstrings are initialized with 0, we flip one of the bits, randomly
    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      _sequence[RAND::RandBool()][ i ].flip(); // vary the position of + and - alleles among loci

    }

  } else  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int t = 0; t < _myProto->get_num_traits(); ++t) {
      for(unsigned int i = 0; i < _myProto->get_num_locus(t); i++) { // process trait-wise
        // no need to set to 0 since it was initialized that way
        //      if (i % 2 == 0){
        //        _sequence[0][ i ] = _myProto->get_allele_value(i, 0); //set with the positive allele value
        //        _sequence[1][ i ] = _myProto->get_allele_value(i, 0);
        //      }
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
      message("%.3f,",_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,",_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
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

  for(unsigned int i = 0; i < _myProto->get_locus_PD(at); ++i)
    _sequence[SEX][pos] = orig[pos++];

}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_bitstring_var_pleio::init_sequence ()
{
  //options:
  //0: no variation, init value = one of each allele, mean value is average genotype
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){

    //  the bitstrings are initialized with 0, we flip one of the bits, randomly
    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      _sequence[RAND::RandBool()][ i ].flip(); // vary the position of + and - alleles among loci

    }

  } else  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_seq_length(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int t = 0; t < _myProto->get_num_traits(); ++t) {
      for(unsigned int i = 0; i < _myProto->get_num_locus(t); i++) { // process trait-wise
        // no need to set to 0 since it was initialized that way
        //      if (i % 2 == 0){
        //        _sequence[0][ i ] = _myProto->get_allele_value(i, 0); //set with the positive allele value
        //        _sequence[1][ i ] = _myProto->get_allele_value(i, 0);
        //      }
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
      message("%.3f,",_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,",_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}



