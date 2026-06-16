/*
 *  @file ttneutralgenes_bitstring.cc
 *  Nemo2
 *
 *   Copyright (C) 2026 The Authors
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
 *  created on @date 03.03.2026
 *
 *  @author fred
 */

#include <iostream>
#include "ttneutralgenes_bitstring.h"
#include "Uniform.h"
#include "output.h"

using namespace std;

// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::init ()
{
  if(_sequence != NULL)
    fatal("TTNeutralGenes_bitstring::init::_sequence is not NULL !\n");

  _sequence = new bitstring[2];
  _sequence[0].reset(_myProto->get_locus_num());
  _sequence[1].reset(_myProto->get_locus_num());

  _free_recombination = (_myProto->getRecombRate() == 0.5);
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::init_sequence ()
{
  if(_sequence == NULL) {
    _sequence = new bitstring[2];
    _sequence[0].reset(_myProto->get_locus_num());
    _sequence[1].reset(_myProto->get_locus_num());
  }

  unsigned int nloc = _myProto->get_locus_num();

  if(_myProto->get_init_model() == 1) {

    for(unsigned int i = 0; i < nloc; ++i) {
      _sequence[0][i] = RAND::RandBool();
      _sequence[1][i] = RAND::RandBool();
    }

  } else if (_myProto->get_init_model() == 2) {

    _sequence[0].reset();
    _sequence[1].reset();
    mutate();

  } else { // model 0: all monomorphic

    _sequence[0].reset();
    _sequence[1].reset();

  }
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::reset ()
{
  if(_sequence != NULL) {
    delete [] _sequence;
    _sequence = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTNeutralGenes& TTNeutralGenes_bitstring::operator= (const TTrait& T)
{
  const TTNeutralGenes_bitstring& TN = dynamic_cast<const TTNeutralGenes_bitstring&>(T);

  if(this != &TN) {
    _myProto = TN._myProto;
    _free_recombination = TN._free_recombination;

    if(_sequence == NULL) init();

    _sequence[0].copy(TN._sequence[0]);
    _sequence[1].copy(TN._sequence[1]);
  }

  return *this;
}
// ----------------------------------------------------------------------------------------
// get_allele
// ----------------------------------------------------------------------------------------
unsigned int TTNeutralGenes_bitstring::get_allele (int loc, int all) const
{
  return (unsigned int)_sequence[all][loc];
}
// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
double TTNeutralGenes_bitstring::get_allele_value (int loc, int all) const
{
  return (double)_sequence[all][loc];
}
// ----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::set_allele_value (unsigned int locus, unsigned int allele, double value)
{
  _sequence[allele].set(locus, (bool)value);
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::set_sequence (void** seq)
{
  error("calling TTNeutralGenes_bitstring::set_sequence(void**), use set_allele_value() instead\n");
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::mutate ()
{
  unsigned int NbMut = _myProto->get_num_mutations();

  for( ; NbMut > 0; NbMut--) {
    _sequence[RAND::RandBool()].flip(RAND::Uniform(_myProto->get_locus_num()));
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::inherit (const TTrait* mother, const TTrait* father)
{
  const TTNeutralGenes_bitstring* mom = dynamic_cast<const TTNeutralGenes_bitstring*>(mother);
  const TTNeutralGenes_bitstring* dad = dynamic_cast<const TTNeutralGenes_bitstring*>(father);

  if (_free_recombination) {

    // Word-level random recombination: for each 64-bit word, generate a random mask
    // offspring = (parent_chrom_a & mask) | (parent_chrom_b & ~mask)
    size_t nwords = mom->_sequence[0].nb_words();

    // Mother -> offspring[FEM]
    unsigned int mom_first = RAND::RandBool();
    const bitstring& mom_seq0 = mom->get_bit_sequence(mom_first);
    const bitstring& mom_seq1 = mom->get_bit_sequence(!mom_first);

    for (size_t w = 0; w < nwords; w++) {
      bitstring::_ul mask = RAND::RandULong();
      bitstring::_ul result = (*mom_seq0.getword_atIdx(w) & mask) |
                              (*mom_seq1.getword_atIdx(w) & ~mask);
      *_sequence[FEM].getword_atIdx(w) = result;
    }

    // Father -> offspring[MAL]
    unsigned int dad_first = RAND::RandBool();
    const bitstring& dad_seq0 = dad->get_bit_sequence(dad_first);
    const bitstring& dad_seq1 = dad->get_bit_sequence(!dad_first);

    for (size_t w = 0; w < nwords; w++) {
      bitstring::_ul mask = RAND::RandULong();
      bitstring::_ul result = (*dad_seq0.getword_atIdx(w) & mask) |
                              (*dad_seq1.getword_atIdx(w) & ~mask);
      *_sequence[MAL].getword_atIdx(w) = result;
    }

  } else {

    // Low recombination: use crossover table from genetic map
    // Mother -> offspring[FEM]
    inherit_low(FEM, mom);
    // Father -> offspring[MAL]
    inherit_low(MAL, dad);

  }
}
// ----------------------------------------------------------------------------------------
// inherit_low
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::inherit_low (sex_t SEX, const TTNeutralGenes_bitstring* parent)
{
  vector< pair<unsigned int, unsigned int> > recTable =
      TProtoNeutralGenes::getGeneticMapRef().reduceJunctions(SEX, _myProto->getMapIndex());

  unsigned int prevLoc = 0;

#ifdef _REC_DEBUG_
  //number of x-overs
  unsigned int nbRec = recTable.size();
  cout << "TTNeutralGenes_bitstring::inherit_low; nb Rec = "<<nbRec - 1<<endl;
  cout << "   --sex = "<<SEX<<"\n";
#endif

  vector< pair<unsigned int, unsigned int> >::const_iterator xover = recTable.begin();

  while(xover != recTable.end()) {


    if(xover->first > prevLoc) {

#ifdef _REC_DEBUG_
      cout<< "   copy seq from "<<prevLoc<<" to "<<xover->first
          <<" ("<<(xover->first - prevLoc)<<" loc) on side "<<xover->second<<std::endl;
#endif

      const bitstring& orig = parent->get_bit_sequence((bool)xover->second);
      _sequence[SEX].copy(orig, prevLoc, xover->first);
    }

    prevLoc = xover->first;
    xover++;
  }
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::show_up ()
{
  unsigned int nloc = _myProto->get_locus_num();
  unsigned int show = (nloc > 10 ? 10 : nloc);

  message("\n  Trait's type: ntrl (bitstring)\n\
       locus: %i\n\
     alleles: 2\n\
    _sequence:", nloc);

  for(unsigned int i = 0; i < show; i++)
    message("\n              %i %i", (int)_sequence[0][i], (int)_sequence[1][i]);
  if(nloc > 10) message("\n              ...");
  message("\n");
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TTNeutralGenes_bitstring::store_data (BinaryStorageBuffer* saver)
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
bool TTNeutralGenes_bitstring::retrieve_data (BinaryStorageBuffer* reader)
{
  size_t wnb = _sequence[0].nb_words();
  size_t bytes = wnb * sizeof(bitstring::_ul);
  bitstring::_ul *srce = new bitstring::_ul[wnb];

  reader->read(srce, bytes);
  _sequence[0].set_data(srce, wnb);

  reader->read(srce, bytes);
  _sequence[1].set_data(srce, wnb);

  delete [] srce;

  return true;
}
