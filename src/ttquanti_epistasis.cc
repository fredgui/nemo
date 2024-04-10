/**
 *
 *  @file ttquanti_epistasis.cc
 *  Nemo2
 *
 *   Copyright (C) 2023 Champak Beherovalu, Frederic Guillaume
 *   guillaume.fred@gmail.com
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

#include <vector>
#include "ttquanti.h"
#include "ttquanti_epistasis.h"
#include "Uniform.h"
#include "utils.h"

// ------------------------------------------------------------------------------

//                             TProtoQuanti

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoQuantiEpistasis::TProtoQuantiEpistasis() : TProtoQuanti(),
        _epistasis(false),
        _epistatic_mean(0),
        _epistatic_variance(0),
        _epistatic_prop_large(0),
        _epistatic_large_mean(0),
        _epistatic_large_variance(0),
        _num_epi_coefs(0)
{
  // epistasis parameters
  add_parameter("quanti_epistatic_mean",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_variance",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_prop_large",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_large_mean",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_large_variance",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_coefs", MAT, false, false, 0, 0, 0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoQuantiEpistasis::TProtoQuantiEpistasis(const TProtoQuantiEpistasis& T) : TProtoQuanti(T),
        _epistasis(T._epistasis),
        _epistatic_mean(T._epistatic_mean),
        _epistatic_variance(T._epistatic_variance),
        _epistatic_prop_large(T._epistatic_prop_large),
        _epistatic_large_mean(T._epistatic_large_mean),
        _epistatic_large_variance(T._epistatic_large_variance),
        _num_epi_coefs(T._num_epi_coefs)
{
  _epistatic_coefs_indices.copy(T._epistatic_coefs_indices);
  _epistatic_coefs_matrix.assign(T._epistatic_coefs_matrix.begin(), T._epistatic_coefs_matrix.end());
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuantiEpistasis::setParameters()
{
#ifdef _DEBUG_
  message("Trait quant_epistasis::setting parameters\n");
#endif

  if( !TProtoQuanti::setParameters() ) return false;

  //---------------------------------------------------------------------------------------
  // EPISTASIS
  if( !setEpistasisParameters() ) return false;

  return true;
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTQuanti* TProtoQuantiEpistasis::hatch()
{
  TTQuanti* kid;

  if(_pleio_type == 0) { //non-pleiotropic cases

    if(_allele_model <= 2)
      if(_diallele_datatype == "byte")
        kid = new TTQuanti_diallelic_no_pleio();
      else
        kid = new TTQuanti_diallelic_bitstring_no_pleio();
    else
      kid = new TTQuanti_continuous_no_pleio();

  } else if (_pleio_type == 1) { //full-pleiotropic cases

    if(_allele_model <= 2)
      if(_diallele_datatype == "byte")
        kid = new TTQuanti_diallelic_full_pleio();
      else
        kid = new TTQuanti_diallelic_bitstring_full_pleio();
    else
      kid = new TTQuanti_continuous_full_pleio();

  } else {  // variable pleiotropy cases

    if(_allele_model <= 2)
      if(_diallele_datatype == "byte")
        kid = new TTQuanti_diallelic_var_pleio();
      else
        kid = new TTQuanti_diallelic_bitstring_var_pleio();
    else
      kid = new TTQuanti_continuous_var_pleio();
  }

  kid->set_proto(this);

  return kid;
}
// ----------------------------------------------------------------------------------------
// TProtoQuanti::setEpistasisParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuantiEpistasis::setEpistasisParameters()
{

  _epistasis = false;

  if(get_parameter("quanti_epistatic_mean")->isSet()) {
    _epistatic_mean = get_parameter_value("quanti_epistatic_mean");
    _epistasis = true;
  }
  else
    _epistatic_mean = 0;

  if(get_parameter("quanti_epistatic_variance")->isSet()) {
    _epistatic_variance = sqrt(get_parameter_value("quanti_epistatic_variance"));
    _epistasis = true;
  }
  else
    _epistatic_variance = 0;

  if(get_parameter("quanti_epistatic_prop_large")->isSet())
    _epistatic_prop_large = get_parameter_value("quanti_epistatic_prop_large");
  else
    _epistatic_prop_large = 0;

  if(get_parameter("quanti_epistatic_large_mean")->isSet())
    _epistatic_large_mean = get_parameter_value("quanti_epistatic_large_mean");
  else
    _epistatic_large_mean = 0;

  if(get_parameter("quanti_epistatic_large_variance")->isSet())
    _epistatic_large_variance = sqrt(get_parameter_value("quanti_epistatic_large_variance"));
  else
    _epistatic_large_variance = 0;

  if(get_parameter("quanti_epistatic_coefs")->isSet())
    _epistasis = true;

  if (!_epistasis)  return true; // exit normally, there is no epistasis to deal with

  // set epistatic coefficients:
  if(get_parameter("quanti_epistatic_coefs")->isSet()) {

    TMatrix readEpiCoefs;
    get_parameter("quanti_epistatic_coefs")->getMatrix(&readEpiCoefs);

    if(readEpiCoefs.nrows() > 1)
      return error("\"quanti_epistatic_coefs\" must be an array, i.e., have one row only\n");

    unsigned int num_interact = _numLoci*(_numLoci-1)/2.0; //num of pairwise interactions

    if(readEpiCoefs.ncols() != num_interact){

      return error("The number of epistatic coefficients provided with \"quanti_epistatic_coefs\" "
          "must equal the total number of pairwise locus interactions (%i for %i loci).\n", num_interact, _numLoci);

    } else {

      for (unsigned int i = 0; i < readEpiCoefs.ncols(); i++)
        _epistatic_coefs_matrix[i] = readEpiCoefs.get(0,i);

      _num_epi_coefs = _epistatic_coefs_matrix.size();
    }


  }
  else {

    _num_epi_coefs = nChooseK(_num_locus, 2);
    _epistatic_coefs_matrix = vector<double>(_num_epi_coefs, 0.0);

    for (unsigned int i = 0; i < _num_epi_coefs; i++)
      _epistatic_coefs_matrix[i] = _epistatic_mean + RAND::Gaussian(_epistatic_variance);
  }

  if (_epistatic_large_mean || _epistatic_large_variance) {
    unsigned int quantiLargeNum = (unsigned int) floor(_epistatic_prop_large * _num_epi_coefs);
    for (unsigned int i = 0; i < quantiLargeNum; i++) {
      unsigned int randLoc = RAND::Uniform(_num_epi_coefs);
      _epistatic_coefs_matrix[randLoc] = _epistatic_large_mean + RAND::Gaussian(_epistatic_large_variance);
    }
  }

  //  Here _epistatic_coefs_indices covers only pairwise epistatic interactions
  //  and has dimensions nbCoefs x 2
  _epistatic_coefs_indices = nChooseKVec(_num_locus, 2);

  if(!get_parameter("quanti_epistatic_coefs")->isSet()) {
    //  Record the epistatic coefficients
    ostringstream coefs;
    coefs << "{{";

    for (unsigned int i = 0; i < _num_epi_coefs-1; i++)
      coefs << _epistatic_coefs_matrix[i] << ", ";
    coefs << _epistatic_coefs_matrix[_num_epi_coefs-1];

    coefs << "}}";

    Param* coefsParam = get_parameter("quanti_epistatic_coefs");
    coefsParam->setArg(coefs.str());
    coefsParam->setIsSet(true);
  }

  return true;
}

// ----------------------------------------------------------------------------------------

//                              TTQuanti_continuous_full_pleio_epistasis

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio_epistasis::get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_full_pleio_epistasis::get_additive_genotype (const unsigned int trait) const
{
  unsigned int loc = trait;  // initial position in the sequence, in the first locus
  unsigned int L = _myProto->get_num_locus(); // same for all traits
  vector<double> genotypes(L,0);
  double genotype = 0;


  for(unsigned int j = 0; j < L; ++j) {
    // alleles are ordered locus-trait: seq[0]:l0t0,l0t1,l0t2, ..., l1t0,l1t1,l1t2, ...
    genotypes[j] =  _sequence[0][loc] + _sequence[1][loc];
    loc += _myProto->get_num_traits(); // stride size on the genome, between loci
    genotype += genotypes[j];
  }

  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_continuous_full_pleio_epistasis::get_dominant_genotype (const unsigned int trait) const
{
  unsigned int loc = trait; // position of first allele in the sequence at first locus
  unsigned int L = _myProto->get_num_locus(); // same for all traits
  vector<double> genotypes(L,0);
  double genotype = 0;

  for(unsigned int j = 0; j < L; ++j) {
    genotypes[j] = _myProto->get_genotype_with_dominance( _sequence[0][loc] , _sequence[1][loc], j, trait);
    loc += _myProto->get_num_traits(); // stride size on the genome, between loci
    genotype += genotypes[j];
  }

  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_epistatic_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_full_pleio_epistasis::get_epistatic_genotype (const vector<double>& genotypes) const
{
  double genotype = 0;

  const TMatrix&         epi_loc_idx = _myEpistProto->get_epi_coef_index();
  const vector<double>&  epi_coef    = _myEpistProto->get_epi_coefs();
  unsigned int pos0, pos1;

  // now add the epistatic effects
  for(unsigned int i = 0; i < epi_coef.size(); ++i) {

    //  Note _epistatic_coefs_indices has dimensions [_nb_epi_coefs; 2]
    pos0 = epi_loc_idx.get(i,0);
    pos1 = epi_loc_idx.get(i,1);

//    genotype += epi_coef[i]
//                   * (_sequence[0][pos0] + _sequence[1][pos0])
//                   * (_sequence[0][pos1] + _sequence[1][pos1]);

    genotype += epi_coef[i] * genotypes[pos0] * genotypes[pos1];

  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio_epistasis::copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio_epistasis::copy_sequence_block   (sex_t SEX, unsigned int chromosome,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[chromosome];
  double *seq = _sequence[SEX];
  unsigned int from_pos = from_locus * _myProto->get_num_traits();

  assert(to_locus >= from_locus);

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_pos], &orig[from_pos], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio_epistasis::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[chromosome];
  double *seq = _sequence[SEX];
  unsigned int from_pos = at * _myProto->get_num_traits();

  memcpy(&seq[from_pos], &orig[from_pos], _myProto->get_locus_byte_size());
}
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio_epistasis::init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio_epistasis::init_sequence ()
{
//  cout<<" TTQuanti_continuous_full_pleio_epistasis::init_sequence\n";

  //options:
  //0: no variation, init value = (trait value)/(2*_num_locus)
  //1: init value = (trait value)/(2*_num_locus) + 1 mutation/locus
  //2: only di-allelic

  //Note: the initial values may have been set individually by LCE_quanti
  //      it wouldn't make sense then to store the init values in the prototype
  //      because init values are set patch-specific by LCE_quanti
  //      Problem: without LCE_quanti, the original init values must not change from one replicate
  //      to the other, so we use a local variable

  double my_init[_myProto->get_num_traits()];

  for(unsigned int j = 0; j < _myProto->get_num_traits(); j++)
    my_init[j] = _myProto->get_init_value(j) / (2*_myProto->get_num_locus());

  unsigned int pos = 0;

  for(unsigned int j = 0; j < _myProto->get_num_traits(); ++j) {
    pos = j;
    //set the allele values from the init value, mutations may be added later
    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {
      _sequence[0][pos] = my_init[j];
      _sequence[1][pos] = my_init[j];
      pos += _myProto->get_num_traits();
    }
  }

  //add random effects to allele values if needed
  if(_myProto->get_doInitMutation() == 1) {

    double *mut;

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) {

      pos = i * _myProto->get_num_traits();

      // change only one of the two allele at the locus, randomly
      mut = _myProto->getMutationEffects(i);

      for(unsigned int j = 0; j < _myProto->get_num_traits(); j++) {
        _sequence[RAND::RandBool()][pos] += mut[j];
        pos++;
      }
    } // end for_num_locus
  } // end if_doInit == 1

//  cout<<" TTQuanti_continuous_full_pleio_epistasis::init_sequence::end\n";
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_continuous_full_pleio_epistasis::show_up  ()
{
  message("\
          Trait's type: QUANTI (continuous, full pleiotropy)\n\
          traits: %i\n\
          loci: %i\n\
          seq length: %i\n",_myProto->get_num_traits(),_myProto->get_num_locus()
          ,_myProto->get_seq_length());

  for(unsigned int i = 0; i < _myProto->get_num_traits(); i++)
    message("phenotype %i: %f\n",i+1,_phenotypes[i]);

  message("_sequence: \n0:");
  unsigned int loc;
  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {
    message("\nt%i:",i+1);
    for(unsigned int j = 0; (j < _myProto->get_num_locus()); ++j) {
      loc = j * _myProto->get_num_traits() + i;
      message("%.3f,",_sequence[0][loc]);
    }
  }
  message("\n1:");
  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {
    message("\nt%i:",i+1);
    for(unsigned int j = 0; (j < _myProto->get_num_locus()); ++j) {
      loc = j * _myProto->get_num_traits() + i;
      message("%.3f,",_sequence[1][loc]);
    }
  }
  message("\n");

}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_full_pleio_epistasis

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_full_pleio_epistasis::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus();          //number of loci
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  vector<double> genotypes(L,0);

  for(unsigned int j = 0; j < L; ++j) {
    genotypes[j] = _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ) + _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
    pos += _myProto->get_num_traits(); // stride size on the genome (all loci affect each trait)
    genotype += genotypes[j];
  }

  return genotype  + get_epistatic_genotype(genotypes);
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_full_pleio_epistasis::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus();                //number of loci
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position
  vector<double> genotypes(L,0);


  for(unsigned int j = 0; j < L; ++j) {
    genotypes[j] = _myProto->get_genotype_with_dominance(
        _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ),
        _myProto->get_seq_diallele_value( pos, _sequence[1][pos] ),
        j,
        trait);
    pos += _myProto->get_num_traits(); // stride size on the genome (all loci affect each trait)
    genotype += genotypes[j];
  }

  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_epistatic_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_full_pleio_epistasis::get_epistatic_genotype (const vector<double>& genotypes) const
{
  double genotype = 0;

  const TMatrix&         epi_loc_idx = _myEpistProto->get_epi_coef_index();
  const vector<double>&  epi_coef    = _myEpistProto->get_epi_coefs();
  unsigned int pos0, pos1;

  // now add the epistatic effects
  for(unsigned int i = 0; i < epi_coef.size(); ++i) {

    //  Note _epistatic_coefs_indices has dimensions [_nb_epi_coefs; 2]
    pos0 = epi_loc_idx.get(i,0);
    pos1 = epi_loc_idx.get(i,1);

//    genotype += epi_coef[i]
//                   * (_sequence[0][pos0] + _sequence[1][pos0])
//                   * (_sequence[0][pos1] + _sequence[1][pos1]);

    genotype += epi_coef[i] * double(genotypes[pos0]) * double(genotypes[pos1]);

  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_full_pleio_epistasis::copy_sequence_block (sex_t SEX, unsigned int chromosome,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus >= from_locus);

  const unsigned char* orig = (const unsigned char*)parent->get_sequence()[chromosome];
  unsigned char* seq = _sequence[SEX];
  unsigned int from_pos = from_locus * _myProto->get_num_traits();

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_pos], &orig[from_pos], block_size);
}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_full_pleio_epistasis::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[chromosome];
  unsigned char *seq = _sequence[SEX];
  unsigned int from_pos = at * _myProto->get_num_traits();

  memcpy(&seq[from_pos], &orig[from_pos], _myProto->get_locus_byte_size());
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_full_pleio_epistasis::init_sequence ()
{
  //options:
  //0: no variation, init value = one of each allele, mean value is average genotype
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){

    for(unsigned int i = 0, chrm = 0; i < _myProto->get_seq_length(); ++i) {

      chrm = RAND::RandBool();

      _sequence[ chrm ][ i ]  = 1; // vary the position of + and - alleles among loci
      _sequence[ !chrm ][ i ] = 0;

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
        // even locus
        if (i % 2 == 0){
          _sequence[0][ _myProto->get_locus_seq_pos(i, t) ] = 0; //_myProto->get_allele_value(i, 0); //set with the positive allele value
          _sequence[1][ _myProto->get_locus_seq_pos(i, t) ] = 0; //_myProto->get_allele_value(i, 0);
        }
        else { // odd locus
          _sequence[1][ _myProto->get_locus_seq_pos(i, t) ] = 1; // = _myProto->get_allele_value(i, 1); //set with the alternate/negative allele value
          _sequence[0][ _myProto->get_locus_seq_pos(i, t) ] = 1; // = _myProto->get_allele_value(i, 1);
        }
      }

    }
  }
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_full_pleio_epistasis::show_up  ()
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
      message("%.3f,",(double)_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,",(double)_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}
// ----------------------------------------------------------------------------------------

//                              TTQuanti_continuous_no_pleio_epistasis

// ----------------------------------------------------------------------------------------
// get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_no_pleio_epistasis::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  vector<double> genotypes(L,0);

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotypes[j] = _sequence[0][pos] + _sequence[1][pos];
    genotype += genotypes[j];
  }

  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_no_pleio_epistasis::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  unsigned int locID;
  vector<double> genotypes(L,0);

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    locID = _myProto->get_locus_ID(j, trait);
    genotypes[j] = _myProto->get_genotype_with_dominance(_sequence[0][pos] , _sequence[1][pos],
        locID, trait);
    genotype += genotypes[j];
  }

  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_epistatic_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_no_pleio_epistasis::get_epistatic_genotype (const vector<double>& genotypes) const
{
  double genotype = 0;

  const TMatrix&         epi_loc_idx = _myEpistProto->get_epi_coef_index();
  const vector<double>&  epi_coef    = _myEpistProto->get_epi_coefs();
  unsigned int pos0, pos1;

  // now add the epistatic effects
  for(unsigned int i = 0; i < epi_coef.size(); ++i) {

    //  Note _epistatic_coefs_indices has dimensions [_nb_epi_coefs; 2]
    pos0 = epi_loc_idx.get(i,0);
    pos1 = epi_loc_idx.get(i,1);

//    genotype += epi_coef[i]
//                   * (_sequence[0][pos0] + _sequence[1][pos0])
//                   * (_sequence[0][pos1] + _sequence[1][pos1]);

    genotype += epi_coef[i] * double(genotypes[pos0]) * double(genotypes[pos1]);

  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio_epistasis::copy_sequence_block (sex_t SEX, unsigned int chromosome,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus >= from_locus);

  const double *orig = (const double*)parent->get_sequence()[chromosome];
  double *seq = _sequence[SEX];

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_locus], &orig[from_locus], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio_epistasis::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[chromosome];

  _sequence[SEX][at] = orig[at];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio_epistasis::init_sequence ()
{
  //  cout << "\nStart of TTQuanti_var_pleio::init_sequence!\t\n";

  //options:
  //0: no variation, init value = (trait value)/(2*_num_locus)
  //1: init value = (trait value)/(2*_num_locus) + 1 mutation/locus
  //2: only di-allelic

  //Note: the initial values may have been set individually by LCE_quanti
  //      it wouldn't make sense then to store the init values in the prototype
  //      because init values are set patch-specific by LCE_quanti
  //      Problem: without LCE_quanti, the original init values must not change from one replicate
  //      to the other, so we use a local variable


  //set the allele values from the trait values
  double myinit;
  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i){ // process trait-wise

    myinit = _myProto->get_init_value(i) / (2 * _myProto->get_num_locus(i)); //divide by num loci affecting that trait

    for(unsigned int j = 0, pos = _myProto->get_locus_seq_pos(0, i); j < _myProto->get_num_locus(i); ++j, ++pos){
      //cout << "\t_init_value after after: " << myinit << endl;
      _sequence[0][ pos ] = myinit;
      _sequence[1][ pos ] = myinit;
    }
  }

  //add random mutations to allele values
  if(_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) {

      _sequence[RAND::RandBool()][i] += _myProto->getMutationEffects(i)[0];

    }
  }

}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_continuous_no_pleio_epistasis::show_up  ()
{
  message("\
          Trait's type: QUANTI (continuous, no pleiotropy with epistasis)\n\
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

//                             TTQuanti_diallelic_no_pleio_epistasis

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_no_pleio_epistasis::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  vector<double> genotypes(L,0);

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotypes[j] = _myProto->get_seq_diallele_value( pos, _sequence[0][pos] )
        + _myProto->get_seq_diallele_value( pos, _sequence[1][pos] );
    genotype += genotypes[j];
  }

  return genotype  + get_epistatic_genotype(genotypes);
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_no_pleio_epistasis::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  unsigned int locID;
  vector<double> genotypes(L,0);

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    locID = _myProto->get_locus_ID(j, trait);
    genotypes[j] = _myProto->get_genotype_with_dominance(
        _myProto->get_seq_diallele_value( pos, _sequence[0][pos] ) ,
        _myProto->get_seq_diallele_value( pos, _sequence[1][pos] ),
        locID,
        trait);
    genotype += genotypes[j];
  }


  return genotype + get_epistatic_genotype(genotypes);
}
// ----------------------------------------------------------------------------------------
// get_epistatic_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_no_pleio_epistasis::get_epistatic_genotype (const vector<double>& genotypes) const
{
  double genotype = 0;

  const TMatrix&         epi_loc_idx = _myEpistProto->get_epi_coef_index();
  const vector<double>&  epi_coef    = _myEpistProto->get_epi_coefs();
  unsigned int pos0, pos1;

  // now add the epistatic effects
  for(unsigned int i = 0; i < epi_coef.size(); ++i) {

    //  Note _epistatic_coefs_indices has dimensions [_nb_epi_coefs; 2]
    pos0 = epi_loc_idx.get(i,0);
    pos1 = epi_loc_idx.get(i,1);

    genotype += epi_coef[i] * double(genotypes[pos0]) * double(genotypes[pos1]);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_no_pleio_epistasis::copy_sequence_block (sex_t SEX, unsigned int chromosome, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)(parent->get_sequence()[chromosome]);
  unsigned char *seq = _sequence[SEX];

  assert(to_locus >= from_locus);

  size_t block_size = (to_locus - from_locus)  * _myProto->get_locus_byte_size();

  memcpy(&seq[from_locus], &orig[from_locus], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_no_pleio_epistasis::copy_sequence_1locus (sex_t SEX, unsigned int chromosome,
    unsigned int at, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[chromosome];

  _sequence[SEX][at] = orig[at];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_no_pleio_epistasis::init_sequence ()
{
  //options:
  //0: no variation, init value = one of each allele, mean value is average genotype
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){

    bool chrm = false;

    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {

      chrm = RAND::RandBool(); //vary the position of + and - alleles among loci

      _sequence[ chrm  ][ i ] = 1;
      _sequence[ !chrm ][ i ] = 0;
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
      if (i % 2 == 0){
        _sequence[0][ i ] = 0; //_myProto->get_allele_value(i, 0); //set with the positive allele value
        _sequence[1][ i ] = 0; //_myProto->get_allele_value(i, 0);
      }
      else { // odd locus
        _sequence[1][ i ] = 1; // = _myProto->get_allele_value(i, 1); //set with the alternate/negative allele value
        _sequence[0][ i ] = 1; // = _myProto->get_allele_value(i, 1);
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic_no_pleio_epistasis::show_up  ()
{
  message("\
          Trait's type: QUANTI (diallelic, no pleiotropy with epistasis)\n\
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
      message("%.3f,",(double)_sequence[0][ _myProto->get_locus_seq_pos(j, i) ]);
    }

    message("\n[1]: ");

    for(unsigned int j = 0; j < _myProto->get_num_locus(i); ++j) {
      message("%.3f,",(double)_sequence[1][ _myProto->get_locus_seq_pos(j, i) ]);
    }
  }

  message("\n");

}

