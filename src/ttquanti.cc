/** $Id: ttquanti.cc,v 1.38 2018/09/12 12:32:31 fred Exp $
 *
 *  @file ttquanti.cc
 *  Nemo2
 *
 *   Copyright (C) 2006-2023 Frederic Guillaume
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
 *  created on @date 14.11.2005
 *
 *  @author fred
 */

#include <sstream>
#include <fstream>
#include <string.h>
#include <cmath>
#include <algorithm>
#include <utility>
#include "simenv.h"
#include "ttquanti.h"
#include "ttquanti_bitstring.h"
#include "ttquanti_epistasis.h"
#include "filehandler.h"
#include "output.h"
#include "Uniform.h"
#include "tstring.h"
#include "utils.h"
#ifdef HAS_GSL
#include <gsl/gsl_statistics_double.h>
#include <gsl/gsl_vector.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_eigen.h>
#endif

void store_quanti_trait_values (Patch* patch, unsigned int patchID, unsigned int size, unsigned int *cntr,
    sex_t SEX, age_idx AGE, DataTable<double> *ptable, DataTable<double> *gtable,
    unsigned int nTrait, unsigned int TraitIndex);


// ------------------------------------------------------------------------------

//                             TProtoQuanti

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti() :
        _num_locus(0),
        _num_traits(0),
        _seq_length(0),
        _allele_model(0),
        _sequence_diallele_values(0),
        _gsl_mutation_matrix(0),
        _evect(0),
        _eval(0),
        _effects_multivar(0),
        _ws(0),
        _mutation_rate(0),
        _genomic_mutation_rate(0),
        _init_value(0),
        _phenotypes(0),
        _doInitMutation(0),
        _mutationVarianceIsLocusSpecific(0),
         _mutationEffectIsFixedDiAllele(0),
        _h2_setTime(0),
        _h2_isBroad(0),
        _pleio_type(0),
        _dominance_model(0),
        _dominance_sd(),
        _dominance_is_constant(0),
        _all_chooser(0),
        _locusByteSize(0),
        _sizeofLocusType(0),
        _eVariance(0),
        _epistasis(false),
        _epistatic_mean(0),
        _epistatic_variance(0),
        _epistatic_prop_large(0),
        _epistatic_large_mean(0),
        _epistatic_large_variance(0),
        _num_epi_coefs(0),
        _inherit_fun_ptr(0),
        _mutation_func_ptr(0),
        _getMutationValues(0),
        _getGenotypeWithDominance(0),
        _set_trait_value_func_ptr(0),
        _set_genotype_func_ptr(0),
        _stats(0),
        _writer(0),
        _reader(0),
        _freqExtractor(0),
        _ohtaStats(0)
{
  set_paramset("quantitative_trait", false, this);

  add_parameter("quanti_traits",INT,true,false,0,0);  // MANDATORY
  add_parameter("quanti_loci",INT,true,false,0,0);     // MANDATORY
  add_parameter("quanti_loci_per_trait", MAT, false, false,0,0);
  add_parameter("quanti_allele_model",STR,true,false,0,0); // MANDATORY
  add_parameter("quanti_allele_value",DBL,false,false,0,0);
  add_parameter("quanti_diallele_datatype", STR, false, false, 0, 0);
  add_parameter("quanti_init_value",MAT,false,false,0,0);
  add_parameter("quanti_init_variance",DBL,false,false,0,0,0);
  add_parameter("quanti_init_model",INT,false,true,0,3);

  // heritability
  add_parameter("quanti_environmental_variance",DBL,false,false,0,0);
  add_parameter("quanti_heritability", DBL, false, false, 0, 0);
  add_parameter("quanti_heritability_setTime",INT, false, false, 0,0);
  add_parameter("quanti_heritability_isBroad",BOOL, false, false, 0,0);

  // mutations
  add_parameter("quanti_mutation_rate",DBL,true,true,0,1, 0); // MANDATORY
  add_parameter("quanti_mutation_variance",DBL,false,false,0,0, 0); // accept locus-specific values

  // pleiotropy
  add_parameter("quanti_pleiotropy", STR, false, false, 0,0, 0); // MANDATORY
  add_parameter("quanti_mutation_correlation",DBL,false,false,0,0, 0);  // accept locus-specific values
  add_parameter("quanti_mutation_matrix",MAT,false,false,0,0, 0);
  add_parameter("quanti_pleio_matrix",INT,false,true,0,1); // allows user to set pleiotropic degree of loci

  //dominance
  add_parameter("quanti_dominance_model", INT, false, true, 0, 1, 0);
  add_parameter("quanti_dominance_mean", DBL, false, false, 0, 0, 0);
  add_parameter("quanti_dominance_sd", DBL, false, false, 0, 0, 0);
  add_parameter("quanti_dominance_effects", DBL, false, false, 0, 0, 0);

  //epsistasis
  add_parameter("quanti_epistatic_mean",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_variance",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_prop_large",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_large_mean",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_large_variance",DBL,false,false,0,0,0);
  add_parameter("quanti_epistatic_coefs", MAT, false, false, 0, 0, 0);

  //genetic map parameters:
  TTProtoWithMap::addGeneticMapParameters("quanti");

  // output
  add_parameter("quanti_output",STR,false,false,0,0);
  add_parameter("quanti_logtime",INT,false,false,0,0);
  add_parameter("quanti_dir",STR,false,false,0,0);

  add_parameter("quanti_freq_output",BOOL,false,false,0,0);
  add_parameter("quanti_freq_logtime",INT,false,false,0,0);

  add_parameter("quanti_ohta_output",BOOL,false,false,0,0);
  add_parameter("quanti_ohta_logtime",INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti(const TProtoQuanti& T) :
        _num_locus(T._num_locus),
        _num_traits(T._num_traits),
        _seq_length(T._seq_length),
        _allele_model(T._allele_model),
        _sequence_diallele_values(0),
        _gsl_mutation_matrix(0),
        _evect(0),
        _eval(0),
        _effects_multivar(0),
        _ws(0),
        _mutation_rate(T._mutation_rate),
        _genomic_mutation_rate(T._genomic_mutation_rate),
        _init_value(0),
        _phenotypes(0),
        _h2_setTime(0),
        _h2_isBroad(0),
        _pleio_type(0),
        _doInitMutation(0),
        _mutationVarianceIsLocusSpecific(0),
        _mutationEffectIsFixedDiAllele(0),
        _dominance_model(0),
        _dominance_sd(),
        _dominance_is_constant(0),
        _all_chooser(0),
        _locusByteSize(0),
        _sizeofLocusType(T._sizeofLocusType),
        _eVariance(0),
        _epistasis(T._epistasis),
        _epistatic_mean(T._epistatic_mean),
        _epistatic_variance(T._epistatic_variance),
        _epistatic_prop_large(T._epistatic_prop_large),
        _epistatic_large_mean(T._epistatic_large_mean),
        _epistatic_large_variance(T._epistatic_large_variance),
        _num_epi_coefs(T._num_epi_coefs),
        _inherit_fun_ptr(0),
        _mutation_func_ptr(0),
        _getMutationValues(0),
        _getGenotypeWithDominance(0),
        _set_trait_value_func_ptr(0),
        _set_genotype_func_ptr(0),
        _stats(0),
        _writer(0),
        _reader(0),
        _freqExtractor(0),
        _ohtaStats(0)
{
  _locusByteSize = T._num_traits * sizeof(double);
  _paramSet = new ParamSet( *(T._paramSet) ) ;

  _pleio_matx.copy(T._pleio_matx);

  _epistatic_coefs_indices.copy(T._epistatic_coefs_indices);
  _epistatic_coefs_matrix.assign(T._epistatic_coefs_matrix.begin(), T._epistatic_coefs_matrix.end());

}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::~TProtoQuanti ()
{
  deallocate_gsl_mutation_matrix_space();

  if(_stats != NULL){delete _stats; _stats = NULL;}
  if(_writer != NULL){delete _writer; _writer = NULL;}
  if(_reader) delete _reader;
  if(_freqExtractor != NULL){delete _freqExtractor; _freqExtractor = NULL;}
  if(_ohtaStats) {delete _ohtaStats; _ohtaStats = NULL;}
  if(_all_chooser) {delete [] _all_chooser; _all_chooser = NULL;}
  if(_init_value) {delete[] _init_value;_init_value = NULL;}
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setParameters()
{
#ifdef _DEBUG_
  message("Trait quant::setting parameters\n");
#endif

  // reset all pointers to GSL matrices and vectors etc.
  // do it here, before changing num trait and num loci for a new simulation
  deallocate_gsl_mutation_matrix_space();

  //---------------------------------------------------------------------------------------
  // Mandatory parameters:

  // number of quantitative traits
  _num_traits = (unsigned int)get_parameter_value("quanti_traits");

  // number of loci
  _num_locus = (unsigned int)get_parameter_value("quanti_loci");

  // set the genomic mutation rate
  _mutation_rate = get_parameter_value("quanti_mutation_rate");

  _genomic_mutation_rate =  _mutation_rate * 2 * _num_locus;

  // set the allelic model
  if( !(_allele_model = setAlleleModel()) ) return false;

  // check and set the datatype of the alleles, and size thereof
  if(get_parameter("quanti_diallele_datatype")->isSet()) {

    _diallele_datatype = get_parameter("quanti_diallele_datatype")->getArg();

    if(_diallele_datatype != "byte" && _diallele_datatype != "bitstring")
      return error("\"quanti_diallele_datatype\" has options \"byte\" or \"bitstring\"\n");
  }
  else
    _diallele_datatype = "byte";

  if(_allele_model <= 2)
    _sizeofLocusType = sizeof(unsigned char); // only used for "byte" datatype; i.e. di-allelic loci
  else
    _sizeofLocusType = sizeof(double);

  //---------------------------------------------------------------------------------------
  // type of pleiotropy and pleiotropy-dpdt parameters:

  string pleio = get_parameter("quanti_pleiotropy")->getArg();

  if(_num_traits == 1 || pleio == "no" || pleio == "n" || pleio == "") {

    _pleio_type = 0;

#ifdef _DEBUG_
  message("quant::%s pleiotropy, %i trait(s), %i loci\n",  "no", _num_traits, _num_locus);
#endif

    if(!setMutationModel_no_pleio()) return false;

  } else if (pleio == "full" || pleio == "f") {

    if(get_parameter("quanti_pleio_matrix")->isSet())
      warning("\"quanti_pleio_matrix\" is ignored when pleiotropy type is \"full\".\n");

    _pleio_type = 1;

#ifdef _DEBUG_
  message("quant::%s pleiotropy, %i trait(s), %i loci\n",  "full", _num_traits, _num_locus);
#endif

    if (!setMutationModel_full_pleio()) return false;

  } else if (pleio == "var" || pleio == "variable" || pleio == "v") {

    if(!get_parameter("quanti_pleio_matrix")->isSet())
      return error("\"quanti_pleio_matrix\" must be provided when pleiotropy type is \"variable\".\n");

    _pleio_type = 2;

#ifdef _DEBUG_
  message("quant::%s pleiotropy, %i trait(s), %i loci\n",  "variable", _num_traits, _num_locus);
#endif

    if(!setMutationModel_var_pleio()) return false;

  } else {
    return error("\"quanti_pleiotropy\" takes options: full (f), var(iable) (v), or no (n)\n");
  }

#ifdef _DEBUG_
  // print _trait_table (for debugging purposes only
  message("quant::pleiotropic locus sequence position per trait (_trait_table) (ID:pos of first 10 loci/trait): \n");
  for(unsigned int i=0; i<_trait_table.size(); ++i){
    message("trait %i:\n", i);
    for(unsigned int j=0; j <_trait_table[i].size() && j < 10; ++j){
      message("%i:%i | ", _trait_locus_table[i][j], _trait_table[i][j]);
    }
    message("\n");
  }
  message("\n_trait_size: %i\n", _trait_table.size());

  // print _locus_table (for debugging purposes only)
  message("quant::pleiotropic degree per locus (_locus_table): \n");
  for(unsigned int i = 0; i <_locus_table.size() && i < 25; ++i){
    message("  %i: %i \n", _locus_table[i][0], _locus_table[i][1]);
  }

  message("quant::total sequence length: %i\n", _seq_length);
#endif

  //---------------------------------------------------------------------------------------
  // ENVIRONMENTAL VARIANCE AND HERITABILITY

  // check and set environmental variance and heritability parameters:
  if( !setHeritabilityParams()) return false;

  // setting the pointer to the phenotype setter function
  // called in TProtoQuanti::get_phenotypic_value, itself called by TTQuanti::set_value()
  if(_eVariance.size() != 0 ) {

    _set_trait_value_func_ptr = &TProtoQuanti::set_trait_value_VE;

  } else { // no environmental effect

    _set_trait_value_func_ptr = &TProtoQuanti::set_trait_value_noVE;

  }

  //---------------------------------------------------------------------------------------
  // INITIAL TRAIT VALUES
  if( !setInitialValuesParams()) return false;

  //---------------------------------------------------------------------------------------
  // COMPUTING GENOTYPE VALUES: ADDITVITY and DOMINANCE

  if( !setDominanceParameters() ) return false;

  //---------------------------------------------------------------------------------------
  // set pointers to genotype value setter

  // set pointer to dominance case by default
  // will be reset to additive case if no dominance is selected (model 0)
  // epistasis is hidden in the additive and dominance value setter of the "epistatic" classes
  // epistasis is thus allowed on top of dominance

  _set_genotype_func_ptr = &TProtoQuanti::set_genotype_value_dominance;

  switch( _dominance_model) {

  case 0: // no dominance, reset pointers to additive case
    _set_genotype_func_ptr = &TProtoQuanti::set_genotype_value_additive;
    _getGenotypeWithDominance = 0;
    break;

  case 1:  // h dominance model
    _getGenotypeWithDominance = &TProtoQuanti::get_genotype_dominance_h;
    break;

  case 2: // k dominance model
    _getGenotypeWithDominance = &TProtoQuanti::get_genotype_dominance_k;

    break;
  }


  //---------------------------------------------------------------------------------------
  // EPISTASIS
  if( !setEpistasisParameters() ) return false;


  //---------------------------------------------------------------------------------------
  // GENETIC MAP AND INHERIT FUNCTION POINTER

  if( !setGeneticMapParams()) return false;

#ifdef _DEBUG_

  TTQuanti* trait = hatch();

  trait->init();
  trait->init_sequence();
  message("quant::parameters are set; display individual trait info:\n");
  trait->show_up();

  delete trait;

#endif

  return true;
}
// ----------------------------------------------------------------------------------------
// setHeritabilityParams
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setHeritabilityParams() {

  //  temporary TMatrix for parameters read-in
  TMatrix tmp_mat;

#ifdef _DEBUG_
  message("quant::setting heritability parameters\n");
#endif
  //---------------------------------------------------------------------------------------------
  // ENVIRONMENTAL VARIANCE and HERITABILITY

  _eVariance.clear(); //it is empty by default, signaling that we do not add Ve to trait genotype

  if(get_parameter("quanti_environmental_variance")->isSet()){

    if(get_parameter("quanti_environmental_variance")->isMatrix())
    {
      // environmental effects can be trait-specific
      get_parameter("quanti_environmental_variance")->getMatrix(&tmp_mat);

      if(tmp_mat.nrows() > 1)
        return error("\"quanti_environmental_variance\" accepts only an array with one row. \
The matrix has %i rows.\n", tmp_mat.nrows());

      if(tmp_mat.ncols() > _num_traits)
        return error("\"quanti_environmental_variance\" accepts an array with as many values as the number of traits. \
The matrix has %i columns.\n", tmp_mat.ncols());

      if(tmp_mat.ncols() < _num_traits)
        warning("\"quanti_environmental_variance\" received an array with less values (%i) than the number of traits (%i). \
The values will be recycled among traits.", tmp_mat.ncols(), _num_traits);

      double var;

      for(unsigned int i = 0; i < _num_traits; i++) {

        var = tmp_mat.get(0, i%_num_traits); // recycle values if less values provided than number of traits

        if( var < 0 )
          return error("\"quanti_environmental_variance\" received a negative value for trait %i!\n", i+1 );
        else
          _eVariance.push_back( sqrt(var) ); // store the SD to save time later
      }

    } else { // single value provided, copied for all traits

      double var = get_parameter_value("quanti_environmental_variance");

      if( var < 0 )
        return error("\"quanti_environmental_variance\" received a negative value!\n");

      for(unsigned int i = 0; i < _num_traits; ++i) {
        _eVariance.push_back( sqrt(var) ); // store the SD to save time later
      }

    }

  } // END if env variance

#ifdef _DEBUG_
  if(_eVariance.size() > 0) {

    message("quant::environmental variance is set to: ");

    for(unsigned int i = 0; i < _eVariance.size(); ++i)
      message("%.3f, ", _eVariance[i]);

    message("\n");

  } else {

    message("quant::no environmental variance is set\n");
  }

#endif

  _h2.clear();

  if(get_parameter("quanti_heritability")->isSet()){

    if(get_parameter("quanti_heritability")->isMatrix()) // can be trait-specific
    {
      get_parameter("quanti_heritability")->getMatrix(&tmp_mat);

      if(tmp_mat.nrows() > 1)
        return error("\"quanti_heritability\" accepts only an array with one row. \
The matrix has %i rows.\n", tmp_mat.nrows());

      if(tmp_mat.ncols() > _num_traits)
        return error("\"quanti_heritability\" accepts an array with as many values as the number of traits. \
The matrix has %i columns.\n", tmp_mat.ncols());

      if(tmp_mat.ncols() < _num_traits)
        warning("\"quanti_heritability\" received an array with less values (%i) than the number of traits (%i). \
The values will be recycled among traits.", tmp_mat.ncols(), _num_traits);


      double h2;

      for(unsigned int i = 0; i < _num_traits; i++) {

        h2 = tmp_mat.get(0, i%_num_traits); // value recycling

        if( h2< 0 )
          return error("\"quanti_heritability\" received a negative value for trait %i!\n", i+1 );
        else
          _h2.push_back( h2 ); // store the SD to save time later
      }

    } else {

      double h2 = get_parameter_value("quanti_heritability");

      if( h2 < 0 )
        return error("\"quanti_heritability\" received a negative value!\n");

      for(unsigned int i = 0; i < _num_traits; ++i) {
        _h2.push_back( h2 ); // store the SD to save time later
      }

    }
  } //END IF isSet heritability

  _h2_setTime = 0;
  if(get_parameter("quanti_heritability_setTime")->isSet()){
    _h2_setTime = (unsigned int)get_parameter_value("quanti_heritability_setTime");
  }

  _h2_isBroad = false;
  if(get_parameter("quanti_heritability_isBroad")->isSet())
    _h2_isBroad = (bool)get_parameter_value("quanti_heritability_isBroad");

#ifdef _DEBUG_
  if(_h2.size() > 0) {

    message("quant::heritability is set to: ");

    for(unsigned int i = 0; i < _eVariance.size(); ++i)
      message("%.3f, ", _h2[i]);

    message("\n");

  } else {

    message("quant::no heritability is set, it will bepend on Ve (see above)\n");
  }

  if(_h2_isBroad)
    message("quant::heritability is set to \"broad sense\"\n");
#endif

  return true;
}
// ----------------------------------------------------------------------------------------
// setInitialValuesParams
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setInitialValuesParams () {

  //---------------------------------------------------------------------------------------------
  // INITIAL VALUES:
  //  temporary TMatrix for parameters read-in
  TMatrix tmp_mat;

  if(_init_value != NULL) {
    delete [] _init_value;
    _init_value = NULL;
  }

  if(get_parameter("quanti_init_value")->isSet()) {

    get_parameter("quanti_init_value")->getMatrix(&tmp_mat);

    if(tmp_mat.getNbRows() != 1 || tmp_mat.getNbCols() != _num_traits) {
      return error("\"quanti_init_value\" must be an array of length equal to the number of traits!\n");
    }

    _init_value = new double [_num_traits];

    for(unsigned int i = 0; i < _num_traits; i++)
      _init_value[i] = tmp_mat.get(0,i);

  }
  else {

    _init_value = new double [_num_traits];

    for(unsigned int i = 0; i < _num_traits; i++)
      _init_value[i] = 0.0;
  }

  if(get_parameter("quanti_init_model")->isSet()) {

    _doInitMutation = (unsigned int)get_parameter_value("quanti_init_model");

  } else {
    _doInitMutation = 1;
  }

  if(get_parameter("quanti_init_variance")->isSet()) {

    if(get_parameter("quanti_init_variance")->isMatrix()) {

      get_parameter("quanti_init_variance")->getMatrix(&_init_variance);

    } else {
    _init_variance.reset(1, _num_traits, get_parameter_value("quanti_init_variance"));
    }

  }
  else {
    _init_variance.reset(1, _num_traits, 0.0);
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// setGeneticMapParams
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setGeneticMapParams () {

  //bypass the genetic map for free recombination to save significant time:
  //this is done whenever the recombination rate is set to 0.5

  if( TTProtoWithMap::isRecombinationFree("quanti")) { //test all possible options to set recomb rate = 0.5

    TTProtoWithMap::_recombRate = 0.5;

    _inherit_fun_ptr = &TProtoQuanti::inherit_free;

    //necessary for the inherit_free function:
    if(_all_chooser) delete [] _all_chooser;
    _all_chooser = new bool[_num_locus];

  } else {
    // loci are not independent, ie recomb rate < 0.5

    // the loci positions will be registered in the genetic map
    if( !setGeneticMapParameters("quanti") ) return false;

    _inherit_fun_ptr = &TProtoQuanti::inherit_low;

  }

  return true;
}
// ----------------------------------------------------------------------------------------
// set_trait_value_func_ptr
// ----------------------------------------------------------------------------------------
void TProtoQuanti::set_trait_value_func_ptr (bool withVe)
{
  if(withVe)
    _set_trait_value_func_ptr = &TProtoQuanti::set_trait_value_VE;
  else
    _set_trait_value_func_ptr = &TProtoQuanti::set_trait_value_noVE;
}
// ----------------------------------------------------------------------------------------
// TProtoQuanti::setEpistasisParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setEpistasisParameters()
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

  _num_epi_coefs = nChooseK(_num_locus, 2);

  _epistatic_coefs_matrix.assign(_num_epi_coefs, 0.0);

  if(get_parameter("quanti_epistatic_coefs")->isSet()) {

    TMatrix readEpiCoefs;
    get_parameter("quanti_epistatic_coefs")->getMatrix(&readEpiCoefs);

    if(readEpiCoefs.nrows() > 1)
      return error("\"quanti_epistatic_coefs\" must be an array, i.e., have one row only\n");

    unsigned int num_interact = _num_locus*(_num_locus-1)/2.0; //num of pairwise interactions

    assert(num_interact == _num_epi_coefs);

    if(readEpiCoefs.ncols() != num_interact){

      return error("The number of epistatic coefficients provided with \"quanti_epistatic_coefs\" "
          "must equal the total number of pairwise locus interactions (%i for %i loci).\n", num_interact, _num_locus);

    } else {

      for (unsigned int i = 0; i < readEpiCoefs.ncols(); i++)
        _epistatic_coefs_matrix[i] = readEpiCoefs.get(0,i);

      _num_epi_coefs = _epistatic_coefs_matrix.size();
    }


  }
  else {

    for (unsigned int i = 0; i < _num_epi_coefs; i++)
      _epistatic_coefs_matrix[i] = _epistatic_mean + RAND::Gaussian(_epistatic_variance);
  }

  // reset the epistatic coefficient to larger values if desired
  if (_epistatic_large_mean || _epistatic_large_variance) {

    unsigned int quantiLargeNum = (unsigned int) floor(_epistatic_prop_large * _num_epi_coefs);

    for (unsigned int i = 0, randLoc = 0; i < quantiLargeNum; i++) {

      randLoc = RAND::Uniform(_num_epi_coefs);

      _epistatic_coefs_matrix[randLoc] = _epistatic_large_mean + RAND::Gaussian(_epistatic_large_variance);
    }
  }

  //  Here _epistatic_coefs_indices covers only pairwise epistatic interactions
  //  and has dimensions nbCoefs x 2
  _epistatic_coefs_indices.copy(nChooseKVec(_num_locus, 2));

  if(!get_parameter("quanti_epistatic_coefs")->isSet()) {
    //  Record the epistatic coefficients when randomly set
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
// setAlleleModel
// ----------------------------------------------------------------------------------------
unsigned int TProtoQuanti::setAlleleModel()
{
  string model("continuous");

  unsigned int ret_val;

  //checking allelic model
  if (get_parameter("quanti_allele_model")->isSet()) {

    model = get_parameter("quanti_allele_model")->getArg();

    //---------------------------------------------------------------------------------------
    // DIALLELIC MODELS

    if (model == "diallelic" || model == "diallelic_HC") {  //for backward-compatibility with v <2.4.0

      // symmetrical allelic values are centered on zero with -a/+a values

      if(get_parameter("quanti_init_value")->isSet()){
        error("\"quanti_allele_model diallelic\" needs to be initialized with \"quanti_init_freq\" provided by LCE \"quanti_init\" instead of \"quanti_init_value\". \n");
      }

      ret_val = 1;

    } else if (model == "diallelic_asymmetrical") {

      // asymmetrical model allows two arbitrary allelic values a/b at a locus

      if(get_parameter("quanti_init_value")->isSet()){
        error("\"quanti_allele_model diallelic_HC\" needs to be initialized with \"quanti_init_freq\" provided by LCE \"quanti_init\" instead of \"quanti_init_value\". \n");
      }

      ret_val = 2;

      //---------------------------------------------------------------------------------------
      // CONTIUUM OF ALLELE MODELS

    } else if (model == "continuous") {

      ret_val = 3;

    } else if (model == "continuous_in_place" || model == "continuous_HC") { //for backward-compatibility with v <2.4.0

      ret_val = 4;


    } else {
      return error("\"quanti_allele_model\" has options \"diallelic\", \"diallelic_asymmetrical\", \"continuous\" or \"continuous_in_place\". \n");
    }

  }
  else { //default model: 'continuous"
    ret_val = 3;
  }


#ifdef _DEBUG_
  message("quant::allele model is \"%s\"\n",model.c_str());
#endif
  return ret_val;
}
// ----------------------------------------------------------------------------------------
// setMutationModel_full_pleio
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationModel_full_pleio ()
{

  //store a few important numbers
  _seq_length = _num_traits * _num_locus;

  // memory size of a single allele value
//  _sizeofLocusType = sizeof(double); --> this is set in setParameters() depending on the allele type

  // size of data used to store pleiotropic allelic values at a locus
  _locusByteSize = _num_traits * _sizeofLocusType;

  // mutation correlation set from "quanti_mutation_correlation"
  if(!setMutationCorrelation()) return false;

  // set the set trait/locus_table, will be used by stat and file handlers to access data
  setTraitAndLocusTables_full_pleio ();

  if( _allele_model == 1 || _allele_model ==2 ) {
    //---------------------------------------------------------------------------------------
    // DIALLELIC LOCI

    if (_num_traits > 2) { // multivariate models, only for non-diallelic loci

      return error("quant::the di-allelic model with pleiotropy is only allowed for max. 2 quantitative traits.\n");

    } else { // there are 2 traits, otherwise the "no_pleio" version of the function is called

      if(!setDiallelicMutationModel()) return false;

      _getMutationValues = &TProtoQuanti::getMutationEffectBivariateDiallelic;

    }

  } else {
    //---------------------------------------------------------------------------------------
    // CONTIUUM OF ALLELE MODEL

    if(!setContinuousMutationModel_full_pleio()) return false;

    if (_num_traits == 2) { // bivariate models, only for non-diallelic loci

      if(_mutationVarianceIsLocusSpecific)
        _getMutationValues = &TProtoQuanti::getMutationEffectBivariateGaussianLocSpec;
      else
        _getMutationValues = &TProtoQuanti::getMutationEffectBivariateGaussian;


    } else if (_num_traits > 2) { // multivariate models, only for non-diallelic loci

      if(_mutationVarianceIsLocusSpecific)
        _getMutationValues = &TProtoQuanti::getMutationEffectMultivariateGaussianLocSpec;
      else
        _getMutationValues = &TProtoQuanti::getMutationEffectMultivariateGaussian;

    }
  }

  // SET POINTER TO MUTATE FUNCTION

  if(_genomic_mutation_rate == 0) {

    _mutation_func_ptr = &TProtoQuanti::mutate_nill;

  } else if(_allele_model <= 2) { // diallelic models

    _mutation_func_ptr = &TProtoQuanti::mutate_diallelic_pleio;

  } else if(_allele_model == 3) { // continuous
    _mutation_func_ptr = &TProtoQuanti::mutate_full_pleio;
  } else                         // continuous in-place
    _mutation_func_ptr = &TProtoQuanti::mutate_inplace_full_pleio;


  return true;
}
// ----------------------------------------------------------------------------------------
// setMutationModel_var_pleio
// ----------------------------------------------------------------------------------------
bool TProtoQuanti:: setMutationModel_var_pleio ()
{

  //---------------------------------------------------------------------------------------------
  // VARIABLE PLEIOTROPY: Jobran Chebib

  // size of data used to store pleiotropic allelic values at a locus,
  //here set same as sizeof a single allele as PD varies per locus
  _locusByteSize = _sizeofLocusType;

  // initializes pleiotropic connectivity matrix -- "quanti_pleio_matx" in init file
  // the connectivity matrix holds 0's in absence of a locus effect on a trait, and 1's otherwise
  // loci are fully pleiotropic by default (1's everywhere)

  // a matrix is provided in input

  get_parameter("quanti_pleio_matrix")->getMatrix(&_pleio_matx); //this resets/builds the TMatrix

  if(_pleio_matx.nrows() != _num_locus || _pleio_matx.ncols() != _num_traits) {
    return error("quant::\"quanti_pleio-matrix\" must be an m by n matrix of length m equal to the number of loci and n equal to the number of traits!\n");
  }

 // end reading pleiot matrix


#ifdef _DEBUG_
  // print _pleio_matrix
  message("\nquant::pleiotropy matrix dimensions: rows(loci) = %i, columns(traits) = %i, (first 25 loci)\n",_pleio_matx.getNbRows(),_pleio_matx.getNbCols());
  for(unsigned int i = 0; i < _pleio_matx.getNbRows() && i < 25; i++) {
    for(unsigned int j = 0; j < _pleio_matx.getNbCols(); j++){
      message("%.0f ",_pleio_matx.get(i,j));
      message(" | ");
    }
    message("\n");
  }
#endif

  // create temp_table from _pleio_matx to build _trait_table and _locus_table
  // records the locus-specific allele position affecting each trait, which depends on the PD of each locus

  vector< vector<unsigned int> > temp_table(_pleio_matx.ncols(),vector<unsigned int>(_pleio_matx.nrows()));

  if(_trait_locus_table.size() != 0)  _trait_locus_table.clear();
  // build table:
  _trait_locus_table.assign(_pleio_matx.ncols(),vector<unsigned int>()); //trait X locus table, size of each row unknown yet

  unsigned int pos = 1;  //because '0' is for no-effect of locus i on trait j

  for(unsigned int i = 0; i < _pleio_matx.nrows(); ++i){
    for(unsigned int j = 0; j < _pleio_matx.ncols(); ++j){

      if(_pleio_matx.get(i,j) == 1){
        temp_table[j][i] = pos;      // pos is the array index in the sequence where the allelic value will be located
        pos++;
        _trait_locus_table[j].push_back(i);  //add locus ID if that locus affects trait j
      }
      else if(_pleio_matx.get(i,j) == 0){
        temp_table[j][i] = 0;
      }
      else return error("quant::\"quanti_pleio_matrix\" must only contain 0s and 1s \n");
    }
  }

#ifdef _DEBUG_
  // print temp_table (for debugging purposes only)
  message("quant::pleiotropic locus sequence position per trait (temp_table) (first 25 loci/trait): \n");
  for(unsigned int i=0; i<temp_table.size(); ++i){
    for(unsigned int j=0; j<temp_table[i].size()  && j < 25; ++j){
      cout << temp_table[i][j] << " | ";
    }
    message("\n");
  }
#endif

  // build _trait_table from temp_table (trait x locus)
  // it sets the array index of each allele affecting each trait in the QTL sequence
  // the sequence is organized as locus-trait: alleles affecting a given trait are NOT contiguous in the sequence
  if(_trait_table.size() != 0)  _trait_table.clear();

  for(size_t i = 0; i < temp_table.size(); ++i){ //trait-wise

    _trait_table.push_back(vector<unsigned int>());

    for(size_t j = 0; j < temp_table[i].size(); ++j){ //locus-wise, size is the number of loci affecting trait i

      if(temp_table[i][j] != 0){
        _trait_table[i].push_back(temp_table[i][j]-1); //position in sequence where causative alleles are located
      }
    }
  }

  // build _locus_table from _pleio_matx
  // table holding { start locus index in sequence , pleiotropic degree } on each row
  if(_locus_table.size() != 0)  _locus_table.clear();

  unsigned int pos4 = 0;  //counts position in sequence
  unsigned int tsize = 0; //counts n traits affected = PD

  for(unsigned int i=0; i<_pleio_matx.getNbRows(); ++i){ //locus-wise

    _locus_table.push_back(vector<unsigned int> (2));

    _locus_table[i][0] = pos4;

    for(unsigned int j=0; j<_pleio_matx.getNbCols(); ++j){ //trait-wise, sum the row

      if(_pleio_matx.get(i,j) == 1)
        tsize++;
    }

    _locus_table[i][1] = tsize;

    pos4 += tsize;

    tsize = 0;
  }

  // calculate _seq_length from _trait_table
  _seq_length = 0;
  for(unsigned int i=0; i<_trait_table.size(); ++i){
    _seq_length += _trait_table[i].size();
  }

  //-----------------------------------------------------------------------------------------
  // SET MUTATION MODEL

  // mutation correlation set from "quanti_mutation_correlation"
  if(!setMutationCorrelation()) return false;

  if(_allele_model < 3 && !setDiallelicMutationModel()) return false;

  if(_allele_model > 2 && ! setContinuousMutationModel_var_pleio()) return false;

  _getMutationValuesVarPleio.clear();  // dimensionality of mutations depends on pleiotropic degree

  for(unsigned int i=0; i < _num_locus; ++i){

    if (_locus_table[i][1] == 1) { // PD = 1, no pleiotropy at this locus

      if(_mutationVarianceIsLocusSpecific)
        _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectUnivariateGaussianLocSpec);
      else
        _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectUnivariateGaussian);

    } else if (_locus_table[i][1] == 2) { // PD = 2

      if(_mutationVarianceIsLocusSpecific)
        _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectBivariateGaussianLocSpec);
      else
        _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectBivariateGaussian);

    } else if (_locus_table[i][1] > 2) { // PD > 2

      if (_allele_model > 2) {

//        if(_mutationVarianceIsLocusSpecific)
          _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectMultivariateGaussianLocSpec);
//        else
//          _getMutationValuesVarPleio.push_back(&TProtoQuanti::getMutationEffectMultivariateGaussian);

      } else {
        return error("quant::the di-allelic model with pleiotropy is only allowed for max. 2 quantitative traits (locus %i has PD = %i)\n.", i+1, _locus_table[i][1]);
      }

    }
  }

  //-----------------------------------------------------------------------------------------
  // SET POINTER TO MUTATE FUNCTION

  if(_genomic_mutation_rate == 0) {

    _mutation_func_ptr = &TProtoQuanti::mutate_nill;

  } else if(_allele_model <= 2) {// di-allelic models

    _mutation_func_ptr = &TProtoQuanti::mutate_diallelic_var_pleio;

  } else if(_allele_model == 3) {// continuous model

    _mutation_func_ptr = &TProtoQuanti::mutate_var_pleio;

  } else                         //model 4,  in-place continuous model
    _mutation_func_ptr = &TProtoQuanti::mutate_inplace_var_pleio;

  return true;
}
// ----------------------------------------------------------------------------------------
// setMutationModel_var_pleio
// ----------------------------------------------------------------------------------------
bool TProtoQuanti:: setMutationModel_no_pleio ()
{

  //---------------------------------------------------------------------------------------------
  // NON-PLEIOTROPIC TRAITS

  // size of data used to store allelic values at a locus -- here non-pleiotropic
  _locusByteSize = _sizeofLocusType;

  // _seq_length is equal to _num_locus
  _seq_length = _num_locus;

    TMatrix tmp;

  if(_num_traits > 1) {
#ifdef _DEBUG_
    message("quant::setting num loci per trait without pleiotropy.\n");
#endif


    if(get_parameter("quanti_loci_per_trait")->isSet()) {

      get_parameter("quanti_loci_per_trait")->getMatrix(&tmp);

      if( tmp.nrows() > 1)
        return error("\"quanti_loci_per_trait\" must be an array with one row.\n");

      if( !(tmp.ncols() == _num_traits) )
        return error("\"quanti_loci_per_trait\" must hold a number of loci for each trait. Use \"quanti_loci\" if loci are equally distributed among traits.\n");

#ifdef _DEBUG_
    message("quant::found trait-specific number of loci.\n");
#endif

    } else {
      // divide the tot num of loci into num of traits
      tmp.reset(1, _num_traits);

      unsigned int loc_per_trait = _num_locus / _num_traits;

      tmp.assign(loc_per_trait);

      if( _num_locus % _num_traits != 0) {
        warning("quant::number of loci is not a multiple of the number of trait, setting the number of loci per trait to %i.\n", _num_locus / _num_traits);
        warning("quant::resetting the total number of quantitative loci to %i\n", loc_per_trait*_num_traits);
      }

      _num_locus = loc_per_trait*_num_traits;

#ifdef _DEBUG_
    message("quant::set equal number of loci per trait (%i).\n", (unsigned int)tmp.get(0,0));
#endif

    }

#ifdef _DEBUG_
    message("quant::setting trait and locus table for no-pleiotropy case.\n");
#endif

    setTraitAndLocusTables_no_pleio(tmp);
  }
  else {

    tmp.reset(1, 1, _num_locus);

    setTraitAndLocusTables_no_pleio(tmp);
  }
  //-----------------------------------------------------------------------------------------
  // SET MUTATION MODEL


  if( _allele_model <= 2 ) {
    //---------------------------------------------------------------------------------------
    // DIALLELIC LOCI

    if(!setDiallelicMutationModel()) return false;

  } else {
    //---------------------------------------------------------------------------------------
    // CONTIUUM OF ALLELE MODEL
#ifdef _DEBUG_
    message("quant::setting continuous allele model for no-pleiotropy case.\n");
#endif

    if(!setContinuousMutationModel_no_pleio()) return false;

    if(_mutationVarianceIsLocusSpecific)
      _getMutationValues = &TProtoQuanti::getMutationEffectUnivariateGaussianLocSpec;
    else
      _getMutationValues = &TProtoQuanti::getMutationEffectUnivariateGaussian;
  }

  //-----------------------------------------------------------------------------------------
  // SET POINTER TO MUTATE FUNCTION

  if(_genomic_mutation_rate == 0) {

    _mutation_func_ptr = &TProtoQuanti::mutate_nill;

  } else if(_allele_model <= 2) {// di-allelic models

    _mutation_func_ptr = &TProtoQuanti::mutate_diallelic_no_pleio;

  } else if(_allele_model == 3) {

    _mutation_func_ptr = &TProtoQuanti::mutate_no_pleio;

  } else
    _mutation_func_ptr = &TProtoQuanti::mutate_inplace_no_pleio;

  return true;
}
// ----------------------------------------------------------------------------------------
// setTraitAndLocusTables_full_pleio
// ----------------------------------------------------------------------------------------
void TProtoQuanti::setTraitAndLocusTables_full_pleio ()
{
  // set the number of loci per trait in the _trait_table
  _trait_table.clear();
  _trait_table.assign(_num_traits, vector<unsigned int>(_num_locus));

  for(unsigned int i = 0; i < _num_traits; ++i) {
    for(unsigned int j = 0; j < _num_locus; ++j)
    _trait_table[i][j] = j*_num_traits + i;
  }

  // set the ID of loci affecting each trait in the _trait_locus_table
  _trait_locus_table.clear();
  _trait_locus_table.assign(_num_traits, vector<unsigned int>(_num_locus));

  for(unsigned int i = 0; i < _num_traits; ++i)
    for(unsigned int j = 0; j < _num_locus; ++j)
      _trait_locus_table[i][j] = j;

  // build _locus_table from _pleio_matx
  // table holding { start locus index in sequence , pleiotropic degree } on each row
  _locus_table.clear();
  _locus_table.assign(_num_locus, vector<unsigned int>(2));

  for(unsigned int i = 0; i < _num_locus; ++i) {
    _locus_table[i][0] = i*_num_traits;
    _locus_table[i][1] = _num_traits;
  }
}
//---------------------------------------------------------------------------------------------
// setTraitAndLocusTables_no_pleio
//---------------------------------------------------------------------------------------------
void TProtoQuanti::setTraitAndLocusTables_no_pleio   (TMatrix& numLoc)
{
  // loci are contiguous, separated in chunks each affecting different traits

  // set the number of loci array position in the _trait_table
  // starting position in the sequence array of each locus set is the first value of each row
  _trait_table.clear();

  unsigned int loc = 0;

  for(unsigned int i = 0; i < _num_traits; ++i) {

    _trait_table.push_back(vector<unsigned int>(numLoc.get(0,i)));

    for(unsigned int j = 0; j < numLoc.get(0,i); ++j)

      _trait_table[i][j] = loc++;
  }

  assert(loc == _num_locus);

  // set the ID of loci affecting each trait in the _trait_locus_table,
  _trait_locus_table.clear();
  _trait_locus_table.assign(_num_traits, vector<unsigned int>());

  // here we just copy the _trait_table
  for(unsigned int i = 0; i < _num_traits; ++i) {
    _trait_locus_table[i].assign(_trait_table[i].begin(), _trait_table[i].end());
  }

  // build _locus_table from _pleio_matx
  // table holding { start locus index in sequence , pleiotropic degree } on each row
  _locus_table.clear();
  _locus_table.assign(_num_locus, vector<unsigned int>(2));

  for(unsigned int i = 0; i < _num_locus; ++i) {
    _locus_table[i][0] = i;
    _locus_table[i][1] = 1;
  }
}
//---------------------------------------------------------------------------------------------
// setDiallelicMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setDiallelicMutationModel ()
{
  if (!get_parameter("quanti_allele_value")->isSet()) {

    return error("in \"quanti\" trait, \"quanti_allele_value\" is not set for the diallelic model.\n");

  } else {

    // allele_value is a matrix nb_locus x 2 values

    // IMPORTANT:: This interface doesn't allow for trait-specific allelic values!!

    _allele_value.reset(_num_locus, 2);

    if (get_parameter("quanti_allele_value")->isMatrix()) { //locus-specific allelic values

      TMatrix tmp;

      get_parameter("quanti_allele_value")->getMatrix(&tmp);

      if (tmp.ncols() != _num_locus) {
        warning("\"quanti_allele_value\" has less values than the number of loci, allelic values will be recycled among loci.\n");
      }

      unsigned int nval = tmp.ncols();

      // we need to order the allele in decreasing order for later calculations of allele frequencies
      // such that p = freq of trait-increasing allele, q = freq of trait-decreasing allele

      double a1, a2;

      if (tmp.nrows() == 1) { // only 'a' is provided, store +a and -a allelic values

        if(_allele_model != 1) // not the diallelic_symmetrical model
          return error("\"quanti_allele_value\" must hold the two alternative allelic values at\
 the quantitative loci with model \"diallelic_asymmetrical\". Only one value is currently provided.");

        for (unsigned i = 0; i < _num_locus; ++i) {

          a1 = tmp.get(0, i % nval); // recycle allelic values among loci, if necessary
          if(a1 < 0) a1 = -1.0*a1;
          a2 = -1.0*a1;

          _allele_value.set(i, 0, a1);
          _allele_value.set(i, 1, a2);
        }

      } else if (tmp.nrows() == 2) { // store A and a allelic values, a != -A

        if(_allele_model != 2) // not the diallelic_symmetrical model
          return error("\"quanti_allele_value\" should hold only one of the alternative allelic values at\
 the quantitative loci with model \"diallelic_symmetrical\". Two values per locus are currently provided.");

        for (unsigned i = 0; i < _num_locus; ++i) {

          a1 = tmp.get(0, i % nval); // recycle allelic values among loci
          a2 = tmp.get(1, i % nval);
          if(a1 < a2) {
            a1 = a2;
            a2 = tmp.get(0, i % nval);
          }
          _allele_value.set(i, 0, a1);
          _allele_value.set(i, 1, a2);
        }

      } else {
        return error("\"quanti_allele_value\" must get a matrix with a max. of 2 rows (and max. num. columns = num. loci).\n");
      }

    } else { //not a matrix, therefore no locus-specific allelic values

      double a1 = get_parameter_value("quanti_allele_value"), a2;

      if(a1 < 0) a1 = -1.0*a1;
      a2 = -1.0*a1;

      _allele_value.set_col(0, a1);
      _allele_value.set_col(1, a2);

    }
  }

  // we need a mapping of sequence position to allele value to read the allele value from the sequence
  if(_sequence_diallele_values) {
    if(_sequence_diallele_values[0] || _sequence_diallele_values[1]) {
      delete [] _sequence_diallele_values[0];
      delete [] _sequence_diallele_values[1];
    }
  } else
    _sequence_diallele_values = new double* [2];

  _sequence_diallele_values[0] = new double [_seq_length];
  _sequence_diallele_values[1] = new double [_seq_length];

  unsigned int pos, locID;
  for(unsigned int i = 0; i < _num_traits; ++i) {
    for(unsigned int j = 0; j < get_num_locus(i); ++j) {
      pos = get_locus_seq_pos(j, i);
      locID = get_locus_ID(j, i);
      _sequence_diallele_values[0][pos] = _allele_value.get(locID, 0);
      _sequence_diallele_values[1][pos] = _allele_value.get(locID, 1);
    }
  }

  return true;
}
//---------------------------------------------------------------------------------------------
// setContinuousMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setContinuousMutationModel_full_pleio ()
{
  //setting the mutation variance-covariance matrix

  // the pointer has been freed previously by a call to TProtoQuanti::deallocate_gsl_mutation_matrix_space in TProtoQuanti::setMutationParameters
  // we double-check with assert
  assert(_gsl_mutation_matrix == NULL);
  assert(_eval == NULL);
  assert(_evect == NULL);
  assert(_effects_multivar == NULL);
  assert(_ws == NULL);

  if(get_parameter("quanti_mutation_variance")->isSet()) {

    if(get_parameter("quanti_mutation_matrix")->isSet()) {

      warning("both \"quanti_mutation_variance\" and \"quanti_mutation_matrix\" are set, using the matrix only!\n");

    } else {
      // the variance are passed as single values because they apply to all traits equally
      // the sqrt-variance(s) are stored in _mutation_sigma, can be locus-specific

      if(!setMutationSigmaFromQuantiMutationVariance()) return false;

      //check if variance are locus-specific
      _mutationVarianceIsLocusSpecific = (_mutation_sigma.nrows() > 1);

      // pleiotropic loci for more than 2 traits, we need the full mutation matrix:
      if(_num_traits > 2) {

        //setting the mutation matrix

        if(_mutationVarianceIsLocusSpecific) {

          // allocate memory for one m-matrix per locus
          allocate_gsl_mutation_matrix_space(_num_locus);

          for(unsigned int l = 0; l < _num_locus; ++l) {
            _gsl_mutation_matrix[l] = set_gsl_mutation_matrix_from_sigma(l, _num_traits);

            set_mutation_matrix_decomposition(l, _num_traits);
          }

        } else { // !_mutationVarianceIsLocusSpecific

          // allocate memory for a single mutation matrix used for all loci
          allocate_gsl_mutation_matrix_space(1);

          _gsl_mutation_matrix[0] = set_gsl_mutation_matrix_from_sigma(0, _num_traits);

          set_mutation_matrix_decomposition(0, _num_traits);
        }
      }
    }
  } //_end_ if quanti_mutation_variance is set

  if(get_parameter("quanti_mutation_matrix")->isSet()) {

    // full mutation matrix given in input, we need to check what kind of matrix is passed (if locus-specific or not)
    vector< vector<double> > _mut_matrix;

    // check the structure of the matrix passed in input, and set the locus-specific flag
    if(!readMatrixFromQuantiMutationMatrix(_mut_matrix)) return false;

    // fill and create mutation matrices --------------------------------------------------
    int loc_pos;
    size_t numRows = _mut_matrix.size();

    if(_mutationVarianceIsLocusSpecific) {
      // set a new mutation matrix for each locus separately
      //each row of the input matrix will be used as a locus-specific m-matrix
      allocate_gsl_mutation_matrix_space(_num_locus);

      _mutation_sigma.reset(_num_locus, _num_traits); // this is used when PD = 2 or 1

      // checking that _mutation_correlation has been set:
      if(_mutation_correlation.ncols() != _num_locus) _mutation_correlation.reset(1,_num_locus);

      for(unsigned int loc = 0; loc < _num_locus; loc++){

        loc_pos = loc % numRows; //user may pass only a few rows that will be repeated across loci

        for(unsigned int i = 0; i < _num_traits; i++)  // first _num_traits elements are the per-trait mut variance
          _mutation_sigma.set(loc, i, sqrt(_mut_matrix[loc_pos][i]));

        //set the locus-specific mutation matrix:
        _gsl_mutation_matrix[loc] = set_gsl_mutation_matrix(_num_traits, _mut_matrix[loc_pos]);

        if(_num_traits == 2) {  // special case for bivariate Gaussian models

          _mutation_correlation.set(0, loc, gsl_matrix_get(_gsl_mutation_matrix[loc],0,1) / _mutation_sigma.get(loc,0) / _mutation_sigma.get(loc,1));

        } else {

          set_mutation_matrix_decomposition(loc, _num_traits);
        }

#ifdef _DEBUG_
        cout << "\n-- _gsl_mutation_matrix for locus " << loc+1 << " \n";
        for(unsigned int i=0; i<_num_traits; ++i){
          for(unsigned int j=0; j<_num_traits; ++j){
            cout << gsl_matrix_get(_gsl_mutation_matrix[loc],i,j) << " | ";
          }
          cout << endl;
        }

        message("-- M-matrix decomposition:\n");
        for(unsigned int i = 0; i < _num_traits; i++)
          cout<<gsl_vector_get(_eval[loc],i)<<" ";
        cout<<endl;
        if(_num_traits == 2) message("-- mutation correlation: %f\n",_mutation_correlation.get(0,loc));
#endif
      } //END for locus

    } else { //mutation is not locus-specific
      //create a single mutation matrix
      allocate_gsl_mutation_matrix_space(1);

      _mutation_sigma.reset(1, _num_traits); // this is used when PD = 2 or 1

      for(unsigned int i = 0; i < _num_traits; i++)  // the diagonal of the input matrix elements are the per-trait mut variance
        _mutation_sigma.set(0, i, sqrt(_mut_matrix[i][i]));

      //set the mutation matrix: we have to read the input matrix as a full square matrix, not as an array-matrix
      _gsl_mutation_matrix[0] = gsl_matrix_alloc(_num_traits, _num_traits);

      //easiest is to read the input matrix into a TMatrix object (we know it isn't a variable matrix by now)
      TMatrix mat;
      get_parameter("quanti_mutation_matrix")->getMatrix(&mat);

      //convert it into a gsl_matrix
      mat.get_gsl_matrix(_gsl_mutation_matrix[0]);

      if(_num_traits == 2) {  // special case for bivariate Gaussian models

        // reset the _mutation_correlation matrix for non-locus specific case:
        _mutation_correlation.reset(1,1);

        _mutation_correlation.set(0, 0, gsl_matrix_get(_gsl_mutation_matrix[0],0,1) / _mutation_sigma.get(0,0) / _mutation_sigma.get(0,1));

      } else { // more traits

        set_mutation_matrix_decomposition(0, _num_traits);
      }


#ifdef _DEBUG_
    message("-- Mutation matrix:\n");
    mat.show_up();
    message("-- M-matrix decomposition:\n");
    for(unsigned int i = 0; i < _num_traits; i++)
      cout<<gsl_vector_get(_eval[0],i)<<" ";
    cout<<endl;
    if(_num_traits == 2) message("-- mutation correlation: %f\n",_mutation_correlation.get(0,1));
#endif

    }
  } // END if(get_parameter("quanti_mutation_matrix")->isSet())
  else if(!get_parameter("quanti_mutation_variance")->isSet()) {
    return error("\"quanti_mutation_matrix\" or \"quanti_mutation_variance\" must be specified!\n");
  }

  return true;
}
//---------------------------------------------------------------------------------------------
// setContinuousMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setContinuousMutationModel_var_pleio ()
{
//  cout << "TProtoQuanti::setContinuousMutationModel_var_pleio\n";

  // the pointer has been freed previously in TProtoQuanti_var_pleio::setMutationParameters
  // we double-check with assert
  assert(_gsl_mutation_matrix == NULL);
  assert(_eval == NULL);
  assert(_evect == NULL);
  assert(_effects_multivar == NULL);
  assert(_ws == NULL);

  // allocate memory
  allocate_gsl_mutation_matrix_space(_num_locus);

  unsigned int pleio_deg;

  //setting the mutation variance
  if(get_parameter("quanti_mutation_variance")->isSet()) {

    if(get_parameter("quanti_mutation_matrix")->isSet()) {

      warning("both \"quanti_mutation_variance\" and \"quanti_mutation_matrix\" are set, using the matrix only!\n");

    } else {
      // the variance are passed as single values because they apply to all traits equally
      // the sqrt-variance(s) are stored in _mutation_sigma, can be locus-specific

      if(!setMutationSigmaFromQuantiMutationVariance()) return false;

      //check if variance are locus-specific
      _mutationVarianceIsLocusSpecific = (_mutation_sigma.nrows() > 1);

      // we need one m-matrix per locus if locus is pleiotropic
      // even if all have same variance and _mutationVarianceIsLocusSpecific = false bcse PD varies among loci
      for(unsigned int loc = 0; loc < _num_locus; loc++){

        pleio_deg = _locus_table[loc][1];

        if(pleio_deg > 1) {
          //set the M-matrix for all pleiotropic loci, even though it is not used when PD == 2
          //setting the mutation matrix
          _gsl_mutation_matrix[loc] = set_gsl_mutation_matrix_from_sigma(loc , pleio_deg);

          set_mutation_matrix_decomposition(loc, pleio_deg);


#ifdef _DEBUG_
          cout << "_gsl_mutation_matrix for locus " << loc+1 << " \n";
          for(unsigned int i=0; i<pleio_deg; ++i){
            for(unsigned int j=0; j<pleio_deg; ++j){
              cout << gsl_matrix_get(_gsl_mutation_matrix[loc],i,j) << " | ";
            }
            cout << endl;
          }
#endif

        } // END if PD > 1
      } // END for locus
    } // END if get_parameter("quanti_mutation_matrix")->isSet()
  } // END if(get_parameter("quanti_mutation_variance")->isSet())



  if(get_parameter("quanti_mutation_matrix")->isSet()) {

    vector< vector<double> > _mut_matrix;

    if(!readMatrixFromQuantiMutationMatrix(_mut_matrix)) return false;

    // we will store sigma in case some loci have PD = 1 or PD = 2
    _mutation_sigma.reset(_num_locus, _num_traits);

    // checking that _mutation_correlation has been set:
    if(_mutation_correlation.ncols() != _num_locus) _mutation_correlation.reset(1,_num_locus);

    int numVarInRow;
    int numRows = _mut_matrix.size();
    int numCovariance;
    int loc_pos;

    // set the mutation matrix for each locus separately
    for(unsigned int loc = 0; loc < _num_locus; loc++){

      pleio_deg = _locus_table[loc][1];

      loc_pos = loc % numRows; //user may pass only one row that will be repeated for all loci

      numVarInRow = _mut_matrix[loc_pos].size();       // number of diagonal elements
      numCovariance = (pleio_deg - 1)*pleio_deg/2; // number of off-diagonal elements

      // we accept 1 value (same var on all traits, no covar), pleio_deg values, or pleio_deg +numCovariance values:
      if( numVarInRow > 1 && numVarInRow != (int)pleio_deg && numVarInRow != (numCovariance + (int)pleio_deg) ){
        return error("number of values (%i) for locus %i in \"quanti_mutation_matrix\" at row %i \
does not match with its pleiotropic degree of %i \n", numVarInRow, loc+1, loc_pos+1, pleio_deg);
      }

#ifdef _DEBUG_
      //    Print out mut_matrix for debugging purposes
      message("\nquant::input M-matrix for locus %i\n", loc_pos+1);
      for(unsigned int j=0; j<_mut_matrix[loc_pos].size(); ++j){
        message("%.3f | ",_mut_matrix[loc_pos][j]);
      }
      message("\n");
#endif

      // we build the varcov vector in case only a single variance was passed:
      vector<double> varcov(pleio_deg);

      for(unsigned int i = 0; i < pleio_deg; i++) { // first pleio_deg elements are the per-trait mut variance
        _mutation_sigma.set(loc, i, sqrt(_mut_matrix[loc_pos][ i%numVarInRow]) ); //recycle if single value passed
        varcov[i] = _mut_matrix[loc_pos][ i%numVarInRow];
      }
      //set the mutation matrix: we either pass a pleio_deg copied set of a single variance or the original M-matrix
      _gsl_mutation_matrix[loc] = set_gsl_mutation_matrix(pleio_deg, (numVarInRow == 1 ? varcov : _mut_matrix[loc_pos] ) );

      set_mutation_matrix_decomposition(loc, pleio_deg);

      if(pleio_deg == 2) {  // special case for bivariate Gaussian models
        _mutation_correlation.set(0, loc, gsl_matrix_get(_gsl_mutation_matrix[loc],0,1) / _mutation_sigma.get(loc,0) / _mutation_sigma.get(loc,1));
      }

#ifdef _DEBUG_
      message("quant::GSL M-matrix for locus %i\n", loc+1);
      for(unsigned int i=0; i<pleio_deg; ++i){
        for(unsigned int j=0; j<pleio_deg; ++j){
          message("%.3f | ",gsl_matrix_get(_gsl_mutation_matrix[loc],i,j));
        }
        message("\n");
      }
#endif


#ifdef _DEBUG_
      message("-- Mutation matrix for locus %i with PD=%i:\n", loc+1, pleio_deg);
      //  _mutation_matrix[loc].show_up();
      message("-- MMatrix decomposition:\n");
      for(unsigned int i = 0; i < pleio_deg; i++)
        message("%.3f ", gsl_vector_get(_eval[loc],i));
      cout<<endl;
      if(_num_traits == 2)
        message("-- mutation correlation: %f\n", _mutation_correlation.get(0,loc) ) ;
#endif

    } //END for locus

  } // END if(get_parameter("quanti_mutation_matrix")->isSet())
  else if(!get_parameter("quanti_mutation_variance")->isSet()) {
    return error("\"quanti_mutation_matrix\" or \"quanti_mutation_variance\" must be specified!\n");
  }

//  cout << "TProtoQuanti::setContinuousMutationModel_var_pleio::end\n";
  return true;
}
//---------------------------------------------------------------------------------------------
// setContinuousMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setContinuousMutationModel_no_pleio ()
{
  //setting the mutation variance matrix

  if(get_parameter("quanti_mutation_variance")->isSet()) {

    if(get_parameter("quanti_mutation_matrix")->isSet()) {

      warning("both \"quanti_mutation_variance\" and \"quanti_mutation_matrix\" are set, not using the matrix in the non-pleiotropic case!\n");

    }
      // the variance are passed as single values because they apply to all traits equally
      // the sqrt-variance(s) are stored in _mutation_sigma, can be locus-specific
#ifdef _DEBUG_
    message("quant::setting mutation variance (param is set).\n");
#endif

      if(!setMutationSigmaFromQuantiMutationVariance_no_pleio()) return false;

      //check if variance are locus-specific
      _mutationVarianceIsLocusSpecific = (_mutation_sigma.nrows() > 1);

  } //_end_ if quanti_mutation_variance is set

  else if(get_parameter("quanti_mutation_matrix")->isSet()) {

    return error("quant::parameter \"quanti_mutation_matrix\" is not used under non-pleiotropic model, use \"quanti_mutation_variance\" instead.\n");

  } // END if(get_parameter("quanti_mutation_matrix")->isSet())
  else if(!get_parameter("quanti_mutation_variance")->isSet()) {
    return error("\"quanti_mutation_variance\" must be specified for the non-pleiotropic model of quantitative loci!\n");
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// setMutationCorrelation
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationCorrelation ()
{
  //---------------------------------------------------------------------------------------
  // MUTATIONAL CORRELATION

  //  temporary TMatrix for parameters read-in
  TMatrix tmp_mat;

  _mutation_correlation.reset(1, _num_locus); // sets all elements to 0

  if(get_parameter("quanti_mutation_correlation")->isSet()) {

    if( get_parameter("quanti_mutation_matrix")->isSet() ){

      warning("\"quanti_mutation_correlation\" and \"quanti_mutation_matrix\" are set, we only use the mutation matrix. \"quanti_mutation_correlation\" is ignored.");

    } else if (_num_traits == 1) {

      warning("\"quanti_mutation_correlation\" is set but only one trait is modeled. Parameter is ignored.");

    } else {

      if(get_parameter("quanti_mutation_correlation")->isMatrix()) {

        get_parameter("quanti_mutation_correlation")->getMatrix(&tmp_mat);

        if(tmp_mat.nrows() > 1)
          return error("\"quanti_mutation_correlation\" must be an array with one row. The matrix has %i rows.\n", tmp_mat.nrows());

        if(tmp_mat.ncols() > _num_locus)
          return error("\"quanti_mutation_correlation\" accepts an array with as many values as the number of loci. \
The array has %i values.\n", tmp_mat.ncols());

        if(tmp_mat.ncols() < _num_locus)
          warning("\"quanti_mutation_correlation\" received an array with less values (%i) than the number of loci (%i). \
The values will be recycled among loci.", tmp_mat.ncols(), _num_locus);

        _mutation_correlation.copy_recycle(tmp_mat);

      } else { // not a matrix but a single value

        double val = get_parameter_value("quanti_mutation_correlation");

        if(val < -1.0 || val > 1.0)
          return error("quant::value assigned to \"quanti_mutation_correlation\" must be within [-1, 1].\n");

        _mutation_correlation.assign( val );

      }

    }
  } // _end_ if param->isSet()

  return true;
}
// ----------------------------------------------------------------------------------------
// setMutationSigmaFromQuantiMutationVariance
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationSigmaFromQuantiMutationVariance ()
{

  message("quant::found \"quanti_mutation_variance\" in input, checking dimensionality: ");

  if(get_parameter("quanti_mutation_variance")->isMatrix()) {

#ifdef _DEBUG_
    message("\nquant::found locus-specific mutation variance (param is matrix).\n");
#endif

    TMatrix tmp;

    get_parameter("quanti_mutation_variance")->getMatrix(&tmp);

    message("%i x %i\n",tmp.nrows(), tmp.ncols());

    if(tmp.nrows() > 1) {
      error("\"quanti_mutation_variance\" must be an array with a single row and as many columns as the number of loci.\
The matrix passed has %i rows.\n", tmp.nrows());

      error("Note: use \"quanti_mutation_matrix\" to specify different variance-covariance parameters for different traits\n");
      return false;
    }

    if(tmp.ncols() > _num_locus)
      return error("\"quanti_mutation_variance\" accepts an array with max. as many values as the number of loci. \
The array has %i columns.\n", tmp.ncols());

    if(tmp.ncols() < _num_locus)
      warning("\"quanti_mutation_variance\" received an array with less values (%i) than the number of loci (%i). \
The values will be recycled among loci.\n", tmp.ncols(), _num_locus);

    // using an array means that the mutation effect size is different among loci
    // we do not look at locus-specific pleiotropy here, but set the matrix to the maximum pleiotropic degree = num traits

    _mutation_sigma.reset(_num_locus, _num_traits);

    message("quant::setting locus-specific mutation variance\n");

    // copy the values for each locus to all traits equally
    for(unsigned int i = 0; i < _num_locus; ++i) {

      if(tmp.get(0, i % tmp.ncols()) < 0)
        return error("quant::values assigned to \"quanti_mutation_variance\" must by > 0.\n");

      _mutation_sigma.set_row(i, sqrt( tmp.get(0, i % tmp.ncols()) ) );
    }

  } else { // not a matrix but a single value, the matrix has a single row

    message("1 x 1\nquant::setting equal mutation variance on all traits and for all loci\n");

    if(get_parameter_value("quanti_mutation_variance") < 0)
      return error("quant::value assigned to \"quanti_mutation_variance\" must by > 0.\n");

    _mutation_sigma.reset(1, _num_traits, sqrt( get_parameter_value("quanti_mutation_variance") ));

  }

#ifdef _DEBUG_
  message("quant::mutation sigma matrix:\n");
  _mutation_sigma.show_up();
#endif

  return true;
}
// ----------------------------------------------------------------------------------------
// setMutationSigmaFromQuantiMutationVariance
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationSigmaFromQuantiMutationVariance_no_pleio ()
{
  message("quant::found \"quanti_mutation_variance\" in input, checking dimensionality for non-pleiotropic loci: ");

  if(get_parameter("quanti_mutation_variance")->isMatrix()) {

    TMatrix tmp;

    get_parameter("quanti_mutation_variance")->getMatrix(&tmp);

    message("%i x %i\n",tmp.nrows(), tmp.ncols());

    if(tmp.nrows() > _num_traits)
      return error("\"quanti_mutation_variance\" has more rows than the number of traits for non-pleiotropic loci. Ignoring extra rows.\n", tmp.nrows());

    if(tmp.ncols() > _num_locus)
      return error("\"quanti_mutation_variance\" has more columns than the number of loci. The matrix has %i columns.\n", tmp.ncols());

    if(tmp.ncols() < _num_locus || tmp.nrows() < _num_traits)
      message("quant::\"quanti_mutation_variance\" received less values than expected from the number of loci or traits. \
The values will be recycled among loci and traits.\n");

    // using an array means the mutation effect size is different among loci
    // we do not look at locus-specific pleiotropy here, but set the matrix to the maximum pleiotropic degree = num traits

    message("quant::setting locus-specific mutation variance for non-pleiotropic loci\n");

    _mutation_sigma.reset(_num_locus, 1); //each locus is affecting one trait only

    TMatrix expanded_mat(_num_traits, _num_locus);

    // copy elements at the right place when provided as trait-specific variance per block of loci, for instance.
    expanded_mat.copy_recycle(tmp);

    // copy trait-specific variances into the mutation sigma matrix first column
    for(unsigned int i = 0; i < _num_traits; ++i) {
      for(unsigned int j = 0, pos =  _trait_table[i][0]; j < _trait_table[i].size(); ++j, ++pos){

        if(expanded_mat.get(i,pos) < 0)
          return error("quant::values assigned to \"quanti_mutation_variance\" must by > 0.\n");

        _mutation_sigma.set(pos, 0, sqrt(expanded_mat.get(i,pos)));
      }
    }

  } else { // not a matrix but a single value, the matrix has a single row

    message("1 x 1\nquant::setting equal mutation variance across all quantitative loci\n");

    if(get_parameter_value("quanti_mutation_variance") < 0)
      return error("quant::value assigned to \"quanti_mutation_variance\" must by > 0.\n");

    _mutation_sigma.reset(1, 1, sqrt( get_parameter_value("quanti_mutation_variance") ));

  }

#ifdef _DEBUG_
  message("quant::mutation sigma matrix:\n");
  _mutation_sigma.show_up();
#endif

  return true;
}
// ----------------------------------------------------------------------------------------
// readMatrixFromQuantiMutationMatrix
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::readMatrixFromQuantiMutationMatrix  (vector<vector<double>>& varmat)
{
  message("quant::found \"quanti_mutation_matrix\" in input, analyzing the matrix for pleiotropic loci\n");

  get_parameter("quanti_mutation_matrix")->getVariableMatrix(&varmat);

  // check dimensionality of the matrix: ------------------------------------------------
  size_t numRows = varmat.size();
  size_t numEl;
  size_t maxNumEl = varmat[0].size(); //number of elements in the first row, as a start
  bool rowsAreDifferent = false;

  int numCovariance = (_num_traits - 1)*_num_traits/2; // number of off-diagonal elements

  for(size_t i = 0; i < numRows; ++i) {

    numEl = varmat[i].size();

    if(_pleio_type == 1) {  //full pleio
      if( numEl != _num_traits && numEl != numCovariance + _num_traits) {
        return error("number of values in \"quanti_mutation_matrix\" at row %i \
does not match with the pleiotropic degree of %i. Rows must contain either %i or %i variance-covariance values.\n",
i+1, _num_traits, _num_traits, _num_traits + numCovariance);
      }
    }

    if(maxNumEl != numEl) rowsAreDifferent = true;

    maxNumEl = max(numEl, maxNumEl);

  }

  // assess if locus-specific matrices have been provided:
  if(numRows == _num_traits && maxNumEl == _num_traits && !rowsAreDifferent) {

    if(_pleio_type == 1)
      message("quant::\"quanti_mutation_matrix\" is a single square, num. traits x num. traits matrix. It will be used for all loci equally.\n");

    if(_pleio_type == 2)
      warning("\"quanti_mutation_matrix\" is a single square, num. traits x num. traits matrix but loci have variable pleiotropy. \
The matrix will be interpreted as a set of locus-specific mutation matrices.");

    _mutationVarianceIsLocusSpecific = false;

  } else {

    message("quant::\"quanti_mutation_matrix\" is not a square, num. traits x num. traits matrix. Rows will be treated as locus-specific mutation matrices.");

    if( numRows > _num_locus )
      return error("\"quanti_mutation_matrix\" has too many rows, it must be a matrix with max num. rows = \"quanti_loci\" or \"quanti_traits\" \n");

    _mutationVarianceIsLocusSpecific = true;
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// allocate_gsl_mutation_matrix_space
// ----------------------------------------------------------------------------------------
void TProtoQuanti::allocate_gsl_mutation_matrix_space (unsigned int num_loc)
{
  _eval = new gsl_vector* [num_loc];
  _evect = new gsl_matrix* [num_loc];
  _effects_multivar = new gsl_vector* [num_loc];;
  _ws = new gsl_vector* [num_loc];
  _gsl_mutation_matrix = new gsl_matrix* [num_loc];

  // initializing pointers
  for(unsigned int i = 0; i < num_loc; ++i) {
    _eval[i] = NULL;
    _evect[i] = NULL;
    _effects_multivar[i] = NULL;
    _ws[i] = NULL;
    _gsl_mutation_matrix[i] = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// deallocate_gsl_mutation_matrix_space: this function has to be called before re-setting _num_locus for a new simulation
// ----------------------------------------------------------------------------------------
void TProtoQuanti::deallocate_gsl_mutation_matrix_space()
{

  unsigned int SIZE = 1;

  if(_mutationVarianceIsLocusSpecific) // this should represent the state of the simulation which did the allocation
    SIZE = _num_locus;

  if(_gsl_mutation_matrix){

    for(unsigned int i = 0; i < SIZE; ++i)
      if(_gsl_mutation_matrix[i]) gsl_matrix_free(_gsl_mutation_matrix[i]);

    delete [] _gsl_mutation_matrix;
    _gsl_mutation_matrix = NULL;
  }

  if(_evect) {
    for(unsigned int i = 0; i < SIZE; ++i)
      if(_evect[i]) gsl_matrix_free(_evect[i]);
    delete [] _evect;
    _evect = NULL;
  }

  if(_eval){
    for(unsigned int i = 0; i < SIZE; ++i)
      if(_eval[i]) gsl_vector_free(_eval[i]);
    delete [] _eval;
    _eval = NULL;
  }

  if(_effects_multivar) {
    for(unsigned int i = 0; i < SIZE; ++i)
      if(_effects_multivar[i]) gsl_vector_free(_effects_multivar[i]);
    delete [] _effects_multivar;
    _effects_multivar = NULL;
  }

  if(_ws) {
    for(unsigned int i = 0; i < SIZE; ++i)
      if(_ws[i]) gsl_vector_free(_ws[i]);
    delete [] _ws;
    _ws = NULL;
  }

}
// ----------------------------------------------------------------------------------------
// set_gsl_mutation_matrix
// ----------------------------------------------------------------------------------------
gsl_matrix* TProtoQuanti::set_gsl_mutation_matrix (unsigned int pleio_deg, const vector<double>& varcov)
{
  // varcov must be a one-line matrix
  unsigned int numCovariance = (pleio_deg - 1)*pleio_deg/2; // number of off-diagonal elements
  unsigned int cov_pos = pleio_deg; //first covariance term in the array
  size_t numEl = varcov.size(); //dimension check has been done already

  gsl_matrix* mat = gsl_matrix_alloc(pleio_deg, pleio_deg);

  for(unsigned int i = 0; i < pleio_deg; ++i){

    //set the diagonal = variances, we know they are the first pleio_deg elements in the matrix
    gsl_matrix_set(mat,i,i,varcov[i]);

    if (numEl == numCovariance + pleio_deg ) { // covariance values also provided, set the off-diagonal

      //setting covariance given in input as: e.g. {{v1,v2,v3,cov12,cov13,cov23}} with pleio_deg = 3
      for(unsigned long int j = i+1; j < pleio_deg && cov_pos < numEl; ++j){
        gsl_matrix_set(mat,i,j,varcov[cov_pos]);
        gsl_matrix_set(mat,j,i,varcov[cov_pos++]); // the matrix is symmetrical
      }

    } else {
      // no covariance provided in input, set off-diagonal to zero
      for(unsigned long int j = i+1; j < pleio_deg ; ++j){
        gsl_matrix_set(mat,i,j,0);
        gsl_matrix_set(mat,j,i,0); // the matrix is symmetrical
      }

    }
  }

  return mat;
}
// ----------------------------------------------------------------------------------------
// set_gsl_mutation_matrix_from_sigma
// ----------------------------------------------------------------------------------------
gsl_matrix* TProtoQuanti::set_gsl_mutation_matrix_from_sigma (unsigned int loc, unsigned int pleio_deg)
{
  // variance are identical across traits (in a row of _mutation_sigma) at this stage (mutation_matrix not set in input)

  unsigned int numCov = (pleio_deg-1)*pleio_deg / 2;

  vector<double> varcov(pleio_deg + numCov);

  // fill in the varcov array as a one-line matrix {{var1, var2, ..., covar12, covar13, ...}}

  // must be carefull as the mutation_sigma matrix may have only one row if variances are not locus specific
  // check for locus specificity:
  unsigned int pos = (_mutationVarianceIsLocusSpecific ? loc : 0);

  unsigned int cov_pos = pleio_deg; //starting place where covariance are recorded, after the variances

  for(unsigned int i = 0; i < pleio_deg; ++i) {
    varcov[i] = _mutation_sigma.get(pos, i)*_mutation_sigma.get(pos, i);

    for(unsigned int j = i; j < pleio_deg - 1 && cov_pos < (pleio_deg + numCov); ++j)
      varcov[cov_pos++] = _mutation_correlation.get(0, loc) * _mutation_sigma.get(pos, i)*_mutation_sigma.get(pos, j+1);
  }

#ifdef _DEBUG_
  message("quanti:: Locus %i\n--setting mutation matrix from mutation variance and correlation\n", loc+1);
  message("-- one-line reduced matrix:\n");
  for(unsigned int i = 0; i < varcov.size(); ++i)
    message("%.3f ",varcov[i]);
  message("\n");
#endif

  return set_gsl_mutation_matrix(pleio_deg, varcov);
}
// ----------------------------------------------------------------------------------------
// set_mutation_matrix_decomposition
// ----------------------------------------------------------------------------------------
void TProtoQuanti::set_mutation_matrix_decomposition(unsigned int loc, unsigned int pleio_deg)
{
  _evect[loc] = gsl_matrix_alloc(pleio_deg, pleio_deg);
  _eval[loc] = gsl_vector_alloc(pleio_deg);
  _effects_multivar[loc] = gsl_vector_alloc(pleio_deg);
  _ws[loc] = gsl_vector_alloc(pleio_deg);

  gsl_matrix *E = gsl_matrix_alloc(pleio_deg, pleio_deg);
  gsl_matrix_memcpy(E,_gsl_mutation_matrix[loc]);
  gsl_eigen_symmv_workspace * w = gsl_eigen_symmv_alloc (pleio_deg);
  gsl_eigen_symmv (E, _eval[loc], _evect[loc], w);
  gsl_eigen_symmv_free (w);
  gsl_matrix_free(E);

 #ifdef _DEBUG_
   message("-- Mutation matrix eigenvalues:\n");
   for(unsigned int i = 0; i < pleio_deg; i++)
     cout<<gsl_vector_get(_eval[loc],i)<<" ";
   cout<<endl;
 #endif

   double eval;
   //take square root of eigenvalues, will be used in Gaussian as stdev
   for(unsigned int i = 0; i < pleio_deg; i++) {
     eval = gsl_vector_get(_eval[loc],i);
     eval = (eval < 0.000001 ? 0 : eval);
     gsl_vector_set( _eval[loc], i, sqrt(eval) );
   }

 #ifdef _DEBUG_
   // DEBUG OUTPUT ------------------------------------------------------
   cout << "_gsl_mutation_matrix eigen values (sqrt-ed): ";
   for(unsigned int i = 0; i < pleio_deg; i++)
     cout<<gsl_vector_get(_eval[loc],i)<<" ";
   cout << "\n_gsl_mutation_matrix eigen vectors: \n";
   for(unsigned int i = 0; i < pleio_deg; i++){
     for(unsigned int j = 0; j < pleio_deg; j++){
       cout<<gsl_matrix_get(_evect[loc],i,j)<<" | ";
     }
     cout<<endl;
   }
 #endif

}// ----------------------------------------------------------------------------------------
// setDominanceParameters
// -----------------------------------------------------------------------------------------
bool TProtoQuanti::setDominanceParameters ()
{
  TMatrix tmp_mat;

#ifdef _DEBUG_
  message("quant::setting dominance parameters\n");
#endif

   if(get_parameter("quanti_dominance_model")->isSet())
   {


     _dominance_model = get_parameter_value("quanti_dominance_model") + 1; // internally, model 0 = no dominance
     // note that the bounds for the model values are set and checked by construction of the parameters

     // check and set the dominance effects, either explicitly from input or from the mean and sd provided above
     if( !get_parameter("quanti_dominance_mean")->isSet() )
     {

       return error("the dominance at QTLs needs to be set with \"quanti_dominance_mean\"\n");

     } else {
       //// set dominance effects at random -----------------------------------------------

       // one row per trait, one column per locus; trait x locus matrix
       _dominance_effects.reset(_num_traits, _num_locus);

       if(get_parameter("quanti_dominance_mean")->isMatrix())
       {

         get_parameter("quanti_dominance_mean")->getMatrix(&tmp_mat);

        _dominance_effects.copy_recycle(tmp_mat);

      }
      else {
        _dominance_effects.assign( get_parameter_value("quanti_dominance_mean") );
      }

      // variance of the dominance effect across QTLs
      if( !get_parameter("quanti_dominance_sd")->isSet() )
      {

        _dominance_sd.reset(1, 1, 0.0); //set to 0 by default.

        _dominance_is_constant = true;

      } else { // sd parameter is set

        // one row per trait, one column per locus; trait x locus matrix
        _dominance_sd.reset(_num_traits, _num_locus);

        _dominance_is_constant = false;

        if(get_parameter("quanti_dominance_sd")->isMatrix())
        {
          get_parameter("quanti_dominance_sd")->getMatrix(&tmp_mat);

          _dominance_sd.copy_recycle(tmp_mat);

        }
        else {

          double sd = get_parameter_value("quanti_dominance_sd");

          if(sd == 0.0) _dominance_is_constant = true;

          _dominance_sd.assign( sd );
        }
      }

      if( !_dominance_is_constant) { // add a gaussian deviate
        for(unsigned int i = 0; i < _num_traits; ++i)
          for(unsigned int j = 0; j < _num_locus; ++j)
            _dominance_effects.plus(i, j, RAND::Gaussian(_dominance_sd.get(i, j)));
      }

    } // end random dominance setting
  }
  else { //no model specified in input

    _dominance_model = 0;
    _dominance_sd.reset();
    _dominance_effects.reset(); //empty it when no dominance required

    if(get_parameter("quanti_dominance_mean")->isSet())
      return error("the mean dominance effect at QTLs is set but the dominance model is missing (\"quanti_dominance_model\")\n");

    if(get_parameter("quanti_dominance_sd")->isSet())
      return error("the stdev of dominance effects across QTLs is set but the dominance model is missing (\"quanti_dominance_model\")\n");

  }


#ifdef _DEBUG_
  message("quant::dominance model set to \"%s\"\n", (_dominance_model == 0 ? " no" : _dominance_model == 1 ? "0-h" : "1-k"));
  if(_dominance_model) {

    message("quant::dominance coefficients (trait x locus table, 20 first loci):\n");
    for(unsigned int i = 0; i < _dominance_effects.nrows(); ++i)
      for(unsigned int j = 0; j < _dominance_effects.ncols() && j < 20; ++j)
        message("%.3f ", _dominance_effects.get(i,j));
  }
  message("\n");
#endif

  return true;
}

// ----------------------------------------------------------------------------------------
// set_eVarianceSD
// ----------------------------------------------------------------------------------------
void TProtoQuanti::set_eVarianceSD (unsigned int trait, double SD)
{
  if(_eVariance.size() < trait + 1) //trait is expected as the element index
    _eVariance.push_back(SD);
  else
    _eVariance[trait] = SD;
}
// ----------------------------------------------------------------------------------------
// getMutationEffectMultivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectMultivariateGaussian (unsigned int loc)
{
  // assert we are using the correct mutation environment
  assert(get_locus_PD(loc) == _effects_multivar[0]->size);

  RAND::MultivariateGaussian(_eval[0], _evect[0], _ws[0], _effects_multivar[0]);

  return _effects_multivar[0]->data;
}
// ----------------------------------------------------------------------------------------
// getMutationEffectMultivariateGaussianLocSpec
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectMultivariateGaussianLocSpec (unsigned int loc)
{
  // assert we are using the correct mutation environment
  assert(get_locus_PD(loc) == _effects_multivar[loc]->size);

  RAND::MultivariateGaussian(_eval[loc], _evect[loc], _ws[loc], _effects_multivar[loc]);

  return _effects_multivar[loc]->data;
}
// ----------------------------------------------------------------------------------------
// getMutationEffectBivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectBivariateGaussian   (unsigned int loc)
{
  //no need to assert() as we are using a different set of containers and read from mutation_sigma directly
  RAND::BivariateGaussian(_mutation_sigma.get(0,0), _mutation_sigma.get(0,1), _mutation_correlation.get(0,0),
      &_effects_bivar[0], &_effects_bivar[1]);
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectBivariateGaussianLocSpec
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectBivariateGaussianLocSpec   (unsigned int loc)
{
  RAND::BivariateGaussian(_mutation_sigma.get(loc,0), _mutation_sigma.get(loc,1), _mutation_correlation.get(0,loc),
      &_effects_bivar[0], &_effects_bivar[1]);
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectUnivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectUnivariateGaussian   (unsigned int loc)
{
  _effects_bivar[0] = RAND::Gaussian(_mutation_sigma.get(0,0));
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectUnivariateGaussianLocSpec
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectUnivariateGaussianLocSpec   (unsigned int loc)
{
  _effects_bivar[0] = RAND::Gaussian(_mutation_sigma.get(loc,0));
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectUnivariateDiallelic
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectUnivariateDiallelic   (unsigned int loc)
{
  _effects_bivar[0] = _allele_value.get(loc, RAND::RandBool());
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectBivariateDiallelic
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectBivariateDiallelic   (unsigned int loc)
{
  bool pos = RAND::RandBool();
  _effects_bivar[0] = _allele_value.get(loc, pos);
  _effects_bivar[1] = _allele_value.get(loc, (RAND::Uniform() < _mutation_correlation.get(0,0) ?
      pos : RAND::RandBool()) );
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// get_allele_position
// ----------------------------------------------------------------------------------------
int TProtoQuanti::get_allele_position (const unsigned int locus, const unsigned int trait)
{
  // not assured that the locus is affecting that trait, first check
  if(std::any_of(_trait_locus_table[trait].cbegin(), _trait_locus_table[trait].cend(),
      [locus](unsigned int i){return (i == locus);})) {

    // we have to find where the locus sits in the table
    vector<unsigned int>::const_iterator I = find(_trait_locus_table[trait].cbegin(), _trait_locus_table[trait].cend(),
        locus);
    // find index of pointer
    unsigned int pos = I - _trait_locus_table[trait].cbegin();

    return _trait_table[trait][pos];
  }
  return -1;
}
// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
double TProtoQuanti::get_allele_value (const TTQuanti* ind, const unsigned int allele, const unsigned int locus, const unsigned int trait)
{
  assert(allele < 2); // can be 0 or 1 only

  int pos = get_allele_position(locus, trait);

  if(pos > -1)
    return ind->get_allele_value(pos, allele);
  else
    return error("TProtoQuanti::get_allele_value::wrong allele position at locus %i for trait %i\n", locus, trait);
}
// ----------------------------------------------------------------------------------------
// set_init_values
// ----------------------------------------------------------------------------------------
void TProtoQuanti::set_init_values (const double *values, unsigned int nval)
{
  assert(nval == _num_traits);

  if(!_init_value) _init_value = new double[_num_traits]; //potential for memory leak!! @TODO remove allocation of _init_value

  for(unsigned int i = 0; i < nval; ++i)
    _init_value[i] = values[i];
}
// ----------------------------------------------------------------------------------------
// set_trait_value_VE
// ----------------------------------------------------------------------------------------
inline double TProtoQuanti::set_trait_value_VE (const TTQuanti* ind, const unsigned int trait)
{
  return set_trait_value_noVE(ind, trait) + RAND::Gaussian( _eVariance[trait] );
}
// ----------------------------------------------------------------------------------------
// set_trait_value_noVE
// ----------------------------------------------------------------------------------------
inline double TProtoQuanti::set_trait_value_noVE (const TTQuanti* ind, const unsigned int trait)
{
  return (this->*_set_genotype_func_ptr)(ind, trait);
}
// ----------------------------------------------------------------------------------------
// set_genotype_value_additive
// ----------------------------------------------------------------------------------------
double TProtoQuanti::set_genotype_value_additive (const TTQuanti* ind, const unsigned int trait)
{
  return ind->get_additive_genotype(trait);
}
// ----------------------------------------------------------------------------------------
// set_genotype_value_dominance
// ----------------------------------------------------------------------------------------
double TProtoQuanti::set_genotype_value_dominance (const TTQuanti* ind, const unsigned int trait)
{
  return ind->get_dominant_genotype(trait);
}
// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TProtoQuanti::get_genotype_with_dominance (const double a1, const double a2,
    const unsigned int locus, const unsigned int trait)
{
  return (this->*_getGenotypeWithDominance)( a1 , a2, get_dominance(locus, trait));
}
// ----------------------------------------------------------------------------------------
// get_genotype_dominance_h
// ----------------------------------------------------------------------------------------
/* From quantiNEMO v2.0 (c) 2018
 * G = 2*[(1-h)*a1 + h*a2]       // a1 < a2
 * h < 0:   underdominant
 * h = 0:   the smaller allele (a1) is dominant
 * h = 0.5: purely additive
 * h = 1:   the bigger allele (a2) is dominant
 * h > 1:   overdominance
 */
inline double TProtoQuanti::get_genotype_dominance_h(double a1, double a2, double h)
{
  if(a1<a2) return 2*((1-h)*a1 + h*a2);
  return 2*((1-h)*a2 + h*a1);
}
// ----------------------------------------------------------------------------------------
// get_genotype_dominance_k
// ----------------------------------------------------------------------------------------

/* From quantiNEMO v2.0 (c) 2018
 * G = a1 + a2 + k(a2-a1)       // a1 < a2
 * k < -1:  underdominant
 * k = -1:  the smaller allele (a1) is dominant
 * k = 0:   purely additive
 * k = 1:   the bigger allele (a2) is dominant
 * k > 1:   overdominance
 */
inline double TProtoQuanti::get_genotype_dominance_k(double a1, double a2, double k)
{
  return a1 + a2 + k*abs(a2-a1);
}
// ----------------------------------------------------------------------------------------
// get_trait_mutation_variance
// ----------------------------------------------------------------------------------------
double TProtoQuanti::get_trait_mutation_variance(unsigned int trait)
{
  double Vm;

  if(_mutation_sigma.nrows() == 1) // same value for all loci
    Vm = 2 * _genomic_mutation_rate * _mutation_sigma.get(0, trait);
  else
    Vm = _mutation_sigma.colSum(trait) * _mutation_rate * 2;

  return Vm;
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit (sex_t SEX, TTQuanti* ind, const TTQuanti* parent)
{
  (this->*_inherit_fun_ptr)(SEX, ind, parent);
}
// ----------------------------------------------------------------------------------------
// inherit_low
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_low (sex_t SEX, TTQuanti* ind, const TTQuanti* parent)
{
  unsigned int prevLoc = 0, cEnd = 0;

  //the table containing the loci at which x-overs happen
  vector< pair<unsigned int, unsigned int> > recTable = _map.reduceJunctions(SEX, _mapIndex);


#ifdef _REC_DEBUG_
  //number of x-overs
  unsigned int nbRec = recTable.size();
  cout << "TProtoQuanti::inherit_low; nb Rec = "<<nbRec - 1<<endl;
  cout << "   --sex = "<<SEX<<"\n";
#endif

//  unsigned int num_copied = 0;

  vector< pair<unsigned int, unsigned int> >::const_iterator xover = recTable.begin();

  while(xover != recTable.end()) {

#ifdef _REC_DEBUG_
      cout<< "   copy seq from "<<prevLoc<<" to "<<xover->first
          <<" ("<<(xover->first - prevLoc)<<" loc) ("
          <<(xover->first - prevLoc)*_sizeofLocusType
          <<"B) on side "<<xover->second<<std::endl;
#endif

    ind->copy_sequence_block(SEX, xover->second, prevLoc, xover->first, parent);

    prevLoc = xover->first;

    xover++;
  }

  // c is the chromosome number
  // stride is the number of loci considered so-far, sum of chromosome loci
  // rec is the number of x-over done so-far
//  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {
//
//    //the copy of the chromosome with which with start
//    flipper = firstRecPos[c];
//
//    //number of loci to consider, including previous chromosomes
//    cEnd = cStart + _numLociPerChrmsm[c] ;
//
//    //last locus at which a x-over happened, will be first position on current chromosome
//    prevLoc = cStart;
//
//    num_copied = 0;
//
//#ifdef _REC_DEBUG_
//    cout<<"   --chrm "<<c<<", start="<<cStart<<", end="<<cEnd<<" (rec="<<rec<<"; rec pos = "<<recTable[rec]<<")"<<", side="<<firstRecPos[c]<<endl;
//#endif
//
//    // zip forward if x-over on previous chrm were past the last locus on previous chrm
//    // we need to catch up with position in the current chrm without changing the flipper
//    while(recTable[rec] == cStart) rec++;
//
//    // copy blocs of loci between x-over points on current chromosome
//    // skip x-over if locus is not on this chromosome but a latter one (junction pos > cEnd)
//    for(; recTable[rec] < cEnd && rec < nbRec; rec++) {
//
//      //skip recombination events that would lead to copying 0 byte because even num x-over at same locus
//      if(recTable[rec] == prevLoc){
//        //but switch side for next bloc to copy on this chromosome
//        //absolutely necessary to be in sync with other traits on the map
//        flipper = !flipper;
//        continue;
//      }
//
//
//#ifdef _REC_DEBUG_
//      cout<< "   ["<<rec<<"] copy seq from "<<prevLoc<<" to "<<recTable[rec]
//          <<" ("<<(recTable[rec] - prevLoc)<<" loc) ("<<(recTable[rec] - prevLoc)*_sizeofLocusType<<"B) on side "<<flipper<<std::endl;
//#endif
//
//      ind->copy_sequence_block(SEX, flipper, prevLoc, recTable[rec], parent);
//
//      num_copied += recTable[rec] - prevLoc;
//
//      //update the starting locus to the next recombination point
//      prevLoc = recTable[rec];
//
//      //switch side for next bloc to copy on this chromosome
//      flipper = !flipper;
//    }
//
//#ifdef _REC_DEBUG_
//    cout << "   --copy til end of chrmsm from "<<prevLoc<<" to "<<cEnd
//        <<" ("<<(cEnd - prevLoc)<<" loc) ("<<(cEnd - prevLoc)*_sizeofLocusType<<"B) on side "<<flipper<<endl;
//#endif
//
//    ind->copy_sequence_block(SEX, flipper, prevLoc, cEnd, parent);
//
//    num_copied += cEnd - prevLoc;
//
//    if(num_copied != _numLociPerChrmsm[c]) error("number of loci copied on chromosome %i is %i != %i\n",c, num_copied, _numLociPerChrmsm[c]);
//
//    cStart += _numLociPerChrmsm[c];
//  }

}
// ----------------------------------------------------------------------------------------
// inherit_low
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_free (sex_t SEX, TTQuanti* ind, const TTQuanti* parent)
{
//  assert(_all_chooser);

//  for(unsigned int i = 0; i < _num_locus; ++i)
//    _all_chooser[i] = RAND::RandBool();

  // copy the information for one locus at a time
  for(unsigned int i = 0; i < _num_locus; ++i)
//    ind->copy_sequence_block(SEX, _all_chooser[i], i, i+1, parent);
    ind->copy_sequence_1locus(SEX, RAND::RandBool(), i, parent);

  // note that more than one value may be copied at a time because of pleiotropy
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_free_full_pleio (sex_t SEX, double* seq, const double** parent)
//{
//  unsigned int bloc;
//
//  assert(_all_chooser);
//
//  for(unsigned int i = 0; i < _num_locus; ++i)
//    _all_chooser[i] = RAND::RandBool();
//
//  for(unsigned int i = 0; i < _num_locus; ++i) {
//
//    bloc = i*_num_traits;
//
//    memcpy(&seq[bloc], &parent[ _all_chooser[i] ][bloc], _locusByteSize);
//
//  }
//}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_free_var_pleio (sex_t SEX, double* seq, const double** parent)
//{
//  unsigned int bloc;
//
//  assert(_all_chooser);
//
//  for(unsigned int i = 0; i < _num_locus; ++i)
//    _all_chooser[i] = RAND::RandBool();
//
//  for(unsigned int i = 0; i < _num_locus; ++i) {
//
//    bloc = _locus_table[i][0];
//
//    memcpy(&seq[bloc], &parent[ _all_chooser[i] ][bloc], _locus_table[i][1]*_sizeofLocusType);
//  }
//}
//// ----------------------------------------------------------------------------------------
//// inherit
//// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_free_no_pleio (sex_t SEX, double* seq, const double** parent)
//{
//  for(unsigned int i = 0; i < _num_locus; ++i) {
//    seq[i] = parent[ RAND::RandBool() ][i];
//  }
//}
//// ----------------------------------------------------------------------------------------
//// inherit
//// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_low_full_pleio (sex_t SEX, double* seq, const double** parent)
//{
//  unsigned int prevLoc = 0, cEnd = 0, prev_bloc, cpy_bloc;
//  bool flipper;
//
//  //the table containing the loci at which x-overs happen
//  vector< unsigned int >& recTable = _map.getRecLoci(SEX, _mapIndex);
//
//  //the table containing which homologous chromosome copy we start with, for each chromosome
//  vector< bool > & firstRecPos = _map.getFirstRecPosition(SEX);
//
//  //number of x-overs
//  unsigned int nbRec = recTable.size();
//
//  //  cout << "TProtoQuanti::inherit; sex="<<SEX<<"; nb Rec = "<<nbRec;//<<endl;
//
//  // c is the chromosome number
//  // stride is the number of loci considered so-far, sum of chromosome loci
//  // rec is the number of x-over done so-far
//  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {
//
//    //the copy of the chromosome with which with start
//    flipper = firstRecPos[c];
//
//    //number of loci to consider, including previous chromosomes
//    cEnd = cStart + _numLociPerChrmsm[c];
//
//    //last locus at which a x-over happened, will be first position on current chromosome
//    prevLoc = cStart;
//
//    //    cout<<"chrm "<<c<<" side="<<firstRecPos[c]<<endl;
//
//    // copy blocs of loci between x-over points on current chromosome
//    // skip it if locus is not on this chromosome but a latter one
//    for(; recTable[rec] < cEnd && rec < nbRec; rec++) {
//
//      // start position of the bloc of values to copy (_num_traits values per locus)
//      prev_bloc = prevLoc * _num_traits;
//
//      // size of the bloc to copy in number of values in the sequence array
//      cpy_bloc = (recTable[rec] - prevLoc) * _num_traits;
//
//      //      cout<<"copy seq from "<<prevLoc<<"("<<prev_bloc<<") to "<<recTable[rec]
//      //      <<"("<<(recTable[rec] - prevLoc)<<" loc) ("<<cpy_bloc*_sizeofLocusType<<"B) side "<<flipper<<endl;
//      // copy the bloc of values
//      memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//      //update the starting locus to the next recombination point
//      prevLoc = recTable[rec];
//
//      //switch side for next bloc to copy on this chromosome
//      flipper = !flipper;
//    }
//
//    prev_bloc = prevLoc * _num_traits;
//
//    cpy_bloc = (cEnd - prevLoc) * _num_traits;
//
//    //    cout << "copy end of chrmsm from "<<prevLoc<<" to "<<chrm_bloc
//    //         <<"("<<(chrm_bloc - prevLoc)<<" loc) on side "<<flipper<<endl;
//
//    //copy what's left between the last x-over point and the end of the chrmsme
//    memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//    cStart += _numLociPerChrmsm[c];
//  }
//  //  cout<<" done"<<endl;
//}
//// ----------------------------------------------------------------------------------------
//// inherit
//// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_low_var_pleio (sex_t SEX, double* seq, const double** parent)
//{
////    cout << " TProtoQuanti::inherit_low_var_pleio\n";
//  unsigned int prevLoc = 0, cEnd = 0, prev_bloc, cpy_bloc;
//  bool flipper;
//
//  //the table containing the loci at which x-overs happen
//  vector< unsigned int >& recTable = _map.getRecLoci(SEX, _mapIndex);
//
//  //the table containing which homologous chromosome copy we start with, for each chromosome
//  vector< bool > & firstRecPos = _map.getFirstRecPosition(SEX);
//
//  //number of x-overs
//  unsigned int nbRec = recTable.size();
//
//  //  cout << "TProtoQuanti::inherit_var_pleio; sex="<<SEX<<"; nb Rec = "<<nbRec;//<<endl;
//
//  // c is the chromosome number
//  // stride is the number of loci considered so-far, sum of chromosome loci
//  // rec is the number of x-over done so-far
//  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {
//
//    //the copy of the chromosome with which with start
//    flipper = firstRecPos[c];
//
//    //number of loci copied so-far, including previous chromosomes
//    cEnd = cStart + _numLociPerChrmsm[c];
//
//    //last locus at which a x-over happened, will be first position on current chromosome
//    prevLoc = cStart;
//
//    //    cout<<"chrm "<<c<<" side="<<firstRecPos[c]<<endl;
//
//    // copy blocs of loci until x-over point (to the left of it) on current chromosome
//    // skip it if locus is not on this chromosome but a latter one
//    for(; recTable[rec] < cEnd && rec < nbRec; ++rec) {
//
//      // start position of the bloc of values to copy (_num_traits values per locus)
//      prev_bloc = _locus_table[prevLoc][0];
//
//      // size of the bloc to copy in number of allelic values
//      cpy_bloc = 0;
//      for (unsigned int i = prevLoc; i < recTable[rec]; ++i){
//        cpy_bloc += _locus_table[i][1];
//      }
//
//      // for each locus between current x-over and previous x-over sum their pleiotropic degrees
//      //      cout<<"copy seq from "<<prevLoc<<"("<<prev_bloc<<") to "<<recTable[rec]
//      //      <<"("<<(recTable[rec] - prevLoc)<<" loc) ("<<cpy_bloc*_sizeofLocusType<<"B) side "<<flipper<<endl;
//
//      memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//      //update the starting locus to the next recombination point
//      prevLoc = recTable[rec];
//
//      //switch side for next bloc to copy on this chromosome
//      flipper = !flipper;
//    }
//
//    prev_bloc = _locus_table[prevLoc][0]; // for non-universal pleiotropy
//
//    cpy_bloc = 0;
//    for (unsigned int i = prevLoc; i < cEnd; ++i){ // for non-universal pleiotropy
//      cpy_bloc += _locus_table[i][1];
//    }
//
//    // for each locus between prevLoc and end of chrmsm sum their pleiotropic degrees
//    //    cout << "copy end of chrmsm from "<<prevLoc<<" to "<<chrm_bloc
//    //         <<"("<<(chrm_bloc - prevLoc)<<" loc) on side "<<flipper<<endl;
//
//    //copy what's left between the last x-over point and the end of the chrmsme
//    memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//    cStart += _numLociPerChrmsm[c];
//  }
////  cout << " TProtoQuanti::inherit_low_var_pleio::end\n";
//}
//// ----------------------------------------------------------------------------------------
//// inherit
//// ----------------------------------------------------------------------------------------
//inline void TProtoQuanti::inherit_low_no_pleio (sex_t SEX, double* seq, const double** parent)
//{
//  unsigned int prevLoc = 0, cEnd = 0, prev_bloc, cpy_bloc;
//  bool flipper;
//
//  //the table containing the loci at which x-overs happen
//  vector< unsigned int >& recTable = _map.getRecLoci(SEX, _mapIndex);
//
//  //the table containing which homologous chromosome copy we start with, for each chromosome
//  vector< bool > & firstRecPos = _map.getFirstRecPosition(SEX);
//
//  //number of x-overs
//  unsigned int nbRec = recTable.size();
//
//  //  cout << "TProtoQuanti::inherit; sex="<<SEX<<"; nb Rec = "<<nbRec;//<<endl;
//
//  // c is the chromosome number
//  // stride is the number of loci considered so-far, sum of chromosome loci
//  // rec is the number of x-over done so-far
//  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {
//
//    //the copy of the chromosome with which with start
//    flipper = firstRecPos[c];
//
//    //number of loci to consider, including previous chromosomes
//    cEnd = cStart + _numLociPerChrmsm[c];
//
//    //last locus at which a x-over happened, will be first position on current chromosome
//    prevLoc = cStart;
//
//    //    cout<<"chrm "<<c<<" side="<<firstRecPos[c]<<endl;
//
//    // copy blocs of loci between x-over points on current chromosome
//    // skip it if locus is not on this chromosome but a latter one
//    for(; recTable[rec] < cEnd && rec < nbRec; rec++) {
//
//      // start position of the bloc of values to copy
//      prev_bloc = prevLoc;
//
//      // size of the bloc to copy in number of values in the sequence array
//      cpy_bloc = (recTable[rec] - prevLoc);
//
//      //      cout<<"copy seq from "<<prevLoc<<"("<<prev_bloc<<") to "<<recTable[rec]
//      //      <<"("<<(recTable[rec] - prevLoc)<<" loc) ("<<cpy_bloc*_sizeofLocusType<<"B) side "<<flipper<<endl;
//      // copy the bloc of values
//      memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//      //update the starting locus to the next recombination point
//      prevLoc = recTable[rec];
//
//      //switch side for next bloc to copy on this chromosome
//      flipper = !flipper;
//    }
//
//    prev_bloc = prevLoc;
//
//    cpy_bloc = (cEnd - prevLoc);
//
//    //    cout << "copy end of chrmsm from "<<prevLoc<<" to "<<chrm_bloc
//    //         <<"("<<(chrm_bloc - prevLoc)<<" loc) on side "<<flipper<<endl;
//
//    //copy what's left between the last x-over point and the end of the chrmsme
//    memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], cpy_bloc * _sizeofLocusType);
//
//    cStart += _numLociPerChrmsm[c];
//  }
//  //  cout<<" done"<<endl;
//}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate (TTQuanti* ind)
{
  (this->*_mutation_func_ptr)(ind);
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_nill (TTQuanti* ind)
{
  //nill
}
// ----------------------------------------------------------------------------------------
// mutate_no_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_no_pleio (TTQuanti* ind)
{
//  cout<<" TProtoQuanti::mutate_noHC_var_pleio\n";
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all;
  double *effects;

  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->*_getMutationValues)(mut_locus);

    ind->mutate_add( mut_locus, mut_all, effects[0]);

    NbMut--;
  }

//  cout<<" TProtoQuanti::mutate_noHC::end\n";
}
// ----------------------------------------------------------------------------------------
// mutate_full_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_full_pleio (TTQuanti* ind)
{
//  cout<<" TProtoQuanti::mutate_noHC_var_pleio\n";
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double *effects;

  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->*_getMutationValues)(mut_locus);

    pos = mut_locus*_num_traits;

    //cycle through all alleles at the mutated locus, depending on the PD of the locus
    for(unsigned int i = 0; i < _num_traits; ++i, ++pos) {
      ind->mutate_add( pos, mut_all, effects[i]);
    }

    NbMut--;
  }

//  cout<<" TProtoQuanti::mutate_noHC::end\n";
}
// ----------------------------------------------------------------------------------------
// mutate_var_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_var_pleio (TTQuanti* ind)
{
//  cout<<" TProtoQuanti::mutate_var_pleio\n";

  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double *effects;

  while(NbMut != 0) {

    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->* _getMutationValuesVarPleio[mut_locus])(mut_locus);

    pos = _locus_table[mut_locus][0];

    //cycle through all alleles at the mutated locus, depending on the PD of the locus
    for(unsigned int i = 0; i < _locus_table[mut_locus][1]; ++i, ++pos) {
      ind->mutate_add( pos, mut_all, effects[i]);
    }

    NbMut--;
  }

//  cout<<" TProtoQuanti::mutate_var_pleio::end\n";
}
// ----------------------------------------------------------------------------------------
// mutate_inplace_no_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_inplace_no_pleio (TTQuanti* ind)
{
//  cout<<" TProtoQuanti::mutate_inplace_full_pleio\n";
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all;
  double *effects;

  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->*_getMutationValues)(mut_locus);

    ind->mutate_inplace( mut_locus, mut_all, effects[0]);

    NbMut--;
  }

//  cout<<" TProtoQuanti::mutate_inplace_full_pleio::end\n";
}
// ----------------------------------------------------------------------------------------
// mutate_inplace_full_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_inplace_full_pleio (TTQuanti* ind)
{
//  cout<<" TProtoQuanti::mutate_inplace_full_pleio\n";
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double *effects;

  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->*_getMutationValues)(mut_locus);

    pos = mut_locus*_num_traits; //start location of the locus in the sequence

    //cycle through all alleles at the mutated locus, depending on the PD of the locus
    for(unsigned int i = 0; i < _num_traits; ++i, ++pos) {
      ind->mutate_inplace( pos, mut_all, effects[i]);
    }

    NbMut--;
  }

//  cout<<" TProtoQuanti::mutate_inplace_full_pleio::end\n";
}
// ----------------------------------------------------------------------------------------
// mutate_inplace_var_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_inplace_var_pleio (TTQuanti* ind)
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double *effects;

  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    effects = (this->*_getMutationValuesVarPleio[mut_locus])(mut_locus);

    pos = _locus_table[mut_locus][0];

    for(unsigned int i = 0; i < _locus_table[mut_locus][1]; ++i, ++pos){
      ind->mutate_inplace( pos, mut_all, effects[i]);
    }

    NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// mutate_diallelic_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_diallelic_pleio (TTQuanti* ind)
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  bool allele;

  while(NbMut != 0) {

    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool(); // which of the two copies is mutated

    pos = mut_locus*_num_traits; //where it stands in the sequence (full pleio)

    allele = !(ind->get_allele_bit(pos, mut_all));

    // flip the bit, mutate to the alt. allele
    ind->mutate_inplace( pos, mut_all, allele);

    // There cannot be more than two traits in this case, as set during startup
    // set second value:
    pos++;
    // The allele affecting the second trait may receive the same mutation depending on the
    // mutational correlation
    if(RAND::Uniform() < _mutation_correlation.get(0,0))
      ind->set_allele_bit(pos, mut_all, allele); // calling ind->mutate_add(pos,...) would be equivalent
    else
      ind->set_allele_bit(pos, mut_all, RAND::RandBool()); // may or may not flip the bit, avoids spurious correlation

    NbMut--;
  }

}
// ----------------------------------------------------------------------------------------
// mutate_diallelic_var_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_diallelic_var_pleio (TTQuanti* ind)
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;

  while(NbMut != 0) {

    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    pos = _locus_table[mut_locus][0];

    ind->mutate_inplace(pos, mut_all, 1); // value argument is ignored, flips the bit

    if(_locus_table[mut_locus][1] == 2) { // only degree of pleiotropy allowed

      pos++;

      if(RAND::Uniform() < _mutation_correlation.get(0,0))
        ind->set_allele_bit(pos, mut_all, ind->get_allele_bit(pos-1, mut_all));
      else
        ind->set_allele_bit(pos, mut_all, RAND::RandBool()); //avoids spurious correlations
    }

    NbMut--;
  }

}
// ----------------------------------------------------------------------------------------
// mutate_diallelic_no_pleio
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::mutate_diallelic_no_pleio (TTQuanti* ind)
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all;

  while(NbMut != 0) {

    mut_locus = RAND::Uniform(_num_locus);
    mut_all = RAND::RandBool();

    // here just flips the bit at the mutating allele, value argument is ignored
    ind->mutate_inplace( mut_locus, mut_all, 1);

    NbMut--;
  }

}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTQuanti* TProtoQuanti::hatch()
{
  TTQuanti* kid;

  if(_epistasis && _diallele_datatype == "bit")
    fatal("diallelic quantitative trait loci coded on bitstring are not implemented for the epistatic case.\n");

  if(_epistasis && _pleio_type == 2)
    fatal("quantitative trait loci with variable pleiotropy are not implemented for the epistatic case.\n");

  if(_pleio_type == 0) { //non-pleiotropic cases

    if(_allele_model <= 2) {

      if(_epistasis) {
        kid = new TTQuanti_diallelic_no_pleio_epistasis();
      }
      else if(_diallele_datatype == "byte") {
        kid = new TTQuanti_diallelic_no_pleio();
      } else {
        kid = new TTQuanti_diallelic_bitstring_no_pleio();
      }

    } else {

      if(_epistasis)
        kid = new TTQuanti_continuous_no_pleio_epistasis();
      else
        kid = new TTQuanti_continuous_no_pleio();
    }

  } else if (_pleio_type == 1) { //full-pleiotropic cases

    if(_allele_model <= 2) {

      if(_epistasis) {
        kid = new TTQuanti_diallelic_full_pleio_epistasis();
      }
      else if(_diallele_datatype == "byte") {
        kid = new TTQuanti_diallelic_full_pleio();
      } else {
        kid = new TTQuanti_diallelic_bitstring_full_pleio();
      }

    } else {

      if(_epistasis)
        kid = new TTQuanti_continuous_full_pleio_epistasis();
      else
        kid = new TTQuanti_continuous_full_pleio();
    }

  } else {  // variable pleiotropy cases

    if(_allele_model <= 2) {

      if(_diallele_datatype == "byte")
        kid = new TTQuanti_diallelic_var_pleio();
      else
        kid = new TTQuanti_diallelic_bitstring_var_pleio();

    } else {
      kid = new TTQuanti_continuous_var_pleio();
    }
  }

  kid->set_proto(this);

  return kid;
}
// ----------------------------------------------------------------------------------------
// loadFileServices
// ----------------------------------------------------------------------------------------
void TProtoQuanti::loadFileServices  (FileServices* loader)
{
  int logtime = 0;
  //writer
  if(get_parameter("quanti_output")->isSet()) {

    if(_writer == NULL) _writer = new TTQuantiFH(this);

    if(get_parameter("quanti_output")->getArg().find("snp_") != string::npos && get_allele_model() > 1 )
      fatal("trait quant::SNP genotypes can only be printed out for di-allelic quantitative loci\n");

    _writer->setOutputOption(get_parameter("quanti_output")->getArg());

    if(!get_parameter("quanti_logtime")->isSet())
      fatal("parameter \"quanti_logtime\" is missing!\n");

    Param* param = get_parameter("quanti_logtime");

    logtime = (param->isSet() ? (int)param->getValue() : 0);

    if(param->isMatrix()) {

      TMatrix temp;
      param->getMatrix(&temp);
      _writer->set_multi(true, true, 1, &temp, get_parameter("quanti_dir")->getArg());

    } else   //  rpl_per, gen_per, rpl_occ, gen_occ, rank (0), path, self-ref
      _writer->set(true, true, 1, logtime, 0, get_parameter("quanti_dir")->getArg(),this);

    loader->attach(_writer);

  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }

  //freq extractor
  if(get_parameter("quanti_freq_output")->isSet()) {

    if(get_allele_model() > 1) {

      error("option \"quanti_freq_output\" only works with di-allelic quantitative loci, ignoring option.\n");

    }else {

      if(_freqExtractor == NULL) _freqExtractor = new TTQFreqExtractor(this);

      _freqExtractor->resetTable();

      Param* param = get_parameter("quanti_freq_logtime");

      logtime = (param->isSet() ? (int)param->getValue() : 0);

      //save multiple generations in a single file:
      _freqExtractor->set(true, true, 1, logtime, 0, get_parameter("quanti_dir")->getArg(),this);

      loader->attach(_freqExtractor);
    }

  } else if(_freqExtractor != NULL) {
    delete _freqExtractor;
    _freqExtractor = NULL;
  }

  // Ohta's (1982) D statistics
  if(get_parameter("quanti_ohta_output")->isSet()) {

    if ((_allele_model > 2) || (_num_traits > 1) || (SIMenv::MainSim->get_pop()->getPatchNbr() < 2)) {
      fatal("output option \"quanti_ohta_output\" is only valid for diallelic QTL affecting one trait in multiple patches!\n");
    }

    if(_ohtaStats == NULL) _ohtaStats = new TTQOhtaStats(this);

    Param* param = get_parameter("quanti_ohta_logtime");

    if(param->isMatrix()) {

      TMatrix temp;
      param->getMatrix(&temp);
      _ohtaStats->set_multi(true, true, 1, &temp, get_parameter("quanti_dir")->getArg());

    } else   //  rpl_per, gen_per, rpl_occ, gen_occ, rank (0), path, self-ref
      _ohtaStats->set(true, true, 1, (param->isSet() ? (int)param->getValue() : 0),
                   0, get_parameter("quanti_dir")->getArg(),this);

    loader->attach(_ohtaStats);
  }
  else if(_ohtaStats != NULL) {
    delete _ohtaStats;
    _ohtaStats = NULL;
  }


  //load the reader:
  if(_reader) delete _reader;
  _reader = new TTQuantiFH(this);
  _reader->set_isInputHandler(true);
  loader->attach_reader(_reader);
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoQuanti::loadStatServices  (StatServices* loader)
{
  //allocate the stat handler
  if(_stats)
    delete _stats; // this will reset internal state for the new simulation, safest solution

  _stats = new TTQuantiSH(this);

  loader->attach(_stats);
}

// ----------------------------------------------------------------------------------------

//                             TTQuanti

// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TTQuanti::mutate()
{
  _myProto->mutate(this);
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TTQuanti::inherit (const TTrait* mother, const TTrait* father)
{
  _myProto->inherit(MAL, this, (const TTQuanti*)father);

  _myProto->inherit(FEM, this, (const TTQuanti*)mother);
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti::set_value ()
{
//  cout<<" TTQuanti::set_value\n";
  for (unsigned int i = 0; i < _myProto->get_num_traits(); ++i) {
    _phenotypes[i] = _myProto->get_phenotypic_value(this, i); //(_myProto->*_myProto->_set_trait_value_func_ptr)(this, i);
  }
//  cout<<" TTQuanti::set_value::end\n";
}
// ----------------------------------------------------------------------------------------
// set_phenotype
// ----------------------------------------------------------------------------------------
void TTQuanti::set_phenotype (unsigned int trait, double value)
{
  assert(trait < _myProto->get_num_traits() && _phenotypes != NULL);

  _phenotypes[trait] = value;
}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_continuous

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTQuanti_continuous& TTQuanti_continuous::operator= (const TTrait& T)
{
  const TTQuanti_continuous& TQ = dynamic_cast<const TTQuanti_continuous&>(T);

  assert(*this == TQ);  // to make sure that the sequences are of same length

  if(this != &TQ) {

    init();

    memcpy(_sequence[0], TQ._sequence[0], _myProto->get_seq_length()*sizeof(double));
    memcpy(_sequence[1], TQ._sequence[1], _myProto->get_seq_length()*sizeof(double));

    set_value();
  }

  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTQuanti_continuous::operator== (const TTrait& T)
    {
  if(this->get_type().compare(T.get_type()) != 0) return false;

  const TTQuanti_continuous& TQ = dynamic_cast<const TTQuanti_continuous&>(T);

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
bool TTQuanti_continuous::operator!= (const TTrait& T)
{
  if(!((*this) == T) )
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous::get_allele_value (int loc, int all) const
{
  assert(loc < (int)_myProto->get_seq_length() && all < 2);
  return _sequence[all][loc];
}
// ----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous::set_allele_value (unsigned int locus, unsigned int allele, double value)
{
  assert(locus < _myProto->get_seq_length() && allele < 2);
  _sequence[allele][locus] = value;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous::init ()
{
  reset();

  _sequence = new double* [2];
  _sequence[0] = new double [ _myProto->get_seq_length()];
  _sequence[1] = new double [ _myProto->get_seq_length()];

  _phenotypes = new double [_myProto->get_num_traits()];

  memset(_phenotypes, 0.0, _myProto->get_num_traits());
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous::reset ()
{

  if(_sequence) {
    delete [] _sequence[0]; _sequence[0] = 0;
    delete [] _sequence[1]; _sequence[1] = 0;
    delete [] _sequence;
    _sequence = NULL;
  }
  if(_phenotypes) delete [] _phenotypes;
  _phenotypes = NULL;
}
// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_continuous::get_full_genotype (unsigned int trait)
{ //returns genotypic value that includes dominance effects if any
  return _myProto->get_genotypic_value(this, trait);
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous::store_data ( BinaryStorageBuffer* saver )
{
  saver->store(_sequence[0],_myProto->get_seq_length()*sizeof(double));
  saver->store(_sequence[1],_myProto->get_seq_length()*sizeof(double));
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
inline bool TTQuanti_continuous::retrieve_data ( BinaryStorageBuffer* reader )
{
  reader->read(_sequence[0],_myProto->get_seq_length()*sizeof(double));
  reader->read(_sequence[1],_myProto->get_seq_length()*sizeof(double));
  return true;
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTQuanti_continuous::set_sequence(void** seq)
{
  init();
  memcpy(_sequence[0], seq[0], _myProto->get_seq_length()*sizeof(double));
  memcpy(_sequence[1], seq[1], _myProto->get_seq_length()*sizeof(double));
}
// ----------------------------------------------------------------------------------------

//                              TTQuanti_continuous_full_pleio

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio::get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_full_pleio::get_additive_genotype (const unsigned int trait) const
{
  unsigned int loc = trait;  // initial position in the sequence, in the first locus
  double genotype = 0;


  for(unsigned int j = 0; j < _myProto->get_num_locus(); ++j) {
    // alleles are ordered locus-trait: seq[0]:l0t0,l0t1,l0t2, ..., l1t0,l1t1,l1t2, ...
    genotype +=  _sequence[0][loc] + _sequence[1][loc];
    loc += _myProto->get_num_traits(); // stride size on the genome, between loci
  }

  return genotype;
//  return _myProto->set_genotype_value_additive_full_pleio((const double**)get_sequence(), trait);
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_continuous_full_pleio::get_dominant_genotype (const unsigned int trait) const
{
  unsigned int loc = trait;
  double genotype = 0;

  for(unsigned int j = 0; j < _myProto->get_num_locus(); ++j) {
    genotype += _myProto->get_genotype_with_dominance( _sequence[0][loc] , _sequence[1][loc], j, trait);
    loc += _myProto->get_num_traits(); // stride size on the genome, between loci
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio::copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio::copy_sequence_block   (sex_t SEX, unsigned int strand,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[strand];
  double *seq = _sequence[SEX];
  unsigned int from_pos = from_locus * _myProto->get_num_traits();

  assert(to_locus >= from_locus);

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_pos], &orig[from_pos], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[strand];
  double *seq = _sequence[SEX];
  unsigned int from_pos = at * _myProto->get_num_traits();

  memcpy(&seq[from_pos], &orig[from_pos], _myProto->get_locus_byte_size());
}
// ----------------------------------------------------------------------------------------
// TTQuanti_continuous_full_pleio::init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_full_pleio::init_sequence ()
{
//  cout<<" TTQuanti_continuous_full_pleio::init_sequence\n";

  //options:
  //0: no variation, init value = (trait value)/(2*_num_locus)
  //1: init value = (trait value)/(2*_num_locus) + 1 mutation/locus
  //2: init value = (trait value)/(2*_num_locus) + random deviate ~N(0, _init_variance/2*_num_locus)

  //Note: the initial values may have been set individually by LCE_quanti
  //      it wouldn't make sense then to store the init values in the prototype
  //      because init values are set patch-specific by LCE_quanti
  //      Problem: without LCE_quanti, the original init values must not change from one replicate
  //      to the other, so we use a local variable

  double my_init[_myProto->get_num_traits()];

  for(unsigned int j = 0; j < _myProto->get_num_traits(); j++)
    my_init[j] = _myProto->_init_value[j] / (2*_myProto->get_num_locus());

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
      mut = (_myProto->*_myProto->_getMutationValues)(i);

      for(unsigned int j = 0; j < _myProto->get_num_traits(); j++) {
        _sequence[RAND::RandBool()][pos] += mut[j];
        pos++;
      }
    } // end for_num_locus
  } // end if_doInit == 1

  // random deviate to initial additive effect
  if(_myProto->get_doInitMutation() == 2) {

    double initSD[_myProto->get_num_traits()];

    for(unsigned int j = 0; j < _myProto->get_num_traits(); j++) {
      initSD[j] = sqrt(_myProto->get_init_variance(j) / (2*_myProto->get_num_locus()) );
    }

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) {

      pos = i * _myProto->get_num_traits();

      for(unsigned int j = 0; j < _myProto->get_num_traits(); j++) {
        _sequence[0][pos] += RAND::Gaussian(initSD[j]);
        _sequence[1][pos] += RAND::Gaussian(initSD[j]);
        pos++;
      }
    } // end for_num_locus
  } // end if_doInit == 2

//  cout<<" TTQuanti_continuous_full_pleio::init_sequence::end\n";
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_continuous_full_pleio::show_up  ()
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

//                              TTQuanti_continuous_var_pleio

// ----------------------------------------------------------------------------------------
// get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_var_pleio::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait), pos;

  for(unsigned int j = 0; j < L; ++j) { // each trait can be affected by a different number of loci
    // alleles are ordered locus-trait: seq[0]:l0t0,l0t1,l0t2, ..., l1t0,l1t1,l1t2, ...
    pos = _myProto->get_locus_seq_pos(j, trait);
    genotype += _sequence[0][pos] + _sequence[1][pos];
  }

  return genotype;
}

// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_var_pleio::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait), pos, locID;

  for(unsigned int j = 0; j < L; ++j) {
    pos = _myProto->get_locus_seq_pos(j, trait);
    locID = _myProto->get_locus_ID(j, trait);
    genotype += _myProto->get_genotype_with_dominance(_sequence[0][pos] ,
        _sequence[1][pos], locID, trait);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// get_sequence_block_size
// ----------------------------------------------------------------------------------------
inline unsigned int TTQuanti_continuous_var_pleio::get_sequence_block_size (unsigned int from, unsigned int to)
{
  unsigned int size = 0;
  assert(to > from);

  for (unsigned int i = from; i < to; ++i) {

    size += _myProto->get_locus_PD(i);  // count number of allelic values to copy

  }
  return size * _myProto->get_size_locus_type(); // multiply with number of bytes used to store allele values
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_var_pleio::copy_sequence_block   (sex_t SEX, unsigned int strand,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[strand];
  double *seq = _sequence[SEX];
  unsigned int from_pos = _myProto->get_locus_start_pos(from_locus);

  size_t block_size = get_sequence_block_size(from_locus, to_locus);

  memcpy(&seq[from_pos], &orig[from_pos], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_var_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[strand];
  double *seq = _sequence[SEX];
  unsigned int from_pos = _myProto->get_locus_start_pos(at);
  size_t size = _myProto->get_locus_PD(at) * _myProto->get_size_locus_type();

  memcpy(&seq[from_pos], &orig[from_pos], size);
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_var_pleio::init_sequence ()
{
//  cout << "TTQuanti_var_pleio::init_sequence\n";

  //options:
  //0: no variation, init value = (trait value)/(2*_num_locus)
  //1: init value = (trait value)/(2*_num_locus) + 1 mutation/locus
  //2: init value = (trait value)/(2*_num_locus) + random deviate ~N(0, _init_variance/2*_num_locus)

  //Note: the initial values may have been set individually by LCE_quanti
  //      it wouldn't make sense then to store the init values in the prototype
  //      because init values are set patch-specific by LCE_quanti
  //      Problem: without LCE_quanti, the original init values must not change from one replicate
  //      to the other, so we use a local variable


  //set the allele values from the trait value and the pleiotropic degree of each locus
  double myinit, initSD;

  for(unsigned int t = 0; t < _myProto->get_num_traits(); ++t){ // process trait-wise

    myinit = _myProto->get_init_value(t) / (2*_myProto->get_num_locus(t)); //(2 * ttable[i].size()); //divide by num loci affecting that trait

    initSD = sqrt(_myProto->get_init_variance(t)/(2*_myProto->get_num_locus(t)));

    for(unsigned int i = 0; i < _myProto->get_num_locus(t); ++i){
      //cout << "\t_init_value after after: " << myinit << endl;
      _sequence[0][ _myProto->get_locus_seq_pos(i, t) ] = myinit;
      _sequence[1][ _myProto->get_locus_seq_pos(i, t) ] = myinit; //ttable[i][j]
    }

    //add a random deviate to initial additive effect
    if(_myProto->get_doInitMutation() == 2) {

      for(unsigned int i = 0; i < _myProto->get_num_locus(t); i++) {
        _sequence[0][ _myProto->get_locus_seq_pos(i, t) ] += RAND::Gaussian(initSD);
        _sequence[1][ _myProto->get_locus_seq_pos(i, t) ] += RAND::Gaussian(initSD);
      } // end for_num_locus
    } // end if_doInit == 2

  }
  //add random effects to allele values
  if(_myProto->get_doInitMutation() == 1) {

    double *mut;

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) {

      mut = _myProto->getMutationEffectsVarPleio(i); // returns as many values as the locus' PD

      for(unsigned int j = 0; j < _myProto->get_locus_PD(i); j++){
        //mutate only one of the alleles, randomly
        _sequence[RAND::RandBool()][ _myProto->get_locus_start_pos(i) + j ] += mut[j];
      }
    }
  } // end init model 1

}

// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti_continuous_var_pleio::show_up  ()
{
  message("\
          Trait's type: QUANTI (continuous, variable pleiotropy)\n\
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

//                              TTQuanti_continuous_no_pleio

// ----------------------------------------------------------------------------------------
// get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_no_pleio::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    genotype += _sequence[0][pos] + _sequence[1][pos];
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_no_pleio::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;
  unsigned int L = _myProto->get_num_locus(trait);          //number of loci affecting this trait
  unsigned int pos = _myProto->get_locus_seq_pos(0, trait); //starting position, all loci contiguous on the map
  unsigned int locID;

  for(unsigned int j = 0; j < L; ++j, ++pos) {
    locID = _myProto->get_locus_ID(j, trait);
    genotype += _myProto->get_genotype_with_dominance(_sequence[0][pos] , _sequence[1][pos],
        locID, trait);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio::copy_sequence_block (sex_t SEX, unsigned int strand,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus >= from_locus);

  const double *orig = (const double*)parent->get_sequence()[strand];
  double *seq = _sequence[SEX];

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_locus], &orig[from_locus], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const double *orig = (const double*)parent->get_sequence()[strand];

  _sequence[SEX][at] = orig[at];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_continuous_no_pleio::init_sequence ()
{
  //  cout << "\nStart of TTQuanti_var_pleio::init_sequence!\t\n";

  //options:
  //0: no variation, init value = (trait value)/(2*_num_locus)
  //1: init value = (trait value)/(2*_num_locus) + 1 mutation/locus
  //2: init value = (trait value)/(2*_num_locus) + random deviate ~N(0, _init_variance/2*_num_locus)

  //Note: the initial values may have been set individually by LCE_quanti
  //      it wouldn't make sense then to store the init values in the prototype
  //      because init values are set patch-specific by LCE_quanti
  //      Problem: without LCE_quanti, the original init values must not change from one replicate
  //      to the other, so we use a local variable


  //set the allele values from the trait values
  double myinit, initSD;
  for(unsigned int i = 0; i < _myProto->get_num_traits(); ++i){ // process trait-wise

    myinit = _myProto->get_init_value(i) / (2 * _myProto->get_num_locus(i)); //divide by num loci affecting that trait
    initSD = sqrt(_myProto->get_init_variance(i)/(2*_myProto->get_num_locus(i)));

    for(unsigned int j = 0, pos = _myProto->get_locus_seq_pos(0, i); j < _myProto->get_num_locus(i); ++j, ++pos){
      //cout << "\t_init_value after after: " << myinit << endl;
      _sequence[0][ pos ] = myinit;
      _sequence[1][ pos ] = myinit;
    }

    if(_myProto->get_doInitMutation() == 2) {
      // add a random deviate from a Normal distribution
      for(unsigned int j = 0, pos = _myProto->get_locus_seq_pos(0, i); j < _myProto->get_num_locus(i); ++j, ++pos){
        _sequence[0][ pos ] += RAND::Gaussian(initSD);
        _sequence[1][ pos ] += RAND::Gaussian(initSD);
      }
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
void TTQuanti_continuous_no_pleio::show_up  ()
{
  message("\
          Trait's type: QUANTI (continuous, no pleiotropy)\n\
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

//                              TTQuanti_continuous_single

// ----------------------------------------------------------------------------------------
// get_additive_genotype
// ----------------------------------------------------------------------------------------
inline double TTQuanti_continuous_single::get_additive_genotype (const unsigned int trait) const
{
  double genotype = 0;

  for(unsigned int j = 0; j < _myProto->get_num_locus(); ++j) {
    genotype += _sequence[0][j] + _sequence[1][j];
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------
// get_dominant_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_continuous_single::get_dominant_genotype (const unsigned int trait) const
{
  double genotype = 0;

  for(unsigned int j = 0; j < _myProto->get_num_locus(); ++j) {
    genotype += _myProto->get_genotype_with_dominance( _sequence[0][j],  _sequence[1][j], j, trait);
  }

  return genotype;
}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTQuanti_diallelic& TTQuanti_diallelic::operator= (const TTrait& T)
{
  const TTQuanti_diallelic& TQ = dynamic_cast<const TTQuanti_diallelic&>(T);

  assert(*this == TQ);  // to make sure that the sequences are of same length

  if(this != &TQ) {

    init();

    memcpy(_sequence[0], TQ._sequence[0], _myProto->get_seq_length()*sizeof(unsigned char));
    memcpy(_sequence[1], TQ._sequence[1], _myProto->get_seq_length()*sizeof(unsigned char));

    set_value();
  }

  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTQuanti_diallelic::operator== (const TTrait& T)
    {
  if(this->get_type().compare(T.get_type()) != 0) return false;

  const TTQuanti_diallelic& TQ = dynamic_cast<const TTQuanti_diallelic&>(T);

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
bool TTQuanti_diallelic::operator!= (const TTrait& T)
{
  if(!((*this) == T) )
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// get_allele_bit
// ----------------------------------------------------------------------------------------
bool TTQuanti_diallelic::get_allele_bit (unsigned int position, unsigned int allele) const
{
  assert(position < _myProto->get_seq_length() && allele < 2);

  return _sequence[allele][position];
}
// ----------------------------------------------------------------------------------------
// set_allele_bit
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic::set_allele_bit (unsigned int position, unsigned int allele, bool value)
{
  assert(position < _myProto->get_seq_length() && allele < 2);

  _sequence[allele][position] = value;
}

// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic::get_allele_value (int position, int all) const
{
  // beware that get_diallele_value() expects a locus ID, not a sequence position!!!

  assert(position < (int)_myProto->get_seq_length() && all < 2);

  return _myProto->get_seq_diallele_value( position, (unsigned int)_sequence[all][position] );
}
// ----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic::set_allele_value (unsigned int position, unsigned int allele, double value)
{
//  assert(position);
  bool a = _sequence[allele][position];
  double refval1 = _myProto->get_seq_diallele_value( position, a );
  double refval2 = _myProto->get_seq_diallele_value( position, !a );

  if( refval1 != value && refval2 != value )
    fatal("trait quant::trying to set allele %i at position %i to value %f, which is not as set in the input allele table (%f, %f)\n",
        allele, position, value, refval1, refval2);

  if( refval1 != value )
    _sequence[allele][position] ^= 1;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic::init ()
{
  reset();

  _sequence = new unsigned char* [2];
  _sequence[0] = new unsigned char [_myProto->get_seq_length()];
  _sequence[1] = new unsigned char [_myProto->get_seq_length()];

  _phenotypes = new double [_myProto->get_num_traits()];

  memset(_phenotypes, 0.0, _myProto->get_num_traits());
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic::reset ()
{
  if(_sequence) {
    delete [] _sequence[0]; _sequence[0] = NULL;
    delete [] _sequence[1]; _sequence[1] = NULL;
    delete [] _sequence;
    _sequence = NULL;
  }

  if(_phenotypes) delete [] _phenotypes;
  _phenotypes = NULL;

}
// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti_diallelic::get_full_genotype (unsigned int trait)
{ //returns genotypic value that includes dominance effects if any
  return _myProto->get_genotypic_value(this, trait);
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic::store_data ( BinaryStorageBuffer* saver )
{
  saver->store(_sequence[0],_myProto->get_seq_length()*sizeof(unsigned char));
  saver->store(_sequence[1],_myProto->get_seq_length()*sizeof(unsigned char));
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
inline bool TTQuanti_diallelic::retrieve_data ( BinaryStorageBuffer* reader )
{
  reader->read(_sequence[0],_myProto->get_seq_length()*sizeof(unsigned char));
  reader->read(_sequence[1],_myProto->get_seq_length()*sizeof(unsigned char));

  return true;
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTQuanti_diallelic::set_sequence(void** seq)
{
  init();

  memcpy(_sequence[0], seq[0], _myProto->get_seq_length()*sizeof(unsigned char));
  memcpy(_sequence[1], seq[1], _myProto->get_seq_length()*sizeof(unsigned char));
}
// ----------------------------------------------------------------------------------------

//                             TTQuanti_diallelic_no_pleio

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_no_pleio::get_additive_genotype (const unsigned int trait) const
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
inline double TTQuanti_diallelic_no_pleio::get_dominant_genotype (const unsigned int trait) const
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
inline void TTQuanti_diallelic_no_pleio::copy_sequence_block (sex_t SEX, unsigned int strand, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)(parent->get_sequence()[strand]);
  unsigned char *seq = _sequence[SEX];

  assert(to_locus >= from_locus);

  size_t block_size = (to_locus - from_locus)  * _myProto->get_locus_byte_size();

  memcpy(&seq[from_locus], &orig[from_locus], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_no_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[strand];

  _sequence[SEX][at] = orig[at];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_no_pleio::init_sequence ()
{
  //options:
  //0: no variation, all allele are set to allele 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){
//
//    bool chrm = false;
//
//    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {
//
//      chrm = RAND::RandBool(); //vary the position of + and - alleles among loci
//
//      _sequence[ chrm  ][ i ] = 1;
//      _sequence[ !chrm ][ i ] = 0;
//    }

    memset(_sequence[0], 0, _myProto->get_seq_length());
    memset(_sequence[1], 0, _myProto->get_seq_length());

  } else  if (_myProto->get_doInitMutation() == 1) {

    for(unsigned int i = 0; i < _myProto->get_num_locus(); ++i) {

      // randomly set the allelic values
      _sequence[0][ i ] = RAND::RandBool();
      _sequence[1][ i ] = RAND::RandBool();

    }

  } else {
    //option 2; polarized di-allelic values; even locus set to +a, odd locus set to -a

    for(unsigned int i = 0; i < _myProto->get_num_locus(); i++) {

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
void TTQuanti_diallelic_no_pleio::show_up  ()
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

//                             TTQuanti_diallelic_full_pleio

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_full_pleio::get_additive_genotype (const unsigned int trait) const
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
inline double TTQuanti_diallelic_full_pleio::get_dominant_genotype (const unsigned int trait) const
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
inline void TTQuanti_diallelic_full_pleio::copy_sequence_block (sex_t SEX, unsigned int strand,
    unsigned int from_locus, unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus >= from_locus);

  const unsigned char* orig = (const unsigned char*)parent->get_sequence()[strand];
  unsigned char* seq = _sequence[SEX];
  unsigned int from_pos = from_locus * _myProto->get_num_traits();

  size_t block_size = (to_locus - from_locus) * _myProto->get_locus_byte_size();

  memcpy(&seq[from_pos], &orig[from_pos], block_size);
}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_full_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[strand];
  unsigned char *seq = _sequence[SEX];
  unsigned int from_pos = at * _myProto->get_num_traits();

  memcpy(&seq[from_pos], &orig[from_pos], _myProto->get_locus_byte_size());
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_full_pleio::init_sequence ()
{
  //options:
  //0: no variation, all alleles set to 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){
//
//    for(unsigned int i = 0, chrm = 0; i < _myProto->get_seq_length(); ++i) {
//
//      chrm = RAND::RandBool();
//
//      _sequence[ chrm ][ i ]  = 1; // vary the position of + and - alleles among loci
//      _sequence[ !chrm ][ i ] = 0;
//
//    }

    memset(_sequence[0], 0, _myProto->get_seq_length());
    memset(_sequence[1], 0, _myProto->get_seq_length());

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
void TTQuanti_diallelic_full_pleio::show_up  ()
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

//                             TTQuanti_diallelic_var_pleio

// ----------------------------------------------------------------------------------------
inline double TTQuanti_diallelic_var_pleio::get_additive_genotype (const unsigned int trait) const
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
inline double TTQuanti_diallelic_var_pleio::get_dominant_genotype (const unsigned int trait) const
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
inline unsigned int TTQuanti_diallelic_var_pleio::get_sequence_block_size (unsigned int from, unsigned int to)
{
  size_t size = 0;
  assert(to > from);

  for (unsigned int i = from; i < to; ++i) {

    size += _myProto->get_locus_PD(i) * _myProto->get_size_locus_type(); //multiply PD by size in byte of a locus

  }
  return size; //number of values to read in the sequence, each one is a byte
}
// ----------------------------------------------------------------------------------------
// copy_sequence_block
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_var_pleio::copy_sequence_block (sex_t SEX, unsigned int strand, unsigned int from_locus,
    unsigned int to_locus, const TTQuanti *parent)
{
  assert(to_locus >= from_locus);

  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[strand];
  unsigned char *seq = _sequence[SEX];
  unsigned int from_pos = _myProto->get_locus_start_pos(from_locus);

  size_t block_size = get_sequence_block_size(from_locus, to_locus);

  memcpy(&seq[from_pos], &orig[from_pos], block_size);

}
// ----------------------------------------------------------------------------------------
// copy_sequence_1locus
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_var_pleio::copy_sequence_1locus (sex_t SEX, unsigned int strand,
    unsigned int at, const TTQuanti *parent)
{
  const unsigned char *orig = (const unsigned char*)parent->get_sequence()[strand];
  unsigned char *seq = _sequence[SEX];
  unsigned int from_pos = _myProto->get_locus_start_pos(at);
  size_t size = _myProto->get_locus_PD(at) * _myProto->get_size_locus_type();

  memcpy(&seq[from_pos], &orig[from_pos], size);

}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti_diallelic_var_pleio::init_sequence ()
{
  //options:
  //0: no variation, all alleles are set to 0
  //1: max variation, randomly set alleles at each locus
  //2: no variation and initialize with opposite effect alleles at alternating loci.


  if (_myProto->get_doInitMutation() == 0){
//
//    for(unsigned int i = 0, chrm = 0; i < _myProto->get_seq_length(); ++i) {
//
//      chrm = RAND::RandBool();
//
//      _sequence[ chrm ][ i ]  = 1; // vary the position of + and - alleles among loci
//      _sequence[ !chrm ][ i ] = 0;
//
//    }

    memset(_sequence[0], 0, _myProto->get_seq_length());
    memset(_sequence[1], 0, _myProto->get_seq_length());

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
void TTQuanti_diallelic_var_pleio::show_up  ()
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

//                             TTQuantiSH

// ----------------------------------------------------------------------------------------
//
// ----------------------------------------------------------------------------------------
void TTQuantiSH::resetPtrs ( )
{

  if(_G != NULL) gsl_matrix_free(_G);
  if(_eval != NULL) gsl_vector_free(_eval);
  if(_evec != NULL) gsl_matrix_free(_evec);
  if(_ws != NULL)  gsl_eigen_symmv_free (_ws);

  if(_meanP != NULL) delete [] _meanP;
  if(_meanG != NULL) delete [] _meanG;
  if(_Va != NULL) delete [] _Va;
  if(_Vg != NULL) delete [] _Vg;
  if(_Vb != NULL) delete [] _Vb;
  if(_Vp != NULL) delete [] _Vp;
  if(_covar != NULL) delete [] _covar;
  _covar = 0;
  if(_eigval != NULL) delete [] _eigval;


  if(_eigvect) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _eigvect[i];
    delete [] _eigvect;
  }
  if(_pVa) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _pVa[i];
    delete [] _pVa;
  }
  if(_pVp) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _pVp[i];
    delete [] _pVp;
  }
  if(_pmeanP) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _pmeanP[i];
    delete [] _pmeanP;
  }
  if(_pmeanG) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _pmeanG[i];
    delete [] _pmeanG;
  }
  if(_peigval) {
    for(unsigned int i=0; i < _nb_trait; ++i) delete [] _peigval[i];
    delete [] _peigval;
  }

  if(_pcovar != NULL) {
    for(unsigned int i = 0; i < (_nb_trait*(_nb_trait - 1)/2); i++) delete [] _pcovar[i];
    delete [] _pcovar;
    _pcovar = 0;
  }

  if(_peigvect != NULL) {
    for(unsigned int i = 0; i < _patchNbr; i++) delete [] _peigvect[i];
    delete []  _peigvect;
    _peigvect = 0;
  }

}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTQuantiSH::init()
{
  StatHandlerBase::init();

  _SHLinkedTraitIndex = _pop->getTraitIndex(_SHLinkedTrait->get_type());

  _eVar = (!_SHLinkedTrait->get_env_var().empty() || !_SHLinkedTrait->get_heritability().empty());

  resetPtrs(); //deallocate anything that was previously allocated

  if(_patchNbr != _pop->getPatchNbr())
    _patchNbr = _pop->getPatchNbr();

  if(_nb_trait != _SHLinkedTrait->get_num_traits())
    _nb_trait = _SHLinkedTrait->get_num_traits();

  if(_num_locus != _SHLinkedTrait->get_num_locus())
    _num_locus = _SHLinkedTrait->get_num_locus();

  _G = gsl_matrix_alloc(_nb_trait,_nb_trait);
  _eval = gsl_vector_alloc (_nb_trait);
  _evec = gsl_matrix_alloc (_nb_trait, _nb_trait);
  _ws = gsl_eigen_symmv_alloc (_nb_trait);

  _meanP = new double [_nb_trait];
  _meanG = new double [_nb_trait];
  _Va = new double [_nb_trait];
  _Vg = new double [_nb_trait];
  _Vb = new double [_nb_trait];
  _Vp = new double [_nb_trait];
  _eigval = new double [_nb_trait];

  _eigvect = new double* [_nb_trait];
  _pVa = new double* [_nb_trait];
  _pVp = new double* [_nb_trait];
  _pmeanP = new double* [_nb_trait];
  _pmeanG = new double* [_nb_trait];
  _peigval = new double* [_nb_trait];

  for(unsigned int i=0; i < _nb_trait; ++i) {

    _eigvect[i]  = new double [_nb_trait];

    _pVa[i] = new double [_patchNbr];
    _pVp[i] = new double [_patchNbr];
    _pmeanP[i] = new double [_patchNbr];
    _pmeanG[i] = new double [_patchNbr];
    _peigval[i] = new double [_patchNbr];

  }

  _peigvect = new double* [_patchNbr];
  for(unsigned int i = 0; i < _patchNbr; i++)
    _peigvect[i] = new double [_nb_trait*_nb_trait];


  if(_nb_trait > 1) {

    _covar = new double [_nb_trait*(_nb_trait -1)/2];

    _pcovar = new double* [_nb_trait*(_nb_trait - 1)/2];

    for(unsigned int i = 0; i < _nb_trait*(_nb_trait - 1)/2; i++)
      _pcovar[i] = new double [_patchNbr];

  }

}
// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTQuantiSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTQuantiSH::setStatRecorders ");
#endif
  string age_tag = token.substr(0,token.find_first_of("."));
  string sub_token;
  age_t AGE = ALL;

  if (age_tag.size() != 0 && age_tag.size() != string::npos) {

    if (age_tag == "adlt") AGE = ADULTS;

    else if (age_tag == "off") AGE = OFFSPRG;

    else age_tag = "";

  } else {
    age_tag = "";
  }

  if (age_tag.size() != 0)
    sub_token = token.substr(token.find_first_of(".") + 1, string::npos);
  else
    sub_token = token;

  if(sub_token == "quanti") {
    addQuanti(AGE);
  } else if(sub_token == "quanti.eigen") {  //based on Vb; among-patch (D) matrix
    addEigen(AGE);
  } else if(sub_token == "quanti.eigenvalues") {  //based on Vb; among-patch (D) matrix
    addEigenValues(AGE);
  } else if(sub_token == "quanti.eigenvect1") {  //based on Vb; among-patch (D) matrix
    addEigenVect1(AGE);
  } else if(sub_token == "quanti.patch") {
    addQuantiPerPatch(AGE);
  } else if(sub_token == "quanti.mean.patch") {
    addAvgPerPatch(AGE);
  } else if(sub_token == "quanti.var.patch") {
    addVarPerPatch(AGE);
  } else if(sub_token == "quanti.covar.patch") {
    addCovarPerPatch(AGE);
  } else if(sub_token == "quanti.eigen.patch") {
    addEigenPerPatch(AGE);
  } else if(sub_token == "quanti.eigenvalues.patch") {
    addEigenValuesPerPatch(AGE);
  } else if(sub_token == "quanti.eigenvect1.patch") {
    addEigenVect1PerPatch(AGE);
  } else if(sub_token == "quanti.skew.patch") {
    addSkewPerPatch(AGE);
  } else
    return false;

  return true;
}
// ----------------------------------------------------------------------------------------
// addQuanti
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addQuanti (age_t AGE)
{
  if (AGE == ALL) {
    addQuanti(ADULTS);
    addQuanti(OFFSPRG);
    return;
  }

  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string name = suffix + "q";
  string t1, t2;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("",suffix + "q1",AGE,0,0,0,&TTQuantiSH::getMeanPhenot,0,setter);

  for(unsigned int i = 1; i < _nb_trait; i++) {
    t1 = tstring::int2str(i+1);
    add("", name + t1,AGE,i,0,0,&TTQuantiSH::getMeanPhenot,0,0);
  }

  //Va, no dominance
  if(_SHLinkedTrait->get_dominance_model() == 0) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      t1 = tstring::int2str(i+1);
      add("", name + t1 +".Va",AGE,i,0,0,&TTQuantiSH::getVa,0,0);
    }
  } else {
    //if dominance, then what we record is Vg, not Va
    for(unsigned int i = 0; i < _nb_trait; i++) {
          t1 = tstring::int2str(i+1);
          add("", name + t1 +".Vg",AGE,i,0,0,&TTQuantiSH::getVa,0,0);
        }
  }

  //Vp
  if(_eVar) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      t1 = tstring::int2str(i+1);
      add("", name + t1 +".Vp",AGE,i,0,0,&TTQuantiSH::getVp,0,0);
    }
  }
  //Vb
  if(_pop->getPatchNbr() > 1){
    for(unsigned int i = 0; i < _nb_trait; i++) {
      t1 = tstring::int2str(i+1);
      add("", name + t1 +".Vb",AGE,i,0,0,&TTQuantiSH::getVb,0,0);
    }
    //Qst
    for(unsigned int i = 0; i < _nb_trait; i++) {
      t1 = tstring::int2str(i+1);
      add("", name + t1 +".Qst",AGE,i,0,0,&TTQuantiSH::getQst,0,0);
    }
  }

  if (_nb_trait > 1) {
    unsigned int c = 0;
    for(unsigned int t = 0; t < _nb_trait; ++t) {
      for(unsigned int v = t + 1; v < _nb_trait; ++v) {
        t1 = tstring::int2str((t+1)*10+(v+1));
        add("", name + t1 +".cov", AGE, c++, 0,0,&TTQuantiSH::getCovar,0,0);
      }
    }
  }
}
// ----------------------------------------------------------------------------------------
// addEigen
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigen (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigen(ADULTS);
    addEigen(OFFSPRG);
    return;
  }

  string suffix = (AGE == ADULTS ? "adlt.":"off.");

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("", suffix + "q.eval1",AGE,0,0,0,&TTQuantiSH::getEigenValue, 0, setter); //this one calls the setter

  for(unsigned int t = 1; t < _nb_trait; ++t)
    add("", suffix + "q.eval" + tstring::int2str(t+1),AGE,t,0,0,&TTQuantiSH::getEigenValue, 0, 0);

  for(unsigned int t = 0; t< _nb_trait; ++t)
    for(unsigned int v = 0; v < _nb_trait; ++v)
      add("", suffix + "q.evect" + tstring::int2str((t+1)*10+(v+1)),AGE,t,v,0,0,&TTQuantiSH::getEigenVectorElt,0);

}
// ----------------------------------------------------------------------------------------
// addEigenValues
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigenValues (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigen(ADULTS);
    addEigen(OFFSPRG);
    return;
  }

  string suffix = (AGE == ADULTS ? "adlt.":"off.");

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("", suffix + "q.eval1",AGE,0,0,0,&TTQuantiSH::getEigenValue, 0, setter);

  for(unsigned int t = 1; t < _nb_trait; ++t)
    add("", suffix + "q.eval" + tstring::int2str(t+1),AGE,t,0,0,&TTQuantiSH::getEigenValue, 0, 0);


}
// ----------------------------------------------------------------------------------------
// addEigenVect1 : save only the first eigenvector
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigenVect1 (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigen(ADULTS);
    addEigen(OFFSPRG);
    return;
  }

  string suffix = (AGE == ADULTS ? "adlt.":"off.");

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("", suffix + "q.evect11",AGE,0,0,0,0,&TTQuantiSH::getEigenVectorElt,setter);

  for(unsigned int v = 1; v < _nb_trait; ++v)
    add("", suffix + "q.evect1" + tstring::int2str(v+1),AGE,0,v,0,0,&TTQuantiSH::getEigenVectorElt,0);

}
// ----------------------------------------------------------------------------------------
// addQuantiPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addQuantiPerPatch (age_t AGE)
{

  if (AGE == ALL) {
    addQuantiPerPatch(ADULTS);
    addQuantiPerPatch(OFFSPRG);
    return;
  }

  addAvgPerPatch(AGE);
  addVarPerPatch(AGE);
  addCovarPerPatch(AGE);
  //  addEigenPerPatch(AGE);

}
// ----------------------------------------------------------------------------------------
// addAvgPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addAvgPerPatch (age_t AGE)
{
  if (AGE == ALL) {
    addAvgPerPatch(ADULTS);
    addAvgPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();

  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string name;
  string patch;
  string t1;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("Mean phenotype of trait 1 in patch 1", suffix + "q1.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getMeanPhenotPerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; p++) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      if(p == 0 && i == 0) continue;
      name = "Mean phenotype of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
      t1 = "q" + tstring::int2str(i+1);
      patch = ".p" + tstring::int2str(p+1);
      add(name, suffix + t1 + patch, AGE, i, p, 0, 0, &TTQuantiSH::getMeanPhenotPerPatch, 0);
    }
  }

}
// ----------------------------------------------------------------------------------------
// addVarPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addVarPerPatch (age_t AGE)
{
  if (AGE == ALL) {
    addVarPerPatch(ADULTS);
    addVarPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();

  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string name;
  string patch;
  string t1;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats :
      &TTQuantiSH::setOffsprgStats);

  add("Genetic variance of trait 1 in patch 1", suffix + "Va.q1.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getVaPerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; p++) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      if(p == 0 && i == 0) continue;
      name = "Genetic variance of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
      t1 = "q" + tstring::int2str(i+1);
      patch = ".p" + tstring::int2str(p+1);
      add(name, suffix + "Va." + t1 + patch, AGE, i, p, 0, 0, &TTQuantiSH::getVaPerPatch, 0);
    }
  }

  if(_eVar) {
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(unsigned int i = 0; i < _nb_trait; i++) {
        name = "Phenotypic variance of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
        t1 = "q" + tstring::int2str(i+1);
        patch = ".p" + tstring::int2str(p+1);
        add(name, suffix + "Vp." + t1 + patch, AGE, i, p, 0, 0, &TTQuantiSH::getVpPerPatch, 0);
      }
    }
  }
}
// ----------------------------------------------------------------------------------------
// addCovarPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addCovarPerPatch (age_t AGE)
{
  if(_nb_trait < 2) {
    //    warning("not recording traits covariance with only one \"quanti\" trait!");
    return;
  }

  if (AGE == ALL) {
    addCovarPerPatch(ADULTS);
    addCovarPerPatch(OFFSPRG);
    return;
  }

  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string patch;
  string cov;
  unsigned int patchNbr = _pop->getPatchNbr();

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("Genetic covariance of trait 1 and trait 2 in patch 1", suffix + "cov.q12.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getCovarPerPatch, setter);

  unsigned int c;
  for(unsigned int p = 0; p < patchNbr; p++) {
    patch = ".p" + tstring::int2str(p+1);
    c = 0;
    for(unsigned int t = 0; t < _nb_trait; ++t) {
      for(unsigned int v = t + 1; v < _nb_trait; ++v){
        if(p==0 && t==0 && v==1) {c++; continue;} //this on is already recorder above
        cov = tstring::int2str((t+1)*10+v+1);
        add("", suffix + "cov.q" + cov + patch,  AGE, c++, p, 0, 0, &TTQuantiSH::getCovarPerPatch, 0);
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// addEigenPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigenPerPatch (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigenPerPatch(ADULTS);
    addEigenPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();
  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string patch;
  unsigned int pv =0;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);


  add("First G-matrix eigenvalue in patch 1", suffix + "qeval1.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getEigenValuePerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; ++p) {
    patch = ".p" + tstring::int2str(p+1);
    for(unsigned int t = 0; t < _nb_trait; ++t) {
      if(p==0 && t==0) continue;
      add("", suffix + "qeval" + tstring::int2str(t+1) + patch,  AGE, t, p, 0, 0, &TTQuantiSH::getEigenValuePerPatch,0);
    }
  }
  for(unsigned int p = 0; p < patchNbr; ++p) {
    patch = ".p" + tstring::int2str(p+1);
    pv = 0;
    for(unsigned int t = 0; t < _nb_trait; ++t)
      for(unsigned int v = 0; v < _nb_trait; ++v)
        add("", suffix + "qevect" + tstring::int2str((t+1)*10+v+1) + patch,  AGE, p, pv++, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
  }

}
// ----------------------------------------------------------------------------------------
// addEigenValuesPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigenValuesPerPatch (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigenPerPatch(ADULTS);
    addEigenPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();
  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string patch;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("First G-matrix eigenvalue in patch 1", suffix + "qeval1.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getEigenValuePerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; ++p) {
    patch = ".p" + tstring::int2str(p+1);
    for(unsigned int t = 0; t < _nb_trait; ++t) {
      if(p==0 && t==0) continue;
      add("", suffix + "qeval" + tstring::int2str(t+1) + patch,  AGE, t, p, 0, 0, &TTQuantiSH::getEigenValuePerPatch,0);
    }
  }
}
// ----------------------------------------------------------------------------------------
// addEigenVect1PerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addEigenVect1PerPatch (age_t AGE)
{
  if(_nb_trait < 2) {
    warning("not recording G-matrix eigen stats with only one \"quanti\" trait!\n");
    return;
  }

  if (AGE == ALL) {
    addEigenPerPatch(ADULTS);
    addEigenPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();
  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string patch;
  unsigned int pv =0;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats :
      &TTQuantiSH::setOffsprgStats);


  add("First G-matrix eigenvector in patch 1", suffix + "qevect11.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getEigenVectorEltPerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; ++p) {
    patch = ".p" + tstring::int2str(p+1);
    pv = 0;
    //    for(unsigned int t = 0; t < _nb_trait; ++t)
    for(unsigned int v = 0; v < _nb_trait; ++v){
      if(p==0 && v==0) {pv++; continue;}
      add("", suffix + "qevect1" + tstring::int2str(v+1) + patch,  AGE, p, pv++, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
    }
  }
}
// ----------------------------------------------------------------------------------------
// addSkewPerPatch
// ----------------------------------------------------------------------------------------
void TTQuantiSH::addSkewPerPatch(age_t AGE)
{
  if (AGE == ALL) {
    addSkewPerPatch(ADULTS);
    addSkewPerPatch(OFFSPRG);
    return;
  }

  unsigned int patchNbr = _pop->getPatchNbr();

  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string name;
  string patch;
  string t1;

  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
      &TTQuantiSH::setAdultStats :
      &TTQuantiSH::setOffsprgStats);

  add("Genetic skew of trait 1 in patch 1", suffix + "Sk.q1.p1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getSkewPerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; p++) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      if(p == 0 && i == 0) continue;
      name = "Genetic skew of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
      t1 = "q" + tstring::int2str(i+1);
      patch = ".p" + tstring::int2str(p+1);
      add(name, suffix + "Sk." + t1 + patch, AGE, i, p, 0, 0, &TTQuantiSH::getSkewPerPatch, 0);
    }
  }

}
// ----------------------------------------------------------------------------------------
// getSkewPerPatch
// ----------------------------------------------------------------------------------------
double TTQuantiSH::getSkewPerPatch (unsigned int i, unsigned int p)
{
  double skew = 0;

  double *phenot = _phenoTable.getClassWithinGroup(i, p);
  unsigned int patch_size = _phenoTable.size(i, p);

  for(unsigned int k = 0; k < patch_size; ++k)
    skew += pow( phenot[k] - _pmeanP[i][p], 3);  //the mean has been set by setStats()

  return skew / patch_size;
}
// ----------------------------------------------------------------------------------------
// setDataTables
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setDataTables(age_t AGE)
{
  unsigned int **sizes;
  unsigned int nb_patch = _pop->getPatchNbr();

  sizes = new unsigned int * [_nb_trait];

  for(unsigned int i = 0; i < _nb_trait; ++i) {
    sizes[i] = new unsigned int [nb_patch];
    for(unsigned int j = 0; j < nb_patch; ++j)
      sizes[i][j] = _pop->size(AGE, j);
  }

  _phenoTable.update(_nb_trait, nb_patch, sizes);
  _genoTable.update(_nb_trait, nb_patch, sizes);

  for(unsigned int i = 0; i < _nb_trait; ++i)
    delete [] sizes[i];
  delete [] sizes;

  Patch* patch;
  age_idx age = (AGE == ADULTS ? ADLTx : OFFSx);

  for(unsigned int i = 0, n; i < nb_patch; i++) {

    patch = _pop->getPatch(i);

    n=0;

    if ((patch->size(MAL, age)+patch->size(FEM, age)) != _phenoTable.size(0,i)) {
      fatal("problem while recording quanti trait values; table size doesn't match patch size.\n");
    }
    store_quanti_trait_values(patch, i, patch->size(MAL, age), &n, MAL, age, &_phenoTable, &_genoTable,
        _nb_trait, _SHLinkedTraitIndex);

    store_quanti_trait_values(patch, i, patch->size(FEM, age), &n, FEM, age, &_phenoTable, &_genoTable,
        _nb_trait, _SHLinkedTraitIndex);

    if (n != _phenoTable.size(0,i) || n != _genoTable.size(0,i)) {
      fatal("problem while recording quanti trait values; size counter doesn't match table size.\n");
    }
  }
}
// ----------------------------------------------------------------------------------------
// store_trait_values
// ----------------------------------------------------------------------------------------
void store_quanti_trait_values (Patch* patch, unsigned int patchID, unsigned int size, unsigned int *cntr,
    sex_t SEX, age_idx AGE, DataTable<double> *ptable, DataTable<double> *gtable,
    unsigned int nTrait, unsigned int TraitIndex)
{
  double *phe;
  TTQuanti *trait;

  for(unsigned int j = 0; j < size; ++j) {

    trait = dynamic_cast<TTQuanti*> (patch->get(SEX, AGE, j)->getTrait( TraitIndex ));

    phe = (double*)trait->getValue();

    for(unsigned int k = 0; k < nTrait; k++){
      ptable->set( k, patchID, (*cntr), phe[k]);
      gtable->set( k, patchID, (*cntr), trait->get_full_genotype(k));
    }
    (*cntr)++;
  }

}
// ----------------------------------------------------------------------------------------
// setStats
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStats (age_t AGE)
{
  if(_table_set_age == AGE
      && _table_set_gen == _pop->getCurrentGeneration()
      && _table_set_repl == _pop->getCurrentReplicate())
    return;

  unsigned int pop_size = _pop->size(AGE);
  unsigned int patch_size;
  double *phenot1, *genot1, *genot2;

  unsigned int nb_patch = _pop->getPatchNbr();

  if(nb_patch < _patchNbr) {
    warning("increase in patch number detected (in Quanti Stat Handler),");
    warning("stats for quanti trait will not be recorded in new patches, patch identity may have changed.\n");
    _patchNbr = nb_patch; // record stat only in remaining patches
  }

  if(nb_patch > _patchNbr)  nb_patch = _patchNbr;  //tables have been allocated for _patchNbr patches

  setDataTables(AGE);

#ifdef HAS_GSL
  unsigned int c = 0; //covariance position counter
  unsigned int pv = 0; //eigenvector position counter

  //within deme stats:
  for(unsigned int j = 0; j < nb_patch; j++) {

    patch_size = _pop->size(AGE, j);

    for(unsigned int t=0; t < _nb_trait; t++) {

      phenot1 = _phenoTable.getClassWithinGroup(t,j);
      genot1  = _genoTable.getClassWithinGroup(t,j);

      _pmeanP[t][j] = my_mean (phenot1, patch_size );
      _pmeanG[t][j] = my_mean (genot1, patch_size );
      _pVp[t][j] = my_variance_with_fixed_mean (phenot1, patch_size, _pmeanP[t][j]);
      _pVa[t][j] = my_variance_with_fixed_mean (genot1,  patch_size, _pmeanG[t][j]);

    }

    if(_nb_trait > 1) {
      c = 0;
      //    calculate the covariances and G, need to adjust dimensions in class declaration
      for(unsigned int t1 = 0; t1 < _nb_trait; t1++) {
        //      set the diagonal elements of G here

        gsl_matrix_set(_G, t1, t1, _pVa[t1][j]);

        for(unsigned int t2 = t1 + 1; t2 < _nb_trait; t2++) {

          genot1  = _genoTable.getClassWithinGroup(t1,j);
          genot2  = _genoTable.getClassWithinGroup(t2,j);

          _pcovar[c][j] = gsl_stats_covariance_m (genot1, 1, genot2, 1, patch_size,
              _pmeanG[t1][j], _pmeanG[t2][j]);

          gsl_matrix_set(_G, t1, t2, _pcovar[c][j]);
          gsl_matrix_set(_G, t2, t1, _pcovar[c++][j]);
        }
      }

      gsl_eigen_symmv (_G, _eval, _evec, _ws);
      gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);

      pv = 0;

      for(unsigned int t = 0; t < _nb_trait; t++) {
        _peigval[t][j] = gsl_vector_get (_eval, t);
        for(unsigned int v = 0; v < _nb_trait; v++)
          _peigvect[j][pv++] = gsl_matrix_get (_evec, v, t); //read eigenvectors column-wise
      }
    }
  } //_end_ for patch

  double meanGamong1, meanGamong2;
  c = 0; //reset covariance positioner

  //among demes stats:
  for(unsigned int t1 = 0; t1 < _nb_trait; t1++) {

    phenot1 = _phenoTable.getGroup(t1);
    genot1  = _genoTable.getGroup(t1);

    _meanP[t1] = my_mean (phenot1, pop_size ); //grand mean, pooling all individuals
    _meanG[t1] = my_mean (genot1, pop_size ); //grand mean, pooling all individuals

    _Vp[t1] = my_mean_no_nan (_pVp[t1], nb_patch); //mean within patch variance
    _Va[t1] = my_mean_no_nan (_pVa[t1], nb_patch); //mean within patch variance

    meanGamong1 = my_mean_no_nan (_pmeanG[t1], nb_patch); //mean of within patch mean genotypic values

    _Vb[t1] = my_variance_with_fixed_mean_no_nan (_pmeanG[t1], nb_patch,  meanGamong1); //variance of patch means

    gsl_matrix_set(_G, t1, t1, _Vb[t1]); //_G here becomes the D-matrix, the among-deme (Difference) covariance matrix

    for(unsigned int t2 = t1 + 1; t2 < _nb_trait; t2++) {

      //@TODO check use of meanGamong2
      meanGamong2 = my_mean (_pmeanG[t2], nb_patch);

      _covar[c] = my_covariance_no_nan(_pmeanG[t1], _pmeanG[t2], nb_patch, nb_patch);

      gsl_matrix_set(_G, t1, t2, _covar[c]);
      gsl_matrix_set(_G, t2, t1, _covar[c]);

      //set covariance to the mean covariance within patch for recording
      _covar[c] = my_mean_no_nan (_pcovar[c], nb_patch);

      c++;
    }
  } //_end_ for trait

  if(_nb_trait > 1) {
    gsl_eigen_symmv (_G, _eval, _evec, _ws);
    gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);

    for(unsigned int t1 = 0; t1 < _nb_trait; t1++) {
      _eigval[t1] = gsl_vector_get (_eval, t1);
      for(unsigned int t2 = 0; t2 < _nb_trait; t2++) {
        _eigvect[t2][t1] = gsl_matrix_get (_evec, t2, t1);
      }
    }
  }

#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif

  _table_set_age = AGE;
  _table_set_gen = _pop->getCurrentGeneration();
  _table_set_repl = _pop->getCurrentReplicate();

}
// ----------------------------------------------------------------------------------------
// getSNPalleleFreqInPatch
// ----------------------------------------------------------------------------------------
vector<double> TTQuantiSH::getSNPalleleFreqInPatch  (Patch* patch, age_idx AGE)
{
  //ONLY IMPLEMENTED FOR DIALLELIC LOCI!
  if(_SHLinkedTrait->get_allele_model() > 1)
    fatal("TTQuantiSH::getSNPalleleFreqInPatch::SNP allele frequencies can only be computed for di-allelic loci, sorry!\n");

  Individual* ind;
  TTQuanti* Qtrait;

  if(!_SHLinkedTrait) fatal("TTQuantiSH::getSNPalleleFreqInPatch:: Pointer to trait prototype is not set!\n");

  unsigned int seqLength = _SHLinkedTrait->get_seq_length();

  //create a null vector of the total sequence size, including alleles affecting all traits (max 2 for di-allelic loci)
  vector<double> snp_tab(seqLength, 0.0);

  for(unsigned int s = 0; s < 2; ++s){

    for(unsigned int j = 0, size = patch->size(sex_t(s), AGE); j < size; ++j) {

      ind = patch->get(sex_t(s), AGE, j);

      Qtrait = dynamic_cast<TTQuanti*>(ind->getTrait(_SHLinkedTraitIndex));

      //compute allele freq at all positions, we count allele 0 (freq 'p' is for trait-increasing allele)
      for(unsigned int i = 0; i < seqLength; ++i) {
        snp_tab[i] +=  !Qtrait->get_allele_bit(i, 0) + !Qtrait->get_allele_bit(i, 1);
      }

    }

  }

  // pre-compute 1/2N :
  double inv_size = 1.0/(2.0*patch->size(AGE));

  std::transform(snp_tab.cbegin(), snp_tab.cend(), snp_tab.begin(), [inv_size](double i){return i*inv_size;});

  return snp_tab;
}
// ----------------------------------------------------------------------------------------
// getVaNoDominance
// ----------------------------------------------------------------------------------------
vector<double> TTQuantiSH::getVaNoDominance   (Patch* patch, const age_idx AGE)
{
  unsigned int sizeF = patch->size(FEM, AGE),
      sizeM = patch->size(MAL, AGE);
  unsigned int size  = sizeF + sizeM;

  if(!size) {return vector<double>(_nb_trait, -1.0);}

  TTQuanti* trait;

  double G, meanG;

  vector< double > varA(_nb_trait, 0.0);

  double *genot = new double[size];

  /// CYCLE THROUGH ALL TRAITS
  for(unsigned int TRAIT = 0; TRAIT < _nb_trait; ++TRAIT)
  {

    meanG = 0;

    // females

    Individual* curInd;
    unsigned int gpos = 0;

    for(unsigned int i = 0; i < sizeF && gpos < size; ++i )
    {
      curInd = patch->get(FEM, AGE, i);

      trait = dynamic_cast<TTQuanti*>(curInd->getTrait(_SHLinkedTraitIndex));

      G = trait->get_additive_genotype(TRAIT);          // genotype value

      genot[gpos++] = G;

      meanG += G;

    } // for each female

    // males
    for(unsigned int i = 0; i < sizeM && gpos < size; ++i )
    {
      curInd = patch->get(MAL, AGE, i);

      trait = dynamic_cast<TTQuanti*>(curInd->getTrait(_SHLinkedTraitIndex));

      G = trait->get_additive_genotype(TRAIT);          // genotype value

      genot[gpos++] = G;

      meanG += G;

    } // for each male

    assert(gpos == size);

    meanG /= size;

    varA[TRAIT] = my_variance_with_fixed_mean(genot, size, meanG); // not a sample variance

    // record the genotypic variance in the stater
    _Vg[TRAIT] = varA[TRAIT];

#ifdef _DEBUG_
    message("TTQuantiSH::getVaNoDominance:: Va = %d\n",varA[TRAIT]);

    const TMatrix& allele_value = _SHLinkedTrait->get_diallele_values(); // nlocus x 2
    double Vacheck = 0, a, d,avG;
    //compute the allele frequencies:
    vector< double > freqs = getSNPalleleFreqInPatch(patch, AGE); //it has num locus x num traits elements, in a 1D array

    for(unsigned int l = 0, pos; l < _num_locus; ++l)
    {
      pos = l * _nb_trait + TRAIT;
      a = abs(allele_value.get(l,0) - allele_value.get(l,1))/2;
      d = allele_value.get(l,0)+allele_value.get(l,1);
      avG = a + d*(1-2*freqs[pos]);
      Vacheck += 2*freqs[pos]*(1 - freqs[pos])*avG*avG;
    }

    message("TTQuantiSH::getVaNoDominance:: Va check = %d\n",Vacheck);
#endif

  }

  delete [] genot;

  return varA;
}

// ----------------------------------------------------------------------------------------
// getVaWithDominance
// ----------------------------------------------------------------------------------------
/** computation of the additive genetic variance from the average excess of each allele
 *  exact under random mating only
 */
vector<double> TTQuantiSH::getVaWithDominance(Patch* patch, const age_idx AGE)
{
  if(_SHLinkedTrait->get_allele_model() > 1)
    fatal("Quanti Trait StatHandler::Va with dominance can only be estimated for di-allelic loci, sorry!\n");

  unsigned int size  = patch->size(AGE);

#ifdef _DEBUG_
  message("\nTTQuantiSH::getVaWithDominance in patch %i; size = %i\n", patch->getID(), size);
#endif

  if(!size)
    return vector<double>(_nb_trait, -1.0);


  //compute the allele frequencies:
  vector< double > freqs = getSNPalleleFreqInPatch(patch, AGE); //it has num locus x num traits elements, in a 1D array

  unsigned int numLocus, pos, a1, a2;
  TTQuanti* trait;
  const TMatrix& allele_value = _SHLinkedTrait->get_diallele_values(); // nlocus x 2

  double G, meanG;
  vector< double > genotypeValues[3];
  vector< double > genotypeFreq[3];

  double *genot = new double[size];

  vector< double > varA(_nb_trait, 0.0);

  /// CYCLE THROUGH ALL TRAITS
  for(unsigned int TRAIT = 0; TRAIT < _nb_trait; ++TRAIT)
  {

    numLocus = _SHLinkedTrait->get_num_locus(TRAIT);

    meanG = 0;

    genotypeValues[0].assign(numLocus, 0.0);  //AA
    genotypeValues[1].assign(numLocus, 0.0);  //Aa/aA
    genotypeValues[2].assign(numLocus, 0.0);  //aa

    genotypeFreq[0].assign(numLocus, 0.0);  //AA
    genotypeFreq[1].assign(numLocus, 0.0);  //Aa/aA
    genotypeFreq[2].assign(numLocus, 0.0);  //aa

    for(unsigned int l = 0, locID; l < numLocus; ++l)
    {
      locID = _SHLinkedTrait->get_locus_ID(l, TRAIT);
      genotypeValues[0][l] = _SHLinkedTrait->get_genotype_with_dominance( allele_value.get(locID,0), allele_value.get(locID,0), locID, TRAIT);
      genotypeValues[1][l] = _SHLinkedTrait->get_genotype_with_dominance( allele_value.get(locID,0), allele_value.get(locID,1), locID, TRAIT);
      genotypeValues[2][l] = _SHLinkedTrait->get_genotype_with_dominance( allele_value.get(locID,1), allele_value.get(locID,1), locID, TRAIT);
    }

    // cycle trhough all individuals:

    Individual* curInd;
    unsigned int gpos = 0, fpos = 0;

    for(unsigned int s = 0; s < 2; ++s) {
      for(unsigned int i = 0; i < patch->size(sex_t(s), AGE) && gpos < size; ++i )
      {
        curInd = patch->get(sex_t(s), AGE, i);

        trait = dynamic_cast<TTQuanti*>(curInd->getTrait(_SHLinkedTraitIndex));

        G = trait->get_full_genotype(TRAIT);          // genotype value

        meanG += G;

        genot[gpos++] = G;

        for(unsigned int l = 0; l < numLocus; ++l)
        {
          pos = _SHLinkedTrait->get_locus_seq_pos(l, TRAIT); //l * _nb_trait + TRAIT;

          a1 = trait->get_allele_bit(pos, 0);
          a2 = trait->get_allele_bit(pos, 1);

          fpos = a1 + a2;  //which genotype: 0 = AA, 1 = Aa/aA, 2 = aa

          genotypeFreq[fpos][l]++;

          //        if( genotypeValues[fpos][l] != _SHLinkedTrait->get_genotype_with_dominance( genes[0][pos], genes[1][pos], locID, TRAIT))
          //        {
          //          cout << "assert failure: genot table value: "<<genotypeValues[fpos][l]<<" at "<<fpos
          //              <<"; genot value: "<<_SHLinkedTrait->get_genotype_with_dominance( genes[0][pos], genes[1][pos], locID, TRAIT)
          //              <<" ("<< genes[0][pos]<<", "<< genes[1][pos] <<", "<<_SHLinkedTrait->get_dominance(locID, TRAIT)<<")\n";
          //        }
        }


      } // for each female
    }

    assert(gpos == size);

    meanG /= size;

    // record the genotypic variance in the stater, will be needed to comput Ve
    _Vg[TRAIT] = my_variance_with_fixed_mean(genot, size, meanG);

    for(unsigned int l = 0; l < numLocus; ++l)
    {
      genotypeFreq[0][l] /= size;
      genotypeFreq[1][l] /= size;
      genotypeFreq[2][l] /= size;
    }


    // compute the average excess (alphaStar) which is identical to the additive effects under random mating

    // !!! THIS DOESN'T WORK AT ALL !!!

//    vector< double > alphaStar[2];
//    alphaStar[0].assign(_num_locus, 0.0);
//    alphaStar[1].assign(_num_locus, 0.0);
//
//    double mean_alpha = 0;
//
//    for(unsigned int l = 0; l < _num_locus; ++l)
//    {
//
//      pos = l * _nb_trait + TRAIT;
//
//      // average excess of each allele; the frequency table contains the frequency of the first allele only
//      // here, we condition on the genotype being present in the population, in case HW equilibrium is not reached
//      // eq 4.13b Lynch & Walsh 98
//      // allele frequency freq[pos] is that of the first allele at [0]
//      alphaStar[0][l] = genotypeValues[1][l] * (1.0 - freqs[pos]) + genotypeValues[0][l] * freqs[pos] - meanG;  // alpha*_1
//
//      alphaStar[1][l] = genotypeValues[1][l] * freqs[pos] + genotypeValues[2][l] * (1.0-freqs[pos]) - meanG;    // alpha*_2
//
////      alphaStar[0][l] = genotypeValues[1][l] * genotypeFreq[1][l] + genotypeValues[0][l] * genotypeFreq[0][l] - meanG;  // alpha*_1
////
////      alphaStar[1][l] = genotypeValues[1][l] * genotypeFreq[1][l] + genotypeValues[2][l] * genotypeFreq[2][l] - meanG;    // alpha*_2
//
//      mean_alpha += (alphaStar[0][l] + alphaStar[1][l])/2;
//
//      varA[TRAIT] += alphaStar[0][l]*alphaStar[0][l]*freqs[pos] + alphaStar[1][l]*alphaStar[1][l]*(1-freqs[pos]); // SUM(p_i*alpha_i^2)
//
//    }
//    varA[TRAIT] *= 2;    // for diploids
//
//    cout <<"TTQuantiSH::getVaWithDominance:: Va = "<<varA[TRAIT]<< " (mean alpha = "<<mean_alpha/_num_locus<<")"<<endl;


    // check form general formula Va = 2pq[a + d(q-p)]^2 !! q here is 1-freqs[pos], freq of smaller allele (reducing value) which has index [1]
    double Vacheck = 0, a, d,avG, VDcheck = 0, vd;
    for(unsigned int l = 0; l < numLocus; ++l)
    {
      // the freq vector has same arrangement of loci as the quanti sequence in the genome
      pos = _SHLinkedTrait->get_locus_seq_pos(l, TRAIT);
      a = abs(genotypeValues[0][l] - genotypeValues[2][l])/2.0;
      d = genotypeValues[1][l];
      avG = a + d*(1-2*freqs[pos]); //'freqs' stores 'p' not 'q', at same location in the array as loci in the sequences
      Vacheck += 2*freqs[pos]*(1 - freqs[pos])*avG*avG;
      vd = 2*freqs[pos]*(1 - freqs[pos])*d;
      VDcheck += vd*vd;
    }

    if(_SHLinkedTrait->get_h2_isBroad())
      varA [TRAIT] = _Vg[TRAIT];
    else
      varA[TRAIT] = Vacheck;

#ifdef _DEBUG_
    message("TTQuantiSH::getVaWithDominance:: mean genotype = %d\n", meanG);
    message("TTQuantiSH::getVaWithDominance:: var genotype Vg = %d\n",_Vg[TRAIT]);
    message("TTQuantiSH::getVaWithDominance:: estimates: Va = %d, Vd = %d, Vg = %d\n", Vacheck, VDcheck, Vacheck+VDcheck);
#endif

  } //for each trait

  delete [] genot;

  return varA;
}

// ----------------------------------------------------------------------------------------
//
//                                        TTQuantiFH
//
// ----------------------------------------------------------------------------------------
void TTQuantiFH::setOutputOption (string opt)
{
  _output_option = opt;

  std::for_each(_output_option.begin(), _output_option.end(), [](char& c){c = ::tolower(c);});

  if( !(_output_option == "genotypes" ||   _output_option == "genotype" ||
      _output_option == "snp_genotypes" || _output_option == "snp_genotype" ||
      _output_option == "plink" ||
      _output_option == "1"            ||  _output_option == "0"))
    fatal("option \"%s\" to parameter \"quanti_output\" is not recognized\n", opt.c_str());

  _has_genetic_map = _FHLinkedTrait->_map.checkRegisteredTrait(trait_t(_FHLinkedTrait->get_type()));

  if(_output_option == "plink" && !_has_genetic_map)
    warning("PLINK .map file for quant trait: no genetic map found for QTL, we assume they are unlinked, separated by 50M and on a single chromosome.\n");

}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTQuantiFH::FHwrite()
{
  if (!_pop->isAlive()) return;

  if(!get_service()) fatal("link to file services not set!!\n");

  // sets the pop ptr to a sub sampled pop, if sub sampling happened
  _pop = get_service()->getSampledPop();

  if(_output_option == "plink")
    write_PLINK();
  else
    write_TABLE();


  // reset to pop ptr to main pop:
  _pop = get_service()->get_pop_ptr();

}
// ----------------------------------------------------------------------------------------
// write_TABLE
// ----------------------------------------------------------------------------------------
void TTQuantiFH::write_TABLE()
{
  std::string filename = get_filename();

  std::ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());

#ifdef _DEBUG_
  message("TTQuantiFH::write_TABLE (%s)\n", filename.c_str());
#endif

  //print the genotype at each locus
  unsigned int print_gene = 0;

  if(_output_option == "genotypes" || _output_option == "genotype")
    print_gene = 1;
  else if(_output_option == "snp_genotypes" || _output_option == "snp_genotype")
    print_gene = 2;


  //print the genotypic value of the individual in sus of the phenotype
  bool print_genotype = (!_FHLinkedTrait->get_env_var().empty());

  bool print_additive_genotype = (_FHLinkedTrait->get_dominance_model() != 0);


  // First column is the patch ID:
  FILE<<"pop ";

  // print the allelic values?
  if(print_gene) {

    // we print allelic values ordered trait:locus, alleles at loci affecting one trait are grouped
    for(unsigned int k = 0; k < _FHLinkedTrait->get_num_traits() ; k++) {  //_FHLinkedTrait->get_num_traits()
      for(unsigned int l = 0, LOCUS; l < _FHLinkedTrait->get_num_locus(k) ; l++) {   //_FHLinkedTrait->getnumLocus()

        LOCUS = _FHLinkedTrait->get_locus_ID(l, k) + 1;

        if(print_gene == 1) {
          // "x" maternally inherited, "y" paternally inherited
          FILE<<"t"<<k+1<<"l"<< LOCUS <<"x "<<"t"<<k+1<<"l"<< LOCUS <<"y ";

        } else { // means > 1

          //check allele model:
          if(_FHLinkedTrait->get_allele_model() > 1)
            fatal("trait quant output::SNP genotypes can only be printed for di-allelic loci.\n");

          // snp-encoded genotypes: 0, 1, 2
          FILE<<"t"<<k+1<<"l"<< LOCUS <<" ";
        }
      }
    }
  }

  for(unsigned int k = 0; k < _FHLinkedTrait->get_num_traits(); k++) {
    FILE<<"P"<<k+1<< " ";
    if(print_genotype) FILE<<"G"<<k+1<< " ";
    if(print_additive_genotype) FILE<<"A"<<k+1<< " ";
  }

  FILE<<"age sex home ped isMigrant father mother ID\n";

  // add the dominance effects if any:
  if(_FHLinkedTrait->get_dominance_model() != 0 && print_gene) {
    FILE<< "NA ";
    for(unsigned int k = 0; k < _FHLinkedTrait->get_num_traits(); k++) {
      for(unsigned int l = 0, LOCUS; l < _FHLinkedTrait->get_num_locus(k); l++) {

        LOCUS = _FHLinkedTrait->get_locus_ID(l, k);

        if(print_gene == 1) {
          FILE << _FHLinkedTrait->get_dominance(LOCUS, k) << " NA ";
        } else {
          FILE << _FHLinkedTrait->get_dominance(LOCUS, k) << " ";
        }
      }
    }

    FILE << "NA "; //phenotype
    if(print_genotype) FILE<<"NA ";
    if(print_additive_genotype) FILE<<"NA ";
    FILE << "NA NA NA NA NA NA NA NA\n";
  }

  age_t pop_age = _pop->getCurrentAge(); //flag telling which age class should contain individuals

  //we print anything that is present in the pop:
  if( (pop_age & OFFSPRG) != 0) {
    print(FILE, FEM, OFFSx, print_gene, print_genotype, print_additive_genotype);
    print(FILE, MAL, OFFSx, print_gene, print_genotype, print_additive_genotype);
  }
  if( (pop_age & ADULTS) != 0) {
    print(FILE, FEM, ADLTx, print_gene, print_genotype, print_additive_genotype);
    print(FILE, MAL, ADLTx, print_gene, print_genotype, print_additive_genotype);
  }

  FILE.close();
}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTQuantiFH::print(ofstream& FH, sex_t SEX, age_idx Ax, unsigned int print_gene, bool print_genotype, bool print_additive_genotype)
{
  int patchNbr = _pop->getPatchNbr();
  Patch* current_patch;
  Individual* ind;
  TTQuanti* trait;
  TTQuanti* DA_trait;

  double* Tval;
 // double **genes;
//  const TMatrix& allele_values = _FHLinkedTrait->get_diallele_values();
  unsigned int pos, nb_trait=_FHLinkedTrait->get_num_traits(); //, nb_locus = _FHLinkedTrait->get_num_locus();

  for(int i = 0; i < patchNbr; i++) {

    current_patch = _pop->getPatch(i);

    for(unsigned int j = 0, size = current_patch->size(SEX, Ax); j < size; j++) {

      ind = current_patch->get(SEX, Ax, j);
      trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));

      FH<<current_patch->getID() +1<<" ";


      if(print_gene){

        FH.precision(6);

        for(unsigned int k = 0; k < nb_trait; k++) {
          for(unsigned int l = 0; l < _FHLinkedTrait->get_num_locus(k); l++) {

            pos = _FHLinkedTrait->get_locus_seq_pos(l, k);

            if(print_gene == 1) {

              FH << trait->get_allele_value(pos, FEM) <<" "
                 << trait->get_allele_value(pos, MAL) <<" ";

            } else { // not 0, not 1, must be 2 or more

              //SNP genotypes, for di-allelic loci only (checked already)

              //cast to diallelic trait

              DA_trait = dynamic_cast<TTQuanti*>(trait);

              FH << DA_trait->get_allele_bit(pos, FEM) + DA_trait->get_allele_bit(pos, MAL) << " ";

            }
          }
        }
      }

      FH.precision(4);

      Tval = (double*)trait->getValue();

      for(unsigned int k = 0; k < nb_trait; k++) {
        FH<<Tval[k]<<" ";
        if(print_genotype) FH << trait->get_full_genotype(k) << " ";
        if(print_additive_genotype) FH << trait->get_additive_genotype(k) << " ";
      }

      FH<<Ax<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
          << (ind->getFather() && ind->getMother() ?
              (ind->getFather()->getHome()!= current_patch->getID() ) + (ind->getMother()->getHome()!= current_patch->getID() ) : 0)
              <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
    }
  }
}

// ----------------------------------------------------------------------------------------
// write_PLINK
// ----------------------------------------------------------------------------------------
void TTQuantiFH::write_PLINK ()
{
  if(_FHLinkedTrait->get_allele_model() > 1)
    fatal("PLINK file output for the quanti trait is only possible for di-allelic loci.\n");

  unsigned int patchNbr = _pop->getPatchNbr();
  Patch* current_patch;

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + "-quanti.ped";

  // the PED file -------------------------------------------------------------------------
  ofstream PED (filename.c_str(), ios::out);

  if(!PED) fatal("could not open plink .ped output file!!\n");

#ifdef _DEBUG_
  message("TTQuantiFH::write_PLINK (%s)\n",filename.c_str());
#endif

  for (unsigned int i = 0; i < patchNbr; ++i) {

    current_patch = _pop->getPatch(i);

    if( _pop->getCurrentAge() & ADULTS)
      print_PLINK_PED(PED, ADLTx, current_patch);

    if( _pop->getCurrentAge() & OFFSPRG)
      print_PLINK_PED(PED, OFFSx, current_patch);

  }

  PED.close();

  // the FAM file -------------------------------------------------------------------------
  // we write the .fam file only when more than one trait; phenotype columns are added here

  if(_FHLinkedTrait->get_num_traits() > 1) {

    filename = get_path() + this->get_service()->getGenerationReplicateFileName() + "-quanti.fam";

    ofstream FAM (filename.c_str(), ios::out);

    if(!FAM) fatal("could not open plink .fam output file!!\n");

#ifdef _DEBUG_
    message("TTQuantiFH::write_PLINK (%s)\n",filename.c_str());
#endif

    for (unsigned int i = 0; i < patchNbr; ++i) {

      current_patch = _pop->getPatch(i);

      if( _pop->getCurrentAge() & ADULTS)
        print_PLINK_FAM(FAM, ADLTx, current_patch);

      if( _pop->getCurrentAge() & OFFSPRG)
        print_PLINK_FAM(FAM, OFFSx, current_patch);
    }

    FAM.close();
  }

  // the MAP file -------------------------------------------------------------------------
  // !! careful here with pleiotropy, same locus will be registered for each trait it affects
  // output for pleiotropic locis has not be tested with PLINK

  filename = get_path() + this->get_service()->getGenerationReplicateFileName() + "-quanti.map";

  ofstream MAP (filename.c_str(), ios::out);

  if(!MAP) fatal("could not open plink .map output file!!\n");

#ifdef _DEBUG_
  message("TTQuantiFH::write_PLINK (%s)\n",filename.c_str());
#endif


  if( _has_genetic_map ) {

    unsigned int nb_locus = _FHLinkedTrait->get_num_locus();

    double **map;
    map = new double* [nb_locus];
    for(unsigned int k = 0; k < nb_locus; ++k)
      map[k] = new double[2]; // [0]: chr; [1]: map pos in cM

    _FHLinkedTrait->_map.getGeneticMap(trait_t(_FHLinkedTrait->get_type()), map, nb_locus);

    for(unsigned int k = 0; k < _FHLinkedTrait->get_num_traits() ; ++k) {
      for (unsigned int l = 0, LOCUS; l < _FHLinkedTrait->get_num_locus(k); ++l) { // this will give the locus ID

        LOCUS = _FHLinkedTrait->get_locus_ID(l, k);

        // MAP FORMAT (PLINK1.9): chrmsm ID; Loc ID; position (cM); bp ID
        MAP <<map[ LOCUS ][FEM]+1
            <<" T"<< k + 1 <<"loc"<< LOCUS + 1 <<" "
            <<map[LOCUS][MAL]<<" "<< LOCUS + 1 <<endl;

      }
    }


    for(unsigned int k = 0; k < nb_locus; ++k) delete [] map[k];
    delete [] map;

  } else { // trait didn't register a genetic map, loci are unlinked (free recombination)

    // we're gonna set all loci on a single chrmsme, but 50M apart
    for(unsigned int k = 0; k < _FHLinkedTrait->get_num_traits() ; ++k) {  //_FHLinkedTrait->get_num_traits()
      for (unsigned int l = 0, LOCUS; l < _FHLinkedTrait->get_num_locus(k); ++l) { // this will give the locus ID

        LOCUS = _FHLinkedTrait->get_locus_ID(l, k) + 1;

        // write: chromosome, locus name, map position, locus number
        MAP<< 1 <<" T"<<k+1<<"loc"<< LOCUS <<" "<< l*5000.0 + 1.0 <<" "<< LOCUS <<endl;

      }
    }

  }
  MAP.close();

}
// ----------------------------------------------------------------------------------------
// print PED
// ----------------------------------------------------------------------------------------
void TTQuantiFH::print_PLINK_PED(ofstream& FH, age_idx Ax, Patch *patch)
{
  Individual *ind;
//  double** seq;
  TTQuanti* trait;
  char BASE[2] = {'A','G'};
//  const TMatrix& ref_all = _FHLinkedTrait->get_diallele_values();
  unsigned int nb_trait = _FHLinkedTrait->get_num_traits(), pos;

  // SPECIFICATION FOR THE .fam FILE = 6 first values in .ped files:
  //  .fam (PLINK sample information file)
  //
  //  Sample information file accompanying a .bed binary genotype table.
  //  Also generated by "--recode lgen" and "--recode rlist".
  //
  //  A text file with no header line, and one line per sample with the following six fields:
  //
  //      1. Family ID ('FID')
  //      2. Within-family ID ('IID'; cannot be '0')
  //      3. Within-family ID of father ('0' if father isn't in dataset)
  //      4. Within-family ID of mother ('0' if mother isn't in dataset)
  //      5. Sex code ('1' = male, '2' = female, '0' = unknown)
  //      6. Phenotype value ('1' = control, '2' = case, '-9'/'0'/non-numeric = missing data if case/control)
  //
  //  If there are any numeric phenotype values other than {-9, 0, 1, 2}, the phenotype is interpreted as a quantitative trait instead of case/control status. In this case, -9 normally still designates a missing phenotype; use --missing-phenotype if this is problematic.


  // here, we save the phenotypic value of the first trait by default
  // the complete set of phenotypic values for all traits is saved in the .fam file

  for (unsigned int j = 0; j < patch->size(FEM, Ax); ++j) {

    ind = patch->get(FEM, Ax, j);

    FH<<"fam"<<ind->getHome()+1<<" "<<ind->getID()+1<<" 0 0" //<<ind->getFatherID()<<" "<<ind->getMotherID() //not in file for adults
        <<" 2 "<<((double*)ind->getTraitValue(_FHLinkedTraitIndex))[0]<<" ";

    trait = dynamic_cast<TTQuanti*>(ind->getTrait(_FHLinkedTraitIndex));

    if(!trait) fatal("TTQuantiFH::print_PLINK_PED::received NULL ptr when accessing di-allelic quantitative trait in individual \n");

    for(unsigned int k = 0; k < nb_trait; ++k) {
      for (unsigned int l = 0; l < _FHLinkedTrait->get_num_locus(k); ++l) {

        pos = _FHLinkedTrait->get_locus_seq_pos(l, k);


        FH << BASE[ trait->get_allele_bit(pos, FEM)] << " "
           << BASE[ trait->get_allele_bit(pos, MAL)] << " ";

      }
    }

    FH <<std::endl;

  }

  for (unsigned int j = 0; j < patch->size(MAL, Ax); ++j) {

    ind = patch->get(MAL, Ax, j);

    FH<<"fam"<<ind->getHome()+1<<" "<<ind->getID()+1<<" 0 0"  //<<ind->getFatherID()<<" "<<ind->getMotherID()
        <<" 1 "<<((double*)ind->getTraitValue(_FHLinkedTraitIndex))[0]<<" ";

    trait = dynamic_cast<TTQuanti*>(ind->getTrait(_FHLinkedTraitIndex));

    for(unsigned int k = 0; k < nb_trait; ++k) {
      for (unsigned int l = 0; l < _FHLinkedTrait->get_num_locus(k); ++l) {

        pos = _FHLinkedTrait->get_locus_seq_pos(l, k);

        FH << BASE[ trait->get_allele_bit(pos, FEM)] << " "
           << BASE[ trait->get_allele_bit(pos, MAL)] << " ";

      }
    }
    FH<<std::endl;

  }
}
// ----------------------------------------------------------------------------------------
// print FAM
// ----------------------------------------------------------------------------------------
void TTQuantiFH::print_PLINK_FAM(ofstream& FH, age_idx Ax, Patch *patch)
{
  Individual *ind;
  unsigned int nb_trait = _FHLinkedTrait->get_num_traits();

  // SPECIFICATION FOR THE .fam FILE = 6 first values in .ped files:
  //  .fam (PLINK sample information file)
  //
  //  Sample information file accompanying a .bed binary genotype table.
  //  Also generated by "--recode lgen" and "--recode rlist".
  //
  //  A text file with no header line, and one line per sample with the following six fields:
  //
  //      1. Family ID ('FID')
  //      2. Within-family ID ('IID'; cannot be '0')
  //      3. Within-family ID of father ('0' if father isn't in dataset)
  //      4. Within-family ID of mother ('0' if mother isn't in dataset)
  //      5. Sex code ('1' = male, '2' = female, '0' = unknown)
  //      6. Phenotype value ('1' = control, '2' = case, '-9'/'0'/non-numeric = missing data if case/control)
  //
  //  If there are any numeric phenotype values other than {-9, 0, 1, 2}, the phenotype is interpreted as a
  //  quantitative trait instead of case/control status. In this case, -9 normally still designates a missing
  //  phenotype; use --missing-phenotype if this is problematic.


  // here, we save the phenotypic value of the first trait by default
  // the complete set of phenotypic values for all traits is saved in the .fam file

  for (unsigned int j = 0; j < patch->size(FEM, Ax); ++j) {

    ind = patch->get(FEM, Ax, j);

    FH<<"fam"<< ind->getHome()+1
        <<" "<< ind->getID()+1
        <<" 0 0" //<<ind->getFatherID()<<" "<<ind->getMotherID() //not in file for adults
        <<" 2";

    for(unsigned int k = 0; k < nb_trait; ++k) {
      FH << " " << ((double*)ind->getTraitValue(_FHLinkedTraitIndex))[k];
    }

    FH <<std::endl;

  }

  for (unsigned int j = 0; j < patch->size(MAL, Ax); ++j) {

    ind = patch->get(MAL, Ax, j);

    FH<<"fam"<< ind->getHome()+1
        <<" "<< ind->getID()+1
        <<" 0 0"  //<<ind->getFatherID()<<" "<<ind->getMotherID()
        <<" 1";

    for(unsigned int k = 0; k < nb_trait; ++k) {
      FH << " " << ((double*)ind->getTraitValue(_FHLinkedTraitIndex))[k];
    }

    FH<<std::endl;

  }
}
// ----------------------------------------------------------------------------------------
// FHread
// ----------------------------------------------------------------------------------------
void TTQuantiFH::FHread (string& filename)
{
//  unsigned int nb_locus = _FHLinkedTrait->get_num_locus();
  unsigned int nb_trait = _FHLinkedTrait->get_num_traits();
  unsigned int seqLength = _FHLinkedTrait->get_seq_length();
  bool has_genotype = (!_FHLinkedTrait->get_env_var().empty());
  bool has_additive_genotype = (_FHLinkedTrait->get_dominance_model() != 0);

  unsigned int patchNbr = _pop->getPatchNbr();

  TTQuanti_continuous* trait;
  TTQuanti* DA_trait;

  ifstream FILE(filename.c_str(),ios::in);

  if(!FILE) fatal("could not open QUANTI input file \"%s\"\n",filename.c_str());

  unsigned int age, sex, ped, origin, dummy;
  unsigned int loc;
  age_idx stagex;
  unsigned int pop;
//  age_idx agex;
  Individual *ind;
  double all0, all1, pheno, geno;
  double *seq[2];
  seq[0] = new double [seqLength];
  seq[1] = new double [seqLength];

  unsigned char *binseq[2];
  binseq[0] = new unsigned char [seqLength];
  binseq[1] = new unsigned char [seqLength];

  int lnbr = 1;

  // swallow the header
  FILE.ignore(std::numeric_limits<std::streamsize>::max(), '\n');

  // swallow the second line if it stores the dominance effects:
  if(has_additive_genotype)
    FILE.ignore(std::numeric_limits<std::streamsize>::max(), '\n');

  string str;

  while(FILE>>pop) {

    if(FILE.bad()) {
      error("Reading input genotypes from \"%s\" failed at line %i.\n",filename.c_str(), lnbr);
      FILE.clear();
      FILE >> str;
      fatal("Expecting population number as first element on the line, but received this: %s \n", str.c_str());
    }

    if(pop > patchNbr)
      fatal("Patch number found in file exceeds number of patches in the population.\n");

    for(unsigned int k = 0; k < nb_trait; ++k) {
      for(unsigned int i = 0; i < _FHLinkedTrait->get_num_locus(k); ++i) {

        loc = _FHLinkedTrait->get_locus_seq_pos(i, k);

        FILE>>all0>>all1;

        if(FILE.bad())
          fatal("Reading input genotypes from \"%s\" failed at line %i.\n",filename.c_str(), lnbr);

        seq[0][loc] = all0;
        seq[1][loc] = all1;
      }
    }


    for(unsigned int k = 0; k < nb_trait; k++) {
      FILE >> pheno;                   //read phenotypic value
      if(has_genotype) FILE >> geno;   // genotypic values, only present if trait is influenced by env. var.
      if(has_additive_genotype) FILE >> geno; // geno unused;
    }

    // read extra fields
    FILE >> age >> sex >> origin >> ped >> dummy >> dummy >> dummy >> dummy;

    stagex = age_idx(age);

    ind = _pop->makeNewIndividual(0, 0, sex_t(sex), origin - 1);
    ind->setPedigreeClass((unsigned char)ped);
    ind->setAge(age);

    if(_FHLinkedTrait->get_allele_model() > 1) {

      trait = dynamic_cast<TTQuanti_continuous*> (ind->getTrait(_FHLinkedTraitIndex));
      trait->set_sequence((void**)seq);
      trait->set_value();

    } else {

      DA_trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));

      //have to make a binary sequence out of the data read:
      for (unsigned int l = 0; l < seqLength; ++l) {

        binseq[0][l] = (seq[0][l] != _FHLinkedTrait->get_seq_diallele_value(l, 0));
        binseq[1][l] = (seq[1][l] != _FHLinkedTrait->get_seq_diallele_value(l, 0));

      }

      DA_trait->set_sequence((void**)binseq);
      DA_trait->set_value();
    }


    //      ind->show_up();

    _pop->getPatch(pop-1)->add(sex_t(sex), stagex, ind);

    lnbr++;
  }


  FILE.close();

  delete seq[0];
  delete seq[1];
  delete binseq[0];
  delete binseq[1];
}

// ----------------------------------------------------------------------------------------
// TTQFreqExtractor::resetTable
// ----------------------------------------------------------------------------------------
void TTQFreqExtractor::resetTable()
{
  if(_records.size() != 0) _records.clear();
}
// ----------------------------------------------------------------------------------------
// TTQFreqExtractor::FHwrite
// ----------------------------------------------------------------------------------------
void TTQFreqExtractor::FHwrite()
{
  // make sure we don't use a sub-sampled pop
  Metapop* pop = get_service()->get_pop_ptr();
  int patchNbr = pop->getPatchNbr();
  Patch* current_patch;
  Individual* ind;
  TTQuanti* trait;

  const TMatrix& snp_allele = _FHLinkedTrait->get_diallele_values();


  unsigned int loc, rec;
  unsigned int nb_trait = _FHLinkedTrait->get_num_traits();
  unsigned int seqLength = _FHLinkedTrait->get_seq_length();


  ostringstream REC;
  string current;

  //first generation to record, build the record table;

  if(pop->getCurrentGeneration() == this->get_GenerationOccurrence() ||
      pop->getCurrentGeneration() == 1) {

    resetTable();

    //create header
    _records.push_back("pop trait locus allele g" + tstring::int2str(pop->getCurrentGeneration()));

    for(int i = 0; i < patchNbr; i++)
      for(unsigned int k = 0; k < nb_trait; k++) {
        for(unsigned int l = 0, LOCUS; l < _FHLinkedTrait->get_num_locus(k); l++) {

          LOCUS = _FHLinkedTrait->get_locus_ID(l,k);

          REC<<i+1<<" "<<k+1<<" "<<LOCUS+1<<" "<<snp_allele.get( LOCUS, 0);  //only '+' or 'A' allele

          _records.push_back(REC.str());

          REC.str("");

        }
      }

  } else { //add a 'column' for each generation recorded

    current =  _records[0];

    _records[0] = current + " g" + tstring::int2str(pop->getCurrentGeneration());
  }


  //ONLY IMPLEMENTED FOR DIALLELIC LOCI!

#ifdef _DEBUG_
  message("TTQFreqExtractor::compute allele frequencies\n");
#endif

  // we are calculating allele frequencies of the whole set of alleles
  // thus also considers cases with pleiotropy
  vector<double> snp_tab(seqLength, 0.0);

  rec = 1;
  for(int i = 0; i < patchNbr; i++) {

    current_patch = pop->getPatch(i);

    snp_tab.assign(seqLength, 0.0);

    // cycle through whole population
    for(unsigned int s = 0; s < 2; ++s) {

      for(unsigned int j = 0, size = current_patch->size(sex_t(s), ADLTx); j < size; ++j) {

        ind = current_patch->get(sex_t(s), ADLTx, j);

        trait = dynamic_cast<TTQuanti*>(ind->getTrait(_FHLinkedTraitIndex));

        //compute allele freq at all positions, we count allele 1 for 'q' (freq 'p' is for trait-increasing allele 0)
        for(unsigned int i = 0; i < seqLength; ++i) {
          snp_tab[i] +=  trait->get_allele_bit(i, 0) + trait->get_allele_bit(i, 1);
        }

      }
    }

    double inv2N = 1.0 / double(2*current_patch->size(ADLTx));

    //calculate and record frequencies
    for(unsigned int k = 0; k < nb_trait; k++) {
      for(unsigned int l = 0; l < _FHLinkedTrait->get_num_locus(k); l++) {

        loc = _FHLinkedTrait->get_locus_seq_pos(l,k);

        assert(rec < _records.size());

        current = _records[ rec ];

        _records[ rec ] = _records[ rec ] + " " + tstring::dble2str(1.0 - (snp_tab[loc] * inv2N) ); // we report 'p' (1-q)

        rec++;
      }
    }
  }

  if(pop->getCurrentGeneration() == pop->getGenerations() ) { //have we reached the last generation?

    std::string filename = get_path() + get_service()->getReplicateFileName() + get_extension();
    std::ofstream FILE ;

    //open for writing
    FILE.open(filename.c_str(), ios::out);

#ifdef _DEBUG_
  message("TTQFreqExtractor::FHwrite (%s)\n",filename.c_str());
#endif

    if(!FILE) fatal("Trait quanti could not open output file: \"%s\"\n",filename.c_str());

    for(unsigned int i = 0; i < _records.size(); ++i)
      FILE<<_records[i]<<endl;

    FILE.close();
  }
}


// ----------------------------------------------------------------------------------------
// TTOhtaStats::FHwrite
// ----------------------------------------------------------------------------------------
void TTQOhtaStats::FHwrite()
{
  Metapop* pop = get_pop_ptr();
  int patchNbr = pop->getPatchNbr();
  unsigned int nb_trait = _FHLinkedTrait->get_num_traits();
  unsigned int nb_locus = _FHLinkedTrait->get_num_locus();

  //  Output Ohta stats :
  //    Only if pop alive
  //    Only for diallelic mutation models
  //    Only for a single trait
  //    Only for multi-population scenarios
  if ((!pop->isAlive()) || (_FHLinkedTrait->get_allele_model() > 2)
        || (nb_trait > 1) || (patchNbr < 2))
    return;

  _pairwiseCombs.copy(nChooseKVec(nb_locus, 2));

  unsigned int num_comb = _pairwiseCombs.nrows();

  ostringstream REC;
  Individual* ind;
  Patch* current_patch;
//  double **snp_allele = _FHLinkedTrait->get_allele_values();
  vector<double> Dis(num_comb, 0.0),
                 Dst(num_comb, 0.0),
                 Disp(num_comb, 0.0),
                 Dstp(num_comb, 0.0);

  vector< vector<double> > rSquare =  vector< vector<double> > (patchNbr, vector<double>(num_comb, 0.0));

  vector<bool> NA(num_comb, false);
  vector<string> Gtypes, Htypes;
  Gtypes.push_back("A"); Gtypes.push_back("a"); Gtypes.push_back("B"); Gtypes.push_back("b");
  Htypes.push_back("AB"); Htypes.push_back("aB"); Htypes.push_back("Ab"); Htypes.push_back("ab");
  int total_size = 0;
  vector<int> patchSizes(patchNbr, 0);

  for(int patch = 0; patch < patchNbr; patch++) {
    current_patch = pop->getPatch(patch);
    patchSizes[patch] = 2 * (current_patch->size(FEM, ADLTx) + current_patch->size(MAL, ADLTx));
    if(!patchSizes[patch])
      fatal("TTQOhtaStats::FHwrite() One of the patches is void of adults\n");
    total_size += patchSizes[patch];
  }


  //  cycling through all pairwise locus combinations
  for (size_t pcomb = 0; pcomb < num_comb; pcomb++) {

    size_t loc1 = _pairwiseCombs.get(pcomb,0),
           loc2 = _pairwiseCombs.get(pcomb,1);

    double **genes;
    map< string, double> meanGenoFreqMap;
    map< string, double> meanHapFreqMap;
    vector< map< string, double > > genoFreqMap = vector< map< string, double > >(patchNbr, map< string, double >());
    vector< map< string, double > > hapFreqMap = vector< map< string, double > >(patchNbr, map< string, double >());
    string twoLocHap;

    double refLoc1, refLoc2;
    current_patch = pop->getPatch(0);
    ind = current_patch->get(FEM, ADLTx, 0);
    genes = (double**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
    //  reference alleles from the first female adult of the first patch
    refLoc1 = genes[0][loc1];
    refLoc2 = genes[0][loc2];
    //  reference alleles from the quanti_allele_value setting
//    refLoc1 = snp_allele[loc1][0];
//    refLoc2 = snp_allele[loc2][0];

    for(int patch = 0; patch < patchNbr; patch++) {
      current_patch = pop->getPatch(patch);

      //  All adult females in a patch
      for(unsigned int j = 0, size = current_patch->size(FEM, ADLTx); j < size; j++) {
        ind = current_patch->get(FEM, ADLTx, j);
        genes = (double**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

        //  Homologous copy 1
        //  locus 1
        if (genes[0][loc1] == refLoc1) {
          ++genoFreqMap[patch]["A"];
          twoLocHap = "A";
        }
        else {
          ++genoFreqMap[patch]["a"];
          twoLocHap = "a";
        }

        //  locus 2
        if (genes[0][loc2] == refLoc2) {
          ++genoFreqMap[patch]["B"];
          twoLocHap += "B";
        }
        else {
          ++genoFreqMap[patch]["b"];
          twoLocHap += "b";
        }

        ++hapFreqMap[patch][twoLocHap];

        //  Homologous copy 2
        //  locus 1
        if (genes[1][loc1] == refLoc1) {
          ++genoFreqMap[patch]["A"];
          twoLocHap = "A";
        }
        else {
          ++genoFreqMap[patch]["a"];
          twoLocHap = "a";
        }

        //  locus 2
        if (genes[1][loc2] == refLoc2) {
          ++genoFreqMap[patch]["B"];
          twoLocHap += "B";
        }
        else {
          ++genoFreqMap[patch]["b"];
          twoLocHap += "b";
        }

        ++hapFreqMap[patch][twoLocHap];
      } //  All females

      //  All adult males in a patch
      for(unsigned int j = 0, size = current_patch->size(MAL, ADLTx); j < size; j++) {
        ind = current_patch->get(MAL, ADLTx, j);
        genes = (double**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

        //  Homologous copy 1
        //  locus 1
        if (genes[0][loc1] == refLoc1) {
          ++genoFreqMap[patch]["A"];
          twoLocHap = "A";
        }
        else {
          ++genoFreqMap[patch]["a"];
          twoLocHap = "a";
        }

        //  locus 2
        if (genes[0][loc2] == refLoc2) {
          ++genoFreqMap[patch]["B"];
          twoLocHap += "B";
        }
        else {
          ++genoFreqMap[patch]["b"];
          twoLocHap += "b";
        }

        ++hapFreqMap[patch][twoLocHap];

        //  Homologous copy 2
        //  locus 1
        if (genes[1][loc1] == refLoc1) {
          ++genoFreqMap[patch]["A"];
          twoLocHap = "A";
        }
        else {
          ++genoFreqMap[patch]["a"];
          twoLocHap = "a";
        }

        //  locus 2
        if (genes[1][loc2] == refLoc2) {
          ++genoFreqMap[patch]["B"];
          twoLocHap += "B";
        }
        else {
          ++genoFreqMap[patch]["b"];
          twoLocHap += "b";
        }

        ++hapFreqMap[patch][twoLocHap];
      } //  All males

      for (size_t geno = 0; geno < Gtypes.size(); geno++) {
        genoFreqMap[patch][Gtypes[geno]] /= patchSizes[patch];
        meanGenoFreqMap[Gtypes[geno]] += genoFreqMap[patch][Gtypes[geno]];
      }

      for (size_t hap = 0; hap < Htypes.size(); hap++) {
        hapFreqMap[patch][Htypes[hap]] /= patchSizes[patch];
        meanHapFreqMap[Htypes[hap]] += hapFreqMap[patch][Htypes[hap]];
      }
    } //  All patches

    //  condition valid only for TWO patches! Needs to be extended...
    if ((genoFreqMap[0]["A"] == genoFreqMap[1]["A"]) || (genoFreqMap[0]["B"] == genoFreqMap[1]["B"]))
      NA[pcomb] = true;

    if (!NA[pcomb]) {
      for (size_t geno = 0; geno < Gtypes.size(); geno++)
        meanGenoFreqMap[Gtypes[geno]] /= patchNbr;

      for (size_t hap = 0; hap < Htypes.size(); hap++)
        meanHapFreqMap[Htypes[hap]] /= patchNbr;

      for(int patch = 0; patch < patchNbr; patch++) {
        for (size_t hap = 0; hap < Htypes.size(); hap++) {
          //  Ohta (1982), Eq. 10
          Dis[pcomb] += pow(hapFreqMap[patch][Htypes[hap]] -
                            (genoFreqMap[patch][Htypes[hap].substr(0,1)] * genoFreqMap[patch][Htypes[hap].substr(1,1)]), 2);

          //  Ohta (1982), Eq. 11
          Dst[pcomb] += pow((genoFreqMap[patch][Htypes[hap].substr(0,1)] * genoFreqMap[patch][Htypes[hap].substr(1,1)]) -
                            (meanGenoFreqMap[Htypes[hap].substr(0,1)] * meanGenoFreqMap[Htypes[hap].substr(1,1)]), 2);

          //  Ohta (1982), Eq. 12
          Disp[pcomb] += pow(hapFreqMap[patch][Htypes[hap]] - meanHapFreqMap[Htypes[hap]], 2);

          //  Ohta (1982), Eq. 13
          Dstp[pcomb] += pow(meanHapFreqMap[Htypes[hap]] -
                             (meanGenoFreqMap[Htypes[hap].substr(0,1)] * meanGenoFreqMap[Htypes[hap].substr(1,1)]), 2);
        }

        double denom = genoFreqMap[patch]["A"] * genoFreqMap[patch]["a"] * genoFreqMap[patch]["B"] * genoFreqMap[patch]["b"];
        if (denom == 0.0)
          rSquare[patch][pcomb] = 0;
        else
          rSquare[patch][pcomb] = pow(hapFreqMap[patch]["AB"] - genoFreqMap[patch]["A"]*genoFreqMap[patch]["B"], 2)
                            / denom;
      }

      //  Ohta (1982), Eq. 10-13
      Dis[pcomb] /= patchNbr;
      Dst[pcomb] /= patchNbr;
      Disp[pcomb] /= patchNbr;
      Dstp[pcomb] /= patchNbr;
    }

//    cout << "\nLocus " << loc1+1 << " and locus " << loc2+1 << endl;
//    cout << "\"A allele\" : " << refLoc1 << "\n\"B allele\" : " << refLoc2 << endl;
//    for(int patch = 0; patch < patchNbr; patch++) {
//      cout << "Patch " << patch+1 << endl;
//      for (size_t geno = 0; geno < Gtypes.size(); geno++)
//        cout << Gtypes[geno] << " : " << genoFreqMap[patch][Gtypes[geno]] << endl;
//      for (size_t hap = 0; hap < Htypes.size(); hap++)
//        cout << Htypes[hap] << " : " << hapFreqMap[patch][Htypes[hap]] << endl;
//      for (size_t hap = 0; hap < Htypes.size(); hap++)
//        cout << "Exp_" << Htypes[hap].substr(0,1) << Htypes[hap].substr(1,1) << " : " << (genoFreqMap[patch][Htypes[hap].substr(0,1)] * genoFreqMap[patch][Htypes[hap].substr(1,1)]) << endl;
//    }
//    cout << "*****************" << endl;
//    for (size_t geno = 0; geno < Gtypes.size(); geno++)
//      cout << Gtypes[geno] << " : " << meanGenoFreqMap[Gtypes[geno]] << endl;
//    for (size_t hap = 0; hap < Htypes.size(); hap++)
//      cout << Htypes[hap] << " : " << meanHapFreqMap[Htypes[hap]] << endl;
//    for (size_t hap = 0; hap < Htypes.size(); hap++)
//      cout << "Exp_" << Htypes[hap].substr(0,1) << Htypes[hap].substr(1,1) << " : " << (meanGenoFreqMap[Htypes[hap].substr(0,1)] * meanGenoFreqMap[Htypes[hap].substr(1,1)]) << endl;
//    cout << "*****************" << endl;

  } //  All pairwise locus combinations

  string filename = get_filename();
  ofstream FILE;

  //open file for writing
  FILE.open(filename.c_str(), ios::out);

  if(!FILE) fatal("Trait quanti could not open output file: \"%s\"\n",filename.c_str());

  // currently removing the output of the epistatic effects from the Ohta stat output

//  FILE << "loc1\tloc2\tEij\tDst\tDis\tDstp\tDisp";

  FILE << "loc1\tloc2\tDst\tDis\tDstp\tDisp";

  for(int patch = 0; patch < patchNbr; patch++)
    FILE << "\tr_" << patch+1;
  FILE << endl;

//  if (_FHLinkedTrait->do_epistasis()) {
//    for (size_t pcomb = 0; pcomb < _pairwiseCombs.size(); pcomb++) {
//      if (!NA[pcomb]) {
//        FILE << _pairwiseCombs[pcomb][0]+1 << "\t" << _pairwiseCombs[pcomb][1]+1 << "\t"
////             << (*epiCoefs)[pcomb] << "\t"
//             << Dst[pcomb] << "\t" << Dis[pcomb] << "\t" << Dstp[pcomb] << "\t" << Disp[pcomb];
//        for(int patch = 0; patch < patchNbr; patch++)
//          FILE << "\t" << rSquare[patch][pcomb];
//        FILE << endl;
//      }
//    }
//  }
//  else {
    for (size_t pcomb = 0; pcomb < num_comb; pcomb++) {
      if (!NA[pcomb]) {
        FILE << _pairwiseCombs.get(pcomb,0)+1 << "\t" << _pairwiseCombs.get(pcomb,1)+1 << "\t"
//             << "0\t"
             << Dst[pcomb] << "\t" << Dis[pcomb] << "\t" << Dstp[pcomb] << "\t" << Disp[pcomb];
        for(int patch = 0; patch < patchNbr; patch++)
          FILE << "\t" << rSquare[patch][pcomb];
        FILE << endl;
      }
    }
//  }

  FILE.close();
}
