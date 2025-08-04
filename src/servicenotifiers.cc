/** $Id: servicenotifiers.cc,v 1.12 2018/09/28 14:55:52 fred Exp $
*
*  @file servicenotifiers.cc
*  Nemo2
*
*  Copyright (C) 2008-2011 Frederic Guillaume
*   frederic.guillaume@ieu.uzh.ch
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
*  Created on @date 31.12.2008
*  @author fred
*/

#include <iostream>
#include <iomanip>
#include "servicenotifiers.h"
#include "metapop.h"
#include "Uniform.h"
#include "output.h"
#include "simenv.h"
#include "tstring.h"
#include <numeric>

// ------------------------------------------------------------------------------

//                         LCE_ParamUpdaterNotifier/

// ----------------------------------------------------------------------------------------
// LCE_ParamUpdaterNotifier::execute
// ----------------------------------------------------------------------------------------
void LCE_ParamUpdaterNotifier::execute ()
{
#ifdef _DEBUG_
  message("LCE_ParamUpdaterNotifier::execute (gen: %i rpl: %i)\n",
		  this->get_pop_ptr()->getCurrentGeneration(),
		  this->get_pop_ptr()->getCurrentReplicate());
#endif
  _manager->notify( _popPtr->getCurrentGeneration() );
}

// ------------------------------------------------------------------------------

//                         LCE_FileServicesNotifier/

// ----------------------------------------------------------------------------------------
// LCE_FileServicesNotifier
// ----------------------------------------------------------------------------------------
LCE_FileServicesNotifier::LCE_FileServicesNotifier() : LifeCycleEvent("save_files",""),
    _service(0), _sample_patch_num(0)
{

  ParamUpdater<LCE_FileServicesNotifier>* sampler = new ParamUpdater<LCE_FileServicesNotifier>(&LCE_FileServicesNotifier::setSamplingParameters);

  add_parameter("files_sample_patch", MAT, false, false, 0, 0, sampler);
  add_parameter("files_sample_size", INT, false, false, 0, 0, sampler);
  add_parameter("files_sample_age", INT, false, false, 0, 0, sampler);

  ParamUpdater<LCE_FileServicesNotifier>* genotyper = new ParamUpdater<LCE_FileServicesNotifier>(&LCE_FileServicesNotifier::setGenotyperParameters);

  add_parameter("files_genotyper_traits", STR, false, false, 0, 0, genotyper);
  add_parameter("files_genotyper_format", STR, false, false, 0, 0, genotyper);
  add_parameter("files_genotyper_logtime", INT, false, false, 0, 0, genotyper);
  add_parameter("files_genotyper_dir", STR, false, false, 0, 0, genotyper);
  add_parameter("files_genotyper_trim_maf", DBL, false, false, 0, 0, genotyper);

}
// ----------------------------------------------------------------------------------------
LCE_FileServicesNotifier::~LCE_FileServicesNotifier ()
{
  if(_genotypers.size() != 0) {
    for(auto g : _genotypers)
      delete g;
    _genotypers.clear();
  }
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool LCE_FileServicesNotifier::setParameters()
{


  // _sample_size holds the number of individuals sampled in each sampled patch and age-class
  // it is mandatory for any sampling scheme to happen
  if( get_parameter("files_sample_size")->isSet() ) {

    if( !setSamplingParameters() ) return false;

  } else if( get_parameter("files_sample_age")->isSet() || get_parameter("files_sample_patch")->isSet() ) {

    return error("some patch sampling parameters are set but parameter \"files_sample_size\" is missing.\n");

  } else { // no sampling parameter present
    _sample_age.reset();
    _sample_size.reset();
    _sample_patch.reset();
    _sample_patch_num = 0;
  }

  // GENOTYPER ----------------------------------------------------------------------------

  if(_genotypers.size() != 0) {
    for(auto g : _genotypers)
      delete g;
    _genotypers.clear();
  }

  if(get_parameter("files_genotyper_traits")->isSet()){

    if( !setGenotyperParameters() ) return false;

  }

  return true;
}
// ----------------------------------------------------------------------------------------
// setSamplingParameters
// ----------------------------------------------------------------------------------------
bool LCE_FileServicesNotifier::setSamplingParameters ()
{

  TMatrix tmp_mat;

  // 1. check which patch needs to be sampled -------------------------------------------

  // _sample_patch holds the IDs of patches sampled, 1-based in input, 0-based in output
  if(_paramSet->isSet("files_sample_patch")) {

    get_parameter("files_sample_patch")->getMatrix(&_sample_patch);

    if(_sample_patch.nrows() > 1)
      return error("parameter \"files_sample_patch\" awaits a single row (array) of patch-IDs (1-based) in input.\n");


    _sample_patch_num = _sample_patch.ncols();

    // transform 1-based values to 0-based (we're confident that no 0 was given in input?)
    _sample_patch.matrix_increment(-1.0);


  } else {
    // generate a sequence of values 0..patch_number
    double ID[_popPtr->getPatchNbr()];

    for(unsigned int i = 0; i < _popPtr->getPatchNbr(); ++i) ID[i] = double(i);

    _sample_patch.reset(1, _popPtr->getPatchNbr(), &ID[0]);
    _sample_patch_num = _popPtr->getPatchNbr();

  }

  // 2. check which age class are sampled ----------------------------------------------

  // _sample_age matrix has at least one array of age-class index in which to sample
  // can have one array per patch sampled
  if(get_parameter("files_sample_age")->isSet()) {

    if(get_parameter("files_sample_age")->isMatrix()) {

      get_parameter("files_sample_age")->getMatrix(&tmp_mat);

      if(tmp_mat.nrows() > _sample_patch_num)
        return error("parameter \"files_sample_age\" has more rows than the number of patches sampled.\n");

      if(tmp_mat.ncols() > _popPtr->getNumAgeClasses())
        return error("parameter \"files_sample_age\" has more age-class values than the number of stages in the population.\n");

      // need to copy-expand!
      _sample_age.reset(_sample_patch_num, tmp_mat.ncols());
      _sample_age.copy_recycle(tmp_mat);

    } else {
      // copy a single number to all elements
      _sample_age.reset(_sample_patch_num, 1, get_parameter_value("files_sample_age"));
    }

  } else {
    // we set the age class flags to all age class by default
    TMatrix sizes(1,_popPtr->getNumAgeClasses());
    for(unsigned int a = 0; a < sizes.ncols(); ++a) sizes.set(0, a, double(a));
    // !!! in nemo, contrary to nemo-age, adults are at position 2, not 1 !!!
    // specifically for nemo, set adults index to 2
    sizes.set(0,1,2.0);
    _sample_age.reset(_sample_patch_num, _popPtr->getNumAgeClasses());
    _sample_age.copy_recycle(sizes); // expand, copy values to all rows
  }


  // 3. now read the sampling size provided, and copy to patch and age class if needed --

  if( _paramSet->isMatrix("files_sample_size")) {

    get_parameter("files_sample_size")->getMatrix(&tmp_mat);

    if(tmp_mat.nrows() > _sample_patch_num)
      return error("parameter \"files_sample_size\" has more rows than the number of sampled patches specified with \"files_sample_patch\" (if any).\n");

    if(tmp_mat.ncols() > _sample_age.ncols())
      return error("parameter \"files_sample_size\" has more values per row than the number of sampled stages specified with \"files_sample_age\" (if any).\n");

    // set the matrix dimensions according to previous parameters
    _sample_size.reset(_sample_patch_num, _sample_age.ncols());

    // copy input values with expansion if dimensions don't match
    _sample_size.copy_recycle(tmp_mat);

  } else {
    // copy the sample size to all patches and age-classes sampled
    _sample_size.reset(_sample_patch_num,  _sample_age.ncols(), get_parameter("files_sample_size")->getValue());

  }

  return true;
}
// ----------------------------------------------------------------------------------------
// setSamplingParameters
// ----------------------------------------------------------------------------------------
bool LCE_FileServicesNotifier::setGenotyperParameters ()
{

  if(!get_parameter("files_genotyper_format")->isSet())
    return error("parameter \"files_genotyper_format\" is missing\n");

  if(!get_parameter("files_genotyper_logtime")->isSet())
    return error("parameter \"files_genotyper_logtime\" is missing\n");

  vector< string >  traits = get_parameter("files_genotyper_traits")->getMultiArgs();

  TraitPrototype* Tproto;

  for(unsigned int i = 0; i < traits.size(); i++)  {

    Tproto = _popPtr->getTraitPrototype(traits[i]);

    if( !Tproto )
      return error("Genotyper::cannot find trait \"%s\" among successfully initialized traits.\n", traits[i].c_str());

    if( !Tproto->is_mappable() )
      return error("Genotyper::cannot add the non-mappable trait \"%s\" to the joint genotype output file\n", traits[i].c_str());

  }

  // FORMAT ---------------------------------------------------------------------------------
  string format = get_parameter("files_genotyper_format")->getArg();

  // trim plural form of format string, check if word ends with an "s"
  if(format.find_last_of("s") == format.size()-1)
    format = format.substr(0, format.size()-1);

  if( format != "genotype" && format != "snp_genotype" && format != "snp_id")
    return error("Genotyper::file format \"%s\" is not a valid option. Check the manual.\n", format.c_str());

  // check for di-allelic loci compatible with snp-based format:
  bool is2all = true;

  for(unsigned int i = 0; i < traits.size(); i++)  {
    // allele number;
    is2all &= (_popPtr->getTraitPrototype(traits[i])->get_allele_number() < 3);

  }

  if( !is2all && format.find("snp") !=  string::npos) {
    return error("Genotyper:: not all traits have di-allelic loci as requested by the output format \"%s\"\n", format.c_str());
  }

  // create the genotyper:
  GenotyperFH* genotyper = new GenotyperFH(this);

  genotyper->setTraits(traits);
  genotyper->setFormat(format);
  genotyper->set_isDiallelic(is2all);

  bool doTrimFixedLoci = get_parameter("files_genotyper_trim_maf")->isSet();
  double trim_maf = 0;

  if(doTrimFixedLoci) {

    if(!is2all) {
      warning("Genotyper::option \"files_genotyper_trim_maf\" is set but loci are not di-allelic. Not trimming.\n");
      doTrimFixedLoci = false;
    }

    if(format == "genotype") {
      warning("Genotyper::option \"files_genotyper_trim_maf\" is set but data recorded is allele values (format option \"genotype\"). Not trimming.\n");
      doTrimFixedLoci = false;
    }

    trim_maf = get_parameter_value("files_genotyper_trim_maf");

    if( trim_maf <= 0) {
      warning("Genotyper::value %f for option \"files_genotyper_trim_maf\" cannot be used for trimming di-allelic loci.\n",trim_maf);
      doTrimFixedLoci = false;
      trim_maf = 0;
    }
  }

  genotyper->set_trimFixedLoci(doTrimFixedLoci, trim_maf);

  // LOGTIME -------------------------------------------------------------------------------
  Param* param = get_parameter("files_genotyper_logtime");

  if(param->isMatrix()) {

    TMatrix log_mat;

    param->getMatrix(&log_mat);

    genotyper->set_multi(true, true, 1, &log_mat, get_parameter("files_genotyper_dir")->getArg());

    //               rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
  } else
    genotyper->set(true, param->isSet(), 1, (param->isSet() ? (int)param->getValue() : 0),
                      0, get_parameter("files_genotyper_dir")->getArg(), this);

  if (format== "genotype")
    genotyper->set_extension("genotype");
  else  if (format=="snp_genotype")
    genotyper->set_extension("snp_geno");
  else  if (format== "snp_id")
    genotyper->set_extension("snp_id");

  // add it to the container:
  _genotypers.push_back(genotyper);

  return true;
}
// ----------------------------------------------------------------------------------------
// loadFileServices
// ----------------------------------------------------------------------------------------
void  LCE_FileServicesNotifier::loadFileServices ( FileServices* loader )
{
  _service = loader;

  // tell the file services to reset the sampled metapop to avoid pbs between chained simulations
  _service->reset_sampled_pop();

  _service->set_sampling_params(&_sample_size, &_sample_age, &_sample_patch);

  if( !_genotypers.empty()) {
    for(auto g : _genotypers)
      loader->attach(g);
  }

}
// ----------------------------------------------------------------------------------------
// LCE_FileServicesNotifier::execute
// ----------------------------------------------------------------------------------------
void LCE_FileServicesNotifier::execute ()
{
#ifdef _DEBUG_
  message("LCE_FileServicesNotifier::execute (gen: %i rpl: %i)\n",
		  this->get_pop_ptr()->getCurrentGeneration(),
		  this->get_pop_ptr()->getCurrentReplicate());
#endif

  _service->notify();
}
// ----------------------------------------------------------------------------------------

//                                   GenotyperFH/

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// GenotyperFH::setTraits
// ----------------------------------------------------------------------------------------
void GenotyperFH::setTraits(vector< trait_t >& traits)
{
  _traits.assign(traits.begin(), traits.end());
}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::FHwrite()
{
  if(!_pop->isAlive()) return;

  // reset the pop ptr from the file services, will be the main metapop without sub sampling
  // or a sub sampled pop otherwise:

  vector< vector<double> > data_table;
  vector< string >        file_header;

  _pop = get_service()->getSampledPop();

  // prepare the table receiving the allelic info. Sets the right number of columns and individual info
  prepare_data_table(data_table, file_header);

  string filename = get_path() + this->get_service()->getGenerationReplicateFileName();

  if(_format == "genotype") {

    filename += ".genotype";

    fill_genotypes(data_table);

  } else if (_format == "snp_genotype") {

    filename += ".snp_geno";

    fill_snp_genotypes(data_table);

  } else {

    filename += ".snp_id";

    fill_snp_id(data_table);
  }

  // collect all loci positions in a vector, ordered as the columns of the data table (minus first 5 columns)
  vector< unsigned int > positions;

  positions.reserve(data_table.size()-5); //total number of loci for all traits

  collate_trait_map_positions(positions);

  // prune data_table for fixed loci, also modify the file_header and the map positions as well
  if(_trim_loci) prune_data_table(data_table, positions, file_header);

  // WRITE data to file

  ofstream FILE(filename, ios::out | ios::trunc);
  std::ios_base::sync_with_stdio(false); // better for writing performances

  if(!FILE) fatal("Genotyper::could not open genotype output file \"%s\"\n",filename.c_str());

  auto concat = [] (string a, string b){return a + " " + b;};

  FILE << std::accumulate(file_header.begin()+1, file_header.end(), *file_header.begin(), concat) << endl;

  unsigned int num_ind   = _pop->size();
  unsigned int num_col   = data_table.size();

  for(unsigned int i = 0; i < num_ind; ++i) {
    for(unsigned int j = 0; j < num_col; ++j) {
      FILE << data_table[j][i] << " ";
    }
    FILE << endl;
  }

  FILE.close();

  // write the map position of the loci to a separate file:
  filename = get_path() + this->get_service()->getGenerationReplicateFileName() + ".map";

  FILE.open(filename, ios::out | ios::trunc);
  std::ios_base::sync_with_stdio(false); // better for writing performances

  if(!FILE) fatal("Genotyper::could not open map positions output file \"%s\"\n",filename.c_str());

  assert(positions.size() == file_header.size()-5 || positions.size() == (file_header.size()-5)/2 );

  bool increment = 0;
  if(positions.size() == (file_header.size()-5)/2) increment = 1;
  // record map positions in two column: locus_name, position
  // because diploid, two locus names per locus are present for genotypes and sno_ids...
  for(unsigned int i = 0, c = 5; i < positions.size(); ++i, ++c) {
    FILE << file_header[c] << " " << positions[i] << "\n";
    c += increment;
  }

  FILE.close();

  // reset the pop ptr to the main pop
  _pop = get_service()->get_pop_ptr();

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::collate_trait_map_positions (vector< unsigned int >& positions)
{
  TraitPrototype* tproto;

  for(auto trait : _traits) {

    tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait);

    if(!tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait.c_str() );

    vector< unsigned int > trait_positions = tproto->get_locus_map_positions();

    positions.insert(positions.end(), trait_positions.begin(), trait_positions.end());

  }
}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::prepare_data_table(vector< vector<double> >& table, vector<string>& col_names)
{
  // write each trait separately, first fill-in the big table
  // data table has as many rows as number of individuals in the pop
  // number of columns is equal to tot number of loci + pathc-ID + sex + age + stage + ID
  unsigned int num_locus = 0;
  unsigned int num_cols  = 0;
  unsigned int num_ind   = _pop->size();
  unsigned int num_patch = _pop->getPatchNbr();
  TraitPrototype* Tproto = 0;
  TTrait*          trait = 0;
  Individual*        ind = 0;

  // add first column for the patch ID
  table.push_back(vector<double>(num_ind, 0.0));

  col_names.clear();

  // add header for first column = patch-id
  col_names.push_back("pop");

  // add 4 columns with individual info:
  for(unsigned int i = 0; i < 4; ++i)
    table.push_back(vector<double>(num_ind, 0.0));

  col_names.push_back("sex"); col_names.push_back("age"); col_names.push_back("stage"); col_names.push_back("ID");

  // create columns for number of loci per trait
  for(auto trait_type : _traits) {

    Tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait_type);

    if(!Tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait_type.c_str() );

    num_locus = Tproto->get_locus_number();

    if(_format == "snp_genotype") {
      // write locus data in one column 0/1/2
      for(unsigned int l = 1; l <= num_locus; ++l) {
        table.push_back(vector<double>(num_ind, 0.0));
        col_names.push_back(trait_type + "." + to_string(l));
      }

    } else {
      // write allelic info per locus in two columns 0/1 0/1
      for(unsigned int l = 1; l <= num_locus; ++l) {
        table.push_back(vector<double>(num_ind, 0.0));
        table.push_back(vector<double>(num_ind, 0.0));
        col_names.push_back(trait_type + "." + to_string(l) + ".x");
        col_names.push_back(trait_type + "." + to_string(l) + ".y");
      }
    }
  }
  Patch* patch;
  age_idx age_classes[2] = {OFFSx, ADLTx};
  unsigned int pos = 0;
  for(unsigned int i = 0; i < num_patch; ++ i) {

    patch = _pop->getPatch(i);

    for(unsigned int a = 0; a < 2; ++a) {
      for(unsigned int s = 0; s < 2; ++s) {
        for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){
          ind = patch->get(sex_t(s), age_idx(age_classes[a]), j);
          // write individual info
          table[0][pos] = patch->getID()+1;
          table[1][pos] = ind->getSex();
          table[2][pos] = ind->getAge();
          table[3][pos] = age_classes[a];
          table[4][pos] = ind->getID();
          pos++;
        }
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::fill_genotypes(vector< vector<double> >& table)
{
cout<< ">>>>>> GenotyperFH::fill_genotypes\n";

  unsigned int num_locus = 0;
  unsigned int num_patch = _pop->getPatchNbr();
  TraitPrototype* Tproto = 0;
  TTrait*          trait = 0;
  unsigned int trait_index = 0;

  unsigned int num_cols = table.size();
  unsigned int start_col = 5;

  for(auto trait_type : _traits) {

    Tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait_type);

    if(!Tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait_type.c_str() );

    num_locus = Tproto->get_locus_number();
    trait_index = Tproto->get_index();

    Patch* patch;
    age_idx age_classes[2] = {OFFSx, ADLTx};

    unsigned int pos = 0;
    unsigned int col = 0;

    for(unsigned int i = 0; i < num_patch; ++ i) {

      patch = _pop->getPatch(i);

      for(unsigned int a = 0; a < 2; ++a) {

        for(unsigned int s = 0; s < 2; ++s) {

          for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

            trait = patch->get(sex_t(s), age_idx(age_classes[a]), j)->getTrait(trait_index);

            col = start_col;

            // write locus genotypes
            for(unsigned int l = 0; l < num_locus; ++l) {
              table[col++][pos] = trait->get_allele_value(l, FEM);
              table[col++][pos] = trait->get_allele_value(l, MAL);
            }
            // next individual:
            pos++;
          } // end ind loop
        } // end s loop
      } // end a loop
    } // end patch loop

    // for next trait, start past last column
    assert(col <= num_cols);

    start_col = col;

  } // end for traits

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::fill_snp_genotypes(vector< vector<double> >& table)
{
  cout<< ">>>>>> GenotyperFH::fill_snp_genotypes\n";
  unsigned int num_locus = 0;
  unsigned int num_patch = _pop->getPatchNbr();
  TraitPrototype* Tproto = 0;
  TTrait*          trait = 0;
  unsigned int trait_index = 0;

  unsigned int num_cols = table.size();
  unsigned int start_col = 5;

  for(auto trait_type : _traits) {

    Tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait_type);

    if(!Tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait_type.c_str() );

    num_locus = Tproto->get_locus_number();
    trait_index = Tproto->get_index();

    Patch* patch;
    age_idx age_classes[2] = {OFFSx, ADLTx};

    unsigned int pos = 0;
    unsigned int col = 0;

    for(unsigned int i = 0; i < num_patch; ++ i) {

      patch = _pop->getPatch(i);

      for(unsigned int a = 0; a < 2; ++a) {

        for(unsigned int s = 0; s < 2; ++s) {

          for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

            trait = patch->get(sex_t(s), age_idx(age_classes[a]), j)->getTrait(trait_index);

            col = start_col;

            // write locus genotypes
            for(unsigned int l = 0, a, b; l < num_locus; ++l) {
              a = trait->get_allele(l, FEM);
              b = trait->get_allele(l, MAL);
              table[col++][pos] = a + b;
            }
            // next individual:
            pos++;
          } // end ind loop
        } // end s loop
      } // end a loop
    } // end patch loop

    // for next trait, start past last column
    assert(col <= num_cols);

    start_col = col;

  } // end for traits
}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::fill_snp_id(vector< vector<double> >& table)
{
  cout<< ">>>>>> GenotyperFH::fill_snp_id\n";
  unsigned int num_locus = 0;
  unsigned int num_patch = _pop->getPatchNbr();
  TraitPrototype* Tproto = 0;
  TTrait*          trait = 0;
  unsigned int trait_index = 0;

  unsigned int num_cols = table.size();
  unsigned int start_col = 5;

  for(auto trait_type : _traits) {

    Tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait_type);

    if(!Tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait_type.c_str() );

    num_locus = Tproto->get_locus_number();
    trait_index = Tproto->get_index();

    Patch* patch;
    age_idx age_classes[2] = {OFFSx, ADLTx};

    unsigned int pos = 0;
    unsigned int col = 0;

    for(unsigned int i = 0; i < num_patch; ++ i) {

      patch = _pop->getPatch(i);

      for(unsigned int a = 0; a < 2; ++a) {

        for(unsigned int s = 0; s < 2; ++s) {

          for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

            trait = patch->get(sex_t(s), age_idx(age_classes[a]), j)->getTrait(trait_index);

            col = start_col;

            // write locus genotypes
            for(unsigned int l = 0; l < num_locus; ++l) {
              table[col++][pos] = trait->get_allele(l, FEM);
              table[col++][pos] = trait->get_allele(l, MAL);
            }
            // next individual:
            pos++;
          } // end ind loop
        } // end s loop
      } // end a loop
    } // end patch loop

    // for next trait, start past last column
    assert(col <= num_cols);

    start_col = col;

  } // end for traits
}
// ----------------------------------------------------------------------------------------
// GenotyperFH::prune_data_table
// ----------------------------------------------------------------------------------------
void GenotyperFH::prune_data_table (vector< vector<double> >& table, vector< unsigned int >& positions, vector<string>& col_names)
{
  cout<< ">>>>>> GenotyperFH::prune_data_table\n";

  double divider = table[0].size() * 2.0;

  double    p = 0, a1 = 0, a2 = 0;

  vector< vector<double> >::iterator COL = table.begin() +5;
  vector< string >::iterator HEAD = col_names.begin() +5;
  vector< unsigned int >::iterator MAP = positions.begin();

  if(_format == "snp_genotype") {
    for(; COL != table.end(); ++COL, ++HEAD, ++MAP)
    {
      p = (double)std::accumulate(COL->begin(), COL->end(), 0)/(double)divider;

      cout << "        p = "<<p<<endl;

      if(p < _trim_maf || p > 1.0 - _trim_maf) {
        cout << "        erasing column "<< COL - table.begin() << endl;
        table.erase(COL--);
        cout << "        table has "<<table.size()<<" columns\n";
        col_names.erase(HEAD--);
        positions.erase(MAP--);
      }
    }
  } else {
    for(; COL != table.end(); ++COL, ++HEAD, ++MAP)
    {
      a1 = std::accumulate(COL->begin(), COL->end(), 0);
      // second allele:
      COL++; HEAD++; MAP++;
      a2 = std::accumulate(COL->begin(), COL->end(), 0);

      p = (a1 + a2)/divider;

      cout << "        p = "<<p<<endl;

      if(p < _trim_maf || p > 1.0 - _trim_maf) {
        cout << "        erasing column "<< COL - table.begin() << endl;
        table.erase(COL--);
        table.erase(COL--);
        cout << "        table has "<<table.size()<<" columns\n";
        col_names.erase(HEAD--);
        col_names.erase(HEAD--);
        positions.erase(MAP--);
        positions.erase(MAP--);
      }
    }
  }
}
// ----------------------------------------------------------------------------------------

//                         LCE_StatServiceNotifier/

// ----------------------------------------------------------------------------------------
// LCE_StatServiceNotifier
// ----------------------------------------------------------------------------------------
LCE_StatServiceNotifier::LCE_StatServiceNotifier ()
: LifeCycleEvent("save_stats",""), _service(0), _occurrence(0)
{
  ParamUpdater<LCE_StatServiceNotifier> * updater;

  updater = new ParamUpdater<LCE_StatServiceNotifier> (&LCE_StatServiceNotifier::dummyUpdate);
  
  add_parameter("stat",STR,true,false,0,0);
  
  add_parameter("stat_log_time",INT,true,false,0,0,updater);
  
  add_parameter("stat_dir",STR,false,false,0,0);
  
  add_parameter("stat_output_compact",BOOL,false,false,0,0);
  
  add_parameter("stat_output_CSV",BOOL,false,false,0,0);
  
  add_parameter("stat_output_width",INT,false,false,0,0);
  
  add_parameter("stat_output_precision",INT,false,false,0,0);
  
  add_parameter("stat_output_no_means",BOOL,false,false,0,0);
  
  _service = SIMenv::MainSim->get_StatServices();
}
//-----------------------------------------------------------------------------
// setParameters
//-----------------------------------------------------------------------------
bool LCE_StatServiceNotifier::setParameters ( )
{  
  _arg = _paramSet->getArg("stat");

  setOccurence();
  
  _dir = _paramSet->getArg("stat_dir");
  
  _fileHandler.set(true, false, 1,
                   SIMenv::getGenerations(), //this is when data is written
                   this->get_rank(),
                   _dir);
  
  //output format:  
  bool is_compact = false;
  if (_paramSet->isSet("stat_output_compact")) {

    _service->setCompactOutputFormat();
    is_compact = true;
    
  } else if (_paramSet->isSet("stat_output_CSV")) {
    
    _service->setCompactOutputFormat();
    _service->setFieldSeparator(',');
    is_compact = true;

  } else {
    
    _service->setDefaultOutputFormat();
    
  }

  if (_paramSet->isSet("stat_output_width") && !is_compact) {
    _service->setFieldWidth((unsigned int)_paramSet->getValue("stat_output_width"));
  }
  
  if (_paramSet->isSet("stat_output_precision")) {
    _service->setFieldPrecision((unsigned int)_paramSet->getValue("stat_output_precision"));
  }
  return true;
}
//-----------------------------------------------------------------------------
// setOccurence
//-----------------------------------------------------------------------------
bool LCE_StatServiceNotifier::setOccurence ( )
{
  map<unsigned int, unsigned int> atTimes;
  
  Param* logtime = _paramSet->get_param("stat_log_time");
  
  
  if (!(logtime->isMatrix() || logtime->isTemporal())) {
  
    _occurrence = (unsigned int)logtime->getValue();
    
    atTimes[0] = _occurrence;

    
  } else if (logtime->isMatrix()) {
    
    
    //a matrix argument may be used to specify a set of generations
    //where results will be saved, it is not recursive
    
    TMatrix tmp;
    logtime->getMatrix(&tmp);
    
    if (tmp.nrows() > 1) {
      fatal("parameter \"stat_log_time\" only accepts one-dimensional arrays.\n");
      return false;
    }
    
    for (unsigned int i = 0; i < tmp.ncols(); ++i)
      atTimes[ tmp.get(0, i) ] = 0; //zero is used to indicate no recursivity
    
    
  } else if (logtime->isTemporal()) {
    
    
    //the occurence time changes during the course of a replicate
    //get the temporal args:
    
    deque< unsigned int > tempoDates = logtime->getUpdatingDates();
    deque< string > tempoArgs = logtime->getTemporalArgs();
    
    for (unsigned int i = 0; i < tempoDates.size(); i++)
      atTimes[ tempoDates[i] ] = tstring::str2int( tempoArgs[i] );
    
  } 
    
  _service->setOccurrences(atTimes);
  
  return true;
}
//-----------------------------------------------------------------------------
// loadStatServices
//-----------------------------------------------------------------------------
void LCE_StatServiceNotifier::loadStatServices ( StatServices* loader )
{
//  _service = loader; //already set in cstor
  
  _fileHandler.set_statService(loader);
  
  if(!get_paramset()->isSet())
    error("LCE_StatServiceNotifier::loadStatServices:stat params are not set!\n");

  loader->setStatOptions(_arg); //Occurrence has been set previously
  
  if ( _paramSet->isSet("stat_output_no_means") )
    loader->cancelPrintAverages();
  else
    loader->doPrintAverages();

}
//-----------------------------------------------------------------------------
// LCE_StatServiceNotifier::execute
//-----------------------------------------------------------------------------
void LCE_StatServiceNotifier::execute ()
{
#ifdef _DEBUG_
  message("LCE_StatServiceNotifier::execute (occurrence %i)\n",_service->getOccurrence());
#endif
  _service->notify();
}

// ------------------------------------------------------------------------------
//
//                               LCE_StatFH/
//
// ----------------------------------------------------------------------------------------
// LCE_StatFH::ifExist
// ----------------------------------------------------------------------------------------
vector< string > LCE_StatFH::ifExist()
{  
//  bool status = true;
  ifstream ifExist1, ifExist2;
  ifExist1.setstate(ios::failbit);
  ifExist2.setstate(ios::failbit);
  
  //check if the basefilename is already used on disk:
  string filename = get_path() + get_service()->getBaseFileName() + ".txt";
  
  vector< string > list;

  ifExist1.open(filename.c_str(),ios::in);
  if(ifExist1.is_open()) {
//    warning("filename \"%s\" used by \"%s\"\n",get_service()->getBaseFileName().c_str(),filename.c_str());
    list.push_back(filename);
//   status = false;
  }
  ifExist1.close();
  
  filename = get_path() + get_service()->getBaseFileName() + "_bygen.txt";
  
  ifExist2.open(filename.c_str(),ios::in);
  if(ifExist2.is_open()) {
//    warning("filename \"%s\" used by \"%s\"\n",get_service()->getBaseFileName().c_str(),filename.c_str());
    list.push_back(filename);
//    status = false;
  }
  ifExist2.close();
  
  return list;
}
// ----------------------------------------------------------------------------------------
// LCE_StatFH::FHwrite
// ----------------------------------------------------------------------------------------
void LCE_StatFH::FHwrite()
{
  ofstream FH;
  
  string filename = get_path() + get_service()->getBaseFileName() + get_extension();
  
#ifdef _DEBUG_
  message("LCE_StatFH::FHwrite (%s)\n",filename.c_str());
#endif
  
  if(SIMenv::getCurrentReplicate() == 1) {
    
    FH.open(filename.c_str(),ios::trunc);    
    
    if(!FH) fatal("LCE_StatFH::FHwrite:: could not open stat output file \"%s\"\n",filename.c_str());

  } else {
    
    FH.open(filename.c_str(),ios::app);
    
    if(!FH) fatal("LCE_StatFH::FHwrite:: could not open stat output file \"%s\"\n",filename.c_str());

  }
  
  _statService->printStatValue(FH, SIMenv::getCurrentReplicate() - 1);
  
  FH.close();
  
  //write the stat averages to the 'bygen.txt' file if at last replicate.
  if(SIMenv::getCurrentReplicate() == SIMenv::getReplicates() 
     && SIMenv::getReplicates() > 1
     && _statService->getPrintAveragesOpt())
    PrintStat_byGen();
}
// ----------------------------------------------------------------------------------------
// LCE_StatFH::PrintStat_byGen
// ----------------------------------------------------------------------------------------
void LCE_StatFH::PrintStat_byGen()
{
  ofstream FH;
  
  string filename = get_path() + get_service()->getBaseFileName() + "_bygen.txt";
  
  FH.open(filename.c_str(),ios::trunc);
  
  if(!FH) fatal("PrintStat:: could not open stat output file\n");
  
  _statService->printStatAverage(FH);
  
  FH.close();
}
