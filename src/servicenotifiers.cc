/**
*
*  @file servicenotifiers.cc
*  Nemo2
*
*  Copyright (C) 2008-2026 The Authors
*
*   This file is part of Nemo
*
*   Nemo is free software; you can redistribute it and/or modify
*   it under the terms of the GNU General Public License as published by
*   the Free Software Foundation; either version 3 of the License, or
*   (at your option) any later version.
*
*   Nemo is distributed in the hope that it will be useful,
*   but WITHOUT ANY WARRANTY; without even the implied warranty of
*   MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
*   GNU General Public License for more details.
*
*   You should have received a copy of the GNU General Public License
*   along with this program.  If not, see <https://www.gnu.org/licenses/>.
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
#include "ttrait_with_map.h"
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

  vector<unsigned int> trait_index;

  TraitPrototype* Tproto;

  for(unsigned int i = 0; i < traits.size(); i++)  {

    Tproto = _popPtr->getTraitPrototype(traits[i]);

    if( !Tproto )
      return error("Genotyper::cannot find trait \"%s\" among successfully initialized traits.\n", traits[i].c_str());

    if( !Tproto->is_mappable() )
      return error("Genotyper::cannot add the non-mappable trait \"%s\" to the joint genotype output file\n", traits[i].c_str());

    trait_index.push_back(Tproto->get_index());
  }

  // FORMAT ---------------------------------------------------------------------------------
  string format = get_parameter("files_genotyper_format")->getArg();

  // trim plural form of format string, check if word ends with an "s"
  if(format.find_last_of("s") == format.size()-1)
    format = format.substr(0, format.size()-1);

  if( format != "genotype" && format != "snp_genotype" && format != "snp_id" && format != "plink")
    return error("Genotyper::file format \"%s\" is not a valid option. Check the manual.\n", format.c_str());

  // check for di-allelic loci compatible with snp-based format:
  bool is2all = true;

  for(unsigned int i = 0; i < traits.size(); i++)  {
    // allele number;
    is2all &= (_popPtr->getTraitPrototype(traits[i])->get_allele_number() < 3);

  }

  if( !is2all && (format.find("snp") !=  string::npos || format == "plink") ) {
    return error("Genotyper:: not all traits have di-allelic loci as requested by the output format \"%s\"\n", format.c_str());
  }

  // create the genotyper:
  GenotyperFH* genotyper = new GenotyperFH(this);

  genotyper->setTraits(traits);
  genotyper->setTraitIndex(trait_index);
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
    genotyper->set_extension(".genotype");
  else  if (format=="snp_genotype")
    genotyper->set_extension(".snp_geno");
  else  if (format== "snp_id")
    genotyper->set_extension(".snp_id");
  else if (format == "plink")
    genotyper->set_extension(".ped");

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
// GenotyperFH::setTraits
// ----------------------------------------------------------------------------------------
void GenotyperFH::setTraitIndex(vector< unsigned int >& traits)
{
  _trait_index.assign(traits.begin(), traits.end());
}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::FHwrite()
{
  if(!_pop->isAlive()) return;

  // reset the pop ptr from the file services, will be the main metapop without sub sampling
  // or a sub sampled pop otherwise:

  vector< string >        file_header;
  map< unsigned int, vector<unsigned int> > table_trait_locus;

  _pop = get_service()->getSampledPop();

  // prepare the table receiving the allelic info. Sets the right number of columns and individual info
  prepare_data_table(table_trait_locus, file_header);

  // WRITE data to file
  string filename = this->get_filename();


  if(_format == "plink") {

    print_PLINK(filename, table_trait_locus);

  } else {

    ofstream FILE(filename, ios::out | ios::trunc);
    std::ios_base::sync_with_stdio(false); // better for writing performances

    if(!FILE) fatal("Genotyper::could not open genotype output file \"%s\"\n",filename.c_str());

    // print the header
    auto concat = [] (string a, string b){return a + " " + b;};

    FILE << std::accumulate(file_header.begin()+1, file_header.end(), *file_header.begin(), concat) << endl;

    if(_format == "genotype") {

      print_genotypes(FILE, table_trait_locus);

    } else if (_format == "snp_genotype") {

      print_snp_genotypes(FILE, table_trait_locus);

    } else {

      print_snp_id(FILE, table_trait_locus);

    }

    FILE.close();
    std::ios_base::sync_with_stdio(true); // reset

  }


  // --------------------------------------------------------------------------------------
  // write the map position of the loci to a separate file.
  // For the "plink" format, print_PLINK() already wrote the .map in PLINK1.9
  // column order; skip this generic writer so we don't overwrite it.
  if(_format != "plink") {

    filename = get_path() + this->get_service()->getGenerationReplicateFileName() + ".map";

    ofstream MAP(filename, ios::out | ios::trunc);
    std::ios_base::sync_with_stdio(false); // better for writing performances

    double *map[2];
    TraitPrototype* tproto;

    // write the file header:

    MAP<<"trait.locus chromosome position locus"<<endl;

    for(auto trait : _traits) {

      tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait);

      unsigned int num_locus = tproto->get_locus_number();

      map[0] = new double [num_locus]; // chromosome ID
      map[1] = new double [num_locus]; // position

      // _map is a single static GeneticMap shared by all mappable traits and is
      // keyed by trait type, so no instance/cast is needed to reach it.
      bool found = TTProtoWithMap::_map.getGeneticMap(trait, map, num_locus);

      vector<unsigned int> & loc_list = table_trait_locus[tproto->get_index()];

      if( found ) {

        // MAP FORMAT : LOC NAME; chrmsm ID; position; Loc ID;
        for(unsigned int k = 0; k < loc_list.size(); ++k) {
          MAP<<trait<<"."<<loc_list[k]+1<<" "<<map[0][loc_list[k]]+1<<" "
              <<map[1][loc_list[k]]<<" "<<loc_list[k]+1<<endl;
        }

      } else { // trait didn't register a genetic map, loci are unlinked (free recombination)

        warning("genotyper::no genetic map found for trait %s, we'll assume the loci are unlinked,"
            " separated by 50M and on a single chromosome\n", trait.c_str());

        // we're gonna set all loci on a single chrmsme, but 50M apart
        for(unsigned int k = 0; k < loc_list.size(); ++k) {
          MAP<<trait<<"."<<loc_list[k]+1<<" 1 "
              <<loc_list[k]*5000.0 + 1.0<<" "<<loc_list[k]+1<<endl;
        }
      }

      delete [] map [0];
      delete [] map [1];
    }

    MAP.close();
    std::ios_base::sync_with_stdio(true); // reset

  } // end if(_format != "plink")

  // reset the pop ptr to the main pop
  _pop = get_service()->get_pop_ptr();

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::prepare_data_table(map< unsigned int, vector<unsigned int> >& trait_locus, vector<string>& col_names)
{
  // write each trait separately, first fill-in the big table
  // data table has as many rows as number of individuals in the pop
  // number of columns is equal to tot number of loci + pathc-ID + sex + age + stage + ID
  unsigned int num_locus = 0;
  unsigned int num_ind   = _pop->size();
  unsigned int num_patch = _pop->getPatchNbr();
  TraitPrototype* Tproto = 0;
  TTrait*          trait = 0;
  Patch*           patch = 0;
  age_idx age_classes[2] = {OFFSx, ADLTx};
  unsigned int   trait_index;
  double         divider = 1.0/(num_ind * 2.0);
  double               p = 0;

  col_names.clear();

  // add header for first column = patch-id
  col_names.push_back("pop");

//  // add 4 columns with individual info:
  col_names.push_back("sex");
  col_names.push_back("age");
  col_names.push_back("stage");
  col_names.push_back("ID");

  // create columns for number of loci per trait, prune loci with p < maf
  for(auto trait_type : _traits) {

    Tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait_type);

    if(!Tproto) fatal("Genotyper::could not access trait prototype in (sampled) pop for trait \"%s\"\n", trait_type.c_str() );

    num_locus = Tproto->get_locus_number();
    trait_index = Tproto->get_index();

    // check allele frequencies in the population
    for(unsigned int l = 0; l < num_locus; ++l) {

      // compute allele frequency in the whole population, only for di-allelic loci
      p = 0;
      if(_is_diallelic)
      for(unsigned int i = 0; i < num_patch; ++ i) {

        patch = _pop->getPatch(i);

        for(unsigned int a = 0; a < 2; ++a) {
          for(unsigned int s = 0; s < 2; ++s) {
            for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

              trait = patch->get(sex_t(s), age_idx(age_classes[a]), j)->getTrait(trait_index);
              // count the 1's
              p += trait->get_allele(l, 1);
              p += trait->get_allele(l, 0);
            }
          }
        }
      }

      p *= divider;

      // di-allelic loci with minor allele frequency <= maf are not recorded (fixed loci by default)
      if( !_is_diallelic || (p > _trim_maf && p < 1.0 - _trim_maf) ) {

        // add this locus to the list of polymorphic loci
        trait_locus[trait_index].push_back(l);

        // add that locus to the table
        if(_format == "snp_genotype") {
          // write locus data in one column 0/1/2
          col_names.push_back(trait_type + "." + to_string(l+1));
        } else {
          col_names.push_back(trait_type + "." + to_string(l+1) + "x");
          col_names.push_back(trait_type + "." + to_string(l+1) + "y");
        }
      }
    }
  }


}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::print_genotypes(ofstream& FH, map< unsigned int, vector<unsigned int> >& table)
{
//cout<< ">>>>>> GenotyperFH::fill_genotypes\n";

  unsigned int num_patch = _pop->getPatchNbr();
  TTrait*          trait = 0;
  Patch*           patch;
  Individual*        ind;
  age_idx age_classes[2] = {OFFSx, ADLTx};

  for(unsigned int i = 0; i < num_patch; ++ i) {

    patch = _pop->getPatch(i);

    for(unsigned int a = 0; a < 2; ++a) {

      for(unsigned int s = 0; s < 2; ++s) {

        for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

          ind = patch->get(sex_t(s), age_idx(age_classes[a]), j);

          FH << patch->getID()+1 << " " << ind->getSex() << " " << ind->getAge() << " " << age_classes[a] << " " <<ind->getID();

          for(auto trait_index : _trait_index) {

            trait = ind->getTrait(trait_index);

            vector<unsigned int> & loc_list = table[trait_index];

            // write locus genotypes
            for(unsigned int l = 0; l < loc_list.size(); ++l) {
              FH << " " << trait->get_allele_value(loc_list[l], FEM);
              FH << " " << trait->get_allele_value(loc_list[l], MAL);
            } // end of loc loop
          } // end for traits
          FH << "\n";
        } // end ind loop
      } // end s loop
    } // end a loop
  } // end patch loop

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::print_snp_genotypes(ofstream& FH, map< unsigned int, vector<unsigned int> >& table)
{
//  cout<< ">>>>>> GenotyperFH::fill_snp_genotypes\n";
  unsigned int num_patch = _pop->getPatchNbr();
  TTrait*          trait = 0;
  Patch*           patch;
  Individual*        ind;
  age_idx age_classes[2] = {OFFSx, ADLTx};

  for(unsigned int i = 0; i < num_patch; ++ i) {

    patch = _pop->getPatch(i);

    for(unsigned int a = 0; a < 2; ++a) {

      for(unsigned int s = 0; s < 2; ++s) {

        for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

          ind = patch->get(sex_t(s), age_idx(age_classes[a]), j);

          FH << patch->getID()+1 << " " << ind->getSex() << " " << ind->getAge() << " " << age_classes[a] << " " <<ind->getID();

          for(auto trait_index : _trait_index) {

            trait = ind->getTrait(trait_index);

            vector<unsigned int> & loc_list = table[trait_index];

            // write locus snp genotype 0/1/2
            for(unsigned int l = 0, a, b; l < loc_list.size(); ++l) {
              a = trait->get_allele(loc_list[l], FEM);
              b = trait->get_allele(loc_list[l], MAL);
              FH << " " << a + b;
            } // end of loc loop
          } // end for traits
          FH << "\n";
        } // end ind loop
      } // end s loop
    } // end a loop
  } // end patch loop

}
// ----------------------------------------------------------------------------------------
// GenotyperFH::FHwrite
// ----------------------------------------------------------------------------------------
void GenotyperFH::print_snp_id(ofstream& FH, map< unsigned int, vector<unsigned int> >& table)
{
//  cout<< ">>>>>> GenotyperFH::fill_snp_id\n";
  unsigned int num_patch = _pop->getPatchNbr();
  TTrait*          trait = 0;
  Patch*     patch;
  Individual*  ind;
  age_idx age_classes[2] = {OFFSx, ADLTx};

  for(unsigned int i = 0; i < num_patch; ++ i) {

    patch = _pop->getPatch(i);

    for(unsigned int a = 0; a < 2; ++a) {

      for(unsigned int s = 0; s < 2; ++s) {

        for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

          ind = patch->get(sex_t(s), age_idx(age_classes[a]), j);

          FH << patch->getID()+1 << " " << ind->getSex() << " " << ind->getAge() << " " << age_classes[a] << " " <<ind->getID();

          for(auto trait_index : _trait_index) {

            trait = ind->getTrait(trait_index);

            vector<unsigned int> & loc_list = table[trait_index];

            // write locus genotypes
            for(unsigned int l = 0; l < loc_list.size(); ++l) {
              FH << " " << trait->get_allele(loc_list[l], FEM);
              FH << " " << trait->get_allele(loc_list[l], MAL);
            } // end of loc loop
          } // end for traits
          FH << "\n";
        } // end ind loop
      } // end s loop
    } // end a loop
  } // end patch loop
}

// ----------------------------------------------------------------------------------------
// print PED
// ----------------------------------------------------------------------------------------
void GenotyperFH::print_PLINK(string file, map< unsigned int, vector<unsigned int> >& table)
{
  char BASE[2] = {'A','G'};
  unsigned int num_patch = _pop->getPatchNbr();
  TTrait*          trait = 0;
  Patch*           patch;
  Individual*        ind;
  age_idx age_classes[2] = {OFFSx, ADLTx};


  ofstream FH(file, ios::out | ios::trunc);
  std::ios_base::sync_with_stdio(false); // better for writing performances

  if(!FH) fatal("Genotyper::could not open genotype output file \"%s\"\n",file.c_str());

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

  for(unsigned int i = 0; i < num_patch; ++ i) {

    patch = _pop->getPatch(i);

    for(unsigned int a = 0; a < 2; ++a) {

      for(unsigned int s = 0; s < 2; ++s) {

        for(unsigned int j = 0; j < patch->size(sex_t(s),age_idx(age_classes[a])); ++j){

          ind = patch->get(sex_t(s), age_idx(age_classes[a]), j);

          FH<<"fam"<<ind->getHome()+1 <<" "<<ind->getID();

          if(age_idx(a) == OFFSx)
            FH<<" "<<ind->getFatherID()<<" "<<ind->getMotherID(); //parents may be in file for offspring, although not guaranteed
          else
            FH<<" 0 0"; //parents not in file for adults

          // check if the quantitative trait is one of the traits called,
          // if present, print the trait value (phenotype)
          double phenotype = -9;

          for(auto trait_index : _trait_index) {

            trait = ind->getTrait(trait_index);

            if(trait->get_type() == "quant")
              phenotype = ((double*)trait->getValue())[0];

          }

          FH <<" "<< (sex_t(s) == FEM ? 2 : 1) <<" "<< phenotype;

          // now add the allele values for all traits
          for(auto trait_index : _trait_index) {

            trait = ind->getTrait(trait_index);

            vector<unsigned int> & loc_list = table[trait_index];

            for(unsigned int l = 0; l < loc_list.size(); ++l) {
                FH<<" "<< BASE[ trait->get_allele(loc_list[l], FEM) ]<<" "
                       << BASE[ trait->get_allele(loc_list[l], MAL) ];  // the maternally inherited allele comes first
            }

          }
          FH <<std::endl;
        }
      }
    }
  }

  FH.close();

  // the MAP file -------------------------------------------------------------------------
  string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + ".map";

  ofstream MAP (filename.c_str(), ios::out);

  if(!MAP) fatal("could not open plink .map output file!!\n");

  double *map[2];
  TraitPrototype* tproto;

  // iterate the requested traits by name (like FHwrite); avoids relying on the
  // 'ind' pointer left over from the individual-writing loop above.
  for(auto trait : _traits) {

     tproto = SIMenv::MainSim->get_pop()->getTraitPrototype(trait);

     unsigned int num_locus = tproto->get_locus_number();

     map[0] = new double [num_locus];
     map[1] = new double [num_locus];

     // _map is a single static GeneticMap shared by all mappable traits and is
     // keyed by trait type, so no instance/cast is needed to reach it.
     bool found = TTProtoWithMap::_map.getGeneticMap(trait, map, num_locus);

     vector<unsigned int> & loc_list = table[tproto->get_index()];

     if( found ) {

         // MAP FORMAT (PLINK1.9): chrmsm ID; Loc ID; position (cM); bp ID
         for(unsigned int k = 0; k < loc_list.size(); ++k) {
           MAP<<map[0][loc_list[k]]+1<<" "<<trait<<"."<<loc_list[k]+1
              <<" "<<map[1][loc_list[k]]<<" "<<loc_list[k]+1<<endl;
         }
       } else { // trait didn't register a genetic map, loci are unlinked (free recombination)

         warning("PLINK .map file: no genetic map found for trait %s, we'll assume loci are unlinked, "
              " separated by 50M and on a single chromosome\n", trait.c_str());
         // we're gonna set all loci on a single chrmsme, but 50M apart
         for(unsigned int k = 0; k < loc_list.size(); ++k) {
           MAP<<"1 "<<trait<<"."<<loc_list[k]+1<<" "<< loc_list[k]*5000.0 + 1.0<<" "<<loc_list[k]+1<<endl;
         }
       }

     delete [] map [0];
     delete [] map [1];
  }

  MAP.close();
  std::ios_base::sync_with_stdio(true); // reset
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
