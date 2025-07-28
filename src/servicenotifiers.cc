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
    _service(0), _sample_patch_num(0), _genotyper(0)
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
  add_parameter("files_genotyper_trim_fixed", BOOL, false, false, 0, 0, genotyper);

}
// ----------------------------------------------------------------------------------------
LCE_FileServicesNotifier::~LCE_FileServicesNotifier ()
{
  if(_genotyper) delete _genotyper;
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
//     for(unsigned int a = 0; a < sizes.ncols(); ++a) sizes.set(0, a, double(a));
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

  if(get_parameter("files_genotyper_traits")->isSet()) {

    // create FH for merged output
    if( _genotyper) delete _genotyper;
    _genotyper = new GenotyperFH(this);

    vector< string >  traits = get_parameter("files_genotyper_traits")->getMultiArgs();

    int index;

    for(unsigned int i = 0; i < traits.size(); i++)  {

      if( _popPtr->getTraitIndex(traits[i].c_str()) < 0) {

        fatal("Genotyper::cannot find trait \"%s\" among successfully initialized traits.\n", traits[i].c_str());

      }
    }

    _genotyper->setTraits(traits);

    Param* param = get_parameter("files_genotyper_logtime");

    if(!param->isSet()) fatal("parameter \"files_genotyper_logtime\" is missing\n");

    if(param->isMatrix()) {

      TMatrix temp;

      param->getMatrix(&temp);

      _genotyper->set_multi(true, true, 1, &temp, get_parameter("files_genotyper_dir")->getArg());

      //               rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    } else
      _genotyper->set(true, param->isSet(), 1, (param->isSet() ? (int)param->getValue() : 0),
                        0, get_parameter("files_genotyper_dir")->getArg(), this);

    loader->attach(_genotyper);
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

void GenotyperFH::setTraits(vector< trait_t >& traits)
{
  _traits.assign(traits.begin(), traits.end());

  unsigned int nlocus;
  unsigned int* pos_table;
  int index;

  for(unsigned int i = 0; i < _traits.size(); ++i)
  {
    //get the trait's index
//    index = _pop->getTraitIndex(traits[i]);
//    _map_index.push_back(index);
    //nlocus =
    //get the loci positions

    //add to the locus-trait map

  }

  // build locus-pos-trat mapping


}
void GenotyperFH::FHwrite()
{

}
// ------------------------------------------------------------------------------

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
