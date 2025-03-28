/**  $Id: ttneutralgenes.cc,v 1.32 2018/09/28 16:21:20 fred Exp $
 *
 *  @file ttneutralgenes.cc
 *  Nemo2
 *
 *   Copyright (C) 2006-2017 Frederic Guillaume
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
 *  Created on @date 08.05.2004
 *  @author fred
 */

#include <string.h>
#include <iostream>
#include <sstream>
#include <iomanip>
#include <fstream>
#include <vector>
#include <math.h>
#include "simenv.h"
#include "ttneutralgenes.h"
#include "Uniform.h"
#include "output.h"
#include "tstring.h"
#include "utils.h"

#define FSTAT_EXTRA_INFO_LOCI 4
// ----------------------------------------------------------------------------------------

//                     N E U T R A L   T R A I T   P R O T O T Y P E

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoNeutralGenes::TProtoNeutralGenes( ) :_allele_num(0), _locus_num(0), _ploidy(2), _mut_rate(0),
_mut_model(0), _2L(0), _init_model(0), _recomb_rate(0), _mutate_func_ptr(0), _inherit_func_ptr(0),
 _ohtaStats(0),_stats(0), _type(NTRL)
{
  set_paramset("neutralgenes", false, this);

  add_parameter("ntrl_loci",              INT, true, false, 0, 0);
  add_parameter("ntrl_init_model",        INT, false, true, 0, 3);
  add_parameter("ntrl_all",               INT, true, true, 2, 256);
  add_parameter("ntrl_mutation_rate",     DBL, true, true, 0, 1);
  add_parameter("ntrl_mutation_model",    INT, true, true, 0, 2);

  //genetic map parameters:
  TTProtoWithMap::addGeneticMapParameters("ntrl");

  //output
  add_parameter("ntrl_save_genotype",  STR, false, false, 0, 0);
  add_parameter("ntrl_save_fsti",      BOOL, false, false, 0, 0);
  add_parameter("ntrl_save_freq",      STR, false, false, 0, 0);
  add_parameter("ntrl_output_dir",     STR, false, false, 0, 0);
  add_parameter("ntrl_output_logtime", INT, false, false, 0, 0);
  add_parameter("ntrl_ohta_output",    BOOL,false,false,0,0);
  add_parameter("ntrl_ohta_logtime",   INT,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoNeutralGenes::TProtoNeutralGenes(const TProtoNeutralGenes& T) 
: _allele_num(T._allele_num), _locus_num(T._locus_num), _ploidy(2), _mut_rate(T._mut_rate),
  _mut_model(T._mut_model), _2L(T._2L), _init_model(T._init_model), _recomb_rate(T._recomb_rate),
  _mutate_func_ptr(T._mutate_func_ptr), _inherit_func_ptr(T._inherit_func_ptr), _stats(0), _type(NTRL),
 _ohtaStats(0)
{
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}  
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
TProtoNeutralGenes::~TProtoNeutralGenes ()
{
  if(_stats != NULL)      {delete _stats; _stats = NULL;}
  for(unsigned int i = 0; i < _writers.size(); i++)
    delete _writers[i];
  _writers.clear();

  if(_ohtaStats) delete _ohtaStats;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
bool TProtoNeutralGenes::setParameters ()
{
  _locus_num =  (unsigned int)get_parameter_value("ntrl_loci");
  _allele_num = (unsigned int)get_parameter_value("ntrl_all");
  _ploidy = 2;
  _mut_rate =  get_parameter_value("ntrl_mutation_rate");
  _mut_model = (unsigned int)get_parameter_value("ntrl_mutation_model");
  _2L = _ploidy * _locus_num; // genome size

  if(get_parameter("ntrl_init_model")->isSet())
    _init_model = (unsigned short)get_parameter_value("ntrl_init_model");
  else
    _init_model = 1; //maximum variance

  switch(_mut_model) {
  case 0:
  {
    _mutate_func_ptr = &TTNeutralGenes::mutate_NULL;
    break;
  }
  case 1:
  {
    _mutate_func_ptr = &TTNeutralGenes::mutate_SSM;
    break;
  }
  case 2:
  {
    _mutate_func_ptr = &TTNeutralGenes::mutate_KAM;
    break;
  }
  default:
  {
    error("wrong parameter value for parameter \"ntrl_mutation_model\", max is 2\n");
    break; //should return false
  }
  }
  //special case:
  if(_allele_num==2) _mutate_func_ptr = &TTNeutralGenes::mutate_2all;

  // we want to bypass the genetic map if loci are not linked
  if( TTProtoWithMap::isRecombinationFree("ntrl")) { //test all possible options to set recomb rate = 0.5

    TTProtoWithMap::_recombRate = 0.5;

    _inherit_func_ptr = &TProtoNeutralGenes::inherit_free;

  } else {

    // register the locus positions on the genetic map
    if( ! TTProtoWithMap::setGeneticMapParameters ("ntrl") ) return false;

    _inherit_func_ptr = &TProtoNeutralGenes::inherit_low;

  }

  return true;
}
// ----------------------------------------------------------------------------------------
// loadFileServices
// ----------------------------------------------------------------------------------------
void TProtoNeutralGenes::loadFileServices  (FileServices* loader)
{ 
  TTNeutralGenesFH* writer;

  if(_writers.size() != 0) {
    for(unsigned int i = 0; i < _writers.size(); i++)
      delete _writers[i];
    _writers.clear();
  }

  // --- THE READER ---
  // note that this reader only reads in FSTAT format
  //always add the reader:
  //NOTE: the default extension is ".txt", will not accept ".dat" FSTAT files in input
  writer = new TTNeutralGenesFH(this);

  //set to read mode:
  writer->set_isInputHandler(true);

  //attach to file manager:
  loader->attach_reader(writer);

  //add to list of FileHandlers, will be deleted upon destruction
  _writers.push_back( writer );

  // Add a reader for ".dat" FSTAT files:
  writer = new TTNeutralGenesFH(this);
  writer->set_isInputHandler(true);
  writer->set_extension(".dat");
  loader->attach_reader(writer);

  _writers.push_back( writer );

  // --- WRITERS ---
  Param* param_logtime = get_parameter("ntrl_output_logtime");
  TMatrix logtime_matrix;
  bool logtime_isMatrix = 0;

  if(param_logtime->isMatrix()) {
    param_logtime->getMatrix(&logtime_matrix);
    logtime_isMatrix = 1;
  }

  if( get_parameter("ntrl_save_genotype")->isSet() ) {

    writer = new TTNeutralGenesFH(this);

    if(logtime_isMatrix)
      writer->set_multi(true, true, 1, &logtime_matrix, get_parameter("ntrl_output_dir")->getArg(), this);

    else
      writer->set(true, param_logtime->isSet(), 1, (param_logtime->isSet() ? (int)param_logtime->getValue() : 0), 0, get_parameter("ntrl_output_dir")->getArg(), this);
    //                 rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref

    // check the output file type
    string file_type = get_parameter("ntrl_save_genotype")->getArg();

    // lowercase the arg string:
    std::for_each(file_type.begin(), file_type.end(), [](char& c){c = ::tolower(c);});

    if(file_type.length() == 0 || //default mode is tabular
        file_type == "tab")
    {
      writer->setOutputOption("allele");
      writer->set_write_fct( &TTNeutralGenesFH::write_TAB );
    }
    else if(file_type == "snp_tab")
    {
      writer->setOutputOption("snp");
      writer->set_write_fct( &TTNeutralGenesFH::write_TAB );
    }
    else if(file_type == "fstat")
    {

      writer->set_write_fct( &TTNeutralGenesFH::write_FSTAT );
      writer->set_extension(".dat");

    }
    else if(file_type == "genepop")
    {
      writer->set_write_fct( &TTNeutralGenesFH::write_GENEPOP );
    }
    else if(file_type == "plink")
    {
      writer->set_write_fct( &TTNeutralGenesFH::write_PLINK );
    }

    else
      fatal("parameter \"ntrl_save_genotype\" options are \"TAB\", \"SNP_TAB\", \"FSTAT\", \"GENEPOP\" or \"PLINK\".\n");

    loader->attach(writer);

    _writers.push_back( writer );
  }

  // new writer
  if( get_parameter("ntrl_save_fsti")->isSet() ) {

    writer = new TTNeutralGenesFH(this);

    if(logtime_isMatrix)
      writer->set_multi(true, true, 1, &logtime_matrix, get_parameter("ntrl_output_dir")->getArg(), this);
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    else writer->set(true, param_logtime->isSet(), 1, (param_logtime->isSet() ? (int)param_logtime->getValue() : 0), 0, get_parameter("ntrl_output_dir")->getArg(), this);

    writer->set_write_fct( &TTNeutralGenesFH::write_Fst_i );

    writer->set_extension(".fsti");

    loader->attach(writer);

    _writers.push_back( writer );
  }

  // new writer
  if( get_parameter("ntrl_save_freq")->isSet() ) {

    writer = new TTNeutralGenesFH(this);

    writer->set_extension(".freq");

    if (logtime_isMatrix)
      writer->set_multi(true, true, 1, &logtime_matrix, get_parameter("ntrl_output_dir")->getArg(), this);
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    else writer->set(true, param_logtime->isSet(), 1, (param_logtime->isSet() ? (int)param_logtime->getValue() : 0), 0, get_parameter("ntrl_output_dir")->getArg(), this);

    //check validity of output option:

    if(get_parameter("ntrl_save_freq")->getArg() == "allfreq") {

      warning("option \"allfreq\" to \"ntrl_save_freq\" is deprecated, using \"locus\" instead\n");

      writer->setOutputOption("locus");

    } else if(get_parameter("ntrl_save_freq")->getArg() == "vcomp") {

      warning("option \"vcomp\" to \"ntrl_save_freq\" is deprecated, using \"allele\" instead\n");

      writer->setOutputOption("allele");

    } else if( get_parameter("ntrl_save_freq")->getArg() != "1" &&
        get_parameter("ntrl_save_freq")->getArg() != "locus" &&
        get_parameter("ntrl_save_freq")->getArg() != "allele") {

      fatal("parameter \"ntrl_save_freq\" options are \"locus\" or \"allele\".\n");

    } else
      writer->setOutputOption(get_parameter("ntrl_save_freq")->getArg());

    writer->set_write_fct( &TTNeutralGenesFH::write_varcompWC );

    loader->attach(writer);

    _writers.push_back( writer );
  }


  // Ohta's (1982) D statistics
  if(get_parameter("ntrl_ohta_output")->isSet()) {

    //  Output Ohta stats :
    //    Only if pop alive
    //    Only for diallelic mutation models
    //    Only for multi-population scenarios
    if ((_allele_num > 2) || (SIMenv::MainSim->get_pop()->getPatchNbr() < 2)) {
      fatal("output option \"ntrl_ohta_output\" is only valid for diallelic neutral markers and multiple patches!\n");
    }

    if(_ohtaStats == NULL) _ohtaStats = new TTNOhtaStats(this);

    Param* param = get_parameter("ntrl_ohta_logtime");

    if(param->isMatrix()) {

      TMatrix temp;
      param->getMatrix(&temp);
      _ohtaStats->set_multi(true, true, 1, &temp, get_parameter("ntrl_output_dir")->getArg(), this);

    } else   //  rpl_per, gen_per, rpl_occ, gen_occ, rank (0), path, self-ref
      _ohtaStats->set(true, true, 1, (param->isSet() ? (int)param->getValue() : 0),
                   0, get_parameter("ntrl_output_dir")->getArg(),this);

    loader->attach(_ohtaStats);
  }
  else if(_ohtaStats != NULL) {
    delete _ohtaStats;
    _ohtaStats = NULL;
  }

}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoNeutralGenes::loadStatServices  (StatServices* loader)
{
  //allocate the stat handler
  if(_stats) delete _stats;

  // this makes sure that the trait index is reset correctly between simulations
  _stats = new TTNeutralGenesSH(this);

  loader->attach(_stats);

}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTNeutralGenes* TProtoNeutralGenes::hatch ()
{
  TTNeutralGenes* kid = new TTNeutralGenes();

  kid->set_proto(this);
  kid->set_mut_func_ptr(_mutate_func_ptr);
  kid->set_inherit_func_ptr(_inherit_func_ptr);

  return kid;
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoNeutralGenes::inherit_free (sex_t SEX, unsigned char* seq, const unsigned char** parent)
{
  //  cout << "TProtoNeutralGenes::inherit_free\n";

  for(unsigned int i = 0; i < _locus_num; ++i)
    seq[i] = parent[RAND::RandBool()][i];
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoNeutralGenes::inherit_low (sex_t SEX, unsigned char* seq, const unsigned char** parent)
{
  unsigned int prevLoc = 0, cEnd;
  //  bool flipper;

  vector< pair<unsigned int, unsigned int> > recTable = _map.reduceJunctions(SEX, _mapIndex);

  //the table containing which homologous chromosome copy we start with, for each chromosome
  //  vector< bool > & firstRecPos = _map.getFirstRecPosition(SEX);

  //number of x-overs
  unsigned int nbRec = recTable.size();

#ifdef _REC_DEBUG_
  cout << "TProtoNeutralGenes::inherit_low; nb Rec = "<<nbRec - 1<<endl;
  cout << "   --sex = "<<SEX<<"\n";
#endif


  vector< pair<unsigned int, unsigned int> >::const_iterator xover = recTable.begin();

  while(xover != recTable.end()) {

#ifdef _REC_DEBUG_
    cout<< "   copy seq from "<<prevLoc<<" to "<<xover->first
        <<" ("<<(xover->first - prevLoc)<<" loc) ("
        <<(xover->first - prevLoc)<<"B) on side "<<xover->second<<std::endl;
#endif

    memcpy(&seq[prevLoc], &parent[xover->second][prevLoc], (xover->first - prevLoc));

    prevLoc = xover->first;

    xover++;
  }

//
//#ifdef _REC_DEBUG_
//  cout << "TProtoNeutralGenes::inherit_low; nb Rec = "<< nbRec-1 << endl;
//  cout << "   --sex = "<<SEX<<"\n ";
//#endif
//
//  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {
//
//    flipper = firstRecPos[c];
//
//    cEnd = cStart + _numLociPerChrmsm[c]; //last locus of focal chromosome
//
//    prevLoc = cStart; //cStart = first locus of focal chromosome
//
//#ifdef _REC_DEBUG_
//    //do recombination chromosome-wise
//    cout<<"   --chrm "<<c<<" side="<<firstRecPos[c]<<endl;
//#endif
//
//    // check if we have to process x-over on focal chromosome
//    for(; rec < nbRec && recTable[rec] < cEnd; ++rec) {
//
//#ifdef _REC_DEBUG_
//      cout << "   ["<<rec<<"] copy from "<<prevLoc<<" to "<<recTable[rec]
//           << "    ("<<(recTable[rec] - prevLoc)<<" loc) on side "<<flipper<<endl;
//#endif
//      //skip recombination events that would lead to copying 0 byte
////      if(recTable[rec] == cStart) {
////        //but switch side for next bloc to copy on this chromosome
////        //absolutely necessary to be in sync with other traits on the map
////        flipper = !flipper;
////        continue;
////      }
//
//      memcpy(&seq[prevLoc], &parent[flipper][prevLoc], (recTable[rec] - prevLoc));
//
//      prevLoc = recTable[rec];
//
//      flipper = !flipper;
//    }
//
//#ifdef _REC_DEBUG_
//    cout <<"   --copy end of chrmsm from "<<prevLoc<<" to "<<cEnd
//        <<"   ("<<(cEnd - prevLoc)<<" loc) on side "<<flipper<<endl;
//#endif
//
//    //copy what's left between the last x-over point and the end of the chrmsme
//    memcpy(&seq[prevLoc], &parent[flipper][prevLoc], (cEnd - prevLoc));
//
//    cStart += _numLociPerChrmsm[c];
//
//  }

#ifdef _REC_DEBUG_
  //  cout << "parent chromosomes:\n --0:";
  //  unsigned int loc = 0;
  //  for (unsigned int c = 0; c < _numChromosome; ++c) {
  //    cout<<" ";
  //    for(unsigned int i = 0; i < _numLociPerChrmsm[c] && loc < _locus_num; ++i)
  //      cout << (int)parent[0][loc++];
  //  }
  //  cout << "\n --1:";
  //  loc = 0;
  //  for (unsigned int c = 0; c < _numChromosome; ++c) {
  //    cout<<" ";
  //    for(unsigned int i = 0; i < _numLociPerChrmsm[c] && loc < _locus_num; ++i)
  //      cout << (int)parent[1][loc++];
  //  }
  //
  //  cout << "\ngamete:\n --0:";
  //  loc = 0;
  //  for (unsigned int c = 0; c < _numChromosome; ++c) {
  //    cout<<" ";
  //    for(unsigned int i = 0; i < _numLociPerChrmsm[c] && loc < _locus_num; ++i)
  //      cout << (int)seq[loc++];
  //  }
  //    cout << "\n\n";
#endif

}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool TProtoNeutralGenes::retrieve_data ( BinaryStorageBuffer* reader )
{
  unsigned int dummy;
  reader->read(&dummy, sizeof(int));
  if(dummy != _locus_num ){
    warning("Neutral mutation trait::locus number in binary source file differs from parameter value!\n\
 >>>> adjusting locus number to match source population: %i set to %i\n", _locus_num, dummy);
    _locus_num = dummy;
  }
  return true;
}
bool TProtoNeutralGenes::resetParameterFromSource (std::string param, SimComponent* cmpt)
{
  TProtoNeutralGenes *srcProto = dynamic_cast< TProtoNeutralGenes* >(cmpt);

  if( param != "ntrl_genetic_map" ) return false;

  Param *srcMap = srcProto->get_parameter(param);

  if(!srcMap->isSet()) return error("parameter \"ntrl_genetic_map\" not set in source.\n");


  //@TODO need to implement a way to update the genetic map of a trait in GeneticMap
  return false;
}
// ----------------------------------------------------------------------------------------

//                                 N E U T R A L   T R A I T
//----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
double  TTNeutralGenes::get_allele_value     (int loc, int all)  const
{
  return ( !(loc<(int)_myProto->get_locus_num()) || !(all<(int)_myProto->get_ploidy()) ? 0 : (double)_sequence[all][loc]);
}
//----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
void    TTNeutralGenes::set_allele_value (unsigned int locus, unsigned int allele, double value)
{
  assert(locus < _myProto->get_locus_num() && allele < 2);
  _sequence[allele][locus] = (unsigned char)value;
}

//----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTNeutralGenes& TTNeutralGenes::operator= (const TTrait& T)
{
  const TTNeutralGenes& TN = dynamic_cast<const TTNeutralGenes&> (T);

  if(this != &TN) {

    reset();

    init();

    memcpy(_sequence[0], TN._sequence[0], _myProto->get_locus_num());
    memcpy(_sequence[1], TN._sequence[1], _myProto->get_locus_num());

  }

  return *this;
}
//-----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTNeutralGenes::operator== (const TTrait& T)
    {
  if(_type.compare(T.get_type()) != 0) return false;
  const TTNeutralGenes& TN = dynamic_cast<const TTNeutralGenes&> (T);

  if(this != &TN) {
    if(_myProto->get_locus_num() != TN._myProto->get_locus_num()) return false;
    if(_myProto->get_allele_num() != TN._myProto->get_allele_num()) return false;
    if(_myProto->get_ploidy() != TN._myProto->get_ploidy()) return false;
  }
  return true;
    }
//-----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTNeutralGenes::operator!= (const TTrait& T)
    {
  if(!((*this) == T))
    return true;
  else
    return false;
    }
// ----------------------------------------------------------------------------------------
// Destructor
// ----------------------------------------------------------------------------------------
TTNeutralGenes::~TTNeutralGenes()
{
  if(_sequence != NULL){
    for(unsigned int i = 0; i < _myProto->get_ploidy(); i++)
      delete [] _sequence[i];
    delete [] _sequence;
  }
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::init ()
{
  if(_sequence != NULL)
    fatal("TTNeutralGenes::init::_sequence is not NULL !\n");

  //assume _ploidy = 2;

  _sequence = new unsigned char* [2];

  _sequence[0] = new unsigned char[_myProto->get_locus_num()];
  _sequence[1] = new unsigned char[_myProto->get_locus_num()];

  memset(_sequence[0], 1, _myProto->get_locus_num());
  memset(_sequence[1], 1, _myProto->get_locus_num());

}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::init_sequence ()
{
  if(_sequence == NULL) { //that should never happen
    _sequence = new unsigned char* [_myProto->get_ploidy()];
    for(unsigned int i = 0; i < _myProto->get_ploidy(); i++)
      _sequence[i] = new unsigned char[_myProto->get_locus_num()];
  }

  if(_myProto->get_init_model() == 1) {
    for(unsigned int i = 0; i < _myProto->get_ploidy(); ++i)
      for(unsigned int j = 0; j < _myProto->get_locus_num(); j++) {

        if(_myProto->get_allele_num() > 2)
          _sequence[i][j] = (unsigned char)RAND::Uniform(_myProto->get_allele_num());
        else
          _sequence[i][j] = (unsigned char)RAND::Bernoulli(0.5);
      }
  } else if (_myProto->get_init_model() == 3 ) {

    memset(_sequence[0], 0, _myProto->get_locus_num());
    memset(_sequence[1], 0, _myProto->get_locus_num());

    mutate(); //do one round of mutation

  } else { //model 0; all monomorphic

    memset(_sequence[0], 0, _myProto->get_locus_num());
    memset(_sequence[1], 0, _myProto->get_locus_num());

  }
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::reset()
{
  if(_sequence != NULL) {

    for(unsigned int i = 0; i < _myProto->get_ploidy(); i++)  delete [] _sequence[i];

    delete [] _sequence;

    _sequence = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::set_sequence(void** seq)
{
  reset(); init();
  memcpy(_sequence[0],seq[0],_myProto->get_locus_num());
  memcpy(_sequence[1],seq[1],_myProto->get_locus_num());
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::show_up ()
{
  message("\n  Trait's type: ntrl\n\
       locus: %i\n\
     alleles: %i\n\
    _sequence:",_myProto->get_locus_num(), _myProto->get_allele_num());

  for(unsigned int i = 0; (i < _myProto->get_locus_num() && i < 10); i++)
    message("\n              %i %i",(int)_sequence[0][i],(int)_sequence[1][i]);
  if(_myProto->get_locus_num() > 10) message("\n              ...");
  message("\n");
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::store_data       (BinaryStorageBuffer* saver)
{
  for(unsigned int i = 0; i < _myProto->get_locus_num(); ++i)
    for(unsigned int j = 0; j < _myProto->get_ploidy(); ++j)
      saver->store(&_sequence[j][i], 1);
}
// ----------------------------------------------------------------------------------------
// retrieve_data
// ----------------------------------------------------------------------------------------
bool TTNeutralGenes::retrieve_data    (BinaryStorageBuffer* reader)
{
  for(unsigned int i = 0; i < _myProto->get_locus_num(); ++i)
    for(unsigned int j = 0; j < _myProto->get_ploidy(); ++j)
      reader->read(&_sequence[j][i], 1);
  return true;
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::inherit (const TTrait* mother, const TTrait* father)
{
  const unsigned char** mother_seq = (const unsigned char**)mother->get_sequence();
  const unsigned char** father_seq = (const unsigned char**)father->get_sequence();

  (_myProto->* _inherit_func_ptr) (FEM, _sequence[FEM], mother_seq);

  (_myProto->* _inherit_func_ptr) (MAL, _sequence[MAL], father_seq);
}
// ----------------------------------------------------------------------------------------
// mutate_SSM
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::mutate_SSM ()
{
  unsigned int mutAll, mutLocus;
  bool direction;
  unsigned int NbMut = _myProto->get_num_mutations();

  for(; NbMut != 0; NbMut--)
  {
    mutLocus = RAND::Uniform( _myProto->get_locus_num() );
    mutAll = RAND::RandBool(); //RAND::Uniform( _ploidy); <--- only diploids for now
    direction = RAND::RandBool();
    //alleles values are from 0 to NtrlAll - 1 !!!
    if(direction && _sequence[mutAll][mutLocus] < _myProto->get_allele_num()-1)
      _sequence[mutAll][mutLocus] += 1; //one step to the right
    else if(_sequence[mutAll][mutLocus] > 0) // !direction || all==_allele_num
      _sequence[mutAll][mutLocus] -= 1; //one step to the left
    else //!direction && all == 0
      _sequence[mutAll][mutLocus] += 1;
  }
}
// ----------------------------------------------------------------------------------------
// mutate_KAM
// ----------------------------------------------------------------------------------------
void TTNeutralGenes::mutate_KAM ()
{
  unsigned int mutAll, mutLocus;
  unsigned char mut;
  unsigned int NbMut = _myProto->get_num_mutations();

  for(; NbMut != 0; NbMut--) {
    mutLocus = RAND::Uniform( _myProto->get_locus_num());
    mutAll = RAND::RandBool(); //RAND::Uniform( _ploidy); <--- only diploids for now
    //assign an arbitrary allele value:
    do{
      mut = (unsigned char) (RAND::Uniform(_myProto->get_allele_num()));
    } while (mut == _sequence[mutAll][mutLocus]);
    _sequence[mutAll][mutLocus] = mut;
  }
}
// ----------------------------------------------------------------------------------------
// mutate_2all
// ----------------------------------------------------------------------------------------
inline void TTNeutralGenes::mutate_2all ()
{
  unsigned int mutAll, mutLocus;
  unsigned int NbMut = _myProto->get_num_mutations();

  for( ; NbMut > 0; NbMut--) {
    mutLocus = RAND::Uniform( _myProto->get_locus_num());
    mutAll = RAND::RandBool(); //RAND::Uniform( _ploidy); <--- only diploids for now
    _sequence[mutAll][mutLocus] = !_sequence[mutAll][mutLocus];
  }
}

// ----------------------------------------------------------------------------------------

//                     N E U T R A L   T R A I T   F I L E   H A N D L E R

// ----------------------------------------------------------------------------------------
// setOutputOption
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::setOutputOption(string opt)
{

  if(opt != "1")              //it means that the param received an argument value
    _output_option = opt;
  else
    _output_option = "locus"; //default
}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::FHwrite  () 
{
  if(!_pop->isAlive()) return;

  // reset the pop ptr from the file services, will be the main metapop without sub sampling
  // or a sub sampled pop otherwise:

  _pop = get_service()->getSampledPop();

  (this->*write_fct)();

  // reset the pop ptr to the main pop
  _pop = get_service()->get_pop_ptr();

}

// ----------------------------------------------------------------------------------------
// write_TAB
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_TAB ()
{
  /**The file extension is ".txt".*/
  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  unsigned char** seq;
  Patch* current_patch;
  Individual *ind;

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName()
                                        + get_extension();

#ifdef _DEBUG_
  message("TTNeutralGenesFH::write_TAB (%s)\n",filename.c_str());
#endif

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open TAB output file!!\n");

  FILE<<"pop";

  for (unsigned int i = 0; i < nb_locus; ++i) {

    if( _output_option == "snp") {

      FILE<<" l"<<i+1;

    } else {
      for (unsigned int j = 0; j < ploidy; ++j)
        FILE<<" l"<<i+1<<"a"<<j+1;
    }
  }
  //add names for the three last fields:
  FILE<<" age sex home ped isMigrant father mother ID\n";

  for (unsigned int i = 0; i < patchNbr; ++i) {

    current_patch = _pop->getPatch(i);

    write_patch_TAB(current_patch, FEM, OFFSx, FILE);
    write_patch_TAB(current_patch, MAL, OFFSx, FILE);
    write_patch_TAB(current_patch, FEM, ADLTx, FILE);
    write_patch_TAB(current_patch, MAL, ADLTx, FILE);

  }

  FILE.close();

}
// ----------------------------------------------------------------------------------------
// write_patch_TAB
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_patch_TAB(Patch* patch, sex_t SEX, age_idx AGE, ofstream &FH)
{
  unsigned char** seq;
  Individual *ind;

  for (unsigned int j = 0; j < patch->size(SEX, AGE); ++j) {

    FH<<patch->getID() + 1<<" ";

    ind = patch->get(SEX, AGE, j);
    seq = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    if(_output_option == "snp") {

      for(unsigned int k = 0; k < _FHLinkedTrait->get_locus_num(); ++k)
        FH<<(unsigned int)(seq[0][k])+(unsigned int)(seq[1][k])<<" ";

    } else {

      for(unsigned int k = 0; k < _FHLinkedTrait->get_locus_num(); ++k) {
        for (unsigned int l = 0; l < _FHLinkedTrait->get_ploidy(); ++l) {
          FH<<(unsigned int)(seq[l][k]+1)<<" ";
        }
      }
    }
    FH << AGE <<" "
        <<SEX<<" "
        <<ind->getHome()+1<<" "
        <<ind->getPedigreeClass()<<" "
        << (ind->getFather() && ind->getMother() ?
            (ind->getFather()->getHome()!=patch->getID()) + (ind->getMother()->getHome()!= patch->getID()) : 0)
            <<" "
        <<ind->getFatherID()<<" "
        <<ind->getMotherID()<<" "
        <<ind->getID()<<std::endl;

  }

}
// ----------------------------------------------------------------------------------------
// write_PLINK
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_PLINK ()
{

  if(_FHLinkedTrait->get_allele_num() > 2)
    fatal("PLINK file output for the neutral loci is only possible for di-allelic loci (for now)\n");


  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  Patch* current_patch;
  age_t pop_age = _pop->getCurrentAge(); //flag telling which age class should contain individuals

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + "-ntrl.ped";

#ifdef _DEBUG_
  message("TTNeutralGenesFH::write_PLINK (%s)\n",filename.c_str());
#endif

  // the PED file -------------------------------------------------------------------------
  ofstream PED (filename.c_str(), ios::out);

  if(!PED) fatal("could not open plink .ped output file!!\n");

  for (unsigned int i = 0; i < patchNbr; ++i) {

    current_patch = _pop->getPatch(i);

    if( pop_age & OFFSPRG )
      print_PLINK_PED(PED, OFFSx, current_patch);

    if( pop_age & ADULTS )
      print_PLINK_PED(PED, ADLTx, current_patch);

  }


  PED.close();

  // the MAP file -------------------------------------------------------------------------
  filename = get_path() + this->get_service()->getGenerationReplicateFileName() + "-ntrl.map";

  ofstream MAP (filename.c_str(), ios::out);

  if(!MAP) fatal("could not open plink .map output file!!\n");

  double **map;
  map = new double* [nb_locus];
  for(unsigned int k = 0; k < nb_locus; ++k) map[k] = new double[2];

  bool found = _FHLinkedTrait->_map.getGeneticMap(_FHLinkedTrait->get_type(), map, nb_locus);

  if( found ) {

    // MAP FORMAT (PLINK1.9): chrmsm ID; Loc ID; position (cM); bp ID
    for(unsigned int k = 0; k < nb_locus; ++k) {
      MAP<<map[k][0]+1<<" "<<"loc"<<k+1<<" "<<map[k][1]<<" "<<k+1<<endl;
    }
  } else { // trait didn't register a genetic map, loci are unlinked (free recombination)

    warning("PLINK .map file: we assume ntrl loci are unlinked, separated by 50M and on a single chromosome\n");

    // we're gonna set all loci on a single chrmsme, but 50M apart
    for(unsigned int k = 0; k < nb_locus; ++k) {
      MAP<<"1 "<<"loc"<<k+1<<" "<< k*5000.0 + 1.0<<" "<<k+1<<endl;
    }
  }

  MAP.close();

  for(unsigned int k = 0; k < nb_locus; ++k) delete [] map[k];
  delete [] map;
}

// ----------------------------------------------------------------------------------------
// print PED
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::print_PLINK_PED(ofstream& FH, age_idx Ax, Patch *patch)
{
  Individual *ind;
  unsigned char** seq;
  char BASE[2] = {'A','G'};
  unsigned int loc;
  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();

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


  for (unsigned int j = 0; j < patch->size(FEM, Ax); ++j) {

    ind = patch->get(FEM, Ax, j);

    FH<<"fam"<<ind->getHome()+1
        <<" "<<ind->getID();         // don't add +1 to keep IDs consistent across files

    if(Ax == OFFSx)
      FH<<ind->getFatherID()<<" "<<ind->getMotherID(); //parents may be in file for offspring, although not guaranteed
    else
      FH<<" 0 0"; //parents not in file for adults

    FH<<" 2 -9";

    seq = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(unsigned int k = 0; k < nb_locus; ++k) {
        FH<<" "<< BASE[ seq[FEM][k] ]<<" "<< BASE[ seq[MAL][k] ];  // the maternally inherited allele comes first
    }

    FH <<std::endl;

  }

  for (unsigned int j = 0; j < patch->size(MAL, Ax); ++j) {

    ind = patch->get(MAL, Ax, j);

    FH<<"fam"<<ind->getHome()+1
        <<" "<<ind->getID();

    if(Ax == OFFSx)
      FH<<ind->getFatherID()<<" "<<ind->getMotherID(); //parents may be in file for offspring, although not guaranteed
    else
      FH<<" 0 0"; //parents not in file for adults

    FH<<" 1 -9";

    seq = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(unsigned int k = 0; k < nb_locus; ++k) {
      FH<<" "<< BASE[ seq[FEM][k] ]<<" "<< BASE[ seq[MAL][k] ];  // the maternally inherited allele comes first
    }

    FH<<std::endl;

  }
}
// ----------------------------------------------------------------------------------------
// write_FSTAT
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_FSTAT ()
{
  /**The file format is FSTAT-like, with extra info about the individual added
   * (age, sex, pedigree, origin). The file extension is ".dat".*/
  unsigned int position;
  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_all   = _FHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  unsigned char** seq;
  Patch* current_patch;
  Individual *ind;

  position = nb_all > 99 ? 3 : nb_all > 9 ? 2 : 1; //assumes nb_all not sup. to 999

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName()
                                        + get_extension();

#ifdef _DEBUG_
  message("TTNeutralGenesFH::FHwrite (%s)\n",filename.c_str());
#endif

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open FSTAT output file!!\n");

  FILE<<patchNbr<<" "<< nb_locus + 4 <<" "<<nb_all<<" "<<position<<"\n";

  for (unsigned int i = 0; i < nb_locus; ++i)
    FILE<<"loc"<<i+1<<"\n";

  //add names for the three last fields:
  FILE<<"age\n"<<"sex\n"<<"ped\n"<<"origin\n";

  for (unsigned int i = 0; i < patchNbr; ++i) {

    current_patch = _pop->getPatch(i);

    write_patch_FSTAT(current_patch, FEM, OFFSx, FILE, position);
    write_patch_FSTAT(current_patch, MAL, OFFSx, FILE, position);
    write_patch_FSTAT(current_patch, FEM, ADLTx, FILE, position);
    write_patch_FSTAT(current_patch, MAL, ADLTx, FILE, position);

  }

  FILE.close();

}
// ----------------------------------------------------------------------------------------
// write_patch_FSTAT
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_patch_FSTAT(Patch* patch, sex_t SEX, age_idx AGE, ofstream &FH, unsigned int digits)
{
  unsigned char** seq;
  Individual *ind;

  for (unsigned int j = 0; j < patch->size(SEX, AGE); ++j) {

    FH<<patch->getID() + 1<<" ";
    ind = patch->get(SEX, AGE, j);
    seq = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(unsigned int k = 0; k < _FHLinkedTrait->get_locus_num(); ++k) {
      for (unsigned int l = 0; l < _FHLinkedTrait->get_ploidy(); ++l) {
        FH.fill('0');
        FH.width(digits);
        FH<<(unsigned int)(seq[l][k]+1);
      }
      FH<<" ";
    }

    FH << AGE <<" "
        <<SEX<<" "
        <<ind->getPedigreeClass()<<" "
        <<ind->getHome()+1<<std::endl;
  }

}
// ----------------------------------------------------------------------------------------
// write_GENEPOP
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_GENEPOP ()
{
  /**The file format is GENEPOP-like, with extra info about the individual added
   *  (age, sex, pedigree, origin). The file extension is ".txt".*/
  unsigned int position;
  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_all   = _FHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  unsigned char** seq;
  Patch* current_patch;
  Individual *ind;

  position = nb_all > 99 ? 3 : 2; //assumes nb_all not sup. to 999

  if(ploidy == 1) position = 1;

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName()
                                        + get_extension();

#ifdef _DEBUG_
  message("TTNeutralGenesFH::FHwrite (%s)\n",filename.c_str());
#endif

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open FSTAT output file!!\n");

  FILE<<"Title line: "<<patchNbr<<" patches, "<<nb_locus<<" loci with "<<nb_all<<" alleles\n";

  for (unsigned int i = 0; i < nb_locus; ++i)
    FILE<<"loc"<<i+1<<", ";

  //add names for the three last fields:
  FILE<<"age, sex, ped, origin\n";

  for (unsigned int i = 0; i < patchNbr; ++i) {

    current_patch = _pop->getPatch(i);

    FILE<<"POP\n";

    write_patch_GENEPOP(current_patch, FEM, OFFSx, FILE, position);
    write_patch_GENEPOP(current_patch, MAL, OFFSx, FILE, position);
    write_patch_GENEPOP(current_patch, FEM, ADLTx, FILE, position);
    write_patch_GENEPOP(current_patch, MAL, ADLTx, FILE, position);


  }

  FILE.close();

}
// ----------------------------------------------------------------------------------------
// write_patch_GENEPOP
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_patch_GENEPOP(Patch* patch, sex_t SEX, age_idx AGE, ofstream &FH, unsigned int digits)
{
  unsigned char** seq;
  Individual *ind;

  for (unsigned int j = 0; j < patch->size(SEX, AGE); ++j) {

    FH<<patch->getID() + 1<<", ";
    ind = patch->get(SEX, AGE, j);
    seq = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    for(unsigned int k = 0; k < _FHLinkedTrait->get_locus_num(); ++k) {
      for (unsigned int l = 0; l < _FHLinkedTrait->get_ploidy(); ++l) {
        FH.fill('0');
        FH.width(digits);
        FH<<(unsigned int)(seq[l][k]+1);
      }
      FH<<" ";
    }

    FH << AGE <<" "
        <<SEX<<" "
        <<ind->getPedigreeClass()<<" "
        <<ind->getHome()+1<<std::endl;
  }

}
// ----------------------------------------------------------------------------------------
// FHread
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::FHread (string& filename)
{ /** reads in only FSTAT format */

  // make sure we are using the whole pop, not a sub-sampled one:
//  Metapop *pop = get_service()->get_pop_ptr();

  unsigned int digit, nloci_infile, nall_infile, npatch_infile;
  //  unsigned int ploidy   = _FHLinkedTrait->get_ploidy();
  unsigned int nb_all   = _FHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  unsigned int extended_num_colums = 0;

  bool is_extended = false;

  ifstream FILE(filename.c_str(),ios::in);

  if(!FILE) fatal("could not open FSTAT input file \"%s\"\n", filename.c_str());

  FILE >> npatch_infile >> nloci_infile >> nall_infile >> digit;

  if(npatch_infile != patchNbr) fatal("number of patch in FSTAT file (%i) differs from simulation settings (%i)\n", npatch_infile, patchNbr);

  if (nloci_infile > nb_locus) {

    is_extended = true;

    extended_num_colums = nloci_infile - nb_locus;

    if(extended_num_colums != FSTAT_EXTRA_INFO_LOCI) {
      error("FSTAT input genotype file \"%s\" has a non-regular number of extra info loci of %i\n", filename.c_str(), extended_num_colums);
      error("Nemo expects %i extra info loci in the extented FSTAT format (age, sex, ped, origin)\n", FSTAT_EXTRA_INFO_LOCI);
      error("Extra info loci will be ignored\n");
    }

  } else if (nloci_infile == nb_locus){

    is_extended = false;

  } else {

    error("when reading the first line of the input FSTAT file \"%s\" \n", filename.c_str());
    fatal("please specify either (num locus) or (num locus + %i) as the second number on the first line of the input file.\n", FSTAT_EXTRA_INFO_LOCI);

  }



  if(nall_infile != nb_all)  fatal("number of alleles in FSTAT file differs from simulation settings\n");

  digit = (int) pow(10.0,(double)digit);

  string str;


#ifdef _DEBUG_
  message(">>>>  -- FSTAT%s file: \n", (is_extended ? " extended" : ""));
  message(">>>>     %i patch, %i loci, %i alleles, %i digits \n", npatch_infile, nloci_infile, nall_infile, digit);
#endif

  // read the locus names
  for(unsigned int i = 0; i < nloci_infile; ++i) {

    FILE >> str;

  }

  unsigned int patch, genot, all0, all1, age, sex, ped, origin;
  age_idx agex;
  Individual *ind;
  unsigned char* seq[2];
  int lnbr = nloci_infile +2; //line counter
  seq[0] = new unsigned char[nb_locus];
  seq[1] = new unsigned char[nb_locus];

  while(FILE>>patch) {

    if(FILE.bad()) {
      error("Reading input genotypes from \"%s\" failed at line %i.\n",filename.c_str(), lnbr);
      FILE.clear();
      FILE >> str;
      fatal("Expecting population number as first element on the line, but received this: %s \n", str.c_str());
    }

    //check patch value
    if(patch > patchNbr) fatal("found an illegal patch identifier in FSTAT file (%i) at line %i",patch, lnbr);

    for(unsigned int i = 0; i < nb_locus; ++i) {
      FILE>>genot;

      all0 = genot/digit;
      all1 = genot%digit;

      if( all0 > nb_all ) {

        error("in FSTAT input file at line %i, locus %i : \
first allele value %d is greater than the max value specified (%i)!\n", lnbr, i+1, all0, nb_all);

        fatal("Please check the input file.\n");

      } else if ( all0 > 0 ) {

        seq[0][i] = all0 - 1;

      } else {

        fatal("in FSTAT input file at line %i, locus %i first allele value: \
allele value 0 is not allowed!\n*** Please check the input file.\n", lnbr, i+1, all0, nb_all);

      }

      if( all1 > nb_all ){

        error("in FSTAT input file at line %i, locus %i : \
second allele value %i is greater than the max value specified (%i)!\n", lnbr, i+1, all1, nb_all);

        fatal("Please check the input file.\n");

      } else if (all1 > 0) {

        seq[1][i] = all1 - 1;

      } else {

        fatal("in FSTAT input file at line %i, locus %i second allele value: \
allele value 0 is not allowed!\n*** Please check the input file.\n", lnbr, i+1, all0, nb_all);

      }
    }

    if(is_extended) {

      if(extended_num_colums == FSTAT_EXTRA_INFO_LOCI) {

        FILE >> age >> sex >> ped >> origin;

        //age index now saved in the FSTAT file
        agex = (static_cast<age_idx> (age) == ADLTx ? ADLTx : OFFSx);

        if(sex > 1)
          fatal("in FSTAT input file at line %i, extra column \"sex\" has irregular value %i, must be 0 or 1\n", lnbr, sex);

      } else { //irregular file
       getline(FILE, str); // we ignore the extra fields, and use default values
       agex = ADLTx;
       sex = FEM;
       ped = 0;
       origin = 1;
      }

    } else {
      // by default, individuals are adult females
      agex = ADLTx;
      sex = FEM;
      ped = 0;
      origin = 1;

    }


    ind = _pop->makeNewIndividual(0, 0, sex_t(sex), origin - 1);
    ind->setPedigreeClass((unsigned char)ped);
    ind->getTrait(_FHLinkedTraitIndex)->set_sequence((void**)seq);

    _pop->getPatch(patch-1)->add(sex_t(sex), agex, ind);

    lnbr++;

  }

  FILE.close();

#ifdef _DEBUG_
  message(">>>>     read FSTAT file with %i lines, %i individuals in pop \n", lnbr, _pop->size());
#endif

  delete [] seq[0];
  delete [] seq[1];
}
// ----------------------------------------------------------------------------------------
// write_Fst_i
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_Fst_i ()
{  
  // make sure we are using the whole pop, not a sub-sampled one:
  Metapop *pop = get_service()->get_pop_ptr();

  if(pop->size(ADULTS) == 0) {
    warning("No adults in pop, not writing the Fst distribution to file.\n");
    return;
  }

  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = pop->getPatchNbr();
  double **fst_i;
  bool added_stater = false;

  TTNeutralGenesSH* stater = _FHLinkedTrait->get_stater();

  if(stater == NULL) {
    stater = new TTNeutralGenesSH(_FHLinkedTrait);
    stater->allocateTables(_FHLinkedTrait->get_locus_num() , _FHLinkedTrait->get_allele_num());
    added_stater = true;
  }

  fst_i = new double* [patchNbr];
  for(unsigned int i = 0; i < patchNbr; i++)
    fst_i[i] = new double [nb_locus];

  stater->setFst_li(patchNbr, nb_locus, fst_i);

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + get_extension();

#ifdef _DEBUG_
  message("TTNeutralGenesFH::FHwrite (%s)\n",filename.c_str());
#endif

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open Fst_i output file!!\n");

  for(unsigned int i = 0; i < patchNbr; ++i)
    FILE<<"patch"<<i+1<<" ";

  FILE<<endl;

  for(unsigned int j = 0; j < nb_locus; ++j) {

    for(unsigned int i = 0; i < patchNbr; i++)
      FILE<<fst_i[i][j]<<" ";

    FILE<<endl;
  }

  FILE.close();

  if(added_stater) delete stater;

  for(unsigned int i = 0; i < patchNbr; i++)
    delete [] fst_i[i];

  delete [] fst_i;

}

// ----------------------------------------------------------------------------------------
// write_varcompWC
// ----------------------------------------------------------------------------------------
void TTNeutralGenesFH::write_varcompWC ()
{  
  // make sure we are using the whole pop, not a sub-sampled one:
  Metapop *pop = get_service()->get_pop_ptr();

  unsigned int nb_allele = _FHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();
  unsigned int patchNbr = pop->getPatchNbr();
  bool added_stater = false;

  age_t AGE = pop->getCurrentAge();

  if(AGE == ALL) {
//    warning("saving only offspring neutral allele stats\n");
    AGE = OFFSPRG;
  }

  age_idx age = (AGE == OFFSPRG ? OFFSx : ADLTx);

//  cout << "----------TTNeutralGenesFH::write_varcompWC----------\n";

//  string pad = "    ";

  TTNeutralGenesSH* stater = _FHLinkedTrait->get_stater();

  if(stater == NULL) {
    stater = new TTNeutralGenesSH(_FHLinkedTrait);
    stater->allocateTables(_FHLinkedTrait->get_locus_num() , _FHLinkedTrait->get_allele_num());
    added_stater = true;
  }

  stater->setAlleleTables(AGE);
  stater->setHeteroTable(AGE);

  TMatrix *globalFreq = stater->getGlobalFreqs();
  DataTable< double > *freqTable = stater->getAlleleFreqTable();
  DataTable< double > *heteroTable = stater->getHeteroTable();
  DataTable< unsigned int > *alleleCountTable = stater->getAlleleCountTable();

  std::string filename = get_path() + this->get_service()->getGenerationReplicateFileName() + get_extension();

#ifdef _DEBUG_
  message("TTNeutralGenesFH::write_varcompWC (%s)\n",filename.c_str());
#endif

  //init
  double* pop_sizes = new double [patchNbr];
  double tot_size;
  double sum_weights = 0;
  double nc;
  unsigned int extantPs = 0;

  tot_size = pop->size(AGE);

  for(unsigned int i = 0; i < patchNbr; i++) {
    pop_sizes[i] = pop->size(AGE, i);
    if(pop_sizes[i]) {
      extantPs++;
      sum_weights += (pop_sizes[i] * pop_sizes[i] / tot_size);
    }
  }

  nc = (tot_size - sum_weights)/(extantPs-1);

  //      unsigned int np = extantPs;
  unsigned int npl = extantPs; //all loci typed in all patches

  //p = _alleleFreqTable
  //pb = _globalAlleleFreq

  //counting num alleles per locus
  unsigned int *alploc = new unsigned int [nb_locus];

  unsigned int **alploc_table = new unsigned int* [nb_locus];

  for(unsigned int i = 0; i < nb_locus; ++i)
    alploc_table[i] = new unsigned int[nb_allele];

  unsigned int tot_num_allele = 0;

  for(unsigned int l = 0; l < nb_locus; ++l){

    alploc[l] = 0;

    for(unsigned int cnt,  a = 0; a < nb_allele; ++a) {

      cnt=0;

      for(unsigned int i = 0; i < patchNbr; i++) {

        cnt += alleleCountTable->get(i,l,a);

      }
      alploc_table[l][a] = (cnt != 0);
      alploc[l] += (cnt != 0);
    }

    tot_num_allele += alploc[l];
  }

  //correspondance with hierfstat implementation:
  //n, and nal are given by pop_sizes, same num ind typed at all loci in each patch
  //nc is the same for each locus
  //nt is given by tot_size, same tot num of ind typed at all loci

  //SSG = het/2 for each allele
  double *SSG = new double[tot_num_allele];
  double *SSP = new double[tot_num_allele];
  double *SSi = new double[tot_num_allele];
  double *loc_id = new double[tot_num_allele];
  double *al_id = new double [tot_num_allele];

  unsigned int all_cntr = 0;

  double het, freq, var;

  //computing sum of squares
  for(unsigned int l = 0; l < nb_locus; ++l) {

    for(unsigned int a = 0; a < nb_allele & all_cntr < tot_num_allele; ++a) {

      if(alploc_table[l][a] == 0) continue; //do not consider alleles not present in the whole pop

      //store locus and all identifiers for output
      loc_id[all_cntr] = l+1;
      al_id[all_cntr] = a+1;

      SSG[all_cntr] = 0;
      SSi[all_cntr] = 0;
      SSP[all_cntr] = 0;

      for(unsigned int p = 0; p < patchNbr; ++p){

        if(!pop->size(AGE, p)) continue; //skip empty patches

        het = heteroTable->get(p, l, a);

        freq = freqTable->get(p, l, a);

        var = freq - globalFreq->get(l, a); //(p_liu - pbar_u)^2

        var *= var;

        SSG[all_cntr] += het;

        SSi[all_cntr] += 2*pop_sizes[p]*freq*(1-freq) - het/2;

        SSP[all_cntr] += 2*pop_sizes[p]*var;
      }

      all_cntr++;
    }

  }

  assert(all_cntr == tot_num_allele);

  // open the file

  ofstream FILE (filename.c_str(), ios::out);

  if(!FILE) fatal("could not open neutral vcomp output file!!\n");

  // print column names


  if(_output_option == "allele") {

    FILE<<"locus allele pbar het siga sigb sigw Fst Fis";

    for (unsigned int p = 1; p <= patchNbr; ++p)
      FILE<<" het.p"<<p;

    for (unsigned int p = 1; p <= patchNbr; ++p)
      FILE<<" freq.p"<<p;

    FILE<<endl;

  } else {

    FILE<<"locus maj.al pbar.maj.al het siga sigb sigw Fst Fis";

    for (unsigned int p = 1; p <= patchNbr; ++p)
      FILE<<" het.p"<<p;

    //allele frequencies in each patch
    for (unsigned int p = 1; p <= patchNbr; ++p)
      //                  for(unsigned int u = 0; u < nb_allele-1; ++u) //skip last allele, can be deduced...
      FILE<<" freq.maj."<<"p"<< p;

    FILE<<endl;
  }

  //-----------------------------------------------------------------------------------------
  // allele specific stats:

  double *MSG = new double[tot_num_allele];
  double *MSP = new double[tot_num_allele];
  double *MSI = new double[tot_num_allele];
  //      double *sigw = new double[tot_num_allele];
  double *siga = new double[tot_num_allele];
  double *sigb = new double[tot_num_allele];

  for(unsigned int i = 0; i < tot_num_allele; ++i){

    MSG[i] = SSG[i] / (2 * tot_size);
    //            sigw[i] = MSG[i]; //wasted!

    MSP[i] = SSP[i] / (npl-1);

    MSI[i] = SSi[i]/ (tot_size - npl);

    sigb[i] = 0.5*(MSI[i] - MSG[i]);

    siga[i] = (MSP[i] - MSI[i])/(2*nc);

    if(_output_option == "allele") {

      FILE<< loc_id[i] << " " << al_id[i] << " "
          //global allele frequency
          << globalFreq->get(loc_id[i] - 1, al_id[i] - 1) << " "
          //average heterozygosity:
          << SSG[i]/tot_size << " "
          //variance components:
          << siga[i] << " " << sigb[i] << " " << MSG[i] << " "
          //Fst
          << siga[i]/(siga[i]+sigb[i]+MSG[i]) << " "
          //Fis
          << sigb[i]/(sigb[i]+MSG[i]) << " ";
      //per patch heterozygosity:
      for (unsigned int p = 0; p < patchNbr; ++p) {
        FILE << heteroTable->get(p, loc_id[i]-1, al_id[i]-1)/pop_sizes[p] << " ";
      }
      //per patch allele frequency:
      for (unsigned int p = 0; p < patchNbr; ++p) {
        FILE << freqTable->get(p, loc_id[i]-1, al_id[i]-1) << " ";
      }

      FILE<< endl;
    }
  }

  //-----------------------------------------------------------------------------------------
  // locus specific stats:

  if(_output_option == "locus") {

    double lsiga, lsigb, lsigw, max_all_frq;
    unsigned int maj_al;

    all_cntr = 0;

    deque <double> loc_het = stater->setHo2(age);

    for(unsigned int i = 0; i < nb_locus; ++i) {

      lsiga = 0;
      lsigb = 0;
      lsigw = 0;

      max_all_frq = 0;

      for(unsigned int l = 0; l < alploc[i]; ++l) {

        lsiga += siga[all_cntr];
        lsigb += sigb[all_cntr];
        lsigw += MSG[all_cntr];

        if(max_all_frq < globalFreq->get(i, al_id[all_cntr]-1 ) ) {
          max_all_frq = globalFreq->get(i, al_id[all_cntr]-1 );
          maj_al = al_id[all_cntr];
        }

        all_cntr++;

      }

      FILE << i+1 <<" "<< maj_al <<" "<< max_all_frq <<" ";
      FILE<< loc_het[i] <<" "<< lsiga << " " << lsigb <<" ";
      FILE<< lsigw << " "<< lsiga /(lsiga + lsigb + lsigw) <<" ";
      FILE<< lsigb /(lsigb + lsigw)<<fflush;
      // patch heterozygosities:

      for(unsigned int p = 0; p < patchNbr; ++p) {
        het = 0;
        for(unsigned int a = 0; a < nb_allele; ++a){
          het += heteroTable->get(p, i, a);
        }
        FILE << " " << het/(2.0*pop_sizes[p]);
      }
      // patch allele freq?
      for(unsigned int p = 0; p < patchNbr; ++p) {
        FILE<< " " << freqTable->get(p, i, maj_al-1);
      }
      FILE << endl;
    }//END for locus

  } //END per locus output


  FILE.close();

  delete[]pop_sizes;
  delete[]alploc;
  for(unsigned int i = 0; i < nb_locus; ++i)
    delete[]alploc_table[i];
  delete[]alploc_table;
  delete[]loc_id;
  delete[]al_id;
  delete[]SSG;
  delete[]SSi;
  delete[]SSP;
  delete[]MSG;
  delete[]MSI;
  delete[]MSP;
  //      delete[]sigw;
  delete[]siga;
  delete[]sigb;

  if(added_stater) delete stater;
}


// ----------------------------------------------------------------------------------------
// TTNOhtaStats::FHwrite
// ----------------------------------------------------------------------------------------
void TTNOhtaStats::FHwrite()
{
  Metapop* pop = get_pop_ptr();
  int patchNbr = pop->getPatchNbr();
  unsigned int nb_allele = _FHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _FHLinkedTrait->get_locus_num();

  //  Output Ohta stats :
  //    Only if pop alive
  //    Only for diallelic mutation models
  //    Only for multi-population scenarios
  if ((!pop->isAlive()) || (nb_allele > 2) || (patchNbr < 2)) {
    return;
  }

  _pairwiseCombs.copy(nChooseKVec(nb_locus, 2));

  unsigned int num_comb = _pairwiseCombs.nrows();

  ostringstream REC;
  Individual* ind;
  Patch* current_patch;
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
      fatal("TTNOhtaStats::FHwrite() One of the patches is void of adults\n");
    total_size += patchSizes[patch];
  }

#ifdef _DEBUG_
  message("TTNOhtaStats::FHwrite:: computing association stats of %i combinations\n", num_comb);
  fflush(stdout);
#endif

  //  cycling through all pairwise locus combinations
  for (size_t pcomb = 0; pcomb < num_comb; pcomb++) {

    size_t loc1 = _pairwiseCombs.get(pcomb,0),
           loc2 = _pairwiseCombs.get(pcomb,1);

    unsigned char** genes;
    map< string, double> meanGenoFreqMap;
    map< string, double> meanHapFreqMap;
    vector< map< string, double > > genoFreqMap = vector< map< string, double > >(patchNbr, map< string, double >());
    vector< map< string, double > > hapFreqMap = vector< map< string, double > >(patchNbr, map< string, double >());
    string twoLocHap;

    char refLoc1, refLoc2;

    current_patch = pop->getPatch(0);

    ind = current_patch->get(FEM, ADLTx, 0);

    genes = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

    //  reference alleles from the first female adult of the first patch
    refLoc1 = genes[0][loc1];
    refLoc2 = genes[0][loc2];

    for(int patch = 0; patch < patchNbr; patch++) {
      current_patch = pop->getPatch(patch);

      //  All adult females in a patch
      for(unsigned int j = 0, size = current_patch->size(FEM, ADLTx); j < size; j++) {
        ind = current_patch->get(FEM, ADLTx, j);
        genes = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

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
        genes = (unsigned char**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();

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

  if(!FILE) fatal("Trait neutral could not open output file: \"%s\"\n",filename.c_str());

#ifdef _DEBUG_
  message("TTNOhtaStats::FHwrite (%s)\n",filename.c_str());
  fflush(stdout);
#endif

//  FILE << "loc1\tloc2\tEij\tDst\tDis\tDstp\tDisp";
  FILE << "loc1\tloc2\tDst\tDis\tDstp\tDisp";
  for(int patch = 0; patch < patchNbr; patch++)
    FILE << "\tr_" << patch+1;
  FILE << endl;

  for (size_t pcomb = 0; pcomb < num_comb; pcomb++) {
    if (!NA[pcomb]) {
      FILE << _pairwiseCombs.get(pcomb,0)+1 << "\t" << _pairwiseCombs.get(pcomb,1)+1 << "\t"
//           << "0\t"
           << Dst[pcomb] << "\t" << Dis[pcomb] << "\t" << Dstp[pcomb] << "\t" << Disp[pcomb];
      for(int patch = 0; patch < patchNbr; patch++)
        FILE << "\t" << rSquare[patch][pcomb];
      FILE << endl;
    }
  }

  FILE.close();
}


// ----------------------------------------------------------------------------------------

//                     N E U T R A L   T R A I T   S T A T   H A N D L E R

// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::init()
{
  StatHandler<TTNeutralGenesSH>::init();

  allocateTables(_SHLinkedTrait->get_locus_num(),_SHLinkedTrait->get_allele_num());
}
// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTNeutralGenesSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTNeutralGenesSH::setStatRecorders ");
#endif
  if(token.compare("coa") == 0) {

    add("Wtn Patch Coancestry (offsprg)","off.theta",OFFSPRG,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setOffsprgCoaMatrix);
    add("Btn Patch Coancestry (offsprg)","off.alpha",OFFSPRG,0,0,&TTNeutralGenesSH::getMeanAlpha,0,0,0);

    add("Wtn Patch Coancestry   (adult)","adlt.theta",ADULTS,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setAdultsCoaMatrix);
    add("Btn Patch Coancestry   (adult)","adlt.alpha",ADULTS,0,0,&TTNeutralGenesSH::getMeanAlpha,0,0,0);

  } else if(token.compare("adlt.coa") == 0) {

    add("Wtn Patch Coancestry   (adult)","adlt.theta",ADULTS,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setAdultsCoaMatrix);
    add("Btn Patch Coancestry   (adult)","adlt.alpha",ADULTS,0,0,&TTNeutralGenesSH::getMeanAlpha,0,0,0);

  } else if(token.compare("off.coa") == 0) {

    add("Wtn Patch Coancestry (offsprg)","off.theta",OFFSPRG,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setOffsprgCoaMatrix);
    add("Btn Patch Coancestry (offsprg)","off.alpha",OFFSPRG,0,0,&TTNeutralGenesSH::getMeanAlpha,0,0,0);

  } else if(token.compare("adlt.coa.persex") == 0) {

    add("Female Theta      (adult)","adlt.theta",ADULTS,0,0,
        &TTNeutralGenesSH::getMeanTheta, 0, 0, &TTNeutralGenesSH::setAdults_Theta);
    add("Female Theta      (adult)","adlt.thetaFF",ADULTS,0,0,&TTNeutralGenesSH::getTheta_FF,0,0,0);
    add("Male Theta        (adult)","adlt.thetaMM",ADULTS,0,0,&TTNeutralGenesSH::getTheta_MM,0,0,0);
    add("Female-Male Theta (adult)","adlt.thetaFM",ADULTS,0,0,&TTNeutralGenesSH::getTheta_FM,0,0,0);

  } else if(token.compare("adlt.coa.within") == 0) {

    add("Wtn Patch Coancestry   (adult)","adlt.theta",ADULTS,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setAdultsCoaWithin);

  } else if(token.compare("off.coa.within") == 0) {

    add("Wtn Patch Coancestry (offsprg)","off.theta",OFFSPRG,0,0,
        &TTNeutralGenesSH::getMeanTheta,0,0,&TTNeutralGenesSH::setOffsprgCoaWithin);

  } else if(token.compare("adlt.coa.between") == 0) {

    add("Btn Patch Coancestry   (adult)","adlt.alpha",ADULTS,0,0,
        &TTNeutralGenesSH::getMeanAlpha,0,0,&TTNeutralGenesSH::setAdultsCoaBetween);

  } else if(token.compare("off.coa.between") == 0) {

    add("Btn Patch Coancestry (offsprg)","off.alpha",OFFSPRG,0,0,
        &TTNeutralGenesSH::getMeanAlpha,0,0,&TTNeutralGenesSH::setOffsprgCoaBetween);

  } else if(token.compare("coa.matrix") == 0) {

    setCoaMatrixRecorders(OFFSPRG, 3);
    setCoaMatrixRecorders(ADULTS, 3);

  } else if(token.compare("off.coa.matrix") == 0) {

    setCoaMatrixRecorders(OFFSPRG, 3);

  } else if(token.compare("adlt.coa.matrix") == 0) {

    setCoaMatrixRecorders(ADULTS, 3);

  } else if(token.compare("coa.matrix.within") == 0) {

    setCoaMatrixRecorders(OFFSPRG, 1);
    setCoaMatrixRecorders(ADULTS, 1);

  } else if(token.compare("off.coa.matrix.within") == 0) {

    setCoaMatrixRecorders(OFFSPRG, 1);

  } else if(token.compare("adlt.coa.matrix.within") == 0) {

    setCoaMatrixRecorders(ADULTS, 1);

  } else if(token.compare("sibcoa") == 0) {

    add("Proportion of full-sib offspring","prop.fsib",OFFSPRG,0,0,
        0,&TTNeutralGenesSH::getSibProportions,0,&TTNeutralGenesSH::setSibStats);
    add("Proportion of paternal half-sib ","prop.phsib",OFFSPRG,1,0,0,&TTNeutralGenesSH::getSibProportions,0,0);
    add("Proportion of maternal half-sib ","prop.mhsib",OFFSPRG,2,0,0, &TTNeutralGenesSH::getSibProportions,0,0);
    add("Proportion of non-sib offspring ","prop.nsib",OFFSPRG,3,0,0,&TTNeutralGenesSH::getSibProportions,0,0);
    add("Coancestry of full-sib offspring","coa.fsib",OFFSPRG,0,0,0,&TTNeutralGenesSH::getSibCoaMeans,0,0);
    add("Coancestry of paternal half-sib ","coa.phsib",OFFSPRG,1,0,0,&TTNeutralGenesSH::getSibCoaMeans,0,0);
    add("Coancestry of maternal half-sib ","coa.mhsib",OFFSPRG,2,0,0,&TTNeutralGenesSH::getSibCoaMeans,0,0);
    add("Coancestry of non-sib offspring ","coa.nsib",OFFSPRG,3,0,0,&TTNeutralGenesSH::getSibCoaMeans,0,0);

  } else if (token == "ntrl.freq") {

    setFreqRecorders(OFFSPRG);
    setFreqRecorders(ADULTS);

  } else if (token == "off.ntrl.freq") {

    setFreqRecorders(OFFSPRG);

  } else if (token == "adlt.ntrl.freq") {

    setFreqRecorders(ADULTS);

    //  } else if (token == "ntrl.freq.patch") {
    //
    //    setFreqRecordersPerPatch(ALL);
    //
    //  } else if (token == "off.ntrl.freq.patch") {
    //
    //    setFreqRecordersPerPatch(OFFSPRG);
    //
    //  } else if (token == "adlt.ntrl.freq.patch") {
    //
    //    setFreqRecordersPerPatch(ADULTS);

  } else if(token.compare("offsprgfstat") == 0 || token.compare("off.fstat") == 0) {

    setFstatRecorders(OFFSPRG);

  } else if(token.compare("adultfstat") == 0 || token.compare("adlt.fstat") == 0) {

    setFstatRecorders(ADULTS);

  } else if(token.compare("fstat") == 0) {

    setFstatRecorders(ALL);

  } else if(token == "off.fstat2") {

    setFstat2Recorders(OFFSPRG);

  } else if(token == "adlt.fstat2") {

    setFstat2Recorders(ADULTS);

  } else if(token == "fstat2") {

    setFstat2Recorders(ALL);

  } else if(token.compare("fstWC") == 0 || token.compare("fstatWC") == 0) {

    setFstatWCRecorders(ALL);

  } else if(token.compare("off.fstWC") == 0 || token.compare("off.fstatWC") == 0) {

    setFstatWCRecorders(OFFSPRG);

  } else if(token.compare("adlt.fstWC") == 0 || token.compare("adlt.fstatWC") == 0) {

    setFstatWCRecorders(ADULTS);

  } else if(token.compare("weighted.fst") == 0) {

    setFstMatrixRecorders(OFFSPRG, 0);
    setFstMatrixRecorders(ADULTS, 0);

  } else if(token.compare("off.weighted.fst") == 0) {

    setFstMatrixRecorders(OFFSPRG, 0);

  } else if(token.compare("adlt.weighted.fst") == 0) {

    setFstMatrixRecorders(ADULTS, 0);

  } else if(token.compare("weighted.fst.matrix") == 0) {

    setFstMatrixRecorders(OFFSPRG, 3);
    setFstMatrixRecorders(ADULTS, 3);

  } else if(token.compare("off.weighted.fst.matrix") == 0) {

    setFstMatrixRecorders(OFFSPRG, 3);

  } else if(token.compare("adlt.weighted.fst.matrix") == 0) {

    setFstMatrixRecorders(ADULTS, 3);

  } else if(token.compare("weighted.fst.within") == 0) {

    setFstMatrixRecorders(OFFSPRG, 1);
    setFstMatrixRecorders(ADULTS, 1);

  } else if(token.compare("off.weighted.fst.within") == 0) {

    setFstMatrixRecorders(OFFSPRG, 1);

  } else if(token.compare("adlt.weighted.fst.within") == 0) {

    setFstMatrixRecorders(ADULTS, 1);

  } else if(token.compare("adlt.NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(ADULTS, true);

  } else if(token.compare("off.NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(OFFSPRG, true);

  } else if(token.compare("NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(ADULTS, true);
    setNeiGeneticDistanceRecorders(OFFSPRG, true);

  } else if(token.compare("mean.NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(ADULTS, false);
    setNeiGeneticDistanceRecorders(OFFSPRG, false);

  } else if(token.compare("adlt.mean.NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(ADULTS, false);

  } else if(token.compare("off.mean.NeiDistance") == 0) {

    setNeiGeneticDistanceRecorders(OFFSPRG, false);

  } else if(token.compare("Dxy") == 0) {

    setDxyRecorders(ADULTS, false);
    setDxyRecorders(OFFSPRG, false);

  } else if(token.compare("off.Dxy") == 0) {

    setDxyRecorders(OFFSPRG, false);

  } else if(token.compare("adlt.Dxy") == 0) {

    setDxyRecorders(ADULTS, false);

  } else if(token.compare("Dxy.patch") == 0) {

    setDxyRecorders(ADULTS, true);
    setDxyRecorders(OFFSPRG, true);

  } else if(token.compare("off.Dxy.patch") == 0) {

    setDxyRecorders(OFFSPRG, true);

  } else if(token.compare("adlt.Dxy.patch") == 0) {

    setDxyRecorders(ADULTS, true);

  } else
    return false;

  return true;
}
// ----------------------------------------------------------------------------------------
// setCoaMatrixRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setCoaMatrixRecorders (age_t AGE, unsigned char dim)
{
  std::ostringstream name, sub_name;

  void (TTNeutralGenesSH::* setter) () = (AGE == ADULTS ?
      ( dim & 3 ? &TTNeutralGenesSH::setAdultsCoaMatrix :
          dim & 2 ? &TTNeutralGenesSH::setAdultsCoaBetween :
              &TTNeutralGenesSH::setAdultsCoaWithin ) :
              ( dim & 3 ? &TTNeutralGenesSH::setOffsprgCoaMatrix :
                  dim & 2 ? &TTNeutralGenesSH::setOffsprgCoaBetween :
                      &TTNeutralGenesSH::setOffsprgCoaWithin) );

  const char *prefix = (AGE == ADULTS ? "adlt." : "off.");

  unsigned int nbpatch =  _pop->getPatchNbr();
  unsigned int scale = (unsigned int)pow(10.0, (int)log10((float)nbpatch) + 1);

  if(dim & 1) {
    name<<"Wtn Patch Coancestry ("<<prefix<<")";
    sub_name<< prefix << "theta";
    add(name.str(), sub_name.str(),  AGE,0, 0, &TTNeutralGenesSH::getMeanTheta, 0, 0, setter);
    name.str("");
    sub_name.str("");
  }
  if(dim & 2){
    name<<"Btn Patch Coancestry ("<<prefix<<")";
    sub_name<< prefix << "alpha";
    add(name.str(), sub_name.str(),  AGE, 0, 0, &TTNeutralGenesSH::getMeanAlpha, 0, 0, (!(dim&1) ? setter : 0) );
    name.str("");
    sub_name.str("");
  }
  if(dim & 1) {
    for(unsigned int i = 0; i < nbpatch; ++i) {
      name<<"coancestry "<<i+1<<"."<<i+1;
      sub_name<< prefix << "coa" << i+1 << "." << i+1;
      add(name.str(), sub_name.str(),  AGE, i*scale + i, 0, 0, &TTNeutralGenesSH::getCoa, 0, 0);
      name.str("");
      sub_name.str("");
    }
  }
  if(dim & 2){
    for(unsigned int i = 0; i < nbpatch; ++i) {
      for(unsigned int j = i+1; j < nbpatch; ++j) {
        name<<"coancestry "<<i+1<< "." <<j+1;
        sub_name<< prefix << "coa" << i+1 << "." << j+1;
        add(name.str(), sub_name.str(),  AGE, i*scale + j, 0, 0, &TTNeutralGenesSH::getCoa, 0, 0);
        name.str("");
        sub_name.str("");
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// setFreqRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFreqRecorders (age_t AGE)
{
  string prefix = (AGE == OFFSPRG ? "off." : "adlt.");

  void (TTNeutralGenesSH::* setter) () = (AGE == ADULTS ? &TTNeutralGenesSH::setAdultAlleleFreq :
      &TTNeutralGenesSH::setOffspringAlleleFreq );

  unsigned int nb_allele = _SHLinkedTrait->get_allele_num();
  unsigned int nb_locus = _SHLinkedTrait->get_locus_num();

  for (unsigned int l = 0; l < nb_locus; ++l) {
    for (unsigned int u = 0; u < nb_allele-1; ++u) {
      add("", prefix + "ntrl.l" + tstring::int2str(l+1) + ".a" + tstring::int2str(u+1), AGE, l, u,
          0, 0, &TTNeutralGenesSH::getGlobalAlleleFreq, setter);
    }
  }

  setter = (AGE == ADULTS ? &TTNeutralGenesSH::setAdultHeterozygosity :
      &TTNeutralGenesSH::setOffspringHeterozygosity );

  for (unsigned int l = 0; l < nb_locus; ++l) {
    add("", prefix + "ntrl.l" + tstring::int2str(l+1) + ".Het", AGE, l, 0, 0,
        &TTNeutralGenesSH::getHeterozygosity, 0, setter);
    //    add("", prefix + "ntrl.l" + tstring::int2str(l) + ".Hom", AGE, l, 0, 0,
    //        &TTNeutralGenesSH::getHomozygosity, 0, 0);
  }

}

// ----------------------------------------------------------------------------------------
// setFstatRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstatRecorders (age_t AGE)
{
  if(AGE & OFFSPRG) {
    add("Nbr of Alleles per Locus - local  (offsprg)","off.allnbp",OFFSPRG,0,0,
        &TTNeutralGenesSH::getNbAllLocal,0,0,&TTNeutralGenesSH::setOffsprgFstat);
    add("Nbr of Alleles per Locus - global (offsprg)","off.allnb",OFFSPRG,0,0,&TTNeutralGenesSH::getNbAllGlobal,0,0,0);
    add("Nbr of Fixed Loci per Patch  (offsprg)","off.fixlocp",OFFSPRG,0,0,&TTNeutralGenesSH::getFixLocLocal,0,0,0);
    add("Nbr of Fixed Loci in the Pop (offsprg)","off.fixloc",OFFSPRG,0,0,&TTNeutralGenesSH::getFixLocGlobal,0,0,0);
    add("Ho     (offsprg)","off.ho",OFFSPRG,0,0,&TTNeutralGenesSH::getHo,0,0,0);
    add("Hs-Nei (offsprg)","off.hsnei",OFFSPRG,0,0,&TTNeutralGenesSH::getHsnei,0,0,0);
    add("Ht-Nei (offsprg)","off.htnei",OFFSPRG,0,0,&TTNeutralGenesSH::getHtnei,0,0,0);
    add("Fis    (offsprg)","off.fis",OFFSPRG,0,0,&TTNeutralGenesSH::getFis,0,0,0);
    add("Fst    (offsprg)","off.fst",OFFSPRG,0,0,&TTNeutralGenesSH::getFst,0,0,0);
    add("Fit    (offsprg)","off.fit",OFFSPRG,0,0,&TTNeutralGenesSH::getFit,0,0,0);
  }

  if(AGE & ADULTS) {
    add("Nbr of Alleles per Locus - local  (adult)","adlt.allnbp",ADULTS,0,0,
        &TTNeutralGenesSH::getNbAllLocal,0,0,&TTNeutralGenesSH::setAdultsFstat);
    add("Nbr of Alleles per Locus - global (adult)","adlt.allnb",ADULTS,0,0,&TTNeutralGenesSH::getNbAllGlobal,0,0,0);
    add("Nbr of Fixed Loci per Patch  (adult)","adlt.fixlocp",ADULTS,0,0,&TTNeutralGenesSH::getFixLocLocal,0,0,0);
    add("Nbr of Fixed Loci in the Pop (adult)","adlt.fixloc",ADULTS,0,0,&TTNeutralGenesSH::getFixLocGlobal,0,0,0);
    add("Ho       (adult)","adlt.ho",ADULTS,0,0,&TTNeutralGenesSH::getHo,0,0,0);
    add("Hs-Nei   (adult)","adlt.hsnei",ADULTS,0,0,&TTNeutralGenesSH::getHsnei,0,0,0);
    add("Ht-Nei   (adult)","adlt.htnei",ADULTS,0,0,&TTNeutralGenesSH::getHtnei,0,0,0);
    add("Fis      (adult)","adlt.fis",ADULTS,0,0,&TTNeutralGenesSH::getFis,0,0,0);
    add("Fst      (adult)","adlt.fst",ADULTS,0,0,&TTNeutralGenesSH::getFst,0,0,0);
    add("Fit      (adult)","adlt.fit",ADULTS,0,0,&TTNeutralGenesSH::getFit,0,0,0);
  }
}

// ----------------------------------------------------------------------------------------
// setFstatRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstat2Recorders (age_t AGE)
{
  if(AGE & OFFSPRG) {
    add("Ho     (offsprg)","off.ho2",OFFSPRG,0,0,&TTNeutralGenesSH::getHo,0,0,
        &TTNeutralGenesSH::setOffsprgFstat2);
    add("Hs-Nei (offsprg)","off.hsnei2",OFFSPRG,0,0,&TTNeutralGenesSH::getHsnei,0,0,0);
    add("Ht-Nei (offsprg)","off.htnei2",OFFSPRG,0,0,&TTNeutralGenesSH::getHtnei,0,0,0);
    add("Fst    (offsprg)","off.fst2",OFFSPRG,0,0,&TTNeutralGenesSH::getFst,0,0,0);
  }

  if(AGE & ADULTS) {
    add("Ho       (adult)","adlt.ho2",ADULTS,0,0,&TTNeutralGenesSH::getHo,0,0,
        &TTNeutralGenesSH::setAdultsFstat2);
    add("Hs-Nei   (adult)","adlt.hsnei2",ADULTS,0,0,&TTNeutralGenesSH::getHsnei,0,0,0);
    add("Ht-Nei   (adult)","adlt.htnei2",ADULTS,0,0,&TTNeutralGenesSH::getHtnei,0,0,0);
    add("Fst      (adult)","adlt.fst2",ADULTS,0,0,&TTNeutralGenesSH::getFst,0,0,0);
  }
}

// ----------------------------------------------------------------------------------------
// setFstatWCRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstatWCRecorders (age_t AGE)
{
  if(AGE & OFFSPRG) {

    add("Fis Weir & Cockerham","off.fis.WC",OFFSPRG,0,0,&TTNeutralGenesSH::getFisWC,0,0,&TTNeutralGenesSH::setOffspringFstatWeirCockerham);
    add("Fst Weir & Cockerham","off.fst.WC",OFFSPRG,0,0,&TTNeutralGenesSH::getFstWC,0,0,0);
    add("Fit Weir & Cockerham","off.fit.WC",OFFSPRG,0,0,&TTNeutralGenesSH::getFitWC,0,0,0);
  }

  if(AGE & ADULTS) {

    add("Fis Weir & Cockerham","adlt.fis.WC",ADULTS,0,0,&TTNeutralGenesSH::getFisWC,0,0,&TTNeutralGenesSH::setAdultsFstatWeirCockerham);
    add("Fst Weir & Cockerham","adlt.fst.WC",ADULTS,0,0,&TTNeutralGenesSH::getFstWC,0,0,0);
    add("Fit Weir & Cockerham","adlt.fit.WC",ADULTS,0,0,&TTNeutralGenesSH::getFitWC,0,0,0);

  }
}
// ----------------------------------------------------------------------------------------
// setFstMatrixRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstMatrixRecorders (age_t AGE, unsigned char dim)
{
  std::ostringstream name, sub_name;

  void (TTNeutralGenesSH::* setter) () = (AGE == ADULTS ?
      ( dim & 3 ? &TTNeutralGenesSH::setAdultsFstMatrix :
          dim & 2 ? &TTNeutralGenesSH::setAdultsFstBetween :
              &TTNeutralGenesSH::setAdultsFstWithin ) :
              ( dim & 3 ? &TTNeutralGenesSH::setOffsprgFstMatrix :
                  dim & 2 ? &TTNeutralGenesSH::setOffsprgFstBetween :
                      &TTNeutralGenesSH::setOffsprgFstWithin) );

  const char *prefix = (AGE == ADULTS ? "adlt." : "off.");

  unsigned int nbpatch =  _pop->getPatchNbr();
  unsigned int scale = (unsigned int)pow(10.0, (int)log10((float)nbpatch) + 1);

  name<<"Weir&Hill weighted Fst ("<<prefix<<")";
  sub_name<< prefix << "fst.WH";
  add(name.str(), sub_name.str(),  AGE, 0, 0, &TTNeutralGenesSH::getWeightedFst, 0, 0, setter);
  name.str("");
  sub_name.str("");

  if(dim & 1) {
    for(unsigned int i = 0; i < nbpatch; ++i) {
      name<<"Weighted Fst "<<i+1<<"."<<i+1;
      sub_name<< prefix << "fst" << i+1 << "." << i+1;
      add(name.str(), sub_name.str(),  AGE, i*scale + i, 0, 0, &TTNeutralGenesSH::getFst_ij, 0,  0);
      name.str("");
      sub_name.str("");
    }
  }
  if(dim & 2){
    for(unsigned int i = 0; i < nbpatch; ++i) {
      for(unsigned int j = i+1; j < nbpatch; ++j) {
        name<<"Weighted Fst "<<i+1<< "." <<j+1;
        sub_name<< prefix << "fst" << i+1 << "." << j+1;
        add(name.str(), sub_name.str(),  AGE, i*scale + j, 0, 0, &TTNeutralGenesSH::getFst_ij, 0, 0);
        name.str("");
        sub_name.str("");
      }
    }
  }

}
// ----------------------------------------------------------------------------------------
// setNeiGeneticDistanceRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setNeiGeneticDistanceRecorders (age_t AGE, bool pairwise)
{
  string name, sub_name;
  unsigned int nbpatch =  _pop->getPatchNbr();
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  unsigned int scale = (unsigned int)pow(10.0, (int)log10((float)nbpatch) + 1);

  void (TTNeutralGenesSH::* setter) () = (AGE == ADULTS ?
      &TTNeutralGenesSH::setAdltNeiGeneticDistance
      : &TTNeutralGenesSH::setOffsprgNeiGeneticDistance );

  sub_name = prefix + "D";
  add("Average between pop Nei's D", sub_name,  AGE, 0, 0,
      &TTNeutralGenesSH::getMeanNeiGeneticDistance, 0, 0, setter);

  if(pairwise) {

    for(unsigned int i = 0; i < nbpatch -1; i++){
      for(unsigned int j = i+1; j < nbpatch; j++) {
        name = "Nei's D between pop" + tstring::int2str(i+1) + " and pop" + tstring::int2str(j+1);
        sub_name = prefix + "D.p" + tstring::int2str(i+1) + "p" + tstring::int2str(j+1);
        add(name, sub_name,  AGE, i*scale + j, 0, 0, &TTNeutralGenesSH::getNeiGeneticDistance, 0, 0);
      }
    }
  }
}

// ----------------------------------------------------------------------------------------
// setFreqRecorders
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setDxyRecorders (age_t AGE, bool patchwise)
{
  string prefix = (AGE == OFFSPRG ? "off." : "adlt.");
  age_idx age = (AGE == OFFSPRG ? OFFSx : ADLTx );
  string name = "Sequence divergence - Dxy";
  string sub_name = "Dxy";


  if (!patchwise) {

    add(name, prefix + sub_name, AGE, (unsigned int)age, 0, 0, &TTNeutralGenesSH::getDxy, 0, 0);

  } else {

    for (unsigned int p1 = 0; p1 < _pop->getPatchNbr(); ++p1) {
      for (unsigned int p2 = p1 + 1; p2 < _pop->getPatchNbr(); ++p2) {
        add(name, prefix + sub_name + ".p" + tstring::int2str(p1+1) + "p" + tstring::int2str(p2+1),
            AGE, p1, p2,
            0, 0, (AGE == OFFSPRG ? &TTNeutralGenesSH::getDxyOffspringPerPatch :
                &TTNeutralGenesSH::getDxyAdultPerPatch),
                0);
      }
    }

  }
}


// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------

//                                      LCE_NtrlInit

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------
LCE_NtrlInit::LCE_NtrlInit ( ) : LifeCycleEvent("ntrl_init","ntrl"), _nLoci(0)
{
  add_parameter("ntrl_init_patch_freq",MAT,1,0,0,0);
}
// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_NtrlInit::setParameters ( )
{
  TMatrix pat_mat;
  unsigned int patchNbr = _popPtr->getPatchNbr();
  TProtoNeutralGenes* proto = dynamic_cast<TProtoNeutralGenes*> ( _popPtr->getTraitPrototype("ntrl") );

  if(proto->get_allele_num() > 2) {
    error("LCE ntrl_init only works for di-allelic neutral loci, sorry.\n\
            Please consider using an FSTAT input file for more complex cases.\n");
    return false;
  }

  _nLoci   = proto->get_locus_num();

  _paramSet->getMatrix("ntrl_init_patch_freq", &pat_mat);

  if( !setSpatialMatrix("ntrl_init_patch_freq", "num of neutral loci", &pat_mat, &_init_freq, _nLoci, patchNbr) )
    return false;

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::execute
// ----------------------------------------------------------------------------------------
void LCE_NtrlInit::execute ( )
{
  if(!(_popPtr->getCurrentGeneration() == 1)) return;

  unsigned int patchNbr = _popPtr->getPatchNbr();

  double *values = new double[_nLoci];

  for (unsigned int i = 0; i < patchNbr ; i++) {

    _init_freq.getRowView(i, _nLoci, values);

    init_allele_freq(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i, values);
    init_allele_freq(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i, values);
    init_allele_freq(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i, values);
    init_allele_freq(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i, values);
  }

  if(values) delete [] values;
}

// ----------------------------------------------------------------------------------------
// LCE_NtrlInit::init_allele_freq
// ----------------------------------------------------------------------------------------
void LCE_NtrlInit::init_allele_freq(sex_t SEX, age_idx age, unsigned int size, unsigned int deme, double *values)
{
  if(!size) return;

  Individual* ind;
  TTNeutralGenes* trait;
  unsigned int num_A, num_a;
  unsigned int *ind_A = 0, *ind_a = 0;

  for(unsigned a = 0; a < 2; a++) {
    for(unsigned l = 0; l < _nLoci; l++) {

      num_A = (unsigned int)(size * values[l]);  //number of '0' allele
      num_a = size - num_A;                      //number of '1' allele

      ind_A = new unsigned int [num_A];
      ind_a = new unsigned int [num_a];

      RAND::SampleSeqWithReciprocal(0, size, 1, num_A, (int*)ind_A, num_a, (int*)ind_a); //sample individuals within deme, without replacement

      for (unsigned int i = 0; i < num_A ; i++) {
        ind = _popPtr->get(SEX, age, ind_A[i], deme);
        trait = dynamic_cast<TTNeutralGenes*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, 0);
      }

      for (unsigned int i = 0; i < num_a ; i++) {
        ind = _popPtr->get(SEX, age, ind_a[i], deme);
        trait = dynamic_cast<TTNeutralGenes*> ( ind->getTrait(_LCELinkedTraitIndex) );
        trait->set_allele(l, a, 1);
      }

      delete [] ind_A;
      delete [] ind_a;
    }
  }
}
