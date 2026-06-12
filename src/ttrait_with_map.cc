/**
 *
 *  @file ttrait_with_map.cc
 *  Nemo2
 *
 *   Copyright (C) 2011-2026 The Authors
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
 *  created on @date 15.12.2011
 *  @author fred
 */

#include <math.h>
#include "ttrait_with_map.h"
#include "Uniform.h"
#include "tstring.h"
#include <algorithm>
#include <sstream>
#include <numeric>

GeneticMap TTProtoWithMap::_map;

// ----------------------------------------------------------------------------------

//                                 T R A I T   W I T H   M A P

// ----------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------
TTProtoWithMap::TTProtoWithMap(const TTProtoWithMap& TP):
_totRecombEventsMean(TP._totRecombEventsMean),_recombRate(TP._recombRate), 
_mapResolution(TP._mapResolution), _mapIndex(TP._mapIndex),
_numChromosome(TP._numChromosome), _numLoci(TP._numLoci)
{
  reset_recombination_pointers();
  
  _recombRatePerChrmsm = new double [_numChromosome];
  for (unsigned int i = 0; i < _numChromosome; ++i)
    _recombRatePerChrmsm[i] = TP._recombRatePerChrmsm[i];
  
  _numLociPerChrmsm = new unsigned int [_numChromosome];
  for (unsigned int i = 0; i < _numChromosome; ++i)
    _numLociPerChrmsm[i] = TP._numLociPerChrmsm[i];
  
  _chrsmLength = new unsigned int [_numChromosome];
  for (unsigned int i = 0; i < _numChromosome; ++i)
    _chrsmLength[i] = TP._chrsmLength[i];
  
  _lociMapPositions = new unsigned int [_numLoci];
  for (unsigned int i = 0; i < _numLoci; ++i)
    _lociMapPositions[i] = TP._lociMapPositions[i];

}

TTProtoWithMap::~TTProtoWithMap ()
{  
  reset_recombination_pointers(); 
}
// ----------------------------------------------------------------------------------
// addGeneticMapParameters
// ----------------------------------------------------------------------------------
void TTProtoWithMap::addGeneticMapParameters (string prefix)
{
  add_parameter(prefix + "_recombination_rate",     DBL, false, true,  0, 0.5, 0);
  add_parameter(prefix + "_genetic_map_resolution", DBL, false, false,  0, 0, 0);
  add_parameter(prefix + "_chromosome_num_locus",   MAT, false, false, 0, 0, 0);
  add_parameter(prefix + "_genetic_map",            MAT, false, false, 0, 0, 0);
  add_parameter(prefix + "_random_genetic_map",     MAT, false, false, 0, 0, 0);  
}
// ----------------------------------------------------------------------------------
// areGeneticMapParamSet
// ----------------------------------------------------------------------------------
bool TTProtoWithMap::areGeneticMapParamSet(string prefix)
{
   if( get_parameter(prefix + "_recombination_rate")->isSet() )  return true;
   else if( get_parameter(prefix + "_genetic_map")->isSet() ) return true;
   else if( get_parameter(prefix + "_random_genetic_map")->isSet() ) return true;
   else return false;
}
// ----------------------------------------------------------------------------------
// isRecombinationFree
// ----------------------------------------------------------------------------------
bool TTProtoWithMap::isRecombinationFree(string prefix)
{
  if( ! areGeneticMapParamSet(prefix) ) return true;  //recombination rate is 0.5 by default

  string param_name = prefix + "_recombination_rate";

  if( get_parameter(param_name)->isSet() ){


    if( get_parameter(param_name)->isMatrix() ) {

      if(get_parameter(param_name)->getArg() == "{{0.5}}")
        return true;
      else
        return false;

    } else if( get_parameter_value(param_name) == 0.5)
      return true;
    else
      return false;
  }

  return false;
}
// ----------------------------------------------------------------------------------
// setGeneticMapParameters
// ----------------------------------------------------------------------------------
bool TTProtoWithMap::setGeneticMapParameters (string prefix, unsigned int numLoci)
{
  TMatrix tmp_matx;
  bool map_set = false;

  _paramPrefix = prefix;

  string param_name;

  _numLoci = numLoci ? numLoci : (unsigned int)get_parameter_value(prefix + "_loci");
  
//map resolution:
  param_name = prefix + "_genetic_map_resolution";

  _mapResolution = (get_parameter(param_name)->isSet() ? get_parameter_value(param_name) : 1);

  _recombRate = 0;
  
  reset_recombination_pointers();

// ---------------------------------------------------------------------------
//recombination rates --> "fixed" map  
  param_name = prefix + "_recombination_rate";
  if( get_parameter(param_name)->isSet() ) {
    
    if(!get_parameter(param_name)->isMatrix()) {
      
      _numChromosome = 1;
      
      _recombRate = get_parameter_value(param_name);
      
      _numLociPerChrmsm = new unsigned int[1];
      _numLociPerChrmsm[0] = _numLoci;
      
      _recombRatePerChrmsm = new double[1];
      _recombRatePerChrmsm[0] = _recombRate;
      
    } else { 
      //is a matrix parameter
      
      get_parameter(param_name)->getMatrix(&tmp_matx);
      
      if(tmp_matx.getNbRows() != 1) {
        return error("\"%s_recombination_rate\" must be one-dimensional, with chromosome-specific recombination rates as elements.\n", prefix.c_str());
      }
      
      _numChromosome = tmp_matx.getNbCols();
      
      if( !setNumLociPerChromosome(prefix) ) return false;

      //store the chromosome recombination rates:
      _recombRatePerChrmsm = new double [_numChromosome];
      
      for (unsigned int i = 0; i < _numChromosome; ++i)
        _recombRatePerChrmsm[i] = tmp_matx.get(0, i);
    }     
    
    if(_numChromosome == 1 && _recombRatePerChrmsm[0] == 0.5) {  // in case "{{0.5}}" was passed as argument

      _recombRate = 0.5;

    }

    if( !setRecombinationMapFixed() ) return false;
    
    map_set = true;
  }
  
//---------------------------------------------------------------------------------------------
//non random map:
  param_name = prefix + "_genetic_map";
  if ( get_parameter(param_name)->isSet() ) {
    
    if(map_set) {
      return error("A genetic map is already specified for trait \"%s\" while parameter \"%s\" is set.\n",prefix.c_str(), param_name.c_str());
    }
    //the genetic map gives the position of each locus on the map
    vector< vector<double> > tmp_varmatx;

    get_parameter(param_name)->getVariableMatrix(&tmp_varmatx);
    
    _numChromosome = tmp_varmatx.size();
     
    param_name = prefix + "_chromosome_num_locus";
    
    if ( get_parameter(param_name)->isSet() ) {
      warning("\"%s_chromosome_num_locus\" is not used with \"%s_genetic_map\", ignoring it.\n", prefix.c_str(), prefix.c_str());
    }
    
    assert(_numLociPerChrmsm == NULL);

    _numLociPerChrmsm = new unsigned int[_numChromosome];

    unsigned int length = 0;

    for (unsigned int i = 0; i < _numChromosome; ++i) {
      _numLociPerChrmsm[i] = tmp_varmatx[i].size();
      length += _numLociPerChrmsm[i];
    }
    
    if(length != _numLoci) {
      return error("Number of loci in \"%s_genetic_map\" (%i) different from number of loci (%i) for trait \"%s\"\n",
    		       prefix.c_str(), length, _numLoci, prefix.c_str());
    }

    if( !setRecombinationMapNonRandom(tmp_varmatx) ) return false;
    
    map_set = true;
  }
  
//---------------------------------------------------------------------------------------------
//random map:
  param_name = prefix + "_random_genetic_map";
  if ( get_parameter(param_name)->isSet() ) {
    
    if(map_set) {
      return error("A genetic map is already specified for trait \"%s\" while parameter \"%s\" is set.\n", prefix.c_str(), param_name.c_str());
    }
    
    get_parameter(param_name)->getMatrix(&tmp_matx);
    
    if(tmp_matx.getNbRows() != 1) {
      error("\"%s_random_genetic_map\" must have one row, with chromosome lengths as elements.\n",get_type().c_str());
      return false;
    }
    
    _numChromosome = tmp_matx.getNbCols();
    
    _chrsmLength = new unsigned int [_numChromosome];
    
    for (unsigned int i = 0; i < _numChromosome; ++i)
      _chrsmLength[i] = tmp_matx.get(0, i);
    
    if( !setNumLociPerChromosome(prefix) ) return false;

    if( !setRecombinationMapRandom() ) return false;
    
    map_set = true;
  }
  
//---------------------------------------------------------------------------------------------
//the map/recombination parameters are missing in the config file, setting default map
  if( !map_set ) {

    _recombRate = 0.5;
    _numChromosome = 1;
    
    _numLociPerChrmsm = new unsigned int[1];
    _numLociPerChrmsm[0] = _numLoci;
    
    _recombRatePerChrmsm = new double[1];
    _recombRatePerChrmsm[0] = _recombRate;

    if( !setRecombinationMapFixed() ) return false;
  }
  
//---------------------------------------------------------------------------------------------
  
  // transmit positions to the map!!
  registerGeneticMap();
  
//  // record the random loci positions into the trait parameter for saving in log file
//  if (get_parameter(prefix + "_random_genetic_map")->isSet()) {
//
//    recordRandomMap();
//  }

  return true;
}
//---------------------------------------------------------------------------------------------
// num loci table
//---------------------------------------------------------------------------------------------
bool TTProtoWithMap::setNumLociPerChromosome (string prefix)
{
  assert(_numLociPerChrmsm == NULL);
  
  _numLociPerChrmsm = new unsigned int[_numChromosome];

  //fill the table:

  string param_name = prefix + "_chromosome_num_locus";

  if ( !get_parameter(param_name)->isSet()) {
    
    if(_numLoci % _numChromosome != 0) {
      
      return error("Loci cannot be evenly distributed on chromosome map for trait %s\n", prefix.c_str());
      
    } else {

      for (unsigned int i = 0; i < _numChromosome; ++i){
        _numLociPerChrmsm[i] = _numLoci / _numChromosome;
      }
    }
    
  } else { //chromosome num locus provided in input
    
    TMatrix numlocmat;
    
    get_parameter(param_name)->getMatrix(&numlocmat);
    
    if(numlocmat.getNbRows() != 1) {

      return error("\"%s_chromosome_num_locus\" must be one-dimensional, with num. loci per chromosome as elements.\n", prefix.c_str());

    }
    
    if(numlocmat.getNbCols() > _numChromosome) {

      return error("\"%s_chromosome_num_locus\" must have same number of elements (chromosomes) as genetic map parameters.\n", prefix.c_str());

    }
    
    unsigned int cntr=0;

    for (unsigned int i = 0; i < _numChromosome; ++i) {

      if(numlocmat.get(0, i) == 0){

        return error("the genetic map doesn't accept empty chromosomes with 0 loci\n");

      }
      _numLociPerChrmsm[i] = numlocmat.get(0, i);
      cntr += numlocmat.get(0, i);
    }

    if (cntr != _numLoci) {

      return error("\"%s_chromosome_num_locus\" has more loci than \"%s_loci\"\n", prefix.c_str(), prefix.c_str());

    }

  } //else chromosom num locus provided in input
  
  return true;
}
//---------------------------------------------------------------------------------------------
// recombination map
//---------------------------------------------------------------------------------------------
bool TTProtoWithMap::setRecombinationMapNonRandom (vector< vector<double> >& lociPositions)
{
  assert(_lociMapPositions == NULL);

  _lociMapPositions = new unsigned int [_numLoci];

//    cout << "TTProtoWithMap::setRecombinationMapNonRandom\n";

  //set loci position in absolute size
  for(unsigned int i = 0, stride = 0; i < _numChromosome; i++) {

    for(unsigned int j = 0; j < _numLociPerChrmsm[i]; j++){
      _lociMapPositions[stride + j] = (unsigned int)lociPositions[i][j];
//          cout << _lociMapPositions[stride + j]<<" ";
    }
    stride += _numLociPerChrmsm[i];
//    cout << endl;
  }
  
  return true;
}
//---------------------------------------------------------------------------------------------
// recombination map with fix rates
//---------------------------------------------------------------------------------------------
bool TTProtoWithMap::setRecombinationMapFixed ()
{
  assert(_lociMapPositions == NULL);

  _lociMapPositions = new unsigned int [_numLoci];

//  cout << "TTProtoWithMap::setRecombinationMapFixed\n";
  
  double interval_scale;
  
  //find the minimum recombination rate, this will give the resolution of the map.
  
//  cout << "   map resolution (start): "<<_mapResolution<<endl;

  interval_scale = 0.01 * _mapResolution;  // reminder: map resolution is relative to cM = 0.01 rec rate, we rescale

  for(unsigned int i = 0; i < _numChromosome; i++){
    interval_scale = std::min(_recombRatePerChrmsm[i], interval_scale);
  }

  _mapResolution = interval_scale / 0.01;  // rescale back from rec rate to cM

//  cout << "   map resolution (min): "<<_mapResolution<<endl;
//  cout << "   interval scale = "<<interval_scale<<endl;
  
  //recombination rates are distance *between* loci!
  double step;
  for(unsigned int i = 0, stride = 0; i < _numChromosome; i++) {

    step = round(_recombRatePerChrmsm[i] / interval_scale);  //positions are integers!
    
//    cout << "   chrm "<<i<<" [step="<<step<<"] \n";

    _lociMapPositions[stride] = 0;
    
    for(unsigned int j = 1, k = 0; j < _numLociPerChrmsm[i]; ++j, ++k){
      
      _lociMapPositions[stride + j] = _lociMapPositions[stride + k] + step;
      
//      cout << "chrm "<<i<<" loc "<<j<<" pos: "<<_lociMapPositions[stride + j]<<endl;
    }
    
    stride += _numLociPerChrmsm[i];
  }
  
  return true;
}
//---------------------------------------------------------------------------------------------
// random recombination map
//---------------------------------------------------------------------------------------------
bool TTProtoWithMap::setRecombinationMapRandom ()
{
  assert(_lociMapPositions == NULL);

  _lociMapPositions = new unsigned int [_numLoci];

//  cout << "TTProtoWithMap::setRecombinationMapRandom\n";
    
  vector<unsigned int> chr_length(_numChromosome, 0);

  for(unsigned int i = 0; i < _numChromosome; i++)
    chr_length[i] = (unsigned int)(_chrsmLength[i] / _mapResolution);
  
  //draw the positions:
  vector< unsigned int > tmp_map;
  unsigned int **chrm_map;
  
  chrm_map = new unsigned int* [_numChromosome];
  
  for (unsigned int i = 0; i < _numChromosome; ++i) {
    chrm_map[i] = new unsigned int [ _numLociPerChrmsm[i] ];
  }
  
  for(unsigned int i = 0; i < _numChromosome; i++) {
    
    tmp_map.assign(_numLociPerChrmsm[i], 0);
    
    for(unsigned int j = 0; j < _numLociPerChrmsm[i]; ++j)
      tmp_map[j] = RAND::Uniform( chr_length[i] );
    
    vector<unsigned int>::iterator vec_first = tmp_map.begin(), vec_last = tmp_map.end();
    //sort the vector
    std::sort(vec_first, vec_last);
    
    //!!there might be duplicates, we don't deal with those
    
    for(unsigned int j = 0; j < _numLociPerChrmsm[i]; ++j)
      chrm_map[i][j] = tmp_map[j];
  }
  
//  cout << "   loci positions:\n";
  for(unsigned int i = 0, stride = 0; i < _numChromosome; i++) {
    //offset = 0,
    for(unsigned int j = 0; j < _numLociPerChrmsm[i]; j++){
      _lociMapPositions[stride + j] = chrm_map[i][j];// + offset;
//      cout << _lociMapPositions[stride + j]<<" ";
    }
    //total size of chrmsm, to add to pos of next chrmsm loci
//    offset += chr_length[i];
//    cout << endl;
    
    stride += _numLociPerChrmsm[i];
  }
  
//  unsigned int totLength = _lociMapPositions[numLoci -1];
  
  for (unsigned int i = 0; i < _numChromosome; ++i) {
    delete [] chrm_map[i];
  }
  delete [] chrm_map; 
  
  // record positions into genetic_map parameter,
  // will be saved with other params in log file
  ostringstream map;
  
  map<<"{";
  
  for (unsigned int c = 0, l = 0; c < _numChromosome; c++) {
    map<<"{";
    
    for (unsigned int i = 0; i < _numLociPerChrmsm[c]-1 && l < _numLoci; i++) {
      map<<_lociMapPositions[ l++ ]<<", ";
    }
    map<<_lociMapPositions[ l++ ];
    map<<"}";
  }
  map<<"}";
  
  Param* mapParam = get_parameter( _paramPrefix + "_genetic_map" );

  mapParam->setArg(map.str());
  mapParam->setIsSet(true);
  mapParam = get_parameter( _paramPrefix + "_random_genetic_map" );
  mapParam->setIsSet(false);
  mapParam = get_parameter( _paramPrefix + "_chromosome_num_locus" );
  mapParam->setIsSet(false);
  mapParam = get_parameter( _paramPrefix + "_genetic_map_resolution" );
  mapParam->setArg(tstring::dble2str( _mapResolution )); // the local resolution is not updated after registering the trait map, other traits might have changed it
  mapParam->setIsSet(true);
  
  return true;
}
// ----------------------------------------------------------------------------------
// registerGeneticMap
// ----------------------------------------------------------------------------------
void TTProtoWithMap::recordRandomMap ()
{
  // record positions into genetic_map parameter,
  // will be saved with other params in log file
  ostringstream map;

  map<<"{";

  for (unsigned int c = 0, l = 0; c < _numChromosome; c++) {
    map<<"{";

    for (unsigned int i = 0; i < _numLociPerChrmsm[c]-1 && l < _numLoci; i++) {
      map<<_lociMapPositions[ l++ ]<<", ";
    }
    map<<_lociMapPositions[ l++ ];
    map<<"}";
  }
  map<<"}";

  // record the position inthe genetic map parameter
  Param* mapParam = get_parameter( _paramPrefix + "_genetic_map" );
  mapParam->setArg(map.str());
  mapParam->setIsSet(true);

  //disable the random map parameter
  mapParam = get_parameter( _paramPrefix + "_random_genetic_map" );
  mapParam->setIsSet(false);

  //disable the chromosome num locus parameter
  mapParam = get_parameter( _paramPrefix + "_chromosome_num_locus" );
  mapParam->setIsSet(false);

  // set the map resolution right, must be at the same scale as recorded in the map
  mapParam = get_parameter( _paramPrefix + "_genetic_map_resolution" );
  mapParam->setArg(tstring::dble2str( _map.getResolution() ) ); // the local resolution is not updated after registering the trait map, other traits might have changed it
  mapParam->setIsSet(true);

}

// ----------------------------------------------------------------------------------
// registerGeneticMap
// ----------------------------------------------------------------------------------
void TTProtoWithMap::registerGeneticMap()
{
  _mapIndex = _map.addTrait(this->get_type(), _numChromosome, _numLoci, _numLociPerChrmsm,
                            _mapResolution, _lociMapPositions);
  _isRegistered = true;
}
// ----------------------------------------------------------------------------------
// unregisterFromGeneticMap
// ----------------------------------------------------------------------------------
void TTProtoWithMap::unregisterFromGeneticMap ()
{
  _map.unregisterTrait(this->get_type());
  _isRegistered = false;
}
// ----------------------------------------------------------------------------------
// recombine
// ----------------------------------------------------------------------------------
void TTProtoWithMap::recombine (unsigned long indID)
{
  if(!_map.registerIndForRecombine(indID)) return;
  
  _map.recombine(MAL);
  _map.recombine(FEM);
}
// ----------------------------------------------------------------------------------
// reset_recombination_pointers
// ----------------------------------------------------------------------------------
vector< unsigned int > TTProtoWithMap::get_locus_map_positions ()
{
  vector< unsigned int > positions(this->get_locus_number(), 0);

  if( is_mapped() ) {

    unsigned int * map_pos = _map.getLocusPositionTable(this->get_type());

    positions.assign(map_pos, map_pos + this->get_locus_number());

  } else if ( is_mappable() ) {
    // trait can be placed on the map but has not been placed because of free recombination
    // generate fake positions:; get a starting position based on the trait index
    // positions are returned in ~Mbase
    unsigned int start = (this->get_index()+1) * 10;
    std::iota(positions.begin(),positions.end(), start);
    std::transform(positions.begin(), positions.end(), positions.begin(), [](unsigned int i) {return i * 100000;});
  }
  // if the trati is non-mappable, then positions remain undefined (all 0)

  return positions;
}
// ----------------------------------------------------------------------------------
// reset_recombination_pointers
// ----------------------------------------------------------------------------------
void TTProtoWithMap::reset_recombination_pointers()
{
  if(_recombRatePerChrmsm) {delete [] _recombRatePerChrmsm; _recombRatePerChrmsm = NULL;}
  if(_numLociPerChrmsm) {delete [] _numLociPerChrmsm; _numLociPerChrmsm = NULL;}
  if(_chrsmLength) {delete [] _chrsmLength; _chrsmLength = NULL;}
  if(_lociMapPositions) {delete [] _lociMapPositions; _lociMapPositions = NULL;}
}
// ----------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------
void TTProtoWithMap::reset ( )
{ 
  if(_isRegistered) _map.unregisterTrait( this->get_type() );
  _isRegistered = false;
}
// ----------------------------------------------------------------------------------

//                                 G E N E T I C    M A P

// ----------------------------------------------------------------------------------
// unregisterTrait
// ----------------------------------------------------------------------------------
void GeneticMap::unregisterTrait (trait_t trait)
{
  map<trait_t, unsigned int>::iterator tIter;
  
  tIter = _traits.find(trait);
    
  if ( tIter != _traits.end() )  {
    
//    cout<<"GeneticMap::unregisterTrait::"<<tIter->first<<" (idx: "<<tIter->second<<")"<<endl;
    
    _traits.erase(tIter);
    
    //@TODO trait lookup tables must be erased as well

//      cout<<"GeneticMap::unregisterTrait::done\n";
  }
  else fatal("Genetic map::unregisterTrait: trait \"%s\" is not registered\n", trait.c_str());
  
  _nTrait--;
}

// ----------------------------------------------------------------------------------
// checkRegisteredTrait
// ----------------------------------------------------------------------------------
bool GeneticMap::checkRegisteredTrait (trait_t trait)
{
  map<trait_t, unsigned int>::iterator tIter = _traits.find(trait);

  return ( tIter != _traits.end() );
}
// ----------------------------------------------------------------------------------
// clear
// ----------------------------------------------------------------------------------
void GeneticMap::clear()
{
  reset_tables();
  _traits.clear();
  _nTrait = 0;
}
// ----------------------------------------------------------------------------------
// addTrait
// ----------------------------------------------------------------------------------
unsigned int GeneticMap::addTrait (trait_t trait, unsigned int nChrm, 
                                   unsigned int nLoc,
                                   unsigned int* nLocChrm, 
                                   double resolution, 
                                   unsigned int* locPositions)
{  
  map<trait_t, unsigned int>::iterator tIter;
  
  unsigned int traitIdx = 0;
  
  bool do_add = true;
    
  tIter = _traits.find(trait);
  
  if ( tIter != _traits.end() ) {
    //this shouldn't happen... unless we are loading a pop from source!!
    
    traitIdx = tIter->second;
    
    if(_numChrsmPerTrait[traitIdx] != nChrm) 
      fatal("mismatch while loading source population and resetting genetic map for trait \"%s\" \n\
>>>>> number of chromosomes differ (%i != %i)\n\
>>>>> please check match between init file and source population\n",trait.c_str(),_numChrsmPerTrait[traitIdx],nChrm);
    
    if(_numLociPerTrait[traitIdx] != nLoc) 
      fatal("mismatch while loading source population and resetting genetic map for trait \"%s\"\n\
>>>>> number of loci differ (%i != %i)\n\
>>>>> please check match between init file and source population\n",trait.c_str(),_numLociPerTrait[traitIdx], nLoc);
    
    unsigned int *locTable = _numLociPerChrsmPerTrait[traitIdx];
    
    for (unsigned int i=0; i<nChrm; i++)
      if(locTable[i] != nLocChrm[i]) 
        fatal("mismatch while loading source population and resetting genetic map for trait \"%s\"\n\
>>>>> number of loci differ (%i != %i) on chromosome %i\n\
>>>>> please check match between init file and source population\n",trait.c_str(),locTable[i], nLocChrm[i], i+1);
    
    do_add = false;
    
  }
  
#if defined(_DEBUG_)
  cout << "GeneticMap::addTrait: \n";
  cout << "   _numChromosome = "<<nChrm<<endl;
  cout << "   _totalNumLoci  = "<<_totalNumLoci<<endl;
  cout << "   _resolution    = "<<_resolution<<endl;
  cout << "   _totalLength   = "<<_totalLength<<endl;
  cout << ":::"<<trait<<"::: params:\n";
  cout << "   num chromosome = "<<nChrm<<endl;
  cout << "   num loci       = "<<nLoc<<endl;
  cout << "   map resolution = "<<resolution<<endl;
#endif

  if (_nTrait == 0) { //this is the first trait to register its map
 
    _numChromosome = nChrm;
    _totalNumLoci = nLoc;
    _resolution = resolution;
    _totalLength = locPositions[nLoc-1];
    
    //destroy all previously allocated tables
    reset_tables();
    
    _perChrsmLength = new unsigned int[_numChromosome];
    _chrsmFirstLocusPosition = new unsigned int[_numChromosome];
    
  } else {  
    //we have already registered some trait's genetic map, we append this trait's info and update the map
    
    if (nChrm != _numChromosome) //check chromosome numbers
      fatal("Traits in init file don't have same number of chromosomes, cannot set the genetic map!\n");

    //number of loci
    _totalNumLoci = max(_totalNumLoci, nLoc);
    
    //setting the resolution:
    if (resolution < _resolution) {
      
//      cout << "GeneticMap::addTrait: rescaling map resolution (old "<< _resolution << "; new "<< resolution<< ")\n";

      rescaleMap(resolution);
      
    } else if (resolution > _resolution) {
      
//      cout << "GeneticMap::addTrait: rescaling locus position (old "<< _resolution << "; new "<< resolution<< "; ratio "<< resolution/_resolution <<")\n";

      double ratio = resolution/_resolution;
      
      for(unsigned int i = 0; i < nLoc; ++i)
        locPositions[i] = (unsigned int)((double)locPositions[i]*ratio);
    }
    
  }
  
  if(do_add) {  //only at the start of a simulation, not when loading pop from binary source
    
    traitIdx = _nTrait;
        
    _traits[trait] = _nTrait++;
  
    
    //---- record num chrmsm
    if ( _numChrsmPerTrait.size() != _nTrait -1 ) {
      fatal("Genetic map::wrong size of table of num chrms per trait (%i != %i)", 
            _numChrsmPerTrait.size(), _nTrait -1);
    } else
      _numChrsmPerTrait.push_back(nChrm);
    
    //---- record num loci
    if ( _numLociPerTrait.size() != _nTrait -1 ) {
      fatal("Genetic map::wrong size of table of num loci per trait (%i != %i)", 
            _numLociPerTrait.size(), _nTrait -1);
    } else
      _numLociPerTrait.push_back(nLoc);
    
    //---- record table of num loci per chrmsm
    if ( _numLociPerChrsmPerTrait.size() != _nTrait -1 )
      fatal("Genetic map::wrong size of table of num loci per chrms per trait (%i != %i)", 
            _numLociPerChrsmPerTrait.size(), _nTrait-1);
    
    unsigned int* locTable = new unsigned int[nChrm];
    
    for (unsigned int i = 0; i < nChrm; i++) locTable[i] = nLocChrm[i];
    
    _numLociPerChrsmPerTrait.push_back(locTable);
        
    //---- record the locus positions 
    if ( _locPositionsPerTrait.size() != _nTrait -1 ) {
      fatal("Genetic map::wrong size of table of loc position per trait (%i != %i)", 
            _locPositionsPerTrait.size(), _nTrait-1);
    }
    
    //copy the locus positions, they are at the correct resolution already
    unsigned int* posTable = new unsigned int[nLoc];
    
    for (unsigned int i = 0; i < nLoc; ++i) {
      posTable[i] = locPositions[i];
    }
    
    _locPositionsPerTrait.push_back(posTable);
    
    
    //---- create tables to record positions of x-over, for each gamete (male and female)
    
    for(unsigned int s = 0; s < 2; ++s){
      if ( _recPositions[s].size() != _nTrait -1 )
        fatal("Genetic map::wrong size of rec positions table (%i != %i)", 
              _recPositions[s].size(), _nTrait-1);
      
      _recPositions[s].push_back(vector<unsigned int>()); //add an empty array for each trait
    }
    
    
    //---- set the map positions according to other trait's
    //---- need to correctly set starting position and length of each chromosome
    
    if (_nTrait == 1) { //first trait to register

      for (unsigned int c = 0, stride = 0; c < _numChromosome; ++c) {
        _chrsmFirstLocusPosition[c] = locPositions[stride];
        _perChrsmLength[c] = locPositions[stride + nLocChrm[c] - 1] - locPositions[stride]; //position of last locus - position of first locus on that chromosome.
        stride += nLocChrm[c];
      }
      
    } else {
      
      for (unsigned int c = 0, lastPos, stride = 0; c < _numChromosome; ++c) {
        
        lastPos = max(locPositions[stride + nLocChrm[c] - 1], 
                      _chrsmFirstLocusPosition[c] + _perChrsmLength[c]);
        
        _chrsmFirstLocusPosition[c] = min(_chrsmFirstLocusPosition[c], locPositions[stride]);
        
        _perChrsmLength[c] = lastPos - _chrsmFirstLocusPosition[c];
        
        stride += nLocChrm[c];
      }
    }
    
    //---- compute total chromosome length
    _totalLength = 0;
    for (unsigned int c = 0; c < _numChromosome; ++c) _totalLength += _perChrsmLength[c];
    
    //---- mean num recombination events, map length of 1M = 1 x-over on average
    _totRecombEventsMean = (double)_totalLength * 0.01 * _resolution;
    
    //---- set the map size used to draw recombination spots; one less operation in recombine()...
    _recombLength = _totalLength + 1;

    //---- set the recombination rate between adjacent positions on the map;
    _recombinationRate = 0.01 * _resolution;


#if defined(_DEBUG_) or defined(_REC_DEBUG_)
     cout << "GeneticMap::addTrait: "<<endl;
     cout << "    map stats for trait \""<<trait<<"\" at "<<traitIdx<<"\n";
     cout << "   _totalLength         = "<<_totalLength<<endl;
     cout << "   _totRecombEventsMean = "<<_totRecombEventsMean<<endl;
#endif

     if(_totalLength > 9e+8)
       warning("Your genetic map is larger than %.2fcM with %i elements, you may experience memory allocation problems\
 as well as problems at runtime.\n",
           _totalLength*_resolution, _totalLength);

    //---- create new slot for the lookup table of that trait
    //     will be allocated and filled in setLookupTable
    if ( _lociLookupTable.size() != _nTrait -1 )
      fatal("Genetic map::wrong size of loci lookup tables (%i != %i)", 
            _lociLookupTable.size(), _nTrait-1);
    
    _lociLookupTable.push_back(NULL);
    
    //---- set all lookup tables (all genetic maps):
    //     we reset all tables each time a trait is added because _totalLength changes
    for (unsigned int t = 0; t < _nTrait; ++t) setLookupTable(t);
  }

#if defined(_DEBUG_) or defined(_REC_DEBUG_)
     cout << "GeneticMap::addTrait: "<<endl;
     cout << "  traits in table:\n";
     map<trait_t, unsigned int>::const_iterator tt_it = _traits.begin();
     while(tt_it != _traits.end()) {
       cout << "   ["<<tt_it->second<<"] "<<tt_it->first<<endl;
       tt_it++;
     }
#endif
  
  return traitIdx;
}
// ----------------------------------------------------------------------------------
// getGeneticMap
// ----------------------------------------------------------------------------------
bool GeneticMap::getGeneticMap (trait_t trait, double** table, unsigned int table_length)
{
  map< trait_t, unsigned int>::const_iterator ITER = _traits.find(trait);

  if(ITER == _traits.end())
    return(error("GeneticMap::getGeneticMap::failed to find trait \"%s\" in genetic map\n", trait.c_str()));

  unsigned int idx = ITER->second;

  assert(table_length == _numLociPerTrait[idx]);

  unsigned int chr = 0, loc_cnt = _numLociPerChrsmPerTrait[idx][0];

  for(unsigned int i = 0; i < table_length; ++i) {

      if(i >= loc_cnt) {
        chr++;
        loc_cnt += _numLociPerChrsmPerTrait[idx][chr];
      }

      table[0][i] = chr;
      table[1][i] = _locPositionsPerTrait[idx][i];

  }

  return true;
}
// ----------------------------------------------------------------------------------
// rescaleMap
// ----------------------------------------------------------------------------------
void GeneticMap::rescaleMap (double val)
{
  assert(val < _resolution);
  
  double ratio = _resolution/val; //it is assumed that val < _resolution
  
  _resolution = val;
  
  //we have to update all positions 
  for (unsigned int i = 0; i < _nTrait; ++i) {
    for (unsigned int j = 0; j < _numLociPerTrait[i]; ++j) {
      _locPositionsPerTrait[i][j] *= ratio;
    }
  }
  
  for (unsigned int i = 0; i < _numChromosome; ++i) {
    _perChrsmLength[i] *= ratio;
    _chrsmFirstLocusPosition[i] *= ratio;
  }
  
  _totalLength *= ratio;
  _totRecombEventsMean = (double)_totalLength * 0.01 * _resolution;

  //reset all lookup tables, the total length has changed!
  for (unsigned int i = 0; i < _nTrait; ++i) setLookupTable(i);
}
// ----------------------------------------------------------------------------------
// setLookupTable
// ----------------------------------------------------------------------------------
void GeneticMap::setLookupTable(unsigned int idx)
{  
  if(_lociLookupTable[idx] != NULL)  delete [] _lociLookupTable[idx];

  _lociLookupTable[idx] = new unsigned int [_totalLength +1];
  //!!!! +1 needed here because map must start with 0 !!!!
  
  if(_lociLookupTable[idx] == NULL)
    fatal("GeneticMap::set lookup table: memory exhausted?\n");
  
  //------------------------------------------------------------------------
  int pre_offset = 0, post_offset = 0, offset;

//  cout<<"\n-- Genetic map #"<<idx<<":"<<endl;
  
  for (unsigned int loc = 0, pos = 0, stride = 0, 
       c = 0; c < _numChromosome; ++c) {

//    cout<<"Chrm "<<c+1<<" ("<<_perChrsmLength[c]<<" ["<<_resolution<<"cM]):\n"<<"{ ";

    loc = stride;
    
    stride += _numLociPerChrsmPerTrait[idx][c];

    //the map must start with position zero for the first locus with lowest position
    pre_offset = -_chrsmFirstLocusPosition[c];

    //chromosomes are contiguous 
    offset = pre_offset + post_offset;
          
    for(; loc < stride && loc < _numLociPerTrait[idx]; ++loc) 
    {
      
      while (pos <= ( _locPositionsPerTrait[idx][loc] + offset) &&
             ((int)pos - post_offset) <= (int)_perChrsmLength[c]) 
             //table has 1 more elmnt, hence "<="
      
            _lociLookupTable[idx][pos++] = loc;

//      cout << loc<<":"<<pos-1<<"("<<(int)pos - post_offset<<"; tab["<<pos-1<<"]="<<_lociLookupTable[idx][pos-1]<<") ";
    
    }
    
    post_offset += _perChrsmLength[c];
    
    // need to pad to the right when we reached last locus on a chromosome but not at the last map position of that chrm
    // this must apply only to all chrm but the last, hence loc < max num loci
    while( pos < post_offset && loc == stride && loc < _numLociPerTrait[idx])
    {
      _lociLookupTable[idx][pos++] = loc;
//      cout << loc<<":"<<pos-1<<"(tab["<<pos-1<<"]="<<_lociLookupTable[idx][pos-1]<<") ";

    }

    // we need to pad to the right when position of last locus is within last chromosome (chrom length set by other traits too)
    // pad with last locus number+1 (tot num loci) on that chromosome
    while (pos < _totalLength+1 && loc >= _numLociPerTrait[idx])
    {
    
      _lociLookupTable[idx][pos++] = _numLociPerTrait[idx]; 

//      cout << loc<<":"<<pos-1<<"(tab["<<pos-1<<"]="<<_lociLookupTable[idx][pos-1]<<") ";
      
    }
//    cout << "}\n";
  }
   
  
#ifdef _DEBUG_
//  map< trait_t, unsigned int>::iterator ITER = _traits.begin() + idx;

  cout << "\nGeneticMap::setLookupTable ("<<idx<<")\n";
  
  cout << "lookup table: [";
  for(unsigned int i = 0; i < _totalLength+1 && i < 101; ++i) {
    cout << _lociLookupTable[idx][i] << " ";
    if( i == 100) cout << "|>100) ";
  }
  if(_totalLength >= 100) cout << "... last pos ("<<_totalLength<<") "<<_lociLookupTable[idx][_totalLength];
  cout << "] (truncated if > 100 positions)\n";
  
  pre_offset = 0; post_offset = 0;
  for(unsigned int c = 0, stride = 0; c < _numChromosome; c++) {
    
    cout <<"+++Chrm "<<c+1<<" num loci: "<<_numLociPerChrsmPerTrait[idx][c]
         <<" ("<<_perChrsmLength[c]<<" ["<<_resolution<<"*cM]):\n";
    cout << "Loc positions: [ ";
    
    for(unsigned int i = 0; i < _numLociPerChrsmPerTrait[idx][c] && i < 101; ++i){
      if( i < 100 || !(i % 100) ) 
        cout << _locPositionsPerTrait[idx][i+stride] << " " ;
      if( i == 100) cout << "|>100) ";
    }
    cout << "]\n";
   
    pre_offset = -_chrsmFirstLocusPosition[c];
    offset = pre_offset + post_offset;

    cout << "lookup table: (from first pos:"<<_chrsmFirstLocusPosition[c]+offset<<") [ ";
    
    for(unsigned int cnt=0, i = _chrsmFirstLocusPosition[c]+offset;
        i < _chrsmFirstLocusPosition[c]+_perChrsmLength[c]+offset && cnt < 100;
        ++i, ++cnt){
      cout << _lociLookupTable[idx][i] << " " ;
    }
    cout << "] (first 100 positions only)\nlookup table: {position:locus} (first 100 + 100th) (offset = "<<offset<<", stride = "<<stride<<")\n   {";
    
    for(unsigned int i = 0; i < _numLociPerChrsmPerTrait[idx][c]; ++i) {
      if( i < 100 || !(i % 100) )
        cout<<_locPositionsPerTrait[idx][i+stride]+offset<<":"<<_lociLookupTable[idx][_locPositionsPerTrait[idx][i+stride]+offset]<<", ";
      if( i == 100) cout << "|>100) ";
    }
    // last locus
    cout<<_locPositionsPerTrait[idx][stride + _numLociPerChrsmPerTrait[idx][c]-1]+offset
        <<":"<<_lociLookupTable[idx][_locPositionsPerTrait[idx][stride + _numLociPerChrsmPerTrait[idx][c]-1]+offset]<<"}\n";
    
    post_offset += _perChrsmLength[c];
    stride += _numLociPerChrsmPerTrait[idx][c];
  }
  cout<<endl;
//    cout<<"Loc pos lookup table:"<<endl<<"{";
//    for(unsigned int i = 0; i < _superChrsmLength; ++i)
//      cout<<_recLociPositionTable[i]<<", ";
//    cout<<"}"<<endl;  

  cout<<"   Tot map length: "<<_totalLength<<endl;
  cout<<"   Mean num recombination events: "<<_totRecombEventsMean<<endl;
#endif
}
// ----------------------------------------------------------------------------------
// recombine
// ----------------------------------------------------------------------------------
void GeneticMap::recombine (sex_t SEX)
{
  unsigned int nbRec = 0;


  
  //create a gamete:
  
  //draw the number of x-over depending on the total map size
  nbRec = (unsigned int)RAND::Poisson( _totRecombEventsMean );


#ifdef _REC_DEBUG_
  cout << "\n@@@ GeneticMap::recombine( SEX = "<<SEX<<" nbRec = "<<nbRec<<")"<<endl;
#endif

  //adjust
  if(nbRec > _totalNumLoci - 1) nbRec =  _totalNumLoci - 1; 

  if(nbRec > 0) {

    //draw where the x-over will take place (contiguous map positions) into the reusable
    //_junctions buffer; resize() keeps the previously allocated capacity, so no per-gamete
    //heap allocation happens after warm-up. The draw is in range [0,_totalLength] by
    //construction (Uniform() < 1, _recombLength == _totalLength + 1), so no clamp is needed.
    _junctions.resize(nbRec);
    for (unsigned int& n : _junctions)
      n = (unsigned int)(RAND::Uniform() * _recombLength);

    //map the drawn positions to per-trait loci (clears _recPositions, dedup + lookup, sentinel)
    placeRecombinationEvents(SEX);

  } else {

    //common case (no crossover, the majority of gametes on a short map): just clear and
    //append the end sentinel for each trait, skipping the buffer/dedup/lookup machinery and
    //the extra function call entirely.
    for (unsigned int t = 0; t < _nTrait; t++) {
      _recPositions[SEX][t].clear();
      _recPositions[SEX][t].push_back(_numLociPerTrait[t]);
    }
  }

  //draw the starting copy for each chromosome straight into the destination (no temp vector)
  _chrsmFirstRecombPosition[SEX].assign(_numChromosome, 0);
  for(unsigned int c = 0; c < _numChromosome; ++c)
    _chrsmFirstRecombPosition[SEX][c] = RAND::RandBool();
}
// ----------------------------------------------------------------------------------
// placeRecombinationEvents (deterministic entry point)
// ----------------------------------------------------------------------------------
void GeneticMap::placeRecombinationEvents (sex_t SEX, vector<unsigned int> junctions,
                                           const vector<bool>& firstRecPos)
{
  //adopt the caller-supplied positions into the reusable member.
  _junctions.swap(junctions);

  //sanitise untrusted input: clamp out-of-range positions (the lookup table has
  //_totalLength+1 elements, so the largest valid index is _totalLength). The random
  //hot path skips this because its draws are in range by construction.
  for (unsigned int& n : _junctions) {
    if (n > _totalLength) {
      warning("GeneticMap::placeRecombinationEvents: junction position %i out of range "
              "(map length %i), clamping.\n", n, _totalLength);
      n = _totalLength;
    }
  }

  //run the shared core (same dedup + lookup + sentinel mapping as the random hot path).
  placeRecombinationEvents(SEX);

  //set the starting copy for each chromosome from the supplied values
  _chrsmFirstRecombPosition[SEX].assign(_numChromosome, 0); //re-initialise the array
  for(unsigned int c = 0; c < _numChromosome && c < firstRecPos.size(); ++c) {
    _chrsmFirstRecombPosition[SEX][c] = firstRecPos[c];
  }
}
// ----------------------------------------------------------------------------------
// placeRecombinationEvents (shared core; operates on the _junctions member)
// ----------------------------------------------------------------------------------
void GeneticMap::placeRecombinationEvents (sex_t SEX)
{
  //empty the array of x-over positions
  for (unsigned int t = 0; t < _nTrait; t++) {
    _recPositions[SEX][t].clear();
  }

  //_junctions are assumed in range [0,_totalLength]: the random path (recombine) draws them
  //that way by construction and only calls this when nbRec>0; the deterministic entry point
  //clamps untrusted input before calling. So no per-gamete bounds scan happens here.

  unsigned int nbRec = _junctions.size();

  //now determine where the x-over will take place
  if(nbRec > 0) {

    //sort the positions
    sort(_junctions.begin(), _junctions.end());

#ifdef _REC_DEBUG_
    cout<< " --- sorted junctions ("<< _junctions.size()<<"): ";
    auto print = [](unsigned int& n){cout<<" "<<n;};
    for_each(_junctions.begin(), _junctions.end(), print);
    cout<<endl;
#endif
    
    //remove the duplicates, we keep only one when that happens (in principle very rarely):
    auto last = unique(_junctions.begin(), _junctions.end());


    // UPDATE NUMBER OF RECOMBINATION EVENTS

    nbRec = last - _junctions.begin(); // these are the unique x-over map positions

#ifdef _REC_DEBUG_
      cout<<" --- after removing duplicates ("<< last - _junctions.begin()<<"): ";
      for_each(_junctions.begin(), last, print);
      cout<<endl;

      cout<<" --- computing rec map position: \n";
#endif

      size_t pos;

      // chromosome of a contiguous map position. A boundary coordinate B_c is shared by
      // chromosome c-1's max-position locus and chromosome c's min-position locus;
      // setLookupTable fills B_c during chromosome c-1's loop (its bound is inclusive:
      // pos <= _perChrsmLength[c-1]), so B_c belongs to the LOWER chromosome. We must use
      // the SAME convention here ("<=", not "<"): otherwise a crossover landing exactly on
      // B_c is classified as chromosome c here but mapped to chromosome c-1's last locus by
      // the lookup, and traits disagree on which chromosome it belongs to -> desync at the
      // sparse trait's first locus of the next chromosome.
      auto chromOfPos = [this](size_t p) -> unsigned int {
        unsigned int end = 0;
        for (unsigned int c = 0; c < _numChromosome; ++c) {
          end += _perChrsmLength[c];
          if (p <= end) return c;
        }
        return (_numChromosome ? _numChromosome - 1 : 0);
      };

      for (unsigned int t = 0; t < _nTrait; t++) {

        // chromosome of a locus index for trait t; the sentinel region (loc past the
        // last locus of the last chromosome) returns _numChromosome.
        auto chromOfLocus = [this, t](unsigned int loc) -> unsigned int {
          unsigned int end = 0;
          for (unsigned int c = 0; c < _numChromosome; ++c) {
            end += _numLociPerChrsmPerTrait[t][c];
            if (loc < end) return c;
          }
          return _numChromosome;
        };

#ifdef _REC_DEBUG_
        cout<<"   trait "<< t << endl;
#endif

        for(unsigned int i = 0, hit; i < nbRec; ++i) {

          pos = _junctions[i];

          hit = _lociLookupTable[t][pos];

          // A crossover that falls on chromosome c but past this trait's LAST locus on c
          // (its "trailing gap") maps to cStart(c+1), i.e. a locus on a LATER chromosome
          // than the crossover itself. Such a crossover is a no-op for this trait and must
          // NOT be recorded: otherwise reduceJunctions' zip-forward would mis-account it as
          // a flip of chromosome c+1 and decouple this trait from the others across that
          // whole chromosome. (Mirror of the leading-gap case handled in reduceJunctions.)
          if ( chromOfLocus(hit) > chromOfPos(pos) ) {
#ifdef _REC_DEBUG_
            cout<< "  ["<<i<<"] @"<<pos<<" -> loc "<< hit <<" SKIPPED (trailing gap on chrm "
                << chromOfPos(pos) <<")\n";
#endif
            continue;
          }
          _recPositions[SEX][t].push_back( hit );


#ifdef _REC_DEBUG_
          cout<< "  ["<<i<<"] @"<<pos<<" -> loc "<< hit <<"\n";
#endif

        }// end_for_bRec
      }// end_for_traits
  } // end_if_nbRec 
  
  // we always add the last position possible, to avoid returning an empty vector
  for (unsigned int t = 0; t < _nTrait; t++) {
    _recPositions[SEX][t].push_back(_numLociPerTrait[t]);
  }
  

}
// ----------------------------------------------------------------------------------
// reduceJunctions
// ----------------------------------------------------------------------------------
vector< pair<unsigned int, unsigned int> > GeneticMap::reduceJunctions (sex_t SEX,
                                                               unsigned int trait_idx)
{
  unsigned int prevLoc = 0, cEnd = 0;
  bool flipper;
  //number of x-overs
  vector< unsigned int >& recTable = _recPositions[SEX][trait_idx];
  unsigned int nbRec = recTable.size();

  vector< pair<unsigned int, unsigned int> > junctions;

  unsigned int num_copied = 0;
  
#ifdef _REC_DEBUG_
  cout << "GeneticMap::reduceJunctions; trait "<<trait_idx<< "; nb Rec = "<<nbRec - 1<<endl;
  cout << "   --sex = "<<SEX<<"\n";
#endif

  // c is the chromosome number
  // stride is the number of loci considered so-far, sum of chromosome loci
  // rec is the number of x-over done so-far
  for(unsigned int c = 0, cStart = 0, rec = 0; c < _numChromosome; ++c) {

    //the copy of the chromosome with which with start
    flipper = _chrsmFirstRecombPosition[SEX][c];

    //number of loci to consider, including previous chromosomes
    cEnd = cStart + _numLociPerChrsmPerTrait[trait_idx][c] ;

    //last locus at which a x-over happened, will be first position on current chromosome
    prevLoc = cStart;

    num_copied = 0;

#ifdef _REC_DEBUG_
    cout<<"   --chrm "<<c<<", start="<<cStart<<", end="<<cEnd<<" (rec="<<rec<<"; rec pos = "
        <<recTable[rec]<<")"<<", side="<<flipper<<endl;
#endif

    // zip forward if x-over on previous chrm were past the last locus on previous chrm
    // we need to catch up with position in the current chrm without changing the flipper
    while(recTable[rec] == cStart) {rec++; flipper = !flipper;}

    // copy blocs of loci between x-over points on current chromosome
    // skip x-over if locus is not on this chromosome but a latter one (junction pos > cEnd)
    for(; recTable[rec] < cEnd && rec < nbRec; rec++) {

      //skip recombination events that would lead to copying 0 byte because even num x-over at same locus
      if(recTable[rec] == prevLoc){
        //but switch side for next bloc to copy on this chromosome
        //absolutely necessary to be in sync with other traits on the map
        flipper = !flipper;
        continue;
      }


#ifdef _REC_DEBUG_
      cout<< "   ["<<rec<<"] junction "<<recTable[rec]<< " on side "<<flipper<<std::endl;
#endif

      junctions.push_back(pair<unsigned int, unsigned int>(recTable[rec], flipper));

      num_copied += recTable[rec] - prevLoc;

      //update the starting locus to the next recombination point
      prevLoc = recTable[rec];

      //switch side for next bloc to copy on this chromosome
      flipper = !flipper;
    }

#ifdef _REC_DEBUG_
    cout << "   --copy til end of chrmsm from "<<prevLoc<<" to "<<cEnd<<" on side "<<flipper<<endl;
#endif

    num_copied += cEnd - prevLoc;

    junctions.push_back(pair<unsigned int, unsigned int>(cEnd, flipper));

    if(num_copied != _numLociPerChrsmPerTrait[trait_idx][c])
      error("number of loci copied on chromosome %i is %i != %i\n", c, num_copied, _numLociPerChrsmPerTrait[trait_idx][c]);

    cStart += _numLociPerChrsmPerTrait[trait_idx][c];
  }

  return junctions;
}

// ----------------------------------------------------------------------------------
// reset_tables
// ----------------------------------------------------------------------------------
void GeneticMap::reset_tables()
{
  if(_perChrsmLength != NULL) delete [] _perChrsmLength;
  _perChrsmLength = NULL;
  
  if(_chrsmFirstLocusPosition != NULL) delete [] _chrsmFirstLocusPosition;
  _chrsmFirstLocusPosition = NULL;
  
  _numChrsmPerTrait.clear();
  _numLociPerTrait.clear();
  
  for (unsigned int i = 0; i < _lociLookupTable.size(); ++i) {
    if(_lociLookupTable[i] != NULL) delete [] _lociLookupTable[i];
    else error("GeneticMap::reset_tables::found null pointer in _lociLookupTable\n");
  }
  _lociLookupTable.clear();
  
  for (unsigned int i = 0; i < _numLociPerChrsmPerTrait.size(); ++i) {
    if(_numLociPerChrsmPerTrait[i] != NULL) delete [] _numLociPerChrsmPerTrait[i];
    else error("GeneticMap::reset_tables::found null pointer in _numLociPerChrsmPerTrait\n");
  }
  _numLociPerChrsmPerTrait.clear();
  
  for (unsigned int i = 0; i < _locPositionsPerTrait.size(); ++i) {
    if(_locPositionsPerTrait[i] != NULL) delete [] _locPositionsPerTrait[i];
    else error("GeneticMap::reset_tables::found null pointer in _locPositionsPerTrait\n");
  }
  _locPositionsPerTrait.clear();
  
  _recPositions[0].clear();
  _recPositions[1].clear();
  
  _chrsmFirstRecombPosition[0].clear();
  _chrsmFirstRecombPosition[1].clear();
  
}
