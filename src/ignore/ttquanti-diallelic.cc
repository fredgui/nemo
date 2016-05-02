/** $Id: ttquanti.cc,v 1.4 2010-04-20 09:04:06 fred Exp $
*
*  @file ttquanti.cc
*  Nemo2
*
*   Copyright (C) 2006 Frederic Guillaume
*   guillaum@zoology.ubc.ca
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
#include "ttquanti.h"
#include "filehandler.h"
#include "output.h"
#include "Uniform.h"
#ifdef HAS_GSL
#include <gsl/gsl_statistics_double.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_eigen.h>
#endif

unsigned int *TProtoQuanti::_recLociPositionTable = 0;
unsigned char *TProtoQuanti::_recomb_positions = 0;

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TProtoQuanti ********

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti() :
_nb_locus(0),_nb_traits(0),_seq_length(0),
_mutation_matrix(0),_gsl_mutation_matrix(0),_evect(0),_eval(0),_effects_multivar(0),_ws(0),
_genomic_mutation_rate(0),_mutation_correlation(0),_mutation_sigma(0),_init_value(0),
_recomb_map(0),_recomb_rate(0),_totRecombEventsMean(0),_nb_chromosome(1),_chrsmFirstLocusPosition(0),
_nbLociPerChrsm(0),_superChrsmLength(0),_eVariance(0),_mutation_func_ptr(0),_stats(0),_writer(0),_freqExtractor(0)
{
  set_paramset("quantitative_trait", false, this);
  
  add_parameter("quanti_traits",INT,true,false,0,0);
  add_parameter("quanti_loci",INT,true,false,0,0);
  add_parameter("quanti_init_value",MAT,false,false,0,0);
  add_parameter("quanti_environmental_variance",DBL,false,false,0,0);
  
  ParamUpdater< TProtoQuanti > * updater =
    new ParamUpdater< TProtoQuanti > (&TProtoQuanti::setMutationParameters);
  add_parameter("quanti_mutation_rate",DBL,true,true,0,1, updater);
  add_parameter("quanti_mutation_variance",DBL,false,false,0,0, updater);
  add_parameter("quanti_mutation_covariance",DBL,false,false,0,0, updater);
  add_parameter("quanti_mutation_correlation",DBL,true,false,0,0, updater);
  add_parameter("quanti_mutation_matrix",MAT,false,false,0,0, updater);
  
  updater = new ParamUpdater< TProtoQuanti > (&TProtoQuanti::setRecombinationMap);
  add_parameter("quanti_recombination_rate",DBL,false,true,0,0.5, updater);
  add_parameter("quanti_recombination_map",MAT,false,false,0,0, updater);
  add_parameter("quanti_recombination_random_map",MAT,false,false,0,0, updater);
  add_parameter("quanti_recombination_map_resolution",DBL,false,true,0,1, updater);
  
  add_parameter("quanti_output",STR,false,false,0,0);
  add_parameter("quanti_logtime",INT,false,false,0,0);
  add_parameter("quanti_dir",STR,false,false,0,0);
  
  add_parameter("quanti_extract_freq",BOOL,false,false,0,0);
  add_parameter("quanti_freq_logtime",INT,false,false,0,0);
  add_parameter("quanti_freq_grain",DBL,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti(const TProtoQuanti& T) : 
_nb_locus(T._nb_locus),_nb_traits(T._nb_traits),_seq_length(T._seq_length),
_mutation_matrix(0),_gsl_mutation_matrix(0),_evect(0),_eval(0),_effects_multivar(0),_ws(0),
_genomic_mutation_rate(T._genomic_mutation_rate),_mutation_correlation(T._mutation_correlation),
_mutation_sigma(0),_init_value(0),_recomb_map(0),_recomb_rate(0),_totRecombEventsMean(0),_nb_chromosome(1),
_chrsmFirstLocusPosition(0),_nbLociPerChrsm(0),_superChrsmLength(0),_eVariance(0),
_mutation_func_ptr(0),_stats(0),_writer(0),_freqExtractor(0)
{ 
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::~TProtoQuanti ()
{
  reset_mutation_pointers();
  reset_recombination_pointers();
  if(_stats != NULL){delete _stats; _stats = NULL;}
  if(_writer != NULL){delete _writer; _writer = NULL;}
  if(_freqExtractor != NULL){delete _freqExtractor; _freqExtractor = NULL;}
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setParameters()
{
  _nb_traits = (unsigned int)get_parameter_value("quanti_traits");
  _nb_locus = (unsigned int)get_parameter_value("quanti_loci");
  //total nbre of values for both traits in a haploid genome
  _seq_length = _nb_traits * _nb_locus; //mutations are pleiotropic!!!
  
  if(get_parameter("quanti_environmental_variance")->isSet())
    _eVariance = sqrt(get_parameter_value("quanti_environmental_variance"));
  else
    _eVariance = 0;
  
  TMatrix tmp_matx;
  
  //---------------------------------------------------------------------------------------------
  //initial values:   
  if(_init_value != NULL) {
    delete [] _init_value;
    _init_value = NULL;
  }  
  
  if(get_parameter("quanti_init_value")->isSet()) {
    
    get_parameter("quanti_init_value")->getMatrix(&tmp_matx);
    
    if(tmp_matx.getNbRows() != 1 || tmp_matx.getNbCols() != _nb_traits) {
      fatal("\"quanti_init_value\" must be a vector of length equal to the number of traits!\n");
      return false;
    }
    
    _init_value = new double [_nb_traits];
    
    for(unsigned int i = 0; i < _nb_traits; i++)
      _init_value[i] = tmp_matx.get(0,i) / (2*_nb_locus);
    
  }
  else {
    
    _init_value = new double [_nb_traits];
    
    for(unsigned int i = 0; i < _nb_traits; i++)
      _init_value[i] = 0.0;
  }
  
  //---------------------------------------------------------------------------------------
  if( !setMutationParameters() ) return false;
  
  if( !setRecombinationMap() ) return false;
  //---------------------------------------------------------------------------------------
  if(_nb_traits == 1)
    _mutation_func_ptr = &TProtoQuanti::getMutationEffectUnivariateGaussian;
  else if (_nb_traits == 2)
    _mutation_func_ptr = &TProtoQuanti::getMutationEffectBivariateGaussian;
  else if(_nb_traits > 2)
    _mutation_func_ptr = &TProtoQuanti::getMutationEffectMultivariateGaussian;
    
  return true; 
}
// ----------------------------------------------------------------------------------------
// setMutationParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationParameters ()
{
//  unsigned int dims[2];

  _genomic_mutation_rate = get_parameter_value("quanti_mutation_rate") * 2 * _nb_locus;  
  
  _mutation_correlation = get_parameter_value("quanti_mutation_correlation");
  
//  reset_mutation_pointers();
//  
//  //mutation variance-covariance matrix  
//  if(get_parameter("quanti_mutation_variance")->isSet()) {
//    
//    if(get_parameter("quanti_mutation_matrix")->isSet()) {
//      warning("both \"quanti_mutation_variance\" and \"quanti_mutation_matrix\" are set, using the matrix only!\n");
//    } else {
//            
//      _mutation_sigma = new double [_nb_traits];
//      
//      double sigma = sqrt( get_parameter_value("quanti_mutation_variance") );
//      
//      for(unsigned int i = 0; i < _nb_traits; i++)
//        _mutation_sigma[i] = sigma;
//      
//      if(_nb_traits > 1) {
//        //setting the mutation matrix
//        _mutation_matrix = new TMatrix();
//
//        _gsl_mutation_matrix = gsl_matrix_alloc(_nb_traits, _nb_traits);
//        
//        double covar, var = get_parameter_value("quanti_mutation_variance");
//        //checking for the covariance:
//        if(get_parameter("quanti_mutation_covariance")->isSet())
//          covar = get_parameter_value("quanti_mutation_covariance");
//        else
//          covar = 0;
//        
//        for(unsigned int i = 0; i < _nb_traits; i++)
//          gsl_matrix_set(_gsl_mutation_matrix, i, i, var);
//        
//        for(unsigned int i = 0; i < _nb_traits - 1; i++)  
//          for(unsigned int j = i + 1 ; j < _nb_traits; j++) {
//            gsl_matrix_set(_gsl_mutation_matrix, i, j, covar);
//            gsl_matrix_set(_gsl_mutation_matrix, j, i, covar);
//          }
//        _mutation_matrix->set_from_gsl_matrix(_gsl_mutation_matrix);
//      }
//    }
//  }
//  
//  if(get_parameter("quanti_mutation_matrix")->isSet()) {
//    
//    _mutation_matrix = new TMatrix();
//
//    get_parameter("quanti_mutation_matrix")->getMatrix(_mutation_matrix);
//    
//    _mutation_matrix->get_dims(&dims[0]);
//    
//    if( dims[0] != _nb_traits || dims[1] != _nb_traits) {
//      error("\"quanti_mutation_matrix\" must be a square matrix of size = \"quanti_traits\" x \"quanti_traits\"\n");
//      return false;
//    }
//
//    _gsl_mutation_matrix = gsl_matrix_alloc(dims[0], dims[1]);
//     
//    _mutation_matrix->get_gsl_matrix(_gsl_mutation_matrix);
//
//    _mutation_sigma = new double [_nb_traits];
//    
//    for(unsigned int i = 0; i < _nb_traits; i++) 
//      _mutation_sigma[i] = sqrt(_mutation_matrix->get(i, i));
//    
//  }
//  else if(!get_parameter("quanti_mutation_variance")->isSet()) {
//    error("\"quanti_mutation_matrix\" or \"quanti_mutation_variance\" must be specified!\n");
//    return false;
//  }
  //some more initializations
//  if(_mutation_matrix) {
//    
//    _evect = gsl_matrix_alloc(_nb_traits, _nb_traits);
//    _eval = gsl_vector_alloc(_nb_traits);
//    
//    set_mutation_matrix_decomposition();
//    
//    if(_nb_traits == 2)
//      _mutation_correlation = _mutation_matrix->get(0,1) / sqrt(_mutation_matrix->get(0,0)*_mutation_matrix->get(1,1));
//        //(_mutation_sigma[0]*_mutation_sigma[1]);
//    else if(_nb_traits > 2) {
//      _effects_multivar = gsl_vector_alloc(_nb_traits);
//      _ws = gsl_vector_alloc(_nb_traits);
//    }
//#ifdef _DEBUG_
//    message("-- Mutation matrix:\n");
//    _mutation_matrix->show_up();
//    message("-- MMatrix decomposition:\n");
//    for(unsigned int i = 0; i < _nb_traits; i++)
//      cout<<gsl_vector_get(_eval,i)<<" ";
//    cout<<endl;
//    if(_nb_traits == 2) message("-- mutation correlation: %f\n",_mutation_correlation);
//#endif
//  }
  
  return true;
}
//---------------------------------------------------------------------------------------------
// recombination map
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setRecombinationMap ()
{
  bool do_recomb = false;
  TMatrix tmp_matx;
  
  _recomb_rate = -1;
  
  double map_resolution = (get_parameter("quanti_recombination_map_resolution")->isSet() ? 
                           get_parameter_value("quanti_recombination_map_resolution") : 1);
  
  reset_recombination_pointers();
  
  if(get_parameter("quanti_recombination_random_map")->isSet()) {
    //randomly assign the locus positions:
    get_parameter("quanti_recombination_random_map")->getMatrix(&tmp_matx);
    
    if(tmp_matx.getNbRows() != 1) {
      error("\"quanti_recombination_random_map\" must be one-dimensinal, with chromosomes length as elements.\n");
      return false;
    }
    if(_nb_locus % tmp_matx.getNbCols() != 0 ) {
      error("Quantitative loci not evenly distributed on random chromosome map!\n");
      return false;
    }
    _nb_chromosome = tmp_matx.getNbCols();
            
    _nbLociPerChrsm = _nb_locus/_nb_chromosome;

    _superChrsmLength = 0;
    
    vector<unsigned int> chr_length(_nb_chromosome, 0);
    
    for(unsigned int i = 0; i < _nb_chromosome; i++)
      chr_length[i] = (unsigned int)(tmp_matx.get(0,i) / map_resolution);
    
    //draw the positions:
    vector< unsigned int > tmp_map(_nbLociPerChrsm,0);
    unsigned int chrm_map[_nb_chromosome][_nb_locus];
    
    for(unsigned int i = 0; i < _nb_chromosome; i++) {
      
      for(unsigned int j = 0; j < _nbLociPerChrsm; ++j)
        tmp_map[j] = RAND::Uniform( chr_length[i] );
    
      vector<unsigned int>::iterator vec_first = tmp_map.begin(), vec_last = tmp_map.end();
      //sort the vector
      sort(vec_first, vec_last);
      
      for(unsigned int j = 0; j < _nbLociPerChrsm; ++j)
        chrm_map[i][j] = tmp_map[j];
    }
    
    _chrsmFirstLocusPosition = new unsigned int [_nb_chromosome];
    
    _recomb_map = new unsigned int [_nb_locus];    
    
    int offset;
    
    for(unsigned int i = 0, stride; i < _nb_chromosome; i++) {
      
      stride = i*_nbLociPerChrsm;
      
      _chrsmFirstLocusPosition[i] = stride;
      
      //position of first locus, to be substracted from all pos.
      offset = (i == 0 ? 0 : _recomb_map[stride - 1]) - chrm_map[i][0];
      
      for(unsigned int j = 0; j < _nbLociPerChrsm; j++)
        _recomb_map[stride + j] = chrm_map[i][j] + offset;
      
    }

    _superChrsmLength = _recomb_map[_nb_locus - 1];
        
    do_recomb = true;
    
  //------------------------------------------------------------------------
  }
  else if(get_parameter("quanti_recombination_map")->isSet()) {
       
    get_parameter("quanti_recombination_map")->getMatrix(&tmp_matx);
      
    _nb_chromosome = tmp_matx.getNbRows();
    
    //the recombination map parameter must give the _distances_ between loci, not the positions:
    if(tmp_matx.length() > _nb_locus - _nb_chromosome) {
      error("Recombination map has more elements then needed (must give distances *between* loci)\n");
      return false;
    }
    else if((tmp_matx.length() < _nb_locus - _nb_chromosome)) {
      error("Missing elements in recombination map\n");
      return false;
    }
            
    unsigned int* chrsm_length = new unsigned int [_nb_chromosome];
    
    _nbLociPerChrsm = tmp_matx.getNbCols() +1; //distances between loci...
    
    _recomb_map = new unsigned int [_nb_locus];
    
    _chrsmFirstLocusPosition = new unsigned int [_nb_chromosome];

    _superChrsmLength = 0;
    
    //set loci position in absolute size
    for(unsigned int i = 0, stride; i < _nb_chromosome; i++) {
      
      stride = i*_nbLociPerChrsm;
      
      _chrsmFirstLocusPosition[i] = stride;
      //first locus of a chromosome inherits the same pos as the last locus of the previous chrsm.
      _recomb_map[stride] = _superChrsmLength;
      
      chrsm_length[i] = 0;
      
      for(unsigned int j = 0; j < _nbLociPerChrsm-1; j++) {
        chrsm_length[i] += (unsigned int)(tmp_matx.get(i, j) / map_resolution);
        _recomb_map[stride + j+1] = chrsm_length[i] + _superChrsmLength;
      }
      
      _superChrsmLength += chrsm_length[i];
    }
        
    do_recomb = true;
    
    delete [] chrsm_length;
  //------------------------------------------------------------------------
  }
  else {
         
    _recomb_map = new unsigned int [_nb_locus];
    
    double interval_scale;
    
    if(!get_parameter("quanti_recombination_rate")->isMatrix()) {
      
      if (!get_parameter("quanti_recombination_rate")->isSet()) {
        
        //warning("recombination rate not set for quantitative traits, setting r = 0.5.\n");
        
        _recomb_rate = 0.5;
      
      } else
        _recomb_rate = get_parameter_value("quanti_recombination_rate");
      
      //map resolution must be changed if rate is < 0.01
      if(_recomb_rate < 0.01) map_resolution = pow(10.0, floor( log10(_recomb_rate) + 2 ) ); //1%==1cM
      else map_resolution = 1;
      
      _nb_chromosome = 1;
      
      _nbLociPerChrsm = _nb_locus;
      
      interval_scale = 0.01 * map_resolution;
      
      for(unsigned int i = 0; i < _nb_locus; ++i)
        _recomb_map[i] = (unsigned int)(i * _recomb_rate / interval_scale);
      
      _superChrsmLength = (unsigned int)(_recomb_rate * (_nb_locus-1) / interval_scale);
      
    } else {
      
      get_parameter("quanti_recombination_rate")->getMatrix(&tmp_matx);
      
      if(tmp_matx.getNbRows() != 1) {
        error("\"quanti_recombination_rate\" must be one-dimensinal, with chromosomes length as elements.\n");
        return false;
      }
      
      if(_nb_locus % tmp_matx.getNbCols() != 0 ) {
        error("Quantitative loci not evenly distributed on chromosome map!\n");
        return false;
      }
      
      _nb_chromosome = tmp_matx.getNbCols();
      
      _nbLociPerChrsm = _nb_locus/_nb_chromosome;
      
      map_resolution = 1;
      //find the minimum recombination rate, this will give the resolution of the map.
      for(unsigned int i = 0; i < _nb_chromosome; i++)
        map_resolution = (tmp_matx.get(0, i) < 0.01 ? pow(10.0, floor( log10(tmp_matx.get(0, i)) ) + 2 ) : map_resolution);
      
      interval_scale = 0.01 * map_resolution;
      //recombination rates are distance *between* loci!
      for(unsigned int i = 0, step, stride; i < _nb_chromosome; i++) {

        step = (unsigned int)(tmp_matx.get(0,i) / interval_scale);
         
        stride = i * _nbLociPerChrsm;
        
        _recomb_map[stride] = (i == 0 ? 0 : _recomb_map[stride-1]);
        
        for(unsigned int j = 1; j < _nbLociPerChrsm; ++j)
          _recomb_map[stride + j] = _recomb_map[stride + j -1] + step;
          
      }
      
      _superChrsmLength = _recomb_map[_nb_locus -1];
    }
    
    do_recomb = true;
  }
  //------------------------------------------------------------------------
  if(do_recomb) {

    _totRecombEventsMean = _superChrsmLength * map_resolution / 100;
    
#ifdef _DEBUG_
    message("-- Recombination: map resolution = %f [cM]\n",map_resolution);
#endif
    
    if( !set_recomb_table() ) return false;

    //set recomb func ptrs -> in hatch
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// set_recomb_table
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::set_recomb_table( )
{
  if(_recomb_positions != NULL) delete [] _recomb_positions;
  _recomb_positions = new unsigned char [_nb_locus];
  
  if(_recLociPositionTable != NULL) delete [] _recLociPositionTable;
  
  _recLociPositionTable = new unsigned int [_superChrsmLength];
  
  if(_recLociPositionTable == NULL) {
    error("TProtoQuanti::set recombination table: memory exhausted!\n");
    return false;
  }
  
    //------------------------------------------------------------------------
  _recLociPositionTable[0] = 0;
  for(unsigned int i = 1, r = 0; i < _nb_locus; ++i)
    while (r <= _recomb_map[i] && r < _superChrsmLength)
      _recLociPositionTable[r++] = i;
  
#ifdef _DEBUG_
    cout<<"-- Recombination map:"<<endl;
  for(unsigned int c = 0; c < _nb_chromosome; c++) {
    cout<<"{";
    for(unsigned int i = 0; i < _nbLociPerChrsm-1; ++i)
      cout<<_recomb_map[c*_nbLociPerChrsm + i]<<", ";
    cout<<_recomb_map[c*_nbLociPerChrsm + _nbLociPerChrsm-1]<<"}";
  }
  cout<<endl;
//  cout<<"Loc pos lookup table:"<<endl<<"{";
//  for(unsigned int i = 0; i < _superChrsmLength; ++i)
//    cout<<_recLociPositionTable[i]<<", ";
//  cout<<"}"<<endl;
  cout<<"   Tot chrmsme length: "<<_superChrsmLength<<endl;
  cout<<"   Mean num recombination events: "<<_totRecombEventsMean<<endl;
  
#endif
  return true;
}
// ----------------------------------------------------------------------------------------
// set_mutation_matrix_decomposition
// ----------------------------------------------------------------------------------------
void TProtoQuanti::set_mutation_matrix_decomposition()
{
  gsl_matrix *E = gsl_matrix_alloc(_nb_traits,_nb_traits);
  gsl_matrix_memcpy(E,_gsl_mutation_matrix);
  gsl_eigen_symmv_workspace * w = gsl_eigen_symmv_alloc (_nb_traits);
  gsl_eigen_symmv (E, _eval, _evect, w);
  gsl_eigen_symmv_free (w);
  gsl_matrix_free(E);
#ifdef _DEBUG_
  message("-- Mutation matrix eigenvalues:\n");
  for(unsigned int i = 0; i < _nb_traits; i++)
    cout<<gsl_vector_get(_eval,i)<<" ";
  cout<<endl;
#endif
  
  //take square root of eigenvalues, will be used in Gaussian as stdev
  for(unsigned int i = 0; i < _nb_traits; i++)
    gsl_vector_set(_eval, i, 
                   sqrt(max(gsl_vector_get(_eval,i),0.0)));
}
// ----------------------------------------------------------------------------------------
// getMutationEffectMultivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectMultivariateGaussian ()
{
  RAND::MultivariateGaussian(_eval, _evect, _ws, _effects_multivar);
  return _effects_multivar->data;
}
// ----------------------------------------------------------------------------------------
// getMutationEffectBivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectBivariateGaussian   ()
{
  RAND::BivariateGaussian(_mutation_sigma[0], _mutation_sigma[1], _mutation_correlation,
                          &_effects_bivar[0], &_effects_bivar[1]);
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectUnivariateGaussian
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectUnivariateGaussian   ()
{
  _effects_bivar[0] = RAND::Gaussian(_mutation_sigma[0]);
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// reset_mutation_pointers
// ----------------------------------------------------------------------------------------
void TProtoQuanti::reset_mutation_pointers()
{
  if(_mutation_matrix != NULL) {
    delete _mutation_matrix;
    _mutation_matrix = NULL;
  }
  
  if(_gsl_mutation_matrix != NULL) 
    gsl_matrix_free(_gsl_mutation_matrix);
  
  if(_mutation_sigma != NULL){
    delete [] _mutation_sigma;
    _mutation_sigma = NULL;
  }
  
  if(_evect != NULL) {
    gsl_matrix_free(_evect);
    _evect = NULL;
  }
  
  if(_eval != NULL) {
    gsl_vector_free(_eval);
    _eval = NULL;
  }

  if(_effects_multivar != NULL) {
    gsl_vector_free(_effects_multivar);
    _effects_multivar = NULL;
  }
  
  if(_ws) {
    gsl_vector_free(_ws);
    _ws = 0;
  }
}
// ----------------------------------------------------------------------------------------
// reset_recombination_pointers
// ----------------------------------------------------------------------------------------
void TProtoQuanti::reset_recombination_pointers()
{
  if(_chrsmFirstLocusPosition != NULL) delete [] _chrsmFirstLocusPosition;
  _chrsmFirstLocusPosition = NULL;
  
  if(_recomb_map != NULL) delete _recomb_map;
  _recomb_map = NULL;
  
  if(_recomb_positions != NULL) delete [] _recomb_positions;
  _recomb_positions = NULL;
  
  if(_recLociPositionTable != NULL) delete [] _recLociPositionTable;
  _recLociPositionTable = NULL;
  
}
// ----------------------------------------------------------------------------------------
// recombine
// ----------------------------------------------------------------------------------------
//TO DO: return the number of rec (or rec/chr?) to help speedup inherit when no rec happens
void TProtoQuanti::recombine ()
{
  unsigned int nbRec;
  
  memset(_recomb_positions, 0, _nb_locus);
  
  //create mother's gamete:
  nbRec = (unsigned int)RAND::Poisson( _totRecombEventsMean );
  if(nbRec > _nb_locus - 1) nbRec =  _nb_locus - 1; //check effect of having several chrmsmes!!   ***********
  
//  cout<<"drawing "<<nbRec<<" recombination events:"<<endl;
  for(unsigned int i = 0, pos, hit; i < nbRec; i++) {
    
    pos = RAND::Uniform(_superChrsmLength);
   
    hit = _recLociPositionTable[pos];
    
    while(_recomb_positions[hit]) { 
      //redraw if already have a recombination event here
      pos = RAND::Uniform(_superChrsmLength);
      
      hit = _recLociPositionTable[pos];
    }
//    cout<<i<<": "<<pos<<"/"<<hit<<"(chrm "<<hit/_nbLociPerChrsm<<")"<<endl;
    _recomb_positions[hit] = 1;
  }
  
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_free (double* seq, double** parent)
{
  bool all_chooser[_nb_locus];
  unsigned int bloc;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    all_chooser[i] = RAND::RandBool();
  
  for(unsigned int i = 0; i < _nb_locus; ++i) {
    bloc = i*_nb_traits;
    for(unsigned int j = 0; j < _nb_traits; ++j) {
      seq[bloc] = parent[ all_chooser[i] ][bloc];
      bloc++;
    }
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_low (double* seq, double** parent)
{
  unsigned int prev_loc, prev_bloc, seq_bloc, chrm_bloc;
  bool flipper;
  
  recombine();
  
  for(unsigned int c = 0, stride; c < _nb_chromosome; ++c) {
    
    flipper = RAND::RandBool();
    
    stride = c * _nbLociPerChrsm;
    
    chrm_bloc = stride + _nbLociPerChrsm;
//    cout<<"chrm "<<c<<endl;
    for(unsigned int i = stride; i < chrm_bloc; ) {
      
      prev_bloc = i * _nb_traits;
      
      prev_loc = i;
      
      while(!_recomb_positions[++i] && i < chrm_bloc) ; //!!_recomb_pos should have nb_locus+1 elmnts for the last pass because of the ++i!!
      
      seq_bloc = (i - prev_loc) * _nb_traits;
      
      //all this means if rec_pos is true for loc pos 1, recombination occurs between loc 0 and 1...
      
//      cout<<"copy seq from "<<prev_loc<<"("<<prev_bloc<<") to "<<i<<"("<<prev_bloc+seq_bloc<<") ("<<seq_bloc/_nb_traits<<" loc) side "<<flipper<<endl;
      memcpy(&seq[prev_bloc], &parent[flipper][prev_bloc], seq_bloc * sizeof(double));
      
      flipper = !flipper;
    }
  }
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTQuanti* TProtoQuanti::hatch()
{
  TTQuanti* kid = new TTQuanti();
  
  kid->set_proto(this);
  kid->set_nb_locus(_nb_locus);
  kid->set_nb_traits(_nb_traits);
  kid->set_seq_length(_seq_length);
  kid->set_genomic_mutation_rate(_genomic_mutation_rate);
  kid->set_init_value(_init_value);
  kid->set_mutation_fptr(_mutation_func_ptr);
  if(_recomb_rate == 0.5)
    kid->set_inherit_fptr(&TProtoQuanti::inherit_free);
  else
    kid->set_inherit_fptr(&TProtoQuanti::inherit_low);
  
  kid->set_eVariance(_eVariance);
  
  return kid;
}
// ----------------------------------------------------------------------------------------
// loadFileServices
// ----------------------------------------------------------------------------------------
void TProtoQuanti::loadFileServices  (FileServices* loader)
{ 
  int logtime;
  //writer
  if(get_parameter("quanti_output")->isSet()) {
    
    if(_writer == NULL) _writer = new TTQuantiFH(this);
    
	_writer->setOutputOption(get_parameter("quanti_output")->getArg());
	
    Param* param = get_parameter("quanti_logtime");
    
    logtime = (param->isSet() ? (int)param->getValue() : 0);
    
    //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
    _writer->set(true, (logtime != 0), 1, logtime, 0, get_parameter("quanti_dir")->getArg(),this);
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
  
  //freq extractor
  if(get_parameter("quanti_extract_freq")->isSet()) {
    
    if(_freqExtractor == NULL) _freqExtractor = new TTQFreqExtractor(this);
    
    Param* param = get_parameter("quanti_freq_logtime");
    
    logtime = (param->isSet() ? (int)param->getValue() : 0);
    
    _freqExtractor->set(true,(logtime != 0),1,logtime,0,get_parameter("quanti_dir")->getArg(),this);
     
    param = get_parameter("quanti_freq_grain");
    
    if( ! param->isSet() ) {
      warning(" parameter \"quanti_freq_grain\" is not set, using 0.1\n");
      _freqExtractor->set_granularity(0.1);
    } else 
      _freqExtractor->set_granularity(param->getValue());

    loader->attach(_freqExtractor);
    
  } else if(_freqExtractor != NULL) {
    delete _freqExtractor;
    _freqExtractor = NULL;
  }
  
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoQuanti::loadStatServices  (StatServices* loader)
{
  //allocate the stat handler
  if(_stats == NULL)
    _stats = new TTQuantiSH(this);
  
  if(_stats != NULL) {
    loader->attach(_stats);
  }
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTQuanti ********

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TTQuanti& TTQuanti::operator= (const TTrait& T)
{  
  const TTQuanti& TQ = dynamic_cast<const TTQuanti&>(T);
  
  if(this != &TQ) {
    
    if( (*this) != TQ) {
      _nb_locus = TQ._nb_locus;
      _nb_traits = TQ._nb_traits;
      _seq_length = TQ._seq_length;
      _genomic_mutation_rate = TQ._genomic_mutation_rate;    
      reset();
      init();
    }
    _myProto = TQ._myProto;
    _getMutationValues = TQ._getMutationValues;
//    _init_value = TQ._init_value;
    _inherit = TQ._inherit;
    
    memcpy(sequence[0],TQ.sequence[0],_seq_length*sizeof(double));
    memcpy(sequence[1],TQ.sequence[1],_seq_length*sizeof(double));
    
    set_value();
  }
  
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TTQuanti::operator== (const TTrait& T)
{ 
  if(this->get_type().compare(T.get_type()) != 0) return false;

  const TTQuanti& TQ = dynamic_cast<const TTQuanti&>(T);
  
  if(this != &TQ) {
    if(_nb_locus != TQ._nb_locus) return false;
    if(_nb_traits != TQ._nb_traits) return false;
//    if(_genomic_mutation_rate != TQ._genomic_mutation_rate) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TTQuanti::operator!= (const TTrait& T)
{
  if(!((*this) == T) )
     return true;
  else
     return false;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
inline void TTQuanti::init ()
{  
  sequence = new double*[2];
  sequence[0] = new double [_seq_length];
  sequence[1] = new double [_seq_length];
  if(!_phenotypes) _phenotypes = new double [_nb_traits];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti::init_sequence ()
{
//  double *effects1, *effects2;
  unsigned int pos;
  
  for(unsigned int i = 0; i < _nb_locus; i++) {
    pos = i * _nb_traits;
//    effects1 = (_myProto->*_getMutationValues)();
//    effects2 = (_myProto->*_getMutationValues)();
    for(unsigned int j = 0; j < _nb_traits; j++) {
      sequence[0][pos] = _init_value[j]; // + effects1[j];
      sequence[1][pos] = _init_value[j]; // + effects2[j];
      pos++;
    }
  }
  
  mutate();
  
//  for(; NbMut != 0; NbMut--) {
//    loc = RAND::Uniform(_nb_locus); //which locus
//    loc *= _nb_traits;
//    all = RAND::RandBool(); //which alelle
//    
//    effects = (_myProto->*_getMutationValues)();
//    
//    for(unsigned int j = 0; j < _nb_traits; ++j)
//      sequence[all][loc++]  = _init_value[j] + effects[j];
//  }
  
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
inline void TTQuanti::reset ()
{
  if(sequence != NULL) {
    delete [] sequence[0]; 
    delete [] sequence[1];
    delete [] sequence; 
    sequence = NULL;
  }
  if(_phenotypes != NULL) delete [] _phenotypes;
  _phenotypes = NULL;
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TTQuanti::inherit (TTrait* mother, TTrait* father)
{
  double** mother_seq = (double**)mother->get_sequence();
  double** father_seq = (double**)father->get_sequence();
  
  (_myProto->* _inherit) (sequence[0], mother_seq);
  
  (_myProto->* _inherit) (sequence[1], father_seq);
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
//inline void TTQuanti::mutate ()
//{
//  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
//  unsigned int mut_locus, mut_all, pos;
//  double *effects;
//
//  while(NbMut != 0) {
//    mut_locus = RAND::Uniform(_nb_locus);
////    cout<<"TTQuanti::mutate:: new mutation at <"<<mut_locus<<">"<<flush;
//    effects = (_myProto->*_getMutationValues)();
////    cout<<", new effects "<<effects[0]<<" "<<effects[1]<<flush;
//    mut_all = RAND::RandBool();
////    message(" at all %i\n",mut_all);
//    pos = mut_locus*_nb_traits;
//    for(unsigned int i = 0; i < _nb_traits; i++)
//      sequence[mut_all][pos + i] += effects[i];
//    
//    NbMut--; 
//  }
//  
//}
// ----------------------------------------------------------------------------------------
// mutate_diallelic
// ----------------------------------------------------------------------------------------
inline void TTQuanti::mutate()
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double effects[2], cor = _myProto->get_mutation_correlation();
  double alelles[2] = {-0.1, 0.1};
  
  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_nb_locus);
    //    cout<<"TTQuanti::mutate:: new mutation at <"<<mut_locus<<">"<<flush;
    pos = RAND::RandBool();
    effects[0] = alelles[pos];
    effects[1] = alelles[ (RAND::Uniform() < cor ? pos : RAND::RandBool()) ];
    //    cout<<", new effects "<<effects[0]<<" "<<effects[1]<<flush;
    mut_all = RAND::RandBool();
    //    message(" at all %i\n",mut_all);
    pos = mut_locus*_nb_traits;
    for(unsigned int i = 0; i < _nb_traits; i++)
      sequence[mut_all][pos + i] = effects[i];
    
    NbMut--; 
  }
  
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti::set_value ()
{
  register unsigned int loc;

  for(unsigned int i = 0; i < _nb_traits; ++i) 
    _phenotypes[i] = 0;

  for(unsigned int j = 0; j < _nb_locus; ++j) {
    loc = j * _nb_traits;
    for(unsigned int i = 0; i < _nb_traits; ++i) {
      _phenotypes[i] += sequence[0][loc] + sequence[1][loc];
      loc++;
    }
  } 
  
  if(_eVariance != 0)
    for(unsigned int i = 0; i < _nb_traits; ++i) 
      _phenotypes[i] += RAND::Gaussian(_eVariance);
}

// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti::get_genotype (unsigned int trait)
{
  unsigned int loc;
  double genotype = 0;
  
  for(unsigned int j = 0; j < _nb_locus; ++j) {
    loc = j * _nb_traits + trait;
    genotype += sequence[0][loc] + sequence[1][loc];
  } 
  return genotype;
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TTQuanti::show_up  ()
{
  message("\
Trait's type: QUANTI\n\
traits: %i\n\
loci: %i\n",_nb_traits,_nb_locus);
  
  for(unsigned int i = 0; i < _nb_traits; i++)
    message("phenotype %i: %f\n",i+1,_phenotypes[i]);
  
  message("sequence: \n0:");
  unsigned int loc;
  for(unsigned int i = 0; i < _nb_traits; ++i) {
    message("\nt%i:",i+1);
    for(unsigned int j = 0; (j < _nb_locus); ++j) {
      loc = j * _nb_traits + i;
      message("%.3f,",sequence[0][loc]);
    }
  }
  message("\n1:");
  for(unsigned int i = 0; i < _nb_traits; ++i) {
    message("\nt%i:",i+1);
    for(unsigned int j = 0; (j < _nb_locus); ++j) {
      loc = j * _nb_traits + i;
      message("%.3f,",sequence[1][loc]);
    }
  }
  message("\n");
    
  }  
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTQuantiSH ********

// ----------------------------------------------------------------------------------------
// 
// ----------------------------------------------------------------------------------------
void TTQuantiSH::resetPtrs(unsigned int patchNbr)
{  
  if(_var != NULL) delete [] _var;
  if(_mean != NULL) delete [] _mean;
  if(_covar != NULL) delete [] _covar;
  if(_eigval != NULL) delete [] _eigval;
  if(_eigvect != NULL) delete [] _eigvect;
  if(_pvar != NULL) delete [] _pvar;
  if(_pmean != NULL) delete [] _pmean;
  if(_pcovar != NULL) delete [] _pcovar;
  if(_peigval != NULL) delete []  _peigval;
  if(_peigvect != NULL) delete []  _peigvect;
  if(_G != NULL) gsl_matrix_free(_G);
  if(_eval != NULL) gsl_vector_free(_eval);
  if(_evec != NULL) gsl_matrix_free(_evec);
  if(_ws != NULL)  gsl_eigen_symmv_free (_ws);
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTQuantiSH::init()
{  
  StatHandlerBase::init();
 
  _nb_trait = _SHLinkedTrait->get_nb_traits();
  
  static unsigned int patchNbr = _pop->getPatchNbr();
  
  resetPtrs(patchNbr);
  
  patchNbr = _pop->getPatchNbr();
  
  _G = gsl_matrix_alloc(_nb_trait,_nb_trait);
  _eval = gsl_vector_alloc (_nb_trait);
  _evec = gsl_matrix_alloc (_nb_trait, _nb_trait);
  _ws = gsl_eigen_symmv_alloc (_nb_trait);
  
  _var = new double [_nb_trait];
  _mean = new double [_nb_trait];
  _covar = new double [_nb_trait*(_nb_trait -1)/2];
  _eigval = new double [_nb_trait];
  _eigvect = new double [_nb_trait];
  
  _pvar = new double [patchNbr*_nb_trait];
  _pmean = new double [patchNbr*_nb_trait];
  _pcovar = new double [patchNbr*_nb_trait*(_nb_trait -1)/2];
  _peigval = new double [patchNbr*_nb_trait];
  _peigvect = new double [patchNbr*_nb_trait];
//  for(unsigned int i = 0; i < patchNbr; i++) {
//    _pvar[i] = new double [_nb_trait];
//    _pmean[i] = new double [_nb_trait];
//    _pcovar[i] = new double [_nb_trait*(_nb_trait -1)/2];
//    _peigval[i] = new double [_nb_trait];
//    _peigvect[i] = new double [_nb_trait];
//  }
}
// ----------------------------------------------------------------------------------------
// setStatsRecorders
// ----------------------------------------------------------------------------------------
bool TTQuantiSH::setStatRecorders(std::string& token)
{
#ifdef _DEBUG_
  message("-TTQuantiSH::setStatRecorders ");
#endif   
  
  std::ostringstream name, sub_name;
  
  unsigned int i,j,k;

  if(token.compare("quanti") == 0) {
     
    add("Mean phenotype trait 1","quanti.mean1",FLAT,ADULTS,0,0,0,&TTQuantiSH::getMean,&TTQuantiSH::setStats);
    for(i = 1; i < _nb_trait; i++) {
      name<<"Mean phenotype trait "<<i+1;
      sub_name<<"quanti.mean"<<i+1;
      add(name.str(),sub_name.str(),FLAT,ADULTS,i,0,0,&TTQuantiSH::getMean,0);
      name.str("");
      sub_name.str("");
    } 
        
    for(i = 0; i < _nb_trait; i++) {
      name<<"Var phenotype trait "<<i+1;
      sub_name<<"quanti.var"<<i+1;
      add(name.str(),sub_name.str(),FLAT,ADULTS,i,0,0,&TTQuantiSH::getVar,0);
      name.str("");
      sub_name.str("");
    }
    
  } else if(token.compare("quanti.covar") == 0) {
        
    k = 0;
    for(i = 0; i < _nb_trait; i++) {
      for(j = i+1; j < _nb_trait; j++) {
        name<<"Covariance trait "<<i+1<<"&"<<j+1;
        sub_name<<"quanti.cov"<<i+1<<j+1;
        add(name.str(),sub_name.str(),FLAT,ADULTS,k++,0,0,&TTQuantiSH::getCovar,0);
        name.str("");
        sub_name.str("");
      }
    }
    
  } else if(token.compare("quanti.eigen") == 0) {
 
    for(i = 0; i < _nb_trait; i++) {
      name<<"Eigen Value "<<i+1;
      sub_name<<"quanti.eval"<<i+1;
      add(name.str(),sub_name.str(),FLAT,ADULTS,i,0,0,&TTQuantiSH::getEigenValue,&TTQuantiSH::setStatsEigen);
      name.str("");
      sub_name.str("");
    }
    
    for(i = 0; i < _nb_trait; i++) {
      name<<"First Eigenvector ["<<i+1<<"]";
      sub_name<<"quanti.evect1"<<i+1;
      add(name.str(),sub_name.str(),FLAT,ADULTS,i,0,0,&TTQuantiSH::getEigenVectorElt,0);
      name.str("");
      sub_name.str("");
      
    }
    
  } else if(token.compare("quantiperpatch") == 0) {

    unsigned int patchNbr = _pop->getPatchNbr();
//    unsigned int scale = (unsigned int)pow(10.0, (int)log10((float)patchNbr) + 1);
    
    add("Mean phenotype trait 1 patch 1", "p1.quanti.mean1", FLAT, ADULTS, 0, 0, 0,
        &TTQuantiSH::getMeanPerPatch, &TTQuantiSH::setStatsPerPatch);
    
    k = 1;
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(i = 0; i < _nb_trait; i++) {
        if(p == 0 && i == 0) continue;
        name<<"Mean phenotype trait " << i+1 << " patch " << p+1;
        sub_name<< "p" << p+1 <<".quanti.mean"<<i+1;
        add(name.str(), sub_name.str(), FLAT, ADULTS, k++, 0, 0, &TTQuantiSH::getMeanPerPatch, 0);
        name.str("");
        sub_name.str("");
      } 
    }
    
    k = 0;
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(i = 0; i < _nb_trait; i++) {
        name<<"Var phenotype trait "<< i+1 << " patch " << p+1;
        sub_name<<"p" << p+1 << ".quanti.var" << i+1;
        add(name.str(),sub_name.str(),FLAT,ADULTS, k++,0,0,&TTQuantiSH::getVarPerPatch,0);
        name.str("");
        sub_name.str("");
      }
    }

      k = 0;
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(i = 0; i < _nb_trait -1; i++) {
        for(j = i+1; j < _nb_trait; j++) {
          name<<"Covariance trait "<<i+1<<"&"<< j+1 << " patch " << p+1;
          sub_name<<"p"<< p+1 << ".quanti.cov" <<i+1<<j+1;
          add(name.str(),sub_name.str(),FLAT, ADULTS, k++, 0, 0, &TTQuantiSH::getCovarPerPatch, 0);
          name.str("");
          sub_name.str("");
        }
      }
    }
/*    
    k = 0;
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(i = 0; i < _nb_trait; i++) {
        name<<"Eigen Value "<<i+1;
        sub_name<<"p"<< p+1 <<".quanti.eval"<<i+1;
        add(name.str(), sub_name.str(), FLAT, ADULTS, k++, 0, 0, &TTQuantiSH::getEigenValuePerPatch,0);
        name.str("");
        sub_name.str("");
      }
    }
    k = 0;
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(i = 0; i < _nb_trait; i++) {
        name<<"First Eigenvector ["<<i+1<<"] patch " << p+1;
        sub_name<<"p"<< p+1 <<".quanti.evect1"<<i+1;
        add(name.str(), sub_name.str(), FLAT, ADULTS, k++, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
        name.str("");
        sub_name.str("");
      }
    }
*/ 
  } else
    return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setStats
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStats ( )
{  
  double **phe_table, *phe;
  Patch* current_patch;
  unsigned int pop_size = _pop->size(ADULTS);
  
  phe_table = new double* [_nb_trait];
  for(unsigned int j = 0; j < _nb_trait; j++)
    phe_table[j] = new double [ pop_size ];
  
  
  for(unsigned int i = 0, n = 0; i < _pop->getPatchNbr(); i++) {
    
    current_patch = _pop->getPatch(i);
    
    for(unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
      phe = (double*)current_patch->get(MAL, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      for(unsigned int k = 0; k < _nb_trait; k++)
        phe_table[k][n] = phe[k];
      n++;
    }
    
    for(unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
      phe = (double*)current_patch->get(FEM, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      for(unsigned int k=0; k < _nb_trait; k++)
        phe_table[k][n] = phe[k];
      n++;
    }
  }
  
#ifdef HAS_GSL
  int k = 0;
  
  for(unsigned int i = 0; i < _nb_trait; i++) {
    _mean[i] = gsl_stats_mean (phe_table[i], 1, pop_size);
    _var[i] = gsl_stats_variance_with_fixed_mean (phe_table[i], 1, pop_size, _mean[i]); 
    for(unsigned int j = i+1; j < _nb_trait; j++) {
      _covar[k++] = gsl_stats_covariance_m (phe_table[i], 1, phe_table[j], 1, pop_size, _mean[i], _mean[j]);
    }
  }
#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif
  
  for(unsigned int i=0; i < _nb_trait; i++)
    delete [] phe_table[i];
  delete [] phe_table;
}
// ----------------------------------------------------------------------------------------
// setStatsEigen
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStatsEigen ( )
{  
  double **phe_table, *phe;
  Patch* current_patch;
  unsigned int pop_size = _pop->size(ADULTS);
  
  phe_table = new double* [_nb_trait];
  for(unsigned int j = 0; j < _nb_trait; j++)
    phe_table[j] = new double [ pop_size ];
  
  
  for(unsigned int i = 0, n = 0; i < _pop->getPatchNbr(); i++) {
    
    current_patch = _pop->getPatch(i);
    
    for(unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
      phe = (double*)current_patch->get(MAL, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      for(unsigned int k = 0; k < _nb_trait; k++)
        phe_table[k][n] = phe[k];
      n++;
    }
    
    for(unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
      phe = (double*)current_patch->get(FEM, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      for(unsigned int k=0; k < _nb_trait; k++)
        phe_table[k][n] = phe[k];
      n++;
    }
  }
  
#ifdef HAS_GSL
  int k = 0;
  
  for(unsigned int i = 0; i < _nb_trait; i++) {
    _mean[i] = gsl_stats_mean (phe_table[i], 1, pop_size);
    _var[i] = gsl_stats_variance_with_fixed_mean (phe_table[i], 1, pop_size, _mean[i]); 
    gsl_matrix_set(_G, i, i, _var[i]);
    for(unsigned int j = i+1; j < _nb_trait; j++) {
      _covar[k] = gsl_stats_covariance_m (phe_table[i], 1, phe_table[j], 1, pop_size, _mean[i], _mean[j]);
      gsl_matrix_set(_G,i,j,_covar[k]);
      gsl_matrix_set(_G,j,i,_covar[k]);
      k++;
    }
  }
  
  gsl_eigen_symmv (_G, _eval, _evec, _ws);
  
  gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);
  
  for(unsigned int i = 0; i < _nb_trait; i++){
    _eigval[i] = gsl_vector_get (_eval, i);
    //store only the first eigenvector:
    _eigvect[i] = gsl_matrix_get (_evec, i, 0);
  }
  
#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif
  
  for(unsigned int i=0; i < _nb_trait; i++)
    delete [] phe_table[i];
  delete [] phe_table;
}
// ----------------------------------------------------------------------------------------
// setStats
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStatsPerPatch ( )
{  
  double **phe_table, *phe;
  Patch* current_patch;
  unsigned int patchNbr = _pop->getPatchNbr();

#ifdef HAS_GSL
  
//  gsl_matrix *m = gsl_matrix_alloc(_nb_trait, _nb_trait);
//  gsl_vector *eval = gsl_vector_alloc (_nb_trait);
//  gsl_matrix *evec = gsl_matrix_alloc (_nb_trait, _nb_trait);
//  gsl_eigen_symmv_workspace * w = gsl_eigen_symmv_alloc (_nb_trait);
  
  unsigned int c=0, n=0, m=0, e=0;

  phe_table = new double * [_nb_trait];
  
  for(unsigned int i = 0; i < patchNbr; i++) {
    
    current_patch = _pop->getPatch(i);
    
    for(unsigned int j = 0; j < _nb_trait; j++) 
      phe_table[j] = new double [ _pop->size(ADULTS, i) ];
      
    n = 0;
    for(unsigned int j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
      
      phe = (double*)current_patch->get(MAL, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      
      for(unsigned int k = 0; k < _nb_trait; k++) phe_table[k][n] = phe[k];

      n++;
    }
    
    for(unsigned int j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
      
      phe = (double*)current_patch->get(FEM, ADLTx, j)->getTraitValue( _SHLinkedTraitIndex );
      
      for(unsigned int k = 0; k < _nb_trait; k++) phe_table[k][n] = phe[k];
      
      n++;
    }

    for(unsigned int j = 0; j < _nb_trait; j++) {
            
      _pmean[m] = gsl_stats_mean (phe_table[j], 1, _pop->size(ADULTS, i));
            
      _pvar[m] = gsl_stats_variance_with_fixed_mean (phe_table[j], 1, 
                                                        _pop->size(ADULTS, i),
                                                     _pmean[m]); 
      gsl_matrix_set(_G, j, j, _pvar[m]);
            
      m++;
    }
      
    for(unsigned int j = 0; j < _nb_trait; j++) {
      for(unsigned int k = j+1; k < _nb_trait; k++) {
        _pcovar[c] = gsl_stats_covariance_m (phe_table[j], 1, phe_table[k], 1, 
                                                _pop->size(ADULTS, i),
                                             _pmean[i*patchNbr + j], _pmean[i*patchNbr + k]);
        gsl_matrix_set(_G, j, k, _pcovar[c]);
        gsl_matrix_set(_G, k, j, _pcovar[c]);
        c++;
      }
    }
    
    gsl_eigen_symmv (_G, _eval, _evec, _ws);
    
    gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);
    
    for(unsigned int j = 0; j < _nb_trait; j++){
      _peigval[e] = gsl_vector_get (_eval, j);
      //store only the first eigenvector:
      _peigvect[e] = gsl_matrix_get (_evec, j, 0);
      e++;
    }
    
    for(unsigned int j = 0; j < _nb_trait; j++) {
      delete [] phe_table[j];
    }
  }
  
  delete [] phe_table;
  
#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif
  
}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTQuantiFH::FHwrite()
{
  std::string filename = get_filename();
  
  std::ofstream FILE (filename.c_str(), ios::out);
  
  if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());
  
  Metapop* pop = get_pop_ptr();
   
  bool print_gene = (_output_option == "genotypes" || _output_option == "genotype");
  bool print_genotype = (_FHLinkedTrait->get_env_var() != 0);
  
  FILE<<"pop ";
  if(print_gene) {
  for(unsigned int k = 0; k < _FHLinkedTrait->get_nb_traits(); k++)
    for(unsigned int l = 0; l < _FHLinkedTrait->get_nb_locus(); l++)
      FILE<<"t"<<k+1<<"l"<<l+1<<"1 "<<"t"<<k+1<<"l"<<l+1<<"2 ";
  }
  
  for(unsigned int k = 0; k < _FHLinkedTrait->get_nb_traits(); k++) {
    FILE<<"P"<<k+1<< " "; 
    if(print_genotype) FILE<<"G"<<k+1<< " ";
  }
  
  FILE<<"age sex home ped isMigrant father mother ID\n";
  
  age_t pop_age = pop->getCurrentAge();
  
  if( (pop_age & OFFSPRG) != 0) print(FILE, OFFSx, print_gene, print_genotype);
  if( (pop_age & ADULTS) != 0) print(FILE, ADLTx, print_gene, print_genotype);
//  else warning("TTQuantiFH::FHwrite:metapop empty or age flag not set, not writing.\n");
  
  FILE.close();
  
}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTQuantiFH::print(ofstream& FH, age_idx Ax, bool print_gene, bool print_genotype)
{
  Metapop* pop = get_pop_ptr();
  int patchNbr = pop->getPatchNbr();
  Patch* current_patch;
  Individual* ind;
  TTQuanti* trait;
  double* Tval;
  double **genes;
  unsigned int loc, nb_trait=_FHLinkedTrait->get_nb_traits(), nb_locus = _FHLinkedTrait->get_nb_locus();
  
  for(int i = 0; i < patchNbr; i++) {
    
    current_patch = pop->getPatch(i);
    
    for(unsigned int j = 0, size = current_patch->size(FEM, Ax); j < size; j++) {
      
      ind = current_patch->get(FEM, Ax, j);
      trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));
      
      FH<<i+1<<" ";
      Tval = (double*)trait->getValue();
      
      if(print_gene){
        genes = (double**)trait->get_sequence();
        
        FH.precision(6);
        
        for(unsigned int k = 0; k < nb_trait; k++) {
          for(unsigned int l = 0; l < nb_locus; l++) {
            loc = l * nb_trait + k;
            
            FH<<genes[0][loc]<<" "<<genes[1][loc]<<" ";
          }
        }
      }
      
      FH.precision(4);
      for(unsigned int k = 0; k < nb_trait; k++) {
        FH<<Tval[k]<<" ";
        if(print_genotype) FH << trait->get_genotype(k) << " ";
      }
      
      FH<<Ax<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
      << (ind->getFather() && ind->getMother() ?
          (ind->getFather()->getHome()!=i) + (ind->getMother()->getHome()!=i) : 0)
      <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
    }
    
    for(unsigned int j = 0, size = current_patch->size(MAL, Ax); j < size; j++) {
      
      ind = current_patch->get(MAL, Ax, j);
      trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));
      
      FH<<i+1<<" ";
      
      Tval = (double*)trait->getValue();
	  
      if(print_gene){
        genes = (double**)trait->get_sequence();
        
        FH.precision(6);
        
        for(unsigned int k = 0; k < nb_trait; k++) {
          for(unsigned int l = 0; l < nb_locus; l++) {
            loc = l * nb_trait + k;
            
            FH<<genes[0][loc]<<" "<<genes[1][loc]<<" ";
          }
        }
	  }
      
      FH.precision(4);
      for(unsigned int k = 0; k < nb_trait; k++) {
        FH<<Tval[k]<<" ";
        if(print_genotype) FH << trait->get_genotype(k) << " ";
      }
      
      FH<<Ax<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
      << (ind->getFather() && ind->getMother() ?
          (ind->getFather()->getHome()!=i) + (ind->getMother()->getHome()!=i) : 0)<<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
    }
  }
}
// ----------------------------------------------------------------------------------------
// FHwrite
// ----------------------------------------------------------------------------------------
void TTQFreqExtractor::FHwrite()
{
  Metapop* pop = get_pop_ptr();
  int patchNbr = pop->getPatchNbr();
  Patch* current_patch;
  Individual* ind;
  double **seq;
  double **val_t1, **val_t2, *dist_t1[2];//, *dist_t2[2];
  unsigned int t1=0, t2=0, bloc, genome_size=_FHLinkedTrait->get_nb_locus(),
    _nb_trait=_FHLinkedTrait->get_nb_traits(), nb_locus = _FHLinkedTrait->get_nb_locus();
  
  std::string filename = get_filename();
  
  std::ofstream FILE (filename.c_str(), ios::out);
  
  if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());
  
  FILE.close();
  
  age_t pop_age = pop->getCurrentAge();
  
  if( (pop_age & ADULTS) != 0) {
    
    unsigned int val_size = pop->size(ADULTS) * _nb_trait * 2;
//    cout<<"allocating the val arrays (size "<<val_size<<")"<<endl;
    val_t1 = new double* [ nb_locus ];
    val_t2 = new double* [ nb_locus ];
    
    for(unsigned int i = 0; i < nb_locus; i++) {
      val_t1[i] = new double [ val_size ];
      val_t2[i] = new double [ val_size ];
    }
//    cout<<"getting the values"<<endl;
    for(int i = 0; i < patchNbr; i++) {
      
      current_patch = pop->getPatch(i);
      
      for(unsigned int j = 0, size = current_patch->size(FEM, ADLTx); j < size; j++) {
        
        ind = current_patch->get(FEM, ADLTx, j);
        
        seq = (double**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
       
        for(unsigned int k = 0; k < nb_locus; ++k) {
          bloc = k * _nb_trait;
          t2 = t1 = bloc * 2;
          val_t1[k][ t1++ ] = seq[0][bloc];
          val_t1[k][ t1++ ] = seq[1][bloc];
          val_t1[k][ t1++ ] = seq[0][bloc + genome_size];
          val_t1[k][ t1 ] = seq[1][bloc + genome_size];
          bloc++;
          val_t2[k][ t2++ ] = seq[0][bloc];
          val_t2[k][ t2++ ] = seq[1][bloc];
          val_t2[k][ t2++ ] = seq[0][bloc + genome_size];
          val_t2[k][ t2 ] = seq[1][bloc + genome_size];
        }
        
      }
      
      for(unsigned int j = 0, size = current_patch->size(MAL, ADLTx); j < size; j++) {
        ind = current_patch->get(MAL, ADLTx, j);
        seq = (double**)ind->getTrait(_FHLinkedTraitIndex)->get_sequence();
        
        for(unsigned int k = 0; k < nb_locus; ++k) {
          bloc = k * _nb_trait;
          t2 = t1 = bloc * 2;
          val_t1[k][ t1++ ] = seq[0][bloc];
          val_t1[k][ t1++ ] = seq[1][bloc];
          val_t1[k][ t1++ ] = seq[0][bloc + genome_size];
          val_t1[k][ t1 ] = seq[1][bloc + genome_size];
          bloc++;
          val_t2[k][ t2++ ] = seq[0][bloc];
          val_t2[k][ t2++ ] = seq[1][bloc];
          val_t2[k][ t2++ ] = seq[0][bloc + genome_size];
          val_t2[k][ t2 ] = seq[1][bloc + genome_size];
        }
      }
    }//end for patchNbr
    //dump the values to a text file
    filename += "tot";
    
    FILE.open(filename.c_str(), ios::out);
    
    if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());
    
    for(unsigned int j = 0; j < nb_locus; j++)
      FILE<<"t1.l"<<j+1<<" ";
    for(unsigned int j = 0; j < nb_locus; j++)
      FILE<<"t2.l"<<j+1<<" ";
      
    FILE<<endl;
    
    for(unsigned int i = 0; i < val_size; i++) {
      
      for(unsigned int j = 0; j < nb_locus; j++)
        FILE<<val_t1[j][i]<<" ";
      
      for(unsigned int j = 0; j < nb_locus; j++)
        FILE<<val_t2[j][i]<<" ";
      
      FILE<<endl;
    }
    FILE.close();
      
    //find min and max:
    double min1=0, max1=0, range1, min2=0, max2=0, range2;
//    cout<<"find the bounds"<<endl;
    for(unsigned int i = 0; i < nb_locus; i++) 
      for(unsigned int j = 0; j < val_size; i++) {
      min1 = (min1 < val_t1[i][j] ? min1 : val_t1[i][j]);
      max1 = (max1 > val_t1[i][j] ? max1 : val_t1[i][j]);
      min2 = (min2 < val_t2[i][j] ? min2 : val_t2[i][j]);
      max2 = (max2 > val_t2[i][j] ? max2 : val_t2[i][j]);
    }
    
    range1 = max1 - min1;
    range2 = max2 - min2;
    
//    cout<<"trait1: max "<<max1<<" min "<<min1<<" range "<<range1<<endl;
//    cout<<"trait2: max "<<max2<<" min "<<min2<<" range "<<range2<<endl;
    max1 = (max1 > max2 ? max1 : max2);
    min1 = (min1 < min2 ? min1 : min2);
    range1 = max1 - min1;
//    cout<<"total: max "<<max1<<" min "<<min1<<" range "<<range1<<endl;
    
    unsigned int dist_size1 = (unsigned int)ceil(range1 / _granularity);
//    cout<<"allocating the dist array size "<<dist_size1<<endl;
    dist_t1[0] = new double [dist_size1];
    dist_t1[1] = new double [dist_size1];
    
    for(unsigned int i = 0; i < dist_size1; ++i) 
      dist_t1[0][i] = dist_t1[1][i] = 0;

//    unsigned int dist_size2 = (unsigned int)ceil(range1 / _granularity);
//    cout<<"allocating the dist array size "<<dist_size<<endl;
//    dist_t2[0] = new double [dist_size2];
//    dist_t2[1] = new double [dist_size2];    
//    
//    for(unsigned int i = 0; i < dist_size2; ++i) 
//      dist_t2[0] = dist_t2[1] = 0;
    
    for(unsigned int i = 0; i < nb_locus; i++)
      for(unsigned int j = 0; j < val_size; j++) {
      val_t1[i][j] -= min1;
      dist_t1[1][ (unsigned int)floor(val_t1[i][j] / _granularity) ]++;
      
      val_t2[i][j] -= min1;
      dist_t1[1][ (unsigned int)floor(val_t2[i][j] / _granularity) ]++;
    }
    
    min1 += _granularity/2.0;
//    min2 += _granularity/2.0;
    filename = get_filename();
    
    FILE.open(filename.c_str(), ios::out);
    
    if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());
    
    FILE<<"val freq"<<endl;

    val_size *= 2 * nb_locus;
    for(unsigned int i = 0; i < dist_size1; ++i) {
      dist_t1[1][i] /= val_size;
      dist_t1[0][i] = min1 + i * _granularity;
      FILE<<dist_t1[0][i]<<" "<<dist_t1[1][i]<<endl;
    }
    
    FILE.close();
    
//    cout<<"trait2 distribution:"<<endl;
//    for(unsigned int i = 0; i < dist_size2; ++i) {
//      dist_t2[1][i] /= val_size;
//      dist_t2[0][i] = min2 + i * _granularity;
//      cout<<dist_t2[0][i]<<"\t"<<dist_t2[1][i]<<endl;
//    }
    
    for(unsigned int i = 0; i < nb_locus; i++){
      delete [] val_t1[i];
      delete [] val_t2[i];
    }
    
    delete [] val_t1;
    delete [] val_t2;
      
  } else
    warning("TTQuantiFH::FHwrite:metapop empty or age flag not set, not writing.\n");
}
