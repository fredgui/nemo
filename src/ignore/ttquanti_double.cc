/** $Id: ttquanti_double.cc,v 1.4 2014-01-24 10:53:00 fred Exp $
 *
 *  @file ttquanti_double.cc
 *  Nemo2
 *
 *   Copyright (C) 2011 Frederic Guillaume
 *   frederic.guillaume@env.ethz.ch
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
 *  created on @date 17.08.2011
 * 
 *  @author fred
 */

#include <sstream>
#include <fstream>
#include <string.h>
#include <cmath>
#include <algorithm>
#include "ttquanti_double.h"
#include "filehandler.h"
#include "output.h"
#include "Uniform.h"
#include "datatable.h"
#include "tstring.h"
#ifdef HAS_GSL
#include <gsl/gsl_statistics_double.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_eigen.h>
#endif

unsigned int *TProtoQuanti::_recLociPositionTable = 0;
unsigned char *TProtoQuanti::_recomb_positions = 0;
void store_trait_values (Patch* patch, unsigned int patchID, unsigned int size, unsigned int *cntr,
                         sex_t SEX, age_idx AGE, DataTable<double> *ptable, DataTable<double> *gtable,
                         unsigned int nTrait, unsigned int TraitIndex);
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TProtoQuanti ********

// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti() :
_nb_locus(0),_nb_traits(0),_seq_length(0),_mutation_matrix(0),_gsl_mutation_matrix(0),
_evect(0),_eval(0),_effects_multivar(0),_ws(0),_genomic_mutation_rate(0),
_mutation_correlation(0),_mutation_sigma(0),_init_value(0),_doInitMutation(1),_recomb_map(0),
_recomb_rate(0),_totRecombEventsMean(0),_nb_chromosome(1),_chrsmFirstLocusPosition(0),
_nbLociPerChrsm(0),_superChrsmLength(0),_eVariance(0),_mutation_func_ptr(0),_stats(0),_writer(0)
{
  set_paramset("quantitative_trait", false, this);
  
  add_parameter("quanti_traits",INT,true,true,1,2);
  add_parameter("quanti_loci",INT,true,false,0,0);
  add_parameter("quanti_allele_model",STR,false,false,0,0);
  add_parameter("quanti_allele_value",DBL,false,false,0,0);
  add_parameter("quanti_init_value",MAT,false,false,0,0);
  add_parameter("quanti_init_model",INT,false,true,0,1);
  add_parameter("quanti_environmental_variance",DBL,false,false,0,0);
  
  add_parameter("quanti_mutation_rate",DBL,true,true,0,1);
  add_parameter("quanti_mutation_variance",DBL,false,false,0,0);
  add_parameter("quanti_mutation_correlation",DBL,false,true,-1,1);
  add_parameter("quanti_mutation_matrix",MAT,false,false,0,0);
  
  add_parameter("quanti_recombination_rate",DBL,false,true,0,0.5);
  add_parameter("quanti_recombination_map",MAT,false,false,0,0);
  add_parameter("quanti_recombination_random_map",MAT,false,false,0,0);
  add_parameter("quanti_recombination_map_resolution",DBL,false,true,0,1);
  
  add_parameter("quanti_output",STR,false,false,0,0);
  add_parameter("quanti_logtime",INT,false,false,0,0);
  add_parameter("quanti_dir",STR,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti(const TProtoQuanti& T) : 
_nb_locus(T._nb_locus),_nb_traits(T._nb_traits),_seq_length(T._seq_length),
_mutation_matrix(0),_gsl_mutation_matrix(0),_evect(0),_eval(0),_effects_multivar(0),_ws(0),
_genomic_mutation_rate(T._genomic_mutation_rate),_mutation_correlation(T._mutation_correlation),
_mutation_sigma(0),_init_value(0),_doInitMutation(1),_recomb_map(0),_recomb_rate(0),
_totRecombEventsMean(0),_nb_chromosome(1),_chrsmFirstLocusPosition(0),_nbLociPerChrsm(0),
_superChrsmLength(0),_eVariance(0),_mutation_func_ptr(0),_stats(0),_writer(0)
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
    _eVariance = sqrt(get_parameter_value("quanti_environmental_variance"));//store sigma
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
  
  
  if(get_parameter("quanti_init_model")->isSet()) {
    
     _doInitMutation = (bool)get_parameter_value("quanti_init_model");
    
  } else {
    _doInitMutation = 1;
  }

  
  //---------------------------------------------------------------------------------------
  if( !setMutationParameters() ) return false;
  
  if( !setRecombinationMap() ) return false;
  //---------------------------------------------------------------------------------------
  
  if(_nb_traits == 1) {
    
    if (_allele_model == 1) {
      _mutation_func_ptr = &TProtoQuanti::getMutationEffectUnivariateDiallelic;
    } else {
      _mutation_func_ptr = &TProtoQuanti::getMutationEffectUnivariateGaussian;
    }
    
  } else if (_nb_traits == 2) {
    
    if (_allele_model == 1) {
      _mutation_func_ptr = &TProtoQuanti::getMutationEffectBivariateDiallelic;
    } else {
      _mutation_func_ptr = &TProtoQuanti::getMutationEffectBivariateGaussian;
    }
  }
  
  return true; 
}
// ----------------------------------------------------------------------------------------
// setMutationParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setMutationParameters ()
{  
  _genomic_mutation_rate = get_parameter_value("quanti_mutation_rate") * 2 * _nb_locus;  

  if(get_parameter("quanti_mutation_correlation")->isSet())
    _mutation_correlation = get_parameter_value("quanti_mutation_correlation");
  else
    _mutation_correlation = 0;
  
  reset_mutation_pointers();
  
  //checking allelic model
  if (get_parameter("quanti_allele_model")->isSet()) {
    
    string model = get_parameter("quanti_allele_model")->getArg();
    
    if (model == "diallelic") {
      
      _allele_model = 1;
      
      return setDiallelicMutationModel ();
            
    } else if (model == "continuous") {
      
      _allele_model = 2;
      
      return setContinuousMutationModel ();
      
    } else {
      error("\"quanti_allele_model\" has options \"diallelic\" or \"continuous\" only. \n");
      return false;
    }
    
  } 
  else {
    _allele_model = 2;
    return setContinuousMutationModel ();
  }
    
  return true;
}
//---------------------------------------------------------------------------------------------
// setDiallelicMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setDiallelicMutationModel ()
{
  if (!get_parameter("quanti_allele_value")->isSet()) {
    error("in \"quanti\" trait, \"quanti_allele_value\" is not set for the diallelic model.\n");
    return false;
  } else {
    _allele_value[1] = get_parameter_value("quanti_allele_value");
    _allele_value[0] = -_allele_value[1];
  }
  return true;
}
//---------------------------------------------------------------------------------------------
// setContinuousMutationModel
//---------------------------------------------------------------------------------------------
bool TProtoQuanti::setContinuousMutationModel ()
{
  unsigned int dims[2];
  //setting the mutation variance-covariance matrix  
  if(get_parameter("quanti_mutation_variance")->isSet()) {
    
    if(get_parameter("quanti_mutation_matrix")->isSet()) {
      
      warning("both \"quanti_mutation_variance\" and \"quanti_mutation_matrix\" are set, using the matrix only!\n");
      
    } else {
      
      _mutation_sigma = new double [_nb_traits];
      
      double sigma = sqrt( get_parameter_value("quanti_mutation_variance") );
      
      for(unsigned int i = 0; i < _nb_traits; i++)
        _mutation_sigma[i] = sigma;
      
      if(_nb_traits > 1) {
        
        //setting the mutation matrix
        _mutation_matrix = new TMatrix();
        
        _gsl_mutation_matrix = gsl_matrix_alloc(_nb_traits, _nb_traits);
        
        double covar, var = get_parameter_value("quanti_mutation_variance");

        covar = _mutation_correlation * var;
        
        for(unsigned int i = 0; i < _nb_traits; i++)
          gsl_matrix_set(_gsl_mutation_matrix, i, i, var);
        
        for(unsigned int i = 0; i < _nb_traits - 1; i++)  {
          for(unsigned int j = i + 1 ; j < _nb_traits; j++) {
            gsl_matrix_set(_gsl_mutation_matrix, i, j, covar);
            gsl_matrix_set(_gsl_mutation_matrix, j, i, covar);
          }
        }
        _mutation_matrix->set_from_gsl_matrix(_gsl_mutation_matrix);
      }
    }
  }
  
  if(get_parameter("quanti_mutation_matrix")->isSet()) {
    
    _mutation_matrix = new TMatrix();
    
    get_parameter("quanti_mutation_matrix")->getMatrix(_mutation_matrix);
    
    _mutation_matrix->get_dims(&dims[0]);
    
    if( dims[0] != _nb_traits || dims[1] != _nb_traits) {
      error("\"quanti_mutation_matrix\" must be a square matrix of size = \"quanti_traits\" x \"quanti_traits\"\n");
      return false;
    }
    
    _gsl_mutation_matrix = gsl_matrix_alloc(dims[0], dims[1]);
    
    _mutation_matrix->get_gsl_matrix(_gsl_mutation_matrix);
    
    _mutation_sigma = new double [_nb_traits];
    
    for(unsigned int i = 0; i < _nb_traits; i++) 
      _mutation_sigma[i] = sqrt(_mutation_matrix->get(i, i));
    
  }
  else if(!get_parameter("quanti_mutation_variance")->isSet()) {
    error("\"quanti_mutation_matrix\" or \"quanti_mutation_variance\" must be specified!\n");
    return false;
  }
  //some more initializations for the multivariate case:
  if(_mutation_matrix) {
    
    _evect = gsl_matrix_alloc(_nb_traits, _nb_traits);
    _eval = gsl_vector_alloc(_nb_traits);
    
    set_mutation_matrix_decomposition();
    
    if(_nb_traits == 2)
      _mutation_correlation = _mutation_matrix->get(0,1) / sqrt(_mutation_matrix->get(0,0)*_mutation_matrix->get(1,1));
    
#ifdef _DEBUG_
    message("-- Mutation matrix:\n");
    _mutation_matrix->show_up();
    message("-- MMatrix decomposition:\n");
    for(unsigned int i = 0; i < _nb_traits; i++)
      cout<<gsl_vector_get(_eval,i)<<" ";
    cout<<endl;
    if(_nb_traits == 2) message("-- mutation correlation: %f\n",_mutation_correlation);
#endif
  }
  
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
  
  //RANDOM MAP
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
      std::sort(vec_first, vec_last);
      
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
  //NON-RANDOM MAP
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
  double eval;
  //take square root of eigenvalues, will be used in Gaussian as stdev
  for(unsigned int i = 0; i < _nb_traits; i++) {
    eval = gsl_vector_get(_eval,i);
    eval = (eval < 0.000001 ? 0 : eval);
    gsl_vector_set( _eval, i, sqrt(eval) );
  }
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
// getMutationEffectUnivariateDiallelic
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectUnivariateDiallelic   ()
{
  _effects_bivar[0] = _allele_value[ RAND::RandBool() ];
  return &_effects_bivar[0];
}
// ----------------------------------------------------------------------------------------
// getMutationEffectBivariateDiallelic
// ----------------------------------------------------------------------------------------
double* TProtoQuanti::getMutationEffectBivariateDiallelic   ()
{
  bool pos = RAND::RandBool();
  _effects_bivar[0] = _allele_value[pos];
  _effects_bivar[1] = _allele_value[ (RAND::Uniform() < _mutation_correlation ? 
                               pos : RAND::RandBool()) ];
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
void TProtoQuanti::recombine ()
{
  unsigned int nbRec;
  
  memset(_recomb_positions, 0, _nb_locus);
  
  //create mother's gamete:
  nbRec = (unsigned int)RAND::Poisson( _totRecombEventsMean );
  if(nbRec > _nb_locus - 1) nbRec =  _nb_locus - 1; 
  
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
  kid->set_init_value(_init_value, _doInitMutation);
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
  unsigned int pos;
  
  for(unsigned int i = 0; i < _nb_locus; i++) {
    pos = i * _nb_traits;
    for(unsigned int j = 0; j < _nb_traits; j++) {
      sequence[0][pos] = _init_value[j]; 
      sequence[1][pos] = _init_value[j]; 
      pos++;
    }
  }
  
  if(_doInitMutation) {

    double *mut1, *mut2;

    for(unsigned int i = 0; i < _nb_locus; i++) {
      pos = i * _nb_traits;
      mut1 = (_myProto->*_getMutationValues)();
      mut2 = (_myProto->*_getMutationValues)();
      for(unsigned int j = 0; j < _nb_traits; j++) {
        sequence[0][pos] += mut1[j]; 
        sequence[1][pos] += mut2[j]; 
        pos++;
      }
    }
  }
  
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
inline void TTQuanti::mutate ()
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all, pos;
  double *effects;
  
  while(NbMut != 0) {
    mut_locus = RAND::Uniform(_nb_locus);
    //    cout<<"TTQuanti::mutate:: new mutation at <"<<mut_locus<<">"<<flush;
    effects = (_myProto->*_getMutationValues)();
    //    cout<<", new effects "<<effects[0]<<" "<<effects[1]<<flush;
    mut_all = RAND::RandBool();
    //    message(" at all %i\n",mut_all);
    pos = mut_locus*_nb_traits;
    for(unsigned int i = 0; i < _nb_traits; i++)
      sequence[mut_all][pos + i] += effects[i];
    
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
//  if(_Va != NULL) delete [] _Va;
//  if(_Vb != NULL) delete [] _Vb;
//  if(_Vp != NULL) delete [] _Vp;
//  if(_Qst != NULL) delete [] _Qst;
//  if(_mean != NULL) delete [] _mean;
//  if(_covar != NULL) delete [] _covar;
//  if(_eigval != NULL) delete [] _eigval;
//  if(_eigvect != NULL) delete [] _eigvect;
  
  for (unsigned int i = 0; i < 2; i++) {
    if(_pVa[i] != NULL) delete [] _pVa[i];
    if(_pVp[i] != NULL) delete [] _pVp[i];
    if(_pmeanP[i] != NULL) delete [] _pmeanP[i];
    if(_pmeanG[i] != NULL) delete [] _pmeanG[i];
    if(_peigval[i] != NULL) delete []  _peigval[i];
    if(_peigvect[i] != NULL) delete []  _peigvect[i];
  }
  
  if(_pcovar != NULL) delete [] _pcovar;
  if(_peigvect[2] != NULL) delete []  _peigvect[2];
  if(_peigvect[3] != NULL) delete []  _peigvect[3];
    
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
  _eVar = (_SHLinkedTrait->get_env_var() != 0);
  
  static unsigned int patchNbr = _pop->getPatchNbr();
  
  resetPtrs(patchNbr);
  
  patchNbr = _pop->getPatchNbr();
  
  _G = gsl_matrix_alloc(2, 2);
  _eval = gsl_vector_alloc (2);
  _evec = gsl_matrix_alloc (2, 2);
  _ws = gsl_eigen_symmv_alloc (2);
    
  for (unsigned int i = 0; i < 2; i++) {
    _pVa[i] = new double [patchNbr];
    _pVp[i] = new double [patchNbr];
    _pmeanP[i] = new double [patchNbr];
    _pmeanG[i] = new double [patchNbr];
    _peigval[i] = new double [patchNbr];
    _peigvect[i] = new double [patchNbr];
  }
  _pcovar = new double [patchNbr];
  _peigvect[2] = new double [patchNbr];
  _peigvect[3] = new double [patchNbr];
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
  age_t AGE;
  
  if (age_tag.size() != 0 && age_tag.size() != string::npos) {
    if (age_tag == "adlt") AGE = ADULTS;
    else if (age_tag == "off") AGE = OFFSPRG;
    else AGE = ALL;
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
  
  //Va
  for(unsigned int i = 0; i < _nb_trait; i++) {
    t1 = tstring::int2str(i+1);
    add("", name + t1 +".Va",AGE,i,0,0,&TTQuantiSH::getVa,0,0);
  }
  
  //Vb
  for(unsigned int i = 0; i < _nb_trait; i++) {
    t1 = tstring::int2str(i+1);
    add("", name + t1 +".Vb",AGE,i,0,0,&TTQuantiSH::getVb,0,0);
  }
  
  //Vp
  if(_eVar) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      t1 = tstring::int2str(i+1);
      add("", name + t1 +".Vp",AGE,i,0,0,&TTQuantiSH::getVp,0,0);
    }
  }
  //Qst
  for(unsigned int i = 0; i < _nb_trait; i++) {
    t1 = tstring::int2str(i+1);
    add("", name + t1 +".Qst",AGE,i,0,0,&TTQuantiSH::getQst,0,0);
  }
  
  if (_nb_trait > 1) 
    add("", name + "12.cov",AGE,0,0,&TTQuantiSH::getCovar,0,0,0);
  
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
  
  add("", suffix + "q.eval1",AGE,0,0,0,&TTQuantiSH::getEigenValue, 0, setter);
  add("", suffix + "q.eval2",AGE,1,0,0,&TTQuantiSH::getEigenValue, 0, 0);
  add("", suffix + "q.evect11",AGE,0,0,0,0,&TTQuantiSH::getEigenVectorElt,0);
  add("", suffix + "q.evect12",AGE,0,1,0,0,&TTQuantiSH::getEigenVectorElt,0);
  add("", suffix + "q.evect21",AGE,1,0,0,0,&TTQuantiSH::getEigenVectorElt,0);
  add("", suffix + "q.evect22",AGE,1,1,0,0,&TTQuantiSH::getEigenVectorElt,0);
  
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
  addEigenPerPatch(AGE);
   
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

  add("Mean phenotype of trait 1 in patch 1", suffix + "p1.q1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getMeanPhenotPerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; p++) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      if(p == 0 && i == 0) continue;
      name = "Mean phenotype of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
      t1 = ".q" + tstring::int2str(i+1);
      patch = "p" + tstring::int2str(p+1);
      add(name, suffix + patch + t1, AGE, i, p, 0, 0, &TTQuantiSH::getMeanPhenotPerPatch, 0);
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
                                        &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);

  add("Genetic variance of trait 1 in patch 1", suffix + "p1.q1.Va",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getVaPerPatch, setter);
  
  for(unsigned int p = 0; p < patchNbr; p++) {
    for(unsigned int i = 0; i < _nb_trait; i++) {
      if(p == 0 && i == 0) continue;
      name = "Genetic variance of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
      t1 = ".q" + tstring::int2str(i+1);
      patch = "p" + tstring::int2str(p+1);
      add(name, suffix + patch + t1 + ".Va", AGE, i, p, 0, 0, &TTQuantiSH::getVaPerPatch, 0);
    }
  }
  
  if(_eVar) {
    for(unsigned int p = 0; p < patchNbr; p++) {
      for(unsigned int i = 0; i < _nb_trait; i++) {
        name = "Phenotypic variance of trait " + tstring::int2str(i+1) + " in patch " + tstring::int2str(p+1);
        t1 = ".q" + tstring::int2str(i+1);
        patch = "p" + tstring::int2str(p+1);
        add(name, suffix + patch + t1 + ".Vp", AGE, i, p, 0, 0, &TTQuantiSH::getVpPerPatch, 0);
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
    warning("not recording traits covariance with only one \"quanti\" trait!\n");
    return;
  }
  
  if (AGE == ALL) {
    addCovarPerPatch(ADULTS);
    addCovarPerPatch(OFFSPRG);
    return;
  }
  
  string suffix = (AGE == ADULTS ? "adlt.":"off.");
  string patch;
  string t1;
  unsigned int patchNbr = _pop->getPatchNbr();
  
  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
                                        &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);
  
  add("Genetic covariance of trait 1 and trait 2 in patch 1", suffix + "p1.q12.cov",  AGE, 0, 0, 0,
      &TTQuantiSH::getCovarPerPatch, 0, setter);
  
  for(unsigned int p = 1; p < patchNbr; p++) {
        patch = "p" + tstring::int2str(p+1);
        add("", suffix + patch + ".q12.cov",  AGE, p, 0, 0, &TTQuantiSH::getCovarPerPatch, 0, 0);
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
  string t1;
  
  void (TTQuantiSH::* setter) (void) = (AGE == ADULTS ?
                                        &TTQuantiSH::setAdultStats : &TTQuantiSH::setOffsprgStats);
  
  
  add("First G-matrix eigenvalue in patch 1", suffix + "p1.q.eval1",  AGE, 0, 0, 0, 0,
      &TTQuantiSH::getEigenValuePerPatch, setter);

  for(unsigned int p = 0; p < patchNbr; p++) {
    patch = "p" + tstring::int2str(p+1);
    if(p!=0) add("", suffix + patch + ".q.eval1",  AGE, 0, p, 0, 0, &TTQuantiSH::getEigenValuePerPatch,0);
    add("", suffix + patch + ".q.eval2",  AGE, 1, p, 0, 0, &TTQuantiSH::getEigenValuePerPatch,0);
  }
  
  for(unsigned int p = 0; p < patchNbr; p++) {
    patch = "p" + tstring::int2str(p+1);
    add("", suffix + patch + ".q.evect11",  AGE, 0, p, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
    add("", suffix + patch + ".q.evect12",  AGE, 1, p, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
    add("", suffix + patch + ".q.evect21",  AGE, 2, p, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
    add("", suffix + patch + ".q.evect22",  AGE, 3, p, 0, 0, &TTQuantiSH::getEigenVectorEltPerPatch,0);
  }
  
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
    store_trait_values(patch, i, patch->size(MAL, age), &n, MAL, age, &_phenoTable, &_genoTable,
                       _nb_trait, _SHLinkedTraitIndex);
    
    store_trait_values(patch, i, patch->size(FEM, age), &n, FEM, age, &_phenoTable, &_genoTable,
                       _nb_trait, _SHLinkedTraitIndex);
        
    if (n != _phenoTable.size(0,i)) {
      fatal("problem while recording quanti trait values; size counter doesn't match table size.\n");
    }
  }
}
// ----------------------------------------------------------------------------------------
// store_trait_values
// ----------------------------------------------------------------------------------------
void store_trait_values (Patch* patch, unsigned int patchID, unsigned int size, unsigned int *cntr,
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
      gtable->set( k, patchID, (*cntr), trait->get_genotype(k));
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
  unsigned int nb_patch = _pop->getPatchNbr();
  unsigned int patch_size, t;
  double *phenot1, *genot1, *phenot2, *genot2;

  setDataTables(AGE);
  
#ifdef HAS_GSL
  
  //within deme stats:
  for(unsigned int j = 0; j < nb_patch; j++) { 
    
    patch_size = _pop->size(AGE, j);
    
    t=0;
    phenot1 = _phenoTable.getClassWithinGroup(t,j);
    genot1  = _genoTable.getClassWithinGroup(t,j);
    _pmeanP[t][j] = gsl_stats_mean (phenot1, 1, patch_size );
    _pmeanG[t][j] = gsl_stats_mean (genot1, 1, patch_size );
    _pVp[t][j] = gsl_stats_variance_with_fixed_mean (phenot1, 1, patch_size, _pmeanP[t][j]); 
    _pVa[t][j] = gsl_stats_variance_with_fixed_mean (genot1, 1, patch_size, _pmeanG[t][j]); 
    
    if(_nb_trait > 1) { 
      
      t=1;
      phenot2 = _phenoTable.getClassWithinGroup(t,j);
      genot2  = _genoTable.getClassWithinGroup(t,j);
      _pmeanP[t][j] = gsl_stats_mean (phenot2, 1, patch_size );
      _pmeanG[t][j] = gsl_stats_mean (genot2, 1, patch_size );
      _pVp[t][j] = gsl_stats_variance_with_fixed_mean (phenot2, 1, patch_size, _pmeanP[t][j]); 
      _pVa[t][j] = gsl_stats_variance_with_fixed_mean (genot2, 1, patch_size, _pmeanG[t][j]); 
      
      _pcovar[j] = gsl_stats_covariance_m (genot1, 1, genot2, 1, patch_size,
                                           _pmeanG[0][j], _pmeanG[1][j]);

      gsl_matrix_set(_G, 0, 0, _pVa[0][j]);
      gsl_matrix_set(_G, 1, 1, _pVa[1][j]);
      gsl_matrix_set(_G, 0, 1, _pcovar[j]);
      gsl_matrix_set(_G, 1, 0, _pcovar[j]);
      
      gsl_eigen_symmv (_G, _eval, _evec, _ws);
      gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);
      
      _peigval[0][j] = gsl_vector_get (_eval, 0);
      _peigval[1][j] = gsl_vector_get (_eval, 1);
      _peigvect[0][j] = gsl_matrix_get (_evec, 0, 0);
      _peigvect[1][j] = gsl_matrix_get (_evec, 1, 0);
      _peigvect[2][j] = gsl_matrix_get (_evec, 0, 1);
      _peigvect[3][j] = gsl_matrix_get (_evec, 1, 1);
      
    }
    
  }
  
  //among demes stats:
  t=0;
  phenot1 = _phenoTable.getGroup(t);
  genot1  = _genoTable.getGroup(t);
  _meanP[t] = gsl_stats_mean (phenot1, 1, pop_size );
  _meanG[t] = gsl_stats_mean (genot1, 1, pop_size );
  
  _Vp[t] = gsl_stats_mean (_pVp[t], 1, nb_patch);
  _Va[t] = gsl_stats_mean (_pVa[t], 1, nb_patch);
  
  double meanGamong1 = gsl_stats_mean (_pmeanG[t], 1, nb_patch);
  _Vb[t] = gsl_stats_variance_with_fixed_mean (_pmeanG[t], 1, nb_patch,  meanGamong1);
  
  if(_nb_trait > 1) { 
    
    t=1;
    phenot2 = _phenoTable.getGroup(t);
    genot2  = _genoTable.getGroup(t);
    _meanP[t] = gsl_stats_mean (phenot2, 1, pop_size );
    _meanG[t] = gsl_stats_mean (genot2, 1, pop_size );

    _Vp[t] = gsl_stats_mean (_pVp[t], 1, nb_patch);
    _Va[t] = gsl_stats_mean (_pVa[t], 1, nb_patch);
    
    double meanGamong2 = gsl_stats_mean (_pmeanG[t], 1, nb_patch);
    _Vb[t] = gsl_stats_variance_with_fixed_mean (_pmeanG[t], 1, nb_patch, meanGamong2);
    _covar = gsl_stats_covariance_m (_pmeanG[0], 1, _pmeanG[1], 1, nb_patch, meanGamong1, meanGamong2);

    gsl_matrix_set(_G, 0, 0, _Vb[0]);
    gsl_matrix_set(_G, 1, 1, _Vb[1]);
    gsl_matrix_set(_G, 0, 1, _covar);
    gsl_matrix_set(_G, 1, 0, _covar);
    
    gsl_eigen_symmv (_G, _eval, _evec, _ws);
    gsl_eigen_symmv_sort (_eval, _evec, GSL_EIGEN_SORT_VAL_DESC);
    
    _eigval[0] = gsl_vector_get (_eval, 0);
    _eigval[1] = gsl_vector_get (_eval, 1);
    _eigvect[0][0] = gsl_matrix_get (_evec, 0, 0);
    _eigvect[1][0] = gsl_matrix_get (_evec, 1, 0);
    _eigvect[0][1] = gsl_matrix_get (_evec, 0, 1);
    _eigvect[1][1] = gsl_matrix_get (_evec, 1, 1);

  }
  
#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif
  
  _table_set_age = AGE;
  _table_set_gen = _pop->getCurrentGeneration();  
  _table_set_repl = _pop->getCurrentReplicate();
  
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

