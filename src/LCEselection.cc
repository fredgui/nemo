/**
*
*  @file LCEselection.cc
*  Nemo2
*
*   Copyright (C) 2006-2026 The Authors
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
*  created on @date 09.10.2007
*
*  @author fred
*/

#include <sstream>
#include <iostream>
#include "LCEselection.h"
#include "Uniform.h"
#include "utils.h"
#include "tstring.h"
#include "simenv.h"
#include "filehandler.h"

// ----------------------------------------------------------------------------------------

//                             LCE_Selection_base

// ----------------------------------------------------------------------------------------
// LCE_Selection_base::LCE_Selection_base
// ----------------------------------------------------------------------------------------
LCE_Selection_base::LCE_Selection_base ( ) : LifeCycleEvent("viability_selection", ""),
_selection_matrix(0),
_gsl_selection_matrix(0),
_diffs(0),
_res1(0),
_selectTraitDimension(1),
_do_change_local_opt(0),
_rate_of_change_is_std(0),
_set_std_rate_at_generation(0),
_std_rate_reference_patch(0),
_linearSelTraitIndex(0),
_linearSelAgeClass(OFFSx),
_truncation_upper(true),
_letheq(0),
_base_fitness(1),
_mean_fitness(0),
_max_fitness(0),
_scaling_factor(1),
_is_local(0),
_is_absolute(1),
_eVariance(0),
_getRawFitness(0),
_getFitness(0),
_setScalingFactor(0),
_setNewLocalOptima(0),
_stater(0),
_writer(0)
{ 
  // mandatory parameter (no default):
  add_parameter("selection_trait", STR, true, false, 0, 0); //no updaters here, to keep it safe...
  
  ParamUpdater< LCE_Selection_base > * updater = 
    new ParamUpdater<LCE_Selection_base>(&LCE_Selection_base::set_fit_model);
  
  add_parameter("selection_fitness_model",STR,false,false,0,0, updater);
  
  updater = new ParamUpdater<LCE_Selection_base>(&LCE_Selection_base::set_sel_model);
  
  add_parameter("selection_model",STR,true,false,0,0, updater); //mandatory, depends on trait
  add_parameter("selection_matrix",MAT,false,false,0,0, updater);
  add_parameter("selection_variance",DBL,false,false,0,0, updater);
  add_parameter("selection_correlation",DBL,false,false,0,0, updater);
  add_parameter("selection_trait_dimension",INT,false,false,0,0, updater);
  add_parameter("selection_base_fitness",DBL,false,true,0,1, updater);
  add_parameter("selection_lethal_equivalents",DBL,false,false,0,0, updater);
  add_parameter("selection_pedigree_F",MAT,false,false,0,0, updater);
  add_parameter("selection_randomize",BOOL,false,false,0,0, updater);
  add_parameter("selection_environmental_variance", DBL, false, false, 0, 0, updater);
  
  // linear selection:
  add_parameter("selection_linear_strength", DBL, false, false, 0, 0, updater);
  add_parameter("selection_offset", DBL, false, false, 0, 0, updater);
  add_parameter("selection_at_stage", STR, false, false, 0, 0, updater);

  // truncation selection:
  add_parameter("selection_truncation_threshold", DBL, false, false, 0, 0, updater);
  add_parameter("selection_truncation_direction", STR, false, false, 0, 0, updater);

  updater = new ParamUpdater<LCE_Selection_base>(&LCE_Selection_base::set_local_optima);
  add_parameter("selection_local_optima",DBL,false,false,0,0, updater);
  
  updater = new ParamUpdater<LCE_Selection_base>(&LCE_Selection_base::set_param_rate_of_change);
  //renaming parameters:
  add_parameter("selection_local_optima_rate_change", DBL, false, false, 0, 0, updater);
  add_parameter("selection_local_optima_std_rate_change", DBL, false, false, 0, 0, updater);
  add_parameter("selection_local_optima_std_rate_set_at_generation", INT, false, false, 0, 0, updater);
  add_parameter("selection_local_optima_std_rate_reference_patch", INT, false, false, 0, 0, updater);

//  add_parameter("selection_rate_environmental_change", DBL, false, false, 0, 0, updater);
//  add_parameter("selection_std_rate_environmental_change", DBL, false, false, 0, 0, updater);
//  add_parameter("selection_std_rate_set_at_generation", INT, false, false, 0, 0, updater);
//  add_parameter("selection_std_rate_reference_patch", INT, false, false, 0, 0, updater);
  
  
  add_parameter("selection_output", BOOL, false, false, 0, 0, 0);
  add_parameter("selection_output_logtime", INT, false, false, 0, 0, 0);
  add_parameter("selection_output_dir", STR, false, false, 0, 0, 0);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::~LCE_Selection_base
// ----------------------------------------------------------------------------------------
LCE_Selection_base::~LCE_Selection_base ( )
{
  vector< TMatrix* >::iterator selIT = _selection_matrix.begin();
  for(; selIT != _selection_matrix.end(); ++selIT)
    if((*selIT)) delete (*selIT);
  _selection_matrix.clear();
  
  for(unsigned int i  = 0; i < _gsl_selection_matrix.size(); ++i)
    if(_gsl_selection_matrix[i]) gsl_matrix_free(_gsl_selection_matrix[i]);
  _gsl_selection_matrix.clear();
  
  if(_diffs) gsl_vector_free(_diffs);
  if(_res1) gsl_vector_free(_res1);
  if(_stater) delete _stater;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::loadStatServices
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::loadStatServices ( StatServices* loader )
{
  if(_stater == NULL) _stater = new LCE_SelectionSH(this);
  loader->attach(_stater);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::loadFileServices
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::loadFileServices ( FileServices* loader )
{
  if(_paramSet->isSet("selection_output")) {
  
    if(_writer == NULL) _writer = new LCE_SelectionFH(this);
    
    Param* param = get_parameter("selection_output_logtime");
    
    if(!param->isSet()) fatal("parameter \"selection_output_logtime\" is missing\n");

    if(param->isMatrix()) {
      
      TMatrix temp;
      
      param->getMatrix(&temp);
      
      _writer->set_multi(true, true, 1, &temp, get_parameter("selection_output_dir")->getArg());
    
    } else
      //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
      _writer->set(true, param->isSet(), 1, (param->isSet() ? (int)param->getValue() : 0), 0,
          get_parameter("selection_output_dir")->getArg(), this);

  
    loader->attach(_writer);
  
  } else {
    
    if(_writer) delete _writer;
    
    return;
  }
    
  
}

// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::setParameters ( )
{   
  //selection may act on more than one trait at a time
  _Traits.clear();
  _Traits = get_parameter("selection_trait")->getMultiArgs();
  
  _TraitIndices.clear();

  for(unsigned int i = 0; i < _Traits.size(); i++)  {

    if(_popPtr->getTraitIndex(_Traits[i].c_str()) == -1) {

      return error("cannot attach trait \"%s\" to life cycle event \"%s\", trait has not been initiated.\n",
            _Traits[i].c_str(), _event_name.c_str());

    } else {
      _TraitIndices.push_back(_popPtr->getTraitIndex(_Traits[i].c_str()));


#ifdef _DEBUG_
      cout<<"#### attaching trait \""<<_Traits[i].c_str()<<"\" to selection LCE, index = "<<_TraitIndices[i]<<endl;
#endif

    }
    
  }
  
#ifdef _DEBUG_
      cout<<"#### setting fitness model "<<endl;
#endif

  if(!set_fit_model()) return false;

#ifdef _DEBUG_
      cout<<"#### setting selection model "<<endl;
#endif
  
  if(!set_sel_model()) return false;
  
#ifdef _DEBUG_
      cout<<"#### setting local optima "<<endl;
#endif

  if(!set_local_optima()) return false;
  
#ifdef _DEBUG_
      cout<<"#### setting rate of environmental change "<<endl;
#endif

  if(!set_param_rate_of_change()) return false;
  
  _mean_fitness = _max_fitness = 0;
  _scaling_factor = 1;
  resetCounters();

  assert(_TraitIndices.size() == _getRawFitness.size());

#ifdef _DEBUG_
  cout<<"#### selection is acting on "<<_TraitIndices.size()<<" traits\n";
  cout<<"#### selection is using "<< _getRawFitness.size() <<" fitness functions\n";
#endif


  return true; 
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::set_fit_model
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::set_fit_model()
{  
    
  if(_paramSet->isSet("selection_fitness_model")) {
    
    string fit_model = _paramSet->getArg("selection_fitness_model");
    
    if( fit_model == "absolute") {
      
      _is_local = false;
      _is_absolute = true;
      _getFitness = &LCE_Selection_base::getFitnessAbsolute;
      _setScalingFactor = &LCE_Selection_base::setScalingFactorAbsolute;
      
    } else if( fit_model == "relative_local" ) {
      
      _is_local = true;      
      _is_absolute = false;
      _getFitness = &LCE_Selection_base::getFitnessRelative;
      _setScalingFactor = &LCE_Selection_base::setScalingFactorLocal;
      
    } else if(fit_model == "relative_global") {
            
      _is_local = false;
      _is_absolute = false;
      _getFitness = &LCE_Selection_base::getFitnessRelative;
      _setScalingFactor = &LCE_Selection_base::setScalingFactorGlobal;
      
    } else if(fit_model == "relative_max_local") {
      
      _is_local = true;      
      _is_absolute = false;
      _getFitness = &LCE_Selection_base::getFitnessRelative;
      _setScalingFactor = &LCE_Selection_base::setScalingFactorMaxLocal;
      
    } else if(fit_model == "relative_max_global") {
      
      _is_local = false;
      _is_absolute = false;
      _getFitness = &LCE_Selection_base::getFitnessRelative;
      _setScalingFactor = &LCE_Selection_base::setScalingFactorMaxGlobal;
            
    } else {
      return error("Unknown fitness model \"%s\"", fit_model.c_str());
    }  
  } //default case:
  else {
    _is_local = false;
    _is_absolute = true;
    _getFitness = &LCE_Selection_base::getFitnessAbsolute;
    _setScalingFactor = &LCE_Selection_base::setScalingFactorAbsolute;
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::set_sel_model
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::set_sel_model()
{  
  
  // _selectTraitDimension is set per-model in gaussian/quadratic via setSelectTraitMapping()
  _selectTraitDimension = 1;
  _selectTraitMapping.clear();
  _selectTraitMapping.push_back(0);

  // -------------------------------------------------------------------------------------
  // ENVIRONMENTAL VARIANCE

  if(get_parameter("selection_environmental_variance")->isSet())
    //the variable actually holds the standard dev...
    _eVariance =  sqrt(get_parameter_value("selection_environmental_variance"));
  else
    _eVariance = 0;
  
  // -------------------------------------------------------------------------------------
  // SELECTION MODELS

  // empty containers:
  _SelectionModels.clear();
  _getRawFitness.clear();
  
  // default case: direct fitness model
  if(!_paramSet->isSet("selection_model")) {
    
    _getRawFitness.push_back(&LCE_Selection_base::getFitnessDirect);
    
    _SelectionModels.push_back("direct");
      
  } else {
    
    _SelectionModels = get_parameter("selection_model")->getMultiArgs();
  } //end_if isSet()

  // check consistency with selection_trait info
  if (_SelectionModels.size() != _TraitIndices.size())
    return error("\"selection_trait\" and \"selection_model\" must have the same number of arguments.");

  // -------------------------------------------------------------------------------------
  // SET FUNCTION POINTERS TO FITNESS FUNCTIONS

  string sel_model;
  
  for(unsigned int t = 0; t < _SelectionModels.size(); t++) {

    sel_model = _SelectionModels[t];
  

    // FIX -----------------------------------------------------------------------
    if(sel_model == "fix") {
      
      //check if the trait type in the trait table is correct
      if(_Traits[t] != "fix")
        return error("the selection model \"fix\" does not match with the trait type \"%s\"\n", _Traits[t].c_str());

      if(!get_parameter("selection_lethal_equivalents")->isSet()) {

        return error("\"selection_lethal_equivalents\" parameter is missing with \"fix\" selection!\n");

      } else
        _letheq = get_parameter_value("selection_lethal_equivalents");
      
      if(!get_parameter("selection_base_fitness")->isSet()) {

        warning("\"selection_base_fitness\" parameter is missing under fix selection model, setting it to 1.\n");

        _base_fitness = 1.0;

      } else {

        _base_fitness = get_parameter_value("selection_base_fitness");

      }
      
      if(!get_parameter("selection_pedigree_F")->isSet()) {
      
        return error("\"selection_pedigree_F\" parameter is missing with \"fix\" selection!\n");
     
      } else {
        
        TMatrix tmp_mat;
        
        get_parameter("selection_pedigree_F")->getMatrix(&tmp_mat);
        
        if(tmp_mat.getNbCols() != 5) {
          return error("\"selection_pedigree_F\" must be an array of size 5.\n");
        }

        for(unsigned int i = 0; i < 5; i++) _Fpedigree[i] = tmp_mat.get(0,i);
      }
      
      for(unsigned int i = 0; i < 5; i++)
        _FitnessFixModel[i] = _base_fitness * exp( -_letheq * _Fpedigree[i] );
            
      //everything has been set correctly, add function pointer to container
      _getRawFitness.push_back(&LCE_Selection_base::getFitnessFixedEffect);

    // DIRECT -----------------------------------------------------------------------
    } else if(sel_model == "direct") {
      
      //check if the trait type in the trait table is correct
      if(_Traits[t] != "delet" && _Traits[t] != "dmi")
        return error("the selection model \"direct\" does not match with the trait type \"%s\"\n", _Traits[t].c_str());

       _getRawFitness.push_back(&LCE_Selection_base::getFitnessDirect);

    // QUADRATIC --------------------------------------------------------------------
    } else if(sel_model == "quadratic") {
      
      //check if the trait type in the trait table is correct
      if(_Traits[t] != "quant")
        return error("the selection model \"quadratic\" works only with the \"quant\" trait, your trait %i has type \"%s\"\n",
            t, _Traits[t].c_str());

      if(!setSelectTraitMapping((unsigned int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits")))
        return false;

      //set the selection variance params
      if(!setSelectionMatrix()) return error("LCE selection::failed to set the selection matrix\n");

      // the selection variance is only recorded for univariate selection
      if(_selectTraitDimension > 1)
        return error("the selection model \"quadratic\" acts on a single quantitative trait,\
 \"selection_trait_dimension\" must select one trait only.\n");

      //now add the pointer to fitness function:
        _getRawFitness.push_back(&LCE_Selection_base::getFitnessUnivariateQuadratic);

    // GAUSSIAN --------------------------------------------------------------------
    } else if(sel_model == "gaussian") {
      
      //check if the trait type in the trait table is correct
      if(_Traits[t] != "quant")
        return error("the selection model \"gaussian\" works only with the \"quant\" trait, your trait type is \"%s\"\n", _Traits[t].c_str());

      if(!setSelectTraitMapping((unsigned int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits")))
        return false;

     // set the selection matrices for multi-stage or spatially variable cases
     if( !setSelectionMatrix() ) return error("LCE selection::failed to set the selection matrix\n");
      
      if(_selectTraitDimension > 1) {

    	  if(_eVariance > 0)
    		  _getRawFitness.push_back(&LCE_Selection_base::getFitnessMultivariateGaussian_VE);
    	  else
    		  _getRawFitness.push_back(&LCE_Selection_base::getFitnessMultivariateGaussian);

      } else {

    	  if(_eVariance > 0)
    		  _getRawFitness.push_back(&LCE_Selection_base::getFitnessUnivariateGaussian_VE);
    	  else
    		  _getRawFitness.push_back(&LCE_Selection_base::getFitnessUnivariateGaussian);

      }


      // LINEAR --------------------------------------------------------------------

    } else if(sel_model == "linear") {

      //check if the trait type in the trait table is correct
      if(_Traits[t] != "quant")
        return error("the selection model \"linear\" works only with the \"quant\" trait, your trait type is \"%s\"\n", _Traits[t].c_str());

      if(!setSelectTraitMapping((unsigned int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits")))
        return false;

      unsigned int patchNbr = _popPtr->getPatchNbr();
      TMatrix tmp_matx;

      // store the quanti trait index for mean phenotype computation
      _linearSelTraitIndex = _TraitIndices[t];

      // selection gradient beta, default 1.0 (Carter et al. 2005)
      _linear_selection_strength.reset(patchNbr, _selectTraitDimension, 1.0);

      if(get_parameter("selection_linear_strength")->isSet()) {

        if(get_parameter("selection_linear_strength")->isMatrix()) {
          get_parameter("selection_linear_strength")->getMatrix(&tmp_matx);

          if(tmp_matx.getNbRows() > patchNbr)
            return error("\"selection_linear_strength\" must have at max as many rows as the number of patches.\n");

          if(tmp_matx.ncols() > (unsigned)_selectTraitDimension)
            return error("\"selection_linear_strength\" must have at max as many columns as the number of selected traits.\n");

          _linear_selection_strength.copy_recycle(tmp_matx);
        } else {
          // scalar value: uniform strength across patches and traits
          _linear_selection_strength.assign(get_parameter_value("selection_linear_strength"));
        }
      }

      // offset defaults to 1.0, giving W = 1 + beta*(z - z_bar) (Carter et al. 2005)
      if(!setSelectionOffset(1.0, 0.0)) return false;

      _mean_trait_value.assign(_selectTraitDimension, 0.0);

      // age class for computing mean phenotype: offspring (default) or adults
      _linearSelAgeClass = OFFSx;
      if(get_parameter("selection_at_stage")->isSet()) {
        string age_str = get_parameter("selection_at_stage")->getArg();
        if(age_str == "adults")
          _linearSelAgeClass = ADLTx;
        else if(age_str == "offspring")
          _linearSelAgeClass = OFFSx;
        else
          return error("\"selection_at_stage\" must be \"offspring\" or \"adults\".\n");
      }

      // override scaling factor to compute per-patch mean phenotypes before fitness evaluation
      _setScalingFactor = &LCE_Selection_base::setScalingFactorForLinearSelection;

      _getRawFitness.push_back(&LCE_Selection_base::getFitnessUnivariateLinear);

      // DISRUPTIVE ----------------------------------------------------------------

    } else if(sel_model == "disruptive") {

      //check if the trait type in the trait table is correct
      if(_Traits[t] != "quant")
        return error("the selection model \"disruptive\" works only with the \"quant\" trait, your trait type is \"%s\"\n", _Traits[t].c_str());

      if(!setSelectTraitMapping((unsigned int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits")))
        return false;

      // reuse the selection matrix/variance infrastructure (same as Gaussian)
      if(!setSelectionMatrix()) return error("LCE selection::failed to set the selection matrix\n");

      unsigned int patchNbr = _popPtr->getPatchNbr();
      TMatrix tmp_matx;

      // offset = asymptotic fitness far from optimum, default 1.0
      // W = offset * (1 - exp(-d^2 / (2*Vs)))
      if(!setSelectionOffset(1.0, 0.0)) return false;

      if(_selectTraitDimension > 1)
        _getRawFitness.push_back(&LCE_Selection_base::getFitnessMultivariateDisruptive);
      else
        _getRawFitness.push_back(&LCE_Selection_base::getFitnessUnivariateDisruptive);

      // TRUNCATION ----------------------------------------------------------------

    } else if(sel_model == "truncation") {

      if(_Traits[t] != "quant")
        return error("the selection model \"truncation\" works only with the \"quant\" trait, your trait type is \"%s\"\n", _Traits[t].c_str());

      if(!setSelectTraitMapping((unsigned int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits")))
        return false;

      unsigned int patchNbr = _popPtr->getPatchNbr();
      TMatrix tmp_matx;

      // threshold is mandatory
      if(!get_parameter("selection_truncation_threshold")->isSet())
        return error("\"selection_truncation_threshold\" must be set with selection model \"truncation\".\n");

      _truncation_threshold.reset(patchNbr, _selectTraitDimension, 0.0);

      if(get_parameter("selection_truncation_threshold")->isMatrix()) {
        get_parameter("selection_truncation_threshold")->getMatrix(&tmp_matx);

        if(tmp_matx.getNbRows() > patchNbr)
          return error("\"selection_truncation_threshold\" must have at max as many rows as the number of patches.\n");

        if(tmp_matx.ncols() > (unsigned)_selectTraitDimension)
          return error("\"selection_truncation_threshold\" must have at max as many columns as the number of selected traits.\n");

        _truncation_threshold.copy_recycle(tmp_matx);
      } else {
        _truncation_threshold.assign(get_parameter_value("selection_truncation_threshold"));
      }

      // direction: "upper" (default) selects for z >= threshold; "lower" selects for z <= threshold
      _truncation_upper = true;
      if(get_parameter("selection_truncation_direction")->isSet()) {
        string dir_str = get_parameter("selection_truncation_direction")->getArg();
        if(dir_str == "lower")
          _truncation_upper = false;
        else if(dir_str == "upper")
          _truncation_upper = true;
        else
          return error("\"selection_truncation_direction\" must be \"upper\" or \"lower\".\n");
      }

      // offset: default 0 (hard truncation: W=0 below, W=1 above)
      if(!setSelectionOffset(0.0, 0.0)) return false;

      _getRawFitness.push_back(&LCE_Selection_base::getFitnessTruncation);

    } else return error("wrong selection model, must be either \"fix\", \"direct\", \"quadratic\", \"gaussian\", \"linear\", \"disruptive\", or \"truncation\".\n");
    
  }
  
  if(sel_model != "fix" && !_paramSet->isSet("selection_trait"))
    return error("trait under selection is not set, please add parameter \"selection_trait\"\n");

  return true;
}
// ----------------------------------------------------------------------------------------
// setSelectTraitMapping
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::setSelectTraitMapping(unsigned int num_quanti_traits)
{
  _selectTraitMapping.clear();

  if(get_parameter("selection_trait_dimension")->isSet()) {

    if(get_parameter("selection_trait_dimension")->isMatrix()) {

      // matrix mode: array of 1-based trait indices
      TMatrix tmp;
      get_parameter("selection_trait_dimension")->getMatrix(&tmp);

      if(tmp.nrows() > 1)
        return error("\"selection_trait_dimension\" must be a single row array when specifying trait indices.\n");

      for(unsigned int i = 0; i < tmp.ncols(); ++i) {
        int idx = (int)tmp.get(0, i);
        if(idx < 1 || idx > (int)num_quanti_traits)
          return error("\"selection_trait_dimension\" trait index %i is out of range [1, %i].\n", idx, num_quanti_traits);
        _selectTraitMapping.push_back((unsigned int)idx - 1);  // 1-based to 0-based
      }

    } else {

      // integer mode: number of traits, identity mapping
      unsigned int N = (unsigned int)get_parameter_value("selection_trait_dimension");

      if(N > num_quanti_traits)
        return error("\"selection_trait_dimension\" (%i) exceeds the number of quantitative traits (%i).\n", N, num_quanti_traits);

      for(unsigned int i = 0; i < N; ++i)
        _selectTraitMapping.push_back(i);
    }

  } else {
    // default: single trait
    _selectTraitMapping.push_back(0);
  }

  _selectTraitDimension = _selectTraitMapping.size();

  return true;
}
// ----------------------------------------------------------------------------------------
// setSelectionMatrix
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::setSelectionMatrix()
{
  TMatrix tmp_mat; 
  unsigned int patchNbr = _popPtr->getPatchNbr();
  
  if(!get_parameter("selection_matrix")->isSet() && !get_parameter("selection_variance")->isSet()) 
    return error("\"selection_matrix\" or \"selection_variance\" must be set with selection model = \"gaussian\".\n");

  
  if(get_parameter("selection_variance")->isSet() && !get_parameter("selection_trait_dimension")->isSet())
    return error("parameter \"selection_trait_dimension\" is missing!\n");

  //clear the selection matrix container
  vector< TMatrix* >::iterator selIT = _selection_matrix.begin();
  
  for(; selIT != _selection_matrix.end(); ++selIT) if((*selIT)) delete (*selIT);  
  
  _selection_matrix.clear();
  
  
  if(get_parameter("selection_matrix")->isSet()) {
    
    //selection matrix provided, same selection surface in each patch
    _paramSet->getMatrix("selection_matrix", &tmp_mat);
    
    if(tmp_mat.getNbCols() != tmp_mat.getNbRows())
      return error("\"selection_matrix\" must be a square matrix!\n");

    if( get_parameter("selection_trait_dimension")->isSet() ) {

      // _selectTraitDimension set by setSelectTraitMapping(), number or array of trait indices
      if( (unsigned int)_selectTraitDimension != tmp_mat.ncols() ) {
        return error("dimensionality of \"selection_matrix\" does not match with \"selection_trait_dimension\"\n");
      }

    } else {

      //check if the number of quanti traits modeled match with the dimensionality of the selection matrix:
      if(_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits") < tmp_mat.ncols())
        return error("The number of quantitative traits set with \"quanti_traits\" does not match with\
      the dimensionality of the selection matrix set with \"selection_matrix\"\n");

      // the first traits are under selection, as many as the matrix dimension
      _selectTraitMapping.clear();

      for(unsigned int i = 0; i < tmp_mat.ncols(); ++i)
        _selectTraitMapping.push_back(i);

      _selectTraitDimension = tmp_mat.ncols();

    }
    
    //we have one selection matrix per patch, copy it in the container for each patch
    for(unsigned int i = 0; i < patchNbr; ++i)
      _selection_matrix.push_back( new TMatrix(tmp_mat) );
    
  } else {
    // selection_matrix not set in input, only selection_variance is set

    // _selectTraitDimension and _selectTraitMapping already set by setSelectTraitMapping()
    if( get_parameter("selection_trait_dimension")->isSet() ) {

      //check if the number of quanti traits modeled match with the dimensionality:
      if((int)_popPtr->getTraitPrototype("quant")->get_parameter_value("quanti_traits") < _selectTraitDimension)
        return error("The number of quantitative traits set with \"quanti_traits\" does not match with\
 the selection trait dimensionality set with \"selection_trait_dimension\"\n");

    } // alternative case already checked at the onset

    TMatrix var_spatmat, corr_spatmat;
    
    //setting variance spatial matrix:
    var_spatmat.reset(patchNbr, (unsigned)_selectTraitDimension);
    
    if(get_parameter("selection_variance")->isMatrix()) {

      _paramSet->getMatrix("selection_variance", &tmp_mat);

      if( !setSpatialMatrix("selection_variance","\"selection_trait_dimension\"", &tmp_mat, &var_spatmat,
          (unsigned)_selectTraitDimension, patchNbr, _paramSet->isSet("selection_randomize") ) )
        return error("LCE selection::failed to set patch-specific selection matrices from \"selection_variance\"\n");

    } else {
      
      var_spatmat.assign(get_parameter_value("selection_variance"));
    }
    
    //setting correlation spatial matrix:
    if(get_parameter("selection_correlation")->isSet() && _selectTraitDimension > 1)
    {
      corr_spatmat.reset(patchNbr, (unsigned)_selectTraitDimension*(_selectTraitDimension-1)/2);

      if(get_parameter("selection_correlation")->isMatrix()) {

        _paramSet->getMatrix("selection_correlation", &tmp_mat);

        if( !setSpatialMatrix("selection_correlation","the num of correlation coefficients", &tmp_mat, &corr_spatmat,
            (unsigned)_selectTraitDimension*(_selectTraitDimension-1)/2, patchNbr, _paramSet->isSet("selection_randomize") ) )
          return error("LCE selection::failed to set patch-specific selection matrices from \"selection_correlation\"\n");;

      } else {

        corr_spatmat.assign(get_parameter_value("selection_correlation"));
      }
    } else {
      //a single trait or not set in input; matrix has a single row.
      corr_spatmat.reset(patchNbr, 1, 0.0);
    }
    

    //set the selection matrix:
    tmp_mat.reset(_selectTraitDimension, _selectTraitDimension);
    double covar;
    unsigned int col;
    for( unsigned int p = 0; p < patchNbr; p++) {
      col = 0;
      for( int i = 0; i < _selectTraitDimension; i++) {
        tmp_mat.set(i, i, var_spatmat.get(p, i));
        for( int j = i+1; j < _selectTraitDimension; j++) {
          covar = corr_spatmat.get(p, col) * sqrt( var_spatmat.get(p, i) * var_spatmat.get(p, j) );
          tmp_mat.set(i, j, covar);
          tmp_mat.set(j, i, covar);
          if(corr_spatmat.ncols() > 1) col++;
        }
      }
      _selection_matrix.push_back(new TMatrix(tmp_mat));
    }
  }
  
  if(_selectTraitDimension > 1) {
    
    //selection on more than one trait
    
    //inverting the selection matrices:
    if(_gsl_selection_matrix.size() != 0)
      for(unsigned int i = 0; i < _gsl_selection_matrix.size(); ++i)
        if(_gsl_selection_matrix[i] != NULL) gsl_matrix_free( _gsl_selection_matrix[i] );
    
    _gsl_selection_matrix.clear();
    
    for( unsigned int p = 0; p < patchNbr; p++) {
      _selection_matrix[p]->inverse();

      _gsl_selection_matrix.push_back( gsl_matrix_alloc(_selectTraitDimension, _selectTraitDimension) );
      
      _selection_matrix[p]->get_gsl_matrix(_gsl_selection_matrix[p]);
    }

    //allocate the vectors used by the fitness function:
    if(_diffs != NULL) gsl_vector_free(_diffs);
    _diffs = gsl_vector_alloc( _selectTraitDimension );
    
    if(_res1 != NULL) gsl_vector_free(_res1);
    _res1 = gsl_vector_alloc( _selectTraitDimension );
    
  } else {

    //selection on one trait only
    _selection_variance.clear();

    for(unsigned int p = 0; p < patchNbr; p++)
      _selection_variance.push_back( _selection_matrix[p]->get(0, 0) );
  }
  
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setSelectionOffset
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::setSelectionOffset(double default_val, double min_val)
{
  unsigned int patchNbr = _popPtr->getPatchNbr();

  _selection_offset.reset(patchNbr, _selectTraitDimension, default_val);

  if(get_parameter("selection_offset")->isSet()) {

    if(get_parameter("selection_offset")->isMatrix()) {
      TMatrix tmp_matx;
      get_parameter("selection_offset")->getMatrix(&tmp_matx);

      if(tmp_matx.getNbRows() > patchNbr)
        return error("\"selection_offset\" must have at max as many rows as the number of patches.\n");

      if(tmp_matx.ncols() > (unsigned)_selectTraitDimension)
        return error("\"selection_offset\" must have at max as many columns as the number of selected traits.\n");

      _selection_offset.copy_recycle(tmp_matx);
    } else {
      _selection_offset.assign(get_parameter_value("selection_offset"));
    }
  }

  for(unsigned int i = 0; i < patchNbr; ++i)
    for(int j = 0; j < _selectTraitDimension; ++j)
      if(_selection_offset.get(i, j) < min_val)
        return error("\"selection_offset\" value %g at patch %i, trait %i is below the minimum allowed value (%g).\n",
                     _selection_offset.get(i, j), i+1, j+1, min_val);

  return true;
}

// ----------------------------------------------------------------------------------------
// LCE_Selection_base::set_local_optima
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::set_local_optima ()
{
  //set the traits' local optima, _selectTraitDimension must be set before that (= nbr of traits to select on)
  // string model = _paramSet->getArg("selection_model");
  string model;
  
  for(unsigned int t = 0; t < _SelectionModels.size(); t++) {

    model = _SelectionModels[t];

    if( model == "fix"  || model == "direct" || model == "linear" || model == "truncation") continue;

    if(model == "gaussian" || model == "quadratic" || model == "disruptive") {

      if (!get_parameter("selection_local_optima")->isSet()) {

        return error("parameter \"selection_local_optima\" must be set to have Gaussian, quadratic, or disruptive selection.\n");

      } else {

        // this will run only once, irrespective of the number of different models selected
        // checks on trait type and dimensions have been done before calling this function
        TMatrix tmp_mat;

        _local_optima.reset(_popPtr->getPatchNbr(), _selectTraitDimension);

        _paramSet->getMatrix("selection_local_optima", &tmp_mat);

        return setSpatialMatrix("selection_local_optima", "\"selection_trait_dimension\"", &tmp_mat, &_local_optima,
                                _selectTraitDimension, _popPtr->getPatchNbr(), _paramSet->isSet("selection_randomize"));
      }
    }
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::set_param_rate_of_change
// ----------------------------------------------------------------------------------------
bool LCE_Selection_base::set_param_rate_of_change ()
{
  _rate_of_change_is_std = false;
  _do_change_local_opt = false;
  _setNewLocalOptima = 0;
  _rate_of_change_local_optima.reset();
  // renamed parameters
  
  if (!get_parameter("selection_local_optima_rate_change")->isSet()
      && !get_parameter("selection_local_optima_std_rate_change")->isSet() ) {
    return true;
  }

  if (get_parameter("selection_local_optima_rate_change")->isSet()
      && get_parameter("selection_local_optima_std_rate_change")->isSet() ) {
    return error("both \"selection_local_optima_rate_change\" and \"selection_local_optima_std_rate_change\" are set, need only one.\n");
  }
  
  TMatrix tmpMat;
  
  if (get_parameter("selection_local_optima_rate_change")->isSet()) {
    
    if(!get_parameter("selection_local_optima_rate_change")->isMatrix()) {
      
      double val = get_parameter_value("selection_local_optima_rate_change");
      
      tmpMat.reset(1, _selectTraitDimension);
      tmpMat.assign(val);
      
    } else {
      get_parameter("selection_local_optima_rate_change")->getMatrix(&tmpMat);
    }
    
    _setNewLocalOptima = &LCE_Selection_base::changeLocalOptima;
  
  } else if (get_parameter("selection_local_optima_std_rate_change")->isSet()){
    
    if(!get_parameter("selection_local_optima_std_rate_change")->isMatrix()) {
      
      double val = get_parameter_value("selection_local_optima_std_rate_change");
      
      tmpMat.reset(1, _selectTraitDimension);
      tmpMat.assign(val);
      
    } else {
      get_parameter("selection_local_optima_std_rate_change")->getMatrix(&tmpMat);
    }
    
    _rate_of_change_is_std = true;
    
    if(get_parameter("selection_local_optima_std_rate_set_at_generation")->isSet())
      _set_std_rate_at_generation = (unsigned int)get_parameter_value("selection_local_optima_std_rate_set_at_generation");
    else
      _set_std_rate_at_generation = 1;
    
    //check if phenotypic SD is to be computed in a single reference patch
    //is -1 if parameter not set, which corresponds to the whole population then
    _std_rate_reference_patch = get_parameter_value("selection_local_optima_std_rate_reference_patch");
    
    _setNewLocalOptima = &LCE_Selection_base::set_std_rate_of_change;
  }

  if(tmpMat.nrows() > _popPtr->getPatchNbr())
    return error("The matrix of rate of change in local optima has more rows than the number of patches\n");
  
  if((int)tmpMat.ncols() > _selectTraitDimension)
    return error("The matrix of rate of change in local optima has more columns than the number of quantitative traits\n");
  
  _do_change_local_opt = true;

  _rate_of_change_local_optima.reset(_popPtr->getPatchNbr(), _selectTraitDimension);
  
  unsigned int nCol = tmpMat.ncols(), nRow = tmpMat.nrows();

  //copy values, with pattern propagation
  for (int p = 0; p < _popPtr->getPatchNbr(); ++p) {
  for (int i = 0; i < _selectTraitDimension; ++i) {
      _rate_of_change_local_optima.set(p, i, tmpMat.get(p % nRow, i % nCol));
    }
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessUnivariateLinear
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessUnivariateLinear ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double *_phe = (double*)ind->getTraitValue(trait);

  double w = 1.0;

  // W = prod_t [ offset(patch,t) + strength(patch,t) * (z_t - z_bar_t) ]
  // With defaults: W = prod_t [ 1 + beta * (z_t - z_bar_t) ]  (Carter et al. 2005)
  for(int t = 0; t < _selectTraitDimension; ++t)
    w *= _selection_offset.get(patch, t)
       + _linear_selection_strength.get(patch, t) * (_phe[_selectTraitMapping[t]] - _mean_trait_value[t]);

  return (w < 0 ? 0 : w);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessUnivariateDisruptive
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessUnivariateDisruptive ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double *_phe = (double*)ind->getTraitValue(trait);

  // W = offset * (1 - exp(-d^2 / (2*Vs)))  inverted Gaussian, single trait
  double diff = _phe[_selectTraitMapping[0]] - _local_optima.get(patch, 0);

  return _selection_offset.get(patch, 0) * (1.0 - exp( -0.5 * diff * diff / _selection_variance[patch] ));
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessMultivariateDisruptive
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessMultivariateDisruptive ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2;

  double *_phe = (double*)ind->getTraitValue(trait);

  // W = offset * (1 - exp(-0.5 * dT * Sigma^-1 * d))  inverted multivariate Gaussian
  for( int i = 0; i < _selectTraitDimension; i++)
    gsl_vector_set(_diffs, i, _phe[_selectTraitMapping[i]] - _local_optima.get(patch, i));

  // (diff)T * W * diff:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix[patch], _diffs, 0.0, _res1);
  gsl_blas_ddot(_diffs, _res1, &res2);

  return _selection_offset.get(patch, 0) * (1.0 - exp( -0.5 * res2 ));
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessTruncation
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessTruncation ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double *_phe = (double*)ind->getTraitValue(trait);

  double w = 1.0;

  // W = prod_t [ (1 + offset) if z passes threshold, offset otherwise ]
  for(int t = 0; t < _selectTraitDimension; ++t) {

    bool passes = _truncation_upper
                ? (_phe[_selectTraitMapping[t]] >= _truncation_threshold.get(patch, t))
                : (_phe[_selectTraitMapping[t]] <= _truncation_threshold.get(patch, t));

    w *= passes ? (1.0 + _selection_offset.get(patch, t)) : _selection_offset.get(patch, t);
  }

  return w;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessUnivariateQuadratic
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessUnivariateQuadratic ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2, diff, w = 1.0;

  double *_phe = (double*)ind->getTraitValue(trait);
  
  for(unsigned int t = 0; t < _selectTraitDimension; ++t){

    diff = _phe[_selectTraitMapping[t]] - _local_optima.get(patch, t);

    res2 = 1 - diff*diff / _selection_variance[patch];

    w *= (res2 < 0 ? 0 : res2);
  }

  return w;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessUnivariateGaussian
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessUnivariateGaussian ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2, diff;

  double *_phe = (double*)ind->getTraitValue(trait);

  diff = _phe[_selectTraitMapping[0]] - _local_optima.get(patch, 0);

  res2 = diff*diff / _selection_variance[patch];

  return exp( -0.5 * res2 );
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessMultivariateGaussian
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessMultivariateGaussian ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2;

  double *_phe = (double*)ind->getTraitValue(trait);

  for( int i = 0; i < _selectTraitDimension; i++)
    gsl_vector_set(_diffs, i, _phe[_selectTraitMapping[i]] - _local_optima.get(patch, i));

  //(diff)T * W * diff:
  //right partial product:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix[patch], _diffs, 0.0, _res1);
  //left product:
  gsl_blas_ddot(_diffs, _res1, &res2);

  return exp( -0.5 * res2 );
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessUnivariateGaussian_VE
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessUnivariateGaussian_VE ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2, diff;

  double *_phe = (double*)ind->getTraitValue(trait);

  //add the environmental variance here:
  diff = _phe[_selectTraitMapping[0]] + RAND::Gaussian(_eVariance) - _local_optima.get(patch, 0);

  res2 = diff*diff / _selection_variance[patch];

  return exp( -0.5 * res2 );
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessMultivariateGaussian_VE
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessMultivariateGaussian_VE ( Individual* ind, unsigned int patch, unsigned int trait )
{
  double res2;

  double *_phe = (double*)ind->getTraitValue(trait);

  //add the environmental variance here:
  for( int i = 0; i < _selectTraitDimension; i++)
    gsl_vector_set(_diffs, i, _phe[_selectTraitMapping[i]]  + RAND::Gaussian(_eVariance) - _local_optima.get(patch, i));
  
  //(diff)T * W * diff:  
  //right partial product:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix[patch], _diffs, 0.0, _res1);
  //left product:
  gsl_blas_ddot(_diffs, _res1, &res2);
  
  return exp( -0.5 * res2 );
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getFitnessAbsolute
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getFitnessAbsolute (Individual* ind, unsigned int patch)
{
  double fitness = 1;
  //at this point, _getRawFitness.size() == _TraitIndices.size()
  //and we assume that the functions are "aligned" with the traits
  for(unsigned int i = 0; i < _getRawFitness.size(); i++)
    fitness *= (this->*_getRawFitness[i])(ind, patch, _TraitIndices[i]);
  return fitness;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getMeanFitness
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getMeanFitness (age_idx age)
{
  double mean = 0;
  Patch *patch;
//  age_idx age = (AGE == ADULTS ? ADLTx : OFFSx);
  
  for(unsigned int i = 0, npatch = _popPtr->getPatchNbr(); i < npatch; i++) {
    patch = _popPtr->getPatch(i);
    for(unsigned int j = 0, size = patch->size(FEM, age); j < size; j++)
      mean += getFitness( patch->get(FEM, age, j), i);
    for(unsigned int j = 0, size = patch->size(MAL, age); j < size; j++)
      mean += getFitness( patch->get(MAL, age, j), i);
  }
  return mean/_popPtr->size(age);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getMeanPatchFitness
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getMeanPatchFitness (age_idx age, unsigned int p)
{
  double mean = 0;
  Patch *patch = _popPtr->getPatch(p);
  
  for(unsigned int j = 0, size = patch->size(FEM, age); j < size; j++)
    mean += getFitness( patch->get(FEM, age, j), p);
  
  for(unsigned int j = 0, size = patch->size(MAL, age); j < size; j++)
    mean += getFitness( patch->get(MAL, age, j), p);
  
  return mean/patch->size(age);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getMaxFitness
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getMaxFitness (age_idx age)
{
  double max = 0, local_max;
  
  for(unsigned int i = 0, npatch = _popPtr->getPatchNbr(); i < npatch; i++) {
    
    local_max = getMaxPatchFitness(age, i);
    
    max = (local_max > max ? local_max : max);
  }
  
  return max;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::getMaxPatchFitness
// ----------------------------------------------------------------------------------------
double LCE_Selection_base::getMaxPatchFitness (age_idx age, unsigned int p)
{
  double max = 0, fit;
  Patch *patch = _popPtr->getPatch(p);
  
  for(unsigned int j = 0, size = patch->size(FEM, age); j < size; j++) {
    fit = getFitness( patch->get(FEM, age, j), p);
    max = (fit > max ? fit : max);
  }
  for(unsigned int j = 0, size = patch->size(MAL, age); j < size; j++){
    fit = getFitness( patch->get(MAL, age, j), p);
    max = (fit > max ? fit : max);
  }
  
  return max;
}

// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setScalingFactorLocal
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setScalingFactorLocal (age_idx age, unsigned int p)
{
  _scaling_factor = 1; //this to have the raw mean fitness below
  _scaling_factor = 1.0/getMeanPatchFitness(age, p);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setScalingFactorGlobal
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setScalingFactorGlobal (age_idx age, unsigned int p)
{
  if(p != 0) return; //we compupte the mean fitness only once
  _scaling_factor = 1;
  _scaling_factor = 1.0/getMeanFitness(age);
}

// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setScalingFactorMaxLocal
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setScalingFactorMaxLocal (age_idx age, unsigned int p)
{
  _scaling_factor = 1; //this to have the raw fitness when computing fitnesses below
  _scaling_factor = 1.0/getMaxPatchFitness(age, p);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setScalingFactorGlobal
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setScalingFactorMaxGlobal (age_idx age, unsigned int p)
{
  if(p != 0) return; //we compute the max fitness only once
  _scaling_factor = 1;
  _scaling_factor = 1.0/getMaxFitness(age);
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setScalingFactorForLinearSelection
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setScalingFactorForLinearSelection (age_idx age, unsigned int p)
{
  // use the configured age class (overrides the caller's age argument)
  age = _linearSelAgeClass;

  // compute the mean phenotypic value per selected trait dimension from the specified age class
  _mean_trait_value.assign(_selectTraitDimension, 0.0);

  Patch *patch = _popPtr->getPatch(p);
  Individual* ind;
  double* phe;

  unsigned int sizeFEM = patch->size(FEM, age),
               sizeMAL = patch->size(MAL, age);
  unsigned int patchSize = sizeFEM + sizeMAL;

  if(patchSize == 0) {
    _scaling_factor = 1;
    return;
  }

  for(unsigned int j = 0; j < sizeFEM; j++) {
    ind = patch->get(FEM, age, j);
    phe = (double*)ind->getTraitValue(_linearSelTraitIndex);
    for(int i = 0; i < _selectTraitDimension; i++)
      _mean_trait_value[i] += phe[_selectTraitMapping[i]];
  }

  for(unsigned int j = 0; j < sizeMAL; j++) {
    ind = patch->get(MAL, age, j);
    phe = (double*)ind->getTraitValue(_linearSelTraitIndex);
    for(int i = 0; i < _selectTraitDimension; i++)
      _mean_trait_value[i] += phe[_selectTraitMapping[i]];
  }

  for(int i = 0; i < _selectTraitDimension; i++)
    _mean_trait_value[i] /= patchSize;

  _scaling_factor = 1;
}

// ----------------------------------------------------------------------------------------
// LCE_Selection::changeLocalOptima
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::changeLocalOptima ()
{
  for (int i = 0; i < _selectTraitDimension; ++i)
    for (unsigned int j = 0; j < _local_optima.nrows(); ++j) {
      _local_optima.plus(j, i, _rate_of_change_local_optima.get(j, i));
    }
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::checkChangeLocalOptima
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::checkChangeLocalOptima()
{
  // check if change in local optima for quantitative traits
  if(_do_change_local_opt) {

    if(_popPtr->getCurrentGeneration() == 1) {

      set_local_optima(); //reset local optima to initial values

      if(_rate_of_change_is_std) //reset rate of change relative to SD of that replicate
        _setNewLocalOptima = &LCE_Selection_base::set_std_rate_of_change;
    }

    (this->*_setNewLocalOptima)();
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::execute
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::execute ()
{
  Patch * patch;
  unsigned int popSize = _popPtr->size(OFFSPRG);

#ifdef _DEBUG_
  message("LCE_Selection_base::execute (tot offsprg nb: %i", popSize);
#endif
  
  resetCounters();

  // check if change in local optima for quantitative traits
  checkChangeLocalOptima();
  
  for(unsigned int p = 0; p < _popPtr->getPatchNbr(); p++) {
    
    (this->*_setScalingFactor)(OFFSx, p);
    
    patch = _popPtr->getPatch(p);
    
    doViabilitySelection(FEM, OFFSx, patch, p);
    
    doViabilitySelection(MAL, OFFSx, patch, p);
  }

  setMeans(popSize);

#ifdef _DEBUG_
  message(", after selection: %i, mean fitness offspring=%f)\n",_popPtr->size(OFFSPRG), _mean_fitness);
#endif
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::doViabilitySelection
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::doViabilitySelection (sex_t SEX, age_idx AGE, Patch* patch, unsigned int p)
{
  Individual* ind;
  double fitness;
  bool not_survived;
  
  for(unsigned int i = 0; i < patch->size(SEX, AGE); i++) {
  
    ind = patch->get(SEX, AGE, i);

    fitness = getFitness( ind, p);
       
    not_survived = ( RAND::Uniform() > fitness );
    
    if( not_survived ) {

      //this individual dies
      patch->remove(SEX, AGE, i);
      
      _popPtr->recycle(ind);
    
      i--;
      
    } //else; this individual stays in the patch

    updateFitnessCounters(fitness, ind->getPedigreeClass(), !not_survived);
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::resetCounters
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::resetCounters  ()
{
  for(unsigned int i = 0; i < 5; i++) {
    _fitness[i] = 0;
    _survival[i] = 0;
    _ind_cntr[i] = 0;
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setMeans
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::setMeans       (unsigned int tot_ind)
{
  _mean_fitness = 0;

  for(unsigned int i = 0; i < 5; i++) {
    _mean_fitness += _fitness[i];
    _fitness[i] /= _ind_cntr[i];
    _survival[i] /= _ind_cntr[i];
    _ind_cntr[i] /= tot_ind;
  }

  _mean_fitness /= tot_ind;
}
// ----------------------------------------------------------------------------------------
// LCE_Selection_base::setMeans
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::updateFitnessCounters  (double fitness, unsigned int ped_class, bool survived)
{

  _fitness[ped_class] += fitness;
  _ind_cntr[ped_class]++;

  if(survived) _survival[ped_class]++;

}
// ----------------------------------------------------------------------------------------
// LCE_Selection::set_std_rate_of_change
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::set_std_rate_of_change()
{
  if(_popPtr->getCurrentGeneration() == _set_std_rate_at_generation) {
    
    //reset rate_of_change matrix in each new replicate:
    TMatrix tmpMat;
    
    if(!get_parameter("selection_local_optima_std_rate_change")->isMatrix()) {
      
      double val = get_parameter_value("selection_local_optima_std_rate_change");
      
      tmpMat.reset(_popPtr->getPatchNbr(), _selectTraitDimension);
      tmpMat.assign(val);
      
    } else {
      get_parameter("selection_local_optima_std_rate_change")->getMatrix(&tmpMat);
    }
    
    unsigned int nCol = tmpMat.ncols(), nRow = tmpMat.nrows();

    _rate_of_change_local_optima.reset(_popPtr->getPatchNbr(), _selectTraitDimension);

    //copy values, with pattern propagation
    for (int p = 0; p < _popPtr->getPatchNbr(); ++p) {
    for (int i = 0; i < _selectTraitDimension; ++i) {
        _rate_of_change_local_optima.set(p, i, tmpMat.get(p % nRow, i % nCol));
      }
    }
    
    double* SD = new double [_selectTraitDimension];
    
    for (int i = 0; i < _selectTraitDimension; ++i) {
      SD[i] = 0;
    }
    
    // check if SD is taken in a reference patch instead of the whole pop
    if (_std_rate_reference_patch > -1) {
      
      if( _popPtr->getPatch(_std_rate_reference_patch)->size(OFFSx) != 0 )
        addPhenotypicSD(_std_rate_reference_patch, SD);
    
    } else {
      // compute SD as the mean within-patch SD
      
      unsigned int cnt = 0;
      
      //get SD only in extant demes, to avoid nans
      for(unsigned int i = 0; i < _popPtr->getPatchNbr(); ++i) {
        if (_popPtr->getPatch(i)->size(OFFSx) != 0 ) {
          cnt++;
          addPhenotypicSD(i, SD);
        }
      }
      
      //compute mean within-patch phenotypic standard deviation:
      for (int i = 0; i < _selectTraitDimension; ++i) {
        SD[i]/= cnt;
        
      }
    } //end if
    
    //multiply the per-trait rates of change by SD:
    for (int p = 0; p < _popPtr->getPatchNbr(); ++p) {
    for (int i = 0; i < _selectTraitDimension; ++i){
        _rate_of_change_local_optima.multi(p, i, SD[i]);
    }
    
    }
    //log the rates in the simulation log file:
    SIMenv::MainSim->_FileServices.log("#selection_local_optima_rate_change " +
                                       _rate_of_change_local_optima.to_string());
    
    //compute the change of local optima for current generation:
    changeLocalOptima();
    
    //now reset the function pointer to changeLocalOptima() for next generation:
    _setNewLocalOptima = &LCE_Selection_base::changeLocalOptima;
    
    delete [] SD;
  }
}
// ----------------------------------------------------------------------------------------
// LCE_Selection::set_std_rate_of_change
// ----------------------------------------------------------------------------------------
void LCE_Selection_base::addPhenotypicSD (unsigned int deme, double *stDev)
{
  Patch *patch = _popPtr->getPatch(deme);
  Individual* ind;
  unsigned int table_size = patch->size(OFFSx);
  double* _phe;
  
  double **phenot = new double* [_selectTraitDimension];

  for (int i = 0; i < _selectTraitDimension; ++i) {
    
    phenot[i] = new double [table_size];
    
  }
  
  unsigned int pos = 0;
  
  for (unsigned int j = 0; j < patch->size(FEM, OFFSx) && pos < table_size; ++j) {
    
    ind = patch->get(FEM, OFFSx, j);
    _phe = (double*)ind->getTraitValue(_LCELinkedTraitIndex);
    
    for (int i = 0; i < _selectTraitDimension; ++i)
      phenot[i][pos] = _phe[_selectTraitMapping[i]];
    
    pos++;
    
  }
  
  for (unsigned int j = 0; j < patch->size(MAL, OFFSx) && pos < table_size; ++j) {
    
    ind = patch->get(MAL, OFFSx, j);
    _phe = (double*)ind->getTraitValue(_LCELinkedTraitIndex);
    
    for (int i = 0; i < _selectTraitDimension; ++i)
      phenot[i][pos] = _phe[_selectTraitMapping[i]];
    
    pos++;
    
  }
    
  assert(pos == table_size);
  
  for (int i = 0; i < _selectTraitDimension; ++i) {
    stDev[i] += sqrt( my_variance_with_fixed_mean( phenot[i], table_size, my_mean(phenot[i], table_size) ) );
    delete [] phenot[i];
  }
  
  delete [] phenot;
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::setStatRecorders
// ----------------------------------------------------------------------------------------
bool LCE_SelectionSH::setStatRecorders (string& token)
{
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
  
  if(sub_token == "fitness") {
    add("Mean population fitness","fitness.mean",ALL,0,0,&LCE_SelectionSH::getMeanFitness,0,0,0);
    add("Mean population fitness","fitness.outb",ALL,0,0,0,&LCE_SelectionSH::getFitness,0,0);
    add("Mean population fitness","fitness.outw",ALL,1,0,0,&LCE_SelectionSH::getFitness,0,0);
    add("Mean population fitness","fitness.hsib",ALL,2,0,0,&LCE_SelectionSH::getFitness,0,0);
    add("Mean population fitness","fitness.fsib",ALL,3,0,0,&LCE_SelectionSH::getFitness,0,0);
    add("Mean population fitness","fitness.self",ALL,4,0,0,&LCE_SelectionSH::getFitness,0,0);
  } else if(sub_token == "survival") {
    add("Mean offspring survival","survival.outb",ALL,0,0,0,&LCE_SelectionSH::getSurvival,0,0);
    add("Mean offspring survival","survival.outw",ALL,1,0,0,&LCE_SelectionSH::getSurvival,0,0);
    add("Mean offspring survival","survival.hsib",ALL,2,0,0,&LCE_SelectionSH::getSurvival,0,0);
    add("Mean offspring survival","survival.fsib",ALL,3,0,0,&LCE_SelectionSH::getSurvival,0,0);
    add("Mean offspring survival","survival.self",ALL,4,0,0,&LCE_SelectionSH::getSurvival,0,0);
  } else if(sub_token == "fitness.prop") {
    add("Proportion of b/n demes outbreds","prop.outb",ALL,0,0,0,&LCE_SelectionSH::getPedProp,0,0);
    add("Proportion of w/n demes outbreds","prop.outw",ALL,1,0,0,&LCE_SelectionSH::getPedProp,0,0);
    add("Proportion of half-sib crossings","prop.hsib",ALL,2,0,0,&LCE_SelectionSH::getPedProp,0,0);
    add("Proportion of full-sib crossings","prop.fsib",ALL,3,0,0,&LCE_SelectionSH::getPedProp,0,0);
    add("Proportion of selfed progeny","prop.self",ALL,4,0,0,&LCE_SelectionSH::getPedProp,0,0);
    
  } else if(sub_token == "fitness.patch") {
    
    addMeanPerPatch(AGE);  
    
  } else if(sub_token == "fitness.var.patch") {
    
    addVarPerPatch(AGE);
    
  } else return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::addMeanPerPatch
// ----------------------------------------------------------------------------------------
void LCE_SelectionSH::addMeanPerPatch (age_t AGE)
{
  unsigned int patchNbr = _pop->getPatchNbr();
  
  if (AGE == ALL) {
    addMeanPerPatch(ADULTS);
    addMeanPerPatch(OFFSPRG);
    return;
  }
  
  string suffix = (AGE == ADULTS ? "adlt.":"off."); //at this stage, AGE != ALL
  string name = suffix + "W.avg.p";
  string long_name = "Mean fitness in patch ";
  string patch;

  void (LCE_SelectionSH::* setter) (void) = (AGE == ADULTS ?
                                             &LCE_SelectionSH::setAdultTable : 
                                             &LCE_SelectionSH::setOffsprgTable);

  unsigned int int_agex = static_cast<age_idx> ((AGE == ADULTS ? ADLTx : OFFSx));

  //first patch, gets the data table setter:
  add(long_name + "1", name + "1", AGE, 0, int_agex, 
      0,0,&LCE_SelectionSH::getMeanPatchFitness, setter);

  for(unsigned int p = 1; p < patchNbr; p++) {
    patch = tstring::int2str(p+1);
    add(long_name + patch, name + patch, AGE, p, int_agex,
        0,0,&LCE_SelectionSH::getMeanPatchFitness,0);
  }
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::addVarPerPatch
// ----------------------------------------------------------------------------------------
void LCE_SelectionSH::addVarPerPatch (age_t AGE)
{
  unsigned int patchNbr = _pop->getPatchNbr();
  
  if (AGE == ALL) {
    addVarPerPatch(ADULTS);
    addVarPerPatch(OFFSPRG);
    return;
  }
  
  string suffix = (AGE == ADULTS ? "adlt.":"off."); //at this stage, AGE != ALL
  string name = suffix + "W.var.p";
  string long_name = "Var fitness in patch ";
  string patch;

  void (LCE_SelectionSH::* setter) (void) = (AGE == ADULTS ?
                                             &LCE_SelectionSH::setAdultTable : 
                                             &LCE_SelectionSH::setOffsprgTable);
  
  unsigned int int_agex = static_cast<age_idx> ((AGE == ADULTS ? ADLTx : OFFSx));
  
  //first patch, gets the data table setter:
  add(long_name + "1", name + "1", AGE, 0, int_agex, 
      0,0,&LCE_SelectionSH::getVarPatchFitness, setter);
  
  for(unsigned int p = 1; p < patchNbr; p++) {
    patch = tstring::int2str(p+1);
    add(long_name + patch, name + patch, AGE, p, int_agex,
        0,0,&LCE_SelectionSH::getVarPatchFitness,0);
  }
}
// ----------------------------------------------------------------------------------------
// setDataTable
// ----------------------------------------------------------------------------------------
void LCE_SelectionSH::setDataTable(age_t AGE) 
{
  if(_table_set_age == AGE 
     && _table_set_gen == _pop->getCurrentGeneration()
     && _table_set_repl == _pop->getCurrentReplicate()
     ) return;
  
  unsigned int patchNbr = _pop->getPatchNbr();

  if(_phenoTable.size() != patchNbr) {
    if(_phenoTable.size() < patchNbr) {
      while (_phenoTable.size() < patchNbr)
        _phenoTable.push_back(vector<double>());
    } else {
      while (_phenoTable.size() > patchNbr) {
        _phenoTable.pop_back();
      }
    }
  }

  for(unsigned int i = 0; i < patchNbr; ++i) {
    _phenoTable[i].assign(_pop->size(AGE, i),0);
  }
    
  Patch* patch;
  
  age_idx age = (AGE == ADULTS ? ADLTx : OFFSx);
  
  for(unsigned int i = 0, n; i < patchNbr; i++) {
    
    
    patch = _pop->getPatch(i);
    
    
    if( !_SHLinkedEvent->_is_absolute ) {
      if(_SHLinkedEvent->_is_local)
        _SHLinkedEvent->setScalingFactorLocal(age, i);
      else
        _SHLinkedEvent->setScalingFactorGlobal(age, i);
    }
    
    n = 0;
    
    for(unsigned int j = 0, size = patch->size(FEM, age); 
        j < size && n < _phenoTable[i].size(); 
        j++)
    {
      _phenoTable[i][n++] = _SHLinkedEvent->getFitness( patch->get(FEM, age, j), i);
    }
    
    for(unsigned int j = 0, size = patch->size(MAL, age); 
        j < size && n < _phenoTable[i].size(); 
        j++)
    {
      _phenoTable[i][n++] = _SHLinkedEvent->getFitness( patch->get(MAL, age, j), i);
    }
     
    
    if (n != _phenoTable[i].size()) {
      fatal("problem while recording fitness trait values; size counter doesn't match table size.\n");
    }
  }
  
  _table_set_age  = AGE;
  _table_set_gen  = _pop->getCurrentGeneration();
  _table_set_repl = _pop->getCurrentReplicate();
  
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::getMeanPatchFitness
// ----------------------------------------------------------------------------------------
double LCE_SelectionSH::getMeanPatchFitness (unsigned int i, unsigned int int_agex)
{
  age_idx age = static_cast<age_idx> (int_agex);
  unsigned int patch_size = _pop->getPatchPtr(i)->size(age);

  assert(patch_size == _phenoTable[i].size());
  
  if(patch_size == 0) return (nanf("NULL"));
  
  return getMeanPatchFitness(i);
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::getMeanPatchFitness
// ----------------------------------------------------------------------------------------
double LCE_SelectionSH::getMeanPatchFitness (unsigned int i)
{
  double mean = 0;
  unsigned int size = _phenoTable[i].size();
  
  for(unsigned int j = 0; j < size; j++)
    mean += _phenoTable[i][j];
  
  return mean/size;
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionSH::getVarPatchFitness
// ----------------------------------------------------------------------------------------
double LCE_SelectionSH::getVarPatchFitness (unsigned int i, unsigned int int_agex)
{
  age_idx age = static_cast<age_idx> (int_agex);
  unsigned int patch_size = _pop->getPatchPtr(i)->size(age);
  
  assert(patch_size == _phenoTable[i].size());
  
  if(patch_size == 0) return nanf("NULL");
  
  double mean = getMeanPatchFitness(i);
  double var = 0;
  
  for(unsigned int j = 0; j < patch_size; j++) {
    
    var += pow(_phenoTable[i][j] - mean, 2.0);
  }
    
  return var/patch_size;
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionFH::FHwrite
// ----------------------------------------------------------------------------------------
void LCE_SelectionFH::FHwrite()
{
  unsigned int num_traits = _FHLinkedEvent->_TraitIndices.size();
  
  std::string filename = get_filename();
  
  std::ofstream FILE (filename.c_str(), ios::out);
  
  if(!FILE) fatal("could not open \"%s\" output file!!\n",filename.c_str());

  FILE<<"pop";
  
  for (unsigned int i = 0; i < num_traits; ++i) {
    FILE<<" trait"<< tstring::int2str(i+1);
  }
  
  FILE<< " age isMigrant"<<endl;
  
  
  Patch* patch;
  
  for(unsigned int i = 0; i < _pop->getPatchNbr(); ++i ) {
    
    patch = _pop->getPatch(i);
    
    if (patch->size(FEM, OFFSx) != 0) print(FILE, FEM, OFFSx, i, patch, num_traits);
    if (patch->size(MAL, OFFSx) != 0) print(FILE, MAL, OFFSx, i, patch, num_traits);
    
    if (patch->size(FEM, ADLTx) != 0) print(FILE, FEM, ADLTx, i, patch, num_traits);
    if (patch->size(MAL, ADLTx) != 0) print(FILE, MAL, ADLTx, i, patch, num_traits);
    
  }
 
  
  FILE.close();
}
// ----------------------------------------------------------------------------------------
// LCE_SelectionFH::print
// ----------------------------------------------------------------------------------------
void LCE_SelectionFH::print(ofstream& FH, sex_t SEX, age_idx AGE, unsigned int p, Patch* patch, unsigned int ntraits)
{
  Individual* ind = 0;
  
  for (unsigned int i = 0; i < patch->size(SEX, AGE); ++i) {
    
    ind = patch->get(SEX, AGE, i);
    
    FH<<p+1;
    
    for(unsigned int j = 0; j < ntraits; ++j) 
      FH<<" "<<(_FHLinkedEvent->*_FHLinkedEvent->_getRawFitness[j])(ind, p, _FHLinkedEvent->_TraitIndices[j]);
  
    FH<<" "<<ind->getAge()<< " "<< (p == ind->getHome() ? 0 : 1) <<endl;
  }
}

