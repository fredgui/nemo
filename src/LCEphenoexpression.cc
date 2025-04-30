/*
 *  @file LCEphenoexpression.cc
 *  Nemo2
 *
 *   Copyright (C) 2023-2024 Max Schmid, Frederic Guillaume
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
 *  @author Max
 */
#include "simenv.h"
#include "LCEselection.h"
#include "LCEphenoexpression.h"
#include "ttquanti.h"
#include "utils.h"
#include "output.h"

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------

//                          LCE_PhenotypeExpression

// ----------------------------------------------------------------------------------------
// ----------------------------------------------------------------------------------------

LCE_PhenotypeExpression::LCE_PhenotypeExpression ( ) : LifeCycleEvent("phenotype_expression","quant"),
    _num_trait(0),
    _e_copy_trait_optimum_value(0),
    _QuantiProto(0),
    _g1_evolves(0),
    _g2_evolves(0),
    _do_change_cue(0),
    _is_labile(0),
    _set_phenotype_func(0),
    _get_env_cue_func(0)
 {

  ParamUpdater<LCE_PhenotypeExpression> *updater;
  
  // mandatory parameter
  updater = new ParamUpdater<LCE_PhenotypeExpression>(&LCE_PhenotypeExpression::set_env_cue);
  add_parameter("pheno_plastic_e_value", MAT, true, false, 0, 0, updater); // environmental cue for phenotype expression

  updater = new ParamUpdater<LCE_PhenotypeExpression>(&LCE_PhenotypeExpression::setParameters);
  add_parameter("pheno_plastic_g0_quanti_trait", INT, true, false, 0, 0, updater); // link to quantitative trait (trait index)

  // non-mandatory parameters
  add_parameter("pheno_plastic_e_is_selection_optimum_value", BOOL, false, false, 0, 0, updater);
  add_parameter("pheno_plastic_e_rate_change", MAT, false, false,0,0,updater);
  add_parameter("pheno_plastic_e_noise",MAT, false, false,0,0,updater);
  add_parameter("pheno_plastic_is_labile", BOOL, false, false, 0, 0, 0);  // FALSE - developmental plasticity
    
  // NOR - QUANTITATIVE TRAITS ----------------------------------------------------
  add_parameter("pheno_plastic_g1_value", DBL, false, false, 0, 0, updater); // only with constant plasticity
  add_parameter("pheno_plastic_g1_quanti_trait", INT, false, false, 0, 0, updater); // link to quantitative trait (trait index)
  add_parameter("pheno_plastic_g2_value", DBL, false, false, 0, 0, updater); // only with evolving plasticity
  add_parameter("pheno_plastic_g2_quanti_trait", INT, false, false, 0, 0, updater); // link to quantitative trait (trait index)

 }

// ----------------------------------------------------------------------------------------

// LCE_PhenotypeExpression::setParameters

// ----------------------------------------------------------------------------------------

bool LCE_PhenotypeExpression::setParameters ( )

{

  _QuantiProto = dynamic_cast<TProtoQuanti*> ( _popPtr->getTraitPrototype("quant"));

  // ...........................................................................
  // dimension of the NOR, how many g0's?
  if(!set_g_value_matrix(_paramSet->get_param("pheno_plastic_g0_quanti_trait") , _g0_linked_index))
    return false;

  if(!check_g_index_matrix(_paramSet->get_param("pheno_plastic_g0_quanti_trait") , _g0_linked_index))
    return false;

  _num_trait = _g0_linked_index.length();

  // check if g1 evolves:
  if(_paramSet->isSet("pheno_plastic_g1_quanti_trait")) {

    if(!set_g_value_matrix(_paramSet->get_param("pheno_plastic_g1_quanti_trait") , _g1_linked_index)) {

      return false;

    } else {

      if(!check_g_index_matrix(_paramSet->get_param("pheno_plastic_g1_quanti_trait") , _g1_linked_index)) return false;

      _g1_evolves = true;
    }

    if( _g1_linked_index.length() != _num_trait)
      return error("phenotype_expression::the number of evolving n-o-r (g1) should be equal to the number of g0 linked traits.\n");

  } else {
    _g1_evolves = false;
  }

  // check if g2 evolves;
  if(_paramSet->isSet("pheno_plastic_g2_quanti_trait")) {
     if(!set_g_value_matrix(_paramSet->get_param("pheno_plastic_g2_quanti_trait") , _g2_linked_index)) {

         return false;

     } else {

       if(!check_g_index_matrix(_paramSet->get_param("pheno_plastic_g2_quanti_trait") , _g2_linked_index)) return false;

       _g2_evolves = true;
     }

     if( _g2_linked_index.length() != _num_trait)
       return error("phenotype_expression::the number of evolving g2-values should be equal to the number of g0 linked traits.\n");

   } else {
     _g2_evolves = false;
   }

  //// FIXED NOR
  // G!
  if(_paramSet->isSet("pheno_plastic_g1_value")) {

    if(_g1_evolves)

      warning("phenotype_expression::parameter \"pheno_plastic_g1_value\" is set but g1 evolves. Fixed g1 values will be ignored.\n");

    else {

      if(!set_g_value_matrix(_paramSet->get_param("pheno_plastic_g1_value"), _g1_values))
        return false;

      if(_g1_values.length() != _num_trait)
        return error("phenotype_expression::the number of slope values (g1) should be equal to the number of g0 linked traits.\n");
    }
  }
  else
    if(!_g1_evolves) {

    return error("phenotype_expression::the slope values (g1) of the modelled n-o-r are missing.\n");

  }

  // G2
  if(_paramSet->isSet("pheno_plastic_g2_value")) {

    if(_g2_evolves)

      warning("phenotype_expression::parameter \"pheno_plastic_g2_value\" is set but g2 evolves. Fixed g2 values will be ignored.\n");

    else {

      if(!set_g_value_matrix(_paramSet->get_param("pheno_plastic_g2_value"), _g2_values))
        return false;

      if(_g2_values.length() != _num_trait)
        return error("phenotype_expression::the number of reference values (g2) should be equal to the number of g0 linked traits.\n");
    }
  }
  else
    if(!_g2_evolves) {

    warning("phenotype_expression::reference values (g2) of the n-o-r modeled are set to 0 by default.\n");

    _g2_values.reset(1, _num_trait, 0.0);
  }

  if(_g1_evolves) {

    if(_g2_evolves)
      _set_phenotype_func = &LCE_PhenotypeExpression::set_phenot_g1_g2_evol;
    else
      _set_phenotype_func = &LCE_PhenotypeExpression::set_phenot_g1_evol;

  } else if(_g2_evolves) {

    _set_phenotype_func = &LCE_PhenotypeExpression::set_phenot_g2_evol;

  } else
    _set_phenotype_func = &LCE_PhenotypeExpression::set_phenot_no_evol;



  TMatrix tmp_mat;

  // ...........................................................................
  // plastic_e_value - the environmental cue(s) "e" relevant for phenotype expression

  if(!set_env_cue()) return false;

  // ...........................................................................
  // plastic_e_value_noise - the reliability of the environmental cue(s) "e"
  if(get_parameter("pheno_plastic_e_noise")->isSet() ){
      
    _e_noise.reset(_popPtr->getPatchNbr(), _num_trait);

    _paramSet->getMatrix("pheno_plastic_e_noise", &tmp_mat);

    if( !setSpatialMatrix("pheno_plastic_e_noise", "\"pheno_plastic_traits\"", &tmp_mat, &_e_noise,
        (unsigned)_num_trait, _popPtr->getPatchNbr(), false) )
      return false;
      
    _get_env_cue_func = &LCE_PhenotypeExpression::get_env_cue_noise;

  } else {

    _get_env_cue_func = &LCE_PhenotypeExpression::get_env_cue_no_noise;

    _e_noise.reset(_popPtr->getPatchNbr(), _num_trait, 0.0);
  }

  // ...........................................................................
  // plastic_e_value_change_rate - the rate of change for the environmental cue(s) "e"
  if(get_parameter("pheno_plastic_e_rate_change")->isSet() ){

    _e_rate.reset(_popPtr->getPatchNbr(), (unsigned)_num_trait);

    _paramSet->getMatrix("pheno_plastic_e_rate_change", &tmp_mat);

    if( !setSpatialMatrix("pheno_plastic_e_rate_change", "\"pheno_plastic_traits\"", &tmp_mat, &_e_rate,
        (unsigned)_num_trait, _popPtr->getPatchNbr(), false) )
      return false;

    _do_change_cue = true;

  } else {

    _e_rate.reset(_popPtr->getPatchNbr(), (unsigned)_num_trait, 0.0);

    _do_change_cue = false;
  }

  // set matrix of environmental gains   ..................................................
  // to keep track of the change of environmental cues

  if(get_parameter("pheno_plastic_e_is_selection_optimum_value")->isSet()) {

    _e_copy_trait_optimum_value = get_parameter_value("pheno_plastic_e_is_selection_optimum_value");

  } else {
    _e_copy_trait_optimum_value = false;
  }

  // labile plasticity ? ------------------------------------------------------------------
  if(_paramSet->isSet("pheno_plastic_is_labile")) {
    _is_labile = _paramSet->getValue("pheno_plastic_is_labile");
  }
  else {
    _is_labile = false;
  }

  return true;

}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_g_index_matrix
// ----------------------------------------------------------------------------------------
bool LCE_PhenotypeExpression::set_g_value_matrix (Param* param, TMatrix& mat)
{
  if( param->isMatrix() ) {

    param->getMatrix(&mat);

    if(mat.nrows() > 1)
      return error("phenotype_expression::the array of trait indices for the n-o-r parameters should have one row only\n.");

    if(mat.ncols() > _QuantiProto->get_num_traits())
      return error("phenotype_expression::the number of trait indices in \"%s\" is larger than the number of quantitative traits.\n", param->getName().c_str());
  }
  else
  {
    mat.reset(1,1, param->getValue());
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_g_index_matrix
// ----------------------------------------------------------------------------------------
bool LCE_PhenotypeExpression::check_g_index_matrix (Param* param, TMatrix& mat)
{

  for(unsigned int t = 0; t < mat.length(); ++t) {
    if( mat.get(0,t) > _QuantiProto->get_num_traits() || mat.get(0,t) < 1)
      return error("phenotype_expression::quanti trait index %i provided in \"%s\" is not valid. It must be > 0 and not higher than the number of \"quanti_traits\".\n",
          (unsigned int)mat.get(0,t), param->getName().c_str());
    // the index must be zero-based => deduce 1 from input index values:
    mat.minus(0, t, 1.0);
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_env_cue
// ----------------------------------------------------------------------------------------
bool LCE_PhenotypeExpression::set_env_cue()
{
  TMatrix tmp_mat;

  _env_cue.reset(_popPtr->getPatchNbr(), _num_trait);

  _paramSet->getMatrix("pheno_plastic_e_value", &tmp_mat);

  if( !setSpatialMatrix("pheno_plastic_e_value", "\"pheno_plastic_traits\"", &tmp_mat, &_env_cue,
      (unsigned)_num_trait, _popPtr->getPatchNbr(), false) )
    return false;

  return true;
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::execute
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::execute()

{

  unsigned int stage_nb = _popPtr->getNumAgeClasses();

  age_idx age;

  Patch *patch;

  if(_popPtr->getCurrentGeneration() == 1){

    // reset the e values to their original values for a new replicate
    set_env_cue();

  }

  if(_e_copy_trait_optimum_value) {

    // set the cue _e_ equal to the local trait optima, which may change over time

    const TMatrix& trait_optima = dynamic_cast<LCE_Selection_base*>(SIMenv::MainSim->get_LCE("viability_selection"))->getLocalOptima();

    _env_cue.copy(trait_optima);

  } else

    if(_do_change_cue) {
      // apply rate of change to the e values
      for(unsigned int p = 0; p < _popPtr->getPatchNbr(); ++p) {
        for(unsigned int t = 0; t < _num_trait; ++t) {
          _env_cue.plus(p, t,_e_rate.get(p,t));
        }
      }
    }

  if(_is_labile) {

    // (re)set the individuals' phenotypes in all age classes
    for(unsigned int p = 0; p < _popPtr->getPatchNbr(); ++p)
    {
      patch = _popPtr->getPatch(p);

      for(unsigned int s = 0; s < stage_nb; ++s)
      {
        age = age_idx(s);

        setIndPhenotype (patch, FEM, age);

        setIndPhenotype (patch, MAL, age);

      }
    }
  } else {
    // Developmnental plasticity
    // set the phenotypes in the offspring only
    for(unsigned int p = 0; p < _popPtr->getPatchNbr(); ++p)
    {
      patch = _popPtr->getPatch(p);

      setIndPhenotype (patch, FEM, OFFSx);

      setIndPhenotype (patch, MAL, OFFSx);

    }
  }
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::setIndPhenotype
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::setIndPhenotype (Patch* patch, sex_t SEX, age_idx AGE)
{
  TTQuanti *trait;

  for(unsigned int i = 0; i < patch->size(SEX, AGE); ++i)
  {

    trait = dynamic_cast<TTQuanti*> (patch->get(SEX, AGE, i)->getTrait(_LCELinkedTraitIndex));

    (this->*_set_phenotype_func)(patch->getID(), trait);

  }
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::get_env_cue_no_noise
// ----------------------------------------------------------------------------------------
double LCE_PhenotypeExpression::get_env_cue_no_noise (unsigned int patch, unsigned int trait)
{
  return _env_cue.get(patch, trait);
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::get_env_cue_noise
// ----------------------------------------------------------------------------------------
double LCE_PhenotypeExpression::get_env_cue_noise (unsigned int patch, unsigned int trait)
{
  return _env_cue.get(patch, trait) + RAND::Gaussian(_e_noise.get(patch, trait));
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_phenot_no_evol
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::set_phenot_no_evol (unsigned int patch, TTQuanti* trait)
{
  double pheno = 0;
  for(unsigned int t = 0, ID0; t < _num_trait; ++t) {
    ID0 = _g0_linked_index.get(0,t);
    pheno = trait->get_phenotype(ID0) + _g1_values.get(0, t) *
            ( (this->*_get_env_cue_func)(patch, t) -  _g2_values.get(0, t) );
    trait->set_phenotype(ID0, pheno);
  }
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_phenot_g1_evol
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::set_phenot_g1_evol (unsigned int patch, TTQuanti* trait)
{
  double pheno = 0;
  for(unsigned int t = 0, ID0, ID1; t < _num_trait; ++t) {
    ID0 = _g0_linked_index.get(0,t);
    ID1 = _g1_linked_index.get(0,t);
    pheno = trait->get_phenotype(ID0) + trait->get_phenotype(ID1) *
            ( (this->*_get_env_cue_func)(patch, t) - _g2_values.get(0, t) );
    trait->set_phenotype(ID0, pheno);
  }
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_phenot_g2_evol
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::set_phenot_g2_evol (unsigned int patch, TTQuanti* trait)
{
  double pheno = 0;
  for(unsigned int t = 0, ID0, ID2; t < _num_trait; ++t) {
    ID0 = _g0_linked_index.get(0,t);
    ID2 = _g2_linked_index.get(0,t);
    pheno = trait->get_phenotype(ID0) + _g1_values.get(0, t) *
            ( (this->*_get_env_cue_func)(patch, t) - trait->get_phenotype(ID2) );
    trait->set_phenotype(ID0, pheno);
  }
}
// ----------------------------------------------------------------------------------------
// LCE_PhenotypeExpression::set_phenot_g1_g2_evol
// ----------------------------------------------------------------------------------------
void LCE_PhenotypeExpression::set_phenot_g1_g2_evol (unsigned int patch, TTQuanti* trait)
{
  double pheno = 0;
  for(unsigned int t = 0, ID0, ID1, ID2; t < _num_trait; ++t) {
    ID0 = _g0_linked_index.get(0,t);
    ID1 = _g1_linked_index.get(0,t);
    ID2 = _g2_linked_index.get(0,t);
    pheno = trait->get_phenotype(ID0) + trait->get_phenotype(ID1) *
            ( (this->*_get_env_cue_func)(patch, t) - trait->get_phenotype(ID2) );
    trait->set_phenotype(ID0, pheno);
  }
}



