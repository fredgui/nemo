/** $Id: LCEmainland.h,v 1.7 2006/08/23 01:06:15 fguillaume Exp $
*
*  @file LCEmainland.h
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
*  created on @date 30.12.2005
* 
*  @author fred
*/

#include <string>
#include <list>
#include <deque>
#include "lifecycleevent.h"
#include "param.h"
#include "individual.h"
#include "binarydataloader.h"
#include "stathandler.h"
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_vector.h>

class SimBuilder;

class LCE_MainlandIslandSH;

/** 
* @class LCE_Disperse_MainlandIsland
* Mainland-Island dispersal model with viability selection on the quantitative trait
**/
class LCE_Disperse_MainlandIsland: public LifeCycleEvent 
{
public:

  LCE_Disperse_MainlandIsland(SimBuilder* sim) : LifeCycleEvent("mainland_island_model","quant"),
    _immigr_rate(0.0),_kfem(0),_kmal(0),_srce_size(0),_trait_nb(0),_island_patch(0),_source(0), 
    _current_sim(sim),_mainland(0),_loader(),_selection_matrix(0),_gsl_selection_matrix(0),_diffs(0),
    _res1(0),_phe(0),_local_optima(0),_mean_fitness(0),_fitness(0),_max_fitness(0),_scale(0),_stats(0)
    { this->add_parameter("disperse_mainland_source",STR,true,false, 0,0);
      this->add_parameter("disperse_mainland_rate",DBL,true,true,0,1);
      this->add_parameter("disperse_mainland_selection_matrix",MAT,true,false,0,0);
      this->add_parameter("disperse_mainland_source_replicates",INT,false,false,0,0);
      this->add_parameter("disperse_mainland_source_replicate_digits",INT,false,false,0,0); }
  
  virtual ~LCE_Disperse_MainlandIsland();
  
  Individual* breed      (sex_t sex,double scaling_factor);
  void   loadMainland    (unsigned int c_repl, unsigned int repls);
  
  double getFitness      (Individual* ind);
  double getMeanFitness  ( ) {return _mean_fitness;}
  double getMaxFitness   ( ) {return _max_fitness;}
  double getFitnessScale ( ) {return _scale;}
  double getHybridFitness( ) {return _hybrid_fit;}
  double getLocalFitness ( ) {return _locals_fit;}
  double getImmigrFitness( ) {return _immigr_fit;}
  double getHybridNB     ( ) {return _nb_hybrids;}
  double getLocalNB      ( ) {return _nb_locals;}
  double getSurvHybrids  ( ) {return _surv_hybrids;}
  double getSurvLocals   ( ) {return _surv_locals;}
  double getOD1          ( ) {return _OD1;}
  double getOD2          ( ) {return _OD2;}
  double getHybridFreq   ( ) {return _freq_hybrids;}
  double getLocalFreq    ( ) {return _freq_locals;}
  double getImmigrFreq   ( ) {return _freq_immigr;}
  
  ///@name Implementations
  ///@{
  virtual void init(Metapop* popPtr);
  virtual void execute ( );
  virtual LCE_Disperse_MainlandIsland* clone () {return new LCE_Disperse_MainlandIsland(_current_sim);}
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader );
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return POSTDISP;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  ///}
private:
  
  double _immigr_rate;
  unsigned int _kfem, _kmal, _srce_size, _trait_nb;
  
  Patch* _island_patch;
  
  deque<Individual*> _source;
  
  SimBuilder* _current_sim;
  
  Metapop* _mainland;
  
  BinaryDataLoader _loader;
  
  std::string _source_name;
  /**The number of source files, each file being a different replicate of the source population. Used to 
    automatically build the source filename.**/
  unsigned int _source_replicates;
  /**Number of digits in the replicate counter filename extension.*/
  unsigned int _source_replicate_digits;
  
  TMatrix* _selection_matrix;
  gsl_matrix *_gsl_selection_matrix;
  gsl_vector *_diffs, *_res1;
  
  double *_phe, *_local_optima, _fitness, _max_fitness, _scale;
  double _mean_fitness, _locals_fit, _hybrid_fit, _immigr_fit;
  double _nb_immigr, _nb_locals, _nb_hybrids, _surv_immigr, _surv_hybrids, _surv_locals;
  double _freq_immigr, _freq_hybrids, _freq_locals, _OD1, _OD2;
  LCE_MainlandIslandSH* _stats; //to get the mean fitness
};
/**
 * @class LCE_MainlandIslandSH
 * the StatHandler for the Mainland-Island model
 **/
class LCE_MainlandIslandSH : public StatHandler<LCE_MainlandIslandSH> {
  
  LCE_Disperse_MainlandIsland* _event;
  
  double _locals_fit, _hybrid_fit, _OD;
public:
    
  LCE_MainlandIslandSH (LCE_Disperse_MainlandIsland* LCE) : _event(LCE),
    _locals_fit(0), _hybrid_fit(0), _OD(0) {}
  
  virtual ~LCE_MainlandIslandSH() {}
  
  virtual bool      setStatRecorders (std::string& token);
  
  void              setStats         ( );
  double            getMeanFitness   ( ) {return _event->getMeanFitness();} 
  double        getMeanHybridFitness ( ) {return _event->getHybridFitness();}
  double        getMeanLocalsFitness ( ) {return _event->getLocalFitness();}
  double        getMeanImmigrFitness ( ) {return _event->getImmigrFitness();}
  double            getOD1           ( ) {return _event->getOD1();}
  double            getOD2           ( ) {return _event->getOD2();}
  double            getMaxFitness    ( ) {return _event->getMaxFitness();}
  double            getFitnessScale  ( ) {return _event->getFitnessScale();}
  double            getHybridFreq    ( ) {return _event->getHybridFreq();}
  double            getLocalFreq     ( ) {return _event->getLocalFreq();}
  double            getImmigrFreq    ( ) {return _event->getImmigrFreq();}
};

class LCE_MainlandSH;
/** 
* @class LCE_Mainland
* Mainland dispersal model
**/
class LCE_Mainland: public LifeCycleEvent 
{
public:
  LCE_Mainland() : LifeCycleEvent("mainland_selection","quant"), 
  _kfem(0),_kmal(0),_thePatch(0),_selection_matrix(0),_gsl_selection_matrix(0),
  _diffs(0), _res1(0),_phe(0),_local_optima(0),_mean_fitness(0),_fitness(0),_stats(0)
  {this->add_parameter("mainland_selection_matrix",MAT,true,false,0,0);}
  
  virtual ~LCE_Mainland();
  
  virtual void init(Metapop* popPtr);
  
  virtual void execute ( );
  
  virtual LCE_Mainland* clone () {return new LCE_Mainland();}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  
  Individual* breed(sex_t sex);
  
  //SimComponent overrides:
  virtual void loadFileServices ( FileServices* loader ) {}
  
  virtual void loadStatServices ( StatServices* loader );
  
  double getFitness      (Individual* ind);
  double getMeanFitness ( ) {return _mean_fitness;}
  
private:
  
  unsigned int _kfem, _kmal, _trait_nb;
  Patch* _thePatch;
  
  TMatrix* _selection_matrix;
  gsl_matrix *_gsl_selection_matrix;
  gsl_vector *_diffs, *_res1;

  double *_phe,*_local_optima,_mean_fitness,_fitness;
  LCE_MainlandSH* _stats; //to get the mean fitness
};

class LCE_MainlandSH : public StatHandler<LCE_MainlandSH> {
  
  LCE_Mainland* _event;
  
public:
    
  LCE_MainlandSH (LCE_Mainland* LCE) : _event(LCE) { }
  
  virtual ~LCE_MainlandSH() {}

  virtual bool      setStatRecorders (std::string& token);
  
  double            getMeanFitness   () {return _event->getMeanFitness();}
};
