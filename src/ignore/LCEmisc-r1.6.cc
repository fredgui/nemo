/** $Id: LCEmisc.cc,v 1.6 2007/04/05 20:53:42 freg Exp $
*
*  @file LCEmisc.cc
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
*  created on @date 16.06.2005
* 
*  @author fred
*/

#include <iostream>
#include <iomanip>
#include <fstream>
#include <cmath>
#include "LCEmisc.h"
#include "metapop.h"
#include "stat_rec.h"
#include "stathandler.cc"
#include "Uniform.h"
#include "output.h"

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_FileServicesNotifier ********/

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

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_StatServiceNotifier ********/

//-----------------------------------------------------------------------------
// LCE_StatServiceNotifier
//-----------------------------------------------------------------------------
LCE_StatServiceNotifier::LCE_StatServiceNotifier ()
: LifeCycleEvent("save_stats",""), _service(0)
{
  this->add_parameter("stat",STR,true,false,0,0);
  this->add_parameter("stat_log_time",INT,true,false,0,0);
  this->add_parameter("stat_dir",STR,false,false,0,0);
}
//-----------------------------------------------------------------------------
// loadStatServices
//-----------------------------------------------------------------------------
void LCE_StatServiceNotifier::loadStatServices ( StatServices* loader )
{
  _service = loader;
  _fileHandler.set_statService(loader);
  if(!get_paramset()->isSet())
    error("LCE_StatServiceNotifier::loadStatServices:stat params are not set!\n");
  _service->set(_arg,_occurrence);
  loader->attach(&_statHandler);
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
//-----------------------------------------------------------------------------
// init
//-----------------------------------------------------------------------------
void LCE_StatServiceNotifier::init (Metapop* popPtr)
{
  LifeCycleEvent::init(popPtr);
  
  _arg = _paramSet->getArg("stat");
  _occurrence = (unsigned int)_paramSet->getValue("stat_log_time");
  _dir = _paramSet->getArg("stat_dir");

  _fileHandler.set(true, false, 1,
                   popPtr->getGenerations(),
                   this->get_rank(),
                   _dir);
}

double LCE_StatSH::get_isAlive () {return (double)_pop->isAlive();}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/
//
//                               ******** LCE_StatFH ********/
//
// ----------------------------------------------------------------------------------------
// LCE_StatFH::init
// ----------------------------------------------------------------------------------------
bool LCE_StatFH::ifExist()
{  
  bool status = true;
  ifstream ifExist1, ifExist2;
  ifExist1.setstate(ios::failbit);
  ifExist2.setstate(ios::failbit);
  
   //check if the basefilename is already used on disk:
  string filename = get_path() + get_service()->getBaseFileName() + ".txt";
  
  ifExist1.open(filename.c_str(),ios::in);
    
  if(ifExist1.is_open()) {
    warning("filename \"%s\" used by \"%s\"\n",get_service()->getBaseFileName().c_str(),filename.c_str());
    ifExist1.close();
    status = false;
  }

  filename = get_path() + get_service()->getBaseFileName() + "_bygen.txt";
  
  ifExist2.open(filename.c_str(),ios::in);
  
  if(ifExist2.is_open()) {
    warning("filename \"%s\" used by \"%s\"\n",get_service()->getBaseFileName().c_str(),filename.c_str());
    ifExist2.close();
    status = false;
  }
  
  return status;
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
  
  if(_statService->get_pop_ptr()->getCurrentReplicate() == 1) {
    
    FH.open(filename.c_str(),ios::trunc);    
    
    if(!FH) fatal("LCE_StatFH::FHwrite:: could not open stat output file \"%s\"\n",filename.c_str());
    
    //print the first row with stat headers:
    FH.width(12);
    FH.setf(ios::left,ios::adjustfield);
    FH<<"replicate"<<"\t";
    FH.width(12);
    FH<<"generation";
    
    //print the stat names:
    _statService->printStatHeaders(FH, FLAT);
    
    //next rows:
    FH<<endl;
    
  } else {
    
    FH.open(filename.c_str(),ios::app);
    
    if(!FH) fatal("LCE_StatFH::FHwrite:: could not open stat output file \"%s\"\n",filename.c_str());
  }

  unsigned int gen_index = 1;
  unsigned int current_repl = _statService->get_pop_ptr()->getCurrentReplicate();
  unsigned int logtime = _statService->getOccurrence();
  unsigned int gens = _statService->get_pop_ptr()->getGenerations();
  unsigned int nrows = (logtime > gens ? 1 : gens/logtime);
  
//  for(unsigned int i = 0; i < ncols; i++) {
    for(unsigned int j = 0; j < nrows; j++) {
      //val is ordered rows x cols, row = generation, col = replicate
      //we write: for 1st rpl all the stat for all the gen recorded, then we move to the next rpl.
      //print generation number:
      gen_index = _statService->getStatRecIndex(j);
      //if the generation at index j is null, all replicates crashed before that index
      if(gen_index != 0) {
        FH.width(12);
        FH.setf(ios::left,ios::adjustfield);
        FH<<setprecision(4);
        FH<<current_repl;
        FH<<"\t";
        FH.width(12);
        FH<<gen_index;
        
        _statService->printStatValue(FH,j,current_repl-1);
        
        FH<<endl;
      } else break; //break the stat loop, switch to the next column/replicate
    }
//  }
  FH.close();
  
  if(current_repl == _statService->get_pop_ptr()->getReplicates())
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
  
  if(!FH)  fatal("PrintStat:: could not open stat output file\n");
  
  //print the first row with stats headers:
  FH.width(12);
  FH.setf(ios::left,ios::adjustfield);
  FH<<"generation";
  
  //print the stat names:
  _statService->printStatHeaders(FH,(GEN | FLAT));
  
  FH<<endl;
  
  //next rows:
  unsigned int gen_index;
  unsigned int logtime = _statService->getOccurrence();
  unsigned int gens = _statService->get_pop_ptr()->getGenerations();
  unsigned int nrows = (logtime > gens ? 1 : gens/logtime);
  
  //val is ordered rows x cols, row = generation, col = replicate
  //we average values over rows
  _statService->setStatAverage();
  
  for(unsigned int i = 0; i < nrows; i++) {
    
    //print generation number:
    gen_index = _statService->getStatRecIndex(i);
    //if the index is null, all replicates crashed before that index
    if(gen_index != 0) {
      
      FH.width(12);
      FH.setf(ios::left,ios::adjustfield);
      FH<<setprecision(4);
      FH<<gen_index;
      
      _statService->printStatAverage(FH,i);
      
      FH<<endl;
      
    } else break;
  }
  FH.close();
}


/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                           ******** LCE_Aging ********/

// ----------------------------------------------------------------------------------------
// LCE_Aging::execute
// ----------------------------------------------------------------------------------------
void LCE_Aging::execute ()
{  
#ifdef _DEBUG_
    message("LCE_Aging::execute (Patch nb: %i offsprg nb: %d adlt nb: %d)\n",_popPtr->getPatchNbr()
			,_popPtr->size( OFFSPRG ), _popPtr->size( ADULTS ));
#endif
  Patch *patch;
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
	patch->flush(ADLTx, _popPtr);
    
	//set the Patch extinction and age tags:
	if(patch->size(OFFSPRG) == 0) {
      patch->set_isExtinct(true);
      patch->set_age(0);
    } else {
      patch->set_isExtinct(false);
      patch->set_age( patch->get_age() + 1 );
    }
  }
  
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_Patch_Extinction ********/

//-----------------------------------------------------------------------------
// LCE_Patch_Extinction::execute
//-----------------------------------------------------------------------------
void LCE_Patch_Extinction::execute ()
{
#ifdef _DEBUG_
  message("LCE_Patch_Extinction::execute ");
  unsigned int cnt = 0;
#endif
  Patch *patch;
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
    
    patch = _popPtr->getPatch(i);
    
	if(RAND::Uniform() < _Xtion_rate) {
	  patch->flush(ADLTx, _popPtr);
	  patch->flush(OFFSx, _popPtr);
	  patch->set_isExtinct(true);
      patch->set_age(0);
	} 
    
#ifdef _DEBUG_
    cnt += (patch->get_isExtinct());
#endif
  }
#ifdef _DEBUG_
  message("(%i extinct patches)\n",cnt);
#endif  
}
//-----------------------------------------------------------------------------
// LCE_Patch_Extinction::init
//-----------------------------------------------------------------------------
void LCE_Patch_Extinction::init (Metapop* popPtr)
{
  LifeCycleEvent::init(popPtr);
  _Xtion_rate = this->get_parameter_value("extinction_rate");
}

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** LCE_Regulation ********/
// ----------------------------------------------------------------------------------------
// LCE_Regulation::execute
// ----------------------------------------------------------------------------------------
void LCE_Regulation::execute ()
{
  unsigned int ind, nbInd = 0;
  Patch* current_patch;
  
#ifdef _DEBUG_
  message("LCE_Regulation::execute (Patch nb: %i, offsprg nb: %i ",_popPtr->getPatchNbr(),_popPtr->size( OFFSPRG ));
#endif
  
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i ++) {
    
	current_patch = _popPtr->getPatch(i);
	
	//move the juveniles to the adult vector for next generation (here is competition)
	
	nbInd = 0;

    while(nbInd++ < current_patch->get_KFem() && current_patch->size(FEM, OFFSx) != 0) {
      
      ind = RAND::Uniform( current_patch->size(FEM, OFFSx) );
      
      current_patch->move(FEM, OFFSx, ADLTx, ind);
      
    }//end while for females
    
	nbInd = 0;
	
    while(nbInd++ < current_patch->get_KMal() && current_patch->size(MAL, OFFSx) != 0) {
	  
      ind = RAND::Uniform( current_patch->size(MAL, OFFSx) );
	  
      current_patch->move(MAL, OFFSx, ADLTx, ind);
      
	}//end while for males
    
	//trash the losers... what a hard world!!!
    current_patch->flush(OFFSx, _popPtr);
    
  }//end for patches
  
#ifdef _DEBUG_
  message("adults nb: %i)\n",_popPtr->size( ADULTS ));
#endif
  
}

#ifdef _QUANTI_
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                         ******** LCE_ViabilitySelection ********/

//-----------------------------------------------------------------------------
// LCE_ViabilitySelection::init
//-----------------------------------------------------------------------------
void LCE_ViabilitySelection::init(Metapop* popPtr)
{
  _LCELinkedTraitType = this->get_paramset()->getArg("viability_selection_trait");
  LifeCycleEvent::init(popPtr);
  
  double w11,w22,w12,det;
  if(_selection_vars == NULL) _selection_vars = new TMatrix();
  this->get_parameter("viability_selection_vars")->get_matrix(_selection_vars);
  //inversing the 2x2 matrix:
  w11 = _selection_vars->get(0,0);
  w22 = _selection_vars->get(0,1);
  w12 = _selection_vars->get(0,2) * sqrt(w11*w22); //rho*sd*sd
  det = 1.0/(w11*w22 - w12*w12);
  
  _w11 = w22*det;
  _w22 = w11*det;
  _w12 = -1.0*w12*det;
  
#ifdef _DEBUG_
  message("LCE_ViabilitySelection::init: inv.mat. w11=%.5f w22=%.5f w12=%.5f\n",_w11,_w22,_w12);
#endif
  
}
//-----------------------------------------------------------------------------
// LCE_ViabilitySelection::execute
//-----------------------------------------------------------------------------
void LCE_ViabilitySelection::execute ()
{
#ifdef _DEBUG_
  message("LCE_ViabilitySelection::execute\n");
#endif
  double *phenot;
  Patch* current_patch;
  
  for(unsigned int i = 0; i < _popPtr->getPatchNbr(); i++) {
	
	current_patch = _popPtr->getPatch(i);
	
	_optima = current_patch->getLocalOptima();
	
	for(unsigned int j = 0; j < current_patch->size(FEM,OFFSx); ++j) {
      
      phenot = (double*)current_patch->get(FEM,OFFSx,j)->getTraitValue(_LCELinkedTraitIndex);
  	  
	  if( !( RAND::Uniform() < fitness(phenot) ) ) {
		this->_popPtr->recycle( current_patch->get(FEM, OFFSx,j) );
		current_patch->remove(FEM, OFFSx, j);
		j--;
	  }
	}//end for females
	
	for(unsigned int j = 0; j < current_patch->size(MAL,OFFSx); ++j) {
      
      phenot = (double*)current_patch->get(MAL,OFFSx,j)->getTraitValue(_LCELinkedTraitIndex);
  	  
	  if( !( RAND::Uniform() < fitness(phenot) ) ) {
		this->_popPtr->recycle( current_patch->get(MAL, OFFSx,j) );
		current_patch->remove(MAL, OFFSx, j);
		j--;
	  }
	}//end for males
  }//end for patches
}
// ----------------------------------------------------------------------------------------
double LCE_ViabilitySelection::getGaussianFitness(Individual* ind)
{
  double res2;
  double* phenot = (double*)ind->getTraitValue(_LCELinkedTraitIndex);
  
  for(unsigned int i = 0; i < _trait_nb; i++)
    gsl_vector_set(_diffs, i, phenot[i] - _local_optima[i]);
  
  //(diff)T * W * diff:  
  //right partial product:
  gsl_blas_dsymv(CblasUpper, 1.0, _gsl_selection_matrix, _diffs, 0.0, _res1);
  //left product:
  gsl_blas_ddot(_diffs, _res1, &res2);
  
  return exp( -0.5 * res2 );
}

#endif


