/** $Id: stats_delet.cc,v 1.5 2007/03/21 18:52:08 freg Exp $
*
*  @file stats_delet.cc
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
*  Created on @date 23.01.2004
*  @author fred
 **/

#include <iostream>
#include <cmath>
#include "ttdeletmutations.h"
#include "output.h"

/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                        ******** Inbreeding analysis ********

// ----------------------------------------------------------------------------------------
// getMeanFecWithPatchMate
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getMeanFecWithPatchMate(bool HOME)
{
  double m_fec = 0;
  unsigned int nbfem = 0;

  if(HOME) {
    for(unsigned int i = 0; i<_pop->getPatchNbr(); ++i)
      for(unsigned int j = 0, size = _pop->getPatch(i)->size(FEM, ADLTx); j < size; ++j) {
        m_fec += _pop->getPatch(i)->get(FEM, ADLTx, j)->getFecWithHomePatchMate();
        nbfem += (_pop->getPatch(i)->get(FEM, ADLTx, j)->getMatings(1) != 0);
      }
  } else {
    for(unsigned int i = 0; i<_pop->getPatchNbr(); ++i)
      for(unsigned int j = 0, size = _pop->getPatch(i)->size(FEM, ADLTx); j < size; ++j) {
        m_fec += _pop->getPatch(i)->get(FEM, ADLTx, j)->getFecWithOtherPatchMate();
        nbfem += (_pop->getPatch(i)->get(FEM, ADLTx, j)->getMatings(0) != 0);
      }
  }
  return (nbfem != 0 ? (double) m_fec/nbfem : 0.0);
}
// ----------------------------------------------------------------------------------------
// getInbreedingCosts
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getInbreedingCosts()
{
  double Btheta = getMeanFecWithPatchMate(true);
  double Balpha = getMeanFecWithPatchMate(false);

  return (Balpha != 0 ? (1 - (Btheta/Balpha)): nanf("NULL"));
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                        ******** Viability analysis ********

// ----------------------------------------------------------------------------------------
// setViability
// ----------------------------------------------------------------------------------------
void TTDeletMutationsSH::setViability()
{
  Individual *off;
  unsigned int ped_class;
  Patch *patch;
  
  for(unsigned i = 0; i < 5; i++) {
    _viability[i] = 0;
    _SibProps[i] = 0;
  }

  for(unsigned int i = 0; i < _pop->getPatchNbr(); ++i) {
    
    patch = _pop->getPatch(i);
    
    for(unsigned int j = 0, size = patch->size(MAL, OFFSx); j < size; ++j) {
      
      off = patch->get(MAL, OFFSx, j);
      
      ped_class = off->getPedigreeClass();
      
      _viability[ped_class] += *(double*)off->getTrait(_TTidx)->get_value();
      
      _SibProps[ped_class]++;
    }
    
    for(unsigned int j = 0, size = patch->size(FEM, OFFSx); j < size; ++j) {
      
      off = patch->get(FEM, OFFSx, j);
      
      ped_class = off->getPedigreeClass();
      
      _viability[ped_class] += *(double*)off->getTrait(_TTidx)->get_value();
      
      _SibProps[ped_class]++;
    }
    
  }
  
  double tot_ind = _SibProps[0] + _SibProps[1] + _SibProps[2] + _SibProps[3] + _SibProps[4];
  
  for(unsigned i = 0; i < 5; i++)
    _viability[i] = (_SibProps[i] != 0 ? _viability[i] / _SibProps[i] : nanf("NULL"));
  
  for(unsigned i = 0; i < 5; i++)
    _SibProps[i] /= tot_ind;

}
// ----------------------------------------------------------------------------------------
// setViabCounters
// ----------------------------------------------------------------------------------------
//void TTDeletMutationsSH::setViabCounters(Individual *mother, Individual *father, double viab)
//{
//  unsigned int mm,mf,fm,ff,m_home,f_home;
//  //mother's parents:
//  mm = mother->getMotherID();
//  mf = mother->getFatherID();
//  //father's parents:
//  fm = father->getMotherID();
//  ff = father->getFatherID();
//  //Patch of origine:
//  m_home = mother->getHome();
//  f_home = father->getHome();
//  
//  //message(endl<<"mother: "<<mother<<"("<<mm<<","<<mf<<","<<m_home<<") and father: "<<father<<"("<<fm<<","<<ff<<","<<f_home<<") are ";
//  if(m_home != f_home) {
//    //   message("outbred from different patches");
//    _viability[0] += viab;
//    _SibProps[0]++;
//  } else {
//    if(mm != fm && mf != ff) {
//      // message("outbred from same Patch");
//      _viability[1] += viab;
//      _SibProps[1]++;
//    } else if((mm == fm && mf != ff) || (mm != fm && mf == ff)) {
//      // message("half sibs");
//      _viability[2] += viab;
//      _SibProps[2]++;
//    } else if(father != mother){
//      // message("full sibs");
//      _viability[3] += viab;
//      _SibProps[3]++;
//    } else {
//      // message("selfed");
//      _viability[4] += viab;
//      _SibProps[4]++;
//    }
//  }
//}
// ----------------------------------------------------------------------------------------
// getMeanViability
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getMeanViability()
{
  double mean = 0;
  
  for(unsigned int i = 0;i<_pop->getPatchNbr(); ++i) {
    
    for(unsigned int j = 0, size = _pop->getPatch(i)->size(FEM, ADLTx); j < size; ++j) 
      mean += *(double*)_pop->getPatch(i)->get(FEM, ADLTx, j)->getTraitValue(_TTidx);

    for(unsigned int j = 0, size = _pop->getPatch(i)->size(MAL, ADLTx); j < size; ++j)
      mean += *(double*)_pop->getPatch(i)->get(MAL, ADLTx, j)->getTraitValue(_TTidx);
  }
  
  unsigned int size;
  return ( (size = _pop->size(ADULTS)) != 0 ? mean/size : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getMeanOffsprgViability
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getMeanOffsprgViability()
{
  double mean = 0;

  for(unsigned int i = 0; i < _pop->getPatchNbr(); ++i) {
    
    for(unsigned int j = 0, size = _pop->getPatch(i)->size(MAL, OFFSx); j < size; ++j)
      mean += *(double*)_pop->getPatch(i)->get(MAL, OFFSx, j)->getTraitValue(_TTidx);

    for(unsigned int j = 0, size = _pop->getPatch(i)->size(FEM, OFFSx); j < size; ++j)
      mean += *(double*)_pop->getPatch(i)->get(FEM, OFFSx, j)->getTraitValue(_TTidx);
  }
  
  unsigned int size;
  return ( (size = _pop->size(OFFSPRG)) != 0 ? mean/size : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getMeanOffspringSurvival
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getMeanOffspringSurvival (unsigned int ped_class)
{
  double mean = 0, matings, nb_reproducers = 0;
  Individual *ind;
  Patch *patch;
  
  for(unsigned int i = 0; i < _pop->getPatchNbr(); ++i) {
    patch = _pop->getPatch(i);
    for(unsigned int j = 0, size = patch->size(FEM, OFFSx); j < size; ++j) {
      ind = patch->get(FEM,OFFSx,j);
      matings = (double)ind->getMatings(ped_class);
      if(matings != 0) {
        mean += (double)ind->getRealizedFecundity(ped_class) / matings;
        nb_reproducers++;
      }
    }
  }
  
  return (nb_reproducers != 0 ? mean / nb_reproducers : nanf("NULL"));
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                      ******** Mutation load analysis ********

// ----------------------------------------------------------------------------------------
// getLoad
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getLoad()
{
  unsigned int nb_patch=0;
  double mean_load=0;

  for(unsigned int i = 0; i<_pop->getPatchNbr(); i++){
    
    if(_pop->getPatch(i)->size(FEM, ADLTx) != 0) {

      mean_load += getPatchLoad(i);

      nb_patch++;
    }
  }

 return (nb_patch != 0 ? mean_load/nb_patch : nanf("NULL"));
}
// ----------------------------------------------------------------------------------------
// getPatchLoad
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getPatchLoad(unsigned int i)
{
  Individual *ind;
  double fec, matings;
  double rel_fec, max_fec = 0, mean_patch_fec = 0;
  Patch *patch = _pop->getPatch(i);
  
  for(unsigned int j = 0, size = patch->size(FEM, ADLTx); j < size; j++) {
    ind = patch->get(FEM, ADLTx, j);
    fec = (double)ind->getTotRealizedFecundity();
    matings = (double)ind->getTotMatings();
    rel_fec = (matings != 0 ? fec/matings : 0.0);
    mean_patch_fec += rel_fec;
    if(rel_fec > max_fec) max_fec = rel_fec;
  }
  
  mean_patch_fec /= patch->size(FEM, ADLTx);
  
  return ( max_fec != 0 ? (max_fec - mean_patch_fec)/max_fec : nanf("NULL"));
}
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                    ******** Deleterious mutations analysis ********

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::setAdultsDeletStats
// ----------------------------------------------------------------------------------------
void TTDeletMutationsSH::setAdultsDeletStats()
{
  unsigned int i, j;
  TTDeletMutations* trait;
  Patch* current_patch;
  _deletHmzLoci[1] = 0;
  _deletHtzLoci[1] = 0;
  
  for(i = 0; i < _pop->getPatchNbr(); ++i) {
    
    current_patch = _pop->getPatch(i);
    
    for(j = 0; j < current_patch->size(FEM, ADLTx); ++j) {
      
      trait = dynamic_cast<TTDeletMutations*>(current_patch->get(FEM, ADLTx, j)->getTrait(_TTidx));
      
      _deletHmzLoci[1] += trait->get_nb_hmz_mutations();
      _deletHtzLoci[1] += trait->get_nb_htz_mutations();
      
    }
    
    for(j = 0; j < current_patch->size(MAL, ADLTx); ++j) {
      
      trait = dynamic_cast<TTDeletMutations*>(current_patch->get(MAL, ADLTx, j)->getTrait(_TTidx));
      
      _deletHmzLoci[1] += trait->get_nb_hmz_mutations();
      _deletHtzLoci[1] += trait->get_nb_htz_mutations();
      
    }
  }
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::setOffsprgDeletStats
// ----------------------------------------------------------------------------------------
void TTDeletMutationsSH::setOffsprgDeletStats()
{
  unsigned int i, j, k, nb_ind = 0, nb_patch = 0, nb_locus = _trait->get_nb_locus(), psize=0;
  TTDeletMutations* trait;
  Patch* current_patch;

  _deletHtzLoci[0] = 0;
  _deletHmzLoci[0] = 0;
  _deletAllCount = 0;
  _Hs_delet = 0;
  _Ht_delet = 0;
  _fixLocPerPatch = 0;
  _segrLocPerPatch = 0;
  _viability[0] = 0; //we store the offsprg viab here

  if(_deletFreqTable != NULL)
    delete [] _deletFreqTable;

  _deletFreqTable = new double [nb_locus];

  double patch_freqbylocus[nb_locus];

  for(i = 0; i < nb_locus; ++i)
    _deletFreqTable[i] = 0;


  for(i = 0; i < _pop->getPatchNbr(); ++i) {

    current_patch = _pop->getPatch(i);

    if( (psize = current_patch->size(OFFSPRG)) == 0) continue;

    nb_patch++;

    nb_ind += psize;

    for(j = 0; j < nb_locus; ++j)
      patch_freqbylocus[j] = 0;
    
    //Females
    for(j = 0; j < current_patch->size(FEM, OFFSx); ++j) {

      trait = dynamic_cast< TTDeletMutations* > ( current_patch->get( FEM, OFFSx, j )->getTrait( _TTidx ) );

      _deletHmzLoci[0] += trait->get_nb_hmz_mutations();

      _deletHtzLoci[0] += trait->get_nb_htz_mutations();

      _viability[0] += *(double*)trait->get_value();

      for(k = 0; k < nb_locus; ++k)
        patch_freqbylocus[k] += trait->get_nb_mut_atLocus(k);

    }//end for females
    
    //Males
    for(j = 0; j < current_patch->size(MAL, OFFSx); ++j) {
      
      trait = dynamic_cast< TTDeletMutations* > ( current_patch->get( MAL, OFFSx, j )->getTrait( _TTidx ) );
      
      _deletHmzLoci[0] += trait->get_nb_hmz_mutations();
      
      _deletHtzLoci[0] += trait->get_nb_htz_mutations();
      
      _viability[0] += *(double*)trait->get_value();
      
      for(k = 0; k < nb_locus; ++k)
        patch_freqbylocus[k] += trait->get_nb_mut_atLocus(k);
      
    }//end for males
    double dipl_size = psize*2.0;
    for(j = 0; j < nb_locus; ++j) {
      //aggregate for the pop freq by locus:
      _deletFreqTable[j] += patch_freqbylocus[j];
      //aggregate mut nbr for the population tot mut nbr:
      _deletAllCount += patch_freqbylocus[j];
      //get the local Patch mut freq by locus:
      patch_freqbylocus[j] /= dipl_size;
      //compute the expected local htz = 2pq:
      _Hs_delet += patch_freqbylocus[j] * (1.0 - patch_freqbylocus[j]);
    }

    for(j = 0; j < nb_locus; ++j) {
      //segregating and fixed loci in the Patch:
      if(patch_freqbylocus[j] == 1.0)
        _fixLocPerPatch++;
      else if(patch_freqbylocus[j] != 0)
        _segrLocPerPatch++;
    }

  }//end for Patch

//    message(endl<<"sums:  hmz: "<<_deletHmzLoci[0]<<" htz: "<<_deletHtzLoci[0]<<" nb mut tot: "<<_deletAllCount<<endl;
//    message("nb_offsprg: "<<nb_ind<<" ("<<getOffspringNumber()<<")"<<endl;
  double dipl_size = nb_ind*2.0;
  for(i = 0; i < nb_locus; ++i){
    _deletFreqTable[i] /= dipl_size;
    _Ht_delet += _deletFreqTable[i] * (1.0 - _deletFreqTable[i]);//2pq: expected htz
  }
  
  //factorization not done in previous loops:
  _Hs_delet *= 2;
  _Ht_delet *= 2;
  
  _deletAllCount /= nb_ind;
  _Hs_delet /= nb_locus*nb_patch;
  _Ht_delet /= nb_locus;
  _fixLocPerPatch /= nb_patch;
  _segrLocPerPatch /= nb_patch;
  _viability[0] /= nb_ind;
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getAdultMeanDeletAllHmz
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getAdultMeanDeletAllHmz()
{
  return _deletHmzLoci[1]/(_pop->size(ADULTS)*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgMeanDeletAllHmz
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgMeanDeletAllHmz()
{
  return _deletHmzLoci[0]/(_pop->size(OFFSPRG)*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getAdultMeanDeletAllHtz
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getAdultMeanDeletAllHtz()
{
  return _deletHtzLoci[1]/(_pop->size(ADULTS)*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgMeanDeletAllHtz
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgMeanDeletAllHtz()
{
  return _deletHtzLoci[0]/(_pop->size(OFFSPRG)*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getAdultMeanDeletAllFreq()
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getAdultMeanDeletAllFreq()
{
  return (_deletHtzLoci[1]/2 + _deletHmzLoci[1]) / (_pop->size(ADULTS)*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgMeanDeletAllFreq
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgMeanDeletAllFreq()
{
  double freq = 0;
  for(int i = 0; i < _trait->get_nb_locus(); ++i)
    freq += _deletFreqTable[i];
  return freq/_trait->get_nb_locus();
  //return (_deletHtzLoci[0]/2 + _deletHmzLoci[0]) / (getOffspringNumber()*_trait->get_nb_locus());
}

// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getAdultDeletAllPerGenome
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getAdultDeletAllPerGenome()
{
  return (_deletHtzLoci[1] + _deletHmzLoci[1]*2.0) / _pop->size(ADULTS);
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgDeletAllPerGenome
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgDeletAllPerGenome()
{
  return _deletAllCount;
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getFixedDeletLoci
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getFixedDeletLoci()
{
  unsigned fixed_locus = 0;

  for(int i = 0; i < _trait->get_nb_locus(); i++)
    fixed_locus += (_deletFreqTable[i] == 1);

  return (double)fixed_locus;
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getSegregatingDeletLoci
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getSegregatingDeletLoci()
{
  unsigned segr_locus = 0;

  for(int i = 0; i < _trait->get_nb_locus(); i++)
    segr_locus += (_deletFreqTable[i] < 1 && _deletFreqTable[i] != 0);

  return (double)segr_locus;
}
// ----------------------------------------------------------------------------------------
// getLetahlEquivalents()
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getLethalEquivalents()
{
  double letheq = 0;
  
  if(_isContinuousEffect) {
    float* s = _trait->get_s_continous();
    for(int i = 0; i < _trait->get_nb_locus(); i++)
      letheq += _deletFreqTable[i] * s[i];
  } else
    letheq = ((_deletHtzLoci[0]/2 + _deletHmzLoci[0]) * _trait->get_strength())/ _pop->size(OFFSPRG);
  
  return letheq;
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgDeletHs
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgDeletHs()
{
  return _Hs_delet;
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgDeletHt
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgDeletHt()
{
  return _Ht_delet;
}
// ----------------------------------------------------------------------------------------
// TTDeletMutationsSH::getOffsprgDeletFst
// ----------------------------------------------------------------------------------------
double TTDeletMutationsSH::getOffsprgDeletFst()
{
  unsigned i, nbpatch = 0;
  double Ho, Hs, Ht, Hsnei, Htnei, Fst_delet, harmonic = 0, size;
  Patch* current_patch;

  for (i = 0; i < _pop->getPatchNbr(); ++i){

    current_patch = _pop->getPatch(i);

    if( (size = (double)current_patch->size(OFFSPRG)) != 0){
      nbpatch++;
      harmonic += 1.0/size;
    }
  }

  harmonic = (double)nbpatch/harmonic;

  Ho = getOffsprgMeanDeletAllHtz();
  Hs = getOffsprgDeletHs();
  Ht = getOffsprgDeletHt();

  Hsnei = harmonic/(harmonic-1.0)*(Hs-(Ho/(2.0*harmonic)));
  Htnei = Ht + (Hsnei/(harmonic*nbpatch))
    -(Ho/(2.0*harmonic*nbpatch));

  Fst_delet = 1.0 - (Hsnei/Htnei);

  return Fst_delet;
}

