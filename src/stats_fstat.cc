/** $Id: stats_fstat.cc,v 1.10 2014-04-08 14:30:48 fred Exp $
*  
*  @file stats_fstat.cc
*  Nemo2
*
*   Copyright (C) 2006-2011 Frederic Guillaume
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
*  Created on @date 23.01.2004
* 
*  @author fred
*/

#include <iostream>
#include <cmath>
#include "metapop.h"
#include "ttneutralgenes.h"
#include <assert.h>

// ------------------------------------------------------------------------------

//                          fstat's analysis

// ----------------------------------------------------------------------------------------
// allocateTable
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::allocateTables (unsigned int loci, unsigned int all)
{
  unsigned int nb_patch = _pop->getPatchNbr();
  unsigned int **sizes;
  
  sizes = new unsigned int * [nb_patch];
  
  for(unsigned int i = 0; i < nb_patch; ++i) {
    sizes[i] = new unsigned int [loci];
    for(unsigned int j = 0; j < loci; ++j)
      sizes[i][j] = all;
  }
  
  _alleleCountTable.allocate(nb_patch, loci, sizes);
  
  _alleleFreqTable.allocate(nb_patch, loci, sizes);
  
  _globalAlleleFreq.reset(loci, all);
  
  for(unsigned int i = 0; i < nb_patch; ++i)
    delete [] sizes[i];
  delete [] sizes;
  
  //reset the time info, to force recalculation after allocate
  _table_set_age = NONE;
  _table_set_gen = 0;
  _table_set_repl = 0;
}
// ----------------------------------------------------------------------------------------
// setAlleleTables
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setAlleleTables(age_t AGE)
{  
  
  if(_table_set_age == AGE 
     && _table_set_gen == _pop->getCurrentGeneration()
     && _table_set_repl == _pop->getCurrentReplicate())
    return;
  
  unsigned char** genes;
  unsigned int nb_locus = _SHLinkedTrait->get_locus_num(), nb_allele = _SHLinkedTrait->get_allele_num();
  unsigned int patch_size, patchNbr = _pop->getPatchNbr();
  age_idx age_pos = (AGE == ADULTS ? ADLTx : OFFSx);
  Patch* crnt_patch;
  
  _alleleCountTable.init(0);
//cout << "\nallele cnt table pop 0 loc 0:"<<_alleleCountTable.get(0,0,0)<<" "<<_alleleCountTable.get(0,0,1)<<endl;
  //counting the copies of each allele present in the pop:
  for(unsigned int k = 0; k < patchNbr; ++k) {

    crnt_patch = _pop->getPatch(k);

    for(unsigned int i = 0, size = crnt_patch->size(FEM, age_pos); i < size; ++i) {

      genes = (unsigned char**)crnt_patch->get(FEM, age_pos, i)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int j = 0; j < nb_locus; ++j)
        _alleleCountTable.increment(k, j, genes[0][j]);
      
      for (unsigned int j = 0; j < nb_locus; ++j)
        _alleleCountTable.increment(k, j, genes[1][j]);
      
    } 
    
    for(unsigned int i = 0, size = crnt_patch->size(MAL, age_pos); i < size; ++i) {
      
      genes = (unsigned char**)crnt_patch->get(MAL, age_pos, i)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int j = 0; j < nb_locus; ++j)
        _alleleCountTable.increment(k, j, genes[0][j]);
      
      for (unsigned int j = 0; j < nb_locus; ++j)
        _alleleCountTable.increment(k, j, genes[1][j]);
      
    }
  }
  
  //allelic frequencies:
  for (unsigned int i = 0; i < patchNbr; ++i) {
    
    patch_size = _pop->getPatch(i)->size(age_pos) * 2;
    
    if (patch_size) {
      
    for (unsigned int l = 0; l < nb_locus; ++l)
      for (unsigned int u = 0; u < nb_allele; ++u)
        _alleleFreqTable.set(i, l, u, (double)_alleleCountTable.get(i, l, u) / (double)patch_size);
    
    } else {
      for (unsigned int l = 0; l < nb_locus; ++l)
        for (unsigned int u = 0; u < nb_allele; ++u)
          _alleleFreqTable.set(i, l, u, 0 );
    }

  }

  //population-wide allelic frequencies:  
  unsigned int tot_size = _pop->size(AGE) * 2;

  _globalAlleleFreq.assign(0);
  
  for(unsigned int i = 0; i < patchNbr; i++)
    for (unsigned int l = 0; l < nb_locus; ++l)
      for (unsigned int u = 0; u < nb_allele; ++u)
        _globalAlleleFreq.plus(l, u, _alleleCountTable.get(i, l, u));
  
  for (unsigned int l = 0; l < nb_locus; ++l)
    for (unsigned int u = 0; u < nb_allele; ++u)
      _globalAlleleFreq.divide(l, u, tot_size);
  
  _table_set_age = AGE;
  
  _table_set_gen = _pop->getCurrentGeneration();
  
  _table_set_repl = _pop->getCurrentReplicate();
}
// ----------------------------------------------------------------------------------------
// setHeteroTable
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setHeteroTable (age_t AGE)
{
  unsigned int patchNbr = this->_pop->getPatchNbr();
  unsigned int nb_locus = this->_SHLinkedTrait->get_locus_num();
  unsigned int nb_allele = this->_SHLinkedTrait->get_allele_num();
  Patch* patch;
  unsigned int isHetero;
  unsigned char** genes;
  age_idx age_pos = (AGE == ADULTS ? ADLTx : OFFSx);
    
  unsigned int **sizes;
  
  sizes = new unsigned int * [patchNbr];
  
  for(unsigned int i = 0; i < patchNbr; ++i) {
    sizes[i] = new unsigned int [nb_locus];
    for(unsigned int j = 0; j < nb_locus; ++j)
      sizes[i][j] = nb_allele;
  }
  
  _heteroTable.update(patchNbr, nb_locus, sizes);
  _heteroTable.init(0);
  
  
  for (unsigned int i = 0; i < patchNbr; ++i) {
    
    patch = _pop->getPatch(i);
    
    if(!patch->size(age_pos)) continue;
    
    for(unsigned int j = 0, size = patch->size(FEM, age_pos); j < size; ++j) {
      
      genes = (unsigned char**)patch->get(FEM, age_pos, j)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int l = 0; l < nb_locus; ++l) {
        isHetero = (genes[0][l] != genes[1][l]);
        _heteroTable.plus(i, l, genes[0][l], isHetero);
        _heteroTable.plus(i, l, genes[1][l], isHetero);
      }
    }
    
    for(unsigned int j = 0, size = patch->size(MAL, age_pos); j < size; ++j) {
      
      genes = (unsigned char**)patch->get(MAL, age_pos, j)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int l = 0; l < nb_locus; ++l) {
        isHetero = (genes[0][l] != genes[1][l]);
        _heteroTable.plus(i, l, genes[0][l], isHetero);
        _heteroTable.plus(i, l, genes[1][l], isHetero);
      }
    }
  }  
  for(unsigned int i = 0; i < patchNbr; ++i) delete [] sizes[i];
  delete [] sizes;

}
// ----------------------------------------------------------------------------------------
// setFstat
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstat(age_t AGE)
{
  double harmonic = 0, nbpatch = 0, nbind;
  unsigned int patchNbr = _pop->getPatchNbr();
  age_idx age_pos = (AGE == ADULTS ? ADLTx : OFFSx);
  
  //check if the population size has changed:
  if(_alleleCountTable.getNumGroups() != patchNbr)
    allocateTables(_SHLinkedTrait->get_locus_num(), _SHLinkedTrait->get_allele_num());
  
  setAlleleTables(AGE);
  
  setLociDivCounter(AGE);

  //harmonic mean of patch sizes:
  for (unsigned int i = 0; i < patchNbr; ++i){
	
    nbind = _pop->size(AGE, i);
	if(nbind != 0){
      nbpatch++;
	  harmonic += 1.0/nbind;
    }
  }

  harmonic = nbpatch / harmonic;
  
  _ho = setHo(age_pos);
  _hs = setHs(age_pos);
  _ht = setHt(age_pos);
  //Nei's corrections:
  _hsnei = (nbpatch != 0 ? harmonic/(harmonic-1.0)*(_hs-(_ho/(2.0*harmonic))) : nanf("NULL") );
  _htnei = (nbpatch != 0 ? _ht + (_hsnei/(harmonic*nbpatch))
            -(_ho/(2.0*harmonic*nbpatch)) : nanf("NULL") );
  
  _fis = ( _hsnei ? 1.0-(_ho/_hsnei) : nanf("NULL") );
  _fit = ( _htnei ? 1.0-(_ho/_htnei) : nanf("NULL") );
  _fst = ( _htnei ? 1.0-(_hsnei/_htnei) : nanf("NULL") );
}
// ----------------------------------------------------------------------------------------
// setLociDivCounter
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setLociDivCounter (age_t AGE)
{
  unsigned int i, j, k;
  unsigned int nbLoc = _SHLinkedTrait->get_locus_num(), nbAll = _SHLinkedTrait->get_allele_num();
  unsigned int nbpatch = 0, patchNbr = _pop->getPatchNbr();
  double patch_mean, pop_mean = 0;
  bool **pop_div;
  
  //number of alleles per locus, Patch and pop counters:
  pop_div = new bool * [nbLoc];
  
  for(i = 0; i < nbLoc; ++i) {
    pop_div[i] = new bool [nbAll];
    for(j = 0; j < nbAll;++j)
      pop_div[i][j] = 0;
  }
  
  for(k = 0; k < patchNbr; ++k) 
    nbpatch += (_pop->size(AGE, k) != 0);
  
  for(k = 0; k < patchNbr; ++k) {
	
    patch_mean = 0;
	
    for(i = 0; i < nbLoc; ++i)	  
	  for(j = 0; j < nbAll;++j) {
		patch_mean += (_alleleCountTable.get(k,i,j) != 0);
        pop_div[i][j] |= (_alleleCountTable.get(k,i,j) != 0);
      }
        //add mean nb of alleles per locus for Patch k to the pop mean
        pop_mean += patch_mean/nbLoc;
  }
  
  _nb_all_local = (nbpatch ? pop_mean/nbpatch : nanf("NULL"));

  _nb_all_global = 0;
  
  for(i = 0; i < nbLoc; ++i)	  
    for(j = 0; j < nbAll;++j)
      _nb_all_global += pop_div[i][j];
  
  _nb_all_global /= nbLoc;
  
  for(i = 0; i < nbLoc; ++i)
    delete [] pop_div[i];
  delete [] pop_div;
      
  //number of fixed loci, local and global counters:
  _fix_loc_local = 0;
  
  for (k = 0; k < patchNbr; ++k)
    for (i = 0; i < nbLoc; ++i)
      for (j = 0; j < nbAll; ++j)        
        _fix_loc_local += ( _alleleFreqTable.get(k, i, j) == 1 );
  
  _fix_loc_local /= nbpatch;
  
  _fix_loc_global = 0;
      
  //globally:  
  for (i = 0; i < nbLoc; ++i)
    for (j = 0; j < nbAll; ++j)  
      _fix_loc_global += ( _globalAlleleFreq.get(i, j) == 1 );

}
// ----------------------------------------------------------------------------------------
// setHo
// ----------------------------------------------------------------------------------------
double TTNeutralGenesSH::setHo (age_idx age_pos)
{
  unsigned int nloc = _SHLinkedTrait->get_locus_num(), nbpatch = _pop->getPatchNbr(), psize;
  double indloc = 0, hetero = 0;
  unsigned char** genes;
  Patch* current_patch;
  
  indloc = _pop->size(age_pos) * _SHLinkedTrait->get_locus_num();
  
  for (unsigned int i = 0; i < nbpatch; ++i) {
    
    current_patch = _pop->getPatch(i);
    
    psize = current_patch->size(FEM, age_pos);
    
    indloc += psize;
    
    for(unsigned int j = 0; j < psize; ++j) {
      
      genes = (unsigned char**)current_patch->get(FEM, age_pos, j)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int k = 0; k < nloc; ++k)  hetero += (genes[0][k] != genes[1][k]);
    }
  }
  //doing some unrolling, loops for the males here:
  for (unsigned int i = 0; i < nbpatch; ++i) {
    
    current_patch = _pop->getPatch(i);
    
    psize = current_patch->size(MAL, age_pos);
    
    indloc += psize;
    
    for(unsigned int j = 0; j < psize; ++j) {
      
      genes = (unsigned char**)current_patch->get(MAL, age_pos, j)->getTrait(_SHLinkedTraitIndex)->get_sequence();
      
      for (unsigned int k = 0; k < nloc; ++k)  hetero += (genes[0][k] != genes[1][k]);
    }
  }
  
  indloc *= nloc;
  
  return (indloc != 0 ? hetero/indloc : 0.0);
}

// ----------------------------------------------------------------------------------------
// setHs
// ----------------------------------------------------------------------------------------
double TTNeutralGenesSH::setHs (age_idx age_pos)
{
  unsigned int i, k, x, nb_patch=0;
  double hs = 0;
  unsigned int nbLoc = _SHLinkedTrait->get_locus_num(), nbAll = _SHLinkedTrait->get_allele_num();
  unsigned int patchNbr = _pop->getPatchNbr();
  deque<double>genehet(nbLoc,1);
  deque<double>hspop(patchNbr,0);
  double freq;
  Patch* current_patch;
  
  //compute the expected heterozygosity for each patch and return average:
  for (i = 0; i < patchNbr; ++i) {
    
    current_patch = _pop->getPatch(i);
		
    genehet.assign(nbLoc, 1);
    
    if(current_patch->size(age_pos) != 0) {
      
      nb_patch++;
      
      for (k = 0; k < nbLoc; ++k) {
        
        for (x = 0; x < nbAll; ++x) {
          
          freq = _alleleFreqTable.get(i, k, x);
          
          freq *= freq; //squared frequencies (expected _homozygosity)
          
          genehet[k] -= freq; //1 - sum of p2 = expected heterozygosity
        }
        //expected heterozygosity:
        hspop[i] += genehet[k];
      }
    }//end_if size!=0
    
    hs += hspop[i];
  }//end patch loop
  
  return (nb_patch !=0 ? hs/(nbLoc*nb_patch) : 0.0);
}
// ----------------------------------------------------------------------------------------
//  setHt
// ----------------------------------------------------------------------------------------
double TTNeutralGenesSH::setHt (age_idx age_pos)
{
  double ht = 0;
  unsigned int nbLoc = _SHLinkedTrait->get_locus_num(), nbAll = _SHLinkedTrait->get_allele_num();
  deque<double> genehet(nbLoc, 1);
  double freq;
  
  //get global allele frequencies per locus
  for (unsigned int l = 0; l < nbLoc; ++l) {
    for (unsigned int u = 0; u < nbAll; ++u) {
      
      freq = _globalAlleleFreq.get(l, u);
      
      freq *= freq; //squared frequencies
      
	  genehet[l] -= freq;  //1 - sum of p2 = expected heterozygosity
    }
    
    ht += genehet[l];
  }
  
  return (ht/nbLoc);
} 
// ----------------------------------------------------------------------------------------
// setFstMatrix
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstMatrix(age_t AGE, unsigned char dim)
{
  unsigned int patchNbr = this->_pop->getPatchNbr();
  unsigned int nb_locus = this->_SHLinkedTrait->get_locus_num();
  unsigned int nb_allele = this->_SHLinkedTrait->get_allele_num();

  setAlleleTables(AGE);
  
  if(_fst_matrix == NULL)
    
    _fst_matrix = new TMatrix(patchNbr, patchNbr);
  
  else if( _fst_matrix->length() != patchNbr * patchNbr)
    
    _fst_matrix->reset(patchNbr, patchNbr);
  
  _fst_matrix->assign(nanf("NULL"));
  
  //init
  double *pop_weights = new double[patchNbr];
  double *pop_sizes = new double[patchNbr];
  double **numerator = new double*[patchNbr];
  for(unsigned int i = 0; i < patchNbr; i++) numerator[i] = new double [patchNbr];
  double tot_size;
  double numerator_W = 0;
  double denominator = 0;
  double sum_weights = 0;
  
  tot_size = _pop->size(AGE) * 2; 
  
  for(unsigned int i = 0; i < patchNbr; ++i) {
    pop_sizes[i] = _pop->size(AGE, i) * 2; 
    pop_weights[i] = pop_sizes[i] - (pop_sizes[i] * pop_sizes[i] / tot_size); //n_ic in Weir & Hill 2002
    sum_weights += pop_weights[i];
    for(unsigned int j = 0; j < patchNbr; j++)
      numerator[i][j] = 0;
  }
  
   double p, pq, var, num;

   for (unsigned int i = 0; i < patchNbr; ++i) {
     
     if( !pop_sizes[i] ) continue;
     
     for (unsigned int l = 0; l < nb_locus; ++l) {
       
       for (unsigned int u = 0; u < nb_allele; ++u) {
         
         p = _alleleFreqTable.get(i, l, u); //p_liu
         
         pq = p * (1 - p);
         
         var = p - _globalAlleleFreq.get(l, u); //(p_liu - pbar_u)^2 
         
         var *= var;
         
         num = pq * pop_sizes[i] / (pop_sizes[i] -1);

         numerator[i][i] += num;
         
         numerator_W += num * pop_sizes[i]; //see equ. 9, Weir & Hill 2002
         
         denominator += pop_sizes[i] * var + pop_weights[i] * pq; //common denominator
         
       } // end for allele
     }// end for locus
   }//end for pop

  for (unsigned int i = 0; i < patchNbr; ++i) {
    if( !pop_sizes[i] ) continue;
    _fst_matrix->set(i, i, 1 - (numerator[i][i] * sum_weights / denominator) );
  }   
   _fst_WH = 1 - ((numerator_W * sum_weights) / (denominator * tot_size)); //equ. 9 Weir & Hill 2002
   
   //pairwise Fst:
   if(dim & 2) {
     double pi, pj;
     for (unsigned int l = 0; l < nb_locus; ++l)
       for (unsigned int u = 0; u < nb_allele; ++u)
         for (unsigned int i = 0; i < patchNbr - 1; ++i) {
           if( !pop_sizes[i] ) continue;
           for (unsigned int j = i + 1; j < patchNbr; ++j) {
             if( !pop_sizes[j] ) continue;
             pi = _alleleFreqTable.get(i, l, u);
             pj = _alleleFreqTable.get(j, l, u);
             numerator[i][j] += pi * (1 - pj) + pj * (1 - pi); //equ. 7 of Weir & Hill 2002
           }
         }
     for (unsigned int i = 0; i < patchNbr - 1; ++i){
       if( !pop_sizes[i] ) continue;
       for (unsigned int j = i + 1; j < patchNbr; ++j){
         if( !pop_sizes[j] ) continue;
         _fst_matrix->set(i, j, 1 - ( (numerator[i][j] * sum_weights) / (2 * denominator)) );
       }
     }
   }
 
  
  delete [] pop_weights;
  delete [] pop_sizes;
  for(unsigned int i = 0; i < patchNbr; i++) delete [] numerator[i];
  delete [] numerator;
}
// ----------------------------------------------------------------------------------------
// setFstatWeirCockerham
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFstatWeirCockerham(age_t AGE)
{
  unsigned int patchNbr = this->_pop->getPatchNbr();
  unsigned int nb_locus = this->_SHLinkedTrait->get_locus_num();
  unsigned int nb_allele = this->_SHLinkedTrait->get_allele_num();
  //age_idx age_pos = (AGE == ADULTS ? ADLTx : OFFSx);
  
  setAlleleTables(AGE);
  setHeteroTable(AGE);
  
  //init
  double *pop_sizes = new double [patchNbr];
  double tot_size, inv_ntot;
  double sum_weights = 0;
  double nbar, nc, inv_nbar;
  unsigned int extantPs = 0;
  
  tot_size = _pop->size(AGE);
  
  for(unsigned int i = 0; i < patchNbr; i++) {
    pop_sizes[i] = _pop->size(AGE, i); 
    if(pop_sizes[i]) {
      extantPs++;
      sum_weights += (pop_sizes[i] * pop_sizes[i] / tot_size);
    }
  }
  nbar = tot_size/extantPs;
  nc = (tot_size - sum_weights)/(extantPs-1);
  inv_nbar = 1/(nbar - 1);
  inv_ntot = 1/tot_size;
  
  double var;
  double s2, pbar, hbar;
  double s2_denom = 1.0/((extantPs-1)*nbar), r = (double)(extantPs-1)/extantPs, hbar_factor=(2*nbar-1)/(4*nbar);
  double a = 0, b = 0, c = 0, x;
  
  for (unsigned int l = 0; l < nb_locus; ++l) {
    
    for (unsigned int u = 0; u < nb_allele; ++u) {
      
      s2 = pbar = hbar = 0;
      
      for (unsigned int i = 0; i < patchNbr; ++i) {
        
        var = _alleleFreqTable.get(i, l, u) - _globalAlleleFreq.get(l, u); //(p_liu - pbar_u)^2 
        
        var *= var;
        
        s2 += var * pop_sizes[i];
        
        hbar += _heteroTable.get(i, l, u);
        
      }//end for pop
      
      s2 *= s2_denom;
      pbar = _globalAlleleFreq.get(l, u);
      hbar *= inv_ntot;
      
      x = pbar * (1 - pbar) - r * s2;
      a += s2 - inv_nbar*( x - 0.25 * hbar);
      b += x - hbar_factor * hbar;
      c += hbar;
      
      
    } // end for allele
    
  }// end for locus
    
  a *= nbar/nc;
  b *= nbar/(nbar - 1);
  c *= 0.5;
  
  _fst_WC = a / (a + b + c);
  _fit_WC = (a + b) / (a + b + c);
  _fis_WC = b / (b + c);
  
  delete [] pop_sizes;   
}
// ----------------------------------------------------------------------------------------
// setFstMatrix
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setFst_li(unsigned int N, unsigned int L, double **array)
{
  unsigned int patchNbr = this->_pop->getPatchNbr();
  unsigned int nb_locus = this->_SHLinkedTrait->get_locus_num();
  unsigned int nb_allele = this->_SHLinkedTrait->get_allele_num();
  
  assert(N == patchNbr);
  assert(L == nb_locus);
  
  setAlleleTables(ADULTS);
  
  double *pop_weights = new double[patchNbr];
  double *pop_sizes = new double[patchNbr];
  double *denominator = new double[nb_locus];
  double sum_weights = 0;
  
  double tot_size = _pop->size(ADULTS) * 2; //diploids!
  
  for(unsigned int i = 0; i < patchNbr; ++i) {
    pop_sizes[i] = _pop->size(ADULTS, i) * 2; 
    pop_weights[i] = pop_sizes[i] - (pop_sizes[i] * pop_sizes[i] / tot_size); //n_ic in Weir & Hill 2002
    sum_weights += pop_weights[i];
    for(unsigned int j = 0; j < nb_locus; ++j)
      array[i][j] = nanf("NULL");
  }
  
  for(unsigned int l = 0; l < nb_locus; ++l)
    denominator[l] = 0;
  
  double p, pq, var;
  
  for (unsigned int i = 0; i < patchNbr; ++i) {
    
    if( !pop_sizes[i] ) continue;
    
    for (unsigned int l = 0; l < nb_locus; ++l) {
      
      array[i][l] = 0;
      
      for (unsigned int u = 0; u < nb_allele; ++u) {
        
        p = _alleleFreqTable.get(i, l, u); //p_liu
        
        pq = p * (1 - p);
        
        var = p - _globalAlleleFreq.get(l, u); //(p_liu - pbar_u)
        
        var *= var;
        
        array[i][l] += pq * pop_sizes[i] / (pop_sizes[i] -1);
        
        denominator[l] += pop_sizes[i] * var + pop_weights[i] * pq;
        
      } // end for allele
    }// end for locus
  }//end for pop
  
  
  for (unsigned int i = 0; i < patchNbr; ++i) {
    if( !pop_sizes[i] ) continue;
    for (unsigned int l = 0; l < nb_locus; ++l) 
      array[i][l] = 1 - ( array[i][l] * sum_weights / denominator[l]);
  }
 
  delete [] pop_weights;
  delete [] pop_sizes;
  delete [] denominator;
}

// ----------------------------------------------------------------------------------------
// setNeiGeneticDistance
// ----------------------------------------------------------------------------------------
void TTNeutralGenesSH::setNeiGeneticDistance(age_t AGE)
{
  //see: Nei, M. 1978. Genetics 89:583-590
  unsigned int patchNbr = this->_pop->getPatchNbr();
  unsigned int nb_locus = this->_SHLinkedTrait->get_locus_num();
  unsigned int nb_allele = this->_SHLinkedTrait->get_allele_num();
  
  setAlleleTables(AGE);
  
  if(_D == NULL) 
    
    _D = new TMatrix(patchNbr, patchNbr);
  
  else if( _D->length() != patchNbr*patchNbr )
    
    _D->reset(patchNbr, patchNbr);
  
  _D->assign(nanf("NULL"));
  
  double num, denom, p1, p2, sum;
  double *sum_square = new double [patchNbr];
  double *sample_size = new double [patchNbr];
  
  for(unsigned int i = 0; i < patchNbr; ++i) {
    
    sample_size[i] = 2 * _pop->size(AGE, i);
    
    sum_square[i] = 0;
    
    if( !sample_size[i] ) continue;
    
    for(unsigned int l = 0; l < nb_locus; ++l) {
      
      sum = 0;
      
      for(unsigned int u = 0; u < nb_allele ; ++u) {
        p1 = _alleleFreqTable.get(i, l, u);
        sum += p1*p1;
      }
      
      sum_square[i] += (sample_size[i] * sum -1) / (sample_size[i] -1); //unbiased estimate
    }
  }
  
  unsigned int pairs = 0;
  double Dpair;
  _meanD = 0;
  
  for(unsigned int i = 0; i < patchNbr-1; ++i) {
    
    if( !sample_size[i] ) continue;
    
    for(unsigned int j = i + 1; j < patchNbr; ++j) {

      if( !sample_size[j] ) continue;
      
      num = 0;
      pairs++;
      
      for(unsigned int l = 0; l < nb_locus; ++l) {
        for(unsigned int u = 0; u < nb_allele ; ++u) {
          p1 = _alleleFreqTable.get(i, l, u);
          p2 = _alleleFreqTable.get(j, l, u);
          num += p1*p2;
        }
      }      
      
      denom = sqrt(sum_square[i] * sum_square[j]);
      Dpair = -log(num/denom);
      _meanD += Dpair;
      _D->set(i, j, Dpair);
    }
  }
  _meanD /= pairs;
  
  delete [] sum_square;
  delete [] sample_size;
}
