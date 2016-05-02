/** $Id: ttquanti.cc,v 1.5 2010-12-10 14:17:36 fred Exp $
 *
 *  @file ttquanti.cc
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
 *  created on @date 14.11.2005
 * 
 *  @author fred
 */

#include <sstream>
#include <fstream>
#include <string.h>
#include <cmath>
#include "ttquanti_single.h"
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
_nb_locus(0),_genomic_mutation_rate(0),_mutation_sigma(0),_init_value(0),
_recomb_map(0),_recomb_rate(0),_totRecombEventsMean(0),_nb_chromosome(1),
_nbLociPerChrsm(0),_superChrsmLength(0),_eVariance(0),_stats(0),_writer(0)
{
  set_paramset("quantitative_trait", false, this);
  
  add_parameter("quanti_loci",INT,true,false,0,0);
  add_parameter("quanti_init_value",DBL,false,false,0,0);
  add_parameter("quanti_environmental_variance",DBL,false,false,0,0);
  
  add_parameter("quanti_mutation_rate",DBL,true,true,0,1, 0);
  add_parameter("quanti_mutation_variance",DBL,true,true,0,1, 0);
  
  add_parameter("quanti_recombination_rate",DBL,false,true,0,0.5, 0);
  
  add_parameter("quanti_output",STR,false,false,0,0);
  add_parameter("quanti_logtime",INT,false,false,0,0);
  add_parameter("quanti_dir",STR,false,false,0,0);
}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::TProtoQuanti(const TProtoQuanti& T) : 
_nb_locus(T._nb_locus),_genomic_mutation_rate(T._genomic_mutation_rate),_mutation_sigma(0),
_init_value(0),_recomb_map(0),_recomb_rate(0),_totRecombEventsMean(0),_nb_chromosome(1),
_nbLociPerChrsm(0),_superChrsmLength(0),_eVariance(0),_stats(0),_writer(0)
{ 
  _paramSet = new ParamSet( *(T._paramSet) ) ;
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoQuanti::~TProtoQuanti ()
{
  reset_recombination_pointers();
  if(_stats != NULL){delete _stats; _stats = NULL;}
  if(_writer != NULL){delete _writer; _writer = NULL;}
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoQuanti::setParameters()
{
  _nb_locus = (unsigned int)get_parameter_value("quanti_loci");
  _genomic_mutation_rate = get_parameter_value("quanti_mutation_rate") * 2 * _nb_locus;  
  _mutation_sigma = sqrt( get_parameter_value("quanti_mutation_variance") );
  
  
  if(get_parameter("quanti_environmental_variance")->isSet())
    _eVariance = sqrt(get_parameter_value("quanti_environmental_variance"));
  else
    _eVariance = 0;
  
  if(get_parameter("quanti_init_value")->isSet())
    _init_value = get_parameter_value("quanti_init_value")/ (2*_nb_locus); //the trait is additive...
  else 
    _init_value = 0.0;
  
  
  if (get_parameter("quanti_recombination_rate")->isSet())
    _recomb_rate = get_parameter_value("quanti_recombination_rate");
  else
    _recomb_rate = 0.5;
  
  
  reset_recombination_pointers();
  
  _recomb_map = new unsigned int [_nb_locus];
  
  double map_resolution, interval_scale;
  //map resolution must be changed if rate is < 0.01
  if(_recomb_rate < 0.01) map_resolution = pow(10.0, floor( log10(_recomb_rate) + 2 ) ); //1%==1cM
  else map_resolution = 1;
  
  _nb_chromosome = 1;
  
  _nbLociPerChrsm = _nb_locus;
  
  interval_scale = 0.01 * map_resolution;
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    _recomb_map[i] = (unsigned int)(i * _recomb_rate / interval_scale);
  
  _superChrsmLength = (unsigned int)(_recomb_rate * (_nb_locus-1) / interval_scale);
  
  _totRecombEventsMean = _superChrsmLength * map_resolution / 100;
  
#ifdef _DEBUG_
  message("-- Recombination: map resolution = %f [cM]\n",map_resolution);
#endif
  
  if( !set_recomb_table() ) return false;
  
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
// reset_recombination_pointers
// ----------------------------------------------------------------------------------------
void TProtoQuanti::reset_recombination_pointers()
{  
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
  
  nbRec = (unsigned int)RAND::Poisson( _totRecombEventsMean );
  
  if(nbRec > _nb_locus - 1) nbRec =  _nb_locus - 1; 
  
  for(unsigned int i = 0, pos, hit; i < nbRec; i++) {
    
    pos = RAND::Uniform(_superChrsmLength);
    
    hit = _recLociPositionTable[pos];
    
    while(_recomb_positions[hit]) { 
      //redraw if already have a recombination event here
      pos = RAND::Uniform(_superChrsmLength);
      
      hit = _recLociPositionTable[pos];
    }
    _recomb_positions[hit] = 1;
  }
  
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_free (double* seq, double** parent)
{
  bool all_chooser[_nb_locus];
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    all_chooser[i] = RAND::RandBool();
  
  for(unsigned int i = 0; i < _nb_locus; ++i)
    seq[i] = parent[ all_chooser[i] ][i];
  
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoQuanti::inherit_low (double* seq, double** parent)
{
  unsigned int prev_loc, seq_bloc;
  bool flipper;
  
  recombine();
  
  flipper = RAND::RandBool();
  
  for(unsigned int i = 0; i < _nb_locus; ) {
    
    prev_loc = i;
    
    while(!_recomb_positions[++i] && i < _nb_locus) ; 
    //!!_recomb_positions should have nb_locus+1 elmnts for the last pass because of the ++i!!
    
    seq_bloc = i - prev_loc;
    
    //all this means that if rec_pos is true for loc pos 1, recombination occurs between loc 0 and 1...
    
    memcpy(&seq[prev_loc], &parent[flipper][prev_loc], seq_bloc * sizeof(double));
    
    flipper = !flipper;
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
  kid->set_mutation_sigma(_mutation_sigma);
  kid->set_genomic_mutation_rate(_genomic_mutation_rate);
  kid->set_init_value(_init_value);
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
  //allocate the stat recorder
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
      _mutation_sigma = TQ._mutation_sigma;
      _genomic_mutation_rate = TQ._genomic_mutation_rate;    
      reset();
      init();
    }
    _myProto = TQ._myProto;
    _inherit = TQ._inherit;
    
    memcpy(_sequence[0],TQ._sequence[0],_nb_locus*sizeof(double));
    memcpy(_sequence[1],TQ._sequence[1],_nb_locus*sizeof(double));
    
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
  _sequence[0] = new double [_nb_locus];
  _sequence[1] = new double [_nb_locus];
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
inline void TTQuanti::init_sequence ()
{
  for(unsigned int i = 0; i < _nb_locus; i++) {
    _sequence[0][i] = _init_value;
    _sequence[1][i] = _init_value;
  }
  
  mutate();
  
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
inline void TTQuanti::reset ()
{
  if(_sequence != NULL) {
    delete [] _sequence[0]; 
    delete [] _sequence[1];
    _sequence[0] = NULL;
    _sequence[1] = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TTQuanti::inherit (TTrait* mother, TTrait* father)
{
  double** mother_seq = (double**)mother->get_sequence();
  double** father_seq = (double**)father->get_sequence();
  
  (_myProto->* _inherit) (_sequence[0], mother_seq);
  
  (_myProto->* _inherit) (_sequence[1], father_seq);
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TTQuanti::mutate ()
{
  unsigned int NbMut = (unsigned int)RAND::Poisson(_genomic_mutation_rate);
  unsigned int mut_locus, mut_all;
  
  //for simplicity, we do not check whether a single allele gets multiple mutations
  //this should only happen if mutation rate is high and number of loci low
  while(NbMut != 0) { 
    mut_locus = RAND::Uniform(_nb_locus);
    mut_all = RAND::RandBool();
    _sequence[mut_all][mut_locus] += RAND::Gaussian(_mutation_sigma);
    NbMut--; 
  }
  
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
inline void TTQuanti::set_value ()
{
  _phenotype = 0;
  
  for(unsigned int j = 0; j < _nb_locus; ++j)
    _phenotype += _sequence[0][j] + _sequence[1][j];
  
  if(_eVariance != 0)
    _phenotype += RAND::Gaussian(_eVariance);
}

// ----------------------------------------------------------------------------------------
// get_genotype
// ----------------------------------------------------------------------------------------
double TTQuanti::get_genotype ( )
{
  double genotype = 0;
  
  for(unsigned int j = 0; j < _nb_locus; ++j) {
    genotype += _sequence[0][j] + _sequence[1][j];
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
          loci: %i\n",_nb_locus);
  message("phenotype: %f\n",_phenotype);
  message("_sequence: \n0:");
  for(unsigned int j = 0; (j < _nb_locus); ++j) {
    message("%.3f,",_sequence[0][j]);
  }
  message("\n1:");
  for(unsigned int j = 0; (j < _nb_locus); ++j) {
    message("%.3f,",_sequence[1][j]);
  }
  message("\n");
  
}  
/*_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/_/*/

//                             ******** TTQuantiSH ********

// ----------------------------------------------------------------------------------------
// 
// ----------------------------------------------------------------------------------------
void TTQuantiSH::resetPtrs( )
{  
  if(_pvar != NULL) delete [] _pvar;
  if(_pmean != NULL) delete [] _pmean;
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TTQuantiSH::init()
{  
  StatHandlerBase::init();
  
  _nb_trait = 1;
  
  unsigned int patchNbr = _pop->getPatchNbr();
  
  _pvar = new double [patchNbr];
  _pmean = new double [patchNbr];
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
  
  if(token.compare("adlt.quanti") == 0) {
    
    add("Mean phenotype","adlt.qt.mean",FLAT,ADULTS,0,&TTQuantiSH::getMean,0,0,&TTQuantiSH::setAdultStats);
    add("Phenotypic variance","adlt.qt.var",FLAT,ADULTS,0,&TTQuantiSH::getVar,0,0,0);
    
  } else if(token.compare("off.quanti") == 0) {
    
    add("Mean phenotype","off.qt.mean",FLAT,OFFSPRG,0,&TTQuantiSH::getMean,0,0,&TTQuantiSH::setOffsprgStats);
    add("Phenotypic variance","off.qt.var",FLAT,OFFSPRG,0,&TTQuantiSH::getVar,0,0,0);
    
  } else if(token.compare("adlt.quantiperpatch") == 0) {
    
    unsigned int patchNbr = _pop->getPatchNbr();
    
    add("Mean phenotype in patch 1", "adlt.p1.qt.mean", FLAT, ADULTS, 0, 0, 0,
        &TTQuantiSH::getMeanPerPatch, &TTQuantiSH::setAdultStatsPerPatch);
    
    for(unsigned int p = 1; p < patchNbr; p++) {
      name<<"Mean phenotype in patch " << p+1;
      sub_name<< "adlt.p" << p+1 <<".qt.mean";
      add(name.str(), sub_name.str(), FLAT, ADULTS, p, 0, 0, &TTQuantiSH::getMeanPerPatch, 0);
      name.str("");
      sub_name.str("");
    }
    
    for(unsigned int p = 0; p < patchNbr; p++) {
      name<<"Phenotypic variance in patch " << p+1;
      sub_name<<"adlt.p" << p+1 << ".qt.var";
      add(name.str(),sub_name.str(),FLAT,ADULTS, p, 0, 0, &TTQuantiSH::getVarPerPatch, 0);
      name.str("");
      sub_name.str("");
    }
    
  } else if(token.compare("off.quantiperpatch") == 0) {
    
    unsigned int patchNbr = _pop->getPatchNbr();
    
    add("Mean phenotype in patch 1", "off.p1.qt.mean", FLAT, OFFSPRG, 0, 0, 0,
        &TTQuantiSH::getMeanPerPatch, &TTQuantiSH::setOffspringStatsPerPatch);
    
    for(unsigned int p = 1; p < patchNbr; p++) {
      name<<"Mean phenotype in patch " << p+1;
      sub_name<< "off.p" << p+1 <<".qt.mean";
      add(name.str(), sub_name.str(), FLAT, OFFSPRG, p, 0, 0, &TTQuantiSH::getMeanPerPatch, 0);
      name.str("");
      sub_name.str("");
    }
    
    for(unsigned int p = 0; p < patchNbr; p++) {
      name<<"Phenotypic variance in patch " << p+1;
      sub_name<<"off.p" << p+1 << ".qt.var";
      add(name.str(),sub_name.str(),FLAT,OFFSPRG, p, 0, 0, &TTQuantiSH::getVarPerPatch, 0);
      name.str("");
      sub_name.str("");
    }
    
  } else
    return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// setStats
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStats (age_t AGE)
{  
  double *phe_table;
  Patch* current_patch;
  unsigned int pop_size = _pop->size(AGE);
  age_idx ax = (AGE == ADULTS ? ADLTx : OFFSx);
  
  phe_table = new double [pop_size];  
  
  for(unsigned int i = 0, n = 0; i < _pop->getPatchNbr(); i++) {
    
    current_patch = _pop->getPatch(i);
    
    for(unsigned int j = 0; j < current_patch->size(MAL, ax); ++j) {
      phe_table[n++] = *(double*)current_patch->get(MAL, ax, j)->getTraitValue( _SHLinkedTraitIndex );
    }
    
    for(unsigned int j = 0; j < current_patch->size(FEM, ax); ++j) {
      phe_table[n++] = *(double*)current_patch->get(FEM, ax, j)->getTraitValue( _SHLinkedTraitIndex );
    }
  }
  
#ifdef HAS_GSL
  _mean = gsl_stats_mean (phe_table, 1, pop_size);
  _var = gsl_stats_variance_with_fixed_mean (phe_table, 1, pop_size, _mean); 
#else
  fatal("install the GSL library to get the quanti stats!\n");
#endif
  
  delete [] phe_table;
}
// ----------------------------------------------------------------------------------------
// setStats
// ----------------------------------------------------------------------------------------
void TTQuantiSH::setStatsPerPatch (age_t AGE)
{  
  double *phe_table;
  Patch* current_patch;
  unsigned int patchNbr = _pop->getPatchNbr();
  age_idx ax = (AGE == ADULTS ? ADLTx : OFFSx);
  
#ifdef HAS_GSL
  
  unsigned int n = 0;
  
  for(unsigned int i = 0; i < patchNbr; i++) {
    
    current_patch = _pop->getPatch(i);
    
    phe_table = new double [ _pop->size(AGE, i) ];
    
    n = 0;
    for(unsigned int j = 0; j < current_patch->size(MAL, ax); ++j) {
      phe_table[n++] = *(double*)current_patch->get(MAL, ax, j)->getTraitValue( _SHLinkedTraitIndex );
    }
    
    for(unsigned int j = 0; j < current_patch->size(FEM, ax); ++j) {
      phe_table[n++] = *(double*)current_patch->get(FEM, ax, j)->getTraitValue( _SHLinkedTraitIndex );
    }
    
    _pmean[i] = gsl_stats_mean (phe_table, 1, _pop->size(AGE, i));
    
    _pvar[i] = gsl_stats_variance_with_fixed_mean (phe_table, 1, 
                                                   _pop->size(AGE, i),
                                                   _pmean[i]);
    delete [] phe_table;
  }
  
  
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
    for(unsigned int l = 0; l < _FHLinkedTrait->get_nb_locus(); l++)
      FILE<<"l"<<l+1<<"1 "<<"l"<<l+1<<"2 ";
  }
  
  FILE<<"P1 "; 
  if(print_genotype) FILE<<"G1 ";
  
  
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
  double Tval;
  double **genes;
  unsigned int nb_locus = _FHLinkedTrait->get_nb_locus();
  
  for(int i = 0; i < patchNbr; i++) {
    
    current_patch = pop->getPatch(i);
    
    for(unsigned int j = 0, size = current_patch->size(FEM, Ax); j < size; j++) {
      
      ind = current_patch->get(FEM, Ax, j);
      trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));
      
      FH<<i+1<<" ";
      Tval = *(double*)trait->getValue();
      
      if(print_gene){
        
        genes = (double**)trait->get_sequence();
        
        FH.precision(6);
        
        for(unsigned int l = 0; l < nb_locus; l++)
          FH<<genes[0][l]<<" "<<genes[1][l]<<" ";
        
      }
      
      FH.precision(4);
      FH<<Tval<<" ";
      if(print_genotype) FH << trait->get_genotype( ) << " ";
      
      FH<<Ax<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
      << (ind->getFather() && ind->getMother() ?
          (ind->getFather()->getHome()!=i) + (ind->getMother()->getHome()!=i) : 0)
      <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
    }
    
    for(unsigned int j = 0, size = current_patch->size(MAL, Ax); j < size; j++) {
      
      ind = current_patch->get(MAL, Ax, j);
      trait = dynamic_cast<TTQuanti*> (ind->getTrait(_FHLinkedTraitIndex));
      
      FH<<i+1<<" ";
      
      Tval = *(double*)trait->getValue();
      
      if(print_gene){
        
        genes = (double**)trait->get_sequence();
        
        FH.precision(6);
        
        for(unsigned int l = 0; l < nb_locus; l++)
          FH<<genes[0][l]<<" "<<genes[1][l]<<" ";
        
      }
      
      FH.precision(4);
      FH<<Tval<<" ";
      if(print_genotype) FH << trait->get_genotype( ) << " ";
      
      FH<<Ax<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
      << (ind->getFather() && ind->getMother() ?
          (ind->getFather()->getHome()!=i) + (ind->getMother()->getHome()!=i) : 0)
      <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
    }
  }
}
