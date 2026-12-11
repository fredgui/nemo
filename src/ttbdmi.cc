/**
 *
 *  @file ttbdmi.cc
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
 *  Created on @date 21.12.2010
 *  @author fred
 */

#include <sstream>
#include "ttbdmi.h"
#include "tstring.h"

unsigned int TProtoBDMI::_diploGenotTableCoding3x3[3][3] = {{0,1,2},{3,4,5},{6,7,8}};
unsigned int TProtoBDMI::_diploGenotTableCoding4x4[4][4] = {{0,1,2,3},{4,5,6,7},{8,9,10,11},{12,13,14,15}};
unsigned int TT_BDMI::_haploGenotCoding[2][2] = {{0,1},{2,3}}; //fitnesses for locus pair (biallelic)
unsigned int TT_BDMI::_diploGenotCoding[2][2] = {{0,1},{2,3}}; //single locus fitness values,
                                                           //both heterozygotes have same fitness
// ----------------------------------------------------------------------------------------
// cstor
// ----------------------------------------------------------------------------------------
TProtoBDMI::TProtoBDMI() : 
_type("dmi"), _isHaploid(1), _num_locus(0), _npair(0), _mut_rate(0), _genomic_mut_rate(0), _recomb_rate(0),
_init_freq(0), _isInitSet(0), _inherit_func_ptr(0), _gamete_recomb_func_ptr(0), _mutation_func_ptr(0),
_viability_func_ptr(0), _genoTable(), _writer(0), _stater(0)
{
  set_paramset("dmi", false, this);
  
  add_parameter("dmi_loci",INT,true,false, 0, 0);
  add_parameter("dmi_is_haploid",BOOL,false,false, 0, 0);
  add_parameter("dmi_mutation_rate",DBL,true,true, 0, 1, 0);
  add_parameter("dmi_genot_table", MAT, true, 0, 0, 0);

  //genetic map parameters:
  TTProtoWithMap::addGeneticMapParameters("dmi");
  
  add_parameter("dmi_save_genotype", BOOL, false, false, 0, 0, 0);
  add_parameter("dmi_logtime", INT, false, false, 0, 0);
  add_parameter("dmi_output_dir", STR, false, false, 0, 0);

}
// ----------------------------------------------------------------------------------------
// copy cstor
// ----------------------------------------------------------------------------------------
TProtoBDMI::TProtoBDMI(const TProtoBDMI& TP) : 
_type("dmi"), _isHaploid(TP._isHaploid), _num_locus(TP._num_locus), _npair(TP._npair),
_mut_rate(TP._mut_rate), _genomic_mut_rate(TP._genomic_mut_rate), _recomb_rate(TP._recomb_rate),
_init_freq(0), _isInitSet(0), _inherit_func_ptr(TP._inherit_func_ptr),
_gamete_recomb_func_ptr(TP._gamete_recomb_func_ptr),
_mutation_func_ptr(TP._mutation_func_ptr), _viability_func_ptr(TP._viability_func_ptr),
_genoTable(TP._genoTable), _writer(0), _stater(0)
{
  _paramSet = new ParamSet( *TP._paramSet );
}
// ----------------------------------------------------------------------------------------
// dstor
// ----------------------------------------------------------------------------------------
TProtoBDMI::~TProtoBDMI()
{
  if(_stater) delete _stater;
  if(_writer) delete _writer;
  if(_init_freq) delete [] _init_freq; 
}

// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool TProtoBDMI::setParameters ()
{
  _num_locus = (unsigned int)get_parameter_value("dmi_loci");
 
 if(_num_locus%2)
    return error("dmi trait: the number of loci must be an even number; incompatible loci go by pair!\n");

  _npair = _num_locus/2;
  _mut_rate = get_parameter_value("dmi_mutation_rate");
  
  if(get_parameter("dmi_is_haploid")->isSet())
    _isHaploid = (bool)get_parameter_value("dmi_is_haploid");
  else 
    _isHaploid = 0; //diploid by default
  
  _genomic_mut_rate = _num_locus * _mut_rate * (_isHaploid ? 1 : 2);
  
  if(_isHaploid){
    _inherit_func_ptr =   &TT_BDMI::inherit_haplo;
    _mutation_func_ptr =  &TT_BDMI::mutate_haplo;
    _viability_func_ptr = &TT_BDMI::viability_haplo;
  } else {
    _inherit_func_ptr =   &TT_BDMI::inherit_diplo;
    _mutation_func_ptr =  &TT_BDMI::mutate_diplo;
    _viability_func_ptr = &TT_BDMI::viability_diplo;
  }
  
  //setting the incompatibility table:
  get_parameter("dmi_genot_table")->getMatrix(&_genoTable);
  
  //checks on size of genoTable
  if(_isHaploid && _genoTable.ncols() != 4)
    return error("dmi trait: the genotype fitness table must have 4 elements per locus pair in the haploid case.");
  
  if(!_isHaploid) {
    if(_genoTable.ncols() != 9 && _genoTable.ncols() != 16)
      return error("dmi trait: the genotype fitness table must have 9 or 16 elements per locus pair in the diploid case.");
  }
  
  if(_genoTable.nrows() > _npair )
    return error("dmi trait: the number of rows of the genotype fitness table exceeds the number of locus pairs.\n");
  
  if(_genoTable.nrows() < _npair ) {
  // we need to expand the table, copying the existing rows to complete the table
    TMatrix cpymat(_genoTable);

    _genoTable.reset(_npair, cpymat.ncols());

    _genoTable.copy_recycle(cpymat);
  }

  if(_genoTable.ncols() == 9)
  {
    // expand to the 16 genotype values; we copy the heterozygotes values (aABB -> AaBB, etc)
    // the order is:
    // 9 elements: {0=AABB, 1=AABb/AAbB, 2=AAbb}, {3=AaBB/aABB, 4=AaBb/aABb/AabB/aAbB, 5=Aabb/aAbb}, {6=aaBB, 7=aaBb/aabB, 8=aabb}
    // 16 elements:{0=AABB, 1=AABb, 2=AAbB, 3=AAbb},{4=AaBB, 5=AaBb, 6=AabB, 7=Aabb},{8=aABB, 9=aABb, 10=aAbB, 11=aAbb},{12=aaBB, 13=aaBb, 14=aabB, 15=aabb}

    // indexes of elements in the 9-table to convert a 9-table into a 16-table:
    unsigned int index[16] = {0,1,1,2,3,4,4,5,3,4,4,5,6,7,7,8};

    //backup:
    TMatrix oldmat(_genoTable);

    //expand the genotable to hold 16 elements per row
    _genoTable.reset(oldmat.nrows(), 16);

    //copy values from the 9-table into the 16-table using the indexes of elements in the 9-table
    for(unsigned int i = 0; i < oldmat.nrows(); ++i)
      for(unsigned int j = 0; j < 16; ++j)
        _genoTable.set(i, j, oldmat.get(i, index[j]));

  }
  
  _isInitSet = 0;
  
#ifdef _DEBUG_
  message("::TProtoBDMI::\nFitness table:\n");
  showGenoTable(_npair);
#endif

  //  RECOMBINATION ------------------------------------------------------------------------------------

  //bypass the genetic map for free recombination to save significant time:
  //this is done whenever the recombination rate is set to 0.5

  if( TTProtoWithMap::isRecombinationFree("dmi")) { //test all possible options to set recomb rate = 0.5

    TTProtoWithMap::_recombRate = 0.5;

    _gamete_recomb_func_ptr = &TProtoBDMI::inherit_free;

  } else {
    // loci are not independent, ie recomb rate < 0.5

    // the loci positions will be registered in the genetic map
    if( !TTProtoWithMap::setGeneticMapParameters ("dmi") ) return false;

    _gamete_recomb_func_ptr = &TProtoBDMI::inherit_low;

  }

 return true;
}
// ----------------------------------------------------------------------------------------
// loadFileServices
// ----------------------------------------------------------------------------------------
void TProtoBDMI::loadFileServices  (FileServices* loader)
{
  //writer
  if(get_parameter("dmi_save_genotype")->isSet()) {
    
    if(_writer == NULL) _writer = new TTBDMI_FH(this);
    
    Param* param = get_parameter("dmi_logtime");
    
    if(!param->isSet() )
      fatal("dmi trait::parameter \"dmi_logtime\" is required to set the periodicity of the output file\n");

    if(param->isMatrix()) {
      
      TMatrix temp;

      param->getMatrix(&temp);

      _writer->set_multi(true, true, 1, &temp, get_parameter("dmi_output_dir")->getArg(), this);
      
    } else {      
      //           rpl_per, gen_per, rpl_occ, gen_occ, rank, path, self-ref
      _writer->set(true, true, 1, (int)param->getValue(), 0, get_parameter("dmi_output_dir")->getArg(),this);
    }
    
    loader->attach(_writer);
    
  } else if(_writer != NULL) {
    delete _writer;
    _writer = NULL;
  }
}
// ----------------------------------------------------------------------------------------
// loadStatServices
// ----------------------------------------------------------------------------------------
void TProtoBDMI::loadStatServices ( StatServices* loader ) 
{
  if(_stater != NULL) 
    delete _stater;
  
  _stater = new TTBDMI_SH(this);
  
  loader->attach(_stater);
}
// ----------------------------------------------------------------------------------------
// hatch
// ----------------------------------------------------------------------------------------
TTrait* TProtoBDMI::hatch ()
{
  TT_BDMI* chick = new TT_BDMI();
  
  chick->set_proto (this);
  return chick;
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TProtoBDMI::set_init_freq (double* val, unsigned int size)
{
  assert(size == _num_locus);
  
  if(_init_freq) delete [] _init_freq;
  
  _init_freq = new double [size];
  
  memcpy(_init_freq, val, size*sizeof(double));

  _isInitSet = true;
}
// ----------------------------------------------------------------------------------------
// showGenoTable
// ----------------------------------------------------------------------------------------
void TProtoBDMI::showGenoTable (unsigned int nrows)
{
  unsigned int len = (_isHaploid ? 4 : 16);

  if(_isHaploid)
    cout << "AB\taB\tAb\tab\n";
  else
    cout << "AABB\tAaBB\taaBB\t AABb\tAaBb\taaBb\t AAbb\tAabb\taabb\n";
  
  for (unsigned int i = 0; i < nrows; ++i) {
    cout << i+1 << ": ";
    for (unsigned int j = 0; j < len ; ++j) {
      cout << _genoTable.get(i, j) << "\t";
    }
  cout << endl;
  }
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoBDMI::gamete_recombination (sex_t SEX, bitstring& seq, const bitstring* parent)
{
  (this->* _gamete_recomb_func_ptr)(SEX, seq, parent);
}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
inline void TProtoBDMI::inherit_free (sex_t SEX, bitstring& seq, const bitstring* parent)
{
  // Word-level free recombination: each locus is independently inherited from one of the two
  // parental chromosomes with probability 1/2, using a random 64-bit mask (RandULong now fills
  // all 64 bits). offspring = (parent0 & mask) | (parent1 & ~mask). Statistically identical to
  // the former per-locus loop but processes 64 loci per iteration.
  size_t nwords = seq.nb_words();

  for (size_t w = 0; w < nwords; ++w) {
    bitstring::_ul mask = RAND::RandULong();
    *seq.getword_atIdx(w) = (*parent[0].getword_atIdx(w) & mask)
                          | (*parent[1].getword_atIdx(w) & ~mask);
  }
}
// ----------------------------------------------------------------------------------------
// inherit_low
// ----------------------------------------------------------------------------------------
inline void TProtoBDMI::inherit_low (sex_t SEX,  bitstring& seq, const bitstring* parent)
{
  
  unsigned int prevLoc = 0;

  
  //the table containing the loci at which x-overs happen; < position, side >
  vector< pair<unsigned int, unsigned int> > recTable = _map.reduceJunctions(SEX, _mapIndex);


#ifdef _REC_DEBUG_
  //number of x-overs
  unsigned int nbRec = recTable.size();
  cout << "TProtoBDMI::inherit_low; nb Rec = "<<nbRec - 1<<endl;
  cout << "   --sex = "<<SEX<<"\n";
#endif

  //  unsigned int num_copied = 0;

  vector< pair<unsigned int, unsigned int> >::const_iterator xover = recTable.begin();

  while(xover != recTable.end()) {

#ifdef _REC_DEBUG_
    cout<< "   copy seq from "<<prevLoc<<" to "<<xover->first
        <<" ("<<(xover->first - prevLoc)<<" loc) ("
        <<(xover->first - prevLoc)
        <<" bits) on side "<<xover->second<<std::endl;
#endif

    seq.copy( parent[xover->second], prevLoc, xover->first);

    prevLoc = xover->first;

    xover++;
  }
  
  
//  bool flipper;
//
//  vector< unsigned int >& recTable = _map.getRecLoci(SEX, _mapIndex);
//  vector< bool > & firstRecPos = _map.getFirstRecPosition(SEX);
//
//  nbRec = recTable.size();
//
//  for(unsigned int c = 0, stride = 0, rec = 0; c < _numChromosome; ++c) {
//
//    flipper = firstRecPos[c];
//
//    chrm_bloc = stride + _numLociPerChrmsm[c]; //number of loci considered so far
//
//    prevLoc = stride; //stride is the first locus of a chromosome
//
//    //do recombination chromosome-wise
//    for(; recTable[rec] < chrm_bloc && rec < nbRec; rec++) {
//
//      seq->copy( *parent[flipper], prevLoc, recTable[rec]);
//
//      prevLoc = recTable[rec];
//
//      flipper = !flipper;
//    }
//
//    //copy what's left between the last x-over point and the end of the chrmsme
//    seq->copy( *parent[flipper], prevLoc, chrm_bloc);
//
//    stride += _numLociPerChrmsm[c];
//
//  }

}

bool TProtoBDMI::retrieve_data (BinaryStorageBuffer* reader)
{
  int dummy_int;
  bool dummy_bool;

  reader->read(&dummy_int, sizeof(int));

  if(dummy_int != _num_locus) {
    warning("DMI mutation trait::locus number in binary source file differs from parameter value!\n\
 >>>> adjusting locus number to match source population: %i set to %i\n", _num_locus, dummy_int);
    _num_locus = dummy_int;
  }
  reader->read(&_isHaploid, sizeof(bool));

  if(dummy_bool != _isHaploid){
    warning("DMI mutation trait::haploidy in binary source file differs from parameter value!\n\
 >>>> adjusting haploidy to match source population: %i set to %i\n", _isHaploid, dummy_bool);
    _isHaploid = dummy_bool;
  }

  return true;
}


// ----------------------------------------------------------------------------------------

//                             TT_BDMI/

// ----------------------------------------------------------------------------------------
// operator=
// ----------------------------------------------------------------------------------------
TT_BDMI& TT_BDMI::operator=(const TTrait& T)
{
  const TT_BDMI& TD = dynamic_cast<const TT_BDMI&> (T);
  if(this != &TD) {
    
    _myProto->_num_locus = TD._myProto->_num_locus;
//    _mut_rate = TD._mut_rate;
//    _recomb_rate = TD._recomb_rate;
//    _genomic_mut_rate = TD._genomic_mut_rate;
    _myProto->_isHaploid = TD._myProto->_isHaploid;
//    _inherit_func_ptr = TD._inherit_func_ptr;
//    _mutation_func_ptr = TD._mutation_func_ptr;
//    _viability_func_ptr = TD._viability_func_ptr;
    //deallocate any previous _sequence memory:
    reset();
    //allocate _sequence memory:
    init();
    //copy _sequence:
    _sequence[0].copy(TD._sequence[0]);
    if(!_myProto->_isHaploid) _sequence[1].copy(TD._sequence[1]);
    
    set_value();
  }
  return *this;
}
// ----------------------------------------------------------------------------------------
// operator==
// ----------------------------------------------------------------------------------------
bool TT_BDMI::operator==(const TTrait& T)
{
  if(_myProto->get_type().compare(T.get_type()) != 0) return false;
  
  const TT_BDMI& TD = dynamic_cast<const TT_BDMI&> (T);
  if(this != &TD) {
    if(_myProto->_num_locus != TD._myProto->_num_locus) return false;
    if(_myProto->_isHaploid != TD._myProto->_isHaploid) return false;
  }
  return true;
}
// ----------------------------------------------------------------------------------------
// operator!=
// ----------------------------------------------------------------------------------------
bool TT_BDMI::operator!=(const TTrait& T)
{
  if(!((*this) == T))
    return true;
  else
    return false;
}
// ----------------------------------------------------------------------------------------
// get_allele
// ----------------------------------------------------------------------------------------
unsigned int TT_BDMI::get_allele (int loc, int all) const
{
  assert(loc < _myProto->get_locus_number() && all < 2);
  return (unsigned int)_sequence[all][loc];
}
// ----------------------------------------------------------------------------------------
// get_allele_value
// ----------------------------------------------------------------------------------------
double TT_BDMI::get_allele_value (int loc, int all) const
{
  if(_myProto->_isHaploid)
	  return _myProto->getGenoFitnessHaplo(loc, all);
  else
	  return _myProto->getGenoFitnessDiplo(loc, all);
}
/*Be aware that the set_allele_value here changes the mutation effect for all individuals in the pop!!
 * Also, 'locus' refers to a locus _pair_ of incompatible loci, and 'allele' to one of the genotypes.*/
// ----------------------------------------------------------------------------------------
// set_allele_value
// ----------------------------------------------------------------------------------------
void TT_BDMI::set_allele_value (unsigned int locus, unsigned int allele, double value)
{
  _myProto->setGenoFitnessValue(locus, allele, value);
}
// ----------------------------------------------------------------------------------------
// init
// ----------------------------------------------------------------------------------------
void TT_BDMI::init ()
{  
  
  _sequence[0].reset(_myProto->_num_locus);

  if(!_myProto->_isHaploid)
    _sequence[1].reset(_myProto->_num_locus);
}
// ----------------------------------------------------------------------------------------
// reset
// ----------------------------------------------------------------------------------------
void TT_BDMI::reset ()
{
  _sequence[0].reset();
  _sequence[1].reset();
}
// ----------------------------------------------------------------------------------------
// set_sequence
// ----------------------------------------------------------------------------------------
void TT_BDMI::set_sequence(bitstring** seq)
{
  reset();
  init();

  _sequence[0].copy(*seq[0]);

  if(!_myProto->_isHaploid) _sequence[1].copy(*seq[1]);
}
// ----------------------------------------------------------------------------------------
// init_sequence
// ----------------------------------------------------------------------------------------
void TT_BDMI::init_sequence ()
{
  _sequence[0].reset(_myProto->_num_locus);  //sets all bits to 0

  if(!_myProto->_isHaploid){

    _sequence[1].reset(_myProto->_num_locus);
  }

  if(_myProto->isInitSet()) {

    for(unsigned int i = 0; i < _myProto->_num_locus; i++) {

      if( RAND::Uniform() < _myProto->get_init_freq(i) ) 
        _sequence[0].set(i);
      
      if( !_myProto->_isHaploid )
        if ( RAND::Uniform() < _myProto->get_init_freq(i) )
          _sequence[1].set(i);
    } 
  }

}
// ----------------------------------------------------------------------------------------
// inherit
// ----------------------------------------------------------------------------------------
void TT_BDMI::inherit (const TTrait* mother, const TTrait* father)
{
  (this->* _myProto->_inherit_func_ptr) (mother, father);
}
// ----------------------------------------------------------------------------------------
// inherit_diplo
// ----------------------------------------------------------------------------------------
void TT_BDMI::inherit_diplo (const TTrait* mother, const TTrait* father)
{
  const bitstring* mother_seq = dynamic_cast<const TT_BDMI*>(mother)->get_genome_sequence();
  const bitstring* father_seq = dynamic_cast<const TT_BDMI*>(father)->get_genome_sequence();
  
  _myProto->gamete_recombination(FEM, _sequence[FEM], mother_seq);
  _myProto->gamete_recombination(MAL, _sequence[MAL], father_seq);
}
// ----------------------------------------------------------------------------------------
// inherit_haplo
// ----------------------------------------------------------------------------------------
void TT_BDMI::inherit_haplo (const TTrait* mother, const TTrait* father)
{
  bitstring diplogenome[2]; //build a diploid genome; but we copy the incoming sequences, not great...
  diplogenome[0] = dynamic_cast<const TT_BDMI*>(mother)->get_bit_sequence(0);
  diplogenome[1] = dynamic_cast<const TT_BDMI*>(father)->get_bit_sequence(0);

  _myProto->gamete_recombination(sex_t(0), _sequence[0], &diplogenome[0]);
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TT_BDMI::mutate()
{
  (this->*_myProto->_mutation_func_ptr)();
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TT_BDMI::mutate_haplo ()
{
  unsigned int NbMut;
  
  NbMut = (unsigned int)RAND::Poisson(_myProto->_genomic_mut_rate);
  
  while(NbMut != 0) {  
    
    _sequence[0].flip(  RAND::Uniform( _myProto->_num_locus ) );
    
    NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// mutate
// ----------------------------------------------------------------------------------------
inline void TT_BDMI::mutate_diplo ()
{
  unsigned int NbMut;
  
  NbMut = (unsigned int)RAND::Poisson(_myProto->_genomic_mut_rate);
  
  while(NbMut != 0) {  
    
    _sequence[ RAND::RandBool() ].flip(  RAND::Uniform( _myProto->_num_locus ) );
    
    NbMut--;
  }
}
// ----------------------------------------------------------------------------------------
// set_value
// ----------------------------------------------------------------------------------------
inline void TT_BDMI::set_value ()
{
  _phenotype = (this->*_myProto->_viability_func_ptr)();
}
// ----------------------------------------------------------------------------------------
// viability_haplo
// ----------------------------------------------------------------------------------------
inline double TT_BDMI::viability_haplo ( )
{
  double viab = 1;
  
  for (unsigned int pair = 0, i = 0; pair < _myProto->_npair && i < _myProto->_num_locus; ++pair) {
    viab *= 1 + _myProto->getGenoFitnessHaplo( pair , 
                          _haploGenotCoding[ _sequence[0][i] ][ _sequence[0][i+1] ]);
    i += 2;
  }
  return viab;
}
// ----------------------------------------------------------------------------------------
// viability_diplo
// ----------------------------------------------------------------------------------------
inline double TT_BDMI::viability_diplo ( )
{
  double viab = 1;
//cout << "\nTT_BDMI::viability_diplo\n";
//  cout << "  sequence[0].size(): "<<(*_sequence[0]).size()
//  << "  sequence[0].nb_words(): "<<(*_sequence[0]).nb_words()<<endl;
//  cout << "  sequence[1].size(): "<<(*_sequence[1]).size()
//  << "  sequence[1].nb_words(): "<<(*_sequence[1]).nb_words()<<endl;
  
  for (unsigned int pair = 0, i = 0; pair < _myProto->_npair && i < _myProto->_num_locus; ++pair) {
    viab *= 1 + _myProto->getGenoFitnessDiplo( pair , //locus number
            _diploGenotCoding[ _sequence[0][i] ][ _sequence[1][i] ], //first locus
            _diploGenotCoding[ _sequence[0][i+1] ][ _sequence[1][i+1] ]); //second locus
    i += 2;
  }
  return viab; 
}
// ----------------------------------------------------------------------------------------
// show_up
// ----------------------------------------------------------------------------------------
void TT_BDMI::show_up ()
{
  set_value();
  std::cout<<"\n   Trait type: dmi"
  <<"\n        value: "<<*(double*)getValue()
  <<"\n     num loci: "<<_myProto->_num_locus
  <<"\nfitness table: "<<endl;
  _myProto->showGenoTable(_myProto->_npair);
  
  cout<<"\n     sequence: "<<endl;
  cout<<"0: ";
  for(unsigned int i = 0; i < _myProto->_num_locus && i < 64; i++)
    cout<<(unsigned int)_sequence[0][i];
  cout<<endl;
  
  if(!_myProto->_isHaploid) {
    cout<<"1: ";
    for(unsigned int i = 0; i < _myProto->_num_locus && i < 64; i++)
      cout<<(unsigned int)_sequence[1][i];
  }
  cout<<endl;
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
void TT_BDMI::store_data(BinaryStorageBuffer* saver)
{
  size_t wnb = _sequence[0].nb_words();
  size_t bytes = sizeof(bitstring::_ul);

  for(size_t i = 0; i < wnb; i++)
    saver->store(_sequence[0].getword_atIdx(i), bytes);

  if(!_myProto->_isHaploid){
    for(size_t i = 0; i < wnb; i++)
      saver->store(_sequence[1].getword_atIdx(i), bytes);
  }
}
// ----------------------------------------------------------------------------------------
// store_data
// ----------------------------------------------------------------------------------------
bool TT_BDMI::retrieve_data  (BinaryStorageBuffer* reader)
{
  size_t wnb = _sequence[0].nb_words();
  size_t bytes = wnb * sizeof(bitstring::_ul);
  bitstring::_ul *srce = new bitstring::_ul [wnb];

  reader->read(srce, bytes);
  _sequence[0].set_data(srce,wnb);

  if(!_myProto->_isHaploid){
    reader->read(srce, bytes);
    _sequence[1].set_data(srce,wnb);
  }

  delete [] srce;

  return true;
}
// ----------------------------------------------------------------------------------------

//                             TTBDMI_FH/

// ----------------------------------------------------------------------------------------
// write
// ----------------------------------------------------------------------------------------
void TTBDMI_FH::FHwrite ()
{
  if(!_pop->isAlive()) return;

  // get sub sampled pop, if pop was sub sampled, otherwise points to main pop
  _pop = get_service()->getSampledPop();

  string filename = get_filename();
  
  ofstream FILE (filename.c_str(), ios::out);
  std::ios_base::sync_with_stdio(false); // better for writing performances

  if(!FILE) fatal("could not open DMI output file\n");
  
  
  Patch* current_patch;
  int patchNbr = _pop->getPatchNbr();
  
  FILE<<"pop ";
  
  for(int i = 0; i < _FHLinkedTrait->get_num_locus(); i++)
    FILE<<"loc"<<i+1<<" ";
  
  FILE<<"W age sex home ped isMigrant father mother ID\n";

  for (int i = 0; i < patchNbr; ++i) {
    
    current_patch = _pop->getPatch(i);

    if(_FHLinkedTrait->isHaploid()) {
      write_haplo(current_patch, FEM, OFFSx, FILE);
      write_haplo(current_patch, MAL, OFFSx, FILE);
      write_haplo(current_patch, FEM, ADLTx, FILE);
      write_haplo(current_patch, MAL, ADLTx, FILE);
    } else {
      write_diplo(current_patch, FEM, OFFSx, FILE);
      write_diplo(current_patch, MAL, OFFSx, FILE);
      write_diplo(current_patch, FEM, ADLTx, FILE);
      write_diplo(current_patch, MAL, ADLTx, FILE);
    }
  }    

  FILE.close();

  std::ios_base::sync_with_stdio(true); // reset

  // reset main ptr to main pop
  _pop = get_service()->get_pop_ptr();
}
// ----------------------------------------------------------------------------------------
// write
// ----------------------------------------------------------------------------------------
void TTBDMI_FH::write_haplo (Patch* patch, sex_t SEX, age_idx AGE, ofstream& FH)
{
  const bitstring* seq;
  Individual *ind;
  TT_BDMI* trait;
 
 for (unsigned int j = 0, size = patch->size(SEX, AGE); j < size; ++j) {
    
    FH<<patch->getID()+1<<" ";
    ind = patch->get(SEX, AGE, j);
    trait = dynamic_cast<TT_BDMI*>(ind->getTrait(_FHLinkedTraitIndex));
    seq = trait->get_genome_sequence();
    
    for(int k = 0; k < _FHLinkedTrait->get_num_locus(); ++k)
      FH<<seq[0][k]<<" ";
    
    FH <<*(double*)trait->getValue()<<" "<<AGE<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
        << (ind->getFather() && ind->getMother() ?
            (ind->getFather()->getHome()!= patch->getID() ) + (ind->getMother()->getHome()!= patch->getID() ) : 0)
            <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;

  }
  
}
// ----------------------------------------------------------------------------------------
// write
// ----------------------------------------------------------------------------------------
void TTBDMI_FH::write_diplo (Patch* patch, sex_t SEX, age_idx AGE, ofstream& FH)
{
  const bitstring* seq;
  Individual *ind;
  TT_BDMI* trait;

  for (unsigned int j = 0, size = patch->size(SEX, AGE); j < size; ++j) {
    
    FH<<patch->getID()+1<<" ";
    ind = patch->get(SEX, AGE, j);
    trait = dynamic_cast<TT_BDMI*>(ind->getTrait(_FHLinkedTraitIndex));
    seq = trait->get_genome_sequence();
    
    for(int k = 0; k < _FHLinkedTrait->get_num_locus(); ++k)
      FH<<seq[0][k]<<seq[1][k]<<" ";
    
    FH <<*(double*)trait->getValue()<<" "<<AGE<<" "<<ind->getSex()<<" "<<ind->getHome()+1<<" "<<ind->getPedigreeClass()<<" "
        << (ind->getFather() && ind->getMother() ?
            (ind->getFather()->getHome()!= patch->getID() ) + (ind->getMother()->getHome()!= patch->getID() ) : 0)
            <<" "<<ind->getFatherID()<<" "<<ind->getMotherID()<<" "<<ind->getID()<<std::endl;
  }
  
}

// ------------------------------------------------------------------------------

//                             TTBDMI_SH/

// ----------------------------------------------------------------------------------------
// setStatRecorders
// ----------------------------------------------------------------------------------------
bool TTBDMI_SH::setStatRecorders (string& token)
{
#ifdef _DEBUG_
  message("-TTBDMI_SH::setStatRecorders ");
#endif
  if(token == "dmi") {
    
      addStats(OFFSPRG);
      addStats(ADULTS);
    
  } else if(token == "off.dmi") {
    
      addStats(OFFSPRG);
    
  } else if(token == "adlt.dmi") {
    
      addStats(ADULTS);
    
  } else
    return false;
  
  return true;
}
// ----------------------------------------------------------------------------------------
// addStats
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::addStats(age_t AGE)
{
  string prefix = (AGE == ADULTS ? "adlt." : "off.");
  ostringstream name;
  void (TTBDMI_SH::* setter) () = (AGE == ADULTS ?
                                            &TTBDMI_SH::setAdultStats :
                                            &TTBDMI_SH::setOffsprgStats);
  
  add("", prefix + "dmi.freq", AGE, 0, 0, &TTBDMI_SH::getFreq, 0, 0, setter);
  add("", prefix + "dmi.icmp", AGE, 0, 0, &TTBDMI_SH::getFreqIcmp, 0, 0, 0);
  for (unsigned int i = 0; i < _pop->getPatchNbr(); ++i) {
    name << prefix << "dmi.p" << i+1;
    add("", name.str(), AGE, i, 0, 0, &TTBDMI_SH::getPatchFreq, 0, 0);
    name.str(""); //reset the string
  }
  for (unsigned int i = 0; i < _pop->getPatchNbr(); ++i) {
    name << prefix << "icmp.p" << i+1;
    add("", name.str(), AGE, i, 0, 0, &TTBDMI_SH::getPatchIcmp, 0, 0);
    name.str("");
  }
  
}
// ----------------------------------------------------------------------------------------
// setAdultStats
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::setAdultStats () 
{
  if( _SHLinkedTrait->isHaploid()) setStats(ADLTx, &TTBDMI_SH::countAllele_haplo);
  else setStats(ADLTx, &TTBDMI_SH::countAllele_diplo);
}
// ----------------------------------------------------------------------------------------
// setOffsprgStats
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::setOffsprgStats ()
{
  if( _SHLinkedTrait->isHaploid()) setStats(OFFSx, &TTBDMI_SH::countAllele_haplo);
  else setStats(OFFSx, &TTBDMI_SH::countAllele_diplo);
}
// ----------------------------------------------------------------------------------------
// setStats_Haplo
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::setStats(age_idx agex, void(TTBDMI_SH::* cntFunc)(Patch*,sex_t,age_idx,double**,double**))
{
  unsigned int i, nb_ind = 0, nb_patch = 0;
  unsigned int nb_locus = _SHLinkedTrait->get_num_locus();
  unsigned int num_pair;
  unsigned int psize=0;
  unsigned int npatch=_pop->getPatchNbr();

  Patch* current_patch;
      
  num_pair = nb_locus/2;

  double* freqTable = new double [nb_locus];
  double* icmpTable = new double [num_pair];
  double** patchFreqTable = new double* [npatch];
  double** patchIcmpTable = new double* [npatch];

  for(i = 0; i < nb_locus; ++i)
    freqTable[i] = 0;
  
  for(i = 0; i < num_pair; ++i)
    icmpTable[i] = 0;

  //init patch tables:
  if(_patchFreq) delete [] _patchFreq;
  _patchFreq = new double [npatch];
  
  if(_patchIcmp) delete [] _patchIcmp;
  _patchIcmp = new double [npatch];

  //patch loop:
  for(i = 0; i < npatch; ++i) {
    
    current_patch = _pop->getPatch(i);

    patchFreqTable[i] = new double [nb_locus];
    for(unsigned int j = 0; j < nb_locus; ++j) patchFreqTable[i][j] = 0;
    
    patchIcmpTable[i] = new double [num_pair];
    for(unsigned int j = 0; j < num_pair; ++j) patchIcmpTable[i][j] = 0;
    
    _patchFreq[i] = 0;
    _patchIcmp[i] = 0;

    if( (psize = current_patch->size(agex)) == 0) continue;
    
    nb_patch++;
    
    nb_ind += psize;

    (this->* cntFunc) (current_patch, FEM, agex, patchFreqTable, patchIcmpTable);
    (this->* cntFunc) (current_patch, MAL, agex, patchFreqTable, patchIcmpTable);
    
    //mut frequ.
    for(unsigned int k = 0; k < nb_locus; ++k)
      _patchFreq[i] += patchFreqTable[i][k]/psize;
    
    if(_SHLinkedTrait->isHaploid()) _patchFreq[i] /= nb_locus;
    else _patchFreq[i] /= 2*nb_locus;

    //incompatibilities:
    for(unsigned int k = 0; k < num_pair; ++k)
      _patchIcmp[i] += patchIcmpTable[i][k]/psize;
    
    _patchIcmp[i] /= num_pair;

    
  }//end for Patch
  
  //set pop means
  //mut frequ:
  _freq = 0;
  
  for(i = 0; i < npatch; ++i)  _freq += _patchFreq[i];
  
  _freq /= npatch;
  
  //Incompatibilities:
  _freqIcomp = 0;
  
  for(i = 0; i < npatch; ++i)  _freqIcomp += _patchIcmp[i];
  
  _freqIcomp /= npatch;
  
  
  delete [] freqTable;
  delete [] icmpTable;
  for(i = 0; i < npatch; ++i) {
    delete [] patchFreqTable[i];
    delete [] patchIcmpTable[i];
  }
  delete [] patchFreqTable;
  delete [] patchIcmpTable;
}
// ----------------------------------------------------------------------------------------
// countAllele_haplo
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::countAllele_haplo (Patch *patch, sex_t SEX, age_idx AGE, double **frqTab, double **icpTab)
{
  TT_BDMI* trait;
  unsigned int l, a1, a2, num_pair = _SHLinkedTrait->get_num_locus()/2;
  
  for(unsigned int j = 0; j < patch->size(SEX, AGE); ++j) {
    
    trait = dynamic_cast< TT_BDMI* > ( patch->get( SEX, AGE, j )->getTrait( _SHLinkedTraitIndex ) );
    
    l = 0;
    for(unsigned int k = 0; k < num_pair; ++k) {
      
      a1 = trait->get_num_mut_haplo(l);
      frqTab[patch->getID()][l++] += a1;
      
      a2 = trait->get_num_mut_haplo(l);
      frqTab[patch->getID()][l++] += a2;
      
      icpTab[patch->getID()][k] += a1 ^ a2;
    }
  }
}
// ----------------------------------------------------------------------------------------
// countAllele_diplo
// ----------------------------------------------------------------------------------------
void TTBDMI_SH::countAllele_diplo (Patch *patch, sex_t SEX, age_idx AGE, double **frqTab, double **icpTab)
{
  TT_BDMI* trait;
  unsigned int l, a1, a2, num_pair = _SHLinkedTrait->get_num_locus()/2;
  
  for(unsigned int j = 0; j < patch->size(SEX, AGE); ++j) {
    
    trait = dynamic_cast< TT_BDMI* > ( patch->get( SEX, AGE, j )->getTrait( _SHLinkedTraitIndex ) );
    
    l = 0;
    for(unsigned int k = 0; k < num_pair; ++k) {
      
      a1 = trait->get_num_mut_diplo(l);
      frqTab[patch->getID()][l++] += a1;
      
      a2 = trait->get_num_mut_diplo(l);
      frqTab[patch->getID()][l++] += a2;
      
      icpTab[patch->getID()][k] += ((a1 == 1) && (a2 == 1));
    }
  }
}

// ----------------------------------------------------------------------------------------

//                             LCE_Init_BDMI/

// ----------------------------------------------------------------------------------------
// LCE_Init_BDMI
// ----------------------------------------------------------------------------------------
LCE_Init_BDMI::LCE_Init_BDMI ( ) : LifeCycleEvent("dmi_init","dmi"), _nLocus(0)
{
  add_parameter("dmi_init_freq", MAT, true, false, 0, 0, 0);
  add_parameter("dmi_init_patch", MAT, false, false, 0, 0, 0);
//  add_parameter("dmi_inoculum_alleles", MAT, false, false, 0, 0, 0);
//  add_parameter("dmi_inoculum_size", INT, false, false, 0, 0, 0);
}
// ----------------------------------------------------------------------------------------
// setParameters
// ----------------------------------------------------------------------------------------
bool LCE_Init_BDMI::setParameters ( )
{
  TMatrix freq_mat, pat_mat;
  unsigned int patchNbr = _popPtr->getPatchNbr();
  TProtoBDMI* proto = dynamic_cast<TProtoBDMI*> ( _popPtr->getTraitPrototype("dmi") );
  bool isPatchSpecific = false;
  
  _nLocus = proto->get_num_locus();
  
  _paramSet->getMatrix("dmi_init_freq", &freq_mat);
  
  if(get_parameter("dmi_init_patch")->isSet()) {
    _paramSet->getMatrix("dmi_init_patch", &pat_mat);
    isPatchSpecific = true;
  }
  
  unsigned int ncol = freq_mat.ncols(); //nbr of loci = nbr of col
  unsigned int npat = freq_mat.nrows(); //nbr of diff. value / locus, may be <= patchNbr
  
  //we have two possible configurations:
  // 1. ncol == 1; same value for all loci in a patch but varies among patches, with possible repetition of a pattern
  // 2. ncol == no loci && npat <= no patches; locus freq change in each patch following a pattern (same if npat == 1)
  if(npat > patchNbr) {
    return error("The number of rows in \"dmi_init_freq\" is greater than the number of patches, must be at least equal to it.");
  }  
  if(ncol > _nLocus) {
    return error("The number of columns in \"dmi_init_freq\" is greater than number of loci, must be at least equal to it.\n");
  }
  
  _init_freq.reset(patchNbr, _nLocus);
  
  bool status;
  if ( isPatchSpecific )
    status = setPatchFreq(freq_mat, pat_mat, patchNbr);
  else 
    status = setSpatialPattern(freq_mat, patchNbr);
  
  return status;
}
// ----------------------------------------------------------------------------------------
// setSpatialPattern
// ----------------------------------------------------------------------------------------

bool LCE_Init_BDMI::setSpatialPattern(TMatrix& freq_mat, unsigned int patchNbr)
{  
  unsigned int ncol = freq_mat.getNbCols();
  unsigned int npat = freq_mat.getNbRows();

  for(unsigned int i = 0; i < patchNbr; ++i) {
    
    if(npat < patchNbr) {//repetition of a pattern
      
      if(ncol == 1)
        for(unsigned int j = 0; j < _nLocus; j++) 
          _init_freq.set(i, j, freq_mat.get(i % npat, 0));
      else if (ncol < _nLocus)
        for(unsigned int j = 0; j < _nLocus; j++)
          _init_freq.set(i, j, freq_mat.get(i % npat, j % ncol));
      else
       for(unsigned int j = 0; j < _nLocus; j++)
          _init_freq.set(i, j, freq_mat.get(i % npat, j));
      
    } else {//different values for each Patch
      
      if(ncol == 1)
        for(unsigned int j = 0; j < _nLocus; j++) 
          _init_freq.set(i, j, freq_mat.get(i, 0));
      else if (ncol < _nLocus)
        for(unsigned int j = 0; j < _nLocus; j++)
          _init_freq.set(i, j, freq_mat.get(i, j % ncol));
      else
        for(unsigned int j = 0; j < _nLocus; j++)
          _init_freq.set(i, j, freq_mat.get(i, j));
    }
  }

  return true;
}
// ----------------------------------------------------------------------------------------
// setPatchFreq
// ----------------------------------------------------------------------------------------
bool LCE_Init_BDMI::setPatchFreq(TMatrix& freq_mat,TMatrix& pat_mat, unsigned int patchNbr)
{
  unsigned int ncol = freq_mat.getNbCols();
  unsigned int nrow = freq_mat.getNbRows();
  unsigned int npatch = pat_mat.getNbCols();
  
  if(nrow != npatch && nrow != 1) {
    error("Row num. of \"dmi_init_freq\" is greater than column num. of \"dmi_init_patch\"\n\
          must match it or be 1.\n");
    return false;
  }
  
  for(unsigned int i = 0, pat, row; i < npatch; ++i) {

    pat = pat_mat.get(0, i) - 1; //patch index starts at 0!
    
    row = (nrow == 1 ? 0 : i);
    
    if(ncol == 1)
      for(unsigned int j = 0; j < _nLocus; j++) 
        _init_freq.set(pat, j, freq_mat.get(row, 0));
    else if (ncol < _nLocus)
      for(unsigned int j = 0; j < _nLocus; j++)
        _init_freq.set(pat, j, freq_mat.get(row, j % ncol));
    else
      for(unsigned int j = 0; j < _nLocus; j++)
        _init_freq.set(pat, j, freq_mat.get(row, j));
  }
  
  return true;
}
// ----------------------------------------------------------------------------------------
// execute
// ----------------------------------------------------------------------------------------
void LCE_Init_BDMI::execute ( )
{
  
  if(!(_popPtr->getCurrentGeneration() == 1)) return;
  
  unsigned int patchNbr = _popPtr->getPatchNbr();
  double *values = new double[_nLocus];
  TProtoBDMI* proto = dynamic_cast<TProtoBDMI*> ( _popPtr->getTraitPrototype("dmi") );

  for (unsigned int i = 0; i < patchNbr ; i++) { 

    _init_freq.getRowView(i, _nLocus, values);
    
    proto->set_init_freq(values, _nLocus);
    
    init_value(FEM, OFFSx, _popPtr->size(FEM, OFFSPRG, i), i);
    init_value(MAL, OFFSx, _popPtr->size(MAL, OFFSPRG, i), i);
    init_value(FEM, ADLTx, _popPtr->size(FEM, ADULTS, i), i);
    init_value(MAL, ADLTx, _popPtr->size(MAL, ADULTS, i), i);
    
  }
  
  delete [] values;
}
// ----------------------------------------------------------------------------------------
// LCE_QuantiInit::init_value
// ----------------------------------------------------------------------------------------
void LCE_Init_BDMI::init_value(sex_t SEX, age_idx age, unsigned int size, unsigned int deme)
{ 
  Individual* ind;
  TT_BDMI* trait;
  
  for (unsigned int i = 0; i < size ; i++) {
    ind = _popPtr->get(SEX, age, i, deme);
    trait = dynamic_cast<TT_BDMI*> ( ind->getTrait(_LCELinkedTraitIndex) );
    trait->init_sequence();
    trait->set_value();
  }
}


