#include <iostream>
#include <sstream>
#include <string>
//#include <bitset>
//#include <time.h>
//#include "datatable.h"
//#include "fileparser.h"
#include "metapop.h"
//#include "basicsimulation.h"
//#include "binarydataloader.h"
#include "ttrait.h"
//#include "ttneutralgenes.h"
//#include "output.h"
//#include "simulation.h"
//SimRunner* SIMenv::MainSim = NULL;
//#include "binarystoragebuffer.h"
//#include "ttdeletmutations_bitset.h"
//#define GCC3 1
//#include "ttdeletmutations_bitstring.h"
#include "simulation.h"
#include "simenv.h"
#include "param.h"
#include "simcomponent.h"
#include "lifecycleevent.h"
#include "updaterservices.h"
#include "tstring.h"
//#include "LCEcomposite.h"
//#include "MPImanager.h"
//#include "Uniform.h"
#include "ttquanti.h"
#include "ttneutralgenes.h"

class test1 : public virtual LifeCycleEvent {
public:
  test1() : LifeCycleEvent("test1","") {
    cout<<"calling test1()"<<endl;

    ParamUpdater<test1>* u1 = new ParamUpdater<test1> (&test1::setParameters);
    add_parameter("test1.1", DBL, true, false, 0, 0, u1);
    add_parameter("test1.2", INT, false, false, 0, 0, u1);
    if(_paramSet!=0)_paramSet->show_up();
  }

  virtual ~test1() {}
  
  virtual bool setParameters () {cout << "setting parameters in 'test1' \n"; return true;}
  virtual void  execute () {cout << "test1::execute\n";}
  virtual LifeCycleEvent* clone ( ) { return new test1(); }
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return OFFSPRG;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  
};


class test2 : public virtual LifeCycleEvent {
public:
  test2() : LifeCycleEvent("test2","") {
    cout<<"calling test2()"<<endl;
    ParamUpdater<test2>* u1 = new ParamUpdater<test2> (&test2::updateFunc1);
    ParamUpdater<test2>* u2 = new ParamUpdater<test2> (&test2::updateFunc2);
    add_parameter("test2.1", INT, true, false, 0, 0, u1 );
    add_parameter("test2.2", INT, false, false, 0, 0, u2 );
    if(_paramSet!=0)_paramSet->show_up();
  }
  
  virtual ~test2() {}
  
  bool setParameters () {cout << "setting parameters in 'test2' \n"; return true;}
  bool updateFunc1() {cout << "calling updating function 1 in 'test2'.\n"; return true;}
  bool updateFunc2() {cout << "calling updating function 2 in 'test2'.\n"; return true;}
  virtual void  execute () {cout << "test2::execute\n";}
  virtual LifeCycleEvent* clone ( ) { return new test1(); }
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return OFFSPRG;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  
};


class test12 : public virtual test1, public virtual test2 {
    
public:
  test12() : LifeCycleEvent("test12","") {
    cout<<"calling test12()"<<endl; 
    add_parameter("test12.1", INT, true, false, 0, 0, new ParamUpdater<test12> (&test12::setParameters));
    add_parameter("test12.2", INT, false, false, 0, 0, new ParamUpdater<test12> (&test12::setParameters));
    if(_paramSet!=0)_paramSet->show_up();
  }

  virtual ~test12() {}
  
  virtual bool setParameters () {cout << "setting parameters in 'test12'.\n\t"; test1::setParameters(); return true;}
  virtual void  execute () {cout << "test12::execute\n"; }
  virtual LifeCycleEvent* clone ( ) { return new test12(); }
  virtual void loadFileServices ( FileServices* loader ) {}
  virtual void loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return OFFSPRG;}
  virtual age_t requiredAgeClass () {return ADULTS;}
  
};


//void displayElapsedTime(clock_t time);

//MPIenv *_myenv = 0;

//#ifdef HAS_GSL
//
////gsl_rng * RAND::r = 0;
//
//#include <gsl/gsl_vector.h>
//#include <gsl/gsl_matrix.h>
//#include <gsl/gsl_statistics_double.h>
//#include <gsl/gsl_math.h>
//#include <gsl/gsl_eigen.h>
//#include <gsl/gsl_linalg.h>
//
//#elif !defined(HAS_SPRNG)
//long RAND::Seed1 = 0;
//long RAND::Seed2 = 98280582;
//#endif

using namespace std;

int main (int argc, char **argv)
{
  //initialize the random generator:
//#ifdef HAS_SPRNG
//  unsigned int seed = 2*time(0)+1;
//  init_sprng( SPRNG_LFG, seed, SPRNG_DEFAULT);
//#elif defined(HAS_GSL)
//  RAND::init_gsl(gsl_rng_mt19937,time(0));
//#else
//  RAND::Seed1 = time(0);
//#endif
  
//  clock_t start, stop;

  
//  cout<<"*****"<<endl;
//  test1 Test1;
//
//  cout<<"*****"<<endl;
//  test2 Test2;
//  
//  cout<<"*****"<<endl;
//  test12 Test12;
//
//  cout<<"*****"<<endl;
//  Test12.get_paramset()->show_up();
//  cout<<endl;
//  
//  cout << "*****\nSetting param args\n\n";
//  Test12.get_paramset()->set_param("test1.1",  "(@g0 0, @g10 0.0001)");
//  Test12.get_paramset()->set_param("test1.2",  "(@g0 500, @g10 25)");
//  Test12.get_paramset()->set_param("test2.1",  "(@g0 3000, @g10 1000)");
//  Test12.get_paramset()->set_param("test2.2",  "(@g0 345, @g10 234634)");
//  Test12.get_paramset()->set_param("test12.1", "(@g0 0.0004, @g10 0.01)");
//  Test12.get_paramset()->set_param("test12.2", "(@g0 0.5, @g10 1.456)");
//  Test12.get_paramset()->show_up();
//  
//  cout << "\ntest12::\n";
//  cout << "test1.1 : "<< Test12.get_paramset()->getValue("test1.1")<<endl;
//  cout << "test1.2 : "<< Test12.get_paramset()->getValue("test1.2")<<endl;
//  cout << "test2.1 : "<< Test12.get_paramset()->getValue("test2.1")<<endl;
//  cout << "test2.2 : "<< Test12.get_paramset()->getValue("test2.2")<<endl;
//  cout << "test12.1 : "<< Test12.get_paramset()->getValue("test12.1")<<endl;
//  cout << "test12.2 : "<< Test12.get_paramset()->getValue("test12.2")<<endl;
//  
//  cout << "\n*****\nSetting the updater manager\n\n";
//  UpdaterServices ups;
//  
//  ups.load(&Test1);
//  ups.load(&Test2);
//  ups.load(&Test12);
//  ups.init();
//  
//  cout << "*****\nUpdating\n\n";
//  cout << ">> generation 1\n\n";
//  ups.notify(1);
//  
//  
//  cout << "\ntest12::\n";
//  cout << "test1.1 : "<< Test12.get_paramset()->getValue("test1.1")<<endl;
//  cout << "test1.2 : "<< Test12.get_paramset()->getValue("test1.2")<<endl;
//  cout << "test2.1 : "<< Test12.get_paramset()->getValue("test2.1")<<endl;
//  cout << "test2.2 : "<< Test12.get_paramset()->getValue("test2.2")<<endl;
//  cout << "test12.1 : "<< Test12.get_paramset()->getValue("test12.1")<<endl;
//  cout << "test12.2 : "<< Test12.get_paramset()->getValue("test12.2")<<endl;
//  
//  cout << "\n\n>> generation 10\n\n";
//  ups.notify(10);
//  
//  cout << "\ntest12::\n";
//  cout << "test1.1 : "<< Test12.get_paramset()->getValue("test1.1")<<endl;
//  cout << "test1.2 : "<< Test12.get_paramset()->getValue("test1.2")<<endl;
//  cout << "test2.1 : "<< Test12.get_paramset()->getValue("test2.1")<<endl;
//  cout << "test2.2 : "<< Test12.get_paramset()->getValue("test2.2")<<endl;
//  cout << "test12.1 : "<< Test12.get_paramset()->getValue("test12.1")<<endl;
//  cout << "test12.2 : "<< Test12.get_paramset()->getValue("test12.2")<<endl;
  
//  FileParser reader("matrix-example.ini");
//  
//  reader.getParsedParameters(0);
  
  cout << "*****\nnew simulation:\n\n";

  Metapop* pop = new Metapop();
  SimRunner sim(pop);
  SIMenv::setMainSim(&sim);

  cout << "*****\nadding LCEs:\n";

//  sim.add_LCE(&Test12);
//  sim.add_LCE(&Test1);
//  sim.add_LCE(&Test2);
  
  sim.add_trait(new TProtoQuanti());
  sim.add_trait(new TProtoNeutralGenes());
  
  sim.build_allParams();
  
  cout << "*****\ncreating params\n";

  map< string, string > params;
//  params["test1"] = "1";
//  params["test2"] = "2";
//  params["test12"] = "3";
//  params["test1.1"] = "(@g0 0, @g10 0.0001)";
//  params["test1.2"] = "(@g0 500, @g10 25)";
//  params["test2.1"] = "(@g0 3000, @g10 1000)";
//  params["test2.2"] = "(@g0 345, @g10 234634)";
//  params["test12.1"] = "(@g0 0.0004, @g10 0.01)";
//  params["test12.2"] = "(@g0 0.5, @g10 1.456)";
  params["patch_number"] = "20"; 
  params["patch_capacity"] = "500";
  params["filename"] = "test";
  params["generations"] = "1";
  params["replicates"] = "1";
  
  params["source_pop"] = "selection/island/binary/p20i500_100QL_05VsB_m001IM_001.bin";
//  params["source_replicates"] = "100";
//  params["source_replicate_digit"] = "3";
  params["source_preserve"] = "1";
  params["source_fill_age_class"] = "adults";
  
  params["quanti_traits"] = "1";
  params["quanti_loci"] = "100";
  params["quanti_recombination_rate"] = "0.5";
  params["quanti_mutation_variance"] = "0.5";
  params["quanti_mutation_rate"] = "0.00001";
  
  params["ntrl_loci"] = "100";
  params["ntrl_all"] = "2";
  params["ntrl_mutation_rate"] = "0.00001";
  params["ntrl_mutation_model"] = "2";
  params["ntrl_recombination_rate"] = "0.5";
  
  cout << "*****\nsetting generations and replicates\n";
  sim.setGenerations(100);
  sim.setReplicates(100);
  
  cout << "*****\ninit components\n";
  sim.init_components( params );
  
  cout << "*****\nsetting current generation = 10\n";
  sim.setCurrentGeneration(1);
  pop->init();

  cout << "****\nloading bin pop\n";
  for(unsigned int i=0; i < 15; i++){
    cout<<" > "<<i<<"    \r"<<flush;
    Metapop* srcpop = new Metapop();
    
    pop->purgeRecyclingPOOL();
    pop->loadSourcePopulation("/Users/fred/results/selection/island/binary/p20i500_100QL_05VsB_m001IM_001.bin",srcpop);
    
    pop->setPopulationFromSourceInPreserveMode(srcpop);
    
    delete srcpop;
  }
  cout << endl;
  //  delete pop;
  pop->purgeRecyclingPOOL();
  
//  pop->flush();
  
  pop->clear();
  
  while(1) { };
  
//  cout << "*****\nbuild the pop:\n";
//  pop.setPopulation(1, 1);
//  pop.show_up();
//  
//  cout << "*****\nperform one generation\n";
//  sim.step(1);
//  
//  pop.show_up();
//  
  
  
//  
//  size_t n = atoi(argv[1]);
//  
//  const size_t TRIALS = 1000000;
//  
//  double var = atof(argv[2]);
//  double cov = var * atof(argv[3]);
//  
//  gsl_matrix *M,*E,*C, *LU, *evec;
//  gsl_vector *mu, *sigma, *eval;
//  
//  mu = gsl_vector_alloc (n);
//  sigma = gsl_vector_alloc (n);
//  eval = gsl_vector_alloc (n);
//  
//  M = gsl_matrix_alloc (n, n);
//  E = gsl_matrix_alloc (n, n);
//  C = gsl_matrix_alloc (n, n);
//  LU = gsl_matrix_alloc (n, n);
//  evec = gsl_matrix_alloc (n, n);
//  
//  for(size_t i = 0; i < n; i++) {
//    
//    gsl_vector_set(sigma,i,sqrt(var));
//    gsl_matrix_set(M,i,i,var);
//    
//    for(size_t j = i+1; j < n; j++) {
//      gsl_matrix_set(M,i,j,cov);
//      gsl_matrix_set(M,j,i,cov);
//    }
//  }
//  
//  cout<<"M:"<<endl;
//  for(size_t i = 0; i < n; ++i) {
//    for(size_t j = 0; j < n; j++)
//      cout<<gsl_matrix_get(M,i,j)<<" ";
//    cout<<endl;
//  }
//  
//  gsl_matrix_memcpy(LU,M);
//  gsl_permutation *P = gsl_permutation_alloc(n);
//  int snum;
//  gsl_linalg_LU_decomp(LU,P,&snum);
//    
//  cout<<"LU:"<<endl;
//  for(size_t i = 0; i < n; ++i) {
//    for(size_t j = 0; j < n; j++)
//      cout<<gsl_matrix_get(LU,i,j)<<" ";
//    cout<<endl;
//  }
//  
//  gsl_matrix *inv_M = gsl_matrix_alloc(n,n);
//  gsl_linalg_LU_invert(LU,P,inv_M);
//    
//  cout<<"M^-1:"<<endl;
//  for(size_t i = 0; i < n; ++i) {
//    for(size_t j = 0; j < n; j++)
//      cout<<gsl_matrix_get(inv_M,i,j)<<" ";
//    cout<<endl;
//  }
//  
//    double _w11,_w22,_w12,det;
//  if(n == 2) {
//    det = 1.0/(var*var - cov*cov);
//    
//    _w11 = var*det;
//    _w22 = var*det;
//    _w12 = -1.0*cov*det;
//    cout<<"M^-1 by hand:"<<endl;
//    cout<<_w11<<" "<<_w12<<endl;
//    cout<<_w12<<" "<<_w22<<endl;
//  }
//  
//  cout<<"\ntest selection"<<endl;
//  
//  gsl_vector *diffs = gsl_vector_alloc(n);
//  gsl_vector *res1 = gsl_vector_alloc(n);
//  double res2;
//  
//  gsl_vector_set(diffs, 0, 0.05);  
//  gsl_vector_set(diffs, 1, 0.05);
//
//  gsl_blas_dsymv(CblasUpper, 1.0, inv_M, diffs, 0.0, res1);
//  gsl_blas_ddot(diffs, res1, &res2);
//  
//  cout<<"fitness = "<< exp( -0.5 * res2 )<<endl;
//  
//  if(n == 2) {
//    double _diffs[2] = {gsl_vector_get(diffs,0),gsl_vector_get(diffs,1)};
//    
//    cout<<"fitness by hand = "<< exp( -0.5 *(_diffs[0]*_diffs[0]*_w11 + _diffs[1]*_diffs[1]*_w22) - _diffs[0]*_diffs[1]*_w12 )<<endl;
//  }
//  
//  gsl_matrix_memcpy(E,M);
//  gsl_matrix_memcpy(C,M);
//  
//  gsl_matrix *trial_M = gsl_matrix_alloc(n,n);
//  gsl_vector *px = gsl_vector_alloc(n);  
//  gsl_vector *ws = gsl_vector_alloc(n);
//  
//  double data[TRIALS][n], col1[TRIALS], col2[TRIALS], mean1, mean2;
//    
//  cout<<"\n\nGaussian with Eigensystem:"<<endl;
//
//  gsl_eigen_symmv_workspace * w = gsl_eigen_symmv_alloc (n);
//  gsl_eigen_symmv (E, eval, evec, w);
//  gsl_eigen_symmv_free (w);
////  gsl_eigen_symmv_sort (eval, evec, GSL_EIGEN_SORT_VAL_DESC);
//  
//  for(unsigned int i = 0; i < n; i++)
//    gsl_vector_set(eval, i, 
//                   sqrt(gsl_vector_get(eval,i)));
//  
//  cout<<"eval:"<<endl;
//  for(size_t i = 0; i < n; ++i) 
//    cout<<gsl_vector_get(eval,i)<<" ";
//
//  cout<<endl;
//  
//  start = clock();
//  for(unsigned int i = 0; i < TRIALS; ++i) {
//    
//    RAND::MultivariateGaussian(eval, evec, ws, px);
//    
//    for(size_t j =0; j < n; j++)
//      data[i][j] = gsl_vector_get(px,j);
//  }
//  stop = clock();
//  
//  displayElapsedTime(stop - start);
//  
//  
//  for(size_t i = 0; i < n; ++i) {
//    
//    for(unsigned int k=0;k<TRIALS;++k)
//      col1[k] = data[k][i];
//    
//    mean1 = gsl_stats_mean(col1, 1, TRIALS);
//    
//    gsl_matrix_set(trial_M,i,i,
//                   gsl_stats_variance_with_fixed_mean( col1, 1, TRIALS, mean1));
//        
//    for(size_t j = i+1; j < n; j++) {
//      
//      for(unsigned int k=0;k<TRIALS;++k)
//         col2[k] = data[k][j];
//      
//      mean2 = gsl_stats_mean(col2, 1, TRIALS);
//
//      gsl_matrix_set(trial_M,i,j, 
//                     gsl_stats_covariance_m(col1, 1, col2, 1, TRIALS, mean1, mean2));
//    }
//  }
//  
//  cout<<"trials M:"<<endl;
//  for(size_t i = 0; i < n; ++i) {
//    for(size_t j = 0; j < n; j++)
//      cout<<gsl_matrix_get(trial_M,i,j)<<" ";
//    cout<<endl;
//  }
  
//  cout<<"\n\nGaussian with Cholesky decomposition:"<<endl;
//  
//  
//  int  ifail = gsl_linalg_cholesky_decomp (C);
//  assert (ifail == 0);
//  
//  
//  start = clock();
//  for(unsigned int i = 0; i < TRIALS; ++i) {
//    
//    RAND::MultivariateGaussianCholesky(sigma, C, px);
//    
//    for(size_t j =0; j < n; j++)
//      data[i][j] = gsl_vector_get(px,j);
//  }
//  stop = clock();
//  
//  displayElapsedTime(stop - start);
//  
//  for(size_t i = 0; i < n; ++i) {
//    
//    for(unsigned int k=0;k<TRIALS;++k)
//      col1[k] = data[k][i];
//    
//    mean1 = gsl_stats_mean(col1, 1, TRIALS);
//    
//    gsl_matrix_set(trial_M,i,i,
//                   gsl_stats_variance_with_fixed_mean( col1, 1, TRIALS, mean1));
//    
//    for(size_t j = i+1; j < n; j++) {
//      
//      for(unsigned int k=0;k<TRIALS;++k)
//        col2[k] = data[k][j];
//      
//      mean2 = gsl_stats_mean(col2, 1, TRIALS);
//      
//      gsl_matrix_set(trial_M,i,j, 
//                     gsl_stats_covariance_m(col1, 1, col2, 1, TRIALS, mean1, mean2));
//    }
//  }
//  
//  cout<<"trials M:"<<endl;
//  for(size_t i = 0; i < n; ++i) {
//    for(size_t j = 0; j < n; j++)
//      cout<<gsl_matrix_get(trial_M,i,j)<<" ";
//    cout<<endl;
//  }
  
//  TProtoQuanti qtrait;
  
//  int n_trait = 3;
//  
//  Param* param;
//  
//  param = qtrait.get_parameter("quanti_traits");
//  param->set_arg("2");
//  param->set_isSet(true);
//  param = qtrait.get_parameter("quanti_loci");
//  param->set_arg("18");
//  param->set_isSet(true);
//  param = qtrait.get_parameter("quanti_mutation_rate");
//  param->set_arg("0.1");
//  param->set_isSet(true);
//  param = qtrait.get_parameter("quanti_mutation_matrix");
//  param->set_arg("{{0.5,0}{0,0.5}}");
//  param->set_isSet(true);
//  param = qtrait.get_parameter("quanti_recombination_random_map");
//  param->set_arg("{{100,100,100}}");
//  param->set_isSet(true);
//  
//  qtrait.get_paramset()->show_up();
//  
//  qtrait.init();
//  
//  TTQuanti *qtt, *m, *f, *proto;
//  proto = qtrait.hatch();
//  
//  qtt = proto->clone();
//  qtt->init();
//  qtt->init_sequence();
//  qtt->mutate();
  
//  param = qtrait.get_parameter("quanti_init_value");
//  param->set_arg("{{2,2}}");
//  param->set_isSet(true);
//  qtrait.init();
//  proto = qtrait.hatch();
//
//  m = proto->clone();
//  
//  m->init();
//  m->init_sequence();
//  m->mutate();
  
//  param = qtrait.get_parameter("quanti_init_value");
//  param->set_arg("{{4,4}}");
//  param->set_isSet(true);
//  qtrait.init();
//  proto = qtrait.hatch();
  
//  f = proto->clone();
//  
//  f->init();
//  f->init_sequence();
//  f->mutate();
//  
//  qtt->show_up();
//  qtt->inherit(m,f);
//  qtt->set_value();
//  qtt->show_up();
//  m->set_value();
//  m->show_up();
//  f->set_value();
//  f->show_up();
  
//  double mean = atof(argv[1]);
//  unsigned int map_length = (unsigned int)(mean * 100);
//  unsigned int positions[3] = {atoi(argv[2]),atoi(argv[3]),atoi(argv[4])}, rnd, tot_rec = 0, hits = 0, loc_hit[3] = {0,0,0};
//  int nb_rec;
//  
//  for(unsigned int i = 0; i < TRIALS; ++i) {
//    
//    nb_rec = (int)trunc( RAND::Poisson(mean) );
//    
//    for(unsigned int j = 0; j < nb_rec; j++) {
//      tot_rec++;
//      rnd = RAND::Uniform(map_length);
//      if(rnd < positions[2]) hits++;
//      if(rnd < positions[0]) loc_hit[0]++;
//      else if(rnd < positions[1]) loc_hit[1]++;
//      else if(rnd < positions[2]) loc_hit[2]++;
//    }
//    
//  }
//  cout<<"map length: "<<map_length<<endl;
//  cout<<"nb recs: "<<tot_rec<<"; total hits: "<<hits<<" freq hits: "<<(double)hits/tot_rec<<endl
//    <<"\hits per locus: 1: "<<(double)loc_hit[0]<<" 2: "<<(double)loc_hit[1]<<" 3: "<<(double)loc_hit[2]<<endl
//    <<"\%hits per locus: 1: "<<(double)loc_hit[0]/hits<<" 2: "<<(double)loc_hit[1]/hits<<" 3: "<<(double)loc_hit[2]/hits<<endl;
  
//  double *effects;
//  
//  cout<<"draw mutations:"<<endl;
//  start = clock();
//  for(unsigned int i = 0; i < TRIALS; ++i) {
//    
//    effects = qtrait.getMutationEffectMultivariateGaussian();
//    
//    for(size_t j =0; j < n_trait; j++)
//      data[i][j] = effects[j];
//  }
//  stop = clock();
//  
//  displayElapsedTime(stop - start);
//  
//  
//  for(size_t i = 0; i < n_trait; ++i) {
//    
//    for(unsigned int k=0;k<TRIALS;++k)
//      col1[k] = data[k][i];
//    
//    mean1 = gsl_stats_mean(col1, 1, TRIALS);
//    
//    gsl_matrix_set(trial_M,i,i,
//                   gsl_stats_variance_with_fixed_mean( col1, 1, TRIALS, mean1));
//    
//    for(size_t j = i+1; j < n_trait; j++) {
//      
//      for(unsigned int k=0;k<TRIALS;++k)
//        col2[k] = data[k][j];
//      
//      mean2 = gsl_stats_mean(col2, 1, TRIALS);
//      
//      gsl_matrix_set(trial_M,i,j, 
//                     gsl_stats_covariance_m(col1, 1, col2, 1, TRIALS, mean1, mean2));
//    }
//  }
//  
//  cout<<"distribution of mutation effects:"<<endl;
//  for(size_t i = 0; i < n_trait; ++i) {
//    for(size_t j = 0; j < n_trait; j++)
//      cout<<gsl_matrix_get(trial_M,i,j)<<" ";
//    cout<<endl;
//  }
//  
  
  
//  cout<<"setting bitset delet trait"<<endl;
//  TTDeletMutations_bitset mother, father, baby;
//  
//  mother.set_continuous_effects(0);
//  mother.set_dominance(0.3);
//  mother.set_fitness_model(1);
//  mother.set_init_freq(0.01);
//  mother.set_mut_rate(0.0001);
//  mother.set_nb_locus(1024);
//  mother.set_nb_words(BITSET_WORDS(1024));
//  mother.set_strength(0.05);
//  mother.set_viability_func_ptr(&TTDeletMutations_bitset::viability_multi);
//  mother.init();
//  father = (TTrait&)mother;
//  baby = (TTrait&)mother;
//  mother.init_sequence();
//  father.init_sequence();
//  baby.init_sequence();
//   
//  TTDeletMutations_bitset::set_recomb_template(1024);
//    
//  double r[6] = {0.0001,0.001,0.01,0.05,0.1,0.5};
//  clock_t start, stop;
  
//  for(unsigned int k = 0; k < 6; k++) {
//    baby.set_recomb_rate(r[5]);
//    cout<<"inheritance trait 2, method 1, r = "<<r[5]<<endl;
//    start = clock();
//    for(unsigned int i = 0; i < 50000; i++) {
//      baby.inherit(&mother,&father);
//      baby.mutate();
//      baby.set_value();
//    }
//    stop = clock();
//    displayElapsedTime(stop - start);
//  }
 
//  cout<<"setting bitstring delet trait"<<endl;
//  TTDeletMutations_bitstring motherB, fatherB, babyB;
//  
//  motherB.set_continuous_effects(0);
//  motherB.set_dominance(0.3);
//  motherB.set_fitness_model(1);
//  motherB.set_init_freq(0.5);
//  motherB.set_mut_rate(0.0001);
//  motherB.set_nb_locus(64);
//  motherB.set_strength(0.05);
//  motherB.set_viability_func_ptr(&TTDeletMutations_bitstring::viability_multi);
//  motherB.set_recomb_rate(0.5);
//  motherB.init();
//  fatherB = (TTrait&)motherB;
//  babyB = (TTrait&)motherB;
//  cout<<"init seq mother\n";
//  motherB.init_sequence();
//  motherB.show_up();
//  cout<<"init seq father\n";
//  fatherB.init_sequence();
//  fatherB.show_up();
//  cout<<"init seq baby\n";
//  babyB.init_sequence();
//  babyB.show_up();
//  
//  BinaryStorageBuffer buff;
//  
//  buff.set_buff();
//  
//  motherB.store_data(&buff);
//  fatherB.store_data(&buff);
//  babyB.store_data(&buff);
//  
//  motherB.reset();
//  fatherB.reset();
//  babyB.reset();
//  
//  motherB.init();
//  fatherB.init();
//  babyB.init();
//  
//  cout<<"get seq mother\n";
//  babyB.retrieve_data(&buff);
//  cout<<"get seq father\n";
//  fatherB.retrieve_data(&buff);
//  cout<<"get seq baby\n";
//  motherB.retrieve_data(&buff);
//  
//  cout<<"show seq mother\n";
//  motherB.show_up();
//  cout<<"show seq father\n";
//  fatherB.show_up();
//  cout<<"show seq baby\n";
//  babyB.show_up();
//  
//  TTDeletMutations_bitstring::set_recomb_template(10);
  
//  for(unsigned int k = 0; k < 6; k++) {
//    babyB.set_recomb_rate(r[k]);
//    cout<<"inheritance trait 2, method 1, r = "<<r[k]<<endl;
//    start = clock();
//    for(unsigned int i = 0; i < 50000; i++){
//      babyB.inherit(&motherB,&fatherB);
//      babyB.mutate();
//      babyB.set_value();
//    }
//    stop = clock();
//    displayElapsedTime(stop - start);
//  }
  
//  cout<<"setting  ntrl trait"<<endl;
//  TTNeutralGenes motherN, fatherN, babyN;
//  
//  motherN.set_nb_locus(20);
//  motherN.set_nb_allele(256);
//  motherN.init();
//  fatherN = (TTrait&)motherN;
//  babyN = (TTrait&)motherN;
//  motherN.init_sequence();
//  fatherN.init_sequence();
//  babyN.init_sequence();
//  
//  TTNeutralGenes::set_recomb_template(20);
  
//  cout<<"inheritance ntrl trait, free"<<endl;
//  start = clock();
//  for(unsigned int i = 0; i < TRIALS; i++)
//    babyN.inherit_free(&motherN,&fatherN);
//  stop = clock();
//  displayElapsedTime(stop - start);
//  
//  for(unsigned int k = 0; k < 6; k++) {
//    babyN.set_recomb_rate(r[k]);
//    cout<<"inheritance ntrl trait, r = "<<r[k]<<endl;
//    start = clock();
//    for(unsigned int i = 0; i < TRIALS; i++)
//      babyN.inherit_low(&motherN,&fatherN);
//    stop = clock();
//    displayElapsedTime(stop - start);
//  }
  
// ---- qsub script writer: ----  
//  ParamManager theSim;
//  
//  FileParser Reader("");
//  
//  ifstream TEMPLATE("sub_template");
//  ostringstream TMP;
//  
//  if( !(TEMPLATE) ) fatal("could not open sub template!!\n");
//  
//  TMP << TEMPLATE.rdbuf();
//  
//  TEMPLATE.close();
//  
//  if (argc == 1)
//    theSim.build_records(Reader.getParsedParameters("Nemo2.ini"));
//  else
//    for (int i = 1; i < argc; ++i)
//      theSim.build_records(Reader.getParsedParameters(argv[i]));
//  
//  list< map< string,string > > sims = theSim.get_simRecords();
//  list< map< string,string > >::iterator currentSim = sims.begin();
//  
//  map< string,string > pMap;
//  map< string,string >::iterator param;
//  
//  string filename;
//  ofstream FH;
//  
//  while(currentSim != sims.end()) {
//    
//    pMap = *currentSim;
//    
//    filename = pMap["filename"];
//    
////    if(!theSim.setup(pMap)) {
////      error("%s: setup failed!!!\n",filename.c_str());
////      continue;
////    }
//    
//    filename += ".ini";
//    FH.open(filename.c_str(),ios::out | ios::trunc);
//    if(!FH){
//      error("%s: open failed!!!\n",filename.c_str());
//      continue;
//    }
//    
//    for(param = pMap.begin(); param != pMap.end(); param++) {
//      FH<<param->first<<" "<<param->second<<endl;
//    }
//    
//    FH.close();
//    FH.open("sub000",ios::out | ios::trunc);
//    if(!FH)
//      fatal("sub000: open failed!!!\n");
//    FH<<"#PBS -S /bin/bash\n"<<"#PBS -N "<<filename.c_str()<<endl
//      <<"#PBS -m ea\n"<<"#PBS -M frederic.guillaume@env.ethz.ch\n"<<"#PBS -q ice\n"<<"#PBS -l nodes=1"<<endl;
//    FH<<TMP.str(); //walltime and mem and Nemo cmd
//    FH<<" "<<filename.c_str()<<endl;
//    FH<<"rm -f "<<filename.c_str()<<endl;
//    FH.close();
//    
//    //launch qsub
//    if(system("sh sub000") != 0)
//      fatal("could not launch qsub!!!\n");
//    
//    currentSim++;
//  }

// Tree<unsigned char> theTree(10,20);
// 	
// 	unsigned char** genotype;
// 	
// 	genotype = new unsigned char* [10];
// 	
// 	for(unsigned int i = 0; i < 50000; ++i) {
// 		
// 		for(unsigned int j = 0; j < 10; ++ j) {
// 		  genotype[j] = new unsigned char [2];
// 		  genotype[j][0] = (unsigned char)(RAND::Uniform(20);
// 		  genotype[j][1] = (unsigned char)(RAND::Uniform(20);
// 		}
// 		
// 		theTree.getValue(genotype);
// 	}
	
// 	unsigned char _0 = 0, _1 = 1, _2 = 2;
// 	
// 	cout<<"(0%2) "<<(_0%2)<<endl<<"(1%2) "<<(_1%2)<<endl<<"(2%2) "<<(_2%2)<<endl;
// 	
// 	unsigned char sh0 = _0>>0;
// 	unsigned char sh1 = _1>>0;
// 	unsigned char sh2 = _2>>0;
// 	
// 	cout<<"0>>0 "<<(int)sh0<<endl<<"1>>0 "<<(int)sh1<<endl<<"2>>0 "<<(int)sh2<<endl;
	
	return 0;
}
//----------------------------------------------------------------------------------------
// displayElapsedTime
// ----------------------------------------------------------------------------------------
void displayElapsedTime(clock_t time)
{
  int e_time = time / CLOCKS_PER_SEC;
  int hour =  e_time / 3600;
  int minute =  ((e_time % 3600) / 60);
  int sec = (e_time % 3600) % 60;
  
  std::ostringstream out(ios::out);
  
  out.fill('0');
  out.width(2);
  out<<hour<<":";
  out.width(2);
  out<<minute<<":";
  out.precision(2);
  out.fill('0');
  out.width(2);
  out<<sec;
  
  cout<<"elapsed time: "<<out.str()<<endl;
}

