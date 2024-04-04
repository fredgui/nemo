/** $Id: MPImanager.cc,v 1.9 2018/09/12 12:15:48 fred Exp $
 *
 *  @file MPImanager.cc
 *  Nemo2
 *
 *  Copyright (C) 2006-2023 Jacques Rougemont, Frederic Guillaume
 *   guillaume.fred@gmail.com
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
 *  Created on @date 07.08.2004
 *
 *  @author jacques
 */
#include <cerrno>
#include <sys/wait.h>
#include <iostream>
#include "simulation.h"
#include "metapop.h"
#include "binarydatasaver.h"

MPIenv *_myenv  = 0;

/*********************************************************************/

MPIenv::MPIenv( int *argc, char ***argv, MPImanager *&_p )
{
#ifdef USE_MPI

#ifdef DEBUG_MPI
  message(">>>> STARTING NEMO MPI <<<<\n");
#endif

  MPI_Init( argc, argv );

  MPI_Comm_size(MPI_COMM_WORLD, &size);
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);

  if(0 > size - 1){
    fatal("MPI environment needs more than 1 cpu to run properly (found %i cpu).\n", size);
  }

  int lhost;
//  char *thost = new char[100];
  char thost[MPI_MAX_PROCESSOR_NAME];

  //  MPI::Get_processor_name(thost, lhost);
  MPI_Get_processor_name(&thost[0], &lhost);

  host = std::string( thost, lhost );

  if ( rank == 0 ) _p = new MPImaster(size-1);
  else             _p = new MPIworker();

#ifdef DEBUG_MPI
  message(">>>> MPI_COMM_WORLD::size = %i\n",size);
  message(">>>> I have rank %i (%s) on host %s <<<<\n", rank, (rank==0?"Master":"Worker"), host.c_str());
#endif

#else
  size = 1;
  rank = 0;
  host = std::string( "local" );
#endif
}
/*********************************************************************/
void MPIenv::abort( int i ) 
{
#ifdef USE_MPI
//  MPI::COMM_WORLD.Abort(i);
  MPI_Abort(MPI_COMM_WORLD, i);
#endif
  exit(i);
}
/*********************************************************************/
void MPIenv::finish( MPImanager *p )
{
#ifdef USE_MPI
  delete p;
  MPI_Finalize();
#endif
}

/*********************************************************************/

#ifdef USE_MPI
//---------------------------------------------------------------------
// MPImanager::init
//---------------------------------------------------------------------
unsigned int MPImanager::init( StatServices *StatManager )
{
//  buf_stride = 0;
  //--- Count total number of rows (=num of generations) in all stat containers
  //std::list< StatRecBase* > all_stats = SH->get_service()->getAllStats();
//  for ( std::list< StatRecBase* >::iterator I = all_stats.begin();
//       I != all_stats.end(); 
//       I++ )
//    buf_stride += (*I)->getRows(); 
  
  //this is the number of generations recorded x number of stat recorders
  buf_stride = StatManager->getNumOccurrences() * (StatManager->getNumStats() + 2);
  //+2 is to count replicate and generation entries
  
  buf_int = new unsigned int*[2];

  return 0;
}
//---------------------------------------------------------------------
// MPImanager::finish
//---------------------------------------------------------------------
void MPImanager::finish( StatServices *StatManager, unsigned int *_gen, unsigned int _repl )
{ 
  for ( unsigned int i = 0; i < num_worker; i++ )
    delete[] buf_dbl[i];
  delete[] buf_dbl;
  delete[] buf_int[0];
  delete[] buf_int[1];
  delete[] buf_int;
//  if (BinaryDataSaver::PID > 0) waitpid(BinaryDataSaver::PID,NULL,0);
  MPI_Barrier(MPI_COMM_WORLD);
}
/*********************************************************************/
/*                       M P I _ m a s t e r                         */
/*********************************************************************/
MPImaster::MPImaster( const unsigned int count )
{
  _request = new MPI_Request[count]; // count is equal to num_worker in base class MPImanager
}
//---------------------------------------------------------------------
// MPImaster::init
//---------------------------------------------------------------------
unsigned int MPImaster::init( StatServices *StatManager )
{
#ifdef DEBUG_MPI
  message("MPI.Master: init\n");
  fflush(stdout);
#endif
  
  MPImanager::init( StatManager ); //sets buf_stride and buf_int
  
  num_worker = _myenv->workerCount();
  
  buf_dbl = new double*[num_worker];
  
  for ( unsigned int i = 0; i < num_worker; i++ ) {
    buf_dbl[i] = new double[buf_stride];
  
  }
  buf_int[0] = new unsigned int[num_worker];
  buf_int[1] = new unsigned int[num_worker];

  worker_job.resize( num_worker );
  
  //--- Each worker is already doing a replicate
  for ( int i = 1; i <= num_worker; i++ ) {
    worker_job[i-1] = i;
//    _request[i-1] = MPI::COMM_WORLD.Irecv( buf_dbl[i-1], buf_stride,
//                                          MPI::DOUBLE, i, 0 );

// message receiving tag #0 from worker
    MPI_Irecv(buf_dbl[i - 1], buf_stride, MPI_DOUBLE, i, 0,
        MPI_COMM_WORLD, &_request[i - 1]);

  }
#ifdef DEBUG_MPI
  message("MPI.Master: init done\n");
  fflush(stdout);
#endif
  //--- Master's replicate loop starts at num_worker+1!
  return num_worker+1;
}
//---------------------------------------------------------------------
// MPImaster::finish
//---------------------------------------------------------------------
void MPImaster::finish ( StatServices *StatManager, unsigned int *_gen, unsigned int _repl )
{
#ifdef DEBUG_MPI
  message("MPI.Master: finishing\n");
  fflush(stdout);
#endif
  unsigned int *_buf2 = buf_int[1]; // generation recorded
  
  MPI_Request isend_request[num_worker];

  //--- First, send last replicate to all worker so they exit the replicate loop
  for ( unsigned int worker = 1; worker <= num_worker; worker++, _buf2++ ) {
    *_buf2 = _repl;
//    MPI::COMM_WORLD.Isend( _buf2, 1, MPI::UNSIGNED, worker, 0 );
    // message send tag #0
    MPI_Isend(_buf2, 1, MPI_UNSIGNED, worker, 0, MPI_COMM_WORLD, &isend_request[worker - 1]);
  }
  
  unsigned int num_stats = StatManager->getNumStats() + 2;
  unsigned int num_rec, replicate_done;

  //--- Second, wait for all pending communications, and fill the stat containers
//  while ( !MPI::Request::Testall( size, _request ) ) {

  int flag = 0;

  MPI_Testall(num_worker, _request, &flag, MPI_STATUSES_IGNORE);

  while (!flag) {
    
//    int reqindx = MPI::Request::Waitany( size, _request );
//
//    if ( reqindx == MPI::UNDEFINED ) MPIenv::abort(102);
//
//    MPI::COMM_WORLD.Recv( &buf_int[0][reqindx], 1, MPI::UNSIGNED, reqindx+1, 1 );

    int reqindx;
    MPI_Waitany(num_worker, _request, &reqindx, MPI_STATUS_IGNORE);

    if (reqindx == MPI_UNDEFINED) {
      error("MPImaster::finish::MPI_UNDEFINED returned, aborting (102)\n");
      MPIenv::abort(102);
    }
    // message receive tag #1 from worker
    MPI_Recv(&buf_int[0][reqindx], 1, MPI_UNSIGNED, reqindx + 1, 1,
        MPI_COMM_WORLD, MPI_STATUS_IGNORE);

    num_rec = buf_int[0][reqindx]; // number of generations x num stats recorded for worker at `reqindx`
    replicate_done = worker_job[reqindx];

    // save the results done by worker to the StatManager
    for(unsigned int i = 0, pos = 0; i < num_rec && pos < buf_stride; ++i) {
      StatManager->copyGenerationStatValues(replicate_done, i, &buf_dbl[reqindx][pos], num_stats);
      pos += num_stats;  // all stats are stacked in a single 1D buffer
    }

    if(StatManager->getNumOccurrences(replicate_done) != num_rec)
      fatal("while recording Worker[%i] stats into Master; container size don't match (%i != %i)\n",
          reqindx+1, StatManager->getNumOccurrences(replicate_done), num_rec);

    
//    *_gen = buf_int[0][reqindx];
//    unsigned int done = worker_job[reqindx], pos = 0, 
//    occur = SH->getOccurrence(), actualGen;
//    
//    for ( std::list< StatRecBase* >::iterator I = all_stats.begin(); 
//         I != all_stats.end(); 
//         I++ ) {
//      
//	    actualGen = occur;
//      
//	    for ( unsigned int n = 1; n <= (*I)->getRows(); n++ ) {
//        (*I)->setVal( actualGen, n, done, buf_dbl[reqindx][pos] );
//        pos++;
//        actualGen += occur;
//        if ( actualGen > *_gen ) break;
//	    }
//    }


    MPI_Testall(num_worker, _request, &flag, MPI_STATUSES_IGNORE);

  }
  
  //--- Free everything
  worker_job.clear();
  
  MPImanager::finish( 0, 0, 0 );

#ifdef DEBUG_MPI
  message("MPI.Master: finished\n");
  fflush(stdout);
#endif
}
//---------------------------------------------------------------------
// MPImaster::waitWorker
//---------------------------------------------------------------------
unsigned int MPImaster::waitWorker()
{
#ifdef DEBUG_MPI
  message("MPI.Master.waitWorker: Waiting\n" );
  fflush(stdout);
#endif
  int next; // = MPI::Request::Waitany( size, _request );
  MPI_Waitany(num_worker, _request, &next, MPI_STATUS_IGNORE);

  if ( next == MPI_UNDEFINED ) {
      error("MPImaster::waitWorker: MPI::UNDEFINED was returned, aborting (101)\n");
      MPIenv::abort(101); //no more active request
  }
  ++next; //this is the rank, not the index
  
  //receive num of stat records done by worker 'next', recorded in buf_int[1]
//  MPI::COMM_WORLD.Recv( &buf_int[0][next-1], 1, MPI::UNSIGNED, next, 1 );
  MPI_Recv(&buf_int[0][next - 1], 1, MPI_UNSIGNED, next, 1, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  
#ifdef DEBUG_MPI
  message("MPI.Master.waitworker: Got worker %i\n", next);
  fflush(stdout);
#endif
  
  return next; //return worker number
}
//---------------------------------------------------------------------
// MPImaster::assign
//---------------------------------------------------------------------
unsigned int MPImaster::assign( const unsigned int job, const unsigned int worker )
{
#ifdef DEBUG_MPI
  message("MPI.Master.assign: Assigning replicate %i to worker %i\n", job, worker );
  fflush(stdout);
#endif
  unsigned int indx = worker-1;
  
  if ( indx >= worker_job.size() ) return 0;
  
  buf_int[1][indx] = job; //new replicate assigned to worker
  //send new relicate number to worker
//  MPI::COMM_WORLD.Send( &buf_int[1][indx], 1, MPI::UNSIGNED, worker, 0 );
  MPI_Send(&buf_int[1][indx], 1, MPI_UNSIGNED, worker, 0, MPI_COMM_WORLD);
  
  unsigned int done = worker_job[indx]; //replicate that just finished
  
  worker_job[indx] = job;
  
#ifdef DEBUG_MPI
  message("MPI.Master.assign: worker %i finished repl %i, assigned repl %i\n", 
          worker, done, job);
  fflush(stdout);
#endif
  return done;
}
//---------------------------------------------------------------------
// MPImaster::iterate
//---------------------------------------------------------------------
void MPImaster::iterate( SimRunner *_sim, StatServices *StatManager, 
                        unsigned int *_gen, unsigned int *_repl )
{
#ifdef DEBUG_MPI
  message("MPI.Master.iterate: waiting for a worker to finish (current repl=%i, current gen=%i)\n",
          *_repl, *_gen);
  fflush(stdout);
#endif
  //wait for a worker to finish its replicate
  //waiting on pending requests for buf_int
  unsigned int worker = waitWorker();

  //assign a new replicate to the worker
  unsigned int done = assign( *_repl, worker );
  
#ifdef DEBUG_MPI
  message("MPI.Master.iterate: worker %i finished replicate %i, collecting stats\n",
          worker, done);
  fflush(stdout);
#endif
  
  //record the stats that the worker just sent to Master in Master's stat recorders  
  unsigned int num_stats = StatManager->getNumStats() + 2;
  unsigned int num_rec   = buf_int[0][worker-1];
  
  // save the stats recorded by worker to StatManager, worker may process a new replicate
  for(unsigned int i = 0, pos = 0; i < num_rec && pos < buf_stride; ++i) {
    StatManager->copyGenerationStatValues(done, i, &buf_dbl[worker-1][pos], num_stats);
    pos += num_stats;  // all stats are stacked in a single 1D buffer
  }
  
  if(StatManager->getNumOccurrences(done) != num_rec)
    fatal("while recording Worker[%i] stats into Master; container size don't match (%i != %i)\n",
          worker, StatManager->getNumOccurrences(done), num_rec);
  
  //issue a new non-blocking request for next replicate done by this worker
//  _request[worker-1] = MPI::COMM_WORLD.Irecv( buf_dbl[worker-1], buf_stride,
//                                             MPI::DOUBLE, worker, 0 );
  MPI_Irecv(buf_dbl[worker - 1], buf_stride, MPI_DOUBLE,
      worker, 0, MPI_COMM_WORLD, &_request[worker - 1]);

  
 #ifdef DEBUG_MPI
  message("MPI.Master.iterate: replicate %i assigned, incrementing counter\n",*_repl);
  fflush(stdout);
#endif 
  
  //increment replicate counter, this is the only place where it is done
  ++(*_repl);
}
/*********************************************************************/
/*                         M P I _ w o r k e r                       */
/*********************************************************************/
unsigned int MPIworker::init( StatServices *StatManager )
{
#ifdef DEBUG_MPI
  message("MPI.worker[%i]: init\n", _myenv->workerRank());
#endif
  MPImanager::init( StatManager );
  num_worker = 1;
  buf_dbl = new double*[1];
  buf_dbl[0] = new double[ buf_stride ];
  buf_int[0] = new unsigned int[1];
  buf_int[1] = new unsigned int[1];
#ifdef DEBUG_MPI
  message("MPI.worker[%i]: init done\n", _myenv->workerRank());
#endif
  return _myenv->workerRank();
}
//---------------------------------------------------------------------
// MPIworker::iterate
//---------------------------------------------------------------------
void MPIworker::iterate( SimRunner *_sim, StatServices *StatManager, 
                       unsigned int *_gen, unsigned int *_repl )
{
#ifdef DEBUG_MPI
  message("MPI.Worker[%i]: starting new replicate %i\n", _myenv->workerRank(), *_repl);
#endif
  time_t t;
  char t_buff[10];
  t=time(0);
  //print some output:
  strftime(t_buff,10,"%H:%M:%S",localtime(&t));

  cout<<"MPI.Worker["<<_myenv->workerRank()<<"]: time is "<<t_buff<<endl;

  //--- Start a cycle
  _sim->setForFirstGeneration();
  _sim->Cycle(t_buff);
  //--- Cycle done (end of simulation)
  
  //check if extinction occurred, if so, call the FileServices to update the FileHandlers
  if( !_sim->get_pop()->isAlive() && _sim->getCurrentGeneration() < _sim->getGenerations() ) {
    _sim->setCurrentGeneration(_sim->getGenerations()); //propagates to metapop
    _sim->_FileServices.notify();
  }
  
#ifdef DEBUG_MPI
  message("MPI.Worker[%i]:done with replicate %i (gen %i)\n",
          _myenv->workerRank(), *_repl, *_gen);
#endif

  message("    replicate %i/%i [%s] %i/%i done on Worker %i\n", _sim->getCurrentReplicate(),
          _sim->getReplicates(), t_buff, _sim->getCurrentGeneration(), _sim->getGenerations(),
          _myenv->workerRank());
  
  //--- Collect all stats
  unsigned int num_stats = StatManager->getNumStats() + 2;
  unsigned int num_rec   = StatManager->getNumOccurrences(*_repl);
  
  //record and send the number of generation records saved in the buffer
  buf_int[0][0] = num_rec; 
//  MPI::COMM_WORLD.Isend( buf_int[0], 1, MPI::UNSIGNED, 0, 1 );

  MPI_Request isend_request;
  // message send tag #1 to master
  MPI_Isend(buf_int[0], 1, MPI_UNSIGNED, 0, 1, MPI_COMM_WORLD, &isend_request);

  size_t memsize = num_stats*sizeof(double);
  
  for(unsigned int i = 0, pos = 0; i < num_rec && pos < buf_stride; ++i) {
    memcpy(&buf_dbl[0][pos], StatManager->getGenerationStatValues(*_repl, i), memsize);
    pos += num_stats;
  }
  
  //--- Send stats to Master
//  MPI::COMM_WORLD.Send( buf_dbl[0], buf_stride, MPI::DOUBLE, 0, 0 );
  // message send tag #0 to master
  MPI_Send(buf_dbl[0], buf_stride, MPI_DOUBLE, 0, 0, MPI_COMM_WORLD);

#ifdef DEBUG_MPI
  message("MPI.Worker[%i]:finished collecting and sending stats for repl %i\n",
          _myenv->workerRank(),*_repl);
#endif

  //--- Receive next job (next replicate number)
//  MPI::COMM_WORLD.Recv( buf_int[1], 1, MPI::UNSIGNED, 0, 0 );
  // message receive tag #0 from master
  MPI_Recv(buf_int[1], 1, MPI_UNSIGNED, 0, 0, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

  *_repl = buf_int[1][0];
}

#endif
