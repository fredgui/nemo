/** $Id: binarydatasaver.h,v 1.6 2014-03-21 12:29:11 fred Exp $
* 
*  @file binarydatasaver.h
*  Nemo2
*
*   Copyright (C) 2006-2015 Frederic Guillaume
*   frederic.guillaume@ieu.uzh.ch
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
*  Created on @date 18.10.05
*  
*  @author fred
*/
#ifndef BINARYDATASAVER_H
#define BINARYDATASAVER_H

#include <string>
#include <map>
#include "lifecycleevent.h"
#include "filehandler.h"
#include "binarystoragebuffer.h"

/**A class to handle simulation data saving in binary format.
It is both an LCE and a FileHandler but the writing is executed through the 
LCE interface (i.e. LifeCycleEvent::execute()). Its inheritance from the 
FileHandler class is used to access the basic file services 
(i.e. basename and current replicate filename, etc.).
*/
class BinaryDataSaver: public LifeCycleEvent, public FileHandler {

private:
  /**The memory buffer used to record the trait and individual data to be later saved on disc.*/
  BinaryStorageBuffer _buff;
  /**Strings holding the various options for the output archive and compiling formats.*/
  std::string _comp_cmd, _comp_ext, _uncomp_cmd, _tar_cmd, _tar_ext, _dir;
  /**Flag will be on if the user decides to save data periodically.*/
  bool _isPeriodic;
  /**The generation or the frequency at which the data must be saved, depending on user's choice.*/ 
  unsigned int _generation;
  /**Which generation is currently recorded in the storage buffer.*/
  unsigned int _last_generation_in_store;
  /**The generation last saved on disc.*/
  unsigned int _last_generation_saved;
  /**Number of bytes already written to the disc.*/
  unsigned int _num_bytes_on_disc;
  /**Number of bytes of data recorded for the current generation.*/
  unsigned int _current_byte_count;
  /**The position in the file of the first byte where the data of the current generation will be written.*/
  off_t _current_offset_first_byte;
  
  bool _isWritten;
  
  std::map<unsigned int, unsigned int> _offset_table;
    
  void printHeader();
  void printData();
  void printOffsetTable();
  void storeData();
  void finish();
  
public:
  
  BinaryDataSaver ();
  ~BinaryDataSaver () {}

  static pid_t PID;

  //implements LifeCycleEvent:
  virtual bool setParameters ();
  virtual void execute ();
  virtual BinaryDataSaver* clone ( ) {return new BinaryDataSaver();}
  //implements FileHandler:
  virtual void FHwrite (); 
  virtual void FHread (string& filename) {}
  //implements SimComponent 
  virtual void  loadFileServices ( FileServices* loader ) {loader->attach(this);}
  virtual void  loadStatServices ( StatServices* loader ) {}
  virtual age_t removeAgeClass ( ) {return 0;}
  virtual age_t addAgeClass ( ) {return 0;}
  virtual age_t requiredAgeClass () {return 0;}
};

#endif
