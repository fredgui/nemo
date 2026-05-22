/**
 *
 *  @file binarystoragebuffer.cc
 *  Nemo2
 *
 *   Copyright (C) 2016-2026 The Authors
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
 *  Created on @date Nov 7, 2016
 *
 *  @author fred
 */

#include "binarystoragebuffer.h"
#include "binarydatasaver.h"



// ----------------------------------------------------------------------------------------
// BinaryStorageBuffer::store
// ----------------------------------------------------------------------------------------
void BinaryStorageBuffer::store (void* stream, unsigned int nb_bytes)
{

  while( !((_bytes_in + nb_bytes) < _len) ) extend_buff();

  if(nb_bytes == 1) {

    _buff[_bytes_in] = *(char*)stream;

  } else {

    char *tab = (char*)stream;

    for(unsigned int i = 0; i < nb_bytes; i++)
      _buff[_bytes_in + i] = tab[i];
  }

  _bytes_in += nb_bytes;

  _tot_bytes_in += nb_bytes;

  if(_bytes_in > MAX_BUCKET) {

    //	    cout<<"\n BinaryStorageBuffer::store::bucket "<<_num_buckets<<" is full, emptying\n";

    // tell the binary data saver to empty to bucket to file
    _myDataSaver->printData();

    //	    cout<<"wrote "<<_tot_bytes_in<<"B so far\n";

    _num_buckets++;

    _bytes_in = 0;
  }
}
