/** $Id: version.h,v 1.37 2018/09/12 12:39:47 fred Exp $
*
*  @file version.h
*  Nemo2
*  @author fred
*  
*   Copyright (C) 2006-2021 Frederic Guillaume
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
*/ 
#define MAIN_VERSION 2
#define MINOR_VERSION 4
#define REVISION 0
#define RELEASE "a \"quanti multi\""
#define VERSION_DATE "[11 Apr 2024]"

inline void START_MESSAGE ()
{
    message("\n  N E M O %i.%i.%i%s %s\n", MAIN_VERSION, MINOR_VERSION, REVISION, RELEASE, VERSION_DATE);
    message("\n  Copyright (C) 2006-2024 The Authors");
    message("\n  This is free software; see the source for copying");
    message("\n  conditions. There is NO warranty; not even for ");
    message("\n  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.");
    message("\n  https://nemo2.sourceforge.io; nemo-simul@googlegroups.com");
    message("\n-----------------------------------------------------------\n");
}
