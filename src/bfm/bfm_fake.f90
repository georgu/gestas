!--------------------------------------------------------------------------
!
!    Copyright (C) 2024-2026  Georg Umgiesser
!    Copyright (C) 2026  Celia Laurent
!
!    This file is part of GESTAS.
!
!    GESTAS is free software: you can redistribute it and/or modify
!    it under the terms of the GNU General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    GESTAS is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!    GNU General Public License for more details.
!
!    You should have received a copy of the GNU General Public License
!    along with GESTAS. Please see the file COPYING in the main directory.
!    If not, see <http://www.gnu.org/licenses/>.
!
!    Contributions to this file can be found below in the revision log.
!
!--------------------------------------------------------------------------

! fake routines of bfm0d - used if gestas is compiled without BFM
!
! to link the real BFM set BFM_HOME (see Makefile in src)
!
! revision log :
!
! 01.01.2024    ggu     written from scratch
! 15.12.2026    clc     fake routines for bfm0d

	subroutine bfm0d_init(param_file,nscal,nbent,hbent,bw)
	implicit none
	character*(*) param_file
	integer nscal,nbent
	double precision hbent
	logical bw
	write(6,*) 'bfm files have not been linked... cannot run'
	write(6,*) 'please compile with BFM_HOME set to the BFM directory'
	stop 'error stop bfm0d_init: no bfm linked'
	end

	subroutine bfm0d_benthic_init(nbent,cb)
	implicit none
	integer nbent
	double precision cb(nbent)
	end

	subroutine bfm0d(id,dt,vol,area,depth,temp,salt,srad,wind,ice,tau &
     &				,c,cb,ws)
	implicit none
	integer id
	double precision dt,vol,area,depth,temp,salt,srad,wind,ice,tau
	double precision c(*),cb(*),ws(*)
	end

	subroutine bfm0d_finalize
	implicit none
	end

