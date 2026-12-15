!--------------------------------------------------------------------------
!
!    Copyright (C) 2026  Georg Umgiesser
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

! bfm0d - BFM 0-dimensional: one water box over one benthic box
!
! this is the box version of the shyfemcm-bfm coupler (cpl-shyfemcm-bfm)
! with one water layer and the simple benthos (single benthic box with
! 9 variables). In every (sub) time step the steps are the ones of the
! coupler (bfmcpl_system_engine.f90):
!
!	light		Beer-Lambert light in the water box
!	benthos		remineralization in the benthic box
!	exchange	deposition, resuspension, diffusion water-benthos
!	reactor		BFM pelagic reactor (external BFM library)
!
! routines called from gestas:
!
!	bfm0d_init(param_file,nscal,nben,hbent,bw)
!	bfm0d_benthic_init(nben,cb)
!	bfm0d(id,dt,vol,area,depth,temp,salt,srad,wind,ice,tau,c,cb,ws)
!	bfm0d_finalize
!
! revision log :
!
! 15.12.2026    clc     written from bfmcpl coupler

!********************************************************************

	subroutine bfm0d_init(param_file,nscal,nben,hbent,bw)

! initializes bfm0d: parameters and BFM library

	use mod_bfm0d_param

	implicit none

	character*(*) param_file	!parameter file (namelists)
	integer nscal			!pelagic variables expected by gestas
	integer nben			!benthic variables expected by gestas
	double precision hbent		!thickness of benthic box [m] (return)
	logical bw			!write information

	if( nscal /= nbfm .or. nben /= nbent ) then
	  write(6,*) 'pelagic variables: ',nscal,nbfm
	  write(6,*) 'benthic variables: ',nben,nbent
	  stop 'error stop bfm0d_init: incompatible number of variables'
	end if

	call check_bfm0d_names
	call read_bfm0d_param(param_file)
	if( bw ) call write_bfm0d_param(6)

	call bfm0d_reactor_init

	hbent = benthic_thickness

	if( bw ) write(6,*) 'bfm0d initialized: ',nbfm,nbent

	end

!********************************************************************

	subroutine bfm0d_benthic_init(nben,cb)

! initial conditions of the benthic box (from namelist benthos)

	use mod_bfm0d_param

	implicit none

	integer nben
	double precision cb(nben)

	cb(:) = ben_init(:)

	end

!********************************************************************

	subroutine bfm0d(id,dt,vol,area,depth,temp,salt,srad,wind,ice,tau &
     &				,c,cb,ws)

! BFM 0-dimensional: does reactions in one box

	use mod_bfm0d_param

	implicit none

	integer id			!id of box
	double precision dt		!time step [s]
	double precision vol		!volume [m**3]
	double precision area		!area [m**2]
	double precision depth		!depth of box [m]
	double precision temp		!water temperature [C]
	double precision salt		!water salinity [psu]
	double precision srad		!solar radiation [W/m**2]
	double precision wind		!wind speed [m/s]
	double precision ice		!ice cover [0-1]
	double precision tau		!bottom stress [Pa]
	double precision c(nbfm)	!pelagic state variables
	double precision cb(nbent)	!benthic state variables
	double precision ws(nbfm)	!sinking speed [m/day] (from reactor)

	integer nsub,isub
	double precision dts,par

	if( depth < hmin ) return		!box (nearly) dry

	nsub = max(1,ceiling(dt/dtmax))
	dts = dt / nsub

	do isub=1,nsub
	  call bfm0d_light(depth,srad,c,par)
	  call bfm0d_benthos(dts,cb)
	  call bfm0d_exchange(dts,vol,area,depth,temp,tau,c,cb,ws)
	  call bfm0d_reactor(id,dts,depth,temp,salt,par,wind,ice,c,ws)
	end do

	end

!********************************************************************

	subroutine bfm0d_finalize

! finalizes bfm0d

	implicit none

	end

!********************************************************************
