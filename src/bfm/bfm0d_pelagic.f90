!--------------------------------------------------------------------------
!
!    Copyright (C) 2026  Georg Umgiesser
!    Copyright (C) 2026  Celia Laurent
!    Copyright (C) 2026  Donata Melaku Canu
!    Copyright (C) 2026  Leslie Aveytua
!    Copyright (C) 2026  Paolo Lazzari
!    Copyright (C) 2026  Cosimo Solidoro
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

! bfm0d - pelagic part: light and BFM reactor
!
! from the shyfemcm-bfm coupler (bfmcpl_water_compartment.f90 and
! bfmcpl_reactor.f90) for a water column of one layer
!
! revision log :
!
! 15.12.2026    clc     written from bfmcpl coupler

!********************************************************************

	subroutine bfm0d_reactor_init

! initializes the BFM library for one box

	implicit none

	call BFM0D_NO_BOXES(1,1,1,1,1)
	call BFM0D_INIT_IO_CHANNELS()
	call Initialize()

	end

!********************************************************************

	subroutine bfm0d_light(depth,srad,c,par)

! light (PAR) in the middle of the water box [uE/m**2/s]

	use mod_bfm0d_param

	implicit none

	double precision depth		!depth of box [m]
	double precision srad		!solar radiation [W/m**2]
	double precision c(nbfm)	!pelagic state variables
	double precision par		!PAR (return)

	double precision ext,light

	ext = eps1*( c(ppP1l) + c(ppP2l) + c(ppP3l) + c(ppP4l) )        &
     &		+ eps2*turbidity + eps3C*c(ppR6c) + eps0

	light = srad * exp(-0.5*ext*depth)
	par = max(light,0.1d0) / 0.217d0

	end

!********************************************************************

	subroutine bfm0d_reactor(id,dt,depth,temp,salt,par,wind,ice,c,ws)

! runs BFM reactor in one box

	use mod_bfm0d_param
	use ieee_arithmetic, only: ieee_is_finite

	implicit none

	integer id			!id of box
	double precision dt		!time step [s]
	double precision depth		!depth of box [m]
	double precision temp		!water temperature [C]
	double precision salt		!water salinity [psu]
	double precision par		!PAR [uE/m**2/s]
	double precision wind		!wind speed [m/s]
	double precision ice		!ice cover [0-1]
	double precision c(nbfm)	!pelagic state variables
	double precision ws(nbfm)	!sinking speed [m/day] (return)

	integer, parameter :: ner = 14		!environmental forcings
	integer, parameter :: npft = 4		!phytoplankton groups
	double precision, parameter :: bgc_max = 1.e12

	double precision er(1,ner)
	double precision bgc(1,nbfm)
	double precision b(nbfm,1)
	double precision wsink(npft,1)
	double precision d(jptra_dia,1)
	double precision d2(jptra_dia_2d)
	double precision cnew(nbfm)

!------------------------------------------------------------
! environmental forcing (T and S clamped to BFM valid range)
!------------------------------------------------------------

	if( bverbose ) then
	  if( temp < temp_min .or. temp > temp_max .or.                 &
     &	      salt < salt_min .or. salt > salt_max ) then
	    write(6,*) 'WARNING: T/S clamped for reactor in box ' &
     &			,id/1000,temp,salt
	  end if
	end if

	er = 1.
	er(1,1)  = min(temp_max,max(temp_min,temp))
	er(1,2)  = min(salt_max,max(salt_min,salt))
	er(1,3)  = density
	er(1,4)  = ice
	er(1,5)  = co2air
	er(1,6)  = par			!PAR diatoms
	er(1,7)  = par			!PAR flagellates
	er(1,8)  = par			!PAR picophytoplankton
	er(1,9)  = par			!PAR large phytoplankton
	er(1,10) = par			!PAR
	er(1,11) = photoperiod
	er(1,12) = depth
	er(1,13) = wind
	er(1,14) = ph

	bgc(1,:) = c(:)

!------------------------------------------------------------
! call BFM
!------------------------------------------------------------

	call BFM1D_Input_EcologyDynamics(1,bgc,nbfm,er)
	call BFM1D_reset()
	call EcologyDynamics()
	call BFM1D_Output_EcologyDynamics(b,wsink,d,d2)

	cnew(:) = c(:) + b(:,1) * dt

!------------------------------------------------------------
! blow-up guard: keep old values if result is not finite
!------------------------------------------------------------

	if( any( .not. ieee_is_finite(cnew) ) .or.                      &
     &	    any( abs(cnew) > bgc_max ) ) then
	  write(6,*) 'WARNING: non-finite or too large BFM tendency' &
     &			,' in box ',id/1000,' depth ',depth
	  write(6,*) '         skipping BFM reactor in this time step'
	  return
	end if

	c(:) = cnew(:)

!------------------------------------------------------------
! sinking speeds [m/day] used for deposition in next time step
!------------------------------------------------------------

	ws = 0.
	ws(ppR6c) = wsink_R6
	ws(ppR6n) = wsink_R6
	ws(ppR6p) = wsink_R6
	ws(ppR6s) = wsink_R6
	ws(ppP1c) = wsink(1,1)
	ws(ppP1n) = wsink(1,1)
	ws(ppP1p) = wsink(1,1)
	ws(ppP1l) = wsink(1,1)
	ws(ppP1s) = wsink(1,1)
	ws(ppP2c) = wsink(2,1)
	ws(ppP2n) = wsink(2,1)
	ws(ppP2p) = wsink(2,1)
	ws(ppP2l) = wsink(2,1)
	ws(ppP3c) = wsink(3,1)
	ws(ppP3n) = wsink(3,1)
	ws(ppP3p) = wsink(3,1)
	ws(ppP3l) = wsink(3,1)
	ws(ppP4c) = wsink(4,1)
	ws(ppP4n) = wsink(4,1)
	ws(ppP4p) = wsink(4,1)
	ws(ppP4l) = wsink(4,1)

	end

!********************************************************************
