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

! parameters and state variables of the bfm0d model
!
! bfm0d is one water box (one layer) over one benthic box:
! the pelagic part is the BFM library, the benthic part and the
! water-benthos fluxes are the ones of the shyfemcm-bfm coupler
! (cpl-shyfemcm-bfm, files bfmcpl_*_params.f90)
!
! default values are the ones of the coupler
! all parameters can be changed in the param file (namelists)
!
!	&bfm0d		general (time step, minimum depth, warnings)
!	&water		light extinction, forcing constants, T/S clamp
!	&benthos	benthic box (thickness, remineralization, init)
!	&flux_wat_ben	water-benthos exchange
!
! revision log :
!
! 15.12.2026    clc     written from bfmcpl coupler parameters

!============================================================
	module mod_bfm0d_param
!============================================================

	implicit none

	include 'BFM_var_list.h'

!------------------------------------------------------------
! state variables
!------------------------------------------------------------

	integer, parameter :: nbfm = jptra	!pelagic state variables
	integer, parameter :: nbent = 9		!benthic state variables

	character*3, save :: bfm_names(nbfm) = (/                       &
     &                    'O2o','N1p','N3n','N4n','O4n'                 &
     &                   ,'N5s','N6r','B1c','B1n','B1p'                 &
     &                   ,'P1c','P1n','P1p','P1l','P1s'                 &
     &                   ,'P2c','P2n','P2p','P2l','P3c'                 &
     &                   ,'P3n','P3p','P3l','P4c','P4n'                 &
     &                   ,'P4p','P4l','Z3c','Z3n','Z3p'                 &
     &                   ,'Z4c','Z4n','Z4p','Z5c','Z5n'                 &
     &                   ,'Z5p','Z6c','Z6n','Z6p','R1c'                 &
     &                   ,'R1n','R1p','R1l','R2c','R2l'                 &
     &                   ,'R3c','R3l','R6c','R6n','R6p'                 &
     &                   ,'R6s','O3c','O3h','O5c'                       &
     &                                          /)

	character*3, save :: ben_names(nbent) = (/                      &
     &                    'N1p','N3n','N4n','N5s','O3c'                 &
     &                   ,'R6c','R6n','R6p','R6s'                       &
     &                                          /)

	integer, parameter :: kN1p=1,kN3n=2,kN4n=3,kN5s=4,kO3c=5	!benthic
	integer, parameter :: kR6c=6,kR6n=7,kR6p=8,kR6s=9		!index

	integer, save :: ben2wat(nbent) = (/                            &
     &                    ppN1p,ppN3n,ppN4n,ppN5s,ppO3c                 &
     &                   ,ppR6c,ppR6n,ppR6p,ppR6s                       &
     &                                          /)

!------------------------------------------------------------
! general - namelist bfm0d
!------------------------------------------------------------

	double precision, save :: dtmax = 3600.	!max time step reactions [s]
	double precision, save :: hmin = 0.05	!no reactions below depth [m]
	logical, save :: bverbose = .true.	!write warnings

!------------------------------------------------------------
! water column - namelist water
!------------------------------------------------------------

	double precision, save :: eps0 = 0.04	!pure water extinction [1/m]
	double precision, save :: eps1 = 0.0088 !phyto extinction [m2/mgChl]
	double precision, save :: eps2 = 0.05	!turbidity extinction
	double precision, save :: eps3C = 0.0025 !detritus extinction [m2/mgC]
	double precision, save :: turbidity = 0. !turbidity (constant)

	double precision, save :: density = 1025.	!water density [kg/m3]
	double precision, save :: ph = 8.0		!pH
	double precision, save :: co2air = 390.		!CO2 in air [ppm]
	double precision, save :: photoperiod = 24.	!photoperiod [h]
	double precision, save :: wsink_R6 = 3.0	!sinking of R6 [m/day]

	double precision, save :: temp_min = -2.	!clamp of reactor input
	double precision, save :: temp_max = 40.
	double precision, save :: salt_min = 0.
	double precision, save :: salt_max = 45.


!------------------------------------------------------------
! benthos - namelist benthos
!------------------------------------------------------------

	double precision, save :: benthic_thickness = 0.5 !thickness [m]
	double precision, save :: rateC  = 6.*365.*86400. !R6c->O3c [s]
	double precision, save :: rateN  = 6.*365.*86400. !R6n->N4n [s]
	double precision, save :: rateP  = 6.*365.*86400. !R6p->N1p [s]
	double precision, save :: rateSi = 6.*365.*86400. !R6s->N5s [s]

	double precision, save :: ben_init(nbent) =                     &
     &		(/ 3.0, 30.0, 200.0, 8.0, 48000.0, 0.0, 0.0, 0.0, 0.0 /)

!------------------------------------------------------------
! water-benthos exchange - namelist flux_wat_ben
!------------------------------------------------------------

	double precision, save :: tau_depos = 0.8	!critical stress depos [Pa]
	double precision, save :: tau_resusp = 0.6	!critical stress resusp [Pa]
	double precision, save :: resusp_rate_coeff = 1.0e-5
	double precision, save :: porosity = 0.7	!sediment porosity
	double precision, save :: tortuosity = -1.	!<=0: from porosity
	double precision, save :: DcC_25  = 0.000362645/86400. ![m2/s] at 25C
	double precision, save :: DcN_25  = 0.000327073/86400.
	double precision, save :: DcP_25  = 9.13157e-05/86400.
	double precision, save :: DcSi_25 = 0.000205722/86400.

!============================================================
	end module mod_bfm0d_param
!============================================================

	subroutine read_bfm0d_param(param_file)

! reads parameter file for bfm0d - missing namelists keep default values

	use mod_bfm0d_param

	implicit none

	character*(*) param_file

	namelist /bfm0d/ dtmax,hmin,bverbose
	namelist /water/ eps0,eps1,eps2,eps3C,turbidity &
     &		,density,ph,co2air,photoperiod,wsink_R6 &
     &		,temp_min,temp_max,salt_min,salt_max
	namelist /benthos/ benthic_thickness,rateC,rateN,rateP,rateSi &
     &		,ben_init
	namelist /flux_wat_ben/ tau_depos,tau_resusp,resusp_rate_coeff &
     &		,porosity,tortuosity,DcC_25,DcN_25,DcP_25,DcSi_25

	integer iu,ios
	character*20 group

	iu = 1
	open(iu,file=param_file,status='old',iostat=ios)
	if( ios /= 0 ) goto 99

	group = 'bfm0d'
	rewind(iu)
	read(iu,nml=bfm0d,iostat=ios)
	if( ios > 0 ) goto 98
	group = 'water'
	rewind(iu)
	read(iu,nml=water,iostat=ios)
	if( ios > 0 ) goto 98
	group = 'benthos'
	rewind(iu)
	read(iu,nml=benthos,iostat=ios)
	if( ios > 0 ) goto 98
	group = 'flux_wat_ben'
	rewind(iu)
	read(iu,nml=flux_wat_ben,iostat=ios)
	if( ios > 0 ) goto 98

	close(iu)

	! theta = sqrt(1 - ln(porosity^2)), Boudreau (1996)

	if( tortuosity <= 0. ) tortuosity = sqrt(1. - log(porosity**2))

	if( dtmax <= 0. ) goto 97

	return
   97	continue
	write(6,*) 'dtmax = ',dtmax
	stop 'error stop read_bfm0d_param: dtmax must be positive'
   98	continue
	write(6,*) 'error reading namelist ',trim(group)
	write(6,*) 'file: ',trim(param_file)
	stop 'error stop read_bfm0d_param: read error'
   99	continue
	write(6,*) 'cannot open file ',trim(param_file)
	stop 'error stop read_bfm0d_param: no such file'
	end

!********************************************************************

	subroutine write_bfm0d_param(iunit)

! writes parameters of bfm0d

	use mod_bfm0d_param

	implicit none

	integer iunit

	integer iu

	iu = iunit
	if( iu == 0 ) iu = 6

	write(iu,*) 'section = bfm0d'
	   write(iu,*) '   dtmax              = ',dtmax
	   write(iu,*) '   hmin               = ',hmin
	   write(iu,*) '   bverbose           = ',bverbose
	write(iu,*) 'section = water'
	   write(iu,*) '   eps0               = ',eps0
	   write(iu,*) '   eps1               = ',eps1
	   write(iu,*) '   eps2               = ',eps2
	   write(iu,*) '   eps3C              = ',eps3C
	   write(iu,*) '   turbidity          = ',turbidity
	   write(iu,*) '   density            = ',density
	   write(iu,*) '   ph                 = ',ph
	   write(iu,*) '   co2air             = ',co2air
	   write(iu,*) '   photoperiod        = ',photoperiod
	   write(iu,*) '   wsink_R6           = ',wsink_R6
	   write(iu,*) '   temp_min,temp_max  = ',temp_min,temp_max
	   write(iu,*) '   salt_min,salt_max  = ',salt_min,salt_max
	write(iu,*) 'section = benthos'
	   write(iu,*) '   benthic_thickness  = ',benthic_thickness
	   write(iu,*) '   rateC              = ',rateC
	   write(iu,*) '   rateN              = ',rateN
	   write(iu,*) '   rateP              = ',rateP
	   write(iu,*) '   rateSi             = ',rateSi
	   write(iu,*) '   ben_init           = ',ben_init
	write(iu,*) 'section = flux_wat_ben'
	   write(iu,*) '   tau_depos          = ',tau_depos
	   write(iu,*) '   tau_resusp         = ',tau_resusp
	   write(iu,*) '   resusp_rate_coeff  = ',resusp_rate_coeff
	   write(iu,*) '   porosity           = ',porosity
	   write(iu,*) '   tortuosity         = ',tortuosity
	   write(iu,*) '   DcC_25             = ',DcC_25
	   write(iu,*) '   DcN_25             = ',DcN_25
	   write(iu,*) '   DcP_25             = ',DcP_25
	   write(iu,*) '   DcSi_25            = ',DcSi_25

	end

!********************************************************************

	subroutine check_bfm0d_names

! checks that the names correspond to the BFM indices (pp*)

	use mod_bfm0d_param

	implicit none

	integer i,ierr
	integer ipp(nbfm)

	ipp = (/                                                        &
     &           ppO2o,ppN1p,ppN3n,ppN4n,ppO4n                          &
     &          ,ppN5s,ppN6r,ppB1c,ppB1n,ppB1p                          &
     &          ,ppP1c,ppP1n,ppP1p,ppP1l,ppP1s                          &
     &          ,ppP2c,ppP2n,ppP2p,ppP2l,ppP3c                          &
     &          ,ppP3n,ppP3p,ppP3l,ppP4c,ppP4n                          &
     &          ,ppP4p,ppP4l,ppZ3c,ppZ3n,ppZ3p                          &
     &          ,ppZ4c,ppZ4n,ppZ4p,ppZ5c,ppZ5n                          &
     &          ,ppZ5p,ppZ6c,ppZ6n,ppZ6p,ppR1c                          &
     &          ,ppR1n,ppR1p,ppR1l,ppR2c,ppR2l                          &
     &          ,ppR3c,ppR3l,ppR6c,ppR6n,ppR6p                          &
     &          ,ppR6s,ppO3c,ppO3h,ppO5c                                &
     &                                          /)

	ierr = 0
	do i=1,nbfm
	  if( ipp(i) /= i ) then
	    write(6,*) 'index of ',bfm_names(i),' in BFM: ',ipp(i),'  here: ',i
	    ierr = ierr + 1
	  end if
	end do

	if( ierr > 0 ) then
	  write(6,*) 'the BFM library has another order of state variables'
	  stop 'error stop check_bfm0d_names: wrong order'
	end if

	end

!********************************************************************
