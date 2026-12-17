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

! bfm0d - benthic part: simple benthic box and water-benthos exchange
!
! from the shyfemcm-bfm coupler (bfmcpl_benthos_compartment.f90 and
! bfmcpl_flux_wat_ben_processes.f90)
!
! the benthos is one box of thickness benthic_thickness under the
! water box with 9 variables: N1p N3n N4n N5s O3c R6c R6n R6p R6s
!
!	benthos:	first order remineralization R6 -> dissolved
!			(R6p->N1p, R6n->N4n, R6s->N5s, R6c->O3c)
!	exchange:	deposition of all sinking pelagic variables
!			(credited by element to R6c/n/p/s, chlorophyll lost)
!			resuspension of R6c/n/p/s
!			diffusion of N1p N3n N4n N5s O3c
!
! with respect to the coupler, deposition and resuspension of a time
! step are limited to the mass available (needed for large time steps
! or thin boxes): this has no effect for small time steps
!
! revision log :
!
! 15.12.2026    clc     written from bfmcpl coupler

!********************************************************************

	subroutine bfm0d_benthos(dt,cb)

! remineralization in benthic box (explicit Euler as in coupler)

	use mod_bfm0d_param

	implicit none

	double precision dt		!time step [s]
	double precision cb(nbent)	!benthic state variables

	double precision remin(nbent)

	remin = 0.
	remin(kN1p) = + cb(kR6p)*dt/rateP
	remin(kN3n) = 0.
	remin(kN4n) = + cb(kR6n)*dt/rateN
	remin(kN5s) = + cb(kR6s)*dt/rateSi
	remin(kO3c) = + cb(kR6c)*dt/rateC
	remin(kR6c) = - cb(kR6c)*dt/rateC
	remin(kR6n) = - cb(kR6n)*dt/rateN
	remin(kR6p) = - cb(kR6p)*dt/rateP
	remin(kR6s) = - cb(kR6s)*dt/rateSi

	cb(:) = cb(:) + remin(:)

	end

!********************************************************************

	subroutine bfm0d_exchange(dt,vol,area,depth,temp,tau,c,cb,ws)

! water-benthos exchange: deposition, resuspension, diffusion

	use mod_bfm0d_param

	implicit none

	double precision dt		!time step [s]
	double precision vol		!volume of water box [m**3]
	double precision area		!area [m**2]
	double precision depth		!depth of water box [m]
	double precision temp		!water temperature [C]
	double precision tau		!bottom stress [Pa]
	double precision c(nbfm)	!pelagic state variables
	double precision cb(nbent)	!benthic state variables
	double precision ws(nbfm)	!sinking speed [m/day]

	integer i,k,iw
	double precision vben,taux,pd,magr,frac,fr
	double precision mixl,tfact,dfact
	double precision dcp,dcn,dcsi,dcc
	double precision net
	double precision fdepw(nbfm)	!deposition, water side [mass]
	double precision fdep(nbent)	!deposition, benthic side [mass]
	double precision fres(nbent)	!resuspension [mass]
	double precision fdif(nbent)	!diffusion [mass] (<0 into water)

	vben = area * benthic_thickness

	fdepw = 0.
	fdep = 0.
	fres = 0.
	fdif = 0.

!------------------------------------------------------------
! probability of deposition and magnitude of resuspension
!------------------------------------------------------------

	taux = min(tau,1.d0)
	pd = 0.
	if( taux <= tau_depos ) pd = max(0.d0,1.d0-taux/tau_depos)
	magr = 0.
	if( taux > tau_resusp ) magr = max(0.d0,(taux/tau_resusp-1.d0)**2)

!------------------------------------------------------------
! deposition of all sinking variables - credited by element to R6
!------------------------------------------------------------

	do i=1,nbfm
	  if( ws(i) <= 0. ) cycle
	  frac = (ws(i)/86400.) * pd * dt / depth
	  frac = min(1.d0,frac)
	  fdepw(i) = c(i) * frac * vol
	  select case( bfm_names(i)(3:3) )
	    case('c'); fdep(kR6c) = fdep(kR6c) + fdepw(i)
	    case('n'); fdep(kR6n) = fdep(kR6n) + fdepw(i)
	    case('p'); fdep(kR6p) = fdep(kR6p) + fdepw(i)
	    case('s'); fdep(kR6s) = fdep(kR6s) + fdepw(i)
	  end select
	end do

!------------------------------------------------------------
! resuspension of R6
!------------------------------------------------------------

	fr = resusp_rate_coeff * magr * dt * area
	fr = min(fr,vben)
	fres(kR6c) = cb(kR6c) * fr
	fres(kR6n) = cb(kR6n) * fr
	fres(kR6p) = cb(kR6p) * fr
	fres(kR6s) = cb(kR6s) * fr

!------------------------------------------------------------
! diffusion of dissolved variables
!------------------------------------------------------------

	mixl = 0.5 * (benthic_thickness + depth)
	tfact = 1. + 0.048*(25.-temp)
	dcp  = DcP_25  / tfact
	dcn  = DcN_25  / tfact
	dcsi = DcSi_25 / tfact
	dcc  = DcC_25  / tfact
	dfact = (porosity/tortuosity) * area * dt / mixl

	fdif(kN1p) = - dfact * dcp  * ( cb(kN1p) - c(ppN1p) )
	fdif(kN3n) = - dfact * dcn  * ( cb(kN3n) - c(ppN3n) )
	fdif(kN4n) = - dfact * dcn  * ( cb(kN4n) - c(ppN4n) )
	fdif(kN5s) = - dfact * dcsi * ( cb(kN5s) - c(ppN5s) )
	fdif(kO3c) = - dfact * dcc  * ( cb(kO3c) - c(ppO3c) )

!------------------------------------------------------------
! apply fluxes
!------------------------------------------------------------

	do i=1,nbfm
	  if( fdepw(i) == 0. ) cycle
	  c(i) = c(i) - fdepw(i)/vol
	end do

	do k=1,nbent
	  iw = ben2wat(k)
	  net = fdif(k) - fres(k)
	  c(iw) = c(iw) - net/vol
	  cb(k) = cb(k) + (net+fdep(k))/vben
	end do

	end

!********************************************************************
