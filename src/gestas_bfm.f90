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

!------------------------------------------------------------
!
! box model gestas - bfm ecological model
!
! administers runs with bfm variables
!
! every box is one water column (one layer) over one benthic box
! the reactions are done in the bfm0d library (directory bfm):
! the pelagic BFM model plus the simple benthos (9 variables) of
! the shyfemcm-bfm coupler (cpl-shyfemcm-bfm)
!
! the pelagic variables are advected, the benthic ones are not
!
! pelagic variables (mg/m**3 for carbon and chlorophyll, else mmol/m**3)
!
!	 1  fort.601   O2o	oxygen
!	 2  fort.602   N1p	phosphate
!	 3  fort.603   N3n	nitrate
!	 4  fort.604   N4n	ammonium
!	 5  fort.605   O4n	nitrogen sink
!	 6  fort.606   N5s	silicate
!	 7  fort.607   N6r	reduction equivalents
!	 8  fort.608   B1c-B1p	bacteria
!	11  fort.611   P1c-P1s	diatoms
!	16  fort.616   P2c-P2l	flagellates
!	20  fort.620   P3c-P3l	picophytoplankton
!	24  fort.624   P4c-P4l	large phytoplankton
!	28  fort.628   Z3c-Z3p	carnivorous mesozooplankton
!	31  fort.631   Z4c-Z4p	omnivorous mesozooplankton
!	34  fort.634   Z5c-Z5p	microzooplankton
!	37  fort.637   Z6c-Z6p	heterotrophic nanoflagellates
!	40  fort.640   R1c-R1l	labile dissolved organic matter
!	44  fort.644   R2c-R2l	semi-labile dissolved organic carbon
!	46  fort.646   R3c-R3l	semi-refractory dissolved organic carbon
!	48  fort.648   R6c-R6s	particulate organic matter
!	52  fort.652   O3c	dissolved inorganic carbon
!	53  fort.653   O3h	alkalinity
!	54  fort.654   O5c	calcite
!
! benthic variables (per m**3 of sediment, same units as above)
!
!	 1  fort.661   N1p	phosphate
!	 2  fort.662   N3n	nitrate
!	 3  fort.663   N4n	ammonium
!	 4  fort.664   N5s	silicate
!	 5  fort.665   O3c	dissolved inorganic carbon
!	 6  fort.666   R6c	particulate organic carbon
!	 7  fort.667   R6n	particulate organic nitrogen
!	 8  fort.668   R6p	particulate organic phosphorus
!	 9  fort.669   R6s	particulate organic silica
!
!------------------------------------------------------------

! revision log :
!
! 01.01.2024    ggu     written from scratch (skeleton)
! 15.12.2026    clc     bfm coupled like weutro, simple benthos of bfmcpl
! 18.12.2026    ggu     handling of input files has changed
! 21.12.2026    ggu&clc in case of perpetual year reset BC

!============================================================
        module boxes_bfm
!============================================================

        implicit none

        integer, parameter :: nscal = 54	!number of pelagic scalars
        integer, parameter :: nbent = 9		!number of benthic scalars

        integer, save :: iadv(nscal) = 1	!advection of scalars (pelagic)
        logical, save :: bdebug = .false.

!       -----------------------------------------------------
!	please do not change anything below this point
!       -----------------------------------------------------

	character*10, save :: what = 'bfm'
        character*16, save :: descrp(nscal) = (/                        &
     &           '  O2o [mmol/m3] ','  N1p [mmol/m3] ','  N3n [mmol/m3] '  &
     &          ,'  N4n [mmol/m3] ','  O4n [mmol/m3] ','  N5s [mmol/m3] '  &
     &          ,'  N6r [mmol/m3] ','  B1c [mg/m3]   ','  B1n [mmol/m3] '  &
     &          ,'  B1p [mmol/m3] ','  P1c [mg/m3]   ','  P1n [mmol/m3] '  &
     &          ,'  P1p [mmol/m3] ','  P1l [mg/m3]   ','  P1s [mmol/m3] '  &
     &          ,'  P2c [mg/m3]   ','  P2n [mmol/m3] ','  P2p [mmol/m3] '  &
     &          ,'  P2l [mg/m3]   ','  P3c [mg/m3]   ','  P3n [mmol/m3] '  &
     &          ,'  P3p [mmol/m3] ','  P3l [mg/m3]   ','  P4c [mg/m3]   '  &
     &          ,'  P4n [mmol/m3] ','  P4p [mmol/m3] ','  P4l [mg/m3]   '  &
     &          ,'  Z3c [mg/m3]   ','  Z3n [mmol/m3] ','  Z3p [mmol/m3] '  &
     &          ,'  Z4c [mg/m3]   ','  Z4n [mmol/m3] ','  Z4p [mmol/m3] '  &
     &          ,'  Z5c [mg/m3]   ','  Z5n [mmol/m3] ','  Z5p [mmol/m3] '  &
     &          ,'  Z6c [mg/m3]   ','  Z6n [mmol/m3] ','  Z6p [mmol/m3] '  &
     &          ,'  R1c [mg/m3]   ','  R1n [mmol/m3] ','  R1p [mmol/m3] '  &
     &          ,'  R1l [mg/m3]   ','  R2c [mg/m3]   ','  R2l [mg/m3]   '  &
     &          ,'  R3c [mg/m3]   ','  R3l [mg/m3]   ','  R6c [mg/m3]   '  &
     &          ,'  R6n [mmol/m3] ','  R6p [mmol/m3] ','  R6s [mmol/m3] '  &
     &          ,'  O3c [mg/m3]   ','  O3h [mmol/m3] ','  O5c [mg/m3]   '  &
     &                                          /)
        character*16, save :: descrb(nbent) = (/                        &
     &           '  N1p [mmol/m3] ','  N3n [mmol/m3] ','  N4n [mmol/m3] '  &
     &          ,'  N5s [mmol/m3] ','  O3c [mg/m3]   ','  R6c [mg/m3]   '  &
     &          ,'  R6n [mmol/m3] ','  R6p [mmol/m3] ','  R6s [mmol/m3] '  &
     &                                          /)

!       -----------------------------------------------------

        integer, save :: iubase = 600          !base unit for pelagic output
        integer, save :: iubent = 660          !base unit for benthic output
        integer, save :: iumass = 950          !unit for pelagic mass output
        integer, save :: iumassb = 960         !unit for benthic mass output

	double precision, save :: hbent = 0.	!thickness of benthic box [m]

        double precision, save, allocatable :: scal(:,:)	!pelagic
        double precision, save, allocatable :: scal_bound(:,:)	!pelagic OBC
        double precision, save, allocatable :: bent(:,:)	!benthic
        double precision, save, allocatable :: wsink(:,:)	!sinking [m/d]
        integer, save, allocatable :: ids(:)

        integer, parameter :: nfiledim = 10
        integer, save :: nfile = 0
        character*80, save :: file_list(2,nfiledim)
	character*80, save, allocatable :: bound_files(:)

!============================================================
        end module boxes_bfm
!============================================================

	subroutine bfm_init

! initializes bfm

	use boxes
	use boxes_bfm

	implicit none

	logical bw
	integer iu,is
	character*80 text
	character*80 param_file
	character*4 svar

	bw = .not. bquiet
        if( bw ) write(6,*) 'initializing bfm: ',nscal,nbent

!       -----------------------------------------------------
!	allocate and initialize arrays
!       -----------------------------------------------------

        allocate(scal(nbox,nscal))
        allocate(scal_bound(-nosect:0,nscal))
        allocate(bent(nbox,nbent))
        allocate(wsink(nbox,nscal))

        allocate(ids(nosect))
	allocate(bound_files(nbound))

        scal = 0.
        scal_bound = 0.
        bent = 0.
        wsink = 0.
	ids = 0
	nfile = nfiledim
	bound_files(:) = ' '

!       -----------------------------------------------------
!	get file names and initialize bfm
!       -----------------------------------------------------

        call read_input_file_names(   &
     &                   bfm_input &
     &                  ,bw           &
     &                  ,nbound       &
     &                  ,nfile,file_list &
     &                  ,bound_files)

	call get_input_file_name(nfile,file_list,'param',param_file)
	call bfm0d_init(param_file,nscal,nbent,hbent,bw)
        call bfm_initial_conditions
        call bfm_boundary_conditions

!       -----------------------------------------------------
!	prepare for output
!       -----------------------------------------------------

	text = 'total mass for ' // trim(what) // ' (pelagic)'
	call scalar_mass_header(iumass,nscal,text)
	text = 'total mass for ' // trim(what) // ' (benthic)'
	call scalar_mass_header(iumassb,nbent,text)

	do is=1,nscal
	  iu = iubase + is
	  write(svar,'(i2)') is
	  text = trim(what) // ' state variable ' // svar // descrp(is)
	  call scalar_out_header_e(iu,text)
	end do

	do is=1,nbent
	  iu = iubent + is
	  write(svar,'(i2)') is
	  text = trim(what) // ' benthic variable ' // svar // descrb(is)
	  call scalar_out_header_e(iu,text)
	end do

!       -----------------------------------------------------
!	end of routine
!       -----------------------------------------------------

	end

!************************************************************

	subroutine bfm_run

! runs bfm

	use boxes
	use boxes_bfm

	implicit none

        call bfm_boundary_conditions
        call scalar_advect(nscal,iadv,scal,scal_bound)
        call bfm_react
        call scalar_mass(iumass,nscal,scal)
        call bfm_benthic_mass(iumassb)
        call scalar_out_e(iubase,nscal,scal)
        call scalar_out_e(iubent,nbent,bent)

	end

!************************************************************

	subroutine bfm_finalize

! finalizes bfm

	use boxes
	use boxes_bfm

	implicit none

        character*80 text

	call bfm0d_finalize

	if( bquiet ) return

	write(6,*) 'bfm module has been run'
        call make_max_file('fort.601-fort.',600,nscal,text)
	write(6,*) '  results for bfm pelagic are in '//trim(text)
        call make_max_file('fort.661-fort.',660,nbent,text)
	write(6,*) '  results for bfm benthic are in '//trim(text)
        write(6,*) '  total mass for bfm is in ',iumass,iumassb

	end

!************************************************************
!************************************************************
!************************************************************

        subroutine bfm_initial_conditions

! sets initial conditions for bfm

        use boxes
        use boxes_bfm

        implicit none

	integer ib
        character*80 init_file
        character*80 what_init

	if( nbound /= nosect ) then
	  write(6,*) 'applying OBCs: ',nbound,nosect
	  stop 'error stop bfm_initial_conditions: nbound /= nosect'
	end if

        scal = 0.
        what_init = 'init'
        call get_input_file_name(nfile,file_list,what_init,init_file)
        call check_file(what_init,init_file)
        call read_init_box(init_file,nbox,nscal,scal)

	do ib=1,nbox
	  call bfm0d_benthic_init(nbent,bent(ib,:))
	end do

	wsink = 0.

        end

!************************************************************

        subroutine bfm_boundary_conditions

! sets boundary conditions for bfm
!
! boundaries that use the same file share the same file id

        use boxes
        use boxes_bfm

	use mod_lintp

        implicit none

        integer i,j,id,ierr,nvar
	double precision bcs(nscal)
	integer, save :: icall = 0
	character*80 file
	character*20 aline

!------------------------------------------------------------
! first call - initialize
!------------------------------------------------------------

	if( icall == 0 ) then
          do i=1,nbound
	    file = bound_files(i)
	    if( file == ' ' ) goto 97
	    id = 0
	    do j=1,i-1
	      if( bound_files(j) == file ) id = ids(j)
	    end do
	    if( id == 0 ) then
	      call lintp_init(file,nvar,id)
	      if( nvar /= nscal ) goto 98
	    end if
	    ids(i) = id
	  end do
	  icall = 1
        end if

!------------------------------------------------------------
! in case reset boundary conditions
!------------------------------------------------------------

        if( breset ) then
          do i=1,nbound
            id = ids(i)
            call lintp_reset(id)
          end do
        end if

!------------------------------------------------------------
! interpolate
!------------------------------------------------------------

        scal_bound = 0.
        do i=1,nbound
          id = ids(i)
          call lintp_interpolate(id,dtime,bcs,ierr)
	  if( ierr /= 0 ) goto 99
          scal_bound(-i,:) = bcs(:)         !OBC for state variables
	end do

!------------------------------------------------------------
! end of routine
!------------------------------------------------------------

	return
   97	continue
	write(6,*) 'no boundary file given for boundary ',i
	write(6,*) 'please give line bound',i,': file in input file'
	stop 'error stop bfm_boundary_conditions: no boundary file'
   98	continue
	write(6,*) 'wrong number of values in boundary file ',trim(file)
	write(6,*) 'values found: ',nvar,'  values expected: ',nscal
	stop 'error stop bfm_boundary_conditions: nvar /= nscal'
   99	continue
	file = bound_files(i)
	write(6,*) 'error interpolating boundary file ',trim(file)
	call get_act_timeline(aline)
	write(6,*) 'dtime = ',dtime,'  date = ',aline
	stop 'error stop bfm_boundary_conditions: interpolation error'
        end

!************************************************************

        subroutine bfm_react

! does reactions on bfm

        use boxes
        use boxes_bfm

	implicit none

	integer ib,id
	double precision vol,are,dep,stp,sal,qss,uws,ice,tau
	double precision c(nscal),cb(nbent),ws(nscal)

        do ib=1,nbox

	  id = ib*1000 + 1		!prepare to recover node and level

	  c(:) = scal(ib,:)
	  cb(:) = bent(ib,:)
	  ws(:) = wsink(ib,:)

	  vol = vnew(ib)		!volume of box
	  are = area(ib)		!area of box
	  dep = vnew(ib) / area(ib)	!depth of box
	  stp = temp(ib)		!water temperature of box
	  sal = salt(ib)		!water salinity of box
	  qss = meteo(1,ib)		!solar radiation of box
	  uws = meteo(4,ib)		!wind speed of box
	  ice = meteo(8,ib)		!ice cover of box
	  tau = bstress(ib)		!bottom stress of box

	  call bfm0d(id,dt,vol,are,dep,stp,sal,qss,uws,ice,tau,c,cb,ws)

	  scal(ib,:) = c(:)
	  bent(ib,:) = cb(:)
	  wsink(ib,:) = ws(:)
	end do

        end

!************************************************************

	subroutine bfm_benthic_mass(iu)

! computes total mass of benthic scalars for check

	use boxes
	use boxes_bfm

	implicit none

	integer iu		!unit to write to

	integer is,ib
	double precision mass(nbent)
	character*80 format

	do is=1,nbent
	  mass(is) = 0.
	  do ib=1,nbox
	    mass(is) = mass(is) + area(ib) * hbent * bent(ib,is)
	  end do
	end do

	write(format,'(a,i4,a)') '(a,',nbent,'e16.6)'
	write(iu,format) pline,mass

	end

!************************************************************
