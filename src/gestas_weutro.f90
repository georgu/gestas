
!--------------------------------------------------------------------------
!
!    Copyright (C) 2024-2026  Georg Umgiesser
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
! box model gestas - weutro ecological model
!
! administers runs with weutro variables
!
!	1	fort.301	   nh3 [mg/L]		ammonia
!	2	fort.302	   no3 [mg/L]		nitrate
!	3	fort.303	  opo4 [mg/L]		orto phosphate
!	4	fort.304	 phyto [mg/L]		phytoplankton
!	5	fort.305	  cbod [mg/L]		carboneus BOD
!	6	fort.306	    do [mg/L]		dissolved oxigen
!	7	fort.307	    on [mg/L]		organic nitrogen
!	8	fort.308	    op [mg/L]		organic phosphorus
!	9	fort.309	   zoo [mg/L]		zooplankton
!
! other modules available:
!
! if( bsedim == .true. )
!
!	1	fort.321	   opsed [mg/L]	organic phosphorus in sediments
!	2	fort.322	   onsed [mg/L]	organic nitrogen in sediments
!
! if( bshell == .true. )
!
!	1	fort.331       shellfarm [mg/L]	dens. of benthic filter feeding
!	2	fort.332       shellsize [mg/L]	size of each individual
!	3	fort.333       shelldiag [mg/L]	diagnostic variable
!
! if( bulva == .true. )
!
!	1	fort.341        ulva_bio [mg/L]	ulva biomass
!	2	fort.342      ulva_quota [mg/L]	ulva quota
!
! in order to run additional modules please set these variables to true:
!
! bsedim = .true.	runs sediment module
! bshell = .true.	runs shellfish module
! bulva  = .true.	runs ulva module
!
! revision log :
!
! 10.10.2026    ggu     written from scratch
! 27.10.2026    ggu     use bw to decide what to write
! 18.12.2026    ggu     included modules for sedim, shell, ulva
! 21.12.2026    ggu     reset boundary conditions if needed

!============================================================
        module boxes_weutro
!============================================================

        implicit none

	logical, save :: bsedim = .false.
	logical, save :: bshell = .false.
	logical, save :: bulva  = .false.

        integer, parameter :: neutro = 9        !total number of scalars
        integer, parameter :: nsedim = 2        !total number of scalars
        integer, parameter :: nshell = 3        !total number of scalars
        integer, parameter :: nulva  = 2        !total number of scalars

        integer, parameter :: nscal = neutro   	!total number of scalars

        integer, save :: iadv(nscal) = 1	!advection of scalars (pelagic)

        logical, save :: bdebug = .false.
	real, save :: bfact = 1.0		!factor for boundary values

!       -----------------------------------------------------
!	please do not change anything below this point
!       -----------------------------------------------------

	character*10, save :: what = 'weutro'

        character*13, save :: descrp_eutro(neutro) = (/                 &
     &           '   nh3 [mg/L]','   no3 [mg/L]','  opo4 [mg/L]'        &
     &          ,' phyto [mg/L]','  cbod [mg/L]','    do [mg/L]'        &
     &          ,'    on [mg/L]','    op [mg/L]','   zoo [mg/L]'        &
     &                                          /)

        character*13, save :: descrp_sedim(nsedim) = (/                 &
     &           ' opsed [mg/L]',' onsed [mg/L]'                        &
     &                                          /)

        character*17, save :: descrp_shell(nshell) = (/                 &
     &     ' shellfarm [mg/L]',' shellsize [mg/L]',' shelldiag [mg/L]'  &
     &                                          /)

        character*18, save :: descrp_ulva(nulva) = (/                   &
     &           '   ulva_bio [mg/L]',' ulva_quota [mg/L]'              &
     &                                          /)

!       -----------------------------------------------------

	integer, parameter :: nstate = nscal   !number of state variables
        integer, save :: iubase = 300          !base unit for output
        integer, save :: iumass = 930          !base unit for mass output

        integer, parameter :: spd = 86400

        double precision, save, allocatable :: scal(:,:)
        double precision, save, allocatable :: scal_bound(:,:)
        double precision, save, allocatable :: scal_sedim(:,:)
        double precision, save, allocatable :: scal_shell(:,:)
        double precision, save, allocatable :: scal_ulva(:,:)
        integer, save, allocatable :: surf_box(:)	!not yet used
        integer, save, allocatable :: ids(:)

	integer, parameter :: nfiledim = 10
	integer, save :: nfile = 0
	character*80, save :: file_list(2,nfiledim)
	character*80, save, allocatable :: bound_files(:)

!============================================================
        end module boxes_weutro
!============================================================

	subroutine weutro_init

! initializes weutro

	use boxes
	use boxes_weutro

	implicit none

	logical bw
	integer iu,is,nf
	character*80 text
	character*80 param_file
	character*4 svar

	bw = .not. bquiet
        if( bw ) write(6,*) 'initializing weutro: ',nscal

!       -----------------------------------------------------
!	allocate and initialize arrays
!       -----------------------------------------------------

        allocate(scal(nbox,nscal))
        allocate(scal_bound(-nosect:0,nscal))
        allocate(scal_sedim(nbox,nsedim))
        allocate(scal_shell(nbox,nshell))
        allocate(scal_ulva(nbox,nulva))
        allocate(surf_box(nbox))

        allocate(ids(nosect))
	allocate(bound_files(nbound))

        scal = 0.
        scal_bound = 0.
	scal_sedim = 0.
	scal_shell = 0.
	scal_ulva = 0.
	surf_box = 1
	ids = 0
	nfile = nfiledim
	bound_files(:) = ' '

!       -----------------------------------------------------
!	get file names and initialize weutro
!       -----------------------------------------------------

        call read_input_file_names(   &
     &			 weutro_input &
     &			,bw           &
     &			,nbound       &
     &                  ,nfile,file_list &
     &                  ,bound_files)

	call get_input_file_name(nfile,file_list,'param',param_file)
	call handle_weutro_param_init(param_file,bw)
        call weutro_initial_conditions
        call weutro_boundary_conditions

	call eutroini

!       -----------------------------------------------------
!	prepare for output
!       -----------------------------------------------------

!       -----------------------------------------------------
!	total mass
!       -----------------------------------------------------

	text = 'total mass for ' // trim(what)
	call scalar_mass_header(iumass,nscal,text)

	if( bsedim ) then
	  text = 'total mass for ' // trim(what) // '(sediments)'
	  call scalar_mass_header(iumass+2,nscal,text)
	end if

	if( bshell ) then
	  text = 'total mass for ' // trim(what) // '(shell fish)'
	  call scalar_mass_header(iumass+3,nscal,text)
	end if

	if( bulva ) then
	  text = 'total mass for ' // trim(what) // '(ulva)'
	  call scalar_mass_header(iumass+4,nscal,text)
	end if

!       -----------------------------------------------------
!	state variables
!       -----------------------------------------------------

	text = trim(what)
	call scalar_out_header_admin(iubase,nscal,text,descrp_eutro)

	if( bsedim ) then
	  text = trim(what) // ' (sediments)'
	  call scalar_out_header_admin(iubase+20,nsedim,text,descrp_sedim)
	end if

	if( bsedim ) then
	  text = trim(what) // ' (shellfish)'
	  call scalar_out_header_admin(iubase+30,nshell,text,descrp_shell)
	end if

	if( bulva ) then
	  text = trim(what) // ' (ulva)'
	  call scalar_out_header_admin(iubase+40,nulva,text,descrp_ulva)
	end if

!       -----------------------------------------------------
!	end of routine
!       -----------------------------------------------------

	end
	
!************************************************************

	subroutine weutro_run

! runs weutro
!
! only the pelagic state variables have to be advected
! the other modules only need to be called in weutro_react

	use boxes
	use boxes_weutro

	implicit none

        call weutro_boundary_conditions
        call scalar_advect(nscal,iadv,scal,scal_bound)
        call weutro_react
        call scalar_mass(iumass,nscal,scal)
        call scalar_out(iubase,nscal,scal)

	if( bsedim ) then
          call scalar_mass(iumass+2,nsedim,scal_sedim)
          call scalar_out(iubase+20,nsedim,scal_sedim)
	end if

	if( bshell ) then
          call scalar_mass(iumass+3,nshell,scal_shell)
          call scalar_out(iubase+30,nshell,scal_shell)
	end if

	if( bulva ) then
          call scalar_mass(iumass+4,nulva,scal_ulva)
          call scalar_out(iubase+40,nulva,scal_ulva)
	end if

	end
	
!************************************************************

	subroutine weutro_finalize

! finalizes weutro

	use boxes
	use boxes_weutro

	implicit none

        character*80 text

	if( bquiet ) return

	call make_range_of_files('fort',iubase,nscal,text)
	write(6,*) 'weutro module has been run'
	write(6,*) '  results for weutro module are in '//trim(text)
        write(6,*) '  total mass for weutro module is in ',iumass

	if( bsedim ) then
	  call make_range_of_files('fort',iubase+20,nsedim,text)
	  write(6,*) 'the sediment module of weutro has been run'
	  write(6,*) '  results for sediment module are in '//trim(text)
          write(6,*) '  total mass for sediment module is in ',iumass+2
	end if

	if( bshell ) then
	  call make_range_of_files('fort',iubase+30,nshell,text)
	  write(6,*) 'the shellfish module of weutro has been run'
	  write(6,*) '  results for shellfish module are in '//trim(text)
          write(6,*) '  total mass for shellfish module is in ',iumass+3
	end if

	if( bulva ) then
	  call make_range_of_files('fort',iubase+40,nulva,text)
	  write(6,*) 'the ulva module of weutro has been run'
	  write(6,*) '  results for ulva module are in '//trim(text)
          write(6,*) '  total mass for ulva module is in ',iumass+4
	end if

	end
	
!************************************************************
!************************************************************
!************************************************************

        subroutine weutro_initial_conditions

! sets boundary conditions for weutro

        use boxes
        use boxes_weutro

        implicit none

	character*80 init_file
	character*80 what_init

!	real, save :: bcs(nscal) = 
!     &		(/0.02,0.05,0.03,0.06,1.0,7.8,0.03,0.005,0.012/)
!
	if( nbound /= nosect ) then
	  write(6,*) 'applying OBCs: ',nbound,nosect
	  stop 'error stop weutro_boundary_conditions: nbound /= nosect'
	end if

        scal = 0.
	what_init = 'init'
	call get_input_file_name(nfile,file_list,what_init,init_file)
	call check_file(what_init,init_file)
	call read_init_box(init_file,nbox,nscal,scal)

	if( bsedim ) then
	  what_init = 'init_sedim'
	  scal_sedim = 0.
	  call get_input_file_name(nfile,file_list,what_init,init_file)
	  call check_file(what_init,init_file)
	  call read_init_box(init_file,nbox,nsedim,scal_sedim)
	end if

	if( bshell ) then
	  what_init = 'init_shell'
	  scal_shell = 0.
	  call get_input_file_name(nfile,file_list,what_init,init_file)
	  call check_file(what_init,init_file)
	  call read_init_box(init_file,nbox,nshell,scal_shell)
	end if

	if( bulva ) then
	  what_init = 'init_ulva'
	  scal_ulva = 0.
	  call get_input_file_name(nfile,file_list,what_init,init_file)
	  call check_file(what_init,init_file)
	  call read_init_box(init_file,nbox,nulva,scal_ulva)
	end if

        end

!************************************************************

        subroutine weutro_boundary_conditions

! sets boundary conditions for weutro

        use boxes
        use boxes_weutro

	use mod_lintp

        implicit none

!	real, save :: bcs(nscal) = 
!     &         (/0.2560,0.5516,0.0181,0.0065
!     &		,1.5000,6.0168,9.0168,0.0118,0.0100/)

        integer i,id,ierr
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
	    call lintp_init(file,id)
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
          !call lintp_info(id,'in boundary')
          call lintp_interpolate(id,dtime,bcs,ierr)
	  if( ierr /= 0 ) goto 99
          scal_bound(-i,:) = bfact * bcs(:)         !OBC for state variables
	end do

!------------------------------------------------------------
! end of routine
!------------------------------------------------------------

	return
   99	continue
	file = bound_files(i)
	write(6,*) 'error interpolating boundary file ',trim(file)
	call get_act_timeline(aline)
	write(6,*) 'dtime = ',dtime,'  date = ',aline
	stop 'error stop weutro_boundary_conditions: interpolation error'
        end

!************************************************************

        subroutine weutro_react

! does reactions on weutro

        use boxes
        use boxes_weutro

	implicit none

	integer ib,id
	real td,dtd
	real vol,dep,vel,uws,stp,sal,qss
	real c(nstate)
	real cs(nsedim)
	real csh(nshell)
	real cul(nulva)
	real, save :: loads(nstate) = 0

	td = dtime / spd	!td is time in days
	dtd = dt / spd		!dtd is time step in days

        do ib=1,nbox

	  id = ib*1000 + 1		!prepare to recover node and level

	  c(:) = scal(ib,:)

	  vol = vnew(ib)		!volume of box
	  dep = depth(ib) + znew(ib)	!depth of box
	  vel = cspeed(ib)		!current speed of box
	  uws = meteo(4,ib)		!wind speed of box
	  stp = temp(ib)		!water temperature of box
	  sal = salt(ib)		!water salinity of box
	  qss = meteo(1,ib)		!solar radiation of box

	  call eutro0d(id,td,dtd,vol,dep,vel,uws,stp,sal,qss,c,loads)

	  if( bsedim ) then
	    cs(:) = scal_sedim(ib,:)
	    call wsedim(id,td,dtd,vol,dep,vel,stp,c,cs)
	    scal_sedim(ib,:) = cs(:)
	  end if

	  if( bshell ) then
	    csh(:) = scal_shell(ib,:)
	    call wshell(id,td,dtd,vol,dep,vel,stp,c,csh)
	    scal_shell(ib,:) = csh(:)
	  end if

	  if( bulva ) then
	    cul(:) = scal_ulva(ib,:)
	    call wulva(id,td,dtd,vol,dep,vel,stp,qss,c,cul)
	    scal_ulva(ib,:) = cul(:)
	  end if

	  scal(ib,:) = c(:)
	end do

        end

!************************************************************
!************************************************************
!************************************************************
! utility routines
!************************************************************
!************************************************************
!************************************************************

	subroutine get_act_timeline(aline)

! atime0 and dtime are in module boxes

	use boxes
	use mod_date

	implicit none

        double precision atime
        character*20 aline

        atime = atime0 + dtime
        call date_format(atime,aline)

	end

!************************************************************

	function ipint(k)

! this is needed in writevars.f90

	use boxes

	implicit none

	integer ipint
	integer k

	if( k > nbox ) then
	  ipint = 0
	else
	  ipint = k
	end if

	end

!************************************************************

