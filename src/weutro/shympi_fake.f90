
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

!--------------------------------------------------------------------------
!
! this is a shympi fake module that does nothing
!
! revision log :
!
! 01.01.2024    ggu     written from scratch
!
!--------------------------------------------------------------------------

!================================================================
	module shympi
!================================================================

	integer, save :: my_id = 0

	integer, save :: nkn_local = 0
	integer, save :: nkn_global = 0

        INTERFACE shympi_gather_and_sum
        MODULE PROCEDURE  shympi_gather_and_sum_i &
     &                   ,shympi_gather_and_sum_r 
        END INTERFACE

!================================================================
	contains
!================================================================

	function shympi_is_master()
	logical shympi_is_master
	shympi_is_master = .true.
	end

	function shympi_is_parallel()
	logical shympi_is_parallel
	shympi_is_parallel = .false.
	end

	function shympi_sum(i)
	integer shympi_sum
	integer i
	shympi_sum = i
	end

	subroutine shympi_gather_and_sum_i(i)
	integer i(:)
	end

	subroutine shympi_gather_and_sum_r(r)
	real r(:)
	end

	function id_node(node)		!fake id_node to be a function
	integer id_node
	integer node
	id_node = 0
	end

	subroutine shympi_barrier
	end

!================================================================
	end module shympi
!================================================================

