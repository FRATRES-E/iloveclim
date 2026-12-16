!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!
!>      VUA and IPSL/LSCE by the iLOVECLIM / LUDUS coding group / Within the LUDUS code environement
!
!       LICENSING TERMS:
!>      \copyright
!!      This file is part of iLOVECLIM/COUPLER
!!      iLOVECLIM/COUPLER is free software: you can redistribute it and/or modify it under the terms of the GNU General Public License
!!      as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later version.
!!
!!      Foobar is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied warranty
!!      of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
!!
!!      You should have received a copy of the GNU General Public License along with Foobar.
!!      If not, see <http://www.gnu.org/licenses/>.
!
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!dmr -- Adding the choice of components through the pre-processing options
#include "choixcomposantes.h"
!dmr -- Adding the choice of components through the pre-processing options

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      MODULE: emic_write_state_mod
!
!>     @author  Didier M. Roche (dmr)
!
!>     @brief This module emic_write_state_mod is handling the coherent restart state for all subcomponents of ILOVECLIM
!
!>     @date Creation date: October, 07th, 2019
!>     @date Last modification: $LastChangedDate$
!>     @author Last modified by : dmr
!
!>     @version This is svn version: $LastChangedRevision$
!
!>     On the long run, each piece/component should be moved to a different subroutine, not in one big subroutine as now
!
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module emic_write_state_mod


       implicit none
       private

       public :: ec_writestate

      ! NOTE_avoid_public_variables_if_possible

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      ROUTINE: ec_writestate
!
!>     @brief Writes the restart state of every component into restartdata/resYYYYYY every nwrskip years and at the end
!
!      DESCRIPTION:
!
!>     Components with their own writer write directly into the directory; files that a component writes in the run
!!     directory (CLIO res*.om and res_masks*.om, vegetation, iceberg, carbon, ice-sheet files) are moved or copied
!!     there with checked shell commands (ws_move, ws_copy). CLIO writes its restart every nsav days, set to
!!     360*nwrskip in coupled mode (defcst), so that its file exists in the years collected here.
!
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      function ec_writestate(ist,ndaytot) result(returnValue)

      use comemic_mod, only: iatm, nstpyear, iyear, nwrskip, nyears, irunlabel

#if ( OCYCC == 1 && CLIO_OUT_NEWGEN == 1 )
      use WRTE_RESTART_IO_NC, only: WRTE_RESTART_OCYCC
#endif

#if ( MEDUSA == 1 )
      USE flux_from_sediments_mod, only : restart_flx_from_sediments
#endif

#if ( PATH >= 1 )
      use path_mod, only: restart_fnm, path_write_rest
#endif

#if ( CORAL == 1 )
      use coral_mod, only: restart_coral
#endif

#if ( FROG_EXP > 0)
      use main_lib_FROG, only: WRITE_FROGRESTART
#endif
#if ( CYCC == 2 )
      use restart_cc_mod, only: restart_cc
#endif

      use newunit_mod, only: newunit_id
      use ocean_coupling_mod, only: ocean_is_prescribed
      use land_coupling_mod,  only: land_is_prescribed     ! dmr&clo wiso:0e:0001
      use landmodel_mod, only: ec_wrendland
      use ecbilt0_mod, only: ec_wrenddyn, ec_wrendphy
#if ( WISO == 1 )
      use wiso_restart_mod, only: wiso_restart_write   ! dmr&clo wiso:2c:0002
      use wisolbm_restart_mod, only: wlr_write         ! dmr&clo wiso:3a:0006
      use comland_mod, only: lbm_wiso
#endif
#if ( WISOOCN == 1 )
      use wisoocn_mod, only: wisoocn_restart_write     ! dmr&clo wiso:3b:0010
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   By reference variables ...
!>    @param[in]  ist
!>    @param[in]  ndaytot
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

       integer, intent(in)    :: ist, ndaytot

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Local variables ...
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

       logical                :: returnValue

       integer                :: istep
       character(len=6)       :: chf
       character(len=300)     :: REPERTOIRE
#if ( FROG_EXP > 0 )
       logical                :: well_done
       character(len=256)     :: the_file_name
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!       Main code of the function starts here
!       dmr&clo restart timing: one shell mechanism (execute_command_line, Fortran 2008) through ws_run, ws_move and ws_copy,
!               every command checked; a missing required file stops the run (the compiler-specific branches IFORT_USAGE /
!               PGIFORTRAN are gone)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!dmr --- set timing ...

      istep=ist*iatm

      if (mod(istep,nstpyear).eq.0) then
         if (mod(iyear,nwrskip).eq.0.or.iyear.eq.nyears) then

            write(chf,'(i6.6)') iyear+irunlabel

!dmr --- Location where we are putting this particular restart state
            REPERTOIRE='restartdata/'//'res'//chf

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   Let's create that directory if it does not exist
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

            call ws_run('mkdir -p '//TRIM(REPERTOIRE))

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: ATMOSPHERE
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!dmr --- Dynamics

            open(newunit=newunit_id,file=TRIM(REPERTOIRE)//'/inatdyn'//chf//'.dat',form='unformatted')
            call ec_wrenddyn
            close(newunit_id)

!BdB-02-2019 - I think you need this for restarting, it is inatphy
            open(newunit=newunit_id,file=TRIM(REPERTOIRE)//'/inatphy'//chf//'.dat',form='unformatted')
            call ec_wrendphy
            close(newunit_id)

! dmr&clo   wiso:2c:0002 isotopologue restart of the atmosphere (netCDF, D34); read back with restart_read = .true. and
!           restart_file in wisoatm.nml
#if ( WISO == 1 )
            call wiso_restart_write(TRIM(REPERTOIRE)//'/wisoatm_restart'//chf//'.nc')
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: LAND MODEL LBM
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!dmr --- Land surface variables
!dmr&clo   wiso:0e:0001 replay or climatology: the land is not stepped, no land restart to save (see land_coupling_mod)
            if (.not. land_is_prescribed()) then

            open(newunit=newunit_id,file=TRIM(REPERTOIRE)//'/inland'//chf//'.dat',form='unformatted')
            call ec_wrendland
            close(newunit_id)

! dmr&clo   wiso:3a:0006 isotope restart of the land stores (netCDF, D65), land_iso_mode = 'bucket'; read back with
!           lbm_restart_read = .true. and lbm_restart_file in wisoatm.nml
#if ( WISO == 1 )
            if (lbm_wiso) call wlr_write(TRIM(REPERTOIRE)//'/wisolbm_restart'//chf//'.nc')
#endif

            endif ! land not prescribed
! dmr&clo   wiso:3b:0010 isotope restart of the ocean (netCDF, D73); read back with ocn_restart_read = .true. and
!           ocn_restart_file in group wisoocn_nml of wisoatm.nml (the CLIO restart res*.om keeps T and S only)
#if ( WISOOCN == 1 )
            call wisoocn_restart_write(TRIM(REPERTOIRE)//'/wisoocn_restart'//chf//'.nc')
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: COUPLER
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

            open(newunit=newunit_id ,file=TRIM(REPERTOIRE)//'/incoup'//chf//'.dat',form='unformatted')
            call ec_wrendcoup
            close(newunit_id)

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: ICEBERGS (files written by the iceberg model; not every configuration writes both)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

#if ( ICEBERG_MODEL > 0 )
            call ws_move('resicb.om', REPERTOIRE, .false.)
            call ws_move('resvol.om', REPERTOIRE, .false.)
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: CLIO OCEAN MODEL
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!dmr --- replay or climatology: CLIO is not stepped, no CLIO restart to save (see ocean_coupling_mod)
            if (.not. ocean_is_prescribed()) then

!dmr physical ocean variables and the masks of the run (written by CLIO in the same step, clio.f): required
               call ws_move('res'//chf//'.om', REPERTOIRE, .true.)
               call ws_move('res_masks'//chf//'.om', REPERTOIRE, .true.)

!dmr --- file where the water conservation inbalance for CLIO is reported -- just a copy
               call ws_copy('correcw.dat', REPERTOIRE, .false.)

            endif ! ocean not prescribed

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr  Write section: VECODE VEGETATION MODEL
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!     MB  --- veget.init/.rest is created in veget.f (veget.rest only when kveget /= 0)

            call ws_move('veget.init', REPERTOIRE, .false.)
            call ws_move('veget.rest', REPERTOIRE, .false.)

!cnb write restart for total carbon in each reservoir
#if ( CYCC == 2 )
            CALL restart_cc(0)
            call ws_move('rest_cc.dat', REPERTOIRE, .true.)
#endif

!cnb write restart for corals
#if ( CORAL == 1 )
            CALL restart_coral(0)
            call ws_move('rest_coral.dat', REPERTOIRE, .true.)
#endif

#if ( OCYCC == 1 )
            CALL restart_mb(0)
#if ( CLIO_OUT_NEWGEN == 1 )
            CALL WRTE_RESTART_OCYCC()
#endif
            call ws_move('rest_mb.dat', REPERTOIRE, .true.)
#endif

!cnb write restart sediments
#if ( MEDUSA == 1 )
            CALL restart_flx_from_sediments(0)
            call ws_move('rest_sed.dat', REPERTOIRE, .true.)
#endif

!dmr --- ice sheet restarts written by GRISLI (any number of *_grestart* files; none is not an error)
#if ( ISM == 2 )
            call ws_run('set -e; for f in *_grestart*; do [ ! -e "$f" ] || mv -f "$f" '//TRIM(REPERTOIRE)//'/; done')
#endif

#if ( PATH >= 1 )
            call path_write_rest()
            call ws_copy(trim(restart_fnm), REPERTOIRE, .true.)
#endif

#if ( FROG_EXP > 0 )
            well_done = WRITE_FROGRESTART(0, filename=the_file_name)
            call ws_move(trim(the_file_name), REPERTOIRE, .true.)
#endif

         endif
      endif

      returnValue = .TRUE.
      return

      end function ec_writestate

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      ROUTINE: ws_run
!
!>     @brief Run one shell command and stop the model if it cannot be run or fails (dmr&clo restart timing)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      subroutine ws_run(command)

       use, intrinsic :: iso_fortran_env, only: error_unit

       character(len=*), intent(in) :: command

       integer            :: estat, cstat
       character(len=256) :: cmsg

       estat = 0
       cstat = 0
       cmsg  = ''
       call execute_command_line(command, wait=.true., exitstat=estat, cmdstat=cstat, cmdmsg=cmsg)
       if (cstat /= 0 .or. estat /= 0) then
          write(error_unit,'(A)') ' ec_writestate: restart command failed: '//trim(command)
          write(error_unit,'(A,I0,A,I0,A)') '   exit status ', estat, ', command status ', cstat, ' '//trim(cmsg)
          error stop 'ec_writestate: a restart command failed (see the message above)'
       endif

      end subroutine ws_run

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      ROUTINE: ws_move, ws_copy
!
!>     @brief Move (copy) a file of the run directory into the restart directory dir. A required file that is missing
!!            stops the model; an optional one is noted on the standard output. (dmr&clo restart timing)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      subroutine ws_move(fname, dir, required)
       character(len=*), intent(in) :: fname, dir
       logical,          intent(in) :: required

       if (ws_present(fname, dir, required)) call ws_run('mv -f '//trim(fname)//' '//trim(dir)//'/')

      end subroutine ws_move

      subroutine ws_copy(fname, dir, required)
       character(len=*), intent(in) :: fname, dir
       logical,          intent(in) :: required

       if (ws_present(fname, dir, required)) call ws_run('cp -f '//trim(fname)//' '//trim(dir)//'/')

      end subroutine ws_copy

      logical function ws_present(fname, dir, required)

       use, intrinsic :: iso_fortran_env, only: error_unit

       character(len=*), intent(in) :: fname, dir
       logical,          intent(in) :: required

       inquire(file=trim(fname), exist=ws_present)
       if (.not. ws_present) then
          if (required) then
             write(error_unit,'(A)') ' ec_writestate: required restart file '//trim(fname)//' is missing (for '      &
                                     //trim(dir)//')'
             error stop 'ec_writestate: a required restart file is missing (see the message above)'
          else
             write(*,'(A)') ' ec_writestate: note, no '//trim(fname)//' to save in '//trim(dir)
          endif
       endif

      end function ws_present

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      End of the function here
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      End of the module here
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

end module emic_write_state_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
