!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!   Copyright 2026 Didier M. Roche (a.k.a. dmr) | iLOVECLIM / FRATRES coding group

!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at

!       http://www.apache.org/licenses/LICENSE-2.0

!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License.

!   Style sheet: v1.0.0

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

#include "choixcomposantes.h"

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      MODULE: [land_coupling_mod]
!
!>     @brief Selects how the atmosphere gets its land surface state: coupled, record, replay or climatology
!!            (ROADMAP step 0e, level L1, D76).
!
!      DESCRIPTION:
!>     land_mode is read from the optional group landctl of the global "namelist" file (absent group = coupled):
!!       "coupled" : lnd_bndcon gathered from the land model (LBM) at every atmospheric step (historical behaviour).
!!       "record"  : as coupled, and lnd_bndcon is written to <land_bndcon_path>land_bndcon_<year>.nc.
!!       "replay"  : lnd_bndcon read from <land_bndcon_path>land_bndcon_<year>.nc.
!!       "climatology" : lnd_bndcon read from the single file land_bndcon_file (360*iatm records), cycled by the step
!!                   of the year.
!!     In replay and climatology the land is prescribed: the LBM and VECODE are initialised (their restarts are read)
!!     but never stepped; ec_co2la, ec_lbm, ec_lae2co, veget, the land restart files (inland*.dat,
!!     wisolbm_restart*.nc) and the land budgets are skipped. The land fluxes are still computed by ec_fluxes(nld) from
!!     the replayed surface state and the atmosphere. A prescribed land needs a prescribed ocean (ocean_mode replay or
!!     climatology: no runoff or land heat reaches CLIO), ilan = 1 and the standard flag headers. Record needs ilan = 1
!!     and the standard flag headers. With WISO = 1 and land_iso_mode = 'bucket', the isotope species of the stores
!!     are recorded, and a replay needs them in the files.
!!     Level L2 (wiso:0e:0002): a record also holds the land turbulent fluxes computed by ec_fluxes(nld) in each step
!!     (hfluxn, efluxn, evapn of the tile nld, every water species); with land_replay_fluxes = .true. (replay or
!!     climatology only) they overwrite the fluxes computed in the replay, right after ec_fluxes(nld), so that the
!!     atmosphere receives the recorded sensible heat and evaporation from the land whatever its own state. Radiation
!!     is never replayed (it sets the atmospheric heating). With WISO = 1 the isotope species of the evaporation are
!!     replayed too (the record run must have WISO = 1).
!!     Replay of a record run (same restarts, same executable, same ocean boundary conditions) gives a bit-identical
!!     atmosphere; the land restarts and land outputs are not those of the record run (the land is not stepped).
!!
!!     Contract (public entry points):
!!       land_coupling_read_nml(nml_unit) : read landctl from the open global namelist, check the configuration
!!                                          (after ocean_coupling_read_nml).
!!       land_bndcon_update(ist)          : set the land state for atmospheric step ist of the run (0 = initialisation).
!!       land_fluxes_update(ist)          : after ec_fluxes(nld) in step ist >= 1: record or replay of the fluxes.
!!       land_is_prescribed()             : .true. in replay and climatology (callers skip the land models and files).
!!       land_coupling_end_of_day()       : flush the record file; land_coupling_finish(): close the files.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module land_coupling_mod

        use global_constants_mod, only: str_len, ip, dblp=>dp

        implicit none

        private

        public :: land_coupling_read_nml, land_bndcon_update, land_fluxes_update, land_is_prescribed,                &
                  land_coupling_end_of_day, land_coupling_finish

! dmr&clo   Values of land_mode.
        character(len=*), parameter :: LAND_MODE_COUPLED = "coupled"       ! land model stepped, nothing saved
        character(len=*), parameter :: LAND_MODE_RECORD  = "record"        ! land model stepped, lnd_bndcon saved
        character(len=*), parameter :: LAND_MODE_REPLAY  = "replay"        ! land model frozen, recorded lnd_bndcon read
        character(len=*), parameter :: LAND_MODE_CLIM    = "climatology"   ! land model frozen, one year of lnd_bndcon cycled

! dmr&clo   Namelist landctl and derived state.
        character(len=16)      :: land_mode        = LAND_MODE_COUPLED       ! coupled | record | replay | climatology
        character(len=str_len) :: land_bndcon_path = "outputdata/coupler/"   ! directory of the yearly land_bndcon files
        character(len=str_len) :: land_bndcon_file = ""                      ! climatology: the one-year file
        logical                :: land_replay_fluxes = .false.               ! 0e:0002 replay the land turbulent fluxes too
        logical                :: is_record        = .false.
        logical                :: is_replay        = .false.
        logical                :: is_clim          = .false.

        real(dblp), dimension(:,:,:), allocatable :: lnd_bndcon_init   ! record mode: init gather, checked against step 1

        namelist /landctl/ land_mode, land_bndcon_path, land_bndcon_file, land_replay_fluxes

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Namelist reading and configuration checks.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine land_coupling_read_nml(nml_unit)

          use, intrinsic :: iso_fortran_env, only: iostat_end
          use comemic_mod,        only: ilan
          use ocean_coupling_mod, only: ocean_is_prescribed, coupling_std_config

          integer(ip), intent(in) :: nml_unit   !< global namelist file, open

          integer(ip) :: ios

          rewind(nml_unit)                       ! optional groups may come in any order
          read(nml_unit, nml=landctl, iostat=ios)
          if (ios == iostat_end) then
            land_mode = LAND_MODE_COUPLED
          else if (ios /= 0) then
            write(*,*) "land_coupling: error reading namelist group landctl, iostat = ", ios
            stop 1
          endif

          select case (trim(land_mode))
          case (LAND_MODE_COUPLED)
          case (LAND_MODE_RECORD)
            is_record = .true.
          case (LAND_MODE_REPLAY)
            is_replay = .true.
          case (LAND_MODE_CLIM)
            is_clim = .true.
            if (len_trim(land_bndcon_file) == 0) then
              write(*,*) "land_coupling: land_mode = climatology needs land_bndcon_file in namelist group landctl"
              stop 1
            endif
          case default
            write(*,*) "land_coupling: unknown land_mode = ", trim(land_mode), " (coupled | record | replay | climatology)"
            stop 1
          end select

          if (is_record .or. is_replay .or. is_clim) then
            if (.not. coupling_std_config()) then
              write(*,*) "land_coupling: land_mode = ", trim(land_mode), " is only allowed for now with the standard"
              write(*,*) "               choixcomposantes.h / clio_switches.h / BC_switches.h / additional_flags.h"
              stop 1
            endif
            if (ilan /= 1) then
              write(*,*) "land_coupling: land_mode = ", trim(land_mode), " needs ilan = 1 (one land step per atmospheric"
              write(*,*) "               step); ilan = ", ilan
              stop 1
            endif
          endif

          ! D76: a prescribed land sends no runoff and no land heat to the ocean, so the ocean must be prescribed too
          if ((is_replay .or. is_clim) .and. .not. ocean_is_prescribed()) then
            write(*,*) "land_coupling: land_mode = ", trim(land_mode), " needs ocean_mode = replay or climatology"
            write(*,*) "               (namelist group oceanctl)"
            stop 1
          endif

          if (land_replay_fluxes .and. .not. (is_replay .or. is_clim)) then
            write(*,*) "land_coupling: land_replay_fluxes = .true. needs land_mode = replay or climatology"
            stop 1
          endif

          if (is_record) then
            call execute_command_line("mkdir -p "//trim(land_bndcon_path))
          endif

          if (is_clim) then
            write(*,*) "land_coupling: land_mode = ", trim(land_mode), "   land_bndcon_file = ", trim(land_bndcon_file)
          else
            write(*,*) "land_coupling: land_mode = ", trim(land_mode), "   land_bndcon_path = ", trim(land_bndcon_path)
          endif
          if (land_replay_fluxes) write(*,*) "land_coupling: land_replay_fluxes = T (land turbulent fluxes replayed)"

        end subroutine land_coupling_read_nml

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Land surface state for the atmosphere at each atmospheric step (replaces the direct calls to ec_la2co).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine land_bndcon_update(ist)

          use comemic_mod,     only: irunlabel, iatm
          use land_bndcon_mod, only: lnd_bndcon, lnd_bndcon_wiso, land_bndcon_apply, land_bndcon_write,              &
                                     land_bndcon_read, land_bndcon_read_clim
          use landmodel_mod,   only: ec_la2co
#if ( WISO == 1 )
          use comland_mod,     only: lbm_wiso
#endif

          integer(ip), intent(in) :: ist   !< atmospheric step of this run, (day-1)*iatm + step, 0 = initialisation

          integer(ip) :: kstep, nstpyear
          logical     :: want_wiso

          nstpyear = 360_ip*int(iatm,ip)
          ! state at the start of step max(ist,1): the initialisation call and step 1 see the same (restart) land state
          kstep = int(irunlabel,ip)*nstpyear + max(ist-1_ip, 0_ip)

          if (is_replay .or. is_clim) then
            want_wiso = .false.
#if ( WISO == 1 )
            want_wiso = lbm_wiso
#endif
            ! the fluxes of the step are read with the state (same record); applied by land_fluxes_update
            if (is_replay) then
              call land_bndcon_read(kstep, nstpyear, land_bndcon_path, want_wiso, land_replay_fluxes)
            else
              call land_bndcon_read_clim(kstep, nstpyear, land_bndcon_file, want_wiso, land_replay_fluxes)
            endif
            lnd_bndcon_wiso = want_wiso
            call land_bndcon_apply()
          else
            call ec_la2co()                    ! gather, downscaling copy (DOWNSTS), apply
            if (is_record) then
              if (ist == 0) then
                lnd_bndcon_init = lnd_bndcon
              else if (ist == 1) then
                if (any(lnd_bndcon /= lnd_bndcon_init)) then
                  write(*,*) "land_coupling: land state changed between initialisation and step 1;"
                  write(*,*) "               replay cannot reproduce this run. Stopping."
                  stop 1
                endif
                deallocate(lnd_bndcon_init)
              endif
              call land_bndcon_write(kstep, nstpyear, land_bndcon_path)
            endif
          endif

        end subroutine land_bndcon_update

        subroutine land_fluxes_update(ist)

          use comemic_mod,     only: irunlabel, iatm
          use land_bndcon_mod, only: land_bndflx_gather, land_bndflx_write, land_bndflx_apply

          integer(ip), intent(in) :: ist   !< atmospheric step of this run, (day-1)*iatm + step, >= 1

          integer(ip) :: kstep, nstpyear

          nstpyear = 360_ip*int(iatm,ip)
          kstep = int(irunlabel,ip)*nstpyear + max(ist-1_ip, 0_ip)   ! same record as the state of the step

          if (is_record) then
            call land_bndflx_gather()
            call land_bndflx_write(kstep, nstpyear)
          else if (land_replay_fluxes) then
            call land_bndflx_apply()           ! read with the state of this step in land_bndcon_update
          endif

        end subroutine land_fluxes_update

        function land_is_prescribed() result(prescribed)
          logical :: prescribed

          prescribed = is_replay .or. is_clim
        end function land_is_prescribed

        subroutine land_coupling_end_of_day()

          use land_bndcon_mod, only: land_bndcon_sync

          if (is_record) call land_bndcon_sync()

        end subroutine land_coupling_end_of_day

        subroutine land_coupling_finish()

          use land_bndcon_mod, only: land_bndcon_close

          call land_bndcon_close()

        end subroutine land_coupling_finish

      end module land_coupling_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
