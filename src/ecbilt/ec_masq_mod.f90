!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!   Copyright 2008-2026 Didier M. Roche (a.k.a. dmr) | iLOVECLIM / FRATRES coding group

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
!      MODULE: [ec_masq_mod]
!
!>     @brief Ice-sheet mask of ECBilt and the radiation / temperature-profile regions (irn) that follow it.
!
!      DESCRIPTION:
!>     Keeps the atmospheric ice mask (input_icemask: icemask, icemaskalb) up to date and maps it onto the land
!!     region index irn(:,:,2) of comphys. irn selects the LW reference fluxes and Green's functions, the SW tables and
!!     the NCEP reference profiles used by ec_tempprofile (see docs/science/ecbilt-longwave-radiation.md).
!!
!!     Region update (ECBIT-NG radiation workstream, step 1a): the land layer of irn is rebuilt at every call of
!!     update_masq from the base map read in lwrref.dat (saved at the init call of ec_masq), then:
!!       - a NH ice-covered cell (icemask > ICE_THRESHOLD_NH, outside the Tibetan window) becomes REGION_GREENLAND;
!!       - a SH ice-covered cell (icemask > ICE_THRESHOLD_SH, rows 1..LAST_SH_ROW) becomes REGION_ANTARCTICA.
!!     A cell whose ice has gone thus returns to its base region. Before step 1a irn was only ever switched to the
!!     ice regions and never back, and a restart rebuilt it as the union of the base map, the initial ice-mask file
!!     and the current mask. With a fixed ice mask the result is unchanged (bit-identical).
!!     The thresholds are the historical ones; no hysteresis (decision dmr, 19 Dec 2026).
!!
!!     Contract (public entry points):
!!       ec_masq(init)            : init = .true. once, in ec_iatmphys, after irn is read from lwrref.dat: reads the
!!                                  initial ice-mask file and saves the base region map. init = .false.: updates
!!                                  icemask from the ice-sheet coupling / palaeo forcing. Both then call update_masq.
!!       update_masq()            : icemaskalb, ocean filtering of icemask, rebuild of irn(:,:,2), icemasku output.
!!       load_topo_masq(init)     : (F_PALAEO == 1) prescribed mask and orography from the cycle files.
!!       load_topo_masq_hr(init)  : (F_PALAEO == 3) prescribed high-resolution ice-sheet forcing.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module ec_masq_mod

        use global_constants_mod, only: dblp=>dp, ip
        use comatm,               only: nlat, nlon
        use input_icemask,        only: icemask

        implicit none

        private

        public :: ec_masq, update_masq
#if ( F_PALAEO == 1 )
        public :: load_topo_masq
#endif
#if ( F_PALAEO == 3 )
        public :: load_topo_masq_hr
#endif

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! clo   Module constants
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

! clo   Region indices of irn (see comphys) set on ice-covered land cells.
        integer(ip), parameter :: REGION_GREENLAND  = 27   ! NH ice sheets take the Greenland reference
        integer(ip), parameter :: REGION_ANTARCTICA = 23   ! SH ice sheets take the Antarctic reference

! clo   Ice-mask thresholds. Same kind as icemask so that the comparisons are those of the historical code.
        real(kind=kind(icemask)), parameter :: ICE_THRESHOLD_NH   = 0.9    ! NH cell is ice covered above this
        real(kind=kind(icemask)), parameter :: ICE_THRESHOLD_SH   = 0.1    ! SH cell is ice covered above this
        real(kind=kind(icemask)), parameter :: OCEAN_FRACTION_MAX = 0.99   ! above this ocean fraction: no ice mask

! clo   Grid windows (latitude row i, longitude column j of the T21 grid).
        integer(ip), parameter :: LAST_SH_ROW    = 6    ! rows 1..6 (south of ~58S) use the Antarctic rule
        integer(ip), parameter :: TIBET_ROW_MIN  = 19   ! Tibetan Plateau window, rows 19..24 ...
        integer(ip), parameter :: TIBET_ROW_MAX  = 24
        integer(ip), parameter :: TIBET_COL_MIN  = 11   ! ... columns 11..23: never switched to REGION_GREENLAND
        integer(ip), parameter :: TIBET_COL_MAX  = 23

! clo   Region map read from lwrref.dat (present-day orography regions), saved at the init call of ec_masq.
        integer(ip), dimension(nlat,nlon,2) :: irn_base
        logical                             :: irn_base_saved = .false.

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   ec_masq: update of the ice-sheet mask in ECBilt
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine ec_masq(init)

          use comphys, only: irn

#if ( DOWNSCALING == 2 || ISM >= 2 )
          use output_ecbilt                                   ! external: no only list available
#endif
#if ( DOWNSCALING == 2 )
          use input_subgrid2L, only: nbpointssg
#endif
#if ( ISM >= 2 )
          use input_flagsgris, only: nord_GRIS, sud_GRIS      ! , masqueECB
#endif
#if ( F_PALAEO == 1 )
          use output_ecbilt,   only: masqueECB, where_update
#endif
#if ( NC_IMSK >= 1 )
          use ncio,            only: nc_read
#endif
#if ( NC_IMSK == 2 )
          use update_clio_bathy_tools, only: la_date
#endif

          logical, intent(in)                :: init          ! .true. at the initialisation call only

          real(kind=4), dimension(nlat,nlon) :: localmasq     ! initial ice mask as read from file
#if ( NC_IMSK >= 1 )
          real(kind=4), dimension(nlon,nlat) :: localmasqT    ! same, (lon,lat) order of the netCDF file
#endif
#if ( NC_IMSK == 2 )
          character(len=30)                  :: name_file
          character(len=5)                   :: charI
#endif

          integer(ip)                        :: i, j

          if (init) then

            ! clo   Save the region map of lwrref.dat before any ice-sheet region is applied.
            irn_base       = irn
            irn_base_saved = .true.

            ! dmr   Initial ice mask
#if ( NC_IMSK == 1 )
            call nc_read("inputdata/icemask.nc", "icemask", localmasqT)
            localmasq = transpose(localmasqT)
#elif ( NC_IMSK == 2 )
            write(charI,'(I5.5)') la_date
            name_file = 'inputdata/icemask_'//trim(charI)//'k.nc'
            call nc_read(name_file, "icemask", localmasqT)
            localmasq = transpose(localmasqT)
#else
            open(251, convert='BIG_ENDIAN', file='inputdata/icemask.dat', &
                 form='unformatted', access='direct',                     &
                 recl=nlat*nlon*kind(localmasq(1,1)))
            read(251, rec=1) ((localmasq(i,j), j=1,64), i=1,32)
            close(251)
#endif

            icemask = localmasq

          else

#if ( DOWNSCALING == 2 )
            ! afq   Update icemask over the sub-grid points only
            where ((nbpointssg(:,:) .gt. 0) .and. (masqueECB(:,:) .gt. 0.3))
              icemask(:,:) = 1.0
            elsewhere ((nbpointssg(:,:) .gt. 0) .and. (masqueECB(:,:) .le. 0.3))
              icemask(:,:) = 0.0
            endwhere
#endif

#if ( ISM >= 2 )
            ! dmr   Ice mask from the ice-sheet model, per hemisphere where GRISLI runs
            if (nord_GRIS .gt. 1) then
              where (masqueECB(16:32,:) .gt. 0.3)
                icemask(16:32,:) = 1.0
              elsewhere
                icemask(16:32,:) = 0.0
              endwhere
            endif

            if (sud_GRIS .gt. 1) then
              where (masqueECB(1:15,:) .gt. 0.3)
                icemask(1:15,:) = 1.0
              elsewhere
                icemask(1:15,:) = 0.0
              endwhere
            endif

            write(*,*) "Icemask updated"
#endif

#if ( F_PALAEO == 1 )
            ! dmr   Prescribed palaeo mask in the updated region
            where (where_update .eq. 1)
              icemask = masqueECB
            endwhere
#endif

          endif

          call update_masq

        end subroutine ec_masq

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   update_masq: ocean filtering of the ice mask and rebuild of the land regions irn(:,:,2)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine update_masq

          use comphys,       only: irn
          use comemic_mod,   only: fracto
          use input_icemask, only: icemaskalb

          integer(ip)                        :: i, j
          real(kind=4), dimension(nlon,nlat) :: outdata       ! icemask in (lon,lat) order for the GrADS output

          if (.not. irn_base_saved) then
            write(*,*) "update_masq: called before ec_masq(.true.), irn base map not saved. Stop."
            stop 1
          endif

          ! dmr   lgmv9.1: icemaskalb keeps the unfiltered mask (snow albedo of ice sheets over ocean, afq)
          icemaskalb(:,:) = icemask(:,:)

          ! clo   Step 1a: restart from the base map, so that a cell without ice returns to its base region
          irn(:,:,2) = irn_base(:,:,2)

          do j = 1, nlon
            do i = 1, nlat
              ! dmr   No ice mask on an ocean cell
              if (fracto(i,j) .gt. OCEAN_FRACTION_MAX) icemask(i,j) = 0.0
              if ((icemask(i,j) .gt. ICE_THRESHOLD_NH) .and. (i .gt. LAST_SH_ROW)) then
                if ((j .ge. TIBET_COL_MIN .and. j .le. TIBET_COL_MAX) .and. &
                    (i .ge. TIBET_ROW_MIN .and. i .le. TIBET_ROW_MAX)) then
                  ! dmr   Tibetan Plateau: left in its base region (might cause trouble)
                else
                  irn(i,j,2) = REGION_GREENLAND
                endif
              else if ((icemask(i,j) .gt. ICE_THRESHOLD_SH) .and. (i .le. LAST_SH_ROW)) then
                irn(i,j,2) = REGION_ANTARCTICA
              endif
            enddo
          enddo

          ! dmr   Diagnostic output of the filtered ice mask (GrADS)
          open(777, file='outputdata/atmos/icemasku.ctl')
          write(777,fmt="('dset   ^icemasku.dat')")
          write(777,fmt="('options big_endian')")
          write(777,fmt="('undef ',1p,e12.4)") -1.0e20
          write(777,fmt="('title ECBILT orography')")
          write(777,fmt="('xdef ',i3,' linear ',2f7.3)") 64, 0.00, 5.625
          write(777,fmt="('ydef ',i3,' levels')")        32
          write(777,fmt="(' -85.7606 -80.2688 -74.7445 -69.2130 -63.6786')")
          write(777,fmt="(' -58.1430 -52.6065 -47.0696 -41.5325 -35.9951')")
          write(777,fmt="(' -30.4576 -24.9199 -19.3822 -13.8445 -8.30670')")
          write(777,fmt="(' -2.76890 2.76890 8.30670 13.8445 19.3822')")
          write(777,fmt="('  24.9199 30.4576 35.9951 41.5325 47.0696')")
          write(777,fmt="('  52.6065 58.1430 63.6786 69.2130 74.7445')")
          write(777,fmt="('  80.2688 85.7606')")
          write(777,fmt="('zdef ',i3,' linear ',2f7.2)") 1, 0.00, 1.00
          write(777,fmt="('tdef ',i4,' linear 1jan0001  1YR')") 1
          write(777,fmt="('vars 1')")
          write(777,fmt="('masq       1  99 orography ECBILT')")
          write(777,fmt="('endvars')")
          close(777)

          do i = 1, nlon
            do j = 1, nlat
              outdata(i,j) = icemask(j,i)
            enddo
          enddo

          open(777, convert='BIG_ENDIAN',                   &
               file='outputdata/atmos/icemasku.dat',        &
               form='unformatted', access='direct',         &
               recl=size(outdata)*kind(outdata(1,1)))
          write(777, rec=1) outdata
          close(777)

        end subroutine update_masq

#if ( F_PALAEO == 1 )
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&fl   load_topo_masq: prescribed ice mask and orography from the cycle files (F_PALAEO == 1)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine load_topo_masq(init)

          use output_ecbilt,    only: masqueECB, masq_trans, where_update, &
                                      topoECB, topo_trans, topoECB_ti, time_max
          use comdyn,           only: rmount
          use palaeo_timer_mod, only: indx_masq, indx_topo

          logical, intent(in)                :: init               ! .true.: read the cycle files

          integer(ip), parameter             :: lim_sud_sico_ECB = 20     ! southernmost row of the prescribed region
          integer(ip), parameter             :: update_time      = 250
          integer(ip), parameter             :: indx_first       = 2601
          integer(ip), parameter             :: irunlabel_ref    = 3000

          integer(ip)                        :: indx, ios, t, i, j
          real(kind=4)                       :: dummy                 ! time stamp of a record, not used
          real(kind=4), dimension(nlon,nlat) :: outdata               ! masqueECB in (lon,lat) order for the GrADS output

          character(len=22)                  :: filin

          if (init) then

            ! dmr   Read masks
            filin = "masks-cycles.txt"
            open(2013, file=filin, iostat=ios)
            do t = 1, time_max
              read(2013,'(F8.0)') dummy
              do i = nlat, lim_sud_sico_ECB, -1
                read(2013,'(64I1)') (masq_trans(i,j,t), j=1,nlon)
              enddo
            enddo
            close(2013)

            ! dmr   Read orographies
            filin = "orography-cycles.txt"
            open(2013, file=filin, iostat=ios)
            do t = 1, time_max
              read(2013,'(F8.0)') dummy
              do i = nlat, lim_sud_sico_ECB, -1
                read(2013,'(64F8.0)') (topo_trans(i,j,t), j=1,nlon)
              enddo
            enddo
            close(2013)

            ! dmr   Build the where array
            where_update(lim_sud_sico_ECB:nlat,:) = 1
            where_update(1:lim_sud_sico_ECB,:)    = 0

            ! dmr   Save initial topography
            topoECB_ti = rmount

          endif

          ! dmr   Retrieve indx from the global palaeo timer
          indx = indx_masq

          ! dmr   Update topo / mask fields
          where ((masq_trans(:,:,indx) .eq. 0) .and. &
                 (where_update(:,:) .eq. 1))
            masqueECB(:,:) = 1.0_dblp
          elsewhere
            masqueECB(:,:) = 0.0_dblp
          endwhere

          ! fl   indx changed to indx_topo
          topoECB(:,:) = topoECB_ti(:,:) + topo_trans(:,:,indx_topo)

          ! dmr   Diagnostic output of the prescribed ice mask (GrADS)
          open(777, file='outputdata/atmos/icemaski.ctl')
          write(777,fmt="('dset   ^icemaski.dat')")
          write(777,fmt="('options big_endian')")
          write(777,fmt="('undef ',1p,e12.4)") -1.0e20
          write(777,fmt="('title ECBILT orography')")
          write(777,fmt="('xdef ',i3,' linear ',2f7.3)") 64, 0.00, 5.625
          write(777,fmt="('ydef ',i3,' levels')")        32
          write(777,fmt="(' -85.7606 -80.2688 -74.7445 -69.2130 -63.6786')")
          write(777,fmt="(' -58.1430 -52.6065 -47.0696 -41.5325 -35.9951')")
          write(777,fmt="(' -30.4576 -24.9199 -19.3822 -13.8445 -8.30670')")
          write(777,fmt="(' -2.76890 2.76890 8.30670 13.8445 19.3822')")
          write(777,fmt="('  24.9199 30.4576 35.9951 41.5325 47.0696')")
          write(777,fmt="('  52.6065 58.1430 63.6786 69.2130 74.7445')")
          write(777,fmt="('  80.2688 85.7606')")
          write(777,fmt="('zdef ',i3,' linear ',2f7.2)") 1, 0.00, 1.00
          write(777,fmt="('tdef ',i4,' linear 1jan0001  1YR')") 1
          write(777,fmt="('vars 1')")
          write(777,fmt="('masq       1  99 orography ECBILT')")
          write(777,fmt="('endvars')")
          close(777)

          do i = 1, nlon
            do j = 1, nlat
              outdata(i,j) = masqueECB(j,i)
            enddo
          enddo

          open(777, convert='BIG_ENDIAN',                   &
               file='outputdata/atmos/icemaski.dat',        &
               form='unformatted', access='direct',         &
               recl=size(outdata)*kind(outdata(1,1)))
          write(777, rec=1) outdata
          close(777)

        end subroutine load_topo_masq
#endif

#if ( F_PALAEO == 3 )
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   load_topo_masq_hr: prescribed high-resolution ice-sheet forcing (F_PALAEO == 3)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine load_topo_masq_hr(init)

          use input_subgrid2L, only: forcedISM, forcedMSK
#if ( F_PALAEO_FWF == 1 )
          use input_subgrid2L, only: forcedTHI
#endif
          use output_ecbilt,   only: topoECB
          use comdyn,          only: rmount
          use ncio,            only: nc_read

          logical, intent(in) :: init                  ! .true.: read the forcing file

          character(len=26)   :: filin

          if (init) then
            filin = "Gano_40k-0k_hemin40.nc"
            call nc_read(filin, "sur", forcedISM(:,:,:))
            call nc_read(filin, "msk", forcedMSK(:,:,:))
#if ( F_PALAEO_FWF == 1 )
            call nc_read(filin, "thi", forcedTHI(:,:,:))
#endif
            ! dmr   As for F_PALAEO == 1, initialise topoECB
            topoECB = rmount
          endif

        end subroutine load_topo_masq_hr
#endif

      end module ec_masq_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
