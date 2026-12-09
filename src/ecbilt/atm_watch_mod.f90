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
!      MODULE: [atm_watch_mod]
!
!>     @brief Debugging watch of the ECBilt state: daily extremes from a given year, and a dump of the last days when the
!!            state leaves a plausible range or turns non-finite (atmospheric blow-ups, ROADMAP O71).
!
!      DESCRIPTION:
!
!>     Off unless the run directory holds atmwatch.nml with watch_on = .true. (group atmwatch_nml); then, from
!!     iyear >= watch_from_year, at the start of every atmospheric step (ec_ecbilt, after ec_update and the ocean and
!!     sea-ice fluxes, before the physics; land fluxes and the FV substeps are those of the previous step):
!!       - AW_NQ fields (AW_NAME) are copied into two ring buffers: the state at the last step of each of the last
!!         watch_days days, and every step of the last two days;
!!       - their daily minimum and maximum with location, and the largest number of FV substeps of the day, are written
!!         as one line per day to outputdata/globals/atmwatch.txt;
!!       - the state is checked: any non-finite value; temp2g, temp4g, tempsg outside [t_min, t_max]; tsurf outside
!!         [ts_min, ts_max]; wind speed at any level above wind_max; |hflux| or |eflux| above flux_max; FV substeps
!!         at or above nsub_trip. The first failure is reported with its cell, both rings are written to
!!         outputdata/globals/atmwatch_dump.nc (oldest first), and the run stops if watch_stop.
!!     Reads the model state only: the climate is unchanged whether the watch is on or off.
!!     Cells are (i, j) = (latitude index from the south, longitude index from 0 E), as in ec_error.
!
!      REFERENCES: ROADMAP O71 (blow-ups in coupled FV runs), O70 (restarts not bitwise, hence cold-start reruns).
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module atm_watch_mod

        use global_constants_mod, only: ip, dblp=>dp

        implicit none

        private

        public :: atm_watch_step

        integer(ip),      parameter :: AW_NQ   = 20                  !< number of watched fields
        real(dblp),       parameter :: AW_FILL = -9.99e33_dblp       !< tile temperature where the tile is absent
        character(len=8), parameter :: AW_NAME(AW_NQ) = [character(len=8) ::                                           &
             'temp2g', 'temp4g', 'tempsg', 'tsurf', 'ts_ocn', 'ts_sice', 'ts_land', 'hflux', 'eflux', 'wind200',      &
             'wind500', 'wind800', 'geop500', 'moist', 'precip', 'vhforg1', 'vhforg2', 'thforg1', 'thforg2', 'uv10']
        character(len=48), parameter :: AW_LONG(AW_NQ) = [character(len=48) ::                                        &
             'temperature 350 hPa (K)', 'temperature 650 hPa (K)', 'surface air temperature tempsg (K)',              &
             'surface temperature tsurf (K)', 'surface temperature, ocean tile (K)',                                  &
             'surface temperature, sea-ice tile (K)', 'surface temperature, land tile (K)',                           &
             'sensible heat flux hflux (W m-2)', 'latent heat flux eflux (W m-2)', 'wind speed 200 hPa (m s-1)',      &
             'wind speed 500 hPa (m s-1)', 'wind speed 800 hPa (m s-1)', 'geopotential 500 hPa geopg(:,:,2)',         &
             'moisture rmoisg (water)', 'precipitation dyrain+corain+dysnow+cosnow', 'heating vhforg1 (350 hPa)',     &
             'heating vhforg2 (650 hPa)', 'heating thforg1', 'heating thforg2', 'wind speed 10 m uv10 (m s-1)']

! dmr&clo   Settings (namelist atmwatch_nml in atmwatch.nml; the watch is off without the file)
        logical,     save :: watch_on        = .false.               !< switch
        integer(ip), save :: watch_from_year = 1                     !< first year watched (iyear, as in the book)
        integer(ip), save :: watch_days      = 30                    !< days kept in the daily ring
        logical,     save :: watch_stop      = .true.                !< stop the run after the dump
        real(dblp),  save :: t_min           = 170.0_dblp            !< temp2g, temp4g, tempsg range (K)
        real(dblp),  save :: t_max           = 330.0_dblp
        real(dblp),  save :: ts_min          = 150.0_dblp            !< tsurf range (K)
        real(dblp),  save :: ts_max          = 350.0_dblp
        real(dblp),  save :: wind_max        = 150.0_dblp            !< wind speed at the three levels (m s-1)
        real(dblp),  save :: flux_max        = 3000.0_dblp           !< |hflux|, |eflux| (W m-2)
        integer(ip), save :: nsub_trip       = 48                    !< FV substeps (the scheme caps them at 64)

! dmr&clo   State of the watch
        logical,     save :: aw_ready   = .false.                    !< settings read
        logical,     save :: aw_tripped = .false.                    !< dump written
        integer(ip), save :: aw_unit    = -1                         !< atmwatch.txt
        integer(ip), save :: aw_nsr     = 0                          !< size of the step ring (2 days)
        real(dblp),  allocatable, save :: aw_dring(:,:,:,:)          !< (nlat, nlon, AW_NQ, watch_days)
        integer(ip), allocatable, save :: aw_ddate(:,:)              !< (3, watch_days): year, month, day
        real(dblp),  allocatable, save :: aw_sring(:,:,:,:)          !< (nlat, nlon, AW_NQ, aw_nsr)
        integer(ip), allocatable, save :: aw_sdate(:,:)              !< (4, aw_nsr): year, month, day, step of the day
        integer(ip), save :: aw_dlast = 0, aw_dcount = 0             !< last slot, filled slots (daily ring)
        integer(ip), save :: aw_slast = 0, aw_scount = 0             !< idem, step ring
        real(dblp),  save :: aw_xmin(AW_NQ), aw_xmax(AW_NQ)          !< daily extremes
        integer(ip), save :: aw_lmin(2,AW_NQ), aw_lmax(2,AW_NQ)      !< their cells
        integer(ip), save :: aw_nsubday = 0                          !< largest FV substep count of the day
        logical,     save :: aw_newday = .true.                      !< reset the daily extremes at the next step

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Public entry, called once per atmospheric step from ec_ecbilt
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine atm_watch_step(istep)

          use comatm,         only: nlat, nlon
          use comemic_mod,    only: iatm, iyear, imonth, iday
          use atm_fvmois_mod, only: fvm_nsub_last

          integer(ip), intent(in) :: istep                           !< atmospheric step of the run (ec_ecbilt)

          real(dblp)         :: cur(nlat, nlon, AW_NQ)
          integer(ip)        :: istd, cell(2)
          character(len=160) :: reason

          if (.not. aw_ready) call aw_setup
          if (.not. watch_on .or. aw_tripped) return
          if (iyear < watch_from_year) return

          istd = mod(istep - 1, iatm) + 1
          call aw_snap(cur)

          ! every step of the last two days
          aw_slast = mod(aw_slast, aw_nsr) + 1
          aw_scount = min(aw_scount + 1, aw_nsr)
          aw_sring(:,:,:,aw_slast) = cur
          aw_sdate(:,aw_slast) = [int(iyear, ip), int(imonth, ip), int(iday, ip), istd]

          if (aw_newday) then
            aw_xmin = huge(1.0_dblp)
            aw_xmax = -huge(1.0_dblp)
            aw_lmin = 0
            aw_lmax = 0
            aw_nsubday = 0
            aw_newday = .false.
          endif
          call aw_extremes(cur)
          aw_nsubday = max(aw_nsubday, fvm_nsub_last)

          call aw_check(cur, fvm_nsub_last, reason, cell)
          if (len_trim(reason) > 0) then
            call aw_write_day(istd)                                  ! the day so far
            call aw_trip(reason, cell, istd)
            return
          endif

          if (istd == iatm) then                                     ! last step of the day
            call aw_write_day(istd)
            aw_dlast = mod(aw_dlast, watch_days) + 1
            aw_dcount = min(aw_dcount + 1, watch_days)
            aw_dring(:,:,:,aw_dlast) = cur
            aw_ddate(:,aw_dlast) = [int(iyear, ip), int(imonth, ip), int(iday, ip)]
            aw_newday = .true.
          endif

        end subroutine atm_watch_step

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Settings, buffers and the daily file
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine aw_setup

          use comatm,      only: nlat, nlon
          use comemic_mod, only: iatm

          namelist /atmwatch_nml/ watch_on, watch_from_year, watch_days, watch_stop, t_min, t_max, ts_min, ts_max,  &
                                  wind_max, flux_max, nsub_trip

          logical            :: there
          integer(ip)        :: u, ios, k
          character(len=256) :: msg

          aw_ready = .true.
          inquire(file='atmwatch.nml', exist=there)
          if (.not. there) return

          open(newunit=u, file='atmwatch.nml', status='old', action='read')
          read(u, nml=atmwatch_nml, iostat=ios, iomsg=msg)
          close(u)
          if (ios /= 0) then
            write(*,'(a)') ' atm_watch: cannot read atmwatch_nml in atmwatch.nml: '//trim(msg)
            error stop 'atm_watch: bad atmwatch.nml'
          endif
          if (.not. watch_on) return
          if (watch_days < 1) error stop 'atm_watch: watch_days must be >= 1'

          aw_nsr = 2*iatm
          allocate(aw_dring(nlat, nlon, AW_NQ, watch_days), aw_ddate(3, watch_days))
          allocate(aw_sring(nlat, nlon, AW_NQ, aw_nsr), aw_sdate(4, aw_nsr))

          open(newunit=aw_unit, file='outputdata/globals/atmwatch.txt', status='replace', action='write')
          write(aw_unit,'(a)') '# atm_watch (ROADMAP O71): daily min (i j) and max (i j) of each field, i = latitude index' &
                               //' from the south, j = longitude index from 0 E; nsub = largest FV substep count'
          write(aw_unit,'(a,i0,a,i0,a,l1,4(a,f8.2),2(a,f9.2),a,i0)') '# from year ', watch_from_year,               &
               ', ring ', watch_days, ' days, stop ', watch_stop, ', t ', t_min, ' to ', t_max, ', ts ', ts_min,   &
               ' to ', ts_max, ', wind ', wind_max, ', flux ', flux_max, ', nsub ', nsub_trip
          write(aw_unit,'(a)', advance='no') '#  year mo dy st nsub'
          do k = 1, AW_NQ
            write(aw_unit,'(1x,a34)', advance='no') trim(AW_NAME(k))//': min i j, max i j'
          enddo
          write(aw_unit,'(a)') ''
          flush(aw_unit)
          write(*,'(a,i0,a)') ' atm_watch: on from year ', watch_from_year, ', see outputdata/globals/atmwatch.txt'

        end subroutine aw_setup

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   The watched fields
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine aw_snap(cur)

          use comatm,      only: nlat, nlon, iwater
          use comphys,     only: temp2g, temp4g, rmoisg, dyrain, corain, dysnow, cosnow, vhforg1, vhforg2, thforg1,  &
                                 thforg2, uv10
          use comsurf_mod, only: tempsg, tsurf, tsurfn, fractn, hflux, eflux, noc, nse, nld
          use comdyn,      only: utot, vtot, geopg

          real(dblp), intent(out) :: cur(nlat, nlon, AW_NQ)

          integer(ip) :: k, t
          integer(ip), parameter :: TILE(3) = [noc, nse, nld]

          cur(:,:,1) = temp2g
          cur(:,:,2) = temp4g
          cur(:,:,3) = tempsg
          cur(:,:,4) = tsurf
          do k = 1, 3
            t = TILE(k)
            where (fractn(:,:,t) > 0.0_dblp)
              cur(:,:,4+k) = tsurfn(:,:,t)
            elsewhere
              cur(:,:,4+k) = AW_FILL
            endwhere
          enddo
          cur(:,:,8) = hflux
          cur(:,:,9) = eflux
          do k = 1, 3
            cur(:,:,9+k) = sqrt(utot(:,:,k)**2 + vtot(:,:,k)**2)
          enddo
          cur(:,:,13) = geopg(:,:,2)
          cur(:,:,14) = rmoisg(:,:,iwater)
          cur(:,:,15) = dyrain(:,:,iwater) + corain(:,:,iwater) + dysnow(:,:,iwater) + cosnow(:,:,iwater)
          cur(:,:,16) = vhforg1
          cur(:,:,17) = vhforg2
          cur(:,:,18) = thforg1
          cur(:,:,19) = thforg2
          cur(:,:,20) = uv10

        end subroutine aw_snap

        subroutine aw_extremes(cur)

          use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
          use comatm, only: nlat, nlon

          real(dblp), intent(in) :: cur(nlat, nlon, AW_NQ)

          integer(ip) :: i, j, k
          real(dblp)  :: x

          do k = 1, AW_NQ
            do j = 1, nlon
              do i = 1, nlat
                x = cur(i,j,k)
                if (x == AW_FILL .or. .not. ieee_is_finite(x)) cycle
                if (x < aw_xmin(k)) then
                  aw_xmin(k) = x
                  aw_lmin(:,k) = [i, j]
                endif
                if (x > aw_xmax(k)) then
                  aw_xmax(k) = x
                  aw_lmax(:,k) = [i, j]
                endif
              enddo
            enddo
          enddo

        end subroutine aw_extremes

        subroutine aw_check(cur, nsub, reason, cell)

          use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
          use comatm, only: nlat, nlon

          real(dblp),       intent(in)  :: cur(nlat, nlon, AW_NQ)
          integer(ip),      intent(in)  :: nsub                      !< FV substeps of the previous step
          character(len=*), intent(out) :: reason
          integer(ip),      intent(out) :: cell(2)

          integer(ip) :: i, j, k
          real(dblp)  :: x

          reason = ''
          cell = 0
          do k = 1, AW_NQ
            do j = 1, nlon
              do i = 1, nlat
                x = cur(i,j,k)
                if (x == AW_FILL) cycle
                cell = [i, j]
                if (.not. ieee_is_finite(x)) then
                  reason = 'non-finite '//trim(AW_NAME(k))
                else if (k <= 3 .and. (x < t_min .or. x > t_max)) then
                  reason = trim(AW_NAME(k))//' outside [t_min, t_max]'
                else if (k == 4 .and. (x < ts_min .or. x > ts_max)) then
                  reason = 'tsurf outside [ts_min, ts_max]'
                else if ((k == 8 .or. k == 9) .and. abs(x) > flux_max) then
                  reason = '|'//trim(AW_NAME(k))//'| above flux_max'
                else if (k >= 10 .and. k <= 12 .and. x > wind_max) then
                  reason = trim(AW_NAME(k))//' above wind_max'
                endif
                if (len_trim(reason) > 0) then
                  write(reason(len_trim(reason)+1:),'(a,es12.4)') ', value', x
                  return
                endif
              enddo
            enddo
          enddo
          cell = 0
          if (nsub >= nsub_trip) write(reason,'(a,i0,a)') 'FV substeps ', nsub, ' at or above nsub_trip'

        end subroutine aw_check

        subroutine aw_write_day(istd)

          use comemic_mod, only: iyear, imonth, iday

          integer(ip), intent(in) :: istd                            !< step of the day reached

          integer(ip) :: k

          write(aw_unit,'(1x,i6,3i3,i5)', advance='no') iyear, imonth, iday, istd, aw_nsubday
          do k = 1, AW_NQ
            write(aw_unit,'(1x,es11.3,2i3,es11.3,2i3)', advance='no') aw_xmin(k), aw_lmin(:,k), aw_xmax(k), aw_lmax(:,k)
          enddo
          write(aw_unit,'(a)') ''
          flush(aw_unit)

        end subroutine aw_write_day

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Trip: report, dump both rings (oldest first), stop
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine aw_trip(reason, cell, istd)

          use, intrinsic :: iso_fortran_env, only: error_unit
          use comemic_mod, only: iyear, imonth, iday

          character(len=*), intent(in) :: reason
          integer(ip),      intent(in) :: cell(2)
          integer(ip),      intent(in) :: istd

          character(len=256) :: line

          aw_tripped = .true.
          write(line,'(a,i0,a,i0,a,i0,a,i0,a,i0,a,i0,a)') 'atm_watch: TRIPPED year ', iyear, ' month ', imonth, ' day ', &
               iday, ' step ', istd, ' cell (i, j) = (', cell(1), ', ', cell(2), '): '
          line = trim(line)//' '//trim(reason)
          write(aw_unit,'(a)') '# '//trim(line)
          flush(aw_unit)
          write(*,'(a)') ' '//trim(line)
          write(error_unit,'(a)') ' '//trim(line)
          call aw_dump(trim(line))
          if (watch_stop) error stop 'atm_watch: tripped, see outputdata/globals/atmwatch.txt and atmwatch_dump.nc'

        end subroutine aw_trip

        subroutine aw_dump(line)

          use netcdf
          use comatm, only: nlat, nlon, phi

          character(len=*), intent(in) :: line

          integer(ip) :: nc, dlon, dlat, dday, dstp, dd3, dd4, vlon, vlat, vdd, vsd, k, n, slot, j
          integer(ip) :: vd(AW_NQ), vs(AW_NQ)
          real(dblp)  :: lon(nlon), lat(nlat)
          real(dblp)  :: sl(nlon, nlat)

          do j = 1, nlon
            lon(j) = real(j - 1, dblp)*360.0_dblp/real(nlon, dblp)
          enddo
          lat = phi*45.0_dblp/atan(1.0_dblp)

          call aw_nc(nf90_create('outputdata/globals/atmwatch_dump.nc', NF90_CLOBBER, nc))
          call aw_nc(nf90_def_dim(nc, 'lon', nlon, dlon))
          call aw_nc(nf90_def_dim(nc, 'lat', nlat, dlat))
          call aw_nc(nf90_def_dim(nc, 'day', max(aw_dcount, 1_ip), dday))
          call aw_nc(nf90_def_dim(nc, 'step', max(aw_scount, 1_ip), dstp))
          call aw_nc(nf90_def_dim(nc, 'ymd', 3, dd3))
          call aw_nc(nf90_def_dim(nc, 'ymds', 4, dd4))
          call aw_nc(nf90_def_var(nc, 'lon', NF90_DOUBLE, [dlon], vlon))
          call aw_nc(nf90_put_att(nc, vlon, 'units', 'degrees_east'))
          call aw_nc(nf90_def_var(nc, 'lat', NF90_DOUBLE, [dlat], vlat))
          call aw_nc(nf90_put_att(nc, vlat, 'units', 'degrees_north'))
          call aw_nc(nf90_def_var(nc, 'day_date', NF90_INT, [dd3, dday], vdd))
          call aw_nc(nf90_put_att(nc, vdd, 'long_name', 'year, month, day of the daily snapshots (last step of the day)'))
          call aw_nc(nf90_def_var(nc, 'step_date', NF90_INT, [dd4, dstp], vsd))
          call aw_nc(nf90_put_att(nc, vsd, 'long_name', 'year, month, day, step of the day of the step snapshots'))
          do k = 1, AW_NQ
            call aw_nc(nf90_def_var(nc, trim(AW_NAME(k)), NF90_DOUBLE, [dlon, dlat, dday], vd(k)))
            call aw_nc(nf90_put_att(nc, vd(k), 'long_name', trim(AW_LONG(k))//', daily snapshot'))
            call aw_nc(nf90_put_att(nc, vd(k), '_FillValue', AW_FILL))
            call aw_nc(nf90_def_var(nc, trim(AW_NAME(k))//'_s', NF90_DOUBLE, [dlon, dlat, dstp], vs(k)))
            call aw_nc(nf90_put_att(nc, vs(k), 'long_name', trim(AW_LONG(k))//', every step'))
            call aw_nc(nf90_put_att(nc, vs(k), '_FillValue', AW_FILL))
          enddo
          call aw_nc(nf90_put_att(nc, NF90_GLOBAL, 'title', 'atm_watch dump (ROADMAP O71)'))
          call aw_nc(nf90_put_att(nc, NF90_GLOBAL, 'trip', line))
          call aw_nc(nf90_put_att(nc, NF90_GLOBAL, 'note', 'snapshots at the start of the step (ec_ecbilt, before the' &
                     //' physics); oldest first; the step ring includes the tripping step'))
          call aw_nc(nf90_enddef(nc))

          call aw_nc(nf90_put_var(nc, vlon, lon))
          call aw_nc(nf90_put_var(nc, vlat, lat))
          do n = 1, aw_dcount                                        ! daily ring, oldest first
            slot = mod(aw_dlast - aw_dcount + n - 1 + watch_days, watch_days) + 1
            call aw_nc(nf90_put_var(nc, vdd, aw_ddate(:,slot), start=[1, n], count=[3, 1]))
            do k = 1, AW_NQ
              sl = transpose(aw_dring(:,:,k,slot))
              call aw_nc(nf90_put_var(nc, vd(k), sl, start=[1, 1, n], count=[nlon, nlat, 1]))
            enddo
          enddo
          do n = 1, aw_scount                                        ! step ring, oldest first
            slot = mod(aw_slast - aw_scount + n - 1 + aw_nsr, aw_nsr) + 1
            call aw_nc(nf90_put_var(nc, vsd, aw_sdate(:,slot), start=[1, n], count=[4, 1]))
            do k = 1, AW_NQ
              sl = transpose(aw_sring(:,:,k,slot))
              call aw_nc(nf90_put_var(nc, vs(k), sl, start=[1, 1, n], count=[nlon, nlat, 1]))
            enddo
          enddo
          call aw_nc(nf90_close(nc))

        end subroutine aw_dump

        subroutine aw_nc(status)

          use netcdf, only: NF90_NOERR, nf90_strerror

          integer(ip), intent(in) :: status

          if (status /= NF90_NOERR) then
            write(*,'(a)') ' atm_watch: netCDF error in the dump: '//trim(nf90_strerror(status))
            error stop 'atm_watch: netCDF error in the dump'
          endif

        end subroutine aw_nc

      end module atm_watch_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
