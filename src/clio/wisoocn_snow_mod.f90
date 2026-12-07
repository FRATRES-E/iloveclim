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
!      MODULE: [wisoocn_snow_mod]
!
!>     @brief Water isotopes of the snow on CLIO's sea ice (WISOOCN = 1): state, transport helpers, check
!!            (wiso:3b:0018, step S1 of the snow-on-ice isotope store).
!
!      DESCRIPTION:
!
!>     State: the ratio of each species in the snow on sea ice, ws_r(i,j,n), n = r16, r17, r18, r2h (n = ns - io_wiso0),
!!     with the second-order moments of the species amounts for the Prather advection (ws_mx, ws_my, ws_mxx, ws_myy,
!!     ws_mxy), kept from step to step as the snow's own moments (moment_mod).
!!     Transport (icdadv): the species amounts s0w = ws_r * s0n go through the same operators as the snow volume s0n:
!!     the same advx/advy pairs (the area sm is reset at each pair, so every field sees the same sm), the same
!!     diffusion operator (diffus with the number of iterations that the snow used: ws_dif_nfix; each iteration is
!!     linear), the same clips at zero; afterwards ws_r = s0w/s0n where there is snow. All these are of degree one in
!!     the field, so a uniform ratio stays uniform to rounding and the transport changes no ratio by itself.
!!     Thermodynamics (wiso:3b:0019, S2): on the points of fontbc (gathered in thersf as wsrb, with the snowfall ratio
!!     wsnb = wo_hnplbq/hnplbq), the snowfall is mixed into the snow (accumulation, then every loss at the mixed ratio:
!!     surface melt, total ablation, white ice, lateral ablation, all returned to the ocean through dmnbq); thersf then
!!     gives the ocean the returned snow (dmnbq) at the snow ratio. The clip of thin snow and section 4.1 (snow to ice)
!!     leave at the snow ratio (no ratio change; 4.1 does not occur in the S0 run). Sublimation and condensation of the
!!     snow (zero in the S0 configuration) do not change the ratio.
!!     Start (wisoocn_init, ws_start): from the ocean isotope restart when it holds the snow state (wiso:3b:0020, S3:
!!     variables snow_ratio, snow_mx, snow_my, snow_mxx, snow_myy, snow_mxy (i, j, tracer) and, to report the pairing
!!     with the CLIO restart, snow_thickness (i, j) = hnbq); otherwise (cold start, or a restart written before
!!     3b:0020) ws_r = the ocean surface ratio of the cell, moments = ratio * the snow's moments.
!!     Restart: ws_restart_write(fname) adds these variables to the ocean isotope restart (wisoocn_restart_write).
!!     Check: outputdata/globals/wisoocn_snowcheck.txt, yearly, per species, snow-mass weighted mean, minimum and maximum
!!     of R - 1 (permil) over the cells with snow, and the snow mass.
!
!      REFERENCES: ROADMAP 3b, snow-on-ice isotope store (S0 run, 4 Dec 2026; S1 to S3), D73.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_snow_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: ip, dblp=>dp
        use para0_mod,            only: imax, jmax, ns_wiso

        implicit none

        private

        public :: ws_start, ws_check, ws_restart_write
        public :: ws_r, ws_mx, ws_my, ws_mxx, ws_myy, ws_mxy, ws_dif_nfix, ws_dif_nlast
        public :: wsrb, wsnb

        real(dblp), dimension(imax, jmax, ns_wiso), save :: ws_r   = 1.0_dblp   !< ratio of the snow on sea ice
        real(dblp), dimension(imax, jmax, ns_wiso), save :: ws_mx  = 0.0_dblp, ws_my  = 0.0_dblp,                     &
                                                            ws_mxx = 0.0_dblp, ws_myy = 0.0_dblp, ws_mxy = 0.0_dblp
        real(dblp), dimension(imax*jmax, ns_wiso), save :: wsrb = 1.0_dblp       !< ws_r on the points of fontbc
        real(dblp), dimension(imax*jmax, ns_wiso), save :: wsnb = 1.0_dblp       !< snowfall ratio, same points
        integer(ip), save :: ws_dif_nfix  = 0      !< > 0: diffus does exactly this number of iterations
        integer(ip), save :: ws_dif_nlast = 0      !< iterations of the last diffus call

        character(len=*), parameter :: CHECK_FILE = 'outputdata/globals/wisoocn_snowcheck.txt'

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Start: the snow at the ocean surface ratio of its cell, moments in proportion to the snow's
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine ws_start(iyear, fname)

          use bloc0_mod,  only: scal, ks2
          use para0_mod,  only: io_wiso0
          use moment_mod, only: sxn, syn, sxxn, syyn, sxyn

          integer(ip),      intent(in) :: iyear
          character(len=*), intent(in) :: fname     !< ocean isotope restart read, or '' (cold start)
          integer(ip) :: n

          if (len_trim(fname) > 0) then
            if (ws_read(fname)) then
              call check_write(iyear, 'start', .true.)
              return
            endif
          endif
          do n = 1, ns_wiso
            ws_r(:,:,n)   = scal(:,:,ks2,io_wiso0+n)
            ws_mx(:,:,n)  = ws_r(:,:,n)*sxn(:,:)
            ws_my(:,:,n)  = ws_r(:,:,n)*syn(:,:)
            ws_mxx(:,:,n) = ws_r(:,:,n)*sxxn(:,:)
            ws_myy(:,:,n) = ws_r(:,:,n)*syyn(:,:)
            ws_mxy(:,:,n) = ws_r(:,:,n)*sxyn(:,:)
          enddo
          write(*,*) "wisoocn_init: snow on sea ice at the ocean surface ratio of its cell (S1, wiso:3b:0018)"
          call check_write(iyear, 'start', .true.)

        end subroutine ws_start

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Restart (wiso:3b:0020, S3): in the ocean isotope restart, which wisoocn_restart_write has created
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine ws_restart_write(fname)

          use ncio,    only: nc_write
          use ice_mod, only: hnbq

          character(len=*), intent(in) :: fname

          call nc_write(fname, 'snow_thickness', hnbq, dim1 = 'i', dim2 = 'j',                                        &
                        long_name = 'snow thickness on sea ice hnbq of the CLIO state (pairing check with res*.om)')
          call nc_write(fname, 'snow_ratio', ws_r, dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'isotope ratios of the snow on sea ice')
          call nc_write(fname, 'snow_mx',  ws_mx,  dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'moment x of the species amounts of the snow on sea ice (Prather)')
          call nc_write(fname, 'snow_my',  ws_my,  dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'moment y of the species amounts of the snow on sea ice (Prather)')
          call nc_write(fname, 'snow_mxx', ws_mxx, dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'moment xx of the species amounts of the snow on sea ice (Prather)')
          call nc_write(fname, 'snow_myy', ws_myy, dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'moment yy of the species amounts of the snow on sea ice (Prather)')
          call nc_write(fname, 'snow_mxy', ws_mxy, dim1 = 'i', dim2 = 'j', dim3 = 'tracer',                           &
                        long_name = 'moment xy of the species amounts of the snow on sea ice (Prather)')

        end subroutine ws_restart_write

        logical function ws_read(fname)       !< .false.: the file holds no snow state (restart written before 3b:0020)

          use netcdf,  only: nf90_open, nf90_close, nf90_inq_varid, nf90_nowrite, nf90_noerr
          use ncio,    only: nc_read
          use ice_mod, only: hnbq

          character(len=*), intent(in) :: fname

          character(len=14), parameter :: VNAME(7) = ['snow_ratio    ', 'snow_mx       ', 'snow_my       ',            &
                                                      'snow_mxx      ', 'snow_myy      ', 'snow_mxy      ',            &
                                                      'snow_thickness']
          real(dblp)  :: hn(imax, jmax)
          integer     :: ncid, varid, n
          logical     :: found

          found = nf90_open(fname, nf90_nowrite, ncid) == nf90_noerr
          if (found) then
            do n = 1, size(VNAME)
              found = found .and. nf90_inq_varid(ncid, trim(VNAME(n)), varid) == nf90_noerr
            enddo
            n = nf90_close(ncid)
          endif
          ws_read = found
          if (.not. found) then
            write(*,*) "wisoocn_init: ", trim(fname), " holds no snow-on-ice isotope state (written before",          &
                       " wiso:3b:0020): snow at the ocean surface ratio of its cell"
            return
          endif

          call nc_read(fname, 'snow_ratio', ws_r)
          call nc_read(fname, 'snow_mx',    ws_mx)
          call nc_read(fname, 'snow_my',    ws_my)
          call nc_read(fname, 'snow_mxx',   ws_mxx)
          call nc_read(fname, 'snow_myy',   ws_myy)
          call nc_read(fname, 'snow_mxy',   ws_mxy)
          call nc_read(fname, 'snow_thickness', hn)
          if (all(hn == hnbq)) then
            write(*,*) "wisoocn_init: snow-on-ice isotope state read, paired with the CLIO restart (exact restart)"
          else
            write(*,*) "wisoocn_init: snow-on-ice isotope state read, SNOW THICKNESS DIFFERS from the CLIO",          &
                       " restart: ratios and moments of the file used as they are"
          endif

        end function ws_read

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Yearly check
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine ws_check(iyear)

          integer(ip), intent(in) :: iyear

          call check_write(iyear, 'year', .false.)

        end subroutine ws_check

        subroutine check_write(iyear, tag, first)

          use bloc0_mod,  only: tms, is1, is2, js1, js2, ks2
          use ice_mod,    only: hnbq, albq, rhon
          use dynami_mod, only: area

          integer(ip),      intent(in) :: iyear
          character(len=*), intent(in) :: tag
          logical,          intent(in) :: first

          real(dblp)  :: m, w, dev, s(ns_wiso), dmin(ns_wiso), dmax(ns_wiso)
          integer(ip) :: i, j, n, unit

          m    = 0.0_dblp
          s    = 0.0_dblp
          dmin =  huge(1.0_dblp)
          dmax = -huge(1.0_dblp)
          do j = js1, js2
            do i = is1(j), is2(j)
              w = (1.0_dblp - albq(i,j))*hnbq(i,j)*rhon*area(i,j)*tms(i,j,ks2)
              if (w <= 0.0_dblp) cycle
              m = m + w
              do n = 1, ns_wiso
                dev     = ws_r(i,j,n) - 1.0_dblp
                s(n)    = s(n) + w*dev
                dmin(n) = min(dmin(n), dev)
                dmax(n) = max(dmax(n), dev)
              enddo
            enddo
          enddo
          if (m > 0.0_dblp) then
            s = s/m
          else
            dmin = 0.0_dblp
            dmax = 0.0_dblp
          endif

          if (first) then
            open(newunit = unit, file = CHECK_FILE, status = 'replace', action = 'write')
            write(unit, '(a)') '# wiso:3b:0018 snow on sea ice, R - 1 in permil over the cells with snow (snow-mass'//  &
                               ' weighted mean, min, max) for r16 r17 r18 r2h, then the snow mass (kg)'
          else
            open(newunit = unit, file = CHECK_FILE, status = 'old', position = 'append', action = 'write')
          endif
          write(unit, '(i8,1x,a5,12es24.15,es16.7)') iyear, tag, (1.0e3_dblp*s(n), 1.0e3_dblp*dmin(n),                 &
                                                    1.0e3_dblp*dmax(n), n = 1, ns_wiso), m
          close(unit)

        end subroutine check_write

#endif

      end module wisoocn_snow_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
