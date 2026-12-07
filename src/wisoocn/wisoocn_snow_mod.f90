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
!!     Budget (wiso:3b:0021, S4; always with WISOOCN = 1, as the ocean budget): content N = sum (R - 1) m / rho0 over the
!!     CLIO cells, m = (1 - albq) hnbq rhon aire (the snow mass converted to a volume with rho0, as CLIO takes the snow
!!     from the ocean and gives it back, so that N and the ocean budget add up). Marks in the step (wsb_mark) split dN:
!!     ADV (icdadv), CLIP (thin snow, thersf section 3), P4 (thersf section 4: 4.1 snow into ice, 4.2/4.3 volume
!!     conserving), THM (fontbc), OTH (the rest of the step); dN = OTH + ADV + CLIP + P4 + THM by construction. Fluxes
!!     from the thersf expressions of the ocean's SN (wsb_flux): ACC (captured snowfall, at its ratio) and RET (dmnbq, at
!!     the snow ratio), so ACC + RET = -SN of wisoocn_budget; DEF = THM - ACC - RET (the mixing in fontbc, and any
!!     mismatch between the snow the ocean gives and the snow fontbc receives); WDEF the same for the water (mm).
!!     Monthly (30 CLIO steps), outputdata/globals/wisoocn_snowbud_<s>.txt, permil * mm (water: mm) over the Earth;
!!     since wiso:3b:0023 (O69) written as mass, mm of water at 1000 kg/m3 (times rho0/1000), as the ocean budget.
!!     Check: outputdata/globals/wisoocn_snowcheck.txt, yearly, per species, snow-mass weighted mean, minimum and maximum
!!     of R - 1 (permil) over the cells with snow, and the snow mass.
!
!      REFERENCES: ROADMAP 3b, snow-on-ice isotope store (S0 run, 4 Dec 2026; S1 to S3), D73.
!
!      LOCATION: src/wisoocn, component wisoocn (activated_by WISOOCN), moved from src/clio in wiso:3b:0024.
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
        public :: wsb_mark, wsb_flux, wsb_end_step
        public :: WM_OTH, WM_ADV, WM_CLIP, WM_P4, WM_THM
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

        ! budget (wiso:3b:0021, S4)
        integer(ip), parameter :: WM_OTH = 1, WM_ADV = 2, WM_CLIP = 3, WM_P4 = 4, WM_THM = 5, NWM = 5
        integer(ip), parameter :: NSTEP_OUT = 30
        character(len=3), parameter :: SNAME(4) = ['r16', 'r17', 'r18', 'r2h']
        real(dblp),  save :: wb_t(NWM, ns_wiso) = 0.0_dblp   !< content changes by stage over the month (1e12 m3)
        real(dblp),  save :: wb_f(2, ns_wiso)   = 0.0_dblp   !< ACC, RET over the month (1e12 m3)
        real(dblp),  save :: wb_w(3)            = 0.0_dblp   !< water: THM, ACC, RET over the month (1e12 m3)
        real(dblp),  save :: wb_last(ns_wiso)   = 0.0_dblp, wb_month(ns_wiso) = 0.0_dblp, wb_mlast = 0.0_dblp
        integer(ip), save :: wb_nstep = 0
        integer(ip), save :: wb_units(ns_wiso)  = 0
        logical,     save :: wb_started = .false., wb_opened = .false.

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
              call wsb_start()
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
          call wsb_start()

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

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Budget (wiso:3b:0021, S4)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wsb_content(c, cw)       !< isotope content (species minus water) and water of the snow, 1e12 m3

          use bloc0_mod, only: tms, is1, is2, js1, js2, ks2
          use bloc_mod,  only: aire
          use const_mod, only: rho0
          use ice_mod,   only: hnbq, albq, rhon

          real(dblp), intent(out) :: c(ns_wiso), cw

          real(dblp)  :: m
          integer(ip) :: i, j, n

          c  = 0.0_dblp
          cw = 0.0_dblp
          do j = js1, js2
            do i = is1(j), is2(j)
              m  = (1.0_dblp - albq(i,j))*hnbq(i,j)*rhon*aire(i,j)*tms(i,j,ks2)/rho0
              cw = cw + m
              do n = 1, ns_wiso
                c(n) = c(n) + (ws_r(i,j,n) - 1.0_dblp)*m
              enddo
            enddo
          enddo

        end subroutine wsb_content

        subroutine wsb_start()

          call wsb_content(wb_month, wb_mlast)
          wb_last    = wb_month
          wb_t       = 0.0_dblp
          wb_f       = 0.0_dblp
          wb_w       = 0.0_dblp
          wb_nstep   = 0
          wb_started = .true.

        end subroutine wsb_start

        subroutine wsb_mark(k)              !< the change of content since the last mark goes to stage k

          integer(ip), intent(in) :: k

          real(dblp) :: c(ns_wiso), cw

          if (.not. wb_started) return
          call wsb_content(c, cw)
          wb_t(k,:) = wb_t(k,:) + (c - wb_last)
          if (k == WM_THM) wb_w(1) = wb_w(1) + (cw - wb_mlast)
          wb_last  = c
          wb_mlast = cw

        end subroutine wsb_mark

        subroutine wsb_flux(i, j, n, acc, ret, wacc, wret)  !< per cell, kg m-2 of the step (thersf, as the ocean's SN)

          use bloc0_mod, only: tms, ks2
          use bloc_mod,  only: aire
          use const_mod, only: rho0

          integer(ip), intent(in) :: i, j, n
          real(dblp),  intent(in) :: acc, ret, wacc, wret

          real(dblp) :: a

          a = aire(i,j)*tms(i,j,ks2)/rho0
          wb_f(1,n) = wb_f(1,n) + acc*a
          wb_f(2,n) = wb_f(2,n) + ret*a
          if (n == 1) then
            wb_w(2) = wb_w(2) + wacc*a
            wb_w(3) = wb_w(3) + wret*a
          endif

        end subroutine wsb_flux

        subroutine wsb_end_step()

          use bloc0_mod, only: tpstot
          use const_mod, only: pi, rterre, rho0

          real(dblp)  :: f, def
          integer(ip) :: n, iy, im

          if (.not. wb_started) return
          call wsb_mark(WM_OTH)
          wb_nstep = wb_nstep + 1
          if (wb_nstep < NSTEP_OUT) return

          f  = 1.0e12_dblp/(4.0_dblp*pi*rterre**2)*1.0e3_dblp*1.0e3_dblp      ! 1e12 m3 -> permil * mm (Earth)
          f  = f*rho0/1.0e3_dblp                  ! dmr&clo wiso:3b:0023 rho0-volumes -> mass (mm at 1000 kg/m3)
          iy = 1 + int(tpstot/(360.0_dblp*86400.0_dblp) - 1.0e-6_dblp)
          im = 1 + mod(int(tpstot/(30.0_dblp*86400.0_dblp) - 1.0e-6_dblp), 12)
          do n = 1, ns_wiso
            if (.not. wb_opened) then
              open(newunit = wb_units(n), file = 'outputdata/globals/wisoocn_snowbud_'//SNAME(n)//'.txt',              &
                   status = 'replace', action = 'write')
              write(wb_units(n), '(a)') '# wiso:3b:0021 isotope budget of the snow on sea ice, tracer '//SNAME(n)//     &
                                        ': species minus water, permil * mm over the Earth (snow mass, mm of water at'// &
                                        ' 1000 kg/m3, wiso:3b:0023), per 30 CLIO steps'
              write(wb_units(n), '(a)') '# N = sum (R - 1) m; dN over the month = OTH + ADV (icdadv) + CLIP (thin snow)'// &
                                        ' + P4 (thersf section 4) + THM (fontbc); ACC captured snowfall, RET returned'// &
                                        ' (dmnbq): ACC + RET = -SN of wisoocn_budget; DEF = THM - ACC - RET; WDEF the'// &
                                        ' same for the water (mm)'
              write(wb_units(n), '(a)') '#  year month   N                      dN                     OTH'//            &
                                        '                    ADV                    CLIP                   P4'//         &
                                        '                     THM                    ACC                    RET'//       &
                                        '                    DEF                    WDEF'
            endif
            def = wb_t(WM_THM,n) - wb_f(1,n) - wb_f(2,n)
            write(wb_units(n), '(i7,i5,11es23.14)') iy, im, wb_last(n)*f, (wb_last(n) - wb_month(n))*f,              &
                                                    wb_t(:,n)*f, wb_f(:,n)*f, def*f,                                 &
                                                    (wb_w(1) - wb_w(2) - wb_w(3))*f*1.0e-3_dblp
            flush(wb_units(n))
          enddo
          wb_opened = .true.
          wb_month  = wb_last
          wb_t      = 0.0_dblp
          wb_f      = 0.0_dblp
          wb_w      = 0.0_dblp
          wb_nstep  = 0

        end subroutine wsb_end_step

#endif

      end module wisoocn_snow_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
