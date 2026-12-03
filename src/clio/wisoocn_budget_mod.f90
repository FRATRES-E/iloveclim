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
!      MODULE: [wisoocn_budget_mod]
!
!>     @brief Monthly budget of the ocean isotope tracers (WISOOCN = 1, wiso:3b:0013).
!
!      DESCRIPTION:
!
!>     For each isotope tracer k (r16, r17, r18, r2h) the inventory relative to the water,
!!         O'_k = sum over the ocean cells of (R_k - 1) * volume,
!!     and the terms of scale that change it, each taken relative to a tracer identically 1 carried by the same water
!!     (the "water" term), as amounts of species minus water:
!!         SRF  surface flux:      -(phiss(k) - phiss(0)*unsdz(ks2))   (freshwater content minus its volume)
!!         BOT  bottom outflow:    cczdt * w_b * (R_b - 1)             (CLIO keeps its volume: water leaves at the bottom)
!!         DER  global correction: -(deriv_k - deriv_1) * dts          (flucor, scpme = spvr: whole column)
!!     with the signs of clio_saltbud_mod (sum of the terms = scaldt applied by scale). All other operators (advection,
!!     diffusion, convection, vertical solver) conserve; RES = dO' - SRF - BOT - DER shows if they do not.
!!     Units: permil times mm of water, global means over the Earth's surface (4 pi rterre^2, as clio_saltbud and
!!     cpl_wbudget), so that the terms can be added to the atmospheric and land isotope budgets.
!!
!!     Contract
!!       - wob_start(): called once by wisoocn_init, after the start or restart of the tracers (inventory at the start).
!!       - wob_scale(ns, cczdt): called by scale inside the loop over the tracers, for the isotope tracers only, after
!!         the boundary terms are built and before scal is updated (OpenMP over ns: one column of the accumulators per
!!         tracer, no sharing).
!!       - wob_end_step(): called by clio after etat (end of the scalar part of the step); writes every 30 steps
!!         outputdata/globals/wisoocn_budget_<s>.txt (s = r16, r17, r18, r2h).
!!     Always on with WISOOCN = 1 (one line per month and species).
!
!      REFERENCES: ROADMAP D73, 3b:0002 (clio_saltbud_mod), 3b:0013.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_budget_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: ip, dblp=>dp
        use para0_mod,            only: kmax, io_r16

        implicit none

        private

        public :: wob_start, wob_scale, wob_end_step

        integer(ip), parameter :: NTRC = 4, NSTEP_OUT = 30
        integer(ip), parameter :: T_SRF = 1, T_BOT = 2, T_DER = 3, NT = 3
        character(len=3), parameter :: TNAME(NTRC) = ['r16', 'r17', 'r18', 'r2h']

        real(dblp),  save :: t(NT, NTRC)   = 0.0_dblp        !< terms accumulated over the month (1e12 m3)
        real(dblp),  save :: o_last(NTRC)  = 0.0_dblp        !< O' at the end of the last step
        real(dblp),  save :: o_month(NTRC) = 0.0_dblp        !< O' at the start of the month
        logical,     save :: started = .false.
        integer(ip), save :: nstep = 0
        integer(ip), save :: units(NTRC) = 0
        logical,     save :: opened = .false.             !< (newunit numbers are negative: no test on the unit)

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Terms of scale for tracer ns (same loops and signs as sb_scale_bc of clio_saltbud_mod)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wob_scale(ns, cczdt)

          use bloc0_mod, only: tms, is1, is2, js1, js2, ks2, scal, dz, dts, phiss, phifs, kfs, unsdz, w
          use bloc_mod,  only: aire, deriv, cmxy, unsvol

          integer(ip), intent(in) :: ns
          real(dblp),  intent(in) :: cczdt(kmax)

          integer(ip) :: i, j, k, kfd, n
          real(dblp)  :: v, wb, d1, dprime, srf, bot, der

          n = ns - io_r16 + 1
          if (n < 1 .or. n > NTRC) return

          ! deriv of a tracer identically 1 (flucor, scpme = spvr): sum cmxy*(w_b - w_s) * unsvol
          d1  = 0.0_dblp
          srf = 0.0_dblp
          bot = 0.0_dblp
          do j = js1, js2
            do i = is1(j), is2(j)
              kfd = kfs(i,j)
              wb  = phifs(i,j,ns)/scal(i,j,kfd,ns)                   ! phifs = w(kfd) * R(kfd) (flucor)
              d1  = d1 + cmxy(i,j,0)*(wb - w(i,j,ks2+1))
              v   = aire(i,j)*dz(ks2)*tms(i,j,ks2)
              srf = srf - (phiss(i,j,ns) - phiss(i,j,0)*unsdz(ks2))*v
              bot = bot + cczdt(kfd)*(phifs(i,j,ns) - wb)*aire(i,j)*dz(kfd)*tms(i,j,kfd)
            enddo
          enddo
          dprime = deriv(ns) - d1*unsvol

          der = 0.0_dblp
          do j = js1, js2
            do k = 1, kmax
              do i = is1(j), is2(j)
                der = der - dprime*dts(k)*aire(i,j)*dz(k)*tms(i,j,k)
              enddo
            enddo
          enddo

          t(T_SRF, n) = t(T_SRF, n) + srf
          t(T_BOT, n) = t(T_BOT, n) + bot
          t(T_DER, n) = t(T_DER, n) + der

        end subroutine wob_scale

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   End of the scalar part of the step: inventory, monthly output
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wob_start()

          call inventory(o_month)
          o_last  = o_month
          t       = 0.0_dblp
          nstep   = 0
          started = .true.

        end subroutine wob_start

        subroutine wob_end_step()

          use bloc0_mod, only: tpstot
          use const_mod, only: pi, rterre

          real(dblp)  :: o(NTRC), f, d, res
          integer(ip) :: n, iy, im

          if (.not. started) then
            write(*,*) "wob_end_step: wob_start was not called (wisoocn_init)"
            stop 1
          endif
          call inventory(o)
          o_last = o
          nstep  = nstep + 1
          if (nstep < NSTEP_OUT) return

          f  = 1.0e12_dblp/(4.0_dblp*pi*rterre**2)*1.0e3_dblp*1.0e3_dblp      ! 1e12 m3 -> permil * mm (Earth)
          iy = 1 + int(tpstot/(360.0_dblp*86400.0_dblp) - 1.0e-6_dblp)
          im = 1 + mod(int(tpstot/(30.0_dblp*86400.0_dblp) - 1.0e-6_dblp), 12)
          do n = 1, NTRC
            if (.not. opened) then
              open(newunit = units(n), file = 'outputdata/globals/wisoocn_budget_'//TNAME(n)//'.txt',                  &
                   status = 'replace', action = 'write')
              write(units(n), '(a)') '# wiso:3b:0013 ocean isotope budget, tracer '//TNAME(n)//': amounts of species'//&
                                     ' minus water, permil * mm (global means over the Earth), per 30 CLIO steps'
              write(units(n), '(a)') '# O = sum (R - 1) V; dO over the month; SRF surface flux, BOT bottom outflow,'//   &
                                     ' DER global correction (deriv) of scale; RES = dO - SRF - BOT - DER'
              write(units(n), '(a)') '#  year month   O                      dO                     SRF'//             &
                                     '                    BOT                    DER                    RES'
            endif
            d   = (o(n) - o_month(n))*f
            res = d - sum(t(:,n))*f
            write(units(n), '(i7,i5,6es23.14)') iy, im, o(n)*f, d, t(T_SRF,n)*f, t(T_BOT,n)*f, t(T_DER,n)*f, res
            flush(units(n))
          enddo
          opened  = .true.
          o_month = o
          t       = 0.0_dblp
          nstep   = 0

        end subroutine wob_end_step

        subroutine inventory(o)

          use bloc0_mod, only: tms, is1, is2, js1, js2, scal, dz
          use bloc_mod,  only: aire

          real(dblp), intent(out) :: o(NTRC)

          integer(ip) :: i, j, k, n
          real(dblp)  :: v

          o = 0.0_dblp
          do k = 1, kmax
            do j = js1, js2
              do i = is1(j), is2(j)
                v = aire(i,j)*dz(k)*tms(i,j,k)
                do n = 1, NTRC
                  o(n) = o(n) + (scal(i,j,k,io_r16+n-1) - 1.0_dblp)*v
                enddo
              enddo
            enddo
          enddo

        end subroutine inventory

#endif

      end module wisoocn_budget_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
