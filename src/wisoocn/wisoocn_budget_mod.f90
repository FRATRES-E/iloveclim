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
!!         DER  global correction: -(deriv_k - deriv_1) * dts          (flucor, scpme = spvr: whole column; since
!!                                                                       3b:0015 the freshwater volume at the global
!!                                                                       mean ratio, wob_rbar)
!!     with the signs of clio_saltbud_mod (sum of the terms = scaldt applied by scale). All other operators (advection,
!!     diffusion, convection, vertical solver) conserve; RES = dO' - SRF - BOT - DER shows if they do not.
!!     wiso:3b:0014, surface fluxes: SRF split (thersf, wisoocn_mod) into FW (fwat: P - E - runoff over the ocean cell),
!!     SN (snow on sea ice: captured at the snowfall ratio, returned at the snow ratio since 3b:0019, at the local
!!     surface ratio before) and LC (water at the local surface ratio: fevabq, frapsav; with the returned snow before
!!     3b:0019), SRF - FW - SN - LC as a check; and, at the coupler (wob_coupler, ec_co2oc), the fwat
!!     amounts on the ECBilt grid (Fa = -sumofwf * fracto * darea) and on the CLIO grid (Fo = fwat * aire), Rcp = Fa - Fo
!!     (regridding; volumes with 1000 kg m-3).
!!     Mass units (wiso:3b:0023, O69): CLIO is Boussinesq, its cell mass is rho0 * V and it adds the freshwater mass m as
!!     the volume m/rho0 (thersf), which conserves the mass; its volumes are masses / rho0. The terms O to chk are
!!     written times rho0/1000, i.e. as mm of water at 1000 kg m-3 like Fa, Fo and the atmospheric and land budgets,
!!     so that FW = Fo per day (before 3b:0023 the ocean terms were rho0-volumes and FW = Fo * 1000/rho0).
!!     With CLIO's fixed volume the inventory changes by the isotope amount of the freshwater minus the same water at
!!     the global mean ratio (3b:0015; the local surface ratio before): dO' = SRF + BOT + DER.
!!     Units: permil times mm of water, global means over the Earth's surface (4 pi rterre^2, as clio_saltbud and
!!     cpl_wbudget), so that the terms can be added to the atmospheric and land isotope budgets.
!!
!!     Contract
!!       - wob_start(): called once by wisoocn_init, after the start or restart of the tracers (inventory at the start).
!!       - wob_scale(ns, cczdt): called by scale inside the loop over the tracers, for the isotope tracers only, after
!!         the boundary terms are built and before scal is updated (OpenMP over ns: one column of the accumulators per
!!         tracer, no sharing).
!!       - wob_rbar(ns): global volume mean ratio of tracer ns at the end of the last step (start of the current one),
!!         from the inventory; used by flucor for the global correction (wiso:3b:0015, O68).
!!       - wob_coupler(): called by ec_co2oc once per coupling, after wo_fwat is set (3b:0014).
!!       - wob_end_step(): called by clio after etat (end of the scalar part of the step); writes every 30 steps
!!         outputdata/globals/wisoocn_budget_<s>.txt (s = r16, r17, r18, r2h).
!!     Always on with WISOOCN = 1 (one line per month and species).
!
!      REFERENCES: ROADMAP D73, 3b:0002 (clio_saltbud_mod), 3b:0013.
!
!      LOCATION: src/wisoocn, component wisoocn (activated_by WISOOCN), moved from src/clio in wiso:3b:0024.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_budget_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: ip, dblp=>dp
        use para0_mod,            only: kmax, io_r16

        implicit none

        private

        public :: wob_start, wob_scale, wob_end_step, wob_coupler, wob_rbar

        integer(ip), parameter :: NTRC = 4, NSTEP_OUT = 30
        integer(ip), parameter :: T_SRF = 1, T_BOT = 2, T_DER = 3, NT = 3
        integer(ip), parameter :: S_FW = 1, S_SN = 2, S_LC = 3, S_FA = 4, S_FO = 5, NS = 5
        character(len=3), parameter :: TNAME(NTRC) = ['r16', 'r17', 'r18', 'r2h']

        real(dblp),  save :: t(NT, NTRC)   = 0.0_dblp        !< terms accumulated over the month (1e12 m3)
        real(dblp),  save :: sp(NS, NTRC)  = 0.0_dblp        !< surface split and coupler amounts (1e12 m3)
        real(dblp),  save :: o_last(NTRC)  = 0.0_dblp        !< O' at the end of the last step
        real(dblp),  save :: vol_ocean     = 0.0_dblp        !< ocean volume of the inventory (1e12 m3)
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
          use const_mod, only: rho0
          use wisoocn_surf_mod, only: wo_sfw, wo_ssn, wo_slc

          integer(ip), intent(in) :: ns
          real(dblp),  intent(in) :: cczdt(kmax)

          integer(ip) :: i, j, k, kfd, n
          real(dblp)  :: v, wb, d1, dprime, srf, bot, der, a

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

          do j = js1, js2
            do i = is1(j), is2(j)
              a = aire(i,j)*tms(i,j,ks2)/rho0
              sp(S_FW, n) = sp(S_FW, n) + wo_sfw(i,j,n)*a
              sp(S_SN, n) = sp(S_SN, n) + wo_ssn(i,j,n)*a
              sp(S_LC, n) = sp(S_LC, n) + wo_slc(i,j,n)*a
            enddo
          enddo

          t(T_SRF, n) = t(T_SRF, n) + srf
          t(T_BOT, n) = t(T_BOT, n) + bot
          t(T_DER, n) = t(T_DER, n) + der

        end subroutine wob_scale

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Coupler (ec_co2oc): fwat amounts, species minus water, on both grids (wiso:3b:0014)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wob_coupler()

          use comatm,      only: nlat, nlon, darea, iwater, iwat16, iwat2h
          use comemic_mod, only: fracto
          use comcoup_mod, only: sumofwf
          use para0_mod,   only: io_of_wiso, io_wiso0
          use bloc0_mod,   only: tms, is1, is2, js1, js2, ks2
          use bloc_mod,    only: aire
          use ice_mod,     only: fwat
          use wisoocn_surf_mod, only: wo_fwat

          integer(ip) :: i, j, k, n
          real(dblp)  :: fa, fo

          do k = iwat16, iwat2h
            n  = io_of_wiso(k) - io_wiso0
            fa = 0.0_dblp
            do j = 1, nlon
              do i = 1, nlat
                fa = fa - (sumofwf(i,j,k) - sumofwf(i,j,iwater))*fracto(i,j)*darea(i)
              enddo
            enddo
            fo = 0.0_dblp
            do j = js1, js2
              do i = is1(j), is2(j)
                fo = fo + (wo_fwat(i,j,n) - fwat(i,j))*aire(i,j)*tms(i,j,ks2)
              enddo
            enddo
            sp(S_FA, n) = sp(S_FA, n) + fa*86400.0_dblp*1.0e-12_dblp      ! m3 per day -> 1e12 m3
            sp(S_FO, n) = sp(S_FO, n) + fo*1.0e-3_dblp                    ! kg (1e12) per day -> 1e12 m3
          enddo

        end subroutine wob_coupler

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   End of the scalar part of the step: inventory, monthly output
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        function wob_rbar(ns) result(rbar)

          integer(ip), intent(in) :: ns
          real(dblp)              :: rbar

          integer(ip) :: n

          n = ns - io_r16 + 1
          if (.not. started .or. n < 1 .or. n > NTRC .or. vol_ocean <= 0.0_dblp) then
            write(*,*) "wob_rbar: no inventory for tracer ", ns, " (wob_start not called?)"
            stop 1
          endif
          rbar = 1.0_dblp + o_last(n)/vol_ocean

        end function wob_rbar

        subroutine wob_start()

          call inventory(o_month)
          o_last  = o_month
          t       = 0.0_dblp
          sp      = 0.0_dblp
          nstep   = 0
          started = .true.

        end subroutine wob_start

        subroutine wob_end_step()

          use bloc0_mod, only: tpstot
          use const_mod, only: pi, rterre, rho0

          real(dblp)  :: o(NTRC), f, fm, d, res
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
          fm = f*rho0/1.0e3_dblp                    ! dmr&clo wiso:3b:0023 ocean rho0-volumes -> mass (mm at 1000 kg/m3)
          iy = 1 + int(tpstot/(360.0_dblp*86400.0_dblp) - 1.0e-6_dblp)
          im = 1 + mod(int(tpstot/(30.0_dblp*86400.0_dblp) - 1.0e-6_dblp), 12)
          do n = 1, NTRC
            if (.not. opened) then
              open(newunit = units(n), file = 'outputdata/globals/wisoocn_budget_'//TNAME(n)//'.txt',                  &
                   status = 'replace', action = 'write')
              write(units(n), '(a)') '# wiso:3b:0013 ocean isotope budget, tracer '//TNAME(n)//': amounts of species'//&
                                     ' minus water, permil * mm (global means over the Earth), per 30 CLIO steps;'//   &
                                     ' mass: mm of water at 1000 kg/m3 (wiso:3b:0023)'
              write(units(n), '(a)') '# O = sum (R - 1) V; dO over the month; SRF surface flux, BOT bottom outflow,'//   &
                                     ' DER global correction (deriv) of scale; RES = dO - SRF - BOT - DER'
              write(units(n), '(a)') '# SRF = FW (fwat) + SN (snow on sea ice: captured, returned at the snow ratio)'// &
                                     ' + LC (water at the local ratio), chk = SRF - FW - SN - LC;'//                   &
                                     ' fwat at the coupler: Fa (ECBilt grid),'//                                        &
                                     ' Fo (CLIO grid), Rcp = Fa - Fo (volumes at 1000 kg/m3)'
              write(units(n), '(a)') '#  year month   O                      dO                     SRF'//             &
                                     '                    BOT                    DER                    RES'//         &
                                     '                    FW                     SN                     LC'//          &
                                     '                     chk                    Fa                     Fo'//          &
                                     '                     Rcp'
            endif
            d   = (o(n) - o_month(n))*fm
            res = d - sum(t(:,n))*fm
            write(units(n), '(i7,i5,13es23.14)') iy, im, o(n)*fm, d, t(T_SRF,n)*fm, t(T_BOT,n)*fm, t(T_DER,n)*fm, res,  &
                                                 sp(S_FW:S_LC,n)*fm, (t(T_SRF,n) - sum(sp(S_FW:S_LC,n)))*fm,             &
                                                 sp(S_FA:S_FO,n)*f, (sp(S_FA,n) - sp(S_FO,n))*f
            flush(units(n))
          enddo
          opened  = .true.
          o_month = o
          t       = 0.0_dblp
          sp      = 0.0_dblp
          nstep   = 0

        end subroutine wob_end_step

        subroutine inventory(o)

          use bloc0_mod, only: tms, is1, is2, js1, js2, scal, dz
          use bloc_mod,  only: aire

          real(dblp), intent(out) :: o(NTRC)

          integer(ip) :: i, j, k, n
          real(dblp)  :: v

          o = 0.0_dblp
          vol_ocean = 0.0_dblp
          do k = 1, kmax
            do j = js1, js2
              do i = is1(j), is2(j)
                v = aire(i,j)*dz(k)*tms(i,j,k)
                vol_ocean = vol_ocean + v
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
