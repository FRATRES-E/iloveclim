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
!      MODULE: [wisoocn_out_mod]
!
!>     @brief Monthly and annual means of the ocean and snow-on-ice water isotopes for the CLIO netCDF files
!!            (WISOOCN = 1; wiso:3b:0022, with S5 of the snow-on-ice isotope store).
!
!      DESCRIPTION:
!
!>     Fields (netcdfout.param switches 32 to 38, after the 31 standard ones; netcdf_out.com, outnet.f):
!!       32 d18o_ocn  3D  ocean d18O (permil VSMOW)
!!       33 dd_ocn    3D  ocean dD (permil)
!!       34 dexc_ocn  3D  ocean d-excess = dD - 8 d18O (permil)
!!       35 e17_ocn   3D  ocean 17O-excess = ln(R17) - 0.528 ln(R18) (per meg)
!!       36 d18o_sni  2D  snow on sea ice, d18O (permil)
!!       37 dexc_sni  2D  snow on sea ice, d-excess (permil)
!!       38 e17_sni   2D  snow on sea ice, 17O-excess (per meg)
!!     The deltas and excesses are computed from the ratios summed over the averaging period, never as means of deltas
!!     (as the atmosphere, D53): ocean, the mean ratio of each cell (constant volume); snow, the snow-mass weighted ratio
!!     sum(R m)/sum(m), m = (1 - albq) hnbq, missing where there was no snow during the period. Sums are taken at each
!!     call of outnet (woo_accum, next to the 3D sums of T and S) and written and reset at the end of the month or year
!!     (woo_write, before the 3D dumps of outnet); without the netCDF dump, only the reset.
!
!      REFERENCES: ROADMAP 3b (S5, ocean outputs), D52, D53, D73.
!
!      LOCATION: src/wisoocn, component wisoocn (activated_by WISOOCN), moved from src/clio in wiso:3b:0024.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_out_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: ip, dblp=>dp
        use para0_mod,            only: imax, jmax, kmax, io_r17, io_r18, io_r2h

        implicit none

        private

        public :: woo_accum, woo_write, WOO_NF

        integer(ip), parameter :: WOO_NF = 7                     !< number of switchable fields
        real(dblp),  parameter :: THETA17 = 0.528_dblp           !< reference slope of the 17O-excess
        integer(ip), parameter :: SNOW_KIND(3) = [1, 3, 4]       !< fields 36, 37, 38: d18O, d-excess, 17O-excess

        ! sums: 1 monthly, 2 annual; species 1 r17, 2 r18, 3 r2h
        real(dblp), save :: o_sum(imax, jmax, kmax, 3, 2) = 0.0_dblp   !< ocean ratios
        real(dblp), save :: s_sum(imax, jmax, 3, 2)       = 0.0_dblp   !< snow ratio * snow mass weight
        real(dblp), save :: s_wgt(imax, jmax, 2)          = 0.0_dblp   !< snow mass weight
        integer(ip), save :: n_sum(2) = 0

      contains

        subroutine woo_accum()

          use bloc0_mod,        only: scal
          use ice_mod,          only: hnbq, albq
          use wisoocn_snow_mod, only: ws_r

          integer(ip) :: p, i, j
          real(dblp)  :: w

          do p = 1, 2
            o_sum(:,:,:,1,p) = o_sum(:,:,:,1,p) + scal(:,:,:,io_r17)
            o_sum(:,:,:,2,p) = o_sum(:,:,:,2,p) + scal(:,:,:,io_r18)
            o_sum(:,:,:,3,p) = o_sum(:,:,:,3,p) + scal(:,:,:,io_r2h)
            do j = 1, jmax
              do i = 1, imax
                w = max(0.0_dblp, (1.0_dblp - albq(i,j))*hnbq(i,j))
                s_wgt(i,j,p)   = s_wgt(i,j,p)   + w
                s_sum(i,j,1,p) = s_sum(i,j,1,p) + w*ws_r(i,j,2)       ! ws_r: 1 r16, 2 r17, 3 r18, 4 r2h
                s_sum(i,j,2,p) = s_sum(i,j,2,p) + w*ws_r(i,j,3)
                s_sum(i,j,3,p) = s_sum(i,j,3,p) + w*ws_r(i,j,4)
              enddo
            enddo
            n_sum(p) = n_sum(p) + 1
          enddo

        end subroutine woo_accum

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   End of a month (cflag 'm') or year ('a'): fields switched on are written to ncid at record itim, sums reset
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine woo_write(cflag, ldump, ncid, itim, lsw, ids, spval)

          use bloc0_mod, only: tms, ks2

          character(len=1), intent(in) :: cflag
          logical,          intent(in) :: ldump, lsw(WOO_NF)
          integer,          intent(in) :: ncid, itim, ids(WOO_NF)
          real(dblp),       intent(in) :: spval

          integer, external :: write_2d, write_3d

          real(dblp)  :: f3(imax, jmax, kmax), f2(imax, jmax), r17, r18, r2h, u
          integer(ip) :: p, i, j, k, nf
          integer     :: status

          p = merge(1, 2, cflag == 'm')
          if (ldump .and. n_sum(p) > 0 .and. any(lsw)) then
            u = 1.0_dblp/real(n_sum(p), dblp)
            do nf = 1, 4                                                ! ocean, 3D
              if (.not. lsw(nf)) cycle
              do k = 1, kmax
                do j = 1, jmax
                  do i = 1, imax
                    if (tms(i,j,k) > 0.5_dblp) then
                      r17 = o_sum(i,j,k,1,p)*u
                      r18 = o_sum(i,j,k,2,p)*u
                      r2h = o_sum(i,j,k,3,p)*u
                      f3(i,j,k) = field(nf, r17, r18, r2h)
                    else
                      f3(i,j,k) = spval
                    endif
                  enddo
                enddo
              enddo
              status = write_3d(ncid, ids(nf), f3, kmax, itim)
            enddo
            do nf = 5, 7                                                ! snow on sea ice, 2D
              if (.not. lsw(nf)) cycle
              do j = 1, jmax
                do i = 1, imax
                  if (s_wgt(i,j,p) > 0.0_dblp .and. tms(i,j,ks2) > 0.5_dblp) then
                    r17 = s_sum(i,j,1,p)/s_wgt(i,j,p)
                    r18 = s_sum(i,j,2,p)/s_wgt(i,j,p)
                    r2h = s_sum(i,j,3,p)/s_wgt(i,j,p)
                    f2(i,j) = field(SNOW_KIND(nf - 4), r17, r18, r2h)
                  else
                    f2(i,j) = spval
                  endif
                enddo
              enddo
              status = write_2d(ncid, ids(nf), f2, spval, .true., .false., itim)
            enddo
          endif

          o_sum(:,:,:,:,p) = 0.0_dblp
          s_sum(:,:,:,p)   = 0.0_dblp
          s_wgt(:,:,p)     = 0.0_dblp
          n_sum(p)         = 0

        end subroutine woo_write

        pure function field(kind, r17, r18, r2h) result(v)     !< 1 d18O, 2 dD, 3 d-excess (permil), 4 17O-excess (per meg)

          integer(ip), intent(in) :: kind
          real(dblp),  intent(in) :: r17, r18, r2h
          real(dblp)              :: v

          select case (kind)
            case (1)
              v = (r18 - 1.0_dblp)*1.0e3_dblp
            case (2)
              v = (r2h - 1.0_dblp)*1.0e3_dblp
            case (3)
              v = (r2h - 1.0_dblp)*1.0e3_dblp - 8.0_dblp*(r18 - 1.0_dblp)*1.0e3_dblp
            case default
              v = (log(r17) - THETA17*log(r18))*1.0e6_dblp
          end select

        end function field

#endif

      end module wisoocn_out_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
