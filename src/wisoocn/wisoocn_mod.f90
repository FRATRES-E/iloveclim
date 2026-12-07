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
!      MODULE: [wisoocn_mod]
!
!>     @brief Water isotope tracers of the CLIO ocean (WISOOCN = 1): settings, cold start, restart and a yearly check
!!            (ROADMAP D73, wiso:3b:0010).
!
!      DESCRIPTION:
!
!>     The ocean carries four tracers, the ratios to VSMOW of H2-16O (check tracer, 1 up to the iwat16/water mismatch
!!     of the atmosphere), H2-17O, H2-18O and HDO, as R/R_SMOW (rsmow = 1, as in the atmosphere): scal(:,:,:,io_r16 ..
!!     io_r2h), indices by name from para0_mod (never by position, D73). CLIO keeps its volume: the freshwater enters as
!!     a volume flux and leaves at the column bottoms, and the global correction deriv (flucor, scpme = spvr) removes the
!!     freshwater volume at the global mean ratio (3b:0015; the local surface ratio before), so the ocean gains, per
!!     species, the isotope amount of the freshwater minus the mean ratio times its volume (a conservative virtual
!!     isotope flux); a uniform field stays uniform.
!!     Surface fluxes (wiso:3b:0014): the isotope amounts of the freshwater follow the water term by term (thersf):
!!     fwat and the snow captured on sea ice with their own species amounts from the coupler (wo_fwat, wo_hnplbq,
!!     regridded as the water); the snow returned by sea ice (dmnbq) at the local surface ratio (Q3a: no isotope store
!!     in the snow on sea ice).
!!     'coupled' mode (wiso:3b:0016): the atmosphere evaporates from the top-level ratios, regridded in ec_oc2co_gather.
!!     T, S and the climate do not depend on these tracers (D4).
!!
!!     Contract
!!       - wisoocn_init: called once by init_clio after the CLIO restart and redforc. Checks the tracer layout and the
!!         scope (no 3D or wall restoring, no interior restoring, no forcing files for the tracers, kforc), sets the
!!         surface settings of the tracers, then reads the ocean isotope restart (ocn_restart_read = .true.) or makes a
!!         cold start (ocn_init_mode = 'uniform' or 'file'); writes the first line of the check file and starts the
!!         budget (wisoocn_budget_mod, wiso:3b:0013).
!!       - wisoocn_restart_write(fname): called by emic_write_state with the other restarts
!!         (restartdata/resYYYYYY/wisoocn_restartYYYYYY.nc). The CLIO restart res*.om keeps T and S only (defcst).
!!       - wisoocn_check(iyear): yearly line in outputdata/globals/wisoocn_check.txt, for each tracer the volume mean,
!!         minimum and maximum over the ocean cells of R - 1 in permil.
!!
!!     Restart file: dimensions i, j, k (CLIO grid indices) and tracer (r16, r17, r18, r2h); variables ratio(i,j,k,tracer)
!!     and, to report the pairing with the CLIO restart, salinity(i,j,k). The ratios are used whether paired or not.
!!     Since wiso:3b:0020 (S3) also the snow on sea ice (wisoocn_snow_mod: snow_ratio, its moments, snow_thickness);
!!     a restart without them is still read (snow at the ocean surface ratio).
!!     Cold-start file ('file'): variables d18o (required), dexc, o17exc (permil, per meg; optional), each of shape
!!     (i, j, k) in Fortran order as scal (netCDF order k, j, i); the namelist values where a variable is absent or a
!!     value is missing (NaN, |value| > 1e10).
!
!      REFERENCES: ROADMAP D4, D48, D65, D73; Roche (2013, GMD 6, 1481-1491) for the legacy scheme.
!
!      LOCATION: src/wisoocn, component wisoocn (activated_by WISOOCN), moved from src/clio in wiso:3b:0024.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: ip, dblp=>dp
        use para0_mod,            only: imax, jmax, kmax, nsmax, nsmax_TS, ns_wiso, io_wiso0, io_sal,                 &
                                        io_r16, io_r17, io_r18, io_r2h, io_of_wiso

        implicit none

        private

        public :: wisoocn_init, wisoocn_restart_write, wisoocn_check

        integer(ip),       parameter :: NTRC = 4                                     !< isotope tracers
        character(len=*),  parameter :: CHECK_FILE = 'outputdata/globals/wisoocn_check.txt'
        character(len=3),  parameter :: TNAME(NTRC) = ['r16', 'r17', 'r18', 'r2h']
        real(dblp),        parameter :: MISS_ABS = 1.0e10_dblp                       !< |value| above: missing

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Initialisation
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wisoocn_init

          use comatm,      only: nwisos, iwater, iwat16, iwat17, iwat18, iwat2h
          use bloc0_mod,   only: scal, scpme, scssv, spvr, rappel, tpstot, ihyster
          use bloc_mod,    only: kforc, nitrap
          use reper_mod,   only: rapp1, rapp0
          use iso_nml_mod, only: ocean_iso_mode, ocn_init_mode, ocn_init_file, ocn_restart_read, ocn_restart_file,     &
                                 r_ocn_init
          use wisoocn_budget_mod, only: wob_start
          use wisoocn_snow_mod, only: ws_start

          integer(ip) :: n, ns
          logical     :: ok

          ! tracer layout (D73): the isotopes are the last ns_wiso tracers, and the species map agrees with comatm
          ok = nsmax == nsmax_TS + ns_wiso .and. ns_wiso == NTRC .and. io_r16 == io_wiso0 + 1 .and. io_r2h == nsmax
          ok = ok .and. nwisos == 5 .and. size(io_of_wiso) == nwisos
          if (ok) ok = io_of_wiso(iwater) == 0 .and. io_of_wiso(iwat16) == io_r16 .and. io_of_wiso(iwat17) == io_r17   &
                       .and. io_of_wiso(iwat18) == io_r18 .and. io_of_wiso(iwat2h) == io_r2h
          if (.not. ok) then
            write(*,*) "wisoocn_init: inconsistent ocean tracer layout in para0_mod (nsmax = ", nsmax,                 &
                       ", nsmax_TS = ", nsmax_TS, ", ns_wiso = ", ns_wiso, ", io_r16..io_r2h = ", io_r16, io_r2h, ")"
            stop 1
          endif

          ! scope: restoring and forcing files act on every tracer, the isotopes included (redforc), and with nsmax > 2
          ! redforc switches the 3D restoring off for T and S as well (scalr = spvr for tracers 3+): refused (D4)
          if (any(rapp1 /= 0.0_dblp) .or. rapp0(nsmax+1) /= 0.0_dblp .or. rapp0(nsmax+2) /= 0.0_dblp                &
              .or. any(rappel /= 0.0_dblp)) then
            write(*,*) "wisoocn_init: WISOOCN = 1 with 3D or wall restoring (rapp1, rapp0 walls in run.param) is not",  &
                       " available (the isotope tracers would be restored to 0 and T, S would change)"
            stop 1
          endif
          if (nitrap /= 0 .or. mod(abs(kforc), 100) /= 0 .or. any(rapp0(io_r16:io_r2h) /= 0.0_dblp)) then
            write(*,*) "wisoocn_init: WISOOCN = 1 with interior restoring (nitrap = ", nitrap, ") or forcing files",    &
                       " (kforc = ", kforc, ") is not available"
            stop 1
          endif

          if (ihyster /= 0) then
            write(*,*) "wisoocn_init: WISOOCN = 1 with hosing (ihyster = ", ihyster, ") is not available: the hosing",&
                       " water has no isotope composition (3b:0014)"
            stop 1
          endif

          ! no reference value, no restoring; scpme = spvr: scs = local surface ratio, used by thersf for the water that
          ! enters at the local ratio (snow melt from sea ice, Q3a) and by deriv (flucor)
          do ns = io_r16, io_r2h
            scpme(ns) = spvr
            scssv(ns) = 0.0_dblp
          enddo

          ! state
          if (ocn_restart_read) then
            call wo_read(trim(ocn_restart_file))
          elseif (trim(ocn_init_mode) == 'file') then
            call wo_read_init(trim(ocn_init_file))
          else
            do n = iwat16, iwat2h
              scal(:,:,:,io_of_wiso(n)) = r_ocn_init(n)
            enddo
            write(*,'(a,4es23.15)') " wisoocn_init: uniform cold start, ratios r16 r17 r18 r2h = ",                   &
                                    r_ocn_init(iwat16:iwat2h)
          endif
          write(*,*) "wisoocn_init: ocean isotope tracers ", io_r16, " to ", io_r2h, ", ocean_iso_mode = ",           &
                     trim(ocean_iso_mode)

          call check_write(1 + int(tpstot/(360.0_dblp*86400.0_dblp)), 'start', .true.)
          call wob_start()                                   ! wiso:3b:0013 inventory at the start of the run
          if (ocn_restart_read) then                         ! wiso:3b:0018 snow on sea ice (S1), restart (S3)
            call ws_start(1 + int(tpstot/(360.0_dblp*86400.0_dblp)), trim(ocn_restart_file))
          else
            call ws_start(1 + int(tpstot/(360.0_dblp*86400.0_dblp)), '')
          endif


        end subroutine wisoocn_init

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Restart
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wisoocn_restart_write(fname)

          use ncio,        only: nc_create, nc_write_dim, nc_write, nc_write_attr
          use bloc0_mod,   only: scal
          use comemic_mod, only: iyear
          use wisoocn_snow_mod, only: ws_restart_write

          character(len=*), intent(in) :: fname

          call nc_create(fname, overwrite = .true., netcdf4 = .true.,                                                  &
                         description = 'iLOVECLIM CLIO ocean water isotopes restart (wiso:3b:0010, D73)')
          call nc_write_attr(fname, 'model_year', iyear)
          call nc_write_attr(fname, 'tracers', 'r16 r17 r18 r2h')
          call nc_write_attr(fname, 'ratios', 'isotopologue ratio to VSMOW (rsmow = 1)')
          call nc_write_dim(fname, 'i', x = 1, dx = 1, nx = int(imax), long_name = 'CLIO i index')
          call nc_write_dim(fname, 'j', x = 1, dx = 1, nx = int(jmax), long_name = 'CLIO j index')
          call nc_write_dim(fname, 'k', x = 1, dx = 1, nx = int(kmax), long_name = 'CLIO level index (kmax = surface)')
          call nc_write_dim(fname, 'tracer', x = 1, dx = 1, nx = int(NTRC), long_name = 'r16, r17, r18, r2h')

          call nc_write(fname, 'salinity', scal(:,:,:,io_sal), dim1 = 'i', dim2 = 'j', dim3 = 'k',                     &
                        long_name = 'salinity of the CLIO state (pairing check with res*.om)')
          call nc_write(fname, 'ratio', scal(:,:,:,io_r16:io_r2h), dim1 = 'i', dim2 = 'j', dim3 = 'k',                 &
                        dim4 = 'tracer', long_name = 'isotope ratios of the ocean')
          call ws_restart_write(fname)                                       ! wiso:3b:0020 snow on sea ice (S3)

        end subroutine wisoocn_restart_write

        subroutine wo_read(fname)

          use ncio,      only: nc_read, nc_size
          use bloc0_mod, only: scal

          character(len=*), intent(in) :: fname

          real(dblp) :: sal(imax, jmax, kmax), rat(imax, jmax, kmax, NTRC)
          logical    :: there

          inquire(file = fname, exist = there)
          if (.not. there) then
            write(*,*) "wisoocn_init: ", trim(fname), " not found (ocn_restart_read = .true. in wisoatm.nml)"
            stop 1
          endif
          if (nc_size(fname, 'i') /= imax .or. nc_size(fname, 'j') /= jmax .or. nc_size(fname, 'k') /= kmax          &
              .or. nc_size(fname, 'tracer') /= NTRC) then
            write(*,*) "wisoocn_init: grid of ", trim(fname), " is not (", imax, jmax, kmax, NTRC, ")"
            stop 1
          endif
          call nc_read(fname, 'salinity', sal)
          call nc_read(fname, 'ratio', rat)
          scal(:,:,:,io_r16:io_r2h) = rat
          if (all(sal == scal(:,:,:,io_sal))) then
            write(*,*) "wisoocn_init: ", trim(fname), " read, paired with the CLIO restart (exact restart)"
          else
            write(*,*) "wisoocn_init: ", trim(fname), " read, SALINITY DIFFERS from the CLIO restart: ratios of the",  &
                       " file used as they are"
          endif

        end subroutine wo_read

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Cold start from a file ('file')
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wo_read_init(fname)

          use netcdf
          use comatm,      only: nwisos, iwat16, iwat2h
          use bloc0_mod,   only: scal
          use iso_nml_mod, only: iso_ratios, d18o_ocn_init, dexc_ocn_init, o17exc_ocn_init

          character(len=*), intent(in) :: fname

          real(dblp), parameter :: PERMIL = 1.0e-3_dblp, PERMEG = 1.0e-6_dblp
          character(len=6), parameter :: VNAME(3) = ['d18o  ', 'dexc  ', 'o17exc']

          real(dblp)  :: v(imax, jmax, kmax, 3), dflt(3), r(nwisos)
          logical     :: there, found(3)
          integer(ip) :: ncid, st, i, j, k, n, nmiss(3)

          inquire(file = fname, exist = there)
          if (.not. there) then
            write(*,*) "wisoocn_init: ", trim(fname), " not found (ocn_init_mode = 'file' in wisoatm.nml)"
            stop 1
          endif
          call check(nf90_open(fname, nf90_nowrite, ncid), 'open')

          dflt = [d18o_ocn_init, dexc_ocn_init, o17exc_ocn_init]
          do n = 1, 3
            call get_field(trim(VNAME(n)), v(:,:,:,n), found(n))
            if (.not. found(n)) v(:,:,:,n) = dflt(n)
            nmiss(n) = count(v(:,:,:,n) /= v(:,:,:,n) .or. abs(v(:,:,:,n)) > MISS_ABS)
            where (v(:,:,:,n) /= v(:,:,:,n) .or. abs(v(:,:,:,n)) > MISS_ABS) v(:,:,:,n) = dflt(n)
          enddo
          st = nf90_close(ncid)
          if (.not. found(1)) then
            write(*,*) "wisoocn_init: d18o not found in ", trim(fname)
            stop 1
          endif

          do k = 1, kmax
            do j = 1, jmax
              do i = 1, imax
                r = iso_ratios(v(i,j,k,1)*PERMIL, v(i,j,k,2)*PERMIL, v(i,j,k,3)*PERMEG)
                do n = iwat16, iwat2h
                  scal(i,j,k,io_of_wiso(n)) = r(n)
                enddo
              enddo
            enddo
          enddo

          write(*,'(a,a,a)') " wisoocn_init: ocean isotopes from ", trim(fname), " (cold start, ocn_init_mode = 'file')"
          do n = 1, 3
            if (found(n)) then
              write(*,'(a,a6,a,i0,a)') "   ", VNAME(n), ": read, ", nmiss(n), " missing cells (namelist value there)"
            else
              write(*,'(a,a6,a)') "   ", VNAME(n), ": absent, namelist value everywhere"
            endif
          enddo

        contains

          subroutine check(stat, what)
            integer, intent(in) :: stat
            character(len=*), intent(in) :: what
            if (stat /= nf90_noerr) then
              write(*,*) "wisoocn_init: ", what, " of ", trim(fname), ": ", trim(nf90_strerror(stat))
              stop 1
            endif
          end subroutine check

          subroutine get_field(name, val, ok)       ! netCDF (k, j, i) = Fortran (i, j, k), as scal
            character(len=*), intent(in)  :: name
            real(dblp),       intent(out) :: val(imax, jmax, kmax)
            logical,          intent(out) :: ok
            integer :: varid, ndims, dimids(nf90_max_var_dims), d, len, want(3)
            ok = nf90_inq_varid(ncid, name, varid) == nf90_noerr
            if (.not. ok) return
            call check(nf90_inquire_variable(ncid, varid, ndims = ndims, dimids = dimids), 'variable '//name)
            want = [imax, jmax, kmax]
            if (ndims /= 3) then
              write(*,*) "wisoocn_init: ", name, " in ", trim(fname), " has ", ndims, " dimensions (3 expected: k, j, i)"
              stop 1
            endif
            do d = 1, 3
              call check(nf90_inquire_dimension(ncid, dimids(d), len = len), 'dimension of '//name)
              if (len /= want(d)) then
                write(*,*) "wisoocn_init: ", name, " in ", trim(fname), " is not on the CLIO grid (", want, ")"
                stop 1
              endif
            enddo
            call check(nf90_get_var(ncid, varid, val), 'variable '//name)
          end subroutine get_field

        end subroutine wo_read_init

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Yearly check: volume mean, minimum and maximum of R - 1 over the ocean cells
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine wisoocn_check(iyear)

          integer(ip), intent(in) :: iyear

          call check_write(iyear, 'year', .false.)

        end subroutine wisoocn_check

        subroutine check_write(iyear, tag, first)

          use bloc0_mod, only: scal, tms, dz, is1, is2, js1, js2, ks1, ks2
          use bloc_mod,  only: aire

          integer(ip),      intent(in) :: iyear
          character(len=*), intent(in) :: tag
          logical,          intent(in) :: first

          real(dblp)  :: vol, wgt, dev, s(NTRC), dmin(NTRC), dmax(NTRC)
          integer(ip) :: i, j, k, n, unit

          vol  = 0.0_dblp
          s    = 0.0_dblp
          dmin =  huge(1.0_dblp)
          dmax = -huge(1.0_dblp)
          do k = ks1, ks2
            do j = js1, js2
              do i = is1(j), is2(j)
                if (tms(i,j,k) <= 0.0_dblp) cycle
                wgt = aire(i,j)*dz(k)*tms(i,j,k)
                vol = vol + wgt
                do n = 1, NTRC
                  dev = scal(i,j,k,io_r16+n-1) - 1.0_dblp
                  s(n) = s(n) + wgt*dev
                  dmin(n) = min(dmin(n), dev)
                  dmax(n) = max(dmax(n), dev)
                enddo
              enddo
            enddo
          enddo
          s = s/vol

          if (first) then
            open(newunit = unit, file = CHECK_FILE, status = 'replace', action = 'write')
            write(unit, '(a)') '# wiso:3b:0010 ocean isotope tracers, R - 1 in permil over the ocean cells (volume mean,'// &
                               ' min, max) for ' // TNAME(1) // ' ' // TNAME(2) // ' ' // TNAME(3) // ' ' // TNAME(4)
            write(unit, '(a)') '# year tag  mean_r16 min_r16 max_r16  mean_r17 ... (12 values)'
          else
            open(newunit = unit, file = CHECK_FILE, status = 'old', position = 'append', action = 'write')
          endif
          write(unit, '(i8,1x,a5,12es24.15)') iyear, tag, (1.0e3_dblp*s(n), 1.0e3_dblp*dmin(n), 1.0e3_dblp*dmax(n),     &
                                               n = 1, NTRC)
          close(unit)

        end subroutine check_write

#endif

      end module wisoocn_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
