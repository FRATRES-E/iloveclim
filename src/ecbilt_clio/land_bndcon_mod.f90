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
!      MODULE: [land_bndcon_mod]
!
!>     @brief Land surface boundary conditions for the atmosphere, held on the coupler side (T21 grid).
!
!      DESCRIPTION:
!>     The land model (LBM) fills lnd_bndcon through its gather routine (ec_la2co_gather in landmodel_mod).
!!     land_bndcon_apply then sets the land state seen by ECBilt: tsurfn and albesn of the land surface type nld, and
!!     the stores abmoisg, abmoism, adsnow from which ec_fluxes(nld) computes the land evaporation (ec_la2co before
!!     ROADMAP step 0e:0000, which is now the gather followed by the apply). lnd_bndcon is the only land -> atmosphere
!!     state interface, hence what is recorded and replayed in ECBilt standalone mode (ROADMAP step 0e, D76).
!!     Nothing in this module depends on the land model.
!!
!!     Fields (third index of lnd_bndcon): land temperature, land albedo, soil water capacity, then the soil water
!!     and the snow of every water species (1..nwisos). The isotope species are significant only when
!!     lnd_bndcon_wiso is .true. (set by the gather: land_iso_mode = 'bucket'); otherwise they are left untouched,
!!     as are abmoisg and adsnow of the isotopes, exactly as ec_la2co did.
!!
!!     Contract (public entry points):
!!       land_bndcon_apply()  : lnd_bndcon -> tsurfn(:,:,nld), albesn(:,:,nld), abmoisg, abmoism, adsnow.
!!       lbnd_bmoisg(k)       : index in lnd_bndcon of the soil water of species k.
!!       lbnd_dsnow(k)        : index in lnd_bndcon of the snow of species k.
!!       land_bndcon_write(kstep, nstpyear, path)       : write lnd_bndcon as the state of absolute step kstep (record).
!!       land_bndcon_read(kstep, nstpyear, path, wiso)  : set lnd_bndcon to the recorded state of step kstep (replay);
!!                                                        wiso: the isotope species are wanted (they must be in the file).
!!       land_bndcon_read_clim(kstep, nstpyear, fname, wiso) : same from one file of nstpyear records, cycled by the
!!                                                        step of the year (climatology).
!!       land_bndcon_sync()   : flush the record file (end of each day); land_bndcon_close(): close the open files.
!!       land_bndflx_gather() : tile fluxes hfluxn, efluxn, evapn of nld -> lnd_bndflx (wiso:0e:0002, level L2).
!!       land_bndflx_write(kstep, nstpyear) : write lnd_bndflx at the record of step kstep (after land_bndcon_write).
!!       land_bndflx_apply()  : lnd_bndflx -> hfluxn(:,:,nld), efluxn(:,:,nld), evapn(:,:,nld,1:nwisos).
!!       The reads fill lnd_bndflx too when their optional argument fluxes is .true. (same record as the state).
!!
!!     Fluxes (wiso:0e:0002): lnd_bndflx holds the land turbulent fluxes computed by ec_fluxes(nld) in a step (summed
!!     into the coupler by ec_sumfluxland, used by the atmosphere in the next step): sensible and latent heat, then the
!!     evaporation of every water species. With WISO = 1 all species are recorded (ec_fluxes always computes them).
!>     Files (wiso:0e:0001): one netCDF file per model year, <path>land_bndcon_<year>.nc (year as i6.6, "m" prefix if
!!     negative), record = atmospheric step of the year (1..nstpyear, nstpyear = 360*iatm) of the land state seen by
!!     the atmosphere in that step, fields stored exactly as double, layout (lon, lat, time), CF-1.8 metadata. kstep
!!     is the number of atmospheric steps completed since model year 0: the state used in step jst of day ist of a run
!!     labelled irunlabel is kstep = irunlabel*nstpyear + (ist-1)*iatm + jst-1; time value = kstep/iatm in "days
!!     since 1600-01-01 00:00:00" (360_day), the start of the step. Variables: tland, alblbm, bmoism, bmoisg, dsnow,
!!     and with the isotope species (WISO = 1 and land_iso_mode = 'bucket') bmoisg_<s>, dsnow_<s>, s = w16, w17, w18,
!!     w2h; since wiso:0e:0002 also hfluxn, efluxn, evapn (and evapn_<s> with WISO = 1), the fluxes computed in the
!!     same step (records without them serve level L1 only). The file is created through io_nc (global attributes, lon/lat axes, D13, D19); the records are written and
!!     read with netCDF calls on a file kept open for the year (a step-wise record through ncio, which opens and
!!     closes the file at each call, costs ~3 ms per field and step, i.e. 30 to 120 s per model year). Classic format.
!!     kstep is a default integer: |irunlabel| below about 990 000 years with iatm = 6.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module land_bndcon_mod

        use global_constants_mod, only: ip, dblp=>dp, str_len
        use comatm,               only: nlat, nlon, nwisos

        implicit none

        private

        public :: lnd_bndcon, lnd_bndcon_wiso
        public :: N_LND_BNDCON, LBNDCON_TLAND, LBNDCON_ALB, LBNDCON_BMOISM
        public :: lbnd_bmoisg, lbnd_dsnow, land_bndcon_apply
        public :: land_bndcon_write, land_bndcon_read, land_bndcon_read_clim, land_bndcon_sync, land_bndcon_close
        public :: lnd_bndflx, N_LND_BNDFLX, LBNDFLX_HFLUX, LBNDFLX_EFLUX, lbnd_evap
        public :: land_bndflx_gather, land_bndflx_write, land_bndflx_apply

! dmr&clo   Fields of lnd_bndcon (third index): three single fields, then soil water and snow per water species.
        integer(ip), parameter :: LBNDCON_TLAND  = 1                  ! land surface temperature        [K]
        integer(ip), parameter :: LBNDCON_ALB    = 2                  ! land surface albedo             [1]
        integer(ip), parameter :: LBNDCON_BMOISM = 3                  ! soil water capacity             [m]
        integer(ip), parameter :: LBNDCON_NFIX   = 3                  ! number of single fields
        integer(ip), parameter :: N_LND_BNDCON   = LBNDCON_NFIX + 2*nwisos   ! + bmoisg, dsnow [m] of each species

! dmr&clo   The land state on the atmospheric grid, as gathered from the land model (or, from 0e:0001, replayed).
        real(dblp), dimension(nlat,nlon,N_LND_BNDCON) :: lnd_bndcon

! dmr&clo   wiso:0e:0002 the land turbulent fluxes of a step (third index): sensible, latent, evaporation per species.
        integer(ip), parameter :: LBNDFLX_HFLUX = 1                   ! sensible heat flux, upward      [W m-2]
        integer(ip), parameter :: LBNDFLX_EFLUX = 2                   ! latent heat flux, upward        [W m-2]
        integer(ip), parameter :: LBNDFLX_NFIX  = 2
        integer(ip), parameter :: N_LND_BNDFLX  = LBNDFLX_NFIX + nwisos     ! + evaporation [m s-1] of each species
        real(dblp), dimension(nlat,nlon,N_LND_BNDFLX) :: lnd_bndflx

! dmr&clo   Variables of the files: state fields 1..N_LND_BNDCON, then flux fields (global index g = N_LND_BNDCON + f).
        integer(ip), parameter :: N_LBND_VARS = N_LND_BNDCON + N_LND_BNDFLX

! dmr&clo   .true. when the isotope species of soil water and snow are filled (land_iso_mode = 'bucket').
        logical :: lnd_bndcon_wiso = .false.

! dmr&clo   wiso:0e:0001 file layout (see the module description).
        character(len=*), parameter :: LBNDCON_FILE_ROOT  = "land_bndcon_"                     ! <path><root><year>.nc
        character(len=*), parameter :: LBNDCON_TIME_UNITS = "days since 1600-01-01 00:00:00"   ! time value = kstep/iatm
        integer(ip),      parameter :: DAYS_PER_YEAR      = 360                                ! 360-day model calendar
        character(len=3), parameter :: LBNDCON_SNAME(4)   = ['w16', 'w17', 'w18', 'w2h']      ! as wiso_budget_mod

! dmr&clo   Open files: record (written) and replay/climatology (read), each kept open for its year.
        integer(ip),            save :: wr_ncid = -1, rd_ncid = -1
        character(len=str_len), save :: wr_fname = "", rd_fname = ""
        integer(ip),            save :: wr_year = -huge(1_ip)
        integer(ip),            save :: rd_nrec = 0
        integer(ip),            save :: wr_varid(N_LBND_VARS) = -1, rd_varid(N_LBND_VARS) = -1, wr_timeid = -1
        logical,                save :: rd_fluxes = .false.            ! the open read file was checked for the fluxes

      contains

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Indices of the per-species fields.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        pure function lbnd_bmoisg(k) result(idx)
          integer(ip), intent(in) :: k     !< water species, 1..nwisos
          integer(ip)             :: idx
          idx = LBNDCON_NFIX + k
        end function lbnd_bmoisg

        pure function lbnd_dsnow(k) result(idx)
          integer(ip), intent(in) :: k     !< water species, 1..nwisos
          integer(ip)             :: idx
          idx = LBNDCON_NFIX + nwisos + k
        end function lbnd_dsnow

        pure function lbnd_evap(k) result(idx)
          integer(ip), intent(in) :: k     !< water species, 1..nwisos
          integer(ip)             :: idx   !  index in lnd_bndflx
          idx = LBNDFLX_NFIX + k
        end function lbnd_evap

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Set the land state seen by the atmosphere (formerly the body of ec_la2co).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine land_bndcon_apply()

          use comatm,      only: iwater
          use comsurf_mod, only: nld, tsurfn, albesn, abmoisg, abmoism, adsnow

          integer(ip) :: ix, jy, k

          do ix = 1, nlon
            do jy = 1, nlat
              albesn(jy,ix,nld)     = lnd_bndcon(jy,ix,LBNDCON_ALB)
              tsurfn(jy,ix,nld)     = lnd_bndcon(jy,ix,LBNDCON_TLAND)
              abmoisg(jy,ix,iwater) = lnd_bndcon(jy,ix,lbnd_bmoisg(iwater))
              abmoism(jy,ix)        = lnd_bndcon(jy,ix,LBNDCON_BMOISM)
              adsnow(jy,ix,iwater)  = lnd_bndcon(jy,ix,lbnd_dsnow(iwater))
            enddo
          enddo

          ! dmr&clo   wiso:3a:0002 isotopes of the stores, for the composition of the land evaporation ('bucket')
          if (lnd_bndcon_wiso) then
            do k = iwater+1, nwisos
              abmoisg(:,:,k) = lnd_bndcon(:,:,lbnd_bmoisg(k))
              adsnow(:,:,k)  = lnd_bndcon(:,:,lbnd_dsnow(k))
            enddo
          endif

        end subroutine land_bndcon_apply

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   wiso:0e:0002 land turbulent fluxes of the step (level L2): from and to the nld tile of the coupler.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine land_bndflx_gather()

          use comsurf_mod, only: nld, hfluxn, efluxn, evapn

          integer(ip) :: k

          lnd_bndflx(:,:,LBNDFLX_HFLUX) = hfluxn(:,:,nld)
          lnd_bndflx(:,:,LBNDFLX_EFLUX) = efluxn(:,:,nld)
          do k = 1, nwisos
            lnd_bndflx(:,:,lbnd_evap(k)) = evapn(:,:,nld,k)
          enddo

        end subroutine land_bndflx_gather

        subroutine land_bndflx_apply()

          use comsurf_mod, only: nld, hfluxn, efluxn, evapn

          integer(ip) :: k

          hfluxn(:,:,nld) = lnd_bndflx(:,:,LBNDFLX_HFLUX)
          efluxn(:,:,nld) = lnd_bndflx(:,:,LBNDFLX_EFLUX)
          do k = 1, nwisos
            evapn(:,:,nld,k) = lnd_bndflx(:,:,lbnd_evap(k))
          enddo

        end subroutine land_bndflx_apply

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   wiso:0e:0001 record / replay of lnd_bndcon (see the module description for the file layout and kstep).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine land_bndcon_write(kstep, nstpyear, path)

          use netcdf, only: nf90_put_var

          integer(ip),      intent(in) :: kstep      !< absolute atmospheric step of the land state
          integer(ip),      intent(in) :: nstpyear   !< atmospheric steps per year (360*iatm)
          character(len=*), intent(in) :: path       !< directory, with trailing "/"

          integer(ip) :: year, irec, f
          real(dblp)  :: fld(nlon,nlat)

          year = lbnd_year(kstep, nstpyear)
          irec = lbnd_rec(kstep, nstpyear)

          if (year /= wr_year) then
            if (wr_ncid >= 0) call lbnd_close(wr_ncid, wr_fname)
            call lbnd_create(lbnd_filename(path, year), nstpyear)
            wr_year = year
          endif

          call lbnd_check(nf90_put_var(wr_ncid, wr_timeid, [real(kstep,dblp)*real(DAYS_PER_YEAR,dblp)                  &
                                       /real(nstpyear,dblp)], start=[irec], count=[1]), "put time", wr_fname)
          do f = 1, N_LND_BNDCON
            if (wr_varid(f) < 0) cycle
            fld(:,:) = transpose(lnd_bndcon(:,:,f))
            call lbnd_check(nf90_put_var(wr_ncid, wr_varid(f), fld, start=[1,1,irec], count=[nlon,nlat,1]),          &
                            "put "//trim(lbnd_name(f)), wr_fname)
          enddo

        end subroutine land_bndcon_write

        subroutine land_bndflx_write(kstep, nstpyear)

          use netcdf, only: nf90_put_var

          integer(ip), intent(in) :: kstep      !< absolute atmospheric step in which the fluxes were computed
          integer(ip), intent(in) :: nstpyear   !< atmospheric steps per year (360*iatm)

          integer(ip) :: irec, f, g
          real(dblp)  :: fld(nlon,nlat)

          if (wr_ncid < 0 .or. lbnd_year(kstep, nstpyear) /= wr_year) then
            write(*,*) "land_bndflx_write: no record file open for step ", kstep, " (land_bndcon_write first)"
            stop 1
          endif
          irec = lbnd_rec(kstep, nstpyear)
          do f = 1, N_LND_BNDFLX
            g = N_LND_BNDCON + f
            if (wr_varid(g) < 0) cycle
            fld(:,:) = transpose(lnd_bndflx(:,:,f))
            call lbnd_check(nf90_put_var(wr_ncid, wr_varid(g), fld, start=[1,1,irec], count=[nlon,nlat,1]),          &
                            "put "//trim(lbnd_name(g)), wr_fname)
          enddo

        end subroutine land_bndflx_write

        subroutine land_bndcon_read(kstep, nstpyear, path, wiso, fluxes)

          integer(ip),      intent(in) :: kstep      !< absolute atmospheric step of the land state
          integer(ip),      intent(in) :: nstpyear   !< atmospheric steps per year (360*iatm)
          character(len=*), intent(in) :: path       !< directory, with trailing "/"
          logical,          intent(in) :: wiso       !< the isotope species of the stores are wanted
          logical, optional, intent(in) :: fluxes    !< also read the fluxes of the step into lnd_bndflx (0e:0002)

          logical :: want_flux

          want_flux = .false.
          if (present(fluxes)) want_flux = fluxes
          call lbnd_read_record(lbnd_filename(path, lbnd_year(kstep, nstpyear)), lbnd_rec(kstep, nstpyear),           &
                                nstpyear, .false., wiso, want_flux)

        end subroutine land_bndcon_read

        subroutine land_bndcon_read_clim(kstep, nstpyear, fname, wiso, fluxes)

          integer(ip),      intent(in) :: kstep      !< absolute atmospheric step; only its step of the year is used
          integer(ip),      intent(in) :: nstpyear   !< atmospheric steps per year (360*iatm)
          character(len=*), intent(in) :: fname      !< climatology file (nstpyear records)
          logical,          intent(in) :: wiso       !< the isotope species of the stores are wanted
          logical, optional, intent(in) :: fluxes    !< also read the fluxes of the step into lnd_bndflx (0e:0002)

          logical :: want_flux

          want_flux = .false.
          if (present(fluxes)) want_flux = fluxes
          call lbnd_read_record(fname, lbnd_rec(kstep, nstpyear), nstpyear, .true., wiso, want_flux)

        end subroutine land_bndcon_read_clim

        subroutine land_bndcon_sync()

          use netcdf, only: nf90_sync

          if (wr_ncid >= 0) call lbnd_check(nf90_sync(wr_ncid), "sync", wr_fname)

        end subroutine land_bndcon_sync

        subroutine land_bndcon_close()

          if (wr_ncid >= 0) call lbnd_close(wr_ncid, wr_fname)
          if (rd_ncid >= 0) call lbnd_close(rd_ncid, rd_fname)
          wr_year = -huge(1_ip)
          rd_fname = ""

        end subroutine land_bndcon_close

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   File creation (io_nc for the global attributes and the axes, then the variables with netCDF calls).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine lbnd_create(fname, nstpyear)

          use netcdf,               only: nf90_open, nf90_redef, nf90_enddef, nf90_def_dim, nf90_def_var,                 &
                                          nf90_inq_dimid, nf90_put_att, NF90_WRITE, NF90_DOUBLE, NF90_UNLIMITED
          use io_nc_mod,            only: IO_NC_FILE, IO_NC_AXIS
          use global_constants_mod, only: rad_to_deg
          use comatm,               only: phi

          character(len=*), intent(in) :: fname
          integer(ip),      intent(in) :: nstpyear

          type(IO_NC_FILE) :: nc_file
          type(IO_NC_AXIS) :: ax_lon, ax_lat
          integer(ip)      :: j, f, dimid_lon, dimid_lat, dimid_time
          real(dblp)       :: lons(nlon), lats(nlat)
          real(dblp)       :: lon_edges(nlon+1), lat_edges(nlat+1), lon_bnds(2,nlon), lat_bnds(2,nlat)
          character(len=8) :: csteps

          write(csteps,'(i0)') nstpyear
          call nc_file%init(FileName=fname, OPT_netCDF4=.false.,                                                         &
                            OPT_TitleFile="iLOVECLIM land surface state seen by ECBilt (T21), record mode, "             &
                                          //trim(csteps)//" steps per year")
          do j = 1, nlon
            lons(j) = 360.0_dblp*real(j-1,dblp)/real(nlon,dblp)
          enddo
          lats(:) = phi(:)*rad_to_deg

          ! cell bounds computed as in atmoutp0 and ocean_bndcon_mod: mid-points, end cells extrapolated by half a spacing
          do j = 2, nlat
            lat_edges(j) = lats(j-1) - (lats(j-1) - lats(j))/2.0_dblp
          enddo
          lat_edges(1)      = lats(1) - (lat_edges(3) - lat_edges(2))/2.0_dblp
          lat_edges(nlat+1) = lats(nlat) + (lat_edges(nlat) - lat_edges(nlat-1))/2.0_dblp
          do j = 2, nlon
            lon_edges(j) = lons(j-1) - (lons(j-1) - lons(j))/2.0_dblp
          enddo
          lon_edges(1)      = lons(1) - (lon_edges(3) - lon_edges(2))/2.0_dblp
          lon_edges(nlon+1) = lons(nlon) + (lon_edges(nlon) - lon_edges(nlon-1))/2.0_dblp
          lat_bnds(1,:) = lat_edges(1:nlat)
          lat_bnds(2,:) = lat_edges(2:nlat+1)
          lon_bnds(1,:) = lon_edges(1:nlon)
          lon_bnds(2,:) = lon_edges(2:nlon+1)

          call ax_lon%init("lon", OPT_vals_to_write1D=lons, OPT_AxisUnit="degrees_east", OPT_LongName="longitude",       &
                           OPT_StdName="longitude", OPT_Axis="X", OPT_bounds=lon_bnds)
          call ax_lat%init("lat", OPT_vals_to_write1D=lats, OPT_AxisUnit="degrees_north", OPT_LongName="latitude",       &
                           OPT_StdName="latitude", OPT_Axis="Y", OPT_bounds=lat_bnds)
          call ax_lon%wrte(fname)
          call ax_lat%wrte(fname)

          ! time (double, own definition: the axis of io_nc is written through ncio in single precision) and fields
          call lbnd_check(nf90_open(trim(fname), NF90_WRITE, wr_ncid), "open for writing", fname)
          wr_fname = fname
          call lbnd_check(nf90_redef(wr_ncid), "redef", fname)
          call lbnd_check(nf90_inq_dimid(wr_ncid, "lon", dimid_lon), "dimension lon", fname)
          call lbnd_check(nf90_inq_dimid(wr_ncid, "lat", dimid_lat), "dimension lat", fname)
          call lbnd_check(nf90_def_dim(wr_ncid, "time", NF90_UNLIMITED, dimid_time), "define time", fname)
          call lbnd_check(nf90_def_var(wr_ncid, "time", NF90_DOUBLE, [dimid_time], wr_timeid), "define time", fname)
          call lbnd_check(nf90_put_att(wr_ncid, wr_timeid, "units", LBNDCON_TIME_UNITS), "time units", fname)
          call lbnd_check(nf90_put_att(wr_ncid, wr_timeid, "calendar", "360_day"), "time calendar", fname)
          call lbnd_check(nf90_put_att(wr_ncid, wr_timeid, "standard_name", "time"), "time standard_name", fname)
          call lbnd_check(nf90_put_att(wr_ncid, wr_timeid, "long_name", "time of the land state (start of the "       &
                                       //"atmospheric step)"), "time long_name", fname)
          call lbnd_check(nf90_put_att(wr_ncid, wr_timeid, "axis", "T"), "time axis", fname)

          wr_varid(:) = -1
          do f = 1, N_LBND_VARS
            if (.not. lbnd_active(f, lnd_bndcon_wiso, .true.)) cycle
            call lbnd_check(nf90_def_var(wr_ncid, trim(lbnd_name(f)), NF90_DOUBLE, [dimid_lon, dimid_lat, dimid_time],  &
                                         wr_varid(f)), "define "//trim(lbnd_name(f)), fname)
            call lbnd_check(nf90_put_att(wr_ncid, wr_varid(f), "long_name", trim(lbnd_lname(f))), "long_name", fname)
            call lbnd_check(nf90_put_att(wr_ncid, wr_varid(f), "units", trim(lbnd_unit(f))), "units", fname)
            if (len_trim(lbnd_stdname(f)) > 0)                                                                            &
              call lbnd_check(nf90_put_att(wr_ncid, wr_varid(f), "standard_name", trim(lbnd_stdname(f))),              &
                              "standard_name", fname)
            if (f > N_LND_BNDCON) then
              call lbnd_check(nf90_put_att(wr_ncid, wr_varid(f), "comment", "computed by ec_fluxes(nld) in the step "  &
                                           //"of this record, used by the atmosphere in the next step"), "comment", fname)
            endif
            call lbnd_check(nf90_put_att(wr_ncid, wr_varid(f), "cell_methods", "area: mean where land"),               &
                            "cell_methods", fname)
          enddo
          call lbnd_check(nf90_enddef(wr_ncid), "enddef", fname)

        end subroutine lbnd_create

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Reading (netCDF calls; the file stays open while its records are read).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        subroutine lbnd_read_record(fname, irec, nstpyear, is_clim, wiso, fluxes)

          use netcdf, only: nf90_open, nf90_get_var, nf90_inq_varid, nf90_inq_dimid, nf90_inquire_dimension,           &
                            NF90_NOWRITE, NF90_NOERR

          character(len=*), intent(in) :: fname      !< file to read from
          integer(ip),      intent(in) :: irec       !< record (step of the year)
          integer(ip),      intent(in) :: nstpyear   !< atmospheric steps per year
          logical,          intent(in) :: is_clim    !< .true.: the file must hold exactly nstpyear records
          logical,          intent(in) :: wiso       !< the isotope species of the stores are wanted
          logical,          intent(in) :: fluxes     !< the fluxes are wanted too (lnd_bndflx)

          integer(ip) :: f, dimid, nlo, nla, status
          real(dblp)  :: fld(nlon,nlat)

          if (fname /= rd_fname .or. (fluxes .and. .not. rd_fluxes)) then
            if (rd_ncid >= 0) call lbnd_close(rd_ncid, rd_fname)
            call lbnd_check(nf90_open(trim(fname), NF90_NOWRITE, rd_ncid), "open for reading", fname)
            rd_fname = fname
            call lbnd_check(nf90_inq_dimid(rd_ncid, "lon", dimid), "dimension lon", fname)
            call lbnd_check(nf90_inquire_dimension(rd_ncid, dimid, len=nlo), "dimension lon", fname)
            call lbnd_check(nf90_inq_dimid(rd_ncid, "lat", dimid), "dimension lat", fname)
            call lbnd_check(nf90_inquire_dimension(rd_ncid, dimid, len=nla), "dimension lat", fname)
            if (nlo /= nlon .or. nla /= nlat) then
              write(*,*) "land_bndcon_read: ", trim(fname), " is not on the ", nlon, " x ", nlat, " (lon, lat) grid"
              stop 1
            endif
            call lbnd_check(nf90_inq_dimid(rd_ncid, "time", dimid), "dimension time", fname)
            call lbnd_check(nf90_inquire_dimension(rd_ncid, dimid, len=rd_nrec), "dimension time", fname)
            if (is_clim .and. rd_nrec /= nstpyear) then
              write(*,*) "land_bndcon_read: climatology file ", trim(fname), " has ", rd_nrec, " records instead of ",   &
                         nstpyear, " (360*iatm)"
              stop 1
            endif
            rd_varid(:) = -1
            do f = 1, N_LBND_VARS
              if (.not. lbnd_active(f, wiso, fluxes)) cycle
              status = nf90_inq_varid(rd_ncid, trim(lbnd_name(f)), rd_varid(f))
              if (status /= NF90_NOERR) then
                write(*,*) "land_bndcon_read: no variable ", trim(lbnd_name(f)), " in ", trim(fname)
                if (f > N_LND_BNDCON) then
                  write(*,*) "                  land_replay_fluxes needs a record made with wiso:0e:0002 or later"
                  if (f > N_LND_BNDCON + LBNDFLX_NFIX + 1) then
                    write(*,*) "                  and, with WISO = 1, a record run with WISO = 1"
                  endif
                else if (f > LBNDCON_NFIX .and. wiso) then
                  write(*,*) "                  land_iso_mode = 'bucket' needs a record run with WISO = 1 and 'bucket'"
                endif
                stop 1
              endif
            enddo
            rd_fluxes = fluxes
          endif

          if (irec > rd_nrec) then
            write(*,*) "land_bndcon_read: record ", irec, " not in ", trim(fname), " (", rd_nrec, " records).",          &
                       " Was the recording complete for this year, with the same iatm?"
            stop 1
          endif

          do f = 1, N_LBND_VARS
            if (rd_varid(f) < 0) cycle
            if (f > N_LND_BNDCON .and. .not. fluxes) cycle
            call lbnd_check(nf90_get_var(rd_ncid, rd_varid(f), fld, start=[1,1,irec], count=[nlon,nlat,1]),          &
                            "get "//trim(lbnd_name(f)), fname)
            if (f <= N_LND_BNDCON) then
              lnd_bndcon(:,:,f) = transpose(fld(:,:))
            else
              lnd_bndflx(:,:,f-N_LND_BNDCON) = transpose(fld(:,:))
            endif
          enddo

        end subroutine lbnd_read_record

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo   Helpers: fields in use, names and metadata, year / record of a step, file name of a year, error check.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

        pure function lbnd_active(f, wiso, fluxes) result(active)
          integer(ip), intent(in) :: f       !< variable index (state 1..N_LND_BNDCON, then fluxes)
          logical,     intent(in) :: wiso    !< the isotope species of the stores are in use
          logical,     intent(in) :: fluxes  !< the flux variables are in use (all their species: ec_fluxes has them)
          logical                 :: active
          if (f > N_LND_BNDCON) then
            active = fluxes
          else
            active = (f <= LBNDCON_NFIX) .or. (f == lbnd_bmoisg(1_ip)) .or. (f == lbnd_dsnow(1_ip)) .or. wiso
          endif
        end function lbnd_active

        pure function lbnd_species(f) result(k)
          integer(ip), intent(in) :: f       !< field index > LBNDCON_NFIX
          integer(ip)             :: k
          k = modulo(f - LBNDCON_NFIX - 1_ip, nwisos) + 1_ip
        end function lbnd_species

        function lbnd_name(f) result(vname)
          integer(ip), intent(in) :: f
          character(len=16)       :: vname
          if (f > N_LND_BNDCON) then
            select case (f - N_LND_BNDCON)
            case (LBNDFLX_HFLUX)
              vname = "hfluxn"
            case (LBNDFLX_EFLUX)
              vname = "efluxn"
            case default
              vname = "evapn"
              if (f - N_LND_BNDCON - LBNDFLX_NFIX > 1) vname = "evapn_"//LBNDCON_SNAME(f-N_LND_BNDCON-LBNDFLX_NFIX-1)
            end select
            return
          endif
          select case (f)
          case (LBNDCON_TLAND)
            vname = "tland"
          case (LBNDCON_ALB)
            vname = "alblbm"
          case (LBNDCON_BMOISM)
            vname = "bmoism"
          case default
            if (f - LBNDCON_NFIX <= nwisos) then
              vname = "bmoisg"
            else
              vname = "dsnow"
            endif
            if (lbnd_species(f) > 1) vname = trim(vname)//"_"//LBNDCON_SNAME(lbnd_species(f)-1)
          end select
        end function lbnd_name

        function lbnd_lname(f) result(lname)
          integer(ip), intent(in) :: f
          character(len=80)       :: lname
          if (f > N_LND_BNDCON) then
            select case (f - N_LND_BNDCON)
            case (LBNDFLX_HFLUX)
              lname = "sensible heat flux from the land surface, upward"
            case (LBNDFLX_EFLUX)
              lname = "latent heat flux from the land surface, upward"
            case default
              lname = "evaporation from the land surface (water equivalent)"
              if (f - N_LND_BNDCON - LBNDFLX_NFIX > 1) lname = trim(lname)//", species "                              &
                                   //LBNDCON_SNAME(f-N_LND_BNDCON-LBNDFLX_NFIX-1)//" (ratio times water)"
            end select
            return
          endif
          select case (f)
          case (LBNDCON_TLAND)
            lname = "land surface temperature"
          case (LBNDCON_ALB)
            lname = "land surface albedo"
          case (LBNDCON_BMOISM)
            lname = "soil water capacity (bucket depth)"
          case default
            if (f - LBNDCON_NFIX <= nwisos) then
              lname = "soil water (bucket content)"
            else
              lname = "snow on land, water equivalent"
            endif
            if (lbnd_species(f) > 1) lname = trim(lname)//", species "//LBNDCON_SNAME(lbnd_species(f)-1)          &
                                             //" (ratio times water)"
          end select
        end function lbnd_lname

        function lbnd_unit(f) result(unit)
          integer(ip), intent(in) :: f
          character(len=8)        :: unit
          if (f > N_LND_BNDCON) then
            if (f - N_LND_BNDCON <= LBNDFLX_NFIX) then
              unit = "W m-2"
            else
              unit = "m s-1"
            endif
            return
          endif
          select case (f)
          case (LBNDCON_TLAND)
            unit = "K"
          case (LBNDCON_ALB)
            unit = "1"
          case default
            unit = "m"
          end select
        end function lbnd_unit

        function lbnd_stdname(f) result(stdname)
          integer(ip), intent(in) :: f
          character(len=40)       :: stdname
          stdname = ""
          if (f == LBNDCON_TLAND)    stdname = "surface_temperature"
          if (f == LBNDCON_ALB)      stdname = "surface_albedo"
          if (f == lbnd_dsnow(1_ip)) stdname = "lwe_thickness_of_surface_snow_amount"
          if (f == N_LND_BNDCON + LBNDFLX_HFLUX) stdname = "surface_upward_sensible_heat_flux"
          if (f == N_LND_BNDCON + LBNDFLX_EFLUX) stdname = "surface_upward_latent_heat_flux"
        end function lbnd_stdname

        function lbnd_year(kstep, nstpyear) result(year)
          integer(ip), intent(in) :: kstep, nstpyear
          integer(ip)             :: year
          year = (kstep - modulo(kstep, nstpyear)) / nstpyear   ! floor(kstep/nstpyear), also for kstep < 0
        end function lbnd_year

        function lbnd_rec(kstep, nstpyear) result(irec)
          integer(ip), intent(in) :: kstep, nstpyear
          integer(ip)             :: irec
          irec = modulo(kstep, nstpyear) + 1_ip
        end function lbnd_rec

        function lbnd_filename(path, year) result(fname)
          character(len=*), intent(in) :: path
          integer(ip),      intent(in) :: year
          character(len=str_len)       :: fname
          character(len=8) :: cyear
          if (year >= 0) then
            write(cyear,'(i6.6)') year
          else
            write(cyear,'("m",i6.6)') -year
          endif
          fname = trim(path)//LBNDCON_FILE_ROOT//trim(cyear)//'.nc'
        end function lbnd_filename

        subroutine lbnd_close(ncid, fname)
          use netcdf, only: nf90_close
          integer(ip),      intent(inout) :: ncid
          character(len=*), intent(in)    :: fname
          call lbnd_check(nf90_close(ncid), "close", fname)
          ncid = -1
        end subroutine lbnd_close

        subroutine lbnd_check(status, what, fname)
          use netcdf, only: NF90_NOERR, nf90_strerror
          integer(ip),      intent(in) :: status
          character(len=*), intent(in) :: what, fname
          if (status /= NF90_NOERR) then
            write(*,*) "land_bndcon: ", trim(what), " failed on ", trim(fname), ": ", trim(nf90_strerror(status))
            stop 1
          endif
        end subroutine lbnd_check

      end module land_bndcon_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
