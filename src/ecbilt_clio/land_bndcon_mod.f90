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
!!       land_bndcon_apply() : lnd_bndcon -> tsurfn(:,:,nld), albesn(:,:,nld), abmoisg, abmoism, adsnow.
!!       lbnd_bmoisg(k)      : index in lnd_bndcon of the soil water of species k.
!!       lbnd_dsnow(k)       : index in lnd_bndcon of the snow of species k.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module land_bndcon_mod

        use global_constants_mod, only: ip, dblp=>dp
        use comatm,               only: nlat, nlon, nwisos

        implicit none

        private

        public :: lnd_bndcon, lnd_bndcon_wiso
        public :: N_LND_BNDCON, LBNDCON_TLAND, LBNDCON_ALB, LBNDCON_BMOISM
        public :: lbnd_bmoisg, lbnd_dsnow, land_bndcon_apply

! dmr&clo   Fields of lnd_bndcon (third index): three single fields, then soil water and snow per water species.
        integer(ip), parameter :: LBNDCON_TLAND  = 1                  ! land surface temperature        [K]
        integer(ip), parameter :: LBNDCON_ALB    = 2                  ! land surface albedo             [1]
        integer(ip), parameter :: LBNDCON_BMOISM = 3                  ! soil water capacity             [m]
        integer(ip), parameter :: LBNDCON_NFIX   = 3                  ! number of single fields
        integer(ip), parameter :: N_LND_BNDCON   = LBNDCON_NFIX + 2*nwisos   ! + bmoisg, dsnow [m] of each species

! dmr&clo   The land state on the atmospheric grid, as gathered from the land model (or, from 0e:0001, replayed).
        real(dblp), dimension(nlat,nlon,N_LND_BNDCON) :: lnd_bndcon

! dmr&clo   .true. when the isotope species of soil water and snow are filled (land_iso_mode = 'bucket').
        logical :: lnd_bndcon_wiso = .false.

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

      end module land_bndcon_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
