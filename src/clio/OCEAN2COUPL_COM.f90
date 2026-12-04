!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!   Copyright for initial code Hugues Goosse, Thierry Fichefet, https://www.elic.ucl.ac.be/modx/index.php?id=289
!      Branched from version 1.2

!   Further development:
!   Copyright 2023 Didier M. Roche (a.k.a. dmr)

!   Licensed under the Apache License, Version 2.0 (the "License");
!   you may not use this file except in compliance with the License.
!   You may obtain a copy of the License at

!       http://www.apache.org/licenses/LICENSE-2.0

!   Unless required by applicable law or agreed to in writing, software
!   distributed under the License is distributed on an "AS IS" BASIS,
!   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
!   See the License for the specific language governing permissions and
!   limitations under the License.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
#include "choixcomposantes.h"
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      MODULE OCEAN2COUPL_COM

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

       USE global_constants_mod, ONLY: dblp=>dp, ip
       
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      IMPLICIT NONE
      
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   History
! dmr           Change from 0.0.0: Created a modular version from the initial no-module legacy code
! dmr           Change from 0.1.0: split into gather (here, CLIO -> ocn_bndcon on the T21 grid) and apply (ocean_bndcon_mod,
! dmr                              coupler side). detseaalb, initseaalb, oc2at, ec_shine moved to ocean_bndcon_mod.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      CHARACTER(LEN=5), PARAMETER :: version_mod ="0.2.0"
      

      PRIVATE
      PUBLIC :: ec_oc2co, ec_oc2co_gather
      
      
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr   Tentative list of variables communicated from ocean to atm:
!
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
      
      
      CONTAINS
      
      
      
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
      SUBROUTINE ec_oc2co(ist)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! *** communicate oceanic data to the coupler: gather (CLIO -> ocn_bndcon) then apply (ocn_bndcon -> surface state)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      use ocean_bndcon_mod, only: ocean_bndcon_apply

      implicit none

      integer ist

      call ec_oc2co_gather()
      call ocean_bndcon_apply()

      return
      end

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
      SUBROUTINE ec_oc2co_gather()
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! *** interpolate the CLIO surface fields needed by the atmosphere onto the atmospheric grid (ocn_bndcon)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

!! START_OF_USE_SECTION

      use ocean_bndcon_mod, only: ocn_bndcon, BNDCON_SST, BNDCON_SIC, BNDCON_TSI, BNDCON_HIC, BNDCON_HSN, oc2at


      use para0_mod, only: imax, jmax
      use para_mod,  only:
      use bloc0_mod, only: ks2, scal
      use bloc_mod , only:
      use ice_mod  , only: albq, ts, hgbq, hnbq
#if ( WISOOCN == 1 )
      use comatm,        only: nlat, nlon, iwat16, iwat2h            ! dmr&clo wiso:3b:0016
      use para0_mod,     only: io_of_wiso
      use iso_nml_mod,   only: ocean_iso_mode
      use iso_param_mod, only: ratio_oceanatm
#endif

!! END_OF_USE_SECTION

      implicit none
#if ( WISOOCN == 1 )
      real*8  zwo(nlat,nlon), zro(nlat,nlon)                         ! dmr&clo wiso:3b:0016
      real*8, parameter :: wo_weps = 1.0d-6
      integer nwk
#endif

      integer ix,jy
      real*8 zfld(imax,jmax)

! *** SST

      do ix = 1, imax
        do jy = 1, jmax
          zfld(ix,jy) = scal(ix,jy,ks2,1)
        enddo
      enddo
      call oc2at(zfld,ocn_bndcon(:,:,BNDCON_SST))


! *** ICE fraction

      do ix = 1, imax
        do jy = 1, jmax
          zfld(ix,jy) = 1.0-albq(ix,jy)
        enddo
      enddo
      call oc2at(zfld,ocn_bndcon(:,:,BNDCON_SIC))

! *** STI

      do ix = 1, imax
        do jy = 1, jmax
          zfld(ix,jy) = ts(ix,jy)
        enddo
      enddo
      call oc2at(zfld,ocn_bndcon(:,:,BNDCON_TSI))

! *** hic

      do ix = 1, imax
        do jy = 1, jmax
          zfld(ix,jy) = hgbq(ix,jy)
        enddo
      enddo
      call oc2at(zfld,ocn_bndcon(:,:,BNDCON_HIC))

! *** hsn

      do ix = 1, imax
        do jy = 1, jmax
          zfld(ix,jy) = hnbq(ix,jy)
        enddo
      enddo
      call oc2at(zfld,ocn_bndcon(:,:,BNDCON_HSN))

#if ( WISOOCN == 1 )
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
! dmr&clo wiso:3b:0016 'coupled': the surface ocean ratios of the atmosphere (ratio_oceanatm, used by wiso_evap_split for
!         the open-ocean and sea-ice tiles) from CLIO's top level, every species, regridded as the SST and divided by
!         the regridded weight sum (ratios of partly covered cells); where CLIO gives no ocean weight the value of
!         ocean_ratio_mode set at initialisation is kept. Called at the initialisation (after wisoocn_init) and daily.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
      if (trim(ocean_iso_mode) == 'coupled') then
        zfld(:,:) = 1.0d0
        call oc2at(zfld,zwo)
        do nwk = iwat16, iwat2h
          zfld(:,:) = scal(:,:,ks2,io_of_wiso(nwk))
          call oc2at(zfld,zro)
          where (zwo(:,:) > wo_weps) ratio_oceanatm(:,:,nwk) = zro(:,:)/zwo(:,:)
        enddo
      endif
#endif

      return
      end

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
      END MODULE OCEAN2COUPL_COM
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
