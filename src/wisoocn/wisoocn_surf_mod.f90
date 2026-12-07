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
!      MODULE: [wisoocn_surf_mod]
!
!>     @brief Surface isotope amounts of the CLIO ocean (WISOOCN = 1, wiso:3b:0014): data only.
!
!      DESCRIPTION:
!
!>     Tracer order r16, r17, r18, r2h (n = ns - io_wiso0).
!!       wo_fwat, wo_hnplbq: the species amounts of fwat and hnplbq (kg m-2 day-1), set by ec_co2oc (regridded as the
!!         water; the snow cleared where the water's snow is clipped).
!!       wo_sfw, wo_ssn, wo_slc: per cell and CLIO step, species minus water amounts of the freshwater entering the ocean
!!         (kg m-2 step-1), split into fwat, snow captured on sea ice and water at the local surface ratio; set by thersf,
!!         summed by wisoocn_budget_mod.
!!     Kept apart from wisoocn_mod and wisoocn_budget_mod so that both can use them (no circular module dependency).
!
!      REFERENCES: ROADMAP D73, 3b:0014.
!
!      LOCATION: src/wisoocn, component wisoocn (activated_by WISOOCN), moved from src/clio in wiso:3b:0024.
!
!      AUTHORS: dmr&clo
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      module wisoocn_surf_mod

#if ( WISOOCN == 1 )

        use global_constants_mod, only: dblp=>dp
        use para0_mod,            only: imax, jmax, ns_wiso

        implicit none

        public

        real(dblp), dimension(imax, jmax, ns_wiso), save :: wo_fwat = 0.0_dblp, wo_hnplbq = 0.0_dblp
        real(dblp), dimension(imax, jmax, ns_wiso), save :: wo_sfw  = 0.0_dblp, wo_ssn = 0.0_dblp, wo_slc = 0.0_dblp

#endif

      end module wisoocn_surf_mod

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
