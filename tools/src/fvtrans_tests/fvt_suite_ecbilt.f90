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

!   Style sheet: v1.0.0 (applied by analogy: standalone programs are not yet covered)

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      PROGRAM: [fvt_suite_ecbilt]
!
!>     @brief Evaluation suite of the FV transport with the current ECBilt chain as baseline (ROADMAP step 1d,
!!            wiso:1d:0002; separate program since wiso:1f:0003).
!
!      DESCRIPTION:
!>     Usage: fvt_suite_ecbilt nlat nlon nstep mid|start outdir (as fvt_suite, src/fvtrans/tests/fvt_suite_mod).
!!     Runs the library suite with two extra density-mode schemes: the spectral baseline fvt_specref_mod (copy of the
!!     ECBilt moisture chain: round trip, clipping, ec_trafluxdiv, ec_hdiff, forward Euler, ec_moisbalance) with
!!     tdifq = 1000 d ('spectral') and without diffusion ('spec_nodif'). Output names as before the split.
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      program fvt_suite_ecbilt

        use global_constants_mod, only: ip, dblp=>dp
        use fvt_grid_mod,         only: fvt_grid_t
        use fvt_suite_mod,        only: fvt_suite_run
        use fvt_specref_mod,      only: spr_t, spr_init, spr_step

        implicit none

        real(dblp), parameter :: SPEC_TDIFQ(2) = [1000.0_dblp, 0.0_dblp]   !< days; 0 = no diffusion

        type(spr_t) :: sr

        call fvt_suite_run('fvt_suite_ecbilt', ['spectral  ', 'spec_nodif'], spec_init, spec_step)

      contains

        subroutine spec_init(g)

          type(fvt_grid_t), intent(in) :: g

          call spr_init(sr, g)

        end subroutine spec_init

        subroutine spec_step(k, q, u, v, div, dt)

          integer(ip), intent(in)    :: k
          real(dblp),  intent(inout) :: q(:,:)
          real(dblp),  intent(in)    :: u(:,:)
          real(dblp),  intent(in)    :: v(:,:)
          real(dblp),  intent(in)    :: div(:,:)
          real(dblp),  intent(in)    :: dt

          call spr_step(sr, q, u, v, div, dt, SPEC_TDIFQ(k))

        end subroutine spec_step

      end program fvt_suite_ecbilt

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
