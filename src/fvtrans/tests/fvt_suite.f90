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
!      PROGRAM: [fvt_suite]
!
!>     @brief Evaluation suite of the FV transport, FV schemes only (ROADMAP step 1.1, wiso:1c:0001, wiso:1f:0003).
!
!      DESCRIPTION:
!>     Usage: fvt_suite nlat nlon nstep mid|start outdir (cases, schemes and outputs: see fvt_suite_mod).
!!     A host model adds its own schemes by calling fvt_suite_run with ext_names, ext_init, ext_step (in iLOVECLIM:
!!     tools/src/fvtrans_tests/fvt_suite_ecbilt, with the current ECBilt spectral chain).
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

      program fvt_suite

        use fvt_suite_mod, only: fvt_suite_run

        implicit none

        call fvt_suite_run('fvt_suite')

      end program fvt_suite

!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
!      The End of All Things (op. cit.)
!-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
