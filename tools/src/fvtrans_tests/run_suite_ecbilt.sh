#!/usr/bin/env bash
#-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|
#  Runs the FV transport evaluation suite with the current ECBilt chain as baseline (fvt_suite_ecbilt) and the plots
#  (ROADMAP step 1d, wiso:1d:0002; wrapper since wiso:1f:0003).
#
#  Usage: ./run_suite_ecbilt.sh <outdir> [--full]
#    Same runs and outputs as src/fvtrans/tests/run_suite.sh, with the spectral baseline ('spectral', 'spec_nodif').
#-----|--1----+----2----+----3----+----4----+----5----+----6----+----7----+----8----+----9----+----0----+----1----+----2----+----3-|

set -euo pipefail

here=$(cd "$(dirname "$0")" && pwd)
make -C "${here}" suite > /dev/null
FVT_SUITE="${here}/fvt_suite_ecbilt" exec "${here}/../../../src/fvtrans/tests/run_suite.sh" "$@"
