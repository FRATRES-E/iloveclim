#!/usr/bin/env python3
# -----------------------------------------------------------------------------------------------------------------------------
#   Copyright 2026 Didier M. Roche (a.k.a. dmr) | iLOVECLIM / FRATRES coding group
#
#   Licensed under the Apache License, Version 2.0 (the "License");
#   you may not use this file except in compliance with the License.
#   You may obtain a copy of the License at
#
#       http://www.apache.org/licenses/LICENSE-2.0
#
#   Unless required by applicable law or agreed to in writing, software
#   distributed under the License is distributed on an "AS IS" BASIS,
#   WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
#   See the License for the specific language governing permissions and
#   limitations under the License.
# -----------------------------------------------------------------------------------------------------------------------------
"""Yearly isotope budget of the coupled system: atmosphere + land + ocean (wiso:3b:0016).

Reads, for one species, the monthly budget files of the three components in outputdata/globals/
    wisobudget_<w>[fini].txt       ECBilt atmosphere (X_end, W_end: species and water, mm, global means)
    wisolbm_budget_<w>[fini].txt   LBM land (L_end, W_end)
    wisoocn_budget_<r>.txt         CLIO ocean (O = sum (R - 1) V and its terms, permil.mm)
and writes, per year (from the end of the first complete year), the inventories as species minus water in permil.mm
(global means over the Earth): A = 1000 (X - W), L = 1000 (L - W), O, the total T = A + L + O and its change dT, with
the terms of the ocean budget that are not exchanges inside the three components:
    SN + LC   snow captured on sea ice (snowfall ratio) and returned (local ratio): Q3a, no isotope store in the snow
    FW - Fa   fwat received by CLIO minus fwat given by the coupler: regridding (Rcp) and the rho0 conversion (O69)
    res       dT - (SN + LC) - (FW - Fa): the non-conservation left in the three components together.
The atmosphere and land budgets close to ~1e-13 of their inventories (their R terms); res should be small against
SN + LC.
The three files are aligned month by month from the start of the run (the atmosphere and land label the years from 1,
the ocean with the model year), and the years are labelled as in the ocean file. The atmosphere and land files need
the full-precision format of wiso:3b:0016 (es23.14): with the older es13.4 the inventories are known to ~0.01 mm only.

Usage: wiso_system_budget.py GLOBALS_DIR SPECIES [--fini SUFFIX]    (SPECIES: 17, 18 or 2h; 16 for the check)
"""
import argparse
import os

import numpy as np


def load(path):
    if not os.path.exists(path):
        raise SystemExit(f"not found: {path}")
    return np.loadtxt(path, comments='#', ndmin=2)


def year_end(d, col):
    """value of column col at the last line of each year (year in column 0)"""
    out = {}
    for row in d:
        out[int(row[0])] = row[col]
    return out


def year_sum(d, col):
    out = {}
    for row in d:
        out[int(row[0])] = out.get(int(row[0]), 0.0) + row[col]
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('globals_dir')
    p.add_argument('species', choices=['16', '17', '18', '2h'])
    p.add_argument('--fini', default='', help='suffix of the atmosphere and land files (fini), if any')
    a = p.parse_args()

    g = a.globals_dir
    atm = load(os.path.join(g, f"wisobudget_w{a.species}{a.fini}.txt"))
    lnd = load(os.path.join(g, f"wisolbm_budget_w{a.species}{a.fini}.txt"))
    ocn = load(os.path.join(g, f"wisoocn_budget_r{a.species}.txt"))

    # columns: atmosphere year month nstep X_end dX E Pls Pcv Rtr Rmo Rcv Rot R eps W_end Rw
    #          land       year month nstep L_end B_end S_end dL P E Q R eps W_end Rw Pw
    #          ocean      year month O dO SRF BOT DER RES FW SN LC chk Fa Fo Rcp
    n = min(len(atm), len(lnd), len(ocn))
    if n < len(ocn) or n < len(atm) or n < len(lnd):
        print(f"# months: atmosphere {len(atm)}, land {len(lnd)}, ocean {len(ocn)}; the first {n} used")
    atm, lnd, ocn = atm[:n].copy(), lnd[:n].copy(), ocn[:n].copy()
    if np.any(atm[:, 1] != ocn[:, 1]) or np.any(lnd[:, 1] != ocn[:, 1]):
        print("# WARNING: the months of the three files do not match line by line")
    atm[:, 0] = ocn[:, 0]
    lnd[:, 0] = ocn[:, 0]
    aX, aW = year_end(atm, 3), year_end(atm, 14)
    lL, lW = year_end(lnd, 3), year_end(lnd, 12)
    oO = year_end(ocn, 2)
    sn, lc = year_sum(ocn, 9), year_sum(ocn, 10)
    fw, fa = year_sum(ocn, 8), year_sum(ocn, 12)

    years = sorted(set(aX) & set(lL) & set(oO))
    last = {}
    for row in ocn:
        last[int(row[0])] = int(row[1])
    years = [y for y in years if last[y] == 12]          # complete years only
    print(f"# species {a.species}: permil.mm (species minus water), global means over the Earth")
    print(f"# {'year':>6} {'A':>14} {'L':>14} {'O':>14} {'T':>14} {'dT':>12} {'SN+LC':>12} {'FW-Fa':>12} {'res':>12}")
    prev = None
    for y in years:
        A = 1000.0*(aX[y] - aW[y])
        L = 1000.0*(lL[y] - lW[y])
        O = oO[y]
        T = A + L + O
        if prev is None:
            print(f"  {y:6d} {A:14.6f} {L:14.6f} {O:14.6f} {T:14.6f}")
        else:
            dT = T - prev
            ext = sn[y] + lc[y]
            rg = fw[y] - fa[y]
            print(f"  {y:6d} {A:14.6f} {L:14.6f} {O:14.6f} {T:14.6f} {dT:12.5f} {ext:12.5f} {rg:12.5f} "
                  f"{dT - ext - rg:12.5f}")
        prev = T


if __name__ == '__main__':
    main()
