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
"""Make a 3D cold-start file of the CLIO ocean isotopes from the salinity (ocn_init_mode = 'file'; wiso:3b:0013).

A SURROGATE, for tests: the isotopes are set as linear functions of the salinity of a CLIO state,
    d18O   = a18 * (S - S0)            permil
    d-exc  = ad  * (S - S0)            permil      (dD = 8 d18O + d-exc)
    17O-exc= a17 * (S - S0)            per meg
so that the field has the ocean's full 3D structure and the four tracers differ from each other. The defaults
(0.5 permil/psu, -2 permil/psu, 10 per meg/psu, S0 = 34.7) are of a plausible order for d18O only; they are not a
climatology. The salinity is read from an ocean isotope restart (variable 'salinity', i, j, k, written by every WISOOCN = 1
run as restartdata/resYYYYYY/wisoocn_restartYYYYYY.nc), so the file is on the CLIO grid by construction.

Output: d18o, dexc, o17exc with dimensions (k, j, i) (Fortran order i, j, k as in the model), NaN where the salinity is
below --smin (land cells; the model then uses the namelist values).

Usage: make_wisoocn_init.py OUT.nc wisoocn_restartYYYYYY.nc [--a18 0.5] [--ad -2] [--a17 10] [--s0 34.7] [--smin 1]
"""
import argparse

import numpy as np
import netCDF4 as nc


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('out')
    p.add_argument('restart')
    p.add_argument('--a18', type=float, default=0.5, help='d18O slope, permil/psu')
    p.add_argument('--ad', type=float, default=-2.0, help='d-excess slope, permil/psu')
    p.add_argument('--a17', type=float, default=10.0, help='17O-excess slope, per meg/psu')
    p.add_argument('--s0', type=float, default=34.7, help='reference salinity, psu')
    p.add_argument('--smin', type=float, default=1.0, help='salinity below which a cell is land (NaN)')
    a = p.parse_args()

    with nc.Dataset(a.restart) as f:
        s = np.array(f.variables['salinity'][:], dtype='f8')        # netCDF order (k, j, i)
        dims = f.variables['salinity'].dimensions
    if len(dims) != 3:
        raise SystemExit(f"salinity has dimensions {dims}, 3 expected")
    land = ~np.isfinite(s) | (s < a.smin) | (np.abs(s) > 1.0e10)
    ds = np.where(land, np.nan, s - a.s0)

    with nc.Dataset(a.out, 'w') as g:
        g.description = ('Surrogate cold start of the CLIO ocean isotopes, linear in the salinity of ' + a.restart +
                         f' (a18 = {a.a18} permil/psu, ad = {a.ad} permil/psu, a17 = {a.a17} per meg/psu, '
                         f'S0 = {a.s0}); for tests, not a climatology (wiso:3b:0013)')
        for name, n in zip(('k', 'j', 'i'), s.shape):
            g.createDimension(name, n)
        for name, coef, units in (('d18o', a.a18, 'permil'), ('dexc', a.ad, 'permil'), ('o17exc', a.a17, 'per meg')):
            v = g.createVariable(name, 'f8', ('k', 'j', 'i'))
            v.units = units
            v[:] = coef*ds
    n_ocean = int((~land).sum())
    print(f"{a.out}: {n_ocean} ocean cells of {s.size}; d18o {np.nanmin(a.a18*ds):.3f} to {np.nanmax(a.a18*ds):.3f} "
          "permil")


if __name__ == '__main__':
    main()
