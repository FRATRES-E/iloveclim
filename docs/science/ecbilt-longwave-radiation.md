# ECBilt longwave radiation: input files and their provenance

This page documents the longwave radiation (LWR) scheme of ECBilt as it is
fed by its two binary input files, `lwrref.dat` and `lwrcoef.dat`. It covers
where these files come from, how to regenerate them from the archived
reference profiles, what each array means at run time, and the known issues
of the current files.

!!! success "Provenance verified (December 2026)"
    The files `inputs/ecbilt/lwrpar/lwrref.dat` and `lwrcoef.dat` currently in
    use are reproduced **byte for byte** by the legacy generator `write.f`
    applied to the `prof.*` files in `inputs/ecbilt/lwr/`, when compiled
    big-endian (`-fconvert=big-endian -frecord-marker=4`), as the model itself is.

## Overview of the scheme

The scheme is a linearisation, region by region, of a column radiative
transfer model ("KRCM", developed at KNMI / RIVM). It follows the
Green's-function approach of Chou and Neelin. For each of 27 regions, 4
reference months, and clear-sky / unit-overcast conditions, the generator
supplies:

- reference fluxes computed with KRCM for a reference atmosphere: NCEP
  1982–1994 temperature and humidity, ISCCP surface pressure and cloud
  cover, ECHAM4 ozone, and fixed 1990s greenhouse-gas concentrations;
- first-order sensitivities (Green's functions) of these fluxes to
  perturbations of temperature on 18 levels, column water vapour,
  surface temperature (4th-order polynomial) and greenhouse-gas
  concentrations.

At run time each grid cell takes the coefficients of the region it belongs to
and adds up the anomalies relative to that region's reference state.

!!! note "References to verify"
    The scheme is summarised in the LOVECLIM description paper
    (Goosse et al., 2010, *Geosci. Model Dev.*, 3, 603–633). The Green's-function
    method follows Chou & Neelin (1995/1996). The primary KRCM reference has not
    been checked for this page.

## Data flow

```
prof.<region>.<MM>.{ref,reff,gf.tq,gf.ts,gf.q,gf.ghg,gf.o3}   (inputs/ecbilt/lwr/, text)
ccECBILT.asc, berg.dat, fractoc.dat
        │
        ▼   write.f  (+ gpar.cbl, gvar.cbl, greenf0.h), compiled big-endian
        │
        ├── lwrref.dat      ─┐
        ├── lwrcoef.dat     ─┴──► inputdata/  ──► atmphys_mod.f90 (ec_iatmphys / ec_lwaverad)
        ├── lwro3echam4.dat       (not read by the model)
        ├── ecbiltregions.asc     (diagnostic: region map)
        ├── ecbiltberg.grads      (diagnostic: orography)
        └── ccECBILT.dat          (diagnostic: cloud cover, GrADS)
```

The `prof.*` files themselves come from an earlier step: the KRCM
Green's-function calculations, run on the ECHAM 48×96 grid at RIVM
(`wdir=/rivm/users/imagerun/greens/` in `gpar.cbl`). That code is not
archived here. Two of its settings are relevant downstream:
`QFAC=0.85` (precipitable water reduced by 15 % to tune the LW fluxes) and
`sfcem=0.96` (surface emissivity).

## The 27 regions

Index `irn(i,j,nol)` in `lwrref.dat`, with `nol=1` for ocean / sea ice and
`nol=2` for land. Odd indices are sea and even indices are land.

| Index | Region | Profile file stem |
|---|---|---|
| 1 / 2 | 90S–75S sea / land | `prof.90s.75s.{s,l}` |
| 3 / 4 | 75S–60S | `prof.75s.60s.{s,l}` |
| 5 / 6 | 60S–45S | `prof.60s.45s.{s,l}` |
| 7 / 8 | 45S–30S | `prof.45s.30s.{s,l}` |
| 9 / 10 | 30S–15S | `prof.30s.15s.{s,l}` |
| 11 / 12 | 15S–15N | `prof.15s.15n.{s,l}` |
| 13 / 14 | 15N–30N | `prof.15n.30n.{s,l}` |
| 15 / 16 | 30N–45N | `prof.30n.45n.{s,l}` |
| 17 / 18 | 45N–60N | `prof.45n.60n.{s,l}` |
| 19 / 20 | 60N–75N | `prof.60n.75n.{s,l}` |
| 21 / 22 | 75N–90N | `prof.75n.90n.{s,l}` |
| 23 | Antarctica | `prof.antarctica` |
| 24 | Andes | `prof.andes` |
| 25 | Himalaya | `prof.himalaya` |
| 26 | Rocky Mountains | `prof.rockies` |
| 27 | Greenland | `prof.greenland` |

How `write.f` builds the region map:

- Every land cell gets its zonal-band land index.
- A land cell becomes a "mountain" region if the **present-day `berg.dat`
  orography exceeds 1800 m** inside fixed row and column windows (rows counted
  from the south, row 1 ≈ 86°S, row 32 ≈ 86°N):
  Greenland in rows 27–32, Rockies or Himalaya in rows 20–25 (east or west
  of column 32), Andes in rows 9–16, Antarctica in rows 1–7.
- High cells in the gaps between these windows (rows 8, 17–19 and 26, and
  column 32) stay in their zonal-band region.

!!! warning "The region map also drives SW radiation and the temperature diagnostics"
    `irn` is not only an LW index. The same index selects the SW reference
    fluxes (`swrref`, `costref`, `salbref` in `ec_swaverad`). It also selects
    the reference temperature profile `tncep` and `z500ncep`, which
    `ec_tempprofile` uses to build the 18-level temperature anomalies and to
    diagnose the near-surface air temperature, through the lapse rate below
    650 hPa. Changing the region of a cell changes all three.

### Run-time modification by the ice mask

With `IMSK=1`, `update_masq` (`ec_masq_mod.f90`) reclassifies land cells
under the ice mask: type **27** (Greenland) where the ice fraction is above
0.9 outside rows 1–6, except for a box over the Tibetan Plateau, and type
**23** (Antarctica) where the ice fraction is above 0.1 in rows 1–6. Nothing
resets a cell to its zonal-band region once the ice has gone (see
[Known issues](#known-issues)).

## Flux levels and the "level 3" choice

The `prof.*` files hold fluxes on 13 levels: TOA, three levels that are
skipped, 200, 250, 300, 350, 400, 450, 500 and 550 hPa, and the surface. `write.f`
keeps 4 of them in each direction. ECBilt uses 7 flux components:

| k | Component | Used for |
|---|---|---|
| 1 | upward at TOA (OLR) | `ulrad0` |
| 2 | upward at 200 hPa | `ulrad1` (with k=5) |
| 3 | upward at "500 hPa" | `ulrad2` (with k=6) |
| 4 | upward at surface | set to 0; surface emission is computed as $\varepsilon\sigma T_s^4$ |
| 5 | downward at 200 hPa | `ulrad1` |
| 6 | downward at "500 hPa" | `ulrad2` |
| 7 | downward at surface | `dlrads` |

!!! warning "Level 3 mixes 400 hPa and 500 hPa"
    `write.f` hard-codes `lev2=2` and `levc=4`. The program's own (commented-out)
    menu calls this option *"reference fluxes at 400 hPa, coefficients at 500 hPa"*.
    The reference fluxes for k=3 and k=6 are therefore taken at 400 hPa and
    their sensitivities at 500 hPa. This is undocumented elsewhere. It may have
    been a deliberate tuning choice.

## File formats

All fits use `ntype=1` (0 = clear sky, 1 = ECHAM4 cloudy sky at unit
overcast). Fits exist for months 01, 04, 07 and 10 only. Reference profiles
(`.ref`) exist for all 12 months. The text files contain one value per line
in `E20.10`-style notation, read with `d20.14`. Line counts are given per file.

| File | Lines | Content | Read into |
|---|---|---|---|
| `.ref` | text | 5 header lines; 18 levels of (p, T); $p_s$, $T_s$; precipitable water below 500 hPa; $z_{500}$; 12 lines skipped; 20 levels of (p, O₃) | `tncep`, `qancep` (×0.001), `z500ncep`, `pisccp`, `ipl`, O₃ profile |
| `.reff` | 52 | reference fluxes: 13 levels × 2 directions × 2 sky types | `lwrref` |
| `.gf.tq` | 1213 | lines 1–936: temperature Green's functions (13 levels × 18 layers × 2 directions × 2 sky types). Then a header `NPOL for ts 4` followed by 276 lines, starting with the Ts polynomial (Ts fits plus a further 52-line block; inferred from line counts). | `lwrt` (first 936 lines only) |
| `.gf.t` | 1872 | block 1 (936 lines) identical to the first 936 lines of `.gf.tq`; block 2 all zeros | not read |
| `.gf.ts` | 224 | Ts polynomial (4 orders), downward surface (8) and upward (104); Ts × column-water cross-terms (112) | `lwrts`, `lwrqts` |
| `.gf.q` | 104 | column water vapour: linear block, then non-linear block (the latter overwrites the former) | `lwrqa` |
| `.gf.ghg` | 988 | CO₂ (log), CH₄ (√), N₂O (√) and 16 halocarbons (linear) | `lwrghg` |
| `.gf.o3` | 1040 | ozone, 13 levels × 20 layers × 2 directions × 2 sky types | **not read** (the read in `write.f` is commented out and expects a different layout) |

Binary outputs: sequential unformatted, big-endian, 4-byte record markers,
`REAL*4` / `INTEGER*4`.

=== "lwrref.dat (148 336 bytes)"

    | Record | Arrays |
    |---|---|
    | 1 | `irn(32,64,2)`, `ipl(27)`, `pisccp(27)` [Pa], `pncep(17)` [Pa], `z500ncep(27,12)` |
    | 2 | `tncep(19,27,12)` [K; levels 1–17 = NCEP 10…1000 hPa, 18 = T2m, 19 = Ts], `qancep(27,12)`, `ghgipcc(19)`, `ccisccp(32,64,12)` |
    | 3 | `lwrref(7,27,4,0:1)` |

=== "lwrcoef.dat (278 216 bytes)"

    | Record | Arrays |
    |---|---|
    | 1 | `lwrt(7,18,27,4,0:1)`, `lwrts(7,4,27,4,0:1)`, `lwrqts(7,4,27,4,0:1)`, `lwrqa(7,27,4,0:1)`, `lwrghg(7,19,27,4,0:1)` |

The reference greenhouse-gas vector `ghgipcc` is hard-coded in `write.f`:
356 ppmv CO₂, 1714 ppbv CH₄, 311 ppbv N₂O and the halocarbons. These are
mid-1990s values, not the "1990" given in the source comments.

## Run-time formulation

For a cell in region $r$, reference month $s$ and sky type $c$ (0/1), and for
flux component $k$, the scheme computes the following (`ec_ghgupdate` and
`ec_lwaverad` in `atmphys_mod.f90`).

**Greenhouse-gas update** (whenever the concentrations change):

$$
F^{\mathrm{ghg}}_{k} = F^{\mathrm{ref}}_{k}
 + g_{k,1}\big[\alpha_{\mathrm{mag}}\ln\tfrac{C}{280} + \ln\tfrac{280}{C_{\mathrm{ref}}}\big]
 + g_{k,2}\big(\sqrt{M}-\sqrt{M_{\mathrm{ref}}}\big)
 + g_{k,3}\big(\sqrt{N}-\sqrt{N_{\mathrm{ref}}}\big)
 + \sum_{m=4}^{19} g_{k,m}\,(x_m - x_{m,\mathrm{ref}})
 + g_{k,4}\,\alpha^{\mathrm{O_3}}_{h}\,(\mathrm{O_3}-25)
$$

where $\alpha^{\mathrm{O_3}}_{h} = 153.6$ (SH) or $201.2$ (NH).

**Per grid cell and time step:**

$$
F_{k} = F^{\mathrm{ghg}}_{k} + a_{k}\,\delta q
 + \sum_{m<\mathrm{ipl}} t_{k,m}\,\Delta T_m + t_{k,18}\,\Delta T_{2\mathrm{m}}
 + \sum_{n=1}^{4}\big(p_{k,n} + p^{q}_{k,n}\,\delta q\big)\,(T_s - T_{s,\mathrm{ref}})^n
$$

- $\delta q = q_{\mathrm{ref}}^{1/3-e}\,(q^{e} - q_{\mathrm{ref}}^{e})$, with $e$ = `EXPIR`.
  With $e=1/3$ this reduces to $q^{1/3}-q_{\mathrm{ref}}^{1/3}$, the form of the
  non-linear fit in `.gf.q`. Other values of $e$ keep the slope at the reference
  point and change the curvature.
- $\Delta T_m$ are anomalies relative to `tncep` of the reference month. Layers
  below the regional surface are skipped. The coefficient of the lowest layer
  above ground is stored in slot 18 by `write.f` and multiplies the 2 m
  temperature anomaly.
- The month index is a step function, not an interpolation: Dec–Feb use the
  January fits, Mar–May April, Jun–Aug July and Sep–Nov October.
- Clear-sky and overcast fluxes are blended linearly with total cloud cover
  `tcc`.

**Tuning knobs** (`namelistecbilt`) acting on the packed arrays: `AMPWIR`,
`AMPEQIR`, `AMPANIR`, `AMPANIR2` scale `lwrqa` by region; `HPROFTROP`,
`HPROFEQ`, `HPROFW`, `HPROFAN`, `HPROFAN2` scale the reference humidity
`qancep`; `EXPIR` sets the exponent above.

## Regenerating the files

The generator and its helpers live in `tools/src/lwrgen/` *(proposed
location)*:

| File | Role |
|---|---|
| `write.f` | the generator (fixed-form Fortran 77) |
| `gpar.cbl`, `gvar.cbl`, `greenf0.h` | include files: dimensions and Green's-function common blocks |
| `regen_lwr.sh` | builds `write.f` big-endian in a temporary copy of the directory layout it expects, regenerates the files and compares them with a reference set |
| `cmp_lwr.py` | array-by-array comparison of two `lwrref.dat` / `lwrcoef.dat` sets |

```bash
cd tools/src/lwrgen
./regen_lwr.sh <dir with prof.* and ccECBILT.asc> \
               <dir with berg.dat and fractoc.dat> \
               <dir with the lwrref.dat / lwrcoef.dat to compare against>
```

!!! danger "Byte order"
    `write.f` must be compiled with `-fconvert=big-endian -frecord-marker=4`.
    A native little-endian build runs without an error, but it reads `berg.dat`
    as garbage (a short read of a longer record is legal) and writes
    little-endian files that the model cannot use.

!!! tip "Hard-wired paths"
    `write.f` reads `prof.*` and `ccECBILT.asc` from the current directory,
    reads `../../berg.dat` and `../../fractoc.dat`, and writes its outputs to `../`.
    It opens `fractoc.dat` (and `.gf.o3`) without `status='old'`, so a missing
    file is silently created empty. `regen_lwr.sh` checks all inputs before
    running.

## Known issues

1. **CH₄ coefficient copy-paste bug** (`write.f`, line 290):
   `lwrghg(3,2,…) = greenfdch4(3,l,1)` should read `greenfuch4(3,l,1)`. The
   upward "500 hPa" CH₄ sensitivity is replaced by the downward one. The impact
   on the upward 500 hPa flux between PI and LGM CH₄ is a median of
   0.06 W m⁻², a 95th percentile of 0.15 W m⁻² and a maximum of 0.19 W m⁻². It
   affects only `ulrad2`; OLR and surface fluxes are unaffected. The fix is one
   line; `regen_lwr.sh` builds the fixed variant alongside the original.
2. **Reference fluxes at 400 hPa, coefficients at 500 hPa** for flux level 3
   (see above). This is undocumented. Changing it requires regenerating with
   `lev2=4` and retuning.
3. **Ozone.** The ozone Green's functions (`.gf.o3`) were never read. The
   run-time ozone term reuses the CFC-11 coefficient `lwrghg(k,4,…)`, scaled by
   the hard-coded hemispheric factors `alpho3lw`. This is an ad hoc proxy, not a
   fit to ozone.
4. **Static regions.** Regions are defined from present-day orography above
   1800 m. The ice-mask update (`IMSK=1`) only ever switches cells to types 27
   or 23 and never back, so in deglacial runs, cells that become ice-free keep
   ice-sheet radiative and temperature-profile properties. Because `irn` also
   drives SW radiation and the near-surface temperature diagnostic, this goes
   beyond longwave radiation.
5. **Seasonal step function.** The fits are held constant for three months
   rather than interpolated between the four reference months, which can
   produce small jumps at 1 March, 1 June, 1 September and 1 December.

## Verification checks performed

- Byte-for-byte reproduction of both binary files (December 2026).
- `.gf.tq` lines 1–936 are identical to block 1 of `.gf.t`. Block 2 of `.gf.t`
  is entirely zero.
- The temperature Green's functions used for `lwrt` are perturbations at fixed
  humidity. The separate humidity Green's functions in the KRCM framework and
  the additive `lwrqa·δq` term at run time are consistent with this, so the
  water-vapour feedback is **not** counted twice.
- Clear-sky dOLR/dT for Greenland in January is positive in all layers above
  ground (0.02–0.24 W m⁻² K⁻¹, peaking at 500–700 hPa), as expected.
