# Tests of the FV transport library (src/fvtrans), ROADMAP step 1.1; self-contained since wiso:1f:0003.
#
#   make                      build the pass/fail test programs
#   make check [COEF=<path>]  build and run them; COEF (optional) is ECBilt's inputdata/coef.dat, used only by
#                             test_fvt_grid for its check against the model's Legendre tables
#   make suite                build the evaluation suite fvt_suite (needs netCDF-Fortran, nf-config)
#   ./run_suite.sh <outdir>   run it at T21, T42, T85 and plot (python3 with numpy, matplotlib, netCDF4)
#
# Nothing outside src/fvtrans is needed: no include path, no host module. Host-model tests (in iLOVECLIM:
# tools/src/fvtrans_tests) build on these sources.
# Flags follow the iLOVECLIM gfortran.options where they matter (double precision default, big-endian unformatted
# with 4-byte record markers), plus the style sheet's -std=f2008 -Wall -Wextra.

ifeq ($(origin FC),default)
FC      := gfortran
endif
SRC_FVT := ..

FFLAGS  ?= -O2 -g -cpp -std=f2008 -Wall -Wextra -ffree-line-length-132 -fimplicit-none \
           -fconvert=big-endian -frecord-marker=4 -fcheck=all -ffpe-trap=invalid,zero,overflow
COEF    ?=

LOBJS   := fvt_kinds_mod.o fvt_legendre_mod.o fvt_grid_mod.o fvt_ffsl_mod.o fvt_specflux_mod.o
PROGS   := test_fvt_grid test_fvt_ffsl test_fvt_specflux

# evaluation suite: optimised, no run-time checks, objects kept apart from the test build
NCFFLAGS := $(shell nf-config --fflags 2>/dev/null)
NCLIBS   := $(shell nf-config --flibs 2>/dev/null)
SFLAGS   ?= -O3 -cpp -std=f2008 -Wall -Wextra -ffree-line-length-132 -fimplicit-none
SDIR     := suite_build
SSRC     := $(SRC_FVT)/fvt_kinds_mod.f90 $(SRC_FVT)/fvt_legendre_mod.f90 $(SRC_FVT)/fvt_grid_mod.f90 \
            $(SRC_FVT)/fvt_ffsl_mod.f90 fvt_testcases_mod.f90 fvt_ncout_mod.f90 fvt_suite_mod.f90

.PHONY: all check suite clean

all: $(PROGS)

%.o: $(SRC_FVT)/%.f90
	$(FC) $(FFLAGS) -c $< -o $@

fvt_legendre_mod.o: fvt_kinds_mod.o
fvt_grid_mod.o:     fvt_legendre_mod.o
fvt_ffsl_mod.o:     fvt_grid_mod.o
fvt_specflux_mod.o: fvt_grid_mod.o

# the tests compare reals bitwise on purpose (exact poles, symmetry)
test_fvt_grid: test_fvt_grid.f90 $(LOBJS)
	$(FC) $(FFLAGS) -Wno-compare-reals $< $(LOBJS) -o $@

test_fvt_ffsl: test_fvt_ffsl.f90 $(LOBJS)
	$(FC) $(FFLAGS) $< $(LOBJS) -o $@

test_fvt_specflux: test_fvt_specflux.f90 $(LOBJS)
	$(FC) $(FFLAGS) $< $(LOBJS) -o $@

check: all
	./test_fvt_grid $(COEF)
	./test_fvt_ffsl
	./test_fvt_specflux

suite: fvt_suite

# compiled inside $(SDIR) so that only its modules are visible (not stale ones from the test build here)
fvt_suite: fvt_suite.f90 $(SSRC)
	mkdir -p $(SDIR)
	cd $(SDIR) && for f in $(SSRC); do $(FC) $(SFLAGS) $(NCFFLAGS) -c ../$$f || exit 1; done
	cd $(SDIR) && $(FC) $(SFLAGS) $(NCFFLAGS) ../$< *.o $(NCLIBS) -o ../$@

clean:
	rm -rf *.o *.mod $(PROGS) fvt_suite $(SDIR)
