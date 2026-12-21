# ECBilt-side tests of the FV transport library (src/fvtrans), ROADMAP steps 1.1-1.3: everything that needs the
# model's code or data (coef.dat, the FFTW3 FFT of ec_fourier_mod, the spectral moisture chain, the wind dump). The library's
# own tests are in src/fvtrans/tests (wiso:1f:0003) and are run from here too.
#
#   make                       build the ECBilt-side test programs
#   make check COEF=<path>     library tests (src/fvtrans/tests) and ECBilt-side tests; COEF is inputdata/coef.dat
#   make suite                 build fvt_suite_ecbilt: the library suite plus the ECBilt spectral baseline
#   ./run_suite_ecbilt.sh <outdir> [--full]   run it and plot (as src/fvtrans/tests/run_suite.sh)
#   make realwinds, make ratiocheck           tools on the wind dump of the model
#
# Flags follow the model's gfortran.options where they matter (double precision default, big-endian unformatted
# with 4-byte record markers), plus the style sheet's -std=f2008 -Wall -Wextra.

ifeq ($(origin FC),default)
FC      := gfortran
endif
TOP     := ../../..
SRC_FVT := $(TOP)/src/fvtrans
LIBT    := $(SRC_FVT)/tests
SRC_GC  := $(TOP)/src/lbm/global_constants_mod.f90
INC     := -I$(TOP)/defs/ecbilt_clio/global_flags -I$(TOP)/src/clio

FFLAGS  ?= -O2 -g -cpp -std=f2008 -Wall -Wextra -ffree-line-length-132 -fimplicit-none \
           -fconvert=big-endian -frecord-marker=4 -fcheck=all -ffpe-trap=invalid,zero,overflow
COEF    ?= $(TOP)/inputs/ecbilt/coef.dat

# FFTW3, as linked in the model (ec_fourier_mod): include path of fftw3.f03 and library
FFTW_INC ?= -I/usr/include
FFTW_LIB ?= -lfftw3
SRC_FFT  := $(TOP)/src/ecbilt/ec_fourier_mod.f90

LOBJS   := fvt_kinds_mod.o fvt_legendre_mod.o fvt_grid_mod.o fvt_ffsl_mod.o fvt_specflux_mod.o
OBJS    := global_constants_mod.o $(LOBJS)
PROGS   := test_fvt_specflux_ecbilt test_fvt_specref

# evaluation suite: optimised, no run-time checks, objects kept apart from the test build
NCFFLAGS := $(shell nf-config --fflags 2>/dev/null)
NCLIBS   := $(shell nf-config --flibs 2>/dev/null)
SFLAGS   ?= -O3 -cpp -std=f2008 -Wall -Wextra -ffree-line-length-132 -fimplicit-none
SDIR     := suite_build
SSRC     := $(SRC_GC) $(SRC_FVT)/fvt_kinds_mod.f90 $(SRC_FVT)/fvt_legendre_mod.f90 $(SRC_FVT)/fvt_grid_mod.f90 $(SRC_FVT)/fvt_ffsl_mod.f90 \
            $(LIBT)/fvt_testcases_mod.f90 $(LIBT)/fvt_ncout_mod.f90 $(LIBT)/fvt_suite_mod.f90 $(SRC_FFT) fvt_specref_mod.f90

.PHONY: all check suite realwinds ratiocheck clean

all: $(PROGS)

global_constants_mod.o: $(SRC_GC)
	$(FC) $(FFLAGS) -std=gnu -c $< -o $@

%.o: $(SRC_FVT)/%.f90
	$(FC) $(FFLAGS) -c $< -o $@

fvt_legendre_mod.o: fvt_kinds_mod.o
fvt_grid_mod.o:     fvt_legendre_mod.o
fvt_ffsl_mod.o:     fvt_grid_mod.o
fvt_specflux_mod.o: fvt_grid_mod.o

# ECBilt's FFT (FFTW3 wrapper of the model), needed to reproduce the model transforms
ec_fourier_mod.o: $(SRC_FFT)
	$(FC) $(FFLAGS) $(FFTW_INC) -c $< -o $@

# the spectral convention against the model's transforms (coef.dat, FFTW)
test_fvt_specflux_ecbilt: test_fvt_specflux_ecbilt.f90 $(OBJS) ec_fourier_mod.o
	$(FC) $(FFLAGS) $(INC) $< $(OBJS) ec_fourier_mod.o $(FFTW_LIB) -o $@

# spectral baseline (current ECBilt chain), a test-side module
fvt_specref_mod.o: fvt_specref_mod.f90 fvt_grid_mod.o ec_fourier_mod.o
	$(FC) $(FFLAGS) $(INC) -c $< -o $@

test_fvt_specref: test_fvt_specref.f90 $(OBJS) fvt_specref_mod.o ec_fourier_mod.o
	$(FC) $(FFLAGS) $(INC) $< $(OBJS) fvt_specref_mod.o ec_fourier_mod.o $(FFTW_LIB) -o $@

check: all
	$(MAKE) -C $(LIBT) check COEF=$(abspath $(COEF))
	./test_fvt_specflux_ecbilt $(COEF)
	./test_fvt_specref

suite: fvt_suite_ecbilt

fvt_suite_ecbilt: fvt_suite_ecbilt.f90 $(SSRC)
	mkdir -p $(SDIR)
	cd $(SDIR) && for f in $(SSRC); do $(FC) $(SFLAGS) $(NCFFLAGS) $(FFTW_INC) -I../$(TOP)/defs/ecbilt_clio/global_flags \
	  -I../$(TOP)/src/clio -c ../$$f || exit 1; done
	# compiled inside $(SDIR) so that only its modules are visible (not stale ones from the test build here)
	cd $(SDIR) && $(FC) $(SFLAGS) $(NCFFLAGS) -I../$(TOP)/defs/ecbilt_clio/global_flags -I../$(TOP)/src/clio \
	  ../$< *.o $(NCLIBS) $(FFTW_LIB) -o ../$@

# FV transport with real ECBilt winds (reads the big-endian dump of the temporary model diagnostic)
RDIR := realwinds_build
RSRC := $(SRC_GC) $(SRC_FVT)/fvt_kinds_mod.f90 $(SRC_FVT)/fvt_legendre_mod.f90 $(SRC_FVT)/fvt_grid_mod.f90 $(SRC_FVT)/fvt_ffsl_mod.f90 \
        $(SRC_FVT)/fvt_specflux_mod.f90 $(SRC_FFT) fvt_specref_mod.f90

realwinds: fvt_realwinds

fvt_realwinds: fvt_realwinds.f90 $(RSRC)
	mkdir -p $(RDIR)
	cd $(RDIR) && for f in $(RSRC); do $(FC) $(SFLAGS) $(FFTW_INC) -I../$(TOP)/defs/ecbilt_clio/global_flags \
	  -I../$(TOP)/src/clio -c ../$$f || exit 1; done
	cd $(RDIR) && $(FC) $(SFLAGS) -fconvert=big-endian -I../$(TOP)/defs/ecbilt_clio/global_flags -I../$(TOP)/src/clio \
	  ../$< *.o $(FFTW_LIB) -o ../$@

# Isotope transport checks on the wind dump (ROADMAP 2c:0001): built with the model's gfortran.options, because the
# bit-identity of the water between density and ratio mode is a property of the compiled code
MFLAGS := -O3 -cpp -finit-local-zero -fno-sign-zero -fdefault-real-8 -fdefault-double-8 -fno-align-commons \
          -fconvert=big-endian -frecord-marker=4 -ffree-line-length-none
QDIR := ratiocheck_build
QSRC := $(SRC_GC) $(SRC_FVT)/fvt_kinds_mod.f90 $(SRC_FVT)/fvt_legendre_mod.f90 $(SRC_FVT)/fvt_grid_mod.f90 $(SRC_FVT)/fvt_ffsl_mod.f90 \
        $(SRC_FVT)/fvt_specflux_mod.f90

ratiocheck: fvt_ratiocheck

fvt_ratiocheck: fvt_ratiocheck.f90 $(QSRC)
	mkdir -p $(QDIR)
	cd $(QDIR) && for f in $(QSRC); do $(FC) $(MFLAGS) -I../$(TOP)/defs/ecbilt_clio/global_flags \
	  -I../$(TOP)/src/clio -c ../$$f || exit 1; done
	cd $(QDIR) && $(FC) $(MFLAGS) -I../$(TOP)/defs/ecbilt_clio/global_flags -I../$(TOP)/src/clio ../$< *.o -o ../$@

clean:
	rm -rf *.o *.mod $(PROGS) fvt_suite_ecbilt $(SDIR) fvt_realwinds $(RDIR) fvt_ratiocheck $(QDIR) fftw_wisdom
