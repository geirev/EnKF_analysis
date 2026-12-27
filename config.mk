# Shared build options for lib/ and test/.
.DEFAULT_GOAL := all
BUILD ?= ../build
builddir := $(abspath $(BUILD))
DEBUG ?= 0
SHOW_OPTIONS ?= 1
COMPILER ?= gnu

# Optional LBM-style compiler switch. Default: GNU Fortran.
ifdef GFORTRAN
ifeq ($(GFORTRAN),1)
  COMPILER := gnu
else ifeq ($(GFORTRAN),0)
  COMPILER := nvhpc
else
  $(error GFORTRAN must be 0 or 1)
endif
endif

# Default REAL must be double precision for the EnKF BLAS/LAPACK interface.
ifeq ($(COMPILER),gnu)
  ifeq ($(origin FC),default)
    FC := gfortran
  endif
  OPT_FLAGS := -O2 -g -fdefault-real-8
  DEBUG_FLAGS := -O0 -g -fdefault-real-8 -fcheck=all -ffpe-trap=invalid,zero,overflow
else ifeq ($(COMPILER),nvhpc)
  ifeq ($(origin FC),default)
    FC := nvfortran
  endif
  OPT_FLAGS := -O2 -g -r8 -Mpreprocess
  DEBUG_FLAGS := -O0 -g -r8 -Mpreprocess -Mbounds -traceback -Ktrap=divz,inv,ovf
else
  $(error COMPILER must be gnu or nvhpc)
endif
CF90 ?= $(FC)
AR ?= ar
ifeq ($(DEBUG),1)
  FFLAGS ?= $(DEBUG_FLAGS)
else ifeq ($(DEBUG),0)
  FFLAGS ?= $(OPT_FLAGS)
else
  $(error DEBUG must be 0 or 1)
endif

CHECK_FFLAGS ?= $(DEBUG_FLAGS)
CHECK_LIBS ?= -llapack -lblas
# Uppercase .F90 triggers preprocessing automatically on both compilers.
# Define macros with CPPFLAGS=-DNAME or with the historical CPPARCH/CPPMODEL.
DEFINES = $(CPPFLAGS) $(CPPARCH) $(CPPMODEL)

.PHONY: help options FORCE
help:
	@printf '%s\n' '' 'EnKF_analysis compilation options ($(BUILD_KIND))' \
	    '==================================================' \
	    'Usage: make -j8 [OPTION=value ...]' '' \
	    '  COMPILER=gnu       GNU Fortran (default)' \
	    '  COMPILER=nvhpc     NVIDIA HPC Fortran' \
	    '  GFORTRAN=1 or 0    Select GNU or NVIDIA, as in LBM' \
	    '  DEBUG=0            Optimized build (default)' \
	    '  DEBUG=1            Bounds and floating-point checks' \
	    '  BUILD=PATH         Build directory (default: ../build)' \
	    '  FC=PATH or CF90=PATH   Override the compiler executable' \
	    '  FFLAGS="..."       Override compiler flags (double precision required)' \
	    '  CPPFLAGS="-DNAME"  Preprocessor definitions' \
	    '  F90FLG="..."       Additional Fortran flags' \
	    '  SHOW_OPTIONS=0     Suppress this menu on ordinary builds' \
	    '  CHECK_FFLAGS="..." Override the debug regression flags' \
	    '  CHECK_LIBS="..."   Override regression link libraries' \
	    '  make check        Run deterministic regression tests' \
	    '  make clean        Remove compiled files for this component' \
	    '  make new          Regenerate source.files and depends.file' \
	    '  make help         Show this menu without building' ''
	@if [ "$(BUILD_KIND)" = test ]; then \
	    printf '%s\n' '  SAMPLING_DIR=PATH  Path to EnKF_sampling' \
	      '  BINDIR=PATH        Installation directory (default: HOME/bin)' \
	      '  LIBS="..."        BLAS/LAPACK/FFTW link libraries' \
	      '  make install      Build and install the test executable' ''; \
	fi
	@printf '%s\n' 'Selected compilation settings:' \
	    '  COMPILER = $(COMPILER)' '  CF90     = $(CF90)' \
	    '  DEBUG    = $(DEBUG)' '  BUILD    = $(builddir)' \
	    '  FFLAGS   = $(FFLAGS)' '  CPPFLAGS = $(strip $(DEFINES))' \
	    '  F90FLG   = $(F90FLG)' ''

ifeq ($(SHOW_OPTIONS),1)
options: help
endif

$(builddir):
	@mkdir -p "$@"
