#---------------------------------------------------------------------------
#
#  Makefile for building the Donjon library and load module
#  Author : A. Hebert (2018-5-10) and C. Bienvenue (2025-11-04)
#
#---------------------------------------------------------------------------
#
ARCH = $(shell uname -m)
ifneq (,$(filter $(ARCH),aarch64 arm64))
  nbit =
else
  ifneq (,$(filter $(ARCH),i386 i686))
    nbit = -m32
  else
    nbit = -m64
  endif
endif

DIRNAME = $(shell uname -sm | sed 's/[ ]/_/')
OS = $(shell uname -s | cut -d"_" -f1)
opt = -O -g
PREPRO = cpp
.DEFAULT_GOAL := all

ifeq ($(openmp),1)
  COMP = -fopenmp
  PREPRO = cpp -D_OPENMP
else
  COMP =
endif

#---------------------------------------------------------------------------
# COMPILER SELECTION
#---------------------------------------------------------------------------

ifeq ($(intel),1)
  fcompiler = ifort
  ccompiler = icc
else
  ifeq ($(nvidia),1)
    fcompiler = nvfortran
    ccompiler = nvc
  else
    ifeq ($(llvm),1)
      fcompiler = flang-new
      ccompiler = clang
    else
      fcompiler = gfortran
      ccompiler = gcc
    endif
  endif
endif

#---------------------------------------------------------------------------
# PYTHON SELECTION
#---------------------------------------------------------------------------

ifeq ($(OS),AIX)
  PY := python
else
  PY := $(shell command -v python3 2>/dev/null)
  ifeq ($(PY),)
    PY := $(shell command -v python 2>/dev/null)
  endif
endif

#---------------------------------------------------------------------------
# OPERATING SYSTEM CONFIGURATION
#---------------------------------------------------------------------------

ifeq ($(OS),Darwin)
  ifeq ($(openmp),1)
    ccompiler = gcc-14
  endif
  F90 = $(fcompiler)
  C = $(ccompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  FFLAGS = $(nbit) -fPIC
  FFLAG77 = $(nbit) -fPIC
  LFLAGS = $(nbit)
else
ifeq ($(OS),Linux)
  F90 = $(fcompiler)
  C = $(ccompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  FFLAGS = $(nbit) -fPIC
  FFLAG77 = $(nbit) -fPIC
  LFLAGS = $(nbit)
else
ifeq ($(OS),CYGWIN)
  F90 = $(fcompiler)
  C = $(ccompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  FFLAGS = $(nbit) -fPIC
  FFLAG77 = $(nbit) -fPIC
  LFLAGS = $(nbit)
else
ifeq ($(OS),SunOS)
  fcompiler =
  MAKE = gmake
  F90 = f90
  C = cc
  PREPRO = /usr/lib/cpp
  FLAGS = -DSunOS -DUnix
  CFLAGS = $(nbit)
  FFLAGS = $(nbit) -s -ftrap=%none
  FFLAG77 = $(nbit) -s -ftrap=%none
  LFLAGS = $(nbit)
else
ifeq ($(OS),AIX)
  fcompiler =
  opt = -O4
  MAKE = gmake
  DIRNAME = AIX
  F90 = xlf90
  C = cc
  FLAGS = -DAIX -DUnix
  CFLAGS = -qstrict
  FFLAGS = -qstrict -qmaxmem=-1 -qsuffix=f=f90
  FFLAG77 = -qstrict -qmaxmem=-1 -qxlf77=leadzero -qfixed
  LFLAGS = -qstrict -bmaxdata:0x80000000 -qipa
else
  $(error $(OS) is not a valid OS)
endif
endif
endif
endif
endif

#---------------------------------------------------------------------------
# GFORTRAN BASE FLAGS
#---------------------------------------------------------------------------

ifeq ($(fcompiler),gfortran)
  ifneq (,$(filter $(ARCH),i386 i686 x86_64))
    summary =
  else
    summary = -ffpe-summary=none
  endif

  ifeq ($(OS),Darwin)
    summary = -ffpe-summary=none
  endif

  FFLAGS += -Wall $(summary)
  FFLAG77 += -Wall -frecord-marker=4 $(summary)
endif

#---------------------------------------------------------------------------
# LIBRARY AND MODULE DIRECTORIES
#---------------------------------------------------------------------------

ifeq ($(intel),1)
  FFLAGS = -fPIC
  FFLAG77 = -fPIC
  lib = ../lib/$(DIRNAME)_intel
  libUtl = ../../Utilib/lib/$(DIRNAME)_intel
  libGan = ../../Ganlib/lib/$(DIRNAME)_intel
  libTri = ../../Trivac/lib/$(DIRNAME)_intel
  libDra = ../../Dragon/lib/$(DIRNAME)_intel
  bin = ../bin/$(DIRNAME)_intel
  lib_module = ../lib/$(DIRNAME)_intel/modules
  INCLUDE = -I../../Ganlib/lib/$(DIRNAME)_intel/modules/ \
            -I../../Utilib/lib/$(DIRNAME)_intel/modules/
else
  ifeq ($(nvidia),1)
    lib = ../lib/$(DIRNAME)_nvidia
    libUtl = ../../Utilib/lib/$(DIRNAME)_nvidia
    libGan = ../../Ganlib/lib/$(DIRNAME)_nvidia
    libTri = ../../Trivac/lib/$(DIRNAME)_nvidia
    libDra = ../../Dragon/lib/$(DIRNAME)_nvidia
    bin = ../bin/$(DIRNAME)_nvidia
    lib_module = ../lib/$(DIRNAME)_nvidia/modules
    INCLUDE = -I../../Ganlib/lib/$(DIRNAME)_nvidia/modules/ \
              -I../../Utilib/lib/$(DIRNAME)_nvidia/modules/
  else
    ifeq ($(llvm),1)
      lib = ../lib/$(DIRNAME)_llvm
      libUtl = ../../Utilib/lib/$(DIRNAME)_llvm
      libGan = ../../Ganlib/lib/$(DIRNAME)_llvm
      libTri = ../../Trivac/lib/$(DIRNAME)_llvm
      libDra = ../../Dragon/lib/$(DIRNAME)_llvm
      bin = ../bin/$(DIRNAME)_llvm
      lib_module = ../lib/$(DIRNAME)_llvm/modules
      INCLUDE = -I../../Ganlib/lib/$(DIRNAME)_llvm/modules/ \
                -I../../Utilib/lib/$(DIRNAME)_llvm/modules/
      FFLAGS += -mmlir -fdynamic-heap-array

      ifeq ($(OS),Darwin)
        LFLAGS += -lclang_rt.osx
        ifeq ($(openmp),1)
          LFLAGS += -lomp
        endif
      endif
    else
      lib = ../lib/$(DIRNAME)
      libUtl = ../../Utilib/lib/$(DIRNAME)
      libGan = ../../Ganlib/lib/$(DIRNAME)
      libTri = ../../Trivac/lib/$(DIRNAME)
      libDra = ../../Dragon/lib/$(DIRNAME)
      bin = ../bin/$(DIRNAME)
      lib_module = ../lib/$(DIRNAME)/modules
      INCLUDE = -I../../Ganlib/lib/$(DIRNAME)/modules/ \
                -I../../Utilib/lib/$(DIRNAME)/modules/
    endif
  endif
endif

#-----------------------------------------------------------------------------
# BUILD MODES
#
# hdf5=1        Build with HDF5 support.
#
# debug=1       Debug build with runtime checks and diagnostic initialization.
#               It takes priority over fast build mode.
#
# fast=1        Optimized build. Additional architecture-specific and
#               floating-point optimization flags are enabled only with
#               the GNU compiler toolchain.
#-----------------------------------------------------------------------------

ifeq ($(hdf5),1)
  FLAGS += -DHDF5_LIB -I${HDF5_INC}
  FFLAGS += -I${HDF5_INC}
  LFLAGS += -L${HDF5_API} -lhdf5
endif

ifeq ($(debug),1)
  opt = -O0
  BUILD_FLAGS += -fno-omit-frame-pointer

  ifeq ($(fcompiler),gfortran)
    FORTRAN_DEBUG_FLAGS += \
      -fcheck=all \
      -fbacktrace \
      -finit-real=snan \
      -finit-integer=-999999 \
      -ffpe-trap=invalid,zero,overflow
  endif

  # Print warning if both debug and fast mode are enabled
  ifeq ($(fast),1)
    $(warning Debug mode takes priority; fast optimization flags are disabled.)
  endif

else

  ifeq ($(fast),1)
    opt = -O3
    # These additional optimization options are currently supported only
    # for the GNU compiler toolchain. Other compilers still receive -O3.
    ifeq ($(fcompiler),gfortran)
      BUILD_FLAGS += \
        -march=native \
        -fno-math-errno \
        -fno-trapping-math \
        -ffp-contract=fast
    else
      $(warning Additional fast flags are available only with the GNU compiler toolchain; using -O3 only.)
    endif
  else
    opt = -O
  endif

endif

# Preserve the existing AIX optimization level for IBM compilers
ifeq ($(OS),AIX)
  ifneq ($(fcompiler),gfortran)
    opt = -O4
  endif
endif

# Retain debug symbols in all build configurations so routine names and
# source locations remain available in backtraces and profiling output
opt += -g

# Update the compiler flags
FFLAGS  += $(BUILD_FLAGS) $(FORTRAN_DEBUG_FLAGS)
FFLAG77 += $(BUILD_FLAGS) $(FORTRAN_DEBUG_FLAGS)
CFLAGS  += $(BUILD_FLAGS)

#---------------------------------------------------------------------------
# SOURCE AND OBJECT FILES
#---------------------------------------------------------------------------

SRCC = $(shell ls *.c 2>/dev/null)
SRC77 = $(shell ls *.f 2>/dev/null)
SRCF77 = $(shell ls *.F 2>/dev/null)
SRC90 = $(shell $(PY) ../../script/make_depend.py *.f90 *.F90 2>/dev/null)
OBJC = $(SRCC:.c=.o)
OBJ90 = $(patsubst %.f90,%.o,$(patsubst %.F90,%.o,$(SRC90)))
OBJ77 = $(SRC77:.f=.o)
OBJF77 = $(SRCF77:.F=.o)

#---------------------------------------------------------------------------
# FORTRAN MODULE DEPENDENCIES
#---------------------------------------------------------------------------

ifneq ($(filter Darwin Linux,$(OS)),)

SUBMAKE_DEPS := | sub-make
DEPS_MK := .donjon_deps.mk

-include $(DEPS_MK)

$(DEPS_MK): $(SRC90) $(SRC77) $(SRCF77)
ifeq ($(PY),)
	@echo "# Dependencies not generated: no Python available" > $(DEPS_MK)
else
	@echo "# Generating Fortran dependencies into $(DEPS_MK)"; \
	$(PY) ../../script/make_depend.py --make-deps \
	  $(SRC90) $(SRC77) $(SRCF77) > $(DEPS_MK) || { \
	  rm -f $(DEPS_MK); \
	  exit 1; \
	}
endif
else
SUBMAKE_DEPS :=
ifneq ($(findstring -j,$(MAKEFLAGS)),)
	.NOTPARALLEL:
	$(info Parallel build is not supported on $(OS). Forcing sequential build.)
endif
endif

#---------------------------------------------------------------------------
# TARGETS
#---------------------------------------------------------------------------

all: sub-make Donjon

ifeq ($(openmp),1)
	@echo "Donjon: openmp is defined"
endif
ifeq ($(intel),1)
	@echo "Donjon: intel is defined"
endif
ifeq ($(nvidia),1)
	@echo "Donjon: nvidia is defined"
endif
ifeq ($(llvm),1)
	@echo "Donjon: llvm is defined"
endif
ifeq ($(hdf5),1)
	@echo "Donjon: hdf5 is defined"
endif
ifeq ($(debug),1)
	@echo "Donjon: debug is defined"
endif
ifeq ($(fast),1)
	@echo "Donjon: fast is defined"
endif

# Preserve the original subordinate-library configuration for ordinary
# builds. Propagate the fully resolved flags only when debug or fast mode
# is explicitly selected.
SUBMAKE_BUILD_FLAGS =

ifneq (,$(filter 1,$(debug) $(fast)))
  SUBMAKE_BUILD_FLAGS += \
    FFLAGS="$(FFLAGS)" \
    FFLAG77="$(FFLAG77)" \
    CFLAGS="$(CFLAGS)" \
    LFLAGS="$(LFLAGS)" \
    opt="$(opt)"
endif

# Propagate the selected build modes to Dragon, Trivac, Ganlib and Utilib
sub-make:
	$(MAKE) openmp=$(openmp) \
	        intel=$(intel) \
	        nvidia=$(nvidia) \
	        llvm=$(llvm) \
	        hdf5=$(hdf5) \
	        debug=$(debug) \
	        fast=$(fast) \
	        $(SUBMAKE_BUILD_FLAGS) \
	        -C ../../Dragon/src

#---------------------------------------------------------------------------
# COMPILATION RULES
#---------------------------------------------------------------------------

%.o : %.c $(SUBMAKE_DEPS)
	$(C) $(CFLAGS) $(opt) $(COMP) -c $< -o $@
%.o : %.f90 $(SUBMAKE_DEPS)
	$(F90) $(FFLAGS) $(opt) $(COMP) $(INCLUDE) -c $< -o $@
%.o : %.F90 $(SUBMAKE_DEPS)
	$(PREPRO) -P -W -traditional $(FLAGS) $< $(@:.o=.pp.f90)
	$(F90) $(FFLAGS) $(opt) $(COMP) $(INCLUDE) -c $(@:.o=.pp.f90) -o $@
	/bin/rm -f $(@:.o=.pp.f90)
%.o : %.f $(SUBMAKE_DEPS)
	$(F90) $(FFLAG77) $(opt) $(COMP) $(INCLUDE) -c $< -o $@
%.o : %.F $(SUBMAKE_DEPS)
	$(PREPRO) -P -W -traditional $(FLAGS) $(FMPI) $< $(@:.o=.pp.f)
	$(F90) $(FFLAG77) $(opt) $(COMP) $(INCLUDE) -c $(@:.o=.pp.f) -o $@
	/bin/rm -f $(@:.o=.pp.f)

#---------------------------------------------------------------------------
# LIBRARY
#---------------------------------------------------------------------------

$(lib_module)/:
	mkdir -p $(lib_module)/
$(lib)/: $(lib_module)/
	mkdir -p $(lib)/
ifneq ($(filter Darwin Linux,$(OS)),)
libDonjon.a: $(DEPS_MK) $(OBJC) $(OBJ90) $(OBJ77) $(OBJF77) $(lib)/
	ar rcs $@ $(OBJC) $(OBJ90) $(OBJ77) $(OBJF77)
	cp $@ $(lib)/$@
	if ls *.mod 1> /dev/null 2>&1; then cp *.mod $(lib_module); fi
else
libDonjon.a: $(OBJC) $(OBJ90) $(OBJ77) $(OBJF77) $(lib)/
	ar r $@ $(OBJC) $(OBJ90) $(OBJ77) $(OBJF77)
	cp $@ $(lib)/$@
	if ls *.mod 1> /dev/null 2>&1; then cp *.mod $(lib_module); fi
endif

#---------------------------------------------------------------------------
# EXECUTABLE
#---------------------------------------------------------------------------

$(bin)/:
	mkdir -p $(bin)/

Donjon: libDonjon.a DONJON.o $(bin)/ sub-make
	$(F90) $(opt) $(COMP) DONJON.o $(lib)/libDonjon.a $(libDra)/libDragon.a \
	$(libTri)/libTrivac.a $(libUtl)/libUtilib.a $(libGan)/libGanlib.a $(LFLAGS) -o Donjon
	cp $@ $(bin)/$@

#---------------------------------------------------------------------------
# CLEANUP
#---------------------------------------------------------------------------

clean:
	$(MAKE) -C ../../Dragon/src clean
	/bin/rm -f *.o *.mod *.a sub-make temp.* Donjon $(DEPS_MK) *.pp.f *.pp.f90 ._*
