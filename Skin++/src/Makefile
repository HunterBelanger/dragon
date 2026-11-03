#---------------------------------------------------------------------------
#
#  Makefile for building the Skin++ library and load module
#  Author : A. Hebert (2018-5-10)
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
ifeq ($(openmp),1)
  COMP = -fopenmp
  FOMP = -fopenmp -D_OPENMP
else
  COMP =
  FOMP =
endif

#---------------------------------------------------------------------------
# COMPILER SELECTION
#---------------------------------------------------------------------------

ifeq ($(intel),1)
  fcompiler = ifort
  ccompiler = icpc
else
  ifeq ($(nvidia),1)
    fcompiler = nvfortran
    ccompiler = nvc++
  else
    ifeq ($(llvm),1)
      fcompiler = flang-new
      ccompiler = clang++
    else
      fcompiler = gfortran
      ccompiler = gcc
    endif
  endif
endif

#---------------------------------------------------------------------------
# OPERATING SYSTEM CONFIGURATION
#---------------------------------------------------------------------------

clib = -lstdc++
ifeq ($(OS),Darwin)
  C = $(ccompiler) -std=c++17
  F90 = $(fcompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  LFLAGS = $(nbit)
  clib = -lc++
else
ifeq ($(OS),Linux)
  ifeq ($(nvidia),1)
    C = $(ccompiler) -std=c++14
  else
    C = $(ccompiler) -std=c++17
  endif
  F90 = $(fcompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  LFLAGS = $(nbit)
else
ifeq ($(OS),CYGWIN)
  C = g++ -std=c++17
  F90 = $(fcompiler)
  FLAGS = -DLinux -DUnix
  CFLAGS = -Wall $(nbit) -fPIC
  LFLAGS = $(nbit)
else
ifeq ($(OS),SunOS)
  MAKE = gmake
  F90 = f90
  C = cc
  FLAGS = -DSunOS -DUnix
  CFLAGS = $(nbit)
  LFLAGS = $(nbit)
else
ifeq ($(OS),AIX)
  opt = -O4
  MAKE = gmake
  DIRNAME = AIX
  F90 = xlf90
  C = xlc
  FLAGS = -DAIX -DUnix
  CFLAGS = -qstrict
  LFLAGS = -qstrict -bmaxdata:0x80000000 -qipa
else
  $(error $(OS) is not a valid OS)
endif
endif
endif
endif
endif
INCLUDE = -I../../Ganlib/src/

#---------------------------------------------------------------------------
# LIBRARY AND MODULE DIRECTORIES
#---------------------------------------------------------------------------

ifeq ($(intel),1)
  FFLAGS = -fPIC
  FFLAG77 = -fPIC
  lib = ../lib/$(DIRNAME)_intel
  bin = ../bin/$(DIRNAME)_intel
  libUtl = ../../Utilib/lib/$(DIRNAME)_intel
  libGan = ../../Ganlib/lib/$(DIRNAME)_intel
  libTri = ../../Trivac/lib/$(DIRNAME)_intel
  libDra = ../../Dragon/lib/$(DIRNAME)_intel
  libDon = ../../Donjon/lib/$(DIRNAME)_intel
else
  ifeq ($(nvidia),1)
    lib = ../lib/$(DIRNAME)_nvidia
    bin = ../bin/$(DIRNAME)_nvidia
    libUtl = ../../Utilib/lib/$(DIRNAME)_nvidia
    libGan = ../../Ganlib/lib/$(DIRNAME)_nvidia
    libTri = ../../Trivac/lib/$(DIRNAME)_nvidia
    libDra = ../../Dragon/lib/$(DIRNAME)_nvidia
    libDon = ../../Donjon/lib/$(DIRNAME)_nvidia
  else
    ifeq ($(llvm),1)
      lib = ../lib/$(DIRNAME)_llvm
      bin = ../bin/$(DIRNAME)_llvm
      libUtl = ../../Utilib/lib/$(DIRNAME)_llvm
      libGan = ../../Ganlib/lib/$(DIRNAME)_llvm
      libTri = ../../Trivac/lib/$(DIRNAME)_llvm
      libDra = ../../Dragon/lib/$(DIRNAME)_llvm
      libDon = ../../Donjon/lib/$(DIRNAME)_llvm
      LFLAGS += -lclang_rt.osx
    else
      lib = ../lib/$(DIRNAME)
      bin = ../bin/$(DIRNAME)
      libUtl = ../../Utilib/lib/$(DIRNAME)
      libGan = ../../Ganlib/lib/$(DIRNAME)
      libTri = ../../Trivac/lib/$(DIRNAME)
      libDra = ../../Dragon/lib/$(DIRNAME)
      libDon = ../../Donjon/lib/$(DIRNAME)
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
  CFLAGS += -DHDF5_LIB -I${HDF5_INC}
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
    ifeq ($(fcompiler),gfortran)
      BUILD_FLAGS += \
        -march=native \
        -freciprocal-math \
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

# Retain debug symbols in all configurations so routine names and source
# locations remain available in backtraces and profiling output
opt += -g

# Update the compiler flags
FFLAGS  += $(BUILD_FLAGS) $(FORTRAN_DEBUG_FLAGS)
FFLAG77 += $(BUILD_FLAGS) $(FORTRAN_DEBUG_FLAGS)
CFLAGS  += $(BUILD_FLAGS)

#---------------------------------------------------------------------------
# SOURCE AND OBJECT FILES
#---------------------------------------------------------------------------

SRCC = $(shell ls *.cxx)
OBJC = $(SRCC:.cxx=.o)

#---------------------------------------------------------------------------
# TARGETS
#---------------------------------------------------------------------------

all : sub-make Skin++
ifeq ($(openmp),1)
	@echo "Skin++: openmp is defined"
endif
ifeq ($(intel),1)
	@echo "Skin++: intel is defined"
endif
ifeq ($(nvidia),1)
	@echo "Skin++: nvidia is defined"
endif
ifeq ($(llvm),1)
	@echo "Skin++: llvm is defined"
endif
ifeq ($(hdf5),1)
	@echo "Skin++: hdf5 is defined"
endif
ifeq ($(debug),1)
	@echo "Skin++: debug is defined"
endif
ifeq ($(fast),1)
	@echo "Skin++: fast is defined"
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

sub-make:
	$(MAKE) openmp=$(openmp) intel=$(intel) nvidia=$(nvidia) llvm=$(llvm) hdf5=$(hdf5) \
	        debug=$(debug) fast=$(fast) $(SUBMAKE_BUILD_FLAGS) -C ../../Donjon/src

#---------------------------------------------------------------------------
# COMPILATION RULES
#---------------------------------------------------------------------------

%.o : %.cxx
	$(C) $(CFLAGS) $(FLAGS) $(opt) $(COMP) $(INCLUDE) -c $< -o $@

#---------------------------------------------------------------------------
# LIBRARY
#---------------------------------------------------------------------------

$(lib)/:
	mkdir -p $(lib)/
libSkin++.a: $(OBJC) $(lib)/
	ar r $@ $(OBJC)
	cp $@ $(lib)/$@

#---------------------------------------------------------------------------
# EXECUTABLE
#---------------------------------------------------------------------------

$(bin)/:
	mkdir -p $(bin)/
Skin++: libSkin++.a Skin++.o $(bin)/ sub-make
	$(F90) $(opt) $(FOMP) Skin++.o $(lib)/libSkin++.a $(libDon)/libDonjon.a $(libDra)/libDragon.a $(libTri)/libTrivac.a \
	$(libDra)/libDragon.a $(libUtl)/libUtilib.a $(libGan)/libGanlib.a $(clib) $(LFLAGS) -o Skin++
	cp $@ $(bin)/$@

#---------------------------------------------------------------------------
# CLEANUP
#---------------------------------------------------------------------------

clean:
	$(MAKE) -C ../../Donjon/src clean
	/bin/rm -f *.o *.a sub-make Skin++
