##############################
#        USER OPTIONS        #

# Compiler flags depend on compiler: intel -> ifx, gnu -> gfortran, ifort -> ifort (deprecated)
COMPILER ?=gnu
# Set MPI wrapper (auto, mpifort, mpiifx, mpiifort)
MPI_WRAPPER ?=auto
# Configure FFLAGS by setting BUILD_MODE to "debug","strict","vtune",or "grof"
BUILD_MODE ?=regular
# Keep pre-processed source code or not:
KEEP_PPSRC ?=false
# Allow additional FFLAGS to defaults without overriding them:
USER_FFLAGS ?=
# Allow additional link flags (e.g. -Wl,-rpath,<dir>) without overriding defaults.
# Note: MPI wrappers that inject their own -rpath flags (e.g. spack-built OpenMPI)
# make the linker ignore LD_RUN_PATH, so rpaths must be passed explicitly here.
USER_LDFLAGS ?=
# Build options, each yes or no (e.g. make MARBL=yes):
#   MARBL : compile and link the MARBL biogeochemistry library (MARBL_ROOT);
#           the namelist key use_marbl then switches it on at run time
#   PIO   : read and write joined NetCDF files with the ParallelIO library
#           (PIO_ROOT, PNETCDFHOME); the namelist cannot change this: a build
#           without PIO reads and writes one file per rank
MARBL ?= no
PIO ?= no
##############################
#       FILE EXTENSIONS      #

#unprocessed  Fortran 77 code
UPF77_ext = .F
#unprocessed  Fortran 90 code
UPF90_ext = .F90
#preprocessed Fortran 77 code
PPF77_ext = .f
#preprocessed Fortran 90 code
PPF90_ext = .f90
#object files
OBJ_ext = .o

##############################
#    PRELIMINARY CHECKS      #

ifeq ($(COMPILER),ifort)
    $(warning WARNING: COMPILER=ifort is deprecated as intel have discontinued support in favor of ifx. To compile with ifx, use COMPILER=intel)
endif

# If we're using MacOS, typically the filesystem is case-insensitive
# so we should use an alternative extension for preprocessed files:
OS := $(shell uname -s)
ifeq ($(OS),Darwin)
    PPF77_ext = .fpp
    PPF90_ext = .pp.f90
endif

## Setting MPI wrapper:
# Set compatible MPI wrappers based on selected compiler
ifeq ($(COMPILER),gnu)
    expected_fc := GNU Fortran
    compatible_wrappers := mpifort
else ifeq ($(COMPILER),intel)
    expected_fc := ifx
    compatible_wrappers := mpifort mpiifx
else ifeq ($(COMPILER),ifort)
    expected_fc := ifort
    compatible_wrappers := mpifort mpiifort
endif


# Detect and set MPI wrapper if set to `auto` above:
ifeq ($(MPI_WRAPPER),auto)
    MPI_WRAPPER := $(shell \
        for wrapper in $(compatible_wrappers); do \
            if $$wrapper --version 2>/dev/null | grep -q '$(expected_fc)'; then \
                echo $$wrapper; \
                break; \
            fi; \
        done)
    $(info INFO: Automatically selected MPI_WRAPPER=$(MPI_WRAPPER) based on COMPILER=$(COMPILER))
endif

# If MPI_WRAPPER is still 'auto', or is now empty, autodetect failed - make sure it's empty in both cases to catch
ifeq ($(MPI_WRAPPER),auto)
    $(MPI_WRAPPER):=
endif

# Fail if MPI_WRAPPER is empty:
ifeq ($(strip $(MPI_WRAPPER)),)
    $(error MPI_WRAPPER not set or make failed to auto-detect a suitable MPI wrapper for COMPILER=$(COMPILER). Tried the following wrappers: $(compatible_wrappers))
endif

# Fail if the user-chosen wrapper doesn't exist
ifeq ($(shell command -v $(MPI_WRAPPER) >/dev/null 2>&1 || echo missing),missing)
    $(error MPI_WRAPPER=$(MPI_WRAPPER) not found. Install it or set MPI_WRAPPER to a valid MPI wrapper)
endif

# Fail if the chosen wrapper doesn't wrap the chosen compiler
MPIVER := $(shell $(MPI_WRAPPER) --version | head -n1)
ifeq ($(findstring $(expected_fc),$(MPIVER)),)
    $(error COMPILER=$(COMPILER) expects $(expected_fc), but MPI_WRAPPER=$(MPI_WRAPPER) does not wrap $(expected_fc). Set COMPILER and MPI_WRAPPER to be compatible.)
endif

# Set compiler and linker to chosen wrapper
CFT := $(MPI_WRAPPER)
LDR := $(MPI_WRAPPER)


# For BUILD_MODE = "vtune" or "grof" always keep source code:
ifeq ($(BUILD_MODE),vtune)
   KEEP_PPSRC=true
else ifeq ($(BUILD_MODE),grof)
   KEEP_PPSRC=true
endif

# Build options: each must be yes or no. yes_no_option(NAME) stops with a
# message otherwise and gives true or false.
yes_no_option = $(if $(filter yes no,$($(1))),$(if $(filter yes,$($(1))),true,false),$(error $(1)=$($(1)): use $(1)=yes or $(1)=no))
USEMARBL := $(call yes_no_option,MARBL)
USEPIO := $(call yes_no_option,PIO)
# The build options are kept in build_options.txt, rewritten only when they
# change; every object depends on it (see Makefile), so changing an option
# recompiles everything.
# (Only in a ROMS build directory, which has main.F90: Tools-Roms includes
# this file too.)
BUILD_OPTIONS := MARBL=$(MARBL) PIO=$(PIO)
ifeq ($(wildcard main.F90),main.F90)
$(shell [ "$$(cat build_options.txt 2>/dev/null)" = "$(BUILD_OPTIONS)" ] || echo "$(BUILD_OPTIONS)" > build_options.txt)
endif

# C-preprocessor (cpp):
#	cpp from Intel compiler package "fpp" treats __IFC as
#	a pre-defined, so there is no need to include it into CPPFLAGS, but
#	the standard CPP is not aware of this.

#   Other compilers use /usr/bin/cpp, or cpp from PATH where it is missing
#   (e.g. compute nodes where only a GCC module provides cpp). /usr/bin/cpp
#   comes first because the cpp on PATH can be clang (e.g. in a conda env on
#   macOS), which rejects .F and .F90 files without -x c.
#   The CPP line below needs to have 'spaces' not 'tabs' unlike the rest.
ifeq ($(COMPILER),intel)
	CPP = fpp
	CPPFLAGS = -D__IFC -free -I${MPIHOME}/include -I${NETCDFHOME}/include -I${NETCDFFHOME}/include
else
        CPP = $(firstword $(wildcard /usr/bin/cpp) cpp)
	CPPFLAGS =  -traditional -D__IFC -Wno-invalid-pp-token -I${MPIHOME}/include -I${NETCDFHOME}/include -I${NETCDFFHOME}/include
endif
# MARBL=yes: set_global_definitions.h defines MARBL from ROMS_BUILD_MARBL
ifeq ($(USEMARBL),true)
	CPPFLAGS += -DROMS_BUILD_MARBL
endif
# PIO=yes: set_global_definitions.h defines PARALLEL_IO from ROMS_BUILD_PIO, in
# the same way
ifeq ($(USEPIO),true)
	CPPFLAGS += -DROMS_BUILD_PIO
endif

#   Since we no longer keep preprocessed files after compilation, if you want to still
#   see them to confirm what code is left after c-pre-processing (CPPFLAGS
#   removed) or for runtime debug line numbers, use the following
#   in the Compile/ folder (change 'main' for your file of interest):
#   /lib/cpp -traditional -D__IFC -P main$(UPF77_ext) | ./mpc > main.$(PPF77_ext)


# Path names (NetCDF libraries; the NHMG library is built and linked by Makefile):
	VPATH = ${MPIHOME}/include
	# CPATH is set but never exported, so it does not reach the compiler;
	# includes are handled explicitly via -I flags (CPPFLAGS/NETCDF*_INC/etc).
	CPATH = ${MPIHOME}/include

# Get netCDF paths and options ('shell' is needed to use command)
# Some systems return empty strings for `n{c,f}-config --args`, so using $(or as a fallback
	# On split installs (e.g. spack/Lmod HPC systems) netcdf-fortran lives in its
	# own prefix; NETCDFFHOME points at it. Defaults to NETCDFHOME for combined
	# prefixes (e.g. conda).
	NETCDFFHOME ?= $(NETCDFHOME)
	NETCDFF_INC=$(or $(shell nf-config --fflags), -I$(NETCDFFHOME)/include)
	NETCDFF_LIB=$(or $(shell nf-config --flibs) , -L$(NETCDFFHOME)/lib -L$(NETCDFHOME)/lib -lnetcdff -lnetcdf)
	NETCDFC_INC=$(or $(shell nc-config --cflags), -I$(NETCDFHOME)/include)
	NETCDFC_LIB=$(or $(shell nc-config --libs),   -L$(NETCDFHOME)/lib -lnetcdf)

ifeq ($(USEPIO),true)
        PNETCDF_INC= -I$(PNETCDFHOME)/include
        PNETCDF_LIB= -L$(PNETCDFHOME)/lib -lpnetcdf
endif

# MARBL
ifeq ($(USEMARBL),true)
    ifeq ($(COMPILER),gnu)
        MARBL_INC = -I$(MARBL_ROOT)/include/gnu-mpi
        MARBL_LIB = -L$(MARBL_ROOT)/lib -lmarbl-gnu-mpi
    else ifeq ($(COMPILER),intel)
        MARBL_INC = -I$(MARBL_ROOT)/include/intel-mpi
        MARBL_LIB = -L$(MARBL_ROOT)/lib -lmarbl-intel-mpi
    else ifeq ($(COMPILER),ifort)
        MARBL_INC = -I$(MARBL_ROOT)/include/intel-mpi
        MARBL_LIB = -L$(MARBL_ROOT)/lib -lmarbl-intel-mpi
    endif
endif

# PIO
# Link the archives by full path rather than -L/-l: compiler wrappers (e.g.
# conda's mpifort) put their own -L dirs first, which can contain an
# incompatible libpioc (e.g. from a serial ESMF build)
ifeq ($(USEPIO),true)
    ifeq ($(COMPILER),gnu)
        PIO_INC = -I/$(PIO_ROOT)/build/src/flib/ -I/$(PIO_ROOT)/build/src/clib/
        PIO_LIB = $(PIO_ROOT)/build/src/flib/libpiof.a $(PIO_ROOT)/build/src/clib/libpioc.a
    else ifeq ($(COMPILER),intel)
        PIO_INC = -I/$(PIO_ROOT)/build/src/flib/ -I/$(PIO_ROOT)/build/src/clib/
        PIO_LIB = $(PIO_ROOT)/build/src/flib/libpiof.a $(PIO_ROOT)/build/src/clib/libpioc.a
    else ifeq ($(COMPILER),ifort)
        PIO_INC = -I/$(PIO_ROOT)/build/src/flib/ -I/$(PIO_ROOT)/build/src/clib/
        PIO_LIB = $(PIO_ROOT)/build/src/flib/libpiof.a $(PIO_ROOT)/build/src/clib/libpioc.a
    endif
    # Compiler wrappers can also inject -I$CONDA_PREFIX/include ahead of all
    # user flags, so a stock parallelio's .mod files there (pulled in as a hard
    # dependency of esmf) shadow $(PIO_ROOT)'s regardless of PIO_INC ordering.
    # The module search checks the compile directory before any -I path, so
    # copy the fork's .mod files here to guarantee they win.
    PIO_MOD_COPY := $(shell cp -p $(PIO_ROOT)/build/src/flib/*.mod . 2>/dev/null)
endif

# Large memory runs (e.g. for bgc):
#	LARGE_MEM_FLAG = -mcmodel=medium
#	LARGE_MEM_FLAG = -mcmodel=large

# Fortran compiler flags:
ifeq ($(COMPILER),intel)
	CFTFLAGS= -pc64 -auto
else ifeq ($(COMPILER),ifort)
	CFTFLAGS= -pc64 -auto
endif

# Fortran compiler options:
CFTFLAGS += $(LARGE_MEM_FLAG)
CFT += $(CFTFLAGS)

# Fortran loader options:
LDFLAGS = $(CFTFLAGS) $(LARGE_MEM_FLAG) $(USER_LDFLAGS)
LDR += $(LDFLAGS)

# Fortran compiler options/flags:
# - Optimized: (-ip = additional interprocedural optimizations for single-file compilation. )
ifeq ($(COMPILER),ifort)
    FFLAGS = -O3 -ip  # Apply -ip only for ifort
else ifeq ($(COMPILER),intel)
    FFLAGS = -O3      # Do NOT use -ip for ifx
endif

# CPU target. Without one, Intel and GNU compilers emit generic SSE2 code
# with no AVX2 or FMA. AVX2+FMA is a safe baseline for any x86 cluster since
# ~2013 (Intel Haswell+, all AMD Zen). Intel's -x flags add a "genuine Intel"
# check and can refuse to run on AMD, so -march is used. Override with
# TARGET_FLAGS=-march=native (or =znver3, =skylake-avx512, ...) when building
# and running on one known node type; set TARGET_FLAGS= to disable.
ARCH := $(shell uname -m)
ifeq ($(ARCH),x86_64)
    ifeq ($(COMPILER),gnu)
        TARGET_FLAGS ?= -march=x86-64-v3
    else
        TARGET_FLAGS ?= -march=core-avx2
    endif
else
    TARGET_FLAGS ?=
endif
# TARGET_FLAGS is appended to FFLAGS below, after the per-compiler blocks,
# because those blocks assign FFLAGS wholesale and would discard it.

# Apply debug, strict, vtune, or grof settings for Intel compilers
ifeq ($(COMPILER),$(filter ifort intel, $(COMPILER)))
    ifeq ($(BUILD_MODE),debug)
        FFLAGS = -g -traceback
# -check all
    else ifeq ($(BUILD_MODE),test)
	FFLAGS = -O0 -init=zero -init=arrays
    else ifeq ($(BUILD_MODE),strict)
        FFLAGS += -fp-model strict
    else ifeq ($(BUILD_MODE),vtune)
        FFLAGS = -g -debug inline-debug-info -parallel-source-info=2
    else ifeq ($(BUILD_MODE),grof)
        FFLAGS += -pg
    endif
endif

# GNU compiler settings
ifeq ($(COMPILER),gnu)
    FFLAGS = -O3 -fallow-argument-mismatch
    ifeq ($(BUILD_MODE),debug)
        FFLAGS = -fallow-argument-mismatch -g -fbacktrace -fcheck=all
    else ifeq ($(BUILD_MODE),test)
	FFLAGS = -fallow-argument-mismatch -O0
    endif
endif

# CPU target (see TARGET_FLAGS above); skipped for debug/test builds.
ifneq ($(BUILD_MODE),$(filter debug test, $(BUILD_MODE)))
    FFLAGS += $(TARGET_FLAGS)
endif

# Options to link to libraries & modules (NetCDF, etc):
# Libraries go in link order: each comes before the libraries it calls, or a
# static library among them (e.g. a PnetCDF built without --enable-shared)
# leaves undefined references. The PIO archives call netCDF (nc_*) and PnetCDF
# (ncmpi_*), so they come first. PnetCDF comes after netCDF, which can call it.
        LCDF =
ifeq ($(USEPIO),true)
        LCDF += $(PIO_LIB)
endif
        LCDF += $(NETCDFF_LIB) $(NETCDFC_LIB)
ifeq ($(USEPIO),true)
        LCDF +=  $(PNETCDF_LIB)
        # PROTOTYPE (nc4_chunk_write): HDF5 C library (H5Dwrite_chunk) and zlib
        # (compress2), from netCDF's prefix unless HDF5_LIB is given
        HDF5_LIB ?= -L$(NETCDFHOME)/lib -lhdf5 -lz
        LCDF += $(HDF5_LIB)
endif
ifeq ($(USEMARBL),true)
	LCDF += $(MARBL_LIB)
endif
# PIO_INC must precede the netcdf includes: conda envs (e.g. via esmf) ship a
# stock parallelio whose pio.mod sits in the same include dir as netcdf, and
# gfortran searches -I paths in order — the fork's modules must win.
ifeq ($(USEPIO),true)
        LCDF += $(PIO_INC)
endif
	LCDF +=$(NETCDFF_INC) $(NETCDFC_INC)
ifeq ($(USEPIO),true)
        LCDF +=$(PNETCDF_INC)
endif
ifeq ($(USEMARBL),true)
	LCDF += $(MARBL_INC)
endif

FFLAGS+=$(USER_FFLAGS)
# Compilation rules for file types:
#   (used for every file until the final linking step)

# Clear make's built-in suffixes first: with them, rebuilding an object whose
# Fortran module file (.mod) exists matches the Modula-2 rule (.mod -> .o, m2c)
.SUFFIXES:
.SUFFIXES: $(OBJ_ext) $(PPF77_ext) $(UPF77_ext) $(UPF90_ext) $(PPF90_ext)

#Unprocessed F90 -> object file (typically .F90->.o)
$(UPF90_ext)$(OBJ_ext):
	$(CPP) -P $(CPPFLAGS) $*$(UPF90_ext)  > $*$(PPF90_ext)
	$(CFT) -c $(FFLAGS) -o $*$(OBJ_ext) $*$(PPF90_ext) $(LCDF)
	@if [ "$(KEEP_PPSRC)" = "false" ]; then rm -f $*$(PPF90_ext); fi

# Unprocessed F77 -> object file (typically .F->.o)
$(UPF77_ext)$(OBJ_ext):
	@$(CPP) -P $(CPPFLAGS) $*$(UPF77_ext) | mpc > $*$(PPF77_ext)
	$(CFT) -c $(FFLAGS) -o $*$(OBJ_ext) $*$(PPF77_ext) $(LCDF)
	@if [ "$(KEEP_PPSRC)" = "false" ]; then \
	   /bin/rm -f $*$(PPF77_ext); \
	fi
# unprocessed F77 -> preprocessed (typically .F ->.f)
$(UPF77_ext)$(PPF77_ext):
	$(CPP) -P $(CPPFLAGS) $*$(UPF77_ext) | mpc > $*$(PPF77_ext)
# preprocessed F77 -> object file (typically .f->.o)
$(PPF77_ext)$(OBJ_ext):
	$(CFT) -c $(FFLAGS) -o $*$(OBJ_ext) $*$(PPF77_ext) $(LCDF)
	@if [ "$(KEEP_PPSRC)" = "false" ]; then \
	   /bin/rm -f $*$(PPF77_ext); \
	fi
# Unprocessed F90 -> preprocessed F90
$(UPF90_ext)$(PPF90_ext):
	$(CPP) -P $(CPPFLAGS) $*$(UPF90_ext)  > $*$(PPF90_ext)
# preprocessed F90 -> object file
$(PPF90_ext)$(OBJ_ext):
	$(CFT) -c $(FFLAGS) -o $*$(OBJ_ext) $*$(PPF90_ext) $(LCDF)
$(UPF77_ext):
	$(CFT) -o $@ $(FFLAGS) $(LDFLAGS) $<
$(PPF77_ext):
	$(CFT) -o $@ $(FFLAGS) $(LDFLAGS) $<
$(PPF90_ext):
	$(CFT) -o $@ $(FFLAGS) $(LDFLAGS) $<
$(OBJ_ext):
	$(CFT) -o $@ $(FFLAGS) $(LDFLAGS) $<


# -------------------------------------------------------------

# Compiler settings info:

#	-fpp2 is required only if -openmp is present.
#	Not having -fpp2 here just causes compiler warning (-fpp is set to
#	level 2 by -openmp), but other than that has no effect.

#	Switch -pc80 increases precision of floating point operation to
#	64 bits (vs. 53 bits double precision default).
#
#	-qp  compiles and links for function profiling with  gprof(1);
#	this is the same as specifying -p or -pg.
#
#	Setting  FFLAGS = -O2 -mp (or lower optimization level) is needed
#	to pass ETALON_CHECK: -O3 causes roundoff-level differences from
#	the length of innermost i-loop (the results still pass ETALON_CHECK
#	if  NP_XI = NSUB_X = 1, regardless of partition in ETA-direction).
#	As of ifort v. 11.0.xxx -mp is superseeded by -fp-model <arg> flag.

#	Flags collected under LARGE_MEM_FLAG are needed only if exceeding
#	2 GBytes of memory: both -mcmodel (sets size of addressing pointers)
#	and -i-dynamic (ensures proper linking with Intel dynamic libraries
#	must be specified.

#	-pc = control of floating point precision
#	pc64 = double precision (53 bit)
#	pc80 = extended precision (64 bit)) - this is the default

#	-auto: This option places local variables (scalars and arrays of all
#	types), except those declared as SAVE, on the run-time stack. It is
#	as if the variables were declared with the AUTOMATIC attribute.
#	This option may provide a performance gain for your program, but if
#	your program depends on variables having the same value as the last
#	time the routine was invoked, your program may not function properly.
#   the default is 'auto-scalar'.

#	LARGE_MEM_FLAG:
#	-mcmodel: Tells the compiler to use a specific memory model to
#	generate code and store data.
#	-shared-intel: Causes Intel-provided libraries to be linked in
#	dynamically. This is the default for -mcmodel=medium or -mcmodel=large
#	(-shared-intel was previously -i-dynamic, now depracated)

#	LIBRARY & MODULE LINKING:
#	Had issues compiling ROMS to the Israeli cluster. This was because previously
#	LCDF was only including in the linking stage in Makefile. Now that we 'use' modules,
#	the compiler needs to find the module while compiling each file, otherwise it will
#	not know if those vars/subroutines used actually exist.
#	This was not an issue before with #include netcdf.inc because the external function
#	is declared within the source code, so it only needs to be linked at the end.
#	The order of $(NETCDFF_LIB) $(NETCDFC_LIB) was important, I am not sure why.
