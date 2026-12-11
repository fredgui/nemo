#
#
#
## --------- BEGIN EDIT  --------- ##

# compiler:
CC = g++
MPICXX = mpiCC

## GSL is always used, check the path below
GSL=1

# GSL library paths:
GSL_PATH = /usr/

## more compiling options:

# SILENT -> low verbosity version of Nemo
#SILENT=1

# DEBUG -> prints runtime debug information to stdout, creates `nemox.y.zD` version
#DEBUG=1

## plateform options:
## define (uncomment) what suites your needs (nothing needed for linux)
#MAC_ARM = 1
#MAC_x86 = 1
#WIN = 1
#MPI = 1

## install path (here, the `bin' directory in the home directory):
BIN_INSTALL = ~/bin/

#SPRNG library for parallel random number generation in MPI version:
SPRNG_PATH = ../sprng5/

## ---------- END EDIT ---------- ##

C_OPTS=-fPIC

# -std=c++11

# get the version tag from src/version.h using the bash script
VERSION =$(shell ./getVersion.sh)

#optimizations:
O_OPTS = -O3 -funroll-loops

LD_OPTS=-lstdc++

ifdef DEBUG
    BIN_NAME = nemo$(VERSION)D
    O_OPTS = -O0
    C_OPTS += -D_DEBUG_ -g #-pg
    W_OPTS = -Wall
else
    BIN_NAME = nemo$(VERSION)
endif

# print debug messages during recombination:
ifdef REC_DEBUG
   C_OPTS += -D_REC_DEBUG_
   BIN_NAME = nemo$(VERSION)D
endif

ifdef GSL
    C_OPTS += -DHAS_GSL
    LD_OPTS += -L$(GSL_PATH)lib -lgsl -lgslcblas
    CCINCL += -I$(GSL_PATH)include
endif

ifdef STATIC
    BIN_NAME = nemo$(VERSION)-static
    LD_OPTS += -static
endif

ifdef PROFILE
    C_OPTS += -pg
    LD_OPTS += -pg
endif

# verbosity
ifdef SILENT
    C_OPTS += -DLOW_VERBOSE
endif

# hardware POPCNT instruction (x86-64 Nehalem+ / AMD Barcelona+)
# defines __POPCNT__ and enables single-cycle popcount in bitstring
ifdef POPCNT
    C_OPTS += -mpopcnt
endif

ifdef VERBOSE
    BIN_NAME = nemo$(VERSION)V
endif

# Architecture-specific optimization (the build defaults to -march=native).
# Produces arch-tagged binaries so several variants can coexist on mixed-node clusters:
#   make ARCH=avx512         portable AVX-512 baseline (Skylake-X and later), 256-bit vectors,
#                            scalar hardware popcount         -> nemo<ver>-avx512
#   make ARCH=avx512vpopcnt  AVX-512 + VPOPCNTDQ (Ice Lake / Sapphire Rapids / Zen4), the popcount,
#                            AND and XOR word loops vectorize to vpopcntq/vpandq/vpxorq, 512-bit
#                                                              -> nemo<ver>-avx512vpopcnt
#   make ARCH=avx2           portable AVX2 fallback (Haswell / Zen1 and later), scalar hardware
#                            popcount + 256-bit bitwise ops    -> nemo<ver>-avx2
#   make ARCH=avx2popcnt     AVX2 with the on-demand hand-rolled SIMD popcount (-DBITSTRING_AVX2_POPCNT);
#                            only worth it for very large genomes on AVX2-only nodes
#                                                              -> nemo<ver>-avx2-popcnt
#   make ARCH=<gcc-arch>     any -march value (e.g. znver4, sapphirerapids, x86-64-v3, armv8-a);
#                            -march implies the matching -mtune where there is one
# Use `make archinfo` to see what a given node supports, then pick the matching binary.
ifdef ARCH
  ifeq ($(ARCH),native)
    C_OPTS += -march=native -mtune=native
  else ifeq ($(ARCH),avx512)
    C_OPTS += -march=x86-64-v4 -mtune=generic -mprefer-vector-width=256
    BIN_NAME := $(BIN_NAME)-avx512
  else ifeq ($(ARCH),avx512vpopcnt)
    C_OPTS += -march=x86-64-v4 -mavx512vpopcntdq -mavx512bitalg -mtune=icelake-server -mprefer-vector-width=512
    BIN_NAME := $(BIN_NAME)-avx512vpopcnt
  else ifeq ($(ARCH),avx2)
    C_OPTS += -march=x86-64-v3 -mtune=generic
    BIN_NAME := $(BIN_NAME)-avx2
  else ifeq ($(ARCH),avx2popcnt)
    C_OPTS += -march=x86-64-v3 -mtune=generic -DBITSTRING_AVX2_POPCNT
    BIN_NAME := $(BIN_NAME)-avx2-popcnt
  else
    C_OPTS += -march=$(ARCH)
    BIN_NAME := $(BIN_NAME)-$(ARCH)
  endif
else
  C_OPTS += -march=native
endif

#Platform specific instructions
# MPI specific
ifdef MPI
    CC = $(MPICXX)
    C_OPTS += -fPIE -DUSE_MPI
    SPRNG = 1
    LD_OPTS += -lmpi
## uncomment following for plateform specific path to header files
#    CCINCL = -I/global/software/mpich-1.2.5.2/ssh/include
  ifdef DEBUG_MPI
      C_OPTS += -DDEBUG_MPI
      BIN_NAME = nemo$(VERSION)D_mpi
  else
      BIN_NAME = nemo$(VERSION)_mpi
  endif
endif

ifdef SPRNG
    C_OPTS += -DHAS_SPRNG
    LD_OPTS += -L$(SPRNG_PATH)lib -lsprng
    CCINCL += -I$(SPRNG_PATH)include
endif

# MacOS specific
ifdef MAC_x86
    C_OPTS += -arch x86_64 -pipe -std=c++11 -target x86_64-apple-macos11
    LD_OPTS=-lstdc++ -L$(GSL_PATH)lib $(GSL_PATH)lib/libgsl.a $(GSL_PATH)lib/libgslcblas.a -target x86_64-apple-macos11
    BIN_NAME=nemo$(VERSION)-macIntel
endif

ifdef MAC_ARM
    C_OPTS += -arch arm64 -pipe -std=c++11 -target arm64-apple-macos11
    LD_OPTS=-lstdc++ -L$(GSL_PATH)lib $(GSL_PATH)lib/libgsl.a $(GSL_PATH)lib/libgslcblas.a -target arm64-apple-macos11
    BIN_NAME=nemo$(VERSION)-macARM
endif

ifdef WIN
    C_OPTS += -D_WINDOSE_
endif



BIN = bin/$(BIN_NAME)
CCFLAGS = $(C_OPTS) $(W_OPTS) $(O_OPTS)

SRC_PATH = src/
SOURCES = $(shell ls src/*.cc)

OBJ_PATH = src/
OBJECTS = $(shell for file in $(SOURCES);\
		do echo $$file | sed -e "s/\(.*\)\.cc/\1\.o/";echo " ";\
		done)

## RULES

all : bin Makefile

depend:
	makedepend -Y -Y$(CCINCL) -m $(SOURCES)

install: bin Makefile
	cp $(BIN) $(BIN_INSTALL)$(BIN_NAME)

bin : $(OBJECTS)
	$(CC) -o $(BIN) $(OBJECTS) $(LD_OPTS)

clean :
	rm -f $(OBJECTS)

cleaner: clean
	rm -f $(BIN) *.bak *~

# Report the CPU / compiler capabilities of the current host and recommend an ARCH preset.
#
# ON A CLUSTER, RUN THIS ON A COMPUTE NODE, not the login node:
#     srun -p <partition> --pty make archinfo
# Login and compute nodes routinely differ in CPU model. A binary built from the login
# node's capabilities either loses features on the compute nodes, or dies with SIGILL if
# the login node is the newer of the two. For cluster builds prefer an explicit
# ARCH=<gcc-arch> over the default -march=native: it is deterministic and immune to drift.
archinfo:
	@echo "== host =="
	@echo "  node    : $$(hostname)"
	@echo "  cpu     : $$(grep -m1 'model name' /proc/cpuinfo | cut -d: -f2- | sed 's/^ *//')"
	@echo "== compiler =="
	@echo "  $(CC)   : $$($(CC) --version | head -1)"
	@echo "  -march=native resolves to: $$($(CC) -march=native -Q --help=target 2>/dev/null | awk '$$1=="-march="{print $$2}')"
	@echo "== AVX-512 features visible to '$(CC) -march=native' =="
	@av=$$($(CC) -march=native -dM -E - </dev/null 2>/dev/null | grep -E "__AVX512" | sort); \
	 if [ -n "$$av" ]; then echo "$$av"; else echo "  (none)"; fi
	@echo "== recommended build =="
	@nat=$$($(CC) -march=native -Q --help=target 2>/dev/null | awk '$$1=="-march="{print $$2}'); \
	 defs=$$($(CC) -march=native -dM -E - </dev/null 2>/dev/null); \
	 vpop=$$(echo "$$defs" | grep -c __AVX512VPOPCNTDQ__); \
	 f512=$$(echo "$$defs" | grep -c __AVX512F__); \
	 avx2=$$(echo "$$defs" | grep -c __AVX2__); \
	 if [ -n "$$nat" ] && [ "$$nat" != "native" ] && [ "$$nat" != "x86-64" ]; then \
	   echo "  make ARCH=$$nat  <- preferred: vendor-tuned (-march=$$nat)"; \
	 fi; \
	 if [ "$$vpop" -ge 1 ]; then \
	   echo "  make ARCH=avx512vpopcnt  <- portable fallback; VPOPCNTDQ present, the bitstring"; \
	   echo "                              popcount kernels vectorise to vpopcntq"; \
	 elif [ "$$f512" -ge 1 ]; then \
	   echo "  make ARCH=avx512  <- portable fallback; AVX-512 without VPOPCNTDQ"; \
	 elif [ "$$avx2" -ge 1 ]; then \
	   echo "  make ARCH=avx2  <- no AVX-512; use ARCH=avx2popcnt for very large genomes"; \
	 else \
	   echo "  make  <- baseline; no AVX2/AVX-512 detected"; \
	 fi

$(OBJ_PATH)%.o: $(SRC_PATH)%.cc
	$(CC) $(CCFLAGS) -c $(SRC_PATH)$*.cc -o $(OBJ_PATH)$*.o $(CCINCL)

# DO NOT DELETE THIS LINE -- make depend depends on it.

src/basicsimulation.o: src/basicsimulation.h src/ttrait.h src/types.h
src/basicsimulation.o: src/simcomponent.h src/fileservices.h src/service.h
src/basicsimulation.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/basicsimulation.o: src/statservices.h src/statrecorder.h
src/basicsimulation.o: src/updaterservices.h src/binarystoragebuffer.h
src/basicsimulation.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/basicsimulation.o: src/individual.h src/ttrait_with_map.h
src/basicsimulation.o: src/MPStatHandler.h src/stathandler.h
src/basicsimulation.o: src/binarydataloader.h src/fileparser.h
src/basicsimulation.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/basicsimulation.o: src/tstring.h
src/binarydataloader.o: src/tstring.h src/output.h src/Uniform.h
src/binarydataloader.o: src/MPImanager.h src/binarydataloader.h
src/binarydataloader.o: src/binarystoragebuffer.h src/fileparser.h
src/binarydataloader.o: src/paramsparser.h src/basicsimulation.h src/ttrait.h
src/binarydataloader.o: src/types.h src/simcomponent.h src/fileservices.h
src/binarydataloader.o: src/service.h src/handler.h src/param.h src/tmatrix.h
src/binarydataloader.o: src/statservices.h src/statrecorder.h
src/binarydataloader.o: src/updaterservices.h src/lifecycleevent.h
src/binarydataloader.o: src/metapop.h src/indfactory.h src/individual.h
src/binarydataloader.o: src/ttrait_with_map.h src/MPStatHandler.h
src/binarydataloader.o: src/stathandler.h src/filehandler.h src/simenv.h
src/binarydataloader.o: src/simulation.h
src/binarydatasaver.o: src/metapop.h src/types.h src/indfactory.h
src/binarydatasaver.o: src/individual.h src/ttrait.h src/simcomponent.h
src/binarydatasaver.o: src/fileservices.h src/service.h src/handler.h
src/binarydatasaver.o: src/param.h src/tmatrix.h src/output.h
src/binarydatasaver.o: src/statservices.h src/statrecorder.h
src/binarydatasaver.o: src/updaterservices.h src/binarystoragebuffer.h
src/binarydatasaver.o: src/ttrait_with_map.h src/MPStatHandler.h
src/binarydatasaver.o: src/stathandler.h src/binarydataloader.h
src/binarydatasaver.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/binarydatasaver.o: src/filehandler.h src/binarydatasaver.h
src/binarydatasaver.o: src/lifecycleevent.h src/version.h src/simenv.h
src/binarydatasaver.o: src/simulation.h src/basicsimulation.h
src/binarystoragebuffer.o: src/binarystoragebuffer.h src/output.h
src/binarystoragebuffer.o: src/binarydatasaver.h src/lifecycleevent.h
src/binarystoragebuffer.o: src/param.h src/handler.h src/tmatrix.h
src/binarystoragebuffer.o: src/types.h src/simcomponent.h src/fileservices.h
src/binarystoragebuffer.o: src/service.h src/statservices.h
src/binarystoragebuffer.o: src/statrecorder.h src/updaterservices.h
src/binarystoragebuffer.o: src/metapop.h src/indfactory.h src/individual.h
src/binarystoragebuffer.o: src/ttrait.h src/ttrait_with_map.h
src/binarystoragebuffer.o: src/MPStatHandler.h src/stathandler.h
src/binarystoragebuffer.o: src/binarydataloader.h src/fileparser.h
src/binarystoragebuffer.o: src/paramsparser.h src/MPImanager.h
src/binarystoragebuffer.o: src/filehandler.h
src/bitstring.o: src/bitstring.h
src/filehandler.o: src/output.h src/filehandler.h src/handler.h
src/filehandler.o: src/fileservices.h src/service.h src/param.h src/tmatrix.h
src/filehandler.o: src/types.h src/LCEmisc.h src/lifecycleevent.h
src/filehandler.o: src/simcomponent.h src/statservices.h src/statrecorder.h
src/filehandler.o: src/updaterservices.h src/binarystoragebuffer.h
src/filehandler.o: src/metapop.h src/indfactory.h src/individual.h
src/filehandler.o: src/ttrait.h src/ttrait_with_map.h src/MPStatHandler.h
src/filehandler.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/filehandler.o: src/paramsparser.h src/MPImanager.h src/Uniform.h
src/filehandler.o: src/version.h
src/fileparser.o: src/fileparser.h src/paramsparser.h src/output.h
src/fileparser.o: src/MPImanager.h
src/fileservices.o: src/simcomponent.h src/fileservices.h src/service.h
src/fileservices.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/fileservices.o: src/types.h src/statservices.h src/statrecorder.h
src/fileservices.o: src/updaterservices.h src/binarystoragebuffer.h
src/fileservices.o: src/filehandler.h src/metapop.h src/indfactory.h
src/fileservices.o: src/individual.h src/ttrait.h src/ttrait_with_map.h
src/fileservices.o: src/MPStatHandler.h src/stathandler.h
src/fileservices.o: src/binarydataloader.h src/fileparser.h
src/fileservices.o: src/paramsparser.h src/MPImanager.h src/Uniform.h
src/indfactory.o: src/indfactory.h src/individual.h src/types.h src/ttrait.h
src/indfactory.o: src/simcomponent.h src/fileservices.h src/service.h
src/indfactory.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/indfactory.o: src/statservices.h src/statrecorder.h src/updaterservices.h
src/indfactory.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/indfactory.o: src/Uniform.h src/MPImanager.h
src/individual.o: src/individual.h src/types.h src/ttrait.h
src/individual.o: src/simcomponent.h src/fileservices.h src/service.h
src/individual.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/individual.o: src/statservices.h src/statrecorder.h src/updaterservices.h
src/individual.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/LCEbreed.o: src/output.h src/LCEbreed.h src/lifecycleevent.h src/param.h
src/LCEbreed.o: src/handler.h src/tmatrix.h src/types.h src/simcomponent.h
src/LCEbreed.o: src/fileservices.h src/service.h src/statservices.h
src/LCEbreed.o: src/statrecorder.h src/updaterservices.h
src/LCEbreed.o: src/binarystoragebuffer.h src/metapop.h src/indfactory.h
src/LCEbreed.o: src/individual.h src/ttrait.h src/ttrait_with_map.h
src/LCEbreed.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/LCEbreed.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/LCEbreed.o: src/filehandler.h src/Uniform.h src/simenv.h src/simulation.h
src/LCEbreed.o: src/basicsimulation.h src/tstring.h
src/LCEcomposite.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/LCEcomposite.o: src/ttrait.h src/types.h src/simcomponent.h
src/LCEcomposite.o: src/fileservices.h src/service.h src/handler.h
src/LCEcomposite.o: src/param.h src/tmatrix.h src/output.h src/statservices.h
src/LCEcomposite.o: src/statrecorder.h src/updaterservices.h
src/LCEcomposite.o: src/binarystoragebuffer.h src/lifecycleevent.h
src/LCEcomposite.o: src/metapop.h src/indfactory.h src/individual.h
src/LCEcomposite.o: src/ttrait_with_map.h src/MPStatHandler.h
src/LCEcomposite.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/LCEcomposite.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/LCEcomposite.o: src/LCEcomposite.h src/LCEbreed.h src/Uniform.h
src/LCEcomposite.o: src/LCEdisperse.h src/LCEselection.h
src/LCEdisperse.o: src/LCEdisperse.h src/lifecycleevent.h src/param.h
src/LCEdisperse.o: src/handler.h src/tmatrix.h src/output.h src/types.h
src/LCEdisperse.o: src/simcomponent.h src/fileservices.h src/service.h
src/LCEdisperse.o: src/statservices.h src/statrecorder.h
src/LCEdisperse.o: src/updaterservices.h src/binarystoragebuffer.h
src/LCEdisperse.o: src/metapop.h src/indfactory.h src/individual.h
src/LCEdisperse.o: src/ttrait.h src/ttrait_with_map.h src/MPStatHandler.h
src/LCEdisperse.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/LCEdisperse.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/LCEdisperse.o: src/Uniform.h
src/LCEmisc.o: src/LCEmisc.h src/types.h src/lifecycleevent.h src/param.h
src/LCEmisc.o: src/handler.h src/tmatrix.h src/output.h src/simcomponent.h
src/LCEmisc.o: src/fileservices.h src/service.h src/statservices.h
src/LCEmisc.o: src/statrecorder.h src/updaterservices.h
src/LCEmisc.o: src/binarystoragebuffer.h src/metapop.h src/indfactory.h
src/LCEmisc.o: src/individual.h src/ttrait.h src/ttrait_with_map.h
src/LCEmisc.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/LCEmisc.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/LCEmisc.o: src/filehandler.h src/Uniform.h src/tstring.h
src/LCEphenoexpression.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/LCEphenoexpression.o: src/ttrait.h src/types.h src/simcomponent.h
src/LCEphenoexpression.o: src/fileservices.h src/service.h src/handler.h
src/LCEphenoexpression.o: src/param.h src/tmatrix.h src/output.h
src/LCEphenoexpression.o: src/statservices.h src/statrecorder.h
src/LCEphenoexpression.o: src/updaterservices.h src/binarystoragebuffer.h
src/LCEphenoexpression.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/LCEphenoexpression.o: src/individual.h src/ttrait_with_map.h
src/LCEphenoexpression.o: src/MPStatHandler.h src/stathandler.h
src/LCEphenoexpression.o: src/binarydataloader.h src/fileparser.h
src/LCEphenoexpression.o: src/paramsparser.h src/MPImanager.h
src/LCEphenoexpression.o: src/filehandler.h src/LCEselection.h
src/LCEphenoexpression.o: src/LCEphenoexpression.h src/ttquanti.h
src/LCEphenoexpression.o: src/bitstring.h src/datatable.h src/Uniform.h
src/LCEphenoexpression.o: src/utils.h
src/LCEquanti.o: src/LCEquanti.h src/LCEbreed.h src/lifecycleevent.h
src/LCEquanti.o: src/param.h src/handler.h src/tmatrix.h src/output.h
src/LCEquanti.o: src/types.h src/simcomponent.h src/fileservices.h
src/LCEquanti.o: src/service.h src/statservices.h src/statrecorder.h
src/LCEquanti.o: src/updaterservices.h src/binarystoragebuffer.h
src/LCEquanti.o: src/metapop.h src/indfactory.h src/individual.h src/ttrait.h
src/LCEquanti.o: src/ttrait_with_map.h src/MPStatHandler.h src/stathandler.h
src/LCEquanti.o: src/binarydataloader.h src/fileparser.h src/paramsparser.h
src/LCEquanti.o: src/MPImanager.h src/filehandler.h src/Uniform.h
src/LCEquanti.o: src/ttquanti.h src/bitstring.h src/datatable.h
src/LCEquanti.o: src/ttneutralgenes.h src/utils.h
src/LCEselection.o: src/LCEselection.h src/lifecycleevent.h src/param.h
src/LCEselection.o: src/handler.h src/tmatrix.h src/output.h src/types.h
src/LCEselection.o: src/simcomponent.h src/fileservices.h src/service.h
src/LCEselection.o: src/statservices.h src/statrecorder.h
src/LCEselection.o: src/updaterservices.h src/binarystoragebuffer.h
src/LCEselection.o: src/metapop.h src/indfactory.h src/individual.h
src/LCEselection.o: src/ttrait.h src/ttrait_with_map.h src/MPStatHandler.h
src/LCEselection.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/LCEselection.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/LCEselection.o: src/Uniform.h src/utils.h src/tstring.h src/simenv.h
src/LCEselection.o: src/simulation.h src/basicsimulation.h
src/main.o: src/simulation.h src/basicsimulation.h src/ttrait.h src/types.h
src/main.o: src/simcomponent.h src/fileservices.h src/service.h src/handler.h
src/main.o: src/param.h src/tmatrix.h src/output.h src/statservices.h
src/main.o: src/statrecorder.h src/updaterservices.h
src/main.o: src/binarystoragebuffer.h src/lifecycleevent.h src/metapop.h
src/main.o: src/indfactory.h src/individual.h src/ttrait_with_map.h
src/main.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/main.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/main.o: src/filehandler.h src/simenv.h
src/metapop.o: src/Uniform.h src/output.h src/MPImanager.h src/metapop.h
src/metapop.o: src/types.h src/indfactory.h src/individual.h src/ttrait.h
src/metapop.o: src/simcomponent.h src/fileservices.h src/service.h
src/metapop.o: src/handler.h src/param.h src/tmatrix.h src/statservices.h
src/metapop.o: src/statrecorder.h src/updaterservices.h
src/metapop.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/metapop.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/metapop.o: src/fileparser.h src/paramsparser.h src/filehandler.h
src/metapop.o: src/lifecycleevent.h src/simulation.h src/basicsimulation.h
src/metapop.o: src/simenv.h src/tstring.h
src/MPImanager.o: src/simulation.h src/basicsimulation.h src/ttrait.h
src/MPImanager.o: src/types.h src/simcomponent.h src/fileservices.h
src/MPImanager.o: src/service.h src/handler.h src/param.h src/tmatrix.h
src/MPImanager.o: src/output.h src/statservices.h src/statrecorder.h
src/MPImanager.o: src/updaterservices.h src/binarystoragebuffer.h
src/MPImanager.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/MPImanager.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/MPImanager.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/MPImanager.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/MPImanager.o: src/binarydatasaver.h
src/MPStatHandler.o: src/MPStatHandler.h src/stathandler.h src/handler.h
src/MPStatHandler.o: src/statservices.h src/service.h src/statrecorder.h
src/MPStatHandler.o: src/types.h src/output.h src/metapop.h src/indfactory.h
src/MPStatHandler.o: src/individual.h src/ttrait.h src/simcomponent.h
src/MPStatHandler.o: src/fileservices.h src/param.h src/tmatrix.h
src/MPStatHandler.o: src/updaterservices.h src/binarystoragebuffer.h
src/MPStatHandler.o: src/ttrait_with_map.h src/binarydataloader.h
src/MPStatHandler.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/MPStatHandler.o: src/filehandler.h src/tstring.h
src/output.o: src/output.h src/MPImanager.h
src/param.o: src/paramsparser.h src/param.h src/handler.h src/tmatrix.h
src/param.o: src/output.h src/types.h src/tstring.h
src/paramsparser.o: src/paramsparser.h src/output.h src/tstring.h
src/paramsparser.o: src/tmatrix.h src/Uniform.h src/MPImanager.h
src/patch.o: src/metapop.h src/types.h src/indfactory.h src/individual.h
src/patch.o: src/ttrait.h src/simcomponent.h src/fileservices.h src/service.h
src/patch.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/patch.o: src/statservices.h src/statrecorder.h src/updaterservices.h
src/patch.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/patch.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/patch.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/patch.o: src/filehandler.h src/Uniform.h
src/servicenotifiers.o: src/servicenotifiers.h src/types.h
src/servicenotifiers.o: src/lifecycleevent.h src/param.h src/handler.h
src/servicenotifiers.o: src/tmatrix.h src/output.h src/simcomponent.h
src/servicenotifiers.o: src/fileservices.h src/service.h src/statservices.h
src/servicenotifiers.o: src/statrecorder.h src/updaterservices.h
src/servicenotifiers.o: src/binarystoragebuffer.h src/metapop.h
src/servicenotifiers.o: src/indfactory.h src/individual.h src/ttrait.h
src/servicenotifiers.o: src/ttrait_with_map.h src/MPStatHandler.h
src/servicenotifiers.o: src/stathandler.h src/binarydataloader.h
src/servicenotifiers.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/servicenotifiers.o: src/filehandler.h src/Uniform.h src/simenv.h
src/servicenotifiers.o: src/simulation.h src/basicsimulation.h src/tstring.h
src/simenv.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/simenv.o: src/ttrait.h src/types.h src/simcomponent.h src/fileservices.h
src/simenv.o: src/service.h src/handler.h src/param.h src/tmatrix.h
src/simenv.o: src/output.h src/statservices.h src/statrecorder.h
src/simenv.o: src/updaterservices.h src/binarystoragebuffer.h
src/simenv.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/simenv.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/simenv.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/simenv.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/simenv.o: src/binarydatasaver.h src/LCEmisc.h src/Uniform.h
src/simenv.o: src/LCEbreed.h src/LCEdisperse.h src/LCEselection.h
src/simenv.o: src/LCEcomposite.h src/LCEquanti.h src/ttquanti.h
src/simenv.o: src/bitstring.h src/datatable.h src/LCEphenoexpression.h
src/simenv.o: src/servicenotifiers.h src/ttneutralgenes.h
src/simenv.o: src/ttdeletmutations_bitstring.h src/ttdispersal.h
src/simenv.o: src/ttwolbachia.h src/ttbdmi.h
src/simulation.o: src/simulation.h src/basicsimulation.h src/ttrait.h
src/simulation.o: src/types.h src/simcomponent.h src/fileservices.h
src/simulation.o: src/service.h src/handler.h src/param.h src/tmatrix.h
src/simulation.o: src/output.h src/statservices.h src/statrecorder.h
src/simulation.o: src/updaterservices.h src/binarystoragebuffer.h
src/simulation.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/simulation.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/simulation.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/simulation.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/simulation.o: src/servicenotifiers.h src/Uniform.h src/version.h
src/simulation.o: src/tstring.h
src/stathandler.o: src/stathandler.h src/handler.h src/statservices.h
src/stathandler.o: src/service.h src/statrecorder.h src/types.h src/output.h
src/stathandler.o: src/metapop.h src/indfactory.h src/individual.h
src/stathandler.o: src/ttrait.h src/simcomponent.h src/fileservices.h
src/stathandler.o: src/param.h src/tmatrix.h src/updaterservices.h
src/stathandler.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/stathandler.o: src/MPStatHandler.h src/binarydataloader.h
src/stathandler.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/stathandler.o: src/filehandler.h src/simenv.h src/simulation.h
src/stathandler.o: src/basicsimulation.h src/lifecycleevent.h
src/stats_coa.o: src/ttneutralgenes.h src/ttrait_with_map.h src/ttrait.h
src/stats_coa.o: src/types.h src/simcomponent.h src/fileservices.h
src/stats_coa.o: src/service.h src/handler.h src/param.h src/tmatrix.h
src/stats_coa.o: src/output.h src/statservices.h src/statrecorder.h
src/stats_coa.o: src/updaterservices.h src/binarystoragebuffer.h
src/stats_coa.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/stats_coa.o: src/individual.h src/MPStatHandler.h src/stathandler.h
src/stats_coa.o: src/binarydataloader.h src/fileparser.h src/paramsparser.h
src/stats_coa.o: src/MPImanager.h src/filehandler.h src/datatable.h
src/stats_coa.o: src/Uniform.h
src/stats_delet_bitstring.o: src/ttdeletmutations_bitstring.h src/ttrait.h
src/stats_delet_bitstring.o: src/types.h src/simcomponent.h
src/stats_delet_bitstring.o: src/fileservices.h src/service.h src/handler.h
src/stats_delet_bitstring.o: src/param.h src/tmatrix.h src/output.h
src/stats_delet_bitstring.o: src/statservices.h src/statrecorder.h
src/stats_delet_bitstring.o: src/updaterservices.h src/binarystoragebuffer.h
src/stats_delet_bitstring.o: src/stathandler.h src/filehandler.h
src/stats_delet_bitstring.o: src/datatable.h src/metapop.h src/indfactory.h
src/stats_delet_bitstring.o: src/individual.h src/ttrait_with_map.h
src/stats_delet_bitstring.o: src/MPStatHandler.h src/binarydataloader.h
src/stats_delet_bitstring.o: src/fileparser.h src/paramsparser.h
src/stats_delet_bitstring.o: src/MPImanager.h src/bitstring.h src/Uniform.h
src/stats_demo.o: src/MPStatHandler.h src/stathandler.h src/handler.h
src/stats_demo.o: src/statservices.h src/service.h src/statrecorder.h
src/stats_demo.o: src/types.h src/output.h src/metapop.h src/indfactory.h
src/stats_demo.o: src/individual.h src/ttrait.h src/simcomponent.h
src/stats_demo.o: src/fileservices.h src/param.h src/tmatrix.h
src/stats_demo.o: src/updaterservices.h src/binarystoragebuffer.h
src/stats_demo.o: src/ttrait_with_map.h src/binarydataloader.h
src/stats_demo.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/stats_demo.o: src/filehandler.h
src/stats_disp.o: src/ttdispersal.h src/ttrait.h src/types.h
src/stats_disp.o: src/simcomponent.h src/fileservices.h src/service.h
src/stats_disp.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/stats_disp.o: src/statservices.h src/statrecorder.h src/updaterservices.h
src/stats_disp.o: src/binarystoragebuffer.h src/stathandler.h src/metapop.h
src/stats_disp.o: src/indfactory.h src/individual.h src/ttrait_with_map.h
src/stats_disp.o: src/MPStatHandler.h src/binarydataloader.h src/fileparser.h
src/stats_disp.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/statservices.o: src/statservices.h src/service.h src/handler.h
src/statservices.o: src/statrecorder.h src/types.h src/output.h
src/statservices.o: src/stathandler.h src/metapop.h src/indfactory.h
src/statservices.o: src/individual.h src/ttrait.h src/simcomponent.h
src/statservices.o: src/fileservices.h src/param.h src/tmatrix.h
src/statservices.o: src/updaterservices.h src/binarystoragebuffer.h
src/statservices.o: src/ttrait_with_map.h src/MPStatHandler.h
src/statservices.o: src/binarydataloader.h src/fileparser.h
src/statservices.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/statservices.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/statservices.o: src/lifecycleevent.h
src/stats_fstat.o: src/metapop.h src/types.h src/indfactory.h
src/stats_fstat.o: src/individual.h src/ttrait.h src/simcomponent.h
src/stats_fstat.o: src/fileservices.h src/service.h src/handler.h src/param.h
src/stats_fstat.o: src/tmatrix.h src/output.h src/statservices.h
src/stats_fstat.o: src/statrecorder.h src/updaterservices.h
src/stats_fstat.o: src/binarystoragebuffer.h src/ttrait_with_map.h
src/stats_fstat.o: src/MPStatHandler.h src/stathandler.h
src/stats_fstat.o: src/binarydataloader.h src/fileparser.h src/paramsparser.h
src/stats_fstat.o: src/MPImanager.h src/filehandler.h src/ttneutralgenes.h
src/stats_fstat.o: src/lifecycleevent.h src/datatable.h src/Uniform.h
src/stats_fstat.o: src/ttneutralgenes_bitstring.h src/bitstring.h
src/stats_wolbachia.o: src/ttwolbachia.h src/ttrait.h src/types.h
src/stats_wolbachia.o: src/simcomponent.h src/fileservices.h src/service.h
src/stats_wolbachia.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/stats_wolbachia.o: src/statservices.h src/statrecorder.h
src/stats_wolbachia.o: src/updaterservices.h src/binarystoragebuffer.h
src/stats_wolbachia.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/stats_wolbachia.o: src/individual.h src/ttrait_with_map.h
src/stats_wolbachia.o: src/MPStatHandler.h src/stathandler.h
src/stats_wolbachia.o: src/binarydataloader.h src/fileparser.h
src/stats_wolbachia.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/stats_wolbachia.o: src/Uniform.h src/LCEbreed.h
src/ttbdmi.o: src/ttbdmi.h src/ttrait.h src/types.h src/simcomponent.h
src/ttbdmi.o: src/fileservices.h src/service.h src/handler.h src/param.h
src/ttbdmi.o: src/tmatrix.h src/output.h src/statservices.h
src/ttbdmi.o: src/statrecorder.h src/updaterservices.h
src/ttbdmi.o: src/binarystoragebuffer.h src/stathandler.h src/filehandler.h
src/ttbdmi.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/ttbdmi.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/ttbdmi.o: src/binarydataloader.h src/fileparser.h src/paramsparser.h
src/ttbdmi.o: src/MPImanager.h src/bitstring.h src/Uniform.h src/tstring.h
src/ttdeletmutations_bitstring.o: src/ttdeletmutations_bitstring.h
src/ttdeletmutations_bitstring.o: src/ttrait.h src/types.h src/simcomponent.h
src/ttdeletmutations_bitstring.o: src/fileservices.h src/service.h
src/ttdeletmutations_bitstring.o: src/handler.h src/param.h src/tmatrix.h
src/ttdeletmutations_bitstring.o: src/output.h src/statservices.h
src/ttdeletmutations_bitstring.o: src/statrecorder.h src/updaterservices.h
src/ttdeletmutations_bitstring.o: src/binarystoragebuffer.h src/stathandler.h
src/ttdeletmutations_bitstring.o: src/filehandler.h src/datatable.h
src/ttdeletmutations_bitstring.o: src/metapop.h src/indfactory.h
src/ttdeletmutations_bitstring.o: src/individual.h src/ttrait_with_map.h
src/ttdeletmutations_bitstring.o: src/MPStatHandler.h src/binarydataloader.h
src/ttdeletmutations_bitstring.o: src/fileparser.h src/paramsparser.h
src/ttdeletmutations_bitstring.o: src/MPImanager.h src/bitstring.h
src/ttdeletmutations_bitstring.o: src/Uniform.h
src/ttdispersal.o: src/ttdispersal.h src/ttrait.h src/types.h
src/ttdispersal.o: src/simcomponent.h src/fileservices.h src/service.h
src/ttdispersal.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/ttdispersal.o: src/statservices.h src/statrecorder.h
src/ttdispersal.o: src/updaterservices.h src/binarystoragebuffer.h
src/ttdispersal.o: src/stathandler.h src/metapop.h src/indfactory.h
src/ttdispersal.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/ttdispersal.o: src/binarydataloader.h src/fileparser.h src/paramsparser.h
src/ttdispersal.o: src/MPImanager.h src/filehandler.h src/Uniform.h
src/ttdispersal.o: src/tstring.h
src/ttneutralgenes_bitstring.o: src/ttneutralgenes_bitstring.h
src/ttneutralgenes_bitstring.o: src/ttneutralgenes.h src/ttrait_with_map.h
src/ttneutralgenes_bitstring.o: src/ttrait.h src/types.h src/simcomponent.h
src/ttneutralgenes_bitstring.o: src/fileservices.h src/service.h
src/ttneutralgenes_bitstring.o: src/handler.h src/param.h src/tmatrix.h
src/ttneutralgenes_bitstring.o: src/output.h src/statservices.h
src/ttneutralgenes_bitstring.o: src/statrecorder.h src/updaterservices.h
src/ttneutralgenes_bitstring.o: src/binarystoragebuffer.h
src/ttneutralgenes_bitstring.o: src/lifecycleevent.h src/metapop.h
src/ttneutralgenes_bitstring.o: src/indfactory.h src/individual.h
src/ttneutralgenes_bitstring.o: src/MPStatHandler.h src/stathandler.h
src/ttneutralgenes_bitstring.o: src/binarydataloader.h src/fileparser.h
src/ttneutralgenes_bitstring.o: src/paramsparser.h src/MPImanager.h
src/ttneutralgenes_bitstring.o: src/filehandler.h src/datatable.h
src/ttneutralgenes_bitstring.o: src/Uniform.h src/bitstring.h
src/ttneutralgenes.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/ttneutralgenes.o: src/ttrait.h src/types.h src/simcomponent.h
src/ttneutralgenes.o: src/fileservices.h src/service.h src/handler.h
src/ttneutralgenes.o: src/param.h src/tmatrix.h src/output.h
src/ttneutralgenes.o: src/statservices.h src/statrecorder.h
src/ttneutralgenes.o: src/updaterservices.h src/binarystoragebuffer.h
src/ttneutralgenes.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/ttneutralgenes.o: src/individual.h src/ttrait_with_map.h
src/ttneutralgenes.o: src/MPStatHandler.h src/stathandler.h
src/ttneutralgenes.o: src/binarydataloader.h src/fileparser.h
src/ttneutralgenes.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/ttneutralgenes.o: src/ttneutralgenes.h src/datatable.h src/Uniform.h
src/ttneutralgenes.o: src/ttneutralgenes_bitstring.h src/bitstring.h
src/ttneutralgenes.o: src/tstring.h src/utils.h
src/ttquanti_bitstring.o: src/ttquanti_bitstring.h src/ttquanti.h
src/ttquanti_bitstring.o: src/ttrait_with_map.h src/ttrait.h src/types.h
src/ttquanti_bitstring.o: src/simcomponent.h src/fileservices.h src/service.h
src/ttquanti_bitstring.o: src/handler.h src/param.h src/tmatrix.h
src/ttquanti_bitstring.o: src/output.h src/statservices.h src/statrecorder.h
src/ttquanti_bitstring.o: src/updaterservices.h src/binarystoragebuffer.h
src/ttquanti_bitstring.o: src/bitstring.h src/filehandler.h src/stathandler.h
src/ttquanti_bitstring.o: src/metapop.h src/indfactory.h src/individual.h
src/ttquanti_bitstring.o: src/MPStatHandler.h src/binarydataloader.h
src/ttquanti_bitstring.o: src/fileparser.h src/paramsparser.h
src/ttquanti_bitstring.o: src/MPImanager.h src/datatable.h src/Uniform.h
src/ttquanti.o: src/simenv.h src/simulation.h src/basicsimulation.h
src/ttquanti.o: src/ttrait.h src/types.h src/simcomponent.h
src/ttquanti.o: src/fileservices.h src/service.h src/handler.h src/param.h
src/ttquanti.o: src/tmatrix.h src/output.h src/statservices.h
src/ttquanti.o: src/statrecorder.h src/updaterservices.h
src/ttquanti.o: src/binarystoragebuffer.h src/lifecycleevent.h src/metapop.h
src/ttquanti.o: src/indfactory.h src/individual.h src/ttrait_with_map.h
src/ttquanti.o: src/MPStatHandler.h src/stathandler.h src/binarydataloader.h
src/ttquanti.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/ttquanti.o: src/filehandler.h src/ttquanti.h src/bitstring.h
src/ttquanti.o: src/datatable.h src/Uniform.h src/ttquanti_bitstring.h
src/ttquanti.o: src/ttquanti_epistasis.h src/tstring.h src/utils.h
src/ttquanti_epistasis.o: src/ttquanti.h src/ttrait_with_map.h src/ttrait.h
src/ttquanti_epistasis.o: src/types.h src/simcomponent.h src/fileservices.h
src/ttquanti_epistasis.o: src/service.h src/handler.h src/param.h
src/ttquanti_epistasis.o: src/tmatrix.h src/output.h src/statservices.h
src/ttquanti_epistasis.o: src/statrecorder.h src/updaterservices.h
src/ttquanti_epistasis.o: src/binarystoragebuffer.h src/bitstring.h
src/ttquanti_epistasis.o: src/filehandler.h src/stathandler.h src/metapop.h
src/ttquanti_epistasis.o: src/indfactory.h src/individual.h
src/ttquanti_epistasis.o: src/MPStatHandler.h src/binarydataloader.h
src/ttquanti_epistasis.o: src/fileparser.h src/paramsparser.h
src/ttquanti_epistasis.o: src/MPImanager.h src/datatable.h src/Uniform.h
src/ttquanti_epistasis.o: src/ttquanti_bitstring.h src/ttquanti_epistasis.h
src/ttquanti_epistasis.o: src/utils.h
src/ttrait_with_map.o: src/ttrait_with_map.h src/ttrait.h src/types.h
src/ttrait_with_map.o: src/simcomponent.h src/fileservices.h src/service.h
src/ttrait_with_map.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/ttrait_with_map.o: src/statservices.h src/statrecorder.h
src/ttrait_with_map.o: src/updaterservices.h src/binarystoragebuffer.h
src/ttrait_with_map.o: src/Uniform.h src/MPImanager.h src/tstring.h
src/ttwolbachia.o: src/ttwolbachia.h src/ttrait.h src/types.h
src/ttwolbachia.o: src/simcomponent.h src/fileservices.h src/service.h
src/ttwolbachia.o: src/handler.h src/param.h src/tmatrix.h src/output.h
src/ttwolbachia.o: src/statservices.h src/statrecorder.h
src/ttwolbachia.o: src/updaterservices.h src/binarystoragebuffer.h
src/ttwolbachia.o: src/lifecycleevent.h src/metapop.h src/indfactory.h
src/ttwolbachia.o: src/individual.h src/ttrait_with_map.h src/MPStatHandler.h
src/ttwolbachia.o: src/stathandler.h src/binarydataloader.h src/fileparser.h
src/ttwolbachia.o: src/paramsparser.h src/MPImanager.h src/filehandler.h
src/ttwolbachia.o: src/Uniform.h src/LCEbreed.h src/simenv.h src/simulation.h
src/ttwolbachia.o: src/basicsimulation.h src/utils.h
src/updaterservices.o: src/updaterservices.h src/service.h src/handler.h
src/updaterservices.o: src/param.h src/tmatrix.h src/output.h src/types.h
src/updaterservices.o: src/simcomponent.h src/fileservices.h
src/updaterservices.o: src/statservices.h src/statrecorder.h
src/updaterservices.o: src/binarystoragebuffer.h src/lifecycleevent.h
src/updaterservices.o: src/metapop.h src/indfactory.h src/individual.h
src/updaterservices.o: src/ttrait.h src/ttrait_with_map.h src/MPStatHandler.h
src/updaterservices.o: src/stathandler.h src/binarydataloader.h
src/updaterservices.o: src/fileparser.h src/paramsparser.h src/MPImanager.h
src/updaterservices.o: src/filehandler.h
src/utils.o: src/utils.h src/types.h src/tmatrix.h src/output.h src/Uniform.h
src/utils.o: src/MPImanager.h
