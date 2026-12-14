
# Makefile for Clawpack code in this directory.
# This version only sets the local files and frequently changed
# options, and then includes the standard makefile pointed to by CLAWMAKE.
# Equations: SV (Saint-Venant, default) or SGN (Serre-Green-Naghdi), read in the configuration file.
# SGN uses the linear solver of GeoClaw (GMRES, Clawpack >= 5.15): neither PETSc nor MPI is needed.
# It is compiled in a private copy of Clawpack (boussinesq/clawpack_copy.sh), because the Boussinesq
# and Saint-Venant solvers compile the same library files with different modules.
EQUATIONS := $(shell sed -n 's/^  equations: *//p' ../impulse_configuration.yaml)
ifeq ($(EQUATIONS),SGN)
  WAVE_BOUSS_DIR ?= $(HOME)/.wave_boussinesq
  override CLAW := $(shell bash $(CURDIR)/boussinesq/clawpack_copy.sh "$(CLAW)" "$(WAVE_BOUSS_DIR)")
else
  EQUATIONS := SV
endif
# the two solvers use different library files: delete the local objects when the equations change
$(shell [ "$$(cat .equations 2>/dev/null)" = "$(EQUATIONS)" ] || { rm -f *.o *.mod boussinesq/*.o xgeoclaw; echo $(EQUATIONS) > .equations; })

CLAWMAKE = $(CLAW)/clawutil/src/Makefile.common

# See the above file for details and a list of make options, or type
#   make .help
# at the unix prompt.


# Adjust these variables if desired:
# ----------------------------------

CLAW_PKG = geoclaw                  # Clawpack package to use
EXE = xgeoclaw                 # Executable to create
SETRUN_FILE = setrun.py        # File containing function to make data
OUTDIR = _output               # Directory for output
SETPLOT_FILE = setplot.py      # File containing function to set plots
PLOTDIR = _plots               # Directory for plots

# Environment variable FC should be set to fortran compiler, e.g. gfortran

# Compiler flags can be specified here or set as an environment variable
FFLAGS ?= -O2 -fopenmp
OMP_NUM_THREADS = 8

ifeq ($(EQUATIONS),SGN)
  EXE = $(CURDIR)/xgeoclaw
  FFLAGS = -O2 -fopenmp -std=legacy -ffree-line-length-none
endif


# ---------------------------------
# package sources for this program:
# ---------------------------------

GEOLIB = $(CLAW)/geoclaw/src/2d/shallow
ifeq ($(EQUATIONS),SGN)
  include $(CLAW)/geoclaw/src/2d/bouss/Makefile.bouss
else
  include $(GEOLIB)/Makefile.geoclaw
endif

# ---------------------------------------
# package sources specifically to exclude
# (i.e. if a custom replacement source 
#  under a different name is provided)
# ---------------------------------------

EXCLUDE_MODULES = \

EXCLUDE_SOURCES = \

# ----------------------------------------
# List of custom sources for this program:
# ----------------------------------------

MODULES = \
	./fgout_module.f90 \
	./waves_utilities.f90 \
	./shore_inflow_module.f90 \
	./qinit_module.f90 \


SOURCES = \
  ./setprob.f90 \
  ./bc2amr.f90 \
  ./qinit.f90 \
  ./src2.f90 \
  $(CLAW)/riemann/src/rpn2_geoclaw.f \
  $(CLAW)/riemann/src/rpt2_geoclaw.f \
  $(CLAW)/riemann/src/geoclaw_riemann_utils.f \


ifeq ($(EQUATIONS),SGN)
  SOURCES += ./boussinesq/valout.f90
endif

#-------------------------------------------------------------------
# Include Makefile containing standard definitions and make options:
include $(CLAWMAKE)


