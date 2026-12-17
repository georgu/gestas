
#------------------------------------------------------------------------
#
#    Copyright (C) 2024-2026  Georg Umgiesser
#    Copyright (C) 2026  Celia Laurent
#
#    This file is part of GESTAS.
#
#------------------------------------------------------------------------
#
# if BFM_HOME is set (exported from ../Makefile) the library libbfm0d.a
# is compiled, otherwise only the fake routines in bfm_fake.o
#
# BFM_HOME is the directory of the compiled BFM (pelagic configuration,
# e.g., bfm54-4shyfemcm compiled with OGS_PELAGIC) - BFM_var_list.h is
# taken from $(BFM_HOME)/include
#
#------------------------------------------------------------------------

DIR = bfm

LIBNAME = bfm0d
LIBDIR  = .

LIB = $(LIBDIR)/lib$(LIBNAME).a

ifeq ($(origin F77),default)
  F77 = gfortran
endif

ifneq ($(BFM_HOME),)
  INCL_BFM = -I$(BFM_HOME)/include
endif

FGNU_BOUNDS = -fcheck=all
TRAP_LIST = zero,invalid,overflow
FGNU_NOOPT = -g -fbacktrace -ffpe-trap=$(TRAP_LIST) $(FGNU_BOUNDS)

FFLAGS = -g -fimplicit-none $(FGNU_NOOPT) $(INCL_BFM)

OBJ  = \
        bfm0d_param.o \
        bfm0d.o \
        bfm0d_pelagic.o \
        bfm0d_benthic.o \

FAKE = bfm_fake.o

#------------------------------------------------------

default: compile

nothing:
	@true

ifeq ($(BFM_HOME),)
compile: $(FAKE) nothing
else
compile: $(LIB) nothing
endif

$(LIB): $(OBJ)
	ar rvs $(LIB) $(OBJ)

bfm0d.o bfm0d_pelagic.o bfm0d_benthic.o: bfm0d_param.o

clean:
	-rm -f *.o *.mod a.out

cleanall: clean
	-rm -f $(LIB)

#------------------------------------------------------

.SUFFIXES: .F .f90

.f.o:
	$(F77) -c $(FFLAGS) $<

.f90.o:
	$(F77) -c $(FFLAGS) $<

#------------------------------------------------------

