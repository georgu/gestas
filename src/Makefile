
#------------------------------------------------------------------------
#
#    Copyright (C) 2024-2026  Georg Umgiesser
#
#    This file is part of GESTAS.
#
#------------------------------------------------------------------------

#-----------------------------------------------------------

DIR = gestas

#-----------------------------------------------------------

MAKEFLAGS += --no-print-directory

BINDIR = ../bin
FEMBIN = $(HOME)/shyfem/bin
FEMBIN = $(BINDIR)
MAKEDEPEND = $(FEMBIN)/mkdp.pl
MODDIR = .

SUBDIRS = bfm test data weutro
SUBDIRS = bfm weutro aquabc

DATE=`date +%Y-%m-%d`

FGNU_BOUNDS = -fcheck=all
TRAP_LIST = zero,invalid,overflow
FGNU_NOOPT = -g -fbacktrace -ffpe-trap=$(TRAP_LIST) $(FGNU_BOUNDS)

F77 = gfortran
FFLAGS = -g -fimplicit-none
FFLAGS = -g -fimplicit-none $(FGNU_NOOPT)
LFLAGS =

WHAT = weutro aquabc bfm

AQUABC = aquabc
AQUABCOBJ = aquabc/aquabc_fake.o
AQUABCDIR = /home/georg/work/aquabc/ESTAS_AQUABC/modelCore/build
AQUABCLIB = -L$(AQUABCDIR) -laquabc

WEUTRO = weutro
WEUTRODIR = $(WEUTRO)
WEUTRONAME = lib$(WEUTRO).a
WEUTROLIB = -L$(WEUTRODIR) -l$(WEUTRO)

#-----------------------------------------------------------
# BFM: if BFM_HOME is set (here or in the environment) the real
# BFM is linked, otherwise only fake routines (-bfm then stops)
#
# BFM_HOME	compiled BFM (pelagic, e.g. bfm54-4shyfemcm OGS_PELAGIC)
# NETCDF_DIR	netcdf-fortran installation used to compile BFM
# BFM_FC	compiler used for BFM (must be the same for gestas)
#-----------------------------------------------------------

BFM = bfm
BFMDIR = $(BFM)

BFM_HOME ?=
NETCDF_DIR ?= $(NETCDF_FORTRAN_HOME)
BFM_FC ?= mpif90

ifeq ($(BFM_HOME),)
  BFMOBJ = bfm/bfm_fake.o
  BFMLIB =
else
  BFMOBJ =
  BFMLIB = -L$(BFMDIR) -lbfm0d -L$(BFM_HOME)/lib -lbfm \
		-L$(NETCDF_DIR)/lib -lnetcdff -lnetcdf
  F77 = $(BFM_FC)
endif

export F77 BFM_HOME

LIB = $(AQUABCLIB)
LIB = $(WEUTROLIB) $(BFMLIB)

OBJS1 = subdate.o subscn.o sublintp.o subclo.o
OBJS1 = date.o convert.o lintp.o clo.o
OBJS2 = gestas.o gestas_util.o \
		gestas_scalar.o gestas_wrt.o gestas_conz.o \
		gestas_steady.o \
		gestas_weutro.o \
		gestas_aquabc.o \
		gestas_perpetual.o \
		gestas_read.o \
		gestas_out.o \
		gestas_bfm.o \

		#gestas_aquabc.o \

OBJS = $(OBJS1) $(OBJS2) $(AQUABCOBJ) $(BFMOBJ)
EXES = boxinf boxindex boxscan gestas fileinf simplediff

#-----------------------------------------------------------

default: weutro aquabc bfm $(EXES) links
#default: $(LIB) $(EXES)

links:
	@$(FEMBIN)/symlink $(BINDIR) $(EXES)

all: default

$(AQUABC):
	cd $(AQUABC); make

weutro:
	cd $(WEUTRODIR); make

bfm:
	cd $(BFMDIR); make

boxinf: clo.o boxutil.o boxinf.o
	gfortran -o $@ clo.o boxutil.o $@.o

fileinf: clo.o fileinf.o
	gfortran -o $@ clo.o $@.o

boxindex: boxindex.o
	gfortran -o $@ $@.f90

boxscan: boxscan.o
	gfortran -o $@ $@.f90

gestas: $(WHAT) $(OBJS)
	$(F77) $(LFLAGS) $(OBJS) $(LIB) -o $@

simplediff: simplediff.o
	gfortran -o $@ $@.f90

#-----------------------------------------------------------

compare:
	$(BINDIR)/compare_main.sh
	cd weutro; make compare

depend:
	@$(MAKEDEPEND) -moddir=$(MODDIR) *.f90

#-----------------------------------------------------------

clean: cleanlinks
	-rm -f a.out
	-rm -f $(EXES)
	-rm -f *.o
	-rm -f *.mod
	-rm -f ggg hhh
	-rm -f *.tmp *.bak
	$(FEMBIN)/recursivemake $@ $(SUBDIRS)

cleanlinks:
	@$(FEMBIN)/symlink -remove $(BINDIR) $(EXES)

cleanall: clean
	-rm -f $(DIR)*.zip
	$(FEMBIN)/recursivemake $@ $(SUBDIRS)

zip: cleanall
	zip $(DIR).zip *
	zip $(DIR).zip bfm/*
	zip $(DIR).zip data/*
	zip $(DIR).zip test/*
	zip $(DIR).zip weutro/*
	mv $(DIR).zip $(DIR)_$(DATE).zip

#-----------------------------------------------------------

.PHONY: clean cleanall weutro aquabc bfm

.f.o:
	$(F77) -c $(FFLAGS) $(MODULES) $<

.f90.o:
	$(F77) -c $(FFLAGS) $(MODULES) $<

%.o: %.f90
	$(F77) $(FFLAGS) $(MODULES) -c $<

#---------------------------------------------------------

# DO NOT DELETE THIS LINE -- make depend depends on it.

./boxes.mod: gestas.o
./boxes_aqua_bc.mod: gestas_aquabc.o
./boxes_bfm.mod: gestas_bfm.o
./boxes_conz.mod: gestas_conz.o
./boxes_scalar.mod: gestas_scalar.o
./boxes_steady.mod: gestas_steady.o
./boxes_weutro.mod: gestas_weutro.o
./boxes_wrt.mod: gestas_wrt.o
./clo.mod: clo.o
./mod_boxinf.mod: boxinf.o
./mod_boxutil.mod: boxutil.o
./mod_date.mod: date.o
./mod_fileinf.mod: fileinf.o
./mod_lintp.mod: lintp.o
./scan_string.mod: convert.o
boxinf.o: ./clo.mod ./mod_boxutil.mod
fileinf.o: ./clo.mod
gestas.o: ./clo.mod ./mod_date.mod ./mod_lintp.mod
gestas_aquabc.o: ./boxes.mod ./mod_lintp.mod
gestas_bfm.o: ./boxes.mod ./mod_lintp.mod
gestas_conz.o: ./boxes.mod
gestas_out.o: ./boxes.mod
gestas_perpetual.o: ./boxes.mod ./mod_date.mod
gestas_read.o: ./boxes.mod ./mod_date.mod
gestas_scalar.o: ./boxes.mod ./mod_date.mod
gestas_steady.o: ./boxes.mod
gestas_weutro.o: ./boxes.mod ./mod_date.mod ./mod_lintp.mod
gestas_wrt.o: ./boxes.mod
lintp.o: ./mod_date.mod

