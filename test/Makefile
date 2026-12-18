
#------------------------------------------------------------------------
#
#    Copyright (C) 2024-2026  Georg Umgiesser
#
#    This file is part of GESTAS.
#
#------------------------------------------------------------------------

BINDIR = ../bin

SUBDIRS := $(shell ls -d */)

#-------------------------------------------------------

default:

list:
	ls $(SUBDIRS)

clean: nothing
	@$(BINDIR)/recursivemake $@ $(SUBDIRS)

cleanall: nothing
	@$(BINDIR)/recursivemake $@ $(SUBDIRS)

nothing:
	@true

#-------------------------------------------------------

