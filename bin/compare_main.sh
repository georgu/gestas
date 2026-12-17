#!/bin/sh
#
#------------------------------------------------------------------------
#
#    Copyright (C) 2024-2026  Georg Umgiesser
#
#    This file is part of GESTAS.
#
#------------------------------------------------------------------------
#
# compares the source files with their originals
#
#-------------------------------------------------------

shybase="$HOME/shyfem"
utildir="$shybase/src/utils/generic"

. $shybase/bin/colors.sh

files="clo.f90 convert.f90 lintp.f90 date.f90"

for file in $files
do
  #echo $file
  dir=$utildir
  cmp $dir/$file $file > /dev/null
  if [ $? -ne 0 ]; then
    echo "${red}$file differing...${normal}"
  else
    echo "${green}$file ok...${normal}"
  fi
done

#-------------------------------------------------------

