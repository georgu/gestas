#!/bin/bash
#
#------------------------------------------------------------------------
#
#    Copyright (C) 2024-2026  Georg Umgiesser
#
#    This file is part of GESTAS.
#
#------------------------------------------------------------------------
#
# plot results from gestas run
#
# expects files fort.301 ...
#
#------------------------------------------------------

what=$1
if [ $# -eq 0 ]; then
  echo "Usage: plot.sh {weutro|conz|wrt|steady|fluxes}"
  exit 0
fi

#------------------------------------------------------

MakeBoundNames()	#this extracts names of boundaries from flux files
{
  local files=$( ls fort.7* )

  local debug="NO"

  varbase=""
  vars=""
  varnames=()
  varnames+=( none )
  units=()
  units+=( none )

  for file in $files
  do
    first=$( head -1 $file )
    from=$( echo $first | sed -E 's/.*from box\s*//' | sed -e 's/ to box.*//' )
    filenumber=$( echo $file | sed -e 's/fort\.//' )
    if [ $from -lt 0 ]; then
      bound=$( echo $from | sed -e 's/-//' )
      echo "boundary found: $bound"
      #echo "$file   $filenumber"
      vars="$vars $filenumber "
      varnames+=( boundary_$bound )
      units+=( [m**3/s] )
    else
      varbase=$filenumber
    fi
  done

  if [ $debug = "YES" ]; then
    echo "varbase: $varbase"
    echo "vars: $vars"
    varnames_all=${varnames[@]}
    echo "varnames: $varnames_all"
    units_all=${units[@]}
    echo "units: $units_all"
  fi
}

#------------------------------------------------------

if [ $what = "weutro" ]; then
  varbase=300
  vars=$( seq 301 309 )
  varnames=( none nh3 no3 opo4 phyto cbod do on op zoo ) 
  units=( none [mg/L] [mg/L] [mg/L] [mg/L] [mg/L] [mg/L] [mg/L] [mg/L] [mg/L] )
elif [ $what = "weutro_sedim" ]; then
  varbase=320
  vars=$( seq 321 322 )
  varnames=( none opsed onsed ) 
  units=( none [mg/L] [mg/L] )
elif [ $what = "weutro_shell" ]; then
  varbase=330
  vars=$( seq 331 333 )
  varnames=( none shellfarm shellsize shelldiag )
  units=( none [mg/L] [mg/L] [mg/L] )
elif [ $what = "weutro_ulva" ]; then
  varbase=340
  vars=$( seq 341 342 )
  varnames=( none ulva_bio ulva_quota )
  units=( none [mg/L] [mg/L] )
elif [ $what = "conz" ]; then
  varbase=400
  vars=$( seq 401 409 )
  varnames=( none conz conz conz conz conz conz conz conz conz )
  units=( none [0-1] [0-1] [0-1] [0-1] [0-1] [0-1] [0-1] [0-1] [0-1] )
elif [ $what = "wrt" ]; then
  varbase=200
  vars=$( seq 201 209 )
  varnames=( none conz_wrt conz_conf age wrt conf none age_log conf_log none )
  units=( none [0-1] [0-1] [days] [days] [days] "" [days] [days] "" )
elif [ $what = "steady" ]; then
  varbase=150
  vars=$( seq 151 153 )
  varnames=( none conz conz conz )
  units=( none [0-200] [0-200] [0-2] )
elif [ $what = "fluxes" ]; then
  MakeBoundNames
else
  echo "cannot plot $what"
  exit 1
fi

#------------------------------------------------------

Rename()
{
  local name=$1
  shift

  for cfile in $*
  do
    i=$( echo $cfile | sed -e 's/.*\.//' )
    ii=$i
    [ $ii -lt 10 ] && ii="0$ii"
    #echo "$cfile  $i -> $ii"
    mv col.$i $name.$ii
  done
}

#------------------------------------------------------

rm -f col.* 
rm -f var_*.ps

for var in $vars
do
  file=fort.$var
  #[ ! -f $file ] && echo "No such file: $file" && exit 1
  [ ! -f $file ] && continue
  wvar=$(( var - varbase ))
  swvar="${var:1}"
  varname=${varnames[$wvar]}
  unit=${units[$wvar]}
  echo $file $wvar $swvar $varname
  if [ $what = "fluxes" ]; then
    splitcol $file
    Rename direction col.*
    title="section $swvar - $varname"
    gp -c -t "$title" -tx "date" -ty "$varname $unit" direction.*
  else
    splitcol $file
    Rename box col.*
    title="variable $wvar - $varname"
    gp -c -t "$title" -tx "date" -ty "$varname $unit" box.*
  fi
  mv out.ps var_$swvar.ps
done

rm -f box.*

out=all.$what.ps
gpsmerge var_*.ps > $out
echo "all plots are in $out"

#------------------------------------------------------

