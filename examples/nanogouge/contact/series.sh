#!/bin/bash
# series.sh <name> "<loads, nN>" [MPI ranks]: the contact <name> (.data .settings .json in this folder) slid DSLIDE=40 A at each load, no hold
# (contact_run.sh SHS=0), a frame every DUMP_PS=1 ps.  Every load starts from the same equilibrated state (<name>.equil.restart if it is
# here, else that of the first load).  Names <name>_F<load>.  A friction-load series as Wang, Meng et al. (arXiv:2603.16921): mu, adhesion.
set -u
B=$1; LOADS=$2; NP=${3:-16}; cd "$(dirname "$0")"
E=""; [ -f $B.equil.restart ] && E=$B.equil.restart
for F in $LOADS; do
  N=${B}_F$F
  for f in data settings json; do [ -f $N.$f ] || cp $B.$f $N.$f; done
  if [ -n "$E" ] && [ ! -f $N.equil.done ]; then cp $E $N.equil.restart; echo "copy of $E" > $N.equil.done; fi
  FN=$F SHS=0 DSLIDE=${DSLIDE:-40} DUMP_PS=${DUMP_PS:-1} bash contact_run.sh $N $NP
  [ -z "$E" ] && [ -f $N.equil.restart ] && E=$N.equil.restart
done
