#!/bin/bash
# tseries.sh <name> "<temperatures, K>" [MPI ranks]: the contact <name> (.data .settings .json in this folder) equilibrated, loaded (FN=5 nN,
# TLOAD=200 ps: Wang, Meng et al. heat for 200 ps) and slid DSLIDE=40 A at each temperature, no hold (contact_run.sh SHS=0), a frame every
# DUMP_PS=1 ps.  Names <name>_T<temperature>.  The temperature series of Wang, Meng et al. (arXiv:2603.16921): friction, area, H-bonds against T.
set -u
B=$1; TS=$2; NP=${3:-16}; cd "$(dirname "$0")"
for TK in $TS; do
  N=${B}_T$TK
  for f in data settings json; do [ -f $N.$f ] || cp $B.$f $N.$f; done
  T=$TK FN=${FN:-5} SHS=0 TLOAD=${TLOAD:-200} DSLIDE=${DSLIDE:-40} DUMP_PS=${DUMP_PS:-1} bash contact_run.sh $N $NP
done
