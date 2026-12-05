#!/bin/bash
# repeat.sh <name> <seed> [MPI ranks]: the whole slide-hold-slide of the contact <name> again with another random seed (velocities and
# thermostats from the start): <name>_s<seed>.  Repeats give the scatter of the peak forces (the error of the healing rate).
set -u
B=$1; SD=$2; NP=${3:-16}; cd "$(dirname "$0")"
N=${B}_s$SD
for f in data settings json; do [ -f $N.$f ] || cp $B.$f $N.$f; done
[ "$(python3 -c "import json; print(json.load(open('$B.json')).get('n_water', 0) > 0)")" = True ] && export TLOAD=${TLOAD:-200}
SEED=$SD bash contact_run.sh $N $NP
