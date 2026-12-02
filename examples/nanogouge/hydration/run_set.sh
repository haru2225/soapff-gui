#!/bin/bash
# Run several (T, sigma_eff) conditions of in.hyd side by side on one PC (run it in tmux):
#   bash run_set.sh "300:50 400:150 500:50 550:150" [MPI ranks per run, 4] [time limit of the loaded part, 10:45:00] [data stem, hyd2w] [Pf MPa, 100]
# Each condition in runs/<stem>_T<T>_s<sig>/ (hyd.dat, hyd.dump, log.lammps, done.txt).  Counting cylinder from <stem>.json.
set -u
cd "$(dirname "$0")"
LIST=$1; NP=${2:-4}; TL=${3:-10:45:00}; ST=${4:-hyd2w}; PF=${5:-100}
MPIRUN=${MPIRUN:-/usr/bin/mpirun}; LMP=${LMP:-/usr/bin/lmp}
CYL=$(python3 -c "import json; d=json.load(open('$ST.json')); print(f\"-var cx {d['cx']:.4f} -var cy {d['cy']:.4f} -var cz {d['cz']:.4f} -var rcnt {d['r_cnt']:.4f} -var area {d['area']:.2f} -var nlay {d['n_layer_atoms']} -var tna {d['type_na']} -var tow {d['type_ow']}\")")
for c in $LIST; do
  T=${c%%:*}; S=${c##*:}; D=runs/${ST}_T${T}_s${S}; mkdir -p $D; cp in.hyd $ST.data $ST.settings $ST.json $D/
  ( cd $D && date '+%F %T start' > done.txt && $MPIRUN --bind-to none --use-hwthread-cpus --oversubscribe -np $NP $LMP -in in.hyd \
      -var data $ST.data -var settings $ST.settings -var T $T -var sig $S -var Pf $PF -var seed $((1000 + T + S)) $CYL -var tlimit $TL \
      -log log.lammps -screen none > run.out 2>&1; echo "exit $? $(date '+%F %T')" >> done.txt ) &
  sleep 2
done
wait
echo "all done $(date '+%F %T')"
