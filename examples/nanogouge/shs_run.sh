#!/bin/bash
# Slide-hold-slide (lammps/in.06_shs) in a run folder whose shear is done (shear_<s>_final.data), on a PC without PBS:
#   1 hold at constant normal stress (np), restarts at TH_NP (ps)      2 reshear without hold (t0, the control)
#   3 reshear from each np restart                                       4 hold at constant volume (nv), restarts at TH_NV
#   5 reshear from each nv restart
# Steps already done (their .done file) are skipped, so it can be started again.  Run it in tmux:
#   tmux new -s shs 'bash shs_run.sh RUN_N54_nro_w0.05_water 16; bash'
#   bash shs_run.sh <run folder> [MPI ranks = all hardware threads]
# env: SIG=5.6  RATE=<rate of config.env, else 3.16e-6>  GRE=0.2 (strain of a reshear)  TH_NP="10 30 100 300"  TH_NV="10 30 100"
#      LMP=/usr/bin/lmp  MPIRUN=mpirun  IN=<this folder>/lammps/in.06_shs.   Log: <run folder>/shs.log
#      A part only (e.g. the work split over two computers): NP_HOLD=0 (no np hold here), T0=0 (no control), RE_NP="10 30" (np reshears
#      from these restarts only; default TH_NP), NV=0 (no nv hold and reshears), WAIT=1 (wait for each restart to appear, e.g. copied
#      from the other computer: copy to a temporary name, then mv)
set -u
D=${1:?usage: bash shs_run.sh <run folder> [MPI ranks]}
NP=${2:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}
HERE=$(cd "$(dirname "$0")" && pwd)
IN=${IN:-$HERE/lammps/in.06_shs}
LMP=${LMP:-$(command -v lmp || command -v lmp_mpi)}; MPIRUN=${MPIRUN:-mpirun}
SIG=${SIG:-5.6}; GRE=${GRE:-0.2}; TH_NP=${TH_NP:-10 30 100 300}; TH_NV=${TH_NV:-10 30 100}
cd "$D" || exit 1
NP_HOLD=${NP_HOLD:-1}; T0=${T0:-1}; RE_NP=${RE_NP:-$TH_NP}; NV=${NV:-1}; WAIT=${WAIT:-0}
[ "$NP_HOLD$T0$NV" = "000" ] || [ -f shear_${SIG}_final.data ] || { echo "$D: no shear_${SIG}_final.data"; exit 1; }
[ -f "$IN" ] && cp "$IN" in.06_shs
[ -f in.init ] && [ -f in.new ] || cp "$HERE"/lammps/in.init "$HERE"/lammps/in.new . 2>/dev/null
RATE=${RATE:-$(grep -o -- '-var rate [0-9.eE+-]*' config.env 2>/dev/null | tail -1 | awk '{print $3}')}; RATE=${RATE:-3.16e-6}
MPIOPT="--bind-to none"; $MPIRUN --version 2>&1 | grep -qi "open mpi" && MPIOPT="$MPIOPT --use-hwthread-cpus --oversubscribe"
lmp() {
  echo "== $(date '+%F %T')  $*" | tee -a shs.log
  $MPIRUN $MPIOPT -np $NP $LMP -in in.06_shs -var sigma $SIG "$@" >> shs.log 2>&1 \
    || { echo "LAMMPS failed: $(grep -h ERROR shs.log 2>/dev/null | tail -2 | tr '\n' ' ')" | tee -a shs.log; exit 1; }
}
hold() {   # $1 = np | nv, $2 = hold times; continued from its last restart when it stopped on the way
  local last=${2##* } t0 left
  grep -q ": $last ps" shs_$1_${SIG}.done 2>/dev/null && return
  t0=$(tail -1 shs_$1_${SIG}.done 2>/dev/null | sed -n 's/.*: \(.*\) ps/\1/p')
  if [ -n "$t0" ] && [ -f shs_$1_${SIG}_t$t0.restart ]; then
    left=$(for t in $2; do awk -v a=$t -v b=$t0 'BEGIN{if (a > b) print a}'; done | tr '\n' ' ')
    awk -v t=$t0 '/^#/ || $1 + 0 <= t' shs_$1_${SIG}.dat > shs_$1_${SIG}.dat.tmp && mv shs_$1_${SIG}.dat.tmp shs_$1_${SIG}.dat   # lines after the restart go
    lmp -var stage hold -var hmode $1 -var resume 1 -var rfile shs_$1_${SIG}_t$t0.restart -var th $left
  else
    rm -f shs_$1_${SIG}.done shs_$1_${SIG}.dat shs_$1_${SIG}.dump shsparticles_$1_${SIG}.*dat
    lmp -var stage hold -var hmode $1 -var data shear_${SIG}_final.data -var settings gouge.settings -var th $2
  fi
}
reshear() {   # $1 = tag, $2.. = start options
  local tag=$1; shift
  [ -f reshear_${tag}_${SIG}.done ] && return
  rm -f reshear_${tag}_${SIG}.dat reshear_${tag}_${SIG}.dump shsparticles_${tag}_${SIG}.dat
  lmp -var stage reshear -var tag $tag -var rate $RATE -var gre $GRE -var seed $((RANDOM + 1000)) "$@"
}
waitfor() { [ "$WAIT" = 1 ] || return 0; while [ ! -f "$1" ]; do sleep 60; done; }
[ "$NP_HOLD" = 1 ] && hold np "$TH_NP"
[ "$T0" = 1 ] && reshear t0 -var data shear_${SIG}_final.data -var settings gouge.settings -var ramp 0
for t in $RE_NP; do waitfor shs_np_${SIG}_t$t.restart; reshear np_t$t -var resume 1 -var rfile shs_np_${SIG}_t$t.restart; done
if [ "$NV" = 1 ]; then
  hold nv "$TH_NV"
  for t in $TH_NV; do reshear nv_t$t -var resume 1 -var rfile shs_nv_${SIG}_t$t.restart; done
fi
echo "== $(date '+%F %T')  all done" | tee -a shs.log
date > shs.alldone
