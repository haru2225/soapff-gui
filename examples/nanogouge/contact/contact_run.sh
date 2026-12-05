#!/bin/bash
# Slide-hold-slide of the nano-contacts of build_contact.py (in.contact), one after the other, on a PC without PBS.  Run it in tmux:
#   tmux new -s contact 'bash contact_run.sh "silica_wet smectite_wet" 16; bash'
#   bash contact_run.sh "<names: <name>.data, .settings in this folder>" [MPI ranks = all hardware threads]
# Each stage is skipped when its .done file is there, so it can be started again.  Log: <name>.log
# env: FN=5 (nN)  VEL=0.1 (A/ps)  KSPRING=200 (N/m)  DSLIDE=20  DRE=10 (A)  TLOAD=100  TH="10 30 100 300" (ps)  T=300 (K)  SEED=12345
#      DUMP_PS=5 (ps between the frames of the dumps; 1 to follow the contact through a stick-slip cycle)  SHS=0 (equil, load and slide only,
#      no hold: a load or temperature series)  LMP  MPIRUN  NRUN (test: steps per run)
# A series (another load, temperature, seed) of one structure: copy <name>.data, .settings, .json to a new name and give the option, e.g.
#   for f in data settings json; do cp silica_dry.$f silica_dry_F20.$f; done; FN=20 TH=100 DUMP_PS=1 bash contact_run.sh silica_dry_F20 16
set -u
NAMES=${1:?usage: bash contact_run.sh "<names>" [MPI ranks]}
NP=${2:-$(nproc 2>/dev/null || sysctl -n hw.ncpu)}
HERE=$(cd "$(dirname "$0")" && pwd)
LMP=${LMP:-$(command -v lmp || command -v lmp_mpi)}; MPIRUN=${MPIRUN:-mpirun}
FN=${FN:-5}; VEL=${VEL:-0.1}; KSPRING=${KSPRING:-200}; DSLIDE=${DSLIDE:-20}; DRE=${DRE:-10}; TH=${TH:-10 30 100 300}; NRUN=${NRUN:-0}; TLOAD=${TLOAD:-100}; T=${T:-300}; SEED=${SEED:-12345}; DUMP_PS=${DUMP_PS:-5}; SHS=${SHS:-1}
MPIOPT="--bind-to none"; $MPIRUN --version 2>&1 | grep -qi "open mpi" && MPIOPT="$MPIOPT --use-hwthread-cpus --oversubscribe"
[ -f in.contact ] || cp "$HERE/in.contact" .
for N in $NAMES; do
  [ -f $N.data ] || { echo "no $N.data"; continue; }
  lmp() {   # $1 = file whose presence says the stage is done, $2.. = options
    local done=$1; shift
    [ -f "$done" ] && return 0
    echo "== $(date '+%F %T')  $N $*" | tee -a $N.log
    $MPIRUN $MPIOPT -np $NP $LMP -in in.contact -var name $N -var fn $FN -var vel $VEL -var kspring $KSPRING -var dslide $DSLIDE -var dre $DRE -var tload $TLOAD -var T $T -var seed $SEED -var dump_ps $DUMP_PS \
      -var nrun $NRUN -log $N.lammps.log "$@" >> $N.log 2>&1 && return 0
    # LAMMPS can crash on exit after the stage has been written (seen: segfault in fftw_destroy_plan from PPPM::deallocate): keep the stage
    if [ -f "$done" ] || { [ "$done" = $N.hold.alldone ] && grep -q "hold $last ps" $N.hold.done 2>/dev/null; }; then
      echo "LAMMPS ended with an error after the stage was written (stage kept): $(grep -h 'Signal:' $N.log | tail -1)" | tee -a $N.log; return 0
    fi
    echo "LAMMPS failed: $(grep -h '^ERROR' $N.log | tail -2 | tr '\n' ' ')" | tee -a $N.log; return 1
  }
  last=${TH##* }
  lmp $N.equil.done -var stage equil &&
  lmp $N.load.done -var stage load -var rfile $N.equil.restart &&
  lmp $N.slide.done -var stage slide -var rfile $N.load.restart &&
  if [ "$SHS" = 0 ]; then echo "== $(date '+%F %T')  $N finished (SHS=0: no hold)" | tee -a $N.log; continue; fi &&
  lmp $N.reslide_t0.done -var stage reslide -var tag t0 -var rfile $N.slide.restart &&
  { grep -q "hold $last ps" $N.hold.done 2>/dev/null || { rm -f $N.hold.done; lmp $N.hold.alldone -var stage hold -var rfile $N.slide.restart -var th $TH; }; } &&
  for t in $TH; do lmp $N.reslide_h$t.done -var stage reslide -var tag h$t -var rfile $N.hold_t$t.restart || break; done
  echo "== $(date '+%F %T')  $N finished" | tee -a $N.log
done
date > contact_run.alldone
