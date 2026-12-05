#!/bin/bash
# Make the flat, self-contained pack  nanogouge_pack.tar.gz  (no git, no soapff-gui needed on the supercomputer).
set -eu
cd "$(dirname "$0")"
P=nanogouge_pack; rm -rf $P; mkdir $P
cp ../montmorillonite_edge/out_clay_montmorillonite/system.data $P/particle.data
cp ../montmorillonite_edge/out_clay_montmorillonite/system.settings $P/particle.settings
cp build_gouge.py rewater.py quartz_grain.py silica_grain.py local_run.sh shs_run.sh get_packmol.sh go.sh go_water.sh go_nro.sh make_sif.sh figs.sh lammps/in.* pbs/job.sh pbs/status.sh pbs/autoconfig.sh pbs/gpu_check.sh pbs/usage.sh pbs/stop.sh pbs/run.sh pbs/submit_chain.sh pbs/config.env analysis/*.py $P/
cp README.md $P/README.md
mkdir $P/contact; cp contact/in.glass contact/in.contact contact/contact_run.sh contact/series.sh contact/tseries.sh contact/repeat.sh contact/build_contact.py contact/analysis/*.py $P/contact/   # one nano-contact (README: Healing of one nano-contact)
tar czf $P.tar.gz $P && rm -rf $P
ls -la $P.tar.gz
