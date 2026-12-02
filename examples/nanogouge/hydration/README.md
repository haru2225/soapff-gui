# Interlayer (de)hydration of two edge particles under an effective normal stress

Two Na-montmorillonite edge particles (Underwood & Bourg 2020, the particle of the nanogouge runs) face to face, with water in the interlayer
and a water reservoir all around, so that the interlayer exchanges water with the reservoir through the edges.  The reservoir is held at the
fluid pressure Pf (barostat, iso) and the temperature T; the two particles are pushed together by sigma_eff (fix addforce on their layer
atoms, total sigma_eff x footprint area each, virial included).  d001 and the interlayer water (H2O per unit cell O20(OH)4 in a cylinder
6 A inside the edges) are followed in time.

```
python3 build_hyd.py --particle-data ../../montmorillonite_edge/out_clay_montmorillonite/system.data \
                     --particle-settings ../../montmorillonite_edge/out_clay_montmorillonite/system.settings -o hyd2w      # 2W, d001 15.5 A
python3 build_hyd.py ... --d001 12.4 --nw 1 -o hyd1w        # 1W start;  --d001 18.7 --nw 3 -o hyd3w: 3W start
bash run_set.sh "300:50 400:150 500:50 550:150" 4 10:45:00   # T(K):sigma_eff(MPa) side by side, 4 MPI ranks each (in tmux)
python3 hyd_analyze.py runs                                   # hyd_summary.csv, hyd_time.png, hyd_map.png
```

The 2W system: 27,549 atoms, box 82.0 x 76.7 x 46.5 A, footprint of a particle 2,774 A2 (59.7 unit cells), counting cylinder radius 21.6 A.
Force field as the nanogouge runs (ClayFF edge model + flexible SPC water, cutoff 12 A, PPPM 1e-4, 1 fs).  Speed on a Ryzen 7 9700X:
16 ranks 69 steps/s; 4 runs of 4 ranks about 25 steps/s each.
