#!/usr/bin/env python3
"""Interlayer water and d001 of the in.hyd runs (runs/<stem>_T<T>_s<sig>/hyd.dat):
  python3 hyd_analyze.py runs [--tail 200]
writes hyd_summary.csv (mean of the last --tail ps with load), hyd_time.png (d001 and H2O per unit cell vs time), hyd_map.png (T - sigma_eff)
Water layers: from d001 (Na-montmorillonite, Ferrage 2005 / Dazas 2014: 0W 9.6-10, 1W 12.0-12.6, 2W 14.5-15.6, 3W 18-19 A) and from the
H2O per unit cell O20(OH)4 in the counting cylinder (1W ~3-4.5, 2W ~6.4-7, 3W ~15).
"""
import argparse, glob, os, re
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('dirs', nargs='+', help='run folders or folders of run folders')
p.add_argument('--tail', type=float, default=200.0, help='ps averaged at the end')
p.add_argument('-o', '--out', default='hyd')
a = p.parse_args()
runs = []
for d in a.dirs:
    runs += [os.path.dirname(f) for f in glob.glob(os.path.join(d, '**', 'hyd.dat'), recursive=True)]
runs = sorted(set(runs))


def layers_from_d(d):
    """continuous water-layer number from d001 (linear between the state spacings)"""
    return float(np.interp(d, [9.8, 12.3, 15.2, 18.6], [0, 1, 2, 3]))


rows = []
data = {}
for r in runs:
    m = re.search(r'(hyd\dw)_T(\d+)_s([\d.]+)', r)
    if not m: continue
    st, T, s = m.group(1), int(m.group(2)), float(m.group(3))
    x = np.loadtxt(os.path.join(r, 'hyd.dat'), comments='#', ndmin=2)
    if len(x) < 5: continue
    load = x[:, 9] > 0.5
    # invalid after the two particles slid off each other (lateral offset > 6 A or d001 < 9 A): cut there
    bad = load & ((np.abs(x[:, 5]) > 6) | (np.abs(x[:, 6]) > 6) | (x[:, 4] < 9))
    cut_t = x[bad, 0][0] if bad.any() else None
    if cut_t is not None: x = x[x[:, 0] < cut_t]; load = x[:, 9] > 0.5
    t0 = x[load, 0][0] if load.any() else x[-1, 0]
    t = x[:, 0] - t0
    data[(st, T, s)] = (t, x)
    sel = load & (t >= t[load].max() - a.tail) if load.any() else np.zeros(len(t), bool)
    if sel.sum() < 3: sel = load
    dm, ds = x[sel, 4].mean(), x[sel, 4].std(); wm = x[sel, 8].mean(); pm = x[sel, 2].mean()
    first = load & (t < 20)
    k10 = max(1, int(round(10 / np.median(np.diff(x[:, 0])))))
    dsm = np.convolve(x[:, 4], np.ones(k10) / k10, mode='same')
    cross = load & (dsm < 13.75) & (t > 5)
    t_1w = float(t[cross][0]) if cross.any() else np.nan
    rows.append(dict(start=st, T=T, sig=s, t_load_ps=float(t[load].max()) if load.any() else 0.0, d001=dm, d001_sd=ds,
                     h2o_uc=wm, h2o_uc_0=float(x[first, 8].mean()) if first.any() else np.nan, d001_0=float(x[first, 4].mean()) if first.any() else np.nan,
                     layers_d=layers_from_d(dm), P_MPa=pm, T_md=x[sel, 1].mean(), t_2w_1w_ps=t_1w, slid_at_ps=(cut_t - t0) if cut_t is not None else np.nan))
rows.sort(key=lambda r: (r['start'], r['sig'], r['T']))
keys = ['start', 'T', 'sig', 't_load_ps', 't_2w_1w_ps', 'slid_at_ps', 'd001_0', 'd001', 'd001_sd', 'h2o_uc_0', 'h2o_uc', 'layers_d', 'P_MPa', 'T_md']
with open(f'{a.out}_summary.csv', 'w') as f:
    f.write(','.join(keys) + '\n')
    for r in rows: f.write(','.join(f'{r[k]:.3f}' if isinstance(r[k], float) else str(r[k]) for k in keys) + '\n')
for r in rows:
    print(f"{r['start']} T {r['T']} K  sigma' {r['sig']:5.0f} MPa  load {r['t_load_ps']:7.1f} ps  d001 {r['d001_0']:.2f} -> {r['d001']:.2f} +- {r['d001_sd']:.2f} A"
          f"  H2O/uc {r['h2o_uc_0']:.2f} -> {r['h2o_uc']:.2f}  layers(d) {r['layers_d']:.2f}  P {r['P_MPa']:.0f} MPa  2W->1W at {r['t_2w_1w_ps']:.0f} ps  slid {r['slid_at_ps']:.0f} ps")

# ---------------------------------------------------------------- time series
sigs = sorted(set(k[2] for k in data)); Ts = sorted(set(k[1] for k in data))
cm = plt.get_cmap('plasma'); col = {T: cm(0.1 + 0.75 * i / max(1, len(Ts) - 1)) for i, T in enumerate(Ts)}
fig, axs = plt.subplots(2, len(sigs), figsize=(4.6 * len(sigs), 6.4), sharex=True, squeeze=False)
for j, s in enumerate(sigs):
    for (st, T, s2), (t, x) in sorted(data.items()):
        if s2 != s: continue
        k = max(1, int(round(10 / max(1e-9, np.median(np.diff(x[:, 0]))))))     # 10 ps running mean
        sm = lambda y: np.convolve(y, np.ones(k) / k, mode='valid')
        ls = '-' if st == 'hyd2w' else ('--' if st == 'hyd1w' else ':')
        axs[0, j].plot(sm(t), sm(x[:, 4]), color=col[T], ls=ls, lw=1.3, label=f'{T} K' + ('' if st == 'hyd2w' else f' ({st[3:]} start)'))
        axs[1, j].plot(sm(t), sm(x[:, 8]), color=col[T], ls=ls, lw=1.3)
    for y, lab in ((12.3, '1W'), (15.2, '2W'), (18.6, '3W')): axs[0, j].axhline(y, color='0.7', lw=0.6, ls=':'); axs[0, j].text(1.0, y, lab, fontsize=7, color='0.5', transform=axs[0, j].get_yaxis_transform(), ha='right', va='bottom')
    for y in (3.5, 6.7, 14.8): axs[1, j].axhline(y, color='0.7', lw=0.6, ls=':')
    axs[0, j].set_title(f"σ′ = {s:g} MPa (Pf 100 MPa)", fontsize=10)
    axs[1, j].set_xlabel('time with load (ps)')
    axs[0, j].legend(fontsize=7, frameon=False)
axs[0, 0].set_ylabel('d001 (Å)'); axs[1, 0].set_ylabel('interlayer H₂O per unit cell')
fig.suptitle('Two Na-montmorillonite edge particles in water: interlayer water under load (10 ps running mean)', fontsize=10)
fig.tight_layout(); fig.savefig(f'{a.out}_time.png', dpi=150); plt.close(fig)

# ---------------------------------------------------------------- T - sigma' map
fig, ax = plt.subplots(figsize=(6.2, 4.6))
r2 = [r for r in rows if r['start'] == 'hyd2w']
if r2:
    sc = ax.scatter([r['T'] - 273.15 for r in r2], [r['sig'] for r in r2], c=[r['layers_d'] for r in r2], cmap='viridis', vmin=0.5, vmax=2.5, s=260, edgecolors='k')
    for r in r2: ax.annotate(f"{r['d001']:.1f} Å\n{r['h2o_uc']:.1f}/uc", (r['T'] - 273.15, r['sig']), textcoords='offset points', xytext=(12, -6), fontsize=7.5)
    cb = fig.colorbar(sc, ax=ax); cb.set_label('water layers (from d001)')
ax.set_yscale('log'); ax.set_xlabel('T (°C)'); ax.set_ylabel('σ′ (MPa)'); ax.set_xlim(0, 330)
ax.set_title(f'End of the run (last {a.tail:g} ps), start 2W, Pf = 100 MPa', fontsize=10)
fig.tight_layout(); fig.savefig(f'{a.out}_map.png', dpi=150); plt.close(fig)
print(f'wrote {a.out}_summary.csv, {a.out}_time.png, {a.out}_map.png')
