#!/usr/bin/env python3
"""Healing in the slide-hold-slide runs of lammps/in.06_shs (shs_run.sh), for several gouges side by side (e.g. smectite and quartz):
  python3 shs_analyze.py RUN_N54_nro_w0.05_water RUN_N54_qtz_w0.05 [--labels smectite quartz] [--sigma 5.6] [-o figs_shs]

Healing (as in the laboratory SHS tests): each reshear after a hold of t_h, peak shear stress minus the steady shear stress of the same reshear,
  d_tau = tau_peak - tau_ss,  d_mu = d_tau / sigma_n,  beta = d(d_mu) / d(log10 t_h)  (fit over the holds of one kind).
  tau_peak: largest value of the running mean of --smooth lines (0.5 ps each) at gamma <= --gpeak; tau_ss: mean over gamma >= --gss.
  The reshear without hold (t0) is the control: its d_tau is what the noise alone gives.
What changes during the hold (each frame of shs_<np|nv>_<s>.dump, the water included), the candidates for the cause of the healing:
  relaxation  shear stress and thickness Lz (compaction) against the hold time (shs_<mode>_<s>.dat)
  quantity    solid contact: atoms of a particle within --rc (3.5 A) of a non-H atom of another particle (the real contact area),
              per particle; particle pairs in solid contact per particle (coordination Z)
  quality     H-bonds between particles: surface H (silanol, edge OH; not the structural OH inside a clay layer) of one particle
              within --rhb (2.5 A) of an O of another
  water       water molecules whose O is within --rc of two or more particles (water between particles, the water film); particle pairs
              joined only by such water
  fabric      stacked neighbours per particle (Lin & Hatano 2024 sect. 3.3: normals within 25 deg, film < 12 A, overlapping), for the clay
Writes <out>/shs_summary.csv (one line per reshear), shs_hold_<label>_<mode>.csv (per frame; reused: only new frames are read),
<out>/fig_shs_reshear.png (tau against gamma), fig_shs_healing.png (d_mu against t_h), fig_shs_hold.png (the candidates against t_h).
numpy, scipy, matplotlib; hot_spots.py and lin_figs.py next to this file.
"""
import argparse, csv as csvmod, glob, json, os, re, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hot_spots as hs
from hot_spots import plt, style, head, layout, SLOT, INK2, MUTED, LW, MS, PX
from lin_figs import stacked_per_particle

ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
ap.add_argument('runs', nargs='+')
ap.add_argument('--labels', nargs='*', default=None)
ap.add_argument('--sigma', default='5.6')
ap.add_argument('--smooth', type=int, default=3)
ap.add_argument('--gpeak', type=float, default=0.08)
ap.add_argument('--gss', type=float, default=0.1)
ap.add_argument('--rc', type=float, default=3.5)
ap.add_argument('--rhb', type=float, default=2.5)
ap.add_argument('--no-structure', action='store_true', help='only the stresses (no dump is read)')
ap.add_argument('-o', '--out', default='figs_shs')
a = ap.parse_args()
os.makedirs(a.out, exist_ok=True)
labels = a.labels or [('quartz' if 'qtz' in os.path.basename(r.rstrip('/')) else 'smectite') for r in a.runs]
S = float(a.sigma)


# ---------------------------------------------------------------- stresses
def read_dat(fn):
    x = np.loadtxt(fn, comments='#', ndmin=2)
    return x[np.any(x[:, 1:] != 0, axis=1)] if len(x) else x


def peak_ss(x):
    """reshear table (gamma tau sigma_n mu Lz rho T) -> tau_peak, gamma at the peak, tau_ss, its standard error"""
    g, t = x[:, 0], x[:, 1]
    k = max(1, a.smooth); ts = np.convolve(t, np.ones(k) / k, mode='same'); ts[:k // 2] = np.nan; ts[len(ts) - k // 2:] = np.nan
    m = (g <= a.gpeak) & np.isfinite(ts); ss = g >= a.gss
    if m.sum() < 2 or ss.sum() < 3: return (np.nan,) * 4
    i = np.nanargmax(np.where(m, ts, np.nan))
    return ts[i], g[i], t[ss].mean(), t[ss].std() / np.sqrt(ss.sum() / max(1, k))


def th_of(tag):
    m = re.match(r'(np|nv)_t([\d.]+)$', tag)
    return (m.group(1), float(m.group(2))) if m else ('t0', 0.0)


# ---------------------------------------------------------------- structure of one frame
def frames(fn):
    """dump (id mol type xu yu zu) -> (step, H, origin, data[N, 6]) one frame at a time"""
    with open(fn) as f:
        while True:
            l = f.readline()
            if not l: return
            if not l.startswith('ITEM: TIMESTEP'): continue
            step = int(f.readline()); f.readline(); n = int(f.readline())
            bl = f.readline(); b = np.array([f.readline().split() for _ in range(3)], float)
            if 'xy' in bl:
                xy, xz, yz = b[0, 2], b[1, 2], b[2, 2]
                xlo = b[0, 0] - min(0, xy, xz, xy + xz); xhi = b[0, 1] - max(0, xy, xz, xy + xz)
                ylo = b[1, 0] - min(0, yz); yhi = b[1, 1] - max(0, yz); zlo, zhi = b[2, 0], b[2, 1]
            else:
                xy = xz = yz = 0.0; (xlo, xhi), (ylo, yhi), (zlo, zhi) = b[0, :2], b[1, :2], b[2, :2]
            H = np.array([[xhi - xlo, xy, xz], [0, yhi - ylo, yz], [0, 0, zhi - zlo]])
            cols = f.readline().split()[2:]
            d = np.array(' '.join(f.readline() for _ in range(n)).split(), float).reshape(n, len(cols))
            d = d[np.argsort(d[:, cols.index('id')])]
            yield step, H, np.array([xlo, ylo, zlo]), d[:, [cols.index(c) for c in ('id', 'mol', 'type', 'xu', 'yu', 'zu')]]


def with_images(x, H, org, margin):
    """wrapped positions + periodic images within margin (A) of the box -> positions, index into x"""
    Hi = np.linalg.inv(H); s = (x - org) @ Hi.T; s -= np.floor(s)
    V = abs(np.linalg.det(H)); w = np.array([V / np.linalg.norm(np.cross(H[:, 1], H[:, 2])), V / np.linalg.norm(np.cross(H[:, 0], H[:, 2])),
                                             V / np.linalg.norm(np.cross(H[:, 0], H[:, 1]))])
    m = margin / w; P, I = [s], [np.arange(len(s))]
    for n in np.array(np.meshgrid([-1, 0, 1], [-1, 0, 1], [-1, 0, 1])).reshape(3, -1).T:
        if not n.any(): continue
        t = s + n; k = np.all((t > -m) & (t < 1 + m), axis=1)
        P.append(t[k]); I.append(np.where(k)[0])
    return np.vstack(P) @ H.T + org, np.concatenate(I)


def structure(d, H, org, types):
    mol, ty, x = d[:, 1].astype(int), d[:, 2].astype(int), d[:, 3:6]
    part = np.isin(ty, types['part']); heavy = part & ~np.isin(ty, types['h'])
    out = {}
    # solid contact (non-H atoms of two particles closer than rc)
    ih = np.where(heavy)[0]; P, I = with_images(x[ih], H, org, a.rc + 0.5); I = ih[I]
    pr = cKDTree(P).query_pairs(a.rc, output_type='ndarray'); pi, pj = I[pr[:, 0]], I[pr[:, 1]]
    inter = mol[pi] != mol[pj]; pi, pj = pi[inter], pj[inter]
    key = np.unique(np.minimum(pi, pj) * len(x) + np.maximum(pi, pj))
    pi, pj = key // len(x), key % len(x)
    nmol = len(np.unique(mol[part]))
    out['contact_atoms'] = len(np.unique(np.r_[pi, pj])) / nmol
    mp = np.unique(np.minimum(mol[pi], mol[pj]) * 100000 + np.maximum(mol[pi], mol[pj]))
    out['Z_solid'] = 2.0 * len(mp) / nmol
    # H-bonds between particles: H of a particle within rhb of an O of another particle
    io = np.where(part & np.isin(ty, types['o']))[0]; P, I = with_images(x[io], H, org, a.rhb + 0.5); I = io[I]
    ihh = np.where(part & np.isin(ty, types['h']))[0]
    hb = 0
    Hi = np.linalg.inv(H)
    xh = org + (((x[ihh] - org) @ Hi.T) % 1.0) @ H.T if len(ihh) else x[ihh]
    tree = cKDTree(P)
    if len(ihh):      # donors: surface OH only (not the structural OH inside the clay layer, type oh), i.e. the own O (nearest) is not oh
        own = I[tree.query(xh, k=1)[1]]
        keep = ~np.isin(ty[own], types['o_bulk']); ihh, xh = ihh[keep], xh[keep]
    nb = tree.query_ball_point(xh, a.rhb) if len(ihh) else []
    for h, js in zip(ihh, nb):
        if js and np.any(mol[I[js]] != mol[h]): hb += 1
    out['hbonds'] = hb / nmol
    # water between particles: water O within rc of non-H atoms of two or more particles
    iw = np.where(ty == types['ow'])[0]
    xw = org + (((x[iw] - org) @ Hi.T) % 1.0) @ H.T
    P, I = with_images(x[ih], H, org, a.rc + 0.5); I = ih[I]
    nb = cKDTree(P).query_ball_point(xw, a.rc)
    nbr = 0; wp = set()
    for js in nb:
        if not js: continue
        ms = np.unique(mol[I[js]])
        if len(ms) >= 2:
            nbr += 1
            for p in range(len(ms) - 1):
                for q in range(p + 1, len(ms)): wp.add((ms[p], ms[q]))
    solid = set(map(tuple, np.c_[mp // 100000, mp % 100000]))
    out['water_between'] = nbr / nmol
    out['Z_water_only'] = 2.0 * len(wp - solid) / nmol
    # fabric: stacked neighbours (clay); centre and gyration tensor of each particle from the unwrapped positions
    ip = np.where(part)[0]; ms = np.unique(mol[ip]); com = np.zeros((len(ms), 3)); gyr = np.zeros((len(ms), 6))
    for k, m in enumerate(ms):
        y = x[ip[mol[ip] == m]]; c = y.mean(0); r = y - c; com[k] = c
        gyr[k] = [(r[:, 0] ** 2).mean(), (r[:, 1] ** 2).mean(), (r[:, 2] ** 2).mean(), (r[:, 0] * r[:, 1]).mean(), (r[:, 0] * r[:, 2]).mean(), (r[:, 1] * r[:, 2]).mean()]
    out['stacked'] = stacked_per_particle(com, gyr, H) if types['clay'] else np.nan
    return out


MMT_TYPES = ['ala', 'alb', 'ao', 'ho', 'mga', 'mgb', 'mgo', 'Na', 'oaa', 'oab', 'ob', 'obos', 'oed', 'oh', 'ohs', 'oma', 'omb', 'st']


def type_sets(run):
    j = json.load(open(os.path.join(run, 'gouge.json')))
    names, sec = {}, False
    for l in open(os.path.join(run, 'gouge.data')):
        if l.startswith('Masses'): sec = True; continue
        if l.startswith(('Atoms', 'Pair Coeffs')): break
        m = re.match(r'^\s*(\d+)\s+([\d.]+)\s*(?:#\s*(\S+))?', l) if sec else None
        if m:      # the name of the comment, else from the mass (H, O, Na)
            ms = float(m.group(2))
            names[int(m.group(1))] = m.group(3) or ('h' if ms < 1.1 else 'o' if abs(ms - 15.9994) < 0.01 else 'Na' if abs(ms - 22.98977) < 0.01 else 'x')
    if not any(len(v) > 2 for v in names.values()) and len(names) >= 18:      # no names in the file: the types of the montmorillonite edge particle
        names.update({t: n for t, n in enumerate(MMT_TYPES, 1)})
    clay = j.get('clay_types') or list(range(1, j.get('type_hw', 19)))       # older gouge.json (rewater.py): types 1-18, hw 19, ow 20
    na = [t for t in clay if names.get(t, '').lower() == 'na']
    return dict(part=[t for t in clay if t not in na], h=[t for t in clay if names.get(t, '').startswith('h')],
                o=[t for t in clay if names.get(t, '').startswith('o')], o_bulk=[t for t in clay if names.get(t, '') == 'oh'], ow=j.get('type_ow', max(clay) + 2), clay='qtz' not in os.path.basename(run.rstrip('/')))


KEYS = ['contact_atoms', 'Z_solid', 'hbonds', 'water_between', 'Z_water_only', 'stacked']


def hold_structure(run, lab, mode):
    fn = os.path.join(run, f'shs_{mode}_{a.sigma}.dump'); cf = os.path.join(a.out, f'shs_hold_{lab}_{mode}.csv')
    if not os.path.exists(fn) and not os.path.exists(cf): return None
    done = {}
    if os.path.exists(cf):
        for r in csvmod.DictReader(open(cf)): done[int(r['step'])] = {k: float(r[k]) for k in KEYS} | {'t_ps': float(r['t_ps'])}
    types = type_sets(run) if os.path.exists(fn) else None
    for step, H, org, d in (frames(fn) if types else []):      # no dump here (results copied from another computer): the csv only
        if step in done: continue
        done[step] = structure(d, H, org, types) | {'t_ps': step * 1e-3}
        print(f'  {lab} {mode} t {step * 1e-3:7.1f} ps: ' + '  '.join(f'{k} {done[step][k]:.3g}' for k in KEYS), flush=True)
    with open(cf, 'w', newline='') as f:
        w = csvmod.writer(f); w.writerow(['step', 't_ps'] + KEYS)
        for s in sorted(done): w.writerow([s, f"{done[s]['t_ps']:.3f}"] + [f'{done[s][k]:.5g}' for k in KEYS])
    st = sorted(done)
    return {k: np.array([done[s][k] for s in st]) for k in ['t_ps'] + KEYS}


# ---------------------------------------------------------------- read everything
R = []
for run, lab in zip(a.runs, labels):
    r = dict(run=run, lab=lab, hold={}, struct={}, re={})
    for mode in ('np', 'nv'):
        fn = os.path.join(run, f'shs_{mode}_{a.sigma}.dat')
        if os.path.exists(fn): r['hold'][mode] = read_dat(fn)
        if not a.no_structure: r['struct'][mode] = hold_structure(run, lab, mode)
    for fn in sorted(glob.glob(os.path.join(run, f'reshear_*_{a.sigma}.dat'))):
        tag = os.path.basename(fn)[len('reshear_'):-len(f'_{a.sigma}.dat')]
        x = read_dat(fn)
        if len(x) < 5: continue
        mode, th = th_of(tag)
        r['re'][tag] = dict(x=x, mode=mode, th=th, done=os.path.exists(fn[:-4] + '.done'), pk=peak_ss(x))
    R.append(r)

rows = []
for r in R:
    for tag, e in sorted(r['re'].items(), key=lambda kv: (kv[1]['mode'], kv[1]['th'])):
        tp, gp, tss, se = e['pk']
        rows.append([r['lab'], tag, e['mode'], e['th'], e['done'], tp, gp, tss, se, tp - tss, (tp - tss) / S])
with open(os.path.join(a.out, 'shs_summary.csv'), 'w', newline='') as f:
    w = csvmod.writer(f); w.writerow(['gouge', 'tag', 'hold', 't_hold_ps', 'complete', 'tau_peak_MPa', 'gamma_peak', 'tau_ss_MPa', 'tau_ss_se_MPa', 'd_tau_MPa', 'd_mu'])
    for x in rows: w.writerow([x[0], x[1], x[2], x[3], int(x[4])] + [f'{v:.4g}' for v in x[5:]])
for x in rows:
    print(f'{x[0]:9s} {x[1]:8s} t_h {x[3]:6g} ps  tau_peak {x[5]:6.2f} at gamma {x[6]:.3f}  tau_ss {x[7]:6.2f} +- {x[8]:.2f}  d_tau {x[9]:6.2f} MPa  d_mu {x[10]:+.3f}'
          + ('' if x[4] else '  (running)'))
beta = {}
for r in R:
    for mode in ('np', 'nv'):
        p = [(e['th'], (e['pk'][0] - e['pk'][2]) / S) for e in r['re'].values() if e['mode'] == mode and e['done'] and np.isfinite(e['pk'][0])]
        if len(p) >= 2:
            p = np.array(p); beta[(r['lab'], mode)] = np.polyfit(np.log10(p[:, 0]), p[:, 1], 1)
            print(f"{r['lab']} {mode}: beta = d(d_mu)/d(log10 t_h) = {beta[(r['lab'], mode)][0]:+.4f} per decade ({len(p)} holds)")

# ---------------------------------------------------------------- figures
COL = {lab: SLOT[i] for i, lab in enumerate(dict.fromkeys(labels))}
LS = {'np': '-', 'nv': '--'}
MODE = {'np': 'constant normal stress', 'nv': 'constant volume'}

fig, axs = plt.subplots(1, len(R), figsize=(4.8 * len(R), 3.6), squeeze=False)
for ax, r in zip(axs[0], R):
    tags = sorted(r['re'], key=lambda t: (r['re'][t]['mode'] != 't0', r['re'][t]['mode'], r['re'][t]['th']))
    ths = sorted({r['re'][t]['th'] for t in tags if r['re'][t]['th'] > 0}) or [1]
    for t in tags:
        e = r['re'][t]; x = e['x']; k = max(1, a.smooth); y = np.convolve(x[:, 1], np.ones(k) / k, mode='valid'); g = x[k // 2:len(x) - (k - 1 - k // 2), 0]
        if e['mode'] == 't0': c, lw = MUTED, LW
        else:
            f = (np.log10(e['th']) - np.log10(ths[0])) / max(1e-9, np.log10(ths[-1]) - np.log10(ths[0])) if len(ths) > 1 else 1.0
            c = plt.matplotlib.colors.to_hex(np.array(plt.matplotlib.colors.to_rgb(COL[r['lab']])) * (0.45 + 0.55 * f) + (1 - (0.45 + 0.55 * f)) * 0.92)
            lw = LW
        ax.plot(g, y, color=c, ls=LS.get(e['mode'], '-'), lw=lw)
        ax.annotate(t, (g[-1], y[-1]), fontsize=6, color=INK2, xytext=(2, 0), textcoords='offset points', va='center')
    ax.axvspan(0, a.gpeak, color='0.93', lw=0)
    style(ax, f"{r['lab']}: reshear after the hold (solid: hold at constant σn, dashed: constant volume, grey: no hold)")
    ax.set_xlabel('shear strain of the reshear'); ax.set_ylabel('shear stress (MPa)')
head(fig, f'Slide-hold-slide at σn = {a.sigma} MPa (running mean of {a.smooth} x 0.5 ps; shaded: where the peak is looked for)', [])
layout(fig); fig.savefig(os.path.join(a.out, 'fig_shs_reshear.png')); plt.close(fig)

fig, ax = plt.subplots(figsize=(5.6, 4.0))
for r in R:
    for mode in ('np', 'nv'):
        p = sorted([(e['th'], (e['pk'][0] - e['pk'][2]) / S, e['pk'][3] / S, e['done']) for e in r['re'].values() if e['mode'] == mode and np.isfinite(e['pk'][0])])
        if not p: continue
        p = np.array(p, float)
        ax.errorbar(p[:, 0], p[:, 1], yerr=p[:, 2], color=COL[r['lab']], ls=LS[mode], marker='o', ms=MS, lw=LW, capsize=0, label=f"{r['lab']}, {MODE[mode]}")
        if (r['lab'], mode) in beta:
            b = beta[(r['lab'], mode)]; xx = np.array([p[:, 0].min(), p[:, 0].max()])
            ax.annotate(f'β = {b[0]:+.3f}', (xx[-1], np.polyval(b, np.log10(xx[-1]))), fontsize=7, color=COL[r['lab']], xytext=(4, 0), textcoords='offset points')
    e0 = [e for e in r['re'].values() if e['mode'] == 't0' and np.isfinite(e['pk'][0])]
    if e0: ax.axhline((e0[0]['pk'][0] - e0[0]['pk'][2]) / S, color=COL[r['lab']], lw=PX * 2, ls=':')
ax.set_xscale('log'); ax.set_xlabel('hold time (ps)'); ax.set_ylabel('Δμ = (τ_peak − τ_ss) / σn')
style(ax, 'dotted: the same from the reshear without hold (noise level)'); ax.legend(fontsize=7, loc='upper left')
head(fig, 'Healing against the hold time', []); layout(fig); fig.savefig(os.path.join(a.out, 'fig_shs_healing.png')); plt.close(fig)

panels = [('tau', 'shear stress during the hold (MPa)'), ('dlz', 'thickness change ΔLz / Lz (%)  (compaction < 0)'),
          ('contact_atoms', 'atoms in solid contact per particle'), ('Z_solid', 'particles in solid contact per particle'),
          ('hbonds', 'H-bonds between particles per particle'), ('water_between', 'water molecules between particles per particle'),
          ('Z_water_only', 'particles joined only by water per particle'), ('stacked', 'stacked neighbours per particle (clay)')]
fig, axs = plt.subplots(2, 4, figsize=(15, 6.4))
for ax, (k, ttl) in zip(axs.ravel(), panels):
    for r in R:
        for mode in ('np', 'nv'):
            if k in ('tau', 'dlz'):
                x = r['hold'].get(mode)
                if x is None or not len(x): continue
                t = x[:, 0]; y = x[:, 1] if k == 'tau' else 100 * (x[:, 3] / x[0, 3] - 1)
                kk = 5; y = np.convolve(y, np.ones(kk) / kk, mode='valid'); t = t[kk // 2:len(t) - (kk - 1 - kk // 2)]
            else:
                s = r['struct'].get(mode)
                if s is None or not len(s['t_ps']): continue
                t, y = s['t_ps'] - s['t_ps'][0] + 1e-3, s[k]
            m = t > 0.4
            ax.plot(t[m], y[m], color=COL[r['lab']], ls=LS[mode], lw=LW, marker='o' if k not in ('tau', 'dlz') else None, ms=MS * 0.6)
    ax.set_xscale('log'); ax.set_xlabel('hold time (ps)'); style(ax, ttl)
items = [(f'{lab}', COL[lab], 'line') for lab in COL] + [('solid: constant σn, dashed: constant volume', MUTED, 'line')]
head(fig, 'What changes while the sheared gouge rests (candidates for the healing: compaction, solid contact, bonds, water, fabric)', items)
layout(fig); fig.savefig(os.path.join(a.out, 'fig_shs_hold.png')); plt.close(fig)
print(f'wrote {a.out}/shs_summary.csv, fig_shs_reshear.png, fig_shs_healing.png, fig_shs_hold.png')
