#!/usr/bin/env python3
"""Healing of the nano-contacts of in.contact / contact_run.sh (slide - hold - reslide of one slider on a flat substrate).
  python3 contact_analyze.py <run folder> [<run folder> ...] [-o figs_contact] [--no-struct] [--rc 3.5] [--dpeak 5.2]
Every <name>.json of a folder that has <name>.slide.dat is one system.  A run that is still going is analysed as far as it has come.

Forces (<name>.<stage>.dat, one row per 0.1 ps: step, spring end, slider x, slider z, spring force, ...):
  steady force   mean spring force of the slide beyond 5 A and of the reslide without hold (the control, tag t0)
  steady peak    the contact slides by stick-slip (smectite: one slip per lattice period, 5.16 A), so a reslide has a force peak with or
                 without a hold.  The reference is therefore the largest force (0.5 ps running mean) of every --dpeak A long piece of
                 steady sliding: its mean is the steady peak, its standard deviation the noise of one peak
  peak           largest force in the first --dpeak A of a reslide
  dF = peak - steady peak: healing = dF above the noise and growing with the hold time
  rate           slope of dF against log10(hold time), in nN and divided by the load (the counterpart of beta of d_mu = beta log10 t)
The hold (<name>.hold.dat, <name>.hold.dump every 5 ps): relaxation of the spring force, sinking of the slider, and from the dump
  contact atoms  slider atoms with a substrate atom within --rc A, and the area of the 2 A x 2 A cells they cover
  H-bonds        H of one body within 2.45 A of an O of the other body
  water, Na+     water molecules / Na+ within 3.5 A of both bodies (bridging) and water within 6 A of both (confined film)
  registry       smectite: distance along x of the slider from the nearest ideally stacked position (the stack the model starts from)
  wear           silica: silanol groups that have left their Si (Si-O > 2.2 A; needs <name>.data), also along the slide (<name>.slide.dump)
Outputs (-o): contact_summary.csv, contact_hold_<name>.csv, contact_silanols_<name>.csv (silica, slide), fig_contact_reslide.png, fig_contact_healing.png, fig_contact_hold.png
Without the dump (results copied from another computer) the contact_hold_<name>.csv already in -o is used for the figures.
"""
import argparse, csv, glob, json, os
import numpy as np

INK, MUTE, GRID = '#17252E', '#6B777D', '#DDD8CC'
HUE = {'silica': '#A8481F', 'smectite': '#2A6F9E'}
RAMP = {'silica': ['#E3AE8C', '#D0814F', '#B55A28', '#7E3110'], 'smectite': ['#A3C8E3', '#699FCB', '#3A7AAB', '#1B4C75']}


def read_dat(fn):
    if not os.path.isfile(fn): return None
    try: a = np.loadtxt(fn, comments='#', ndmin=2)
    except Exception: return None
    if a.size == 0 or a.shape[1] < 8: return None
    return dict(step=a[:, 0], xs=a[:, 1], xt=a[:, 2], zt=a[:, 3], fs=a[:, 4], fc=a[:, 5], fz=a[:, 6], T=a[:, 7])


def smooth(y, w=5):
    if len(y) < w: return y.copy()
    k = np.ones(w) / w; p = np.r_[np.full(w // 2, y[0]), y, np.full(w - 1 - w // 2, y[-1])]
    return np.convolve(p, k, mode='valid')


def disp(d):
    """Displacement of the spring end since the start of the stage (rows are means over the output interval)."""
    xs = d['xs']; h = (xs[1] - xs[0]) / 2 if len(xs) > 1 else 0.0
    return xs - xs[0] + h


def window_maxima(d, f, w, lo=0.0):
    """Largest force of every piece of length w (pieces start every w/4)."""
    out = []
    while lo + w <= d.max() + 1e-6:
        m = (d >= lo) & (d < lo + w)
        if m.sum() > 5: out.append(float(f[m].max()))
        lo += w / 4
    return out


def silanols(fn):
    """(Si, O) of the Si-O-H angles (type 1) of a silica model, 0-based."""
    out = []; sec = None
    for l in open(fn):
        t = l.split()
        if len(t) and t[0] in ('Atoms', 'Velocities', 'Bonds', 'Angles', 'Masses'): sec = t[0]; continue
        if sec == 'Angles' and len(t) == 5 and t[1] == '1': out.append((int(t[2]) - 1, int(t[3]) - 1))
    return np.array(out, int)


def detached(A, meta, sil):
    L = np.array(meta['box'][:2]); X = A[:, 3:6]
    v = X[sil[:, 0]] - X[sil[:, 1]]; v[:, :2] -= L * np.round(v[:, :2] / L)
    return int((np.linalg.norm(v, axis=1) > 2.2).sum())


def frames(fn):
    """Frames of a dump 'id mol type x y z' (sorted by id): step, array."""
    with open(fn) as f:
        while True:
            l = f.readline()
            if not l: return
            if not l.startswith('ITEM: TIMESTEP'): continue
            step = int(f.readline()); f.readline(); n = int(f.readline()); [f.readline() for _ in range(5)]
            lines = [f.readline() for _ in range(n)]
            if len(lines) < n or not lines[-1].endswith('\n'): return       # a frame that is being written
            yield step, np.array(''.join(lines).split(), float).reshape(n, -1)


def structure(A, meta, rc):
    from scipy.spatial import cKDTree
    L = np.array(meta['box'][:2]); names = meta['types']
    mol = A[:, 1].astype(int); t = A[:, 2].astype(int); X = A[:, 3:6].copy(); X[:, :2] = np.mod(X[:, :2], L)
    nm = np.array([''] + names)[t]
    isH = np.char.startswith(nm, 'h') & (t != meta['type_hw']); isO = np.char.startswith(nm, 'o') & (t != meta['type_ow'])
    sl = np.isin(mol, [4, 5]); sub = np.isin(mol, [1, 2, 3]); ow = t == meta['type_ow']; na = nm == 'Na'
    zs = X[sub, 2].max(); zl = X[sl, 2].min()
    sl &= X[:, 2] < zl + 12.0; sub &= X[:, 2] > zs - 12.0              # the two surfaces only
    box = [L[0], L[1], 0.0]
    tsub = cKDTree(X[sub], boxsize=box); tsl = cKDTree(X[sl], boxsize=box)
    d, _ = tsub.query(X[sl], k=1, distance_upper_bound=rc); c = np.isfinite(d)
    cells = {(int(x // 2), int(y // 2)) for x, y in X[sl][c][:, :2]}
    out = dict(contact_atoms=int(c.sum()), area_nm2=len(cells) * 0.04)
    hb = 0
    for a, b in ((sl, sub), (sub, sl)):
        H = X[a & isH]; O = X[b & isO]
        if len(H) and len(O): hb += int(np.isfinite(cKDTree(O, boxsize=box).query(H, k=1, distance_upper_bound=2.45)[0]).sum())
    out['hbonds'] = hb
    for key, m, r in (('water_bridging', ow, 3.5), ('water_confined', ow, 6.0), ('na_bridging', na, 3.5)):
        P = X[m & (X[:, 2] > zs - 4) & (X[:, 2] < zl + 12)]
        if len(P):
            near = np.isfinite(tsub.query(P, k=1, distance_upper_bound=r)[0]) & np.isfinite(tsl.query(P, k=1, distance_upper_bound=r)[0])
            out[key] = int(near.sum())
        else: out[key] = 0
    return out


def one_system(folder, name, args, out):
    meta = json.load(open(os.path.join(folder, name + '.json')))
    p = lambda s: os.path.join(folder, name + '.' + s)
    kind = meta['system']; wet = meta.get('n_water', 0) > 0
    S = dict(name=name, kind=kind, wet=wet, label='%s, %s' % ('silica glass' if kind == 'silica' else 'smectite', 'water' if wet else 'dry'), meta=meta,
             runs={}, rows=[])
    sl = read_dat(p('slide.dat'))
    if sl is None: return None
    S['slide'] = sl; ld = read_dat(p('load.dat'))
    S['x_ideal'] = ld['xt'][-1] if ld is not None else sl['xt'][0]; S['z_load'] = ld['zt'][-50:].mean() if ld is not None else sl['zt'][0]
    d = disp(sl); steady = [sl['fs'][d > 5.0]] if d.max() > 10 else []; wm = window_maxima(d, smooth(sl['fs']), args.dpeak, 5.0)
    t0 = read_dat(p('reslide_t0.dat'))
    if t0 is not None: steady.append(t0['fs']); wm += window_maxima(disp(t0), smooth(t0['fs']), args.dpeak)
    S['f_ss'] = float(np.concatenate(steady).mean()) if steady else np.nan
    S['peak_ss'] = float(np.mean(wm)) if wm else np.nan; S['noise'] = float(np.std(wm)) if len(wm) > 1 else np.nan
    S['slide_d'] = d; S['slide_f'] = smooth(sl['fs'])
    fn_load = args.fn
    for fn in sorted(glob.glob(p('reslide_*.dat'))):
        tag = fn[len(p('reslide_')):-4]; r = read_dat(fn)
        if r is None or len(r['fs']) < 10: continue
        dd = disp(r); f = smooth(r['fs']); m = dd <= args.dpeak; i = int(np.argmax(f[m]))
        th = 0.0 if tag == 't0' else float(tag[1:])
        row = dict(system=S['label'], name=name, tag=tag, t_hold_ps=th, complete=int(os.path.isfile(p('reslide_%s.done' % tag))), d_max_A=round(float(dd.max()), 2),
                   F_start_nN=round(float(r['fs'][0]), 3), F_peak_nN=round(float(f[m][i]), 3), d_peak_A=round(float(dd[m][i]), 2),
                   F_steady_nN=round(S['f_ss'], 3), steady_peak_nN=round(S['peak_ss'], 3), noise_nN=round(S['noise'], 3),
                   dF_nN=round(float(f[m][i]) - S['peak_ss'], 3), d_mu=round((float(f[m][i]) - S['peak_ss']) / fn_load, 4), mu_steady=round(S['f_ss'] / fn_load, 4))
        S['runs'][tag] = dict(d=dd, f=f, th=th, row=row); S['rows'].append(row)
    S['rows'].sort(key=lambda r: r['t_hold_ps'])
    held = [r for r in S['rows'] if r['t_hold_ps'] > 0]
    if len(held) >= 2:
        k = np.polyfit(np.log10([r['t_hold_ps'] for r in held]), [r['dF_nN'] for r in held], 1)[0]
        S['rate_nN'] = float(k); S['rate_mu'] = float(k / fn_load)
    # the hold
    h = read_dat(p('hold.dat')); hcsv = os.path.join(out, 'contact_hold_%s.csv' % name)
    if h is not None:
        t = h['step'] * args.dt / 1000.0
        H = dict(t_ps=t, F_nN=h['fs'], dz_A=h['zt'] - h['zt'][0], dx_A=h['xt'] - h['xt'][0])
        if kind == 'smectite':
            a = meta['a']; H['registry_A'] = np.abs(np.mod(h['xt'] - S['x_ideal'] + a / 2, a) - a / 2)
        S['hold'] = H
        np.savetxt(os.path.join(out, 'contact_holdforce_%s.csv' % name), np.c_[[H[k] for k in H]].T, delimiter=',', header=','.join(H), comments='', fmt='%.5g')
    sil = silanols(p('data')) if kind == 'silica' and os.path.isfile(p('data')) else None
    if sil is not None and not args.no_struct and os.path.isfile(p('slide.dump')):
        w = [(step * args.dt / 1000.0 * args.vel, detached(A, meta, sil)) for step, A in frames(p('slide.dump'))]
        if w:
            S['wear'] = np.array(w, float)
            np.savetxt(os.path.join(out, 'contact_silanols_%s.csv' % name), S['wear'], delimiter=',', header='slide_A,silanols_detached', comments='', fmt='%.4g')
    if not args.no_struct and os.path.isfile(p('hold.dump')):
        rows = []
        for step, A in frames(p('hold.dump')):
            r = dict(t_ps=step * args.dt / 1000.0); r.update(structure(A, meta, args.rc))
            if sil is not None: r['silanols_detached'] = detached(A, meta, sil)
            rows.append(r)
        if rows:
            with open(hcsv, 'w', newline='') as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    if os.path.isfile(hcsv):
        S['struct'] = np.genfromtxt(hcsv, delimiter=',', names=True, ndmin=1)
    return S


def style(ax, title=None, logx=False):
    ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True)
    for s in ('top', 'right'): ax.spines[s].set_visible(False)
    if title: ax.set_title(title, loc='left', fontsize=13, fontweight='bold')
    if logx: ax.set_xscale('log')


def lstyle(S):
    return dict(color=HUE[S['kind']], ls=(0, (5, 3)) if S['wet'] else '-', marker='o', mfc='white' if S['wet'] else HUE[S['kind']], mec=HUE[S['kind']], mew=1.8, ms=8, lw=2)


def figures(SS, out, args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.size': 12, 'axes.edgecolor': MUTE, 'axes.labelcolor': INK, 'text.color': INK, 'xtick.color': MUTE, 'ytick.color': MUTE})
    # reslides
    n = len(SS); nc = 2 if n > 1 else 1; nr = (n + nc - 1) // nc
    fig, axs = plt.subplots(nr, nc, figsize=(6.6 * nc, 4.2 * nr), dpi=160, squeeze=False)
    for ax, S in zip(axs.ravel(), SS):
        style(ax, S['label'])
        held = sorted((r for r in S['runs'].values() if r['th'] > 0), key=lambda r: r['th'])
        if 't0' in S['runs']:
            r = S['runs']['t0']; ax.plot(r['d'], r['f'], color=MUTE, lw=1.6, label='no hold')
        for k, r in enumerate(held):
            ax.plot(r['d'], r['f'], color=RAMP[S['kind']][min(k, 3)], lw=1.8, label='%g ps' % r['th'])
        if np.isfinite(S['peak_ss']):
            ax.axhspan(S['peak_ss'] - (S['noise'] if np.isfinite(S['noise']) else 0), S['peak_ss'] + (S['noise'] if np.isfinite(S['noise']) else 0), color=GRID, lw=0, alpha=0.7)
            ax.axhline(S['peak_ss'], color=INK, lw=1.0, ls=(0, (2, 2)))
        ax.axvline(args.dpeak, color=MUTE, lw=0.8, ls=(0, (1, 3)))
        ax.set_xlabel('Spring-end displacement since the restart (Å)'); ax.set_ylabel('Spring force (nN)')
        if ax.get_legend_handles_labels()[0]: ax.legend(frameon=False, fontsize=10, title='hold', title_fontsize=10)
    for ax in axs.ravel()[n:]: ax.axis('off')
    fig.suptitle('Reslide after the hold (dotted line and band: peak of steady sliding ± its scatter; the peak is taken left of the vertical line)', x=0.01, ha='left', fontsize=13, fontweight='bold'); fig.tight_layout()
    fig.savefig(os.path.join(out, 'fig_contact_reslide.png'), facecolor='white'); plt.close(fig)
    # healing
    fig, ax = plt.subplots(figsize=(8.2, 4.8), dpi=160); style(ax, 'ΔF$_s$ = peak after the hold − peak of steady sliding (nN)', logx=True)
    ax.axhline(0, color=INK, lw=0.9)
    tmin = 6.0
    for S in SS:
        held = [r for r in S['rows'] if r['t_hold_ps'] > 0]; st = lstyle(S)
        if held:
            x = [r['t_hold_ps'] for r in held]; y = [r['dF_nN'] for r in held]
            ax.errorbar(x, y, yerr=S['noise'], elinewidth=1.2, capsize=0, **st)
            lab = S['label'] + (' (%+.2f nN/decade)' % S['rate_nN'] if 'rate_nN' in S else '')
            ax.annotate(lab, (x[-1], y[-1]), xytext=(8, 0), textcoords='offset points', va='center', fontsize=10, color=INK)
        c = [r for r in S['rows'] if r['t_hold_ps'] == 0]
        if c: ax.plot([tmin * 0.62], [c[0]['dF_nN']], **{**st, 'ls': 'none', 'marker': 's'})
    ax.axvline(tmin * 0.8, color=GRID, lw=1.0); ax.text(tmin * 0.62, ax.get_ylim()[0], 'no\nhold', ha='center', va='bottom', fontsize=9, color=MUTE)
    ax.set_xlim(tmin * 0.5, 1500); ax.set_xlabel('Hold time (ps)')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig_contact_healing.png'), facecolor='white'); plt.close(fig)
    # the hold
    panels = [('F_nN', 'hold', 'Spring force during the hold (nN)'), ('dz_A', 'hold', 'Height of the slider, change (Å)'), ('registry_A', 'hold', 'Smectite: distance from ideal stacking (Å)'),
              ('contact_atoms', 'struct', 'Slider atoms in contact'), ('hbonds', 'struct', 'H-bonds between slider and substrate'),
              ('water_confined', 'struct', 'Water molecules confined in the contact') if any(S['wet'] for S in SS) else ('area_nm2', 'struct', 'Contact area (nm²)')]
    fig, axs = plt.subplots(2, 3, figsize=(16, 8), dpi=150)
    for ax, (key, src, title) in zip(axs.ravel(), panels):
        style(ax, title, logx=True); ax.set_xlabel('Hold time (ps)')
        for S in SS:
            D = S.get(src)
            if D is None: continue
            if src == 'hold':
                if key not in D: continue
                t, y = D['t_ps'], D[key]; m = t >= 1.0; y = smooth(y, 11)
                st = lstyle(S); st.pop('marker'); ax.plot(t[m], y[m], label=S['label'], **{k: v for k, v in st.items() if k in ('color', 'ls', 'lw')})
            else:
                if key not in D.dtype.names: continue
                m = D['t_ps'] > 0
                if not m.any() or (key.startswith('water') and not S['wet']): continue
                ax.plot(D['t_ps'][m], D[key][m], label=S['label'], **{**lstyle(S), 'ms': 4})
    h, l = axs[0, 0].get_legend_handles_labels()
    if h: fig.legend(h, l, loc='upper right', ncol=4, frameon=False, fontsize=11)
    fig.suptitle('What changes while the contact rests', x=0.01, ha='left', fontsize=14, fontweight='bold'); fig.tight_layout(rect=(0, 0, 1, 0.96))
    fig.savefig(os.path.join(out, 'fig_contact_hold.png'), facecolor='white'); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folders', nargs='+'); ap.add_argument('-o', default='figs_contact')
    ap.add_argument('--no-struct', action='store_true'); ap.add_argument('--rc', type=float, default=3.5); ap.add_argument('--dpeak', type=float, default=5.2)
    ap.add_argument('--vel', type=float, default=0.1, help='sliding speed, A/ps')
    ap.add_argument('--fn', type=float, default=5.0, help='normal load, nN'); ap.add_argument('--dt', type=float, default=1.0, help='time step, fs')
    ap.add_argument('--no-figs', action='store_true')
    args = ap.parse_args(); os.makedirs(args.o, exist_ok=True)
    SS = []
    for folder in args.folders:
        for j in sorted(glob.glob(os.path.join(folder, '*.json'))):
            name = os.path.basename(j)[:-5]
            S = one_system(folder, name, args, args.o)
            if S is not None: SS.append(S)
    SS.sort(key=lambda S: (S['kind'], S['wet']))
    rows = [r for S in SS for r in S['rows']]
    if rows:
        with open(os.path.join(args.o, 'contact_summary.csv'), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for S in SS:
        print('%-22s steady force %.2f nN (mu %.2f); steady peak %.2f +- %.2f nN' % (S['label'], S['f_ss'], S['f_ss'] / args.fn, S['peak_ss'], S['noise'])
              + ('; rate %+.3f nN per decade (%+.3f in mu)' % (S['rate_nN'], S['rate_mu']) if 'rate_nN' in S else ''))
        if 'wear' in S: print('   silanols detached: %d at the start of the slide, %d after %.0f A' % (S['wear'][0, 1], S['wear'][-1, 1], S['wear'][-1, 0]))
        for r in S['rows']: print('   %-5s hold %5g ps: start %6.2f  peak %6.2f at %4.1f A  dF %+6.2f nN%s' % (r['tag'], r['t_hold_ps'], r['F_start_nN'], r['F_peak_nN'], r['d_peak_A'], r['dF_nN'], '' if r['complete'] else '  (running)'))
    if SS and not args.no_figs: figures(SS, args.o, args)


if __name__ == '__main__':
    main()
