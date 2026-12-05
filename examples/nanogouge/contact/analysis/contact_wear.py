#!/usr/bin/env python3
"""Wear and plastic deformation of the nano-contacts of in.contact, from the dumps (<name>.<stage>.dump: id mol type x y z, every 5 ps).
  python3 contact_wear.py <run folder> [-n <name> ...] [-s slide hold ...] [-o figs_contact] [--rc 3.0] [--rc2 5.5] [--dt 1.0]
Every stage that has a dump (not equil and load) is followed from its own first frame:
  moved atoms    atoms (H left out) that are more than --rc (--rc2) A away from where their body has taken them: atoms of the slider
                 against the rigid top of the slider, atoms of the substrate against their first position.  Thermal motion and elastic
                 shear stay below ~1 A.  (Li & Fukuyama, GRL 52, e2025GL116288 (2025), call quartz atoms beyond 5.5 A worn.)
  groups         silica, last frame of a stage: the moved atoms joined by Si-O contacts (< 2.0 A): single OH groups (wear atom by atom)
                 or clusters with Si (H left out)
  bonds across   silica: Si of one body within 2.0 A of an O of the other (the contact welds; BKS has no fixed bonds, so these form freely
                 where a silanol group has gone)
  Si defects     silica: Si with other than four O within 2.0 A
  profile        last frame: mean displacement along x against the height at the start of the stage (where the shear is)
  shear work     integral of the spring force over the path of the spring end (nN A = 1e-19 J)
Outputs (-o): contact_wear_<name>.csv (all stages), contact_wearprofile_<name>.csv (slide), fig_contact_wear.png
"""
import argparse, csv, glob, json, os
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from contact_analyze import frames, style, HUE, INK, MUTE

ORDER = ['slide', 'hold', 'reslide_t0', 'reslide_h10', 'reslide_h30', 'reslide_h100', 'reslide_h300']


def across(P, L, typ, body, si_t, o_t):
    """Si-O contacts (< 2.0 A) between the two bodies, and Si that do not have four O."""
    si = np.where(np.isin(typ, si_t) & (body > 0))[0]; ox = np.where(np.isin(typ, o_t) & (body > 0))[0]
    Q = P.copy(); Q[:, :2] %= L; box = [L[0], L[1], 1.0e4]
    pr = cKDTree(Q[si], boxsize=box).query_ball_tree(cKDTree(Q[ox], boxsize=box), 2.0)
    nb = sum(int((body[ox[p]] != body[si[i]]).sum()) for i, p in enumerate(pr) if p)
    return nb, int(sum(len(p) != 4 for p in pr))


def groups(P, L, typ, idx, si_t):
    """Moved atoms joined by Si-O contacts: number of groups, sizes (largest first), groups that hold Si."""
    if len(idx) == 0: return 0, [], 0
    Q = P[idx].copy(); Q[:, :2] %= L; pr = cKDTree(Q, boxsize=[L[0], L[1], 1.0e4]).query_pairs(2.0, output_type='ndarray')
    if len(pr): pr = pr[np.isin(typ[idx[pr[:, 0]]], si_t) != np.isin(typ[idx[pr[:, 1]]], si_t)]
    n, lab = connected_components(coo_matrix((np.ones(len(pr)), (pr[:, 0], pr[:, 1])), shape=(len(idx), len(idx))), directed=False)
    return n, sorted(np.bincount(lab).tolist(), reverse=True), int(sum(np.isin(typ[idx[lab == c]], si_t).any() for c in range(n)))


def one_stage(folder, name, stage, meta, args):
    L = np.array(meta['box'][:2]); types = meta['types']; silica = meta['system'] == 'silica'
    si_t = [i + 1 for i, t in enumerate(types) if t == 'si']; o_t = [i + 1 for i, t in enumerate(types) if t in ('ob', 'oh')]
    h_t = [i + 1 for i, t in enumerate(types) if t.lower().startswith('h')]
    dat = None; fn = os.path.join(folder, '%s.%s.dat' % (name, stage))
    if os.path.isfile(fn):
        try: dat = np.loadtxt(fn, ndmin=2)
        except Exception: dat = None
    if dat is not None and len(dat) > 1: work = np.r_[0.0, np.cumsum(0.5 * (dat[1:, 4] + dat[:-1, 4]) * np.diff(dat[:, 1]))]
    rows = []; U = None
    for step, A in frames(os.path.join(folder, '%s.%s.dump' % (name, stage))):
        X = A[:, 3:6]
        if U is None:
            mol = A[:, 1].astype(int); typ = A[:, 2].astype(int); X0 = X.copy(); prev = X.copy(); U = np.zeros_like(X)
            top = mol == 5; sl = mol == 4; sub = (mol == 2) | (mol == 3); heavy = ~np.isin(typ, h_t)
            body = np.where(top | sl, 2, np.where(sub | (mol == 1), 1, 0))          # 0: water and ions
        v = X - prev; v[:, :2] -= L * np.round(v[:, :2] / L); U += v; prev = X.copy()
        dtop = U[top].mean(0); rs = np.linalg.norm(U[sl] - dtop, axis=1)[heavy[sl]]; rb = np.linalg.norm(U[sub], axis=1)[heavy[sub]]
        r = dict(name=name, stage=stage, t_ps=step * args.dt / 1000.0, top_dx=round(float(dtop[0]), 3), top_dz=round(float(dtop[2]), 3),
                 moved_slider=int((rs > args.rc).sum()), moved_substrate=int((rb > args.rc).sum()),
                 moved_slider_far=int((rs > args.rc2).sum()), moved_substrate_far=int((rb > args.rc2).sum()))
        r['bonds_across'], r['si_defects'] = across(X, L, typ, body, si_t, o_t) if silica else ('', '')
        r['shear_work_nNA'] = round(float(np.interp(step, dat[:, 0], work)), 2) if dat is not None and len(dat) > 1 else ''
        rows.append(r)
    if U is None: return rows, None, None
    # last frame: where the shear is, and how the moved atoms hang together
    z0 = X0[:, 2]; m = (body > 0) & (mol != 1); prof = []
    for lo in np.arange(np.floor(z0[m].min()), z0[m].max(), 2.0):
        b = m & (z0 >= lo) & (z0 < lo + 2.0)
        if b.sum() > 20: prof.append((lo + 1.0, int(b.sum()), float(U[b, 0].mean()), float(U[b, 0].std()), float(dtop[0])))
    moved = np.zeros(len(mol), bool); moved[sl] = np.linalg.norm(U[sl] - dtop, axis=1) > args.rc; moved[sub] = np.linalg.norm(U[sub], axis=1) > args.rc
    g = groups(prev, L, typ, np.where(moved & heavy)[0], si_t) if silica else None
    return rows, np.array(prof), g


def figure(res, out, args):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 3, figsize=(16.5, 4.9))
    def sty(meta):
        k = meta['system'] if meta['system'] in HUE else 'smectite'; wet = meta.get('n_water', 0) > 0
        return dict(color=HUE[k], ls=(0, (5, 3)) if wet else '-', lw=2, marker='o', ms=5, mfc='white' if wet else HUE[k], mec=HUE[k]), ('silica glass' if k == 'silica' else 'smectite') + (', in water' if wet else ', dry')
    ax = axs[0]; style(ax, 'Atoms moved more than %.0f Å while sliding' % args.rc)
    for name, (meta, rows, prof, g) in res.items():
        s = [r for r in rows if r['stage'] == 'slide']
        if not s: continue
        st, lab = sty(meta); x = [r['top_dx'] for r in s]; y = [r['moved_slider'] + r['moved_substrate'] for r in s]
        ax.plot(x, y, **st); ax.annotate(lab, (x[-1], y[-1]), xytext=(6, 0), textcoords='offset points', va='center', fontsize=10, color=INK)
    ax.set_xlabel('Displacement of the slider (Å)'); ax.set_ylabel('Atoms (H left out)'); ax.set_xlim(0, ax.get_xlim()[1] * 1.3)
    ax = axs[1]; style(ax, 'Silica: Si–O bonds across the contact'); tmax = 0
    for name, (meta, rows, prof, g) in res.items():
        if meta['system'] != 'silica': continue
        st, lab = sty(meta); s = [r for r in rows if r['stage'] == 'slide']; h = [r for r in rows if r['stage'] == 'hold']
        if not s: continue
        t1 = s[-1]['t_ps']; x = [r['t_ps'] for r in s] + [t1 + r['t_ps'] for r in h]; y = [r['bonds_across'] for r in s + h]
        ax.plot(x, y, **st); ax.axvline(t1, color=MUTE, lw=1.0, ls=(0, (2, 2))); tmax = max(tmax, x[-1])
        ax.annotate(lab, (x[-1], y[-1]), xytext=(6, 0), textcoords='offset points', va='center', fontsize=10, color=INK)
    if tmax:
        ax.set_xlim(0, tmax * 1.25); y0 = ax.get_ylim()[0]
        ax.annotate('sliding', (t1, y0), xytext=(-6, 6), textcoords='offset points', ha='right', fontsize=10, color=MUTE)
        ax.annotate('the spring end is held', (t1, y0), xytext=(6, 6), textcoords='offset points', ha='left', fontsize=10, color=MUTE)
    ax.set_xlabel('Time since the start of sliding (ps)'); ax.set_ylabel('Bonds')
    ax = axs[2]; style(ax, 'Where the shear is (end of the slide)')
    for name, (meta, rows, prof, g) in res.items():
        if prof is None or not len(prof): continue
        st, lab = sty(meta); zs = meta.get('z_surface', None)
        if zs is None: zs = prof[np.argmax(np.abs(np.diff(prof[:, 2]))), 0] + 1.0
        ax.plot(prof[:, 2] / prof[0, 4], prof[:, 0] - zs, **st)
    ax.set_xlabel('Displacement along x / displacement of the slider'); ax.set_ylabel('Height above the surface of the substrate at the start (Å)')
    h, l = [], []
    for name, (meta, rows, prof, g) in res.items():
        st, lab = sty(meta); h.append(plt.Line2D([], [], **st)); l.append(lab)
    ax.legend(h, l, frameon=False, fontsize=10, loc='upper left')
    fig.tight_layout(); fig.savefig(os.path.join(out, 'fig_contact_wear.png'), dpi=150); plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('folder'); ap.add_argument('-n', nargs='*', default=None); ap.add_argument('-s', nargs='*', default=None)
    ap.add_argument('-o', default='figs_contact'); ap.add_argument('--rc', type=float, default=3.0); ap.add_argument('--rc2', type=float, default=5.5)
    ap.add_argument('--dt', type=float, default=1.0, help='time step, fs'); ap.add_argument('--no-figs', action='store_true')
    args = ap.parse_args(); os.makedirs(args.o, exist_ok=True); res = {}
    names = args.n or sorted(os.path.basename(f)[:-5] for f in glob.glob(os.path.join(args.folder, '*.json')))
    for name in names:
        meta = json.load(open(os.path.join(args.folder, name + '.json')))
        have = [os.path.basename(f)[len(name) + 1:-5] for f in glob.glob(os.path.join(args.folder, name + '.*.dump'))]
        stages = [s for s in (args.s or ORDER) if s in have] + ([] if args.s else sorted(s for s in have if s not in ORDER and s not in ('equil', 'load')))
        if not stages: continue
        allrows = []; prof = None; g = None
        for stage in stages:
            rows, p, gg = one_stage(args.folder, name, stage, meta, args)
            if not rows: continue
            allrows += rows; a, b = rows[0], rows[-1]
            if stage == 'slide': prof, g = p, gg
            print('%-14s %-13s %3d frames, %5.0f ps, slider %+6.2f A along x, %+6.3f A along z;  moved > %.1f A: slider %d, substrate %d (> %.1f A: %d, %d)'
                  % (name, stage, len(rows), b['t_ps'], b['top_dx'], b['top_dz'], args.rc, b['moved_slider'], b['moved_substrate'], args.rc2, b['moved_slider_far'], b['moved_substrate_far'])
                  + (';  Si-O across %d -> %d;  Si defects %d -> %d' % (a['bonds_across'], b['bonds_across'], a['si_defects'], b['si_defects']) if meta['system'] == 'silica' else ''))
            if gg is not None and gg[0]: print('%28s moved atoms hang together in %d groups, %d of them with Si; largest (atoms): %s' % ('', gg[0], gg[2], gg[1][:6]))
        if not allrows: continue
        with open(os.path.join(args.o, 'contact_wear_%s.csv' % name), 'w', newline='') as f:
            w = csv.DictWriter(f, fieldnames=list(allrows[0].keys())); w.writeheader(); w.writerows(allrows)
        if prof is not None and len(prof):
            np.savetxt(os.path.join(args.o, 'contact_wearprofile_%s.csv' % name), prof, delimiter=',', header='z0_A,atoms,mean_dx_A,std_dx_A,slider_dx_A', comments='', fmt='%.4g')
        res[name] = (meta, allrows, prof, g)
    if res and not args.no_figs: figure(res, args.o, args)


if __name__ == '__main__':
    main()
