#!/usr/bin/env python3
"""The analyses of Wang, Meng et al. (arXiv:2603.16921, quartz-water-quartz) on the nano-contacts of in.contact.
  python3 contact_wang.py <run folder> [-n names] [-o out] [--E 70 --nu 0.17] [--fn 5]
For each contact, from <name>.<stage>.dat (spring force every 0.1 ps) and <name>.<stage>.dump (frames):
  friction      spring force; mean over steady sliding (slide beyond 5 A, reslides); apparent mu = <F> / F_N
  contact       'contact' = slider atom (no H) closer than r to a substrate atom (no H); area = the region the contacting atoms cover seen from
                above (discs of radius --disc on a 0.5 A raster).  r from the data: the first minimum of the distribution of distances between
                slider and substrate atoms (O-O), as for both minerals alike; and r = 3.0, 3.5, 4.0 A to show the result does not hang on it.
                Silica cap: the r at which the area equals the Hertz area pi (3 F_N R / 4 E*)^(2/3) (as Wang et al.; E*, nu of the glass by
                --E, --nu).  Smectite (flat sheets): no Hertz area; the overlap of the slider's lowest sheet with the substrate seen from above.
  stick-slip    friction and area of every frame of the sliding stages: does the area grow while the contact sticks and fall at a slip?
  H-bonds       criterion of Wang et al.: O(donor)-O(acceptor) < 3.5 A and angle H-O(donor)...O(acceptor) < 30 deg; across the contact
                (slider - substrate), and with water: water - surface, water - water within 1 nm of the substrate.
  profiles      number density against the height above the substrate surface (mean z of its top O), under the slider (contact) and
                away from it (open): slider atoms, Na+, water O.
  water RDF     O-O of water within 1 nm of the substrate surface vs water farther away (wet systems).
Outputs (-o): wang_summary.csv (one row per system; rows of systems not analysed this time are kept), wang_frames_<name>.csv, wang_profile_<name>.csv, fig_wang_<name>.png
"""
import argparse, csv, json, math, os, sys
import numpy as np
from scipy.spatial import cKDTree
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from contact_analyze import frames, read_dat, INK, MUTE, GRID, HUE

ap = argparse.ArgumentParser()
ap.add_argument('folder'); ap.add_argument('-n', nargs='*', default=None); ap.add_argument('-o', default='figs_contact')
ap.add_argument('--E', type=float, default=70.0, help='Young modulus of the glass, GPa (Hertz area of the silica cap)')
ap.add_argument('--nu', type=float, default=0.17, help='Poisson ratio of the glass')
ap.add_argument('--fn', type=float, default=5.0, help='normal load, nN (in.contact -var fn)')
ap.add_argument('--disc', type=float, default=1.6, help='radius of the disc each contacting atom covers, A (half an O-O distance)')
ap.add_argument('--skip', type=float, default=5.0, help='A of the first slide left out of the steady sliding')
a = ap.parse_args()
os.makedirs(a.o, exist_ok=True)
SLIDES = ['slide', 'reslide_t0', 'reslide_h10', 'reslide_h30', 'reslide_h100', 'reslide_h300']
RS = (3.0, 3.5, 4.0)


def area_of(xy, L, rdisc, h=0.5):
    """Area (nm2) covered by discs of radius rdisc around the points xy (periodic in x, y), on a raster of h A."""
    if len(xy) == 0: return 0.0
    nx, ny = int(round(L[0] / h)), int(round(L[1] / h)); hx, hy = L[0] / nx, L[1] / ny
    g = np.zeros((nx, ny), bool); k = int(math.ceil(rdisc / min(hx, hy)))
    ox, oy = np.meshgrid(np.arange(-k, k + 1), np.arange(-k, k + 1), indexing='ij'); m = (ox * hx) ** 2 + (oy * hy) ** 2 <= rdisc ** 2
    ox, oy = ox[m], oy[m]
    ix = np.floor(np.mod(xy[:, 0], L[0]) / hx).astype(int); iy = np.floor(np.mod(xy[:, 1], L[1]) / hy).astype(int)
    g[np.mod(ix[:, None] + ox[None], nx), np.mod(iy[:, None] + oy[None], ny)] = True
    return g.sum() * hx * hy / 100.0


def hbonds(X, box, donO, donH, acc):
    """Wang et al.: donor O - acceptor O < 3.5 A and angle H-Od...Oa < 30 deg.  donO, donH: index arrays (pairs); acc: acceptor O indices."""
    if len(donO) == 0 or len(acc) == 0: return 0
    t = cKDTree(X[acc], boxsize=box); n = 0
    for od, hh, nb in zip(donO, donH, t.query_ball_point(X[donO], 3.5)):
        if not nb: continue
        v = X[acc[nb]] - X[od]; v[:, :2] -= box[:2] * np.round(v[:, :2] / box[:2])
        u = X[hh] - X[od]; u[:2] -= box[:2] * np.round(u[:2] / box[:2])
        c = (v @ u) / (np.linalg.norm(v, axis=1) * np.linalg.norm(u) + 1e-12)
        ok = (c > math.cos(math.radians(30))) & (np.linalg.norm(v, axis=1) > 0.5)
        n += int(ok.any())
    return n


def oh_pairs(X, box, Oi, Hi):
    """(O, H) of the O-H bonds among the atoms Oi, Hi (H within 1.25 A of an O)."""
    if len(Oi) == 0 or len(Hi) == 0: return np.zeros(0, int), np.zeros(0, int)
    d, j = cKDTree(X[Oi], boxsize=box).query(X[Hi], k=1, distance_upper_bound=1.25)
    ok = np.isfinite(d); return Oi[j[ok]], Hi[ok]


def analyse(name):
    F = os.path.join(a.folder, name)
    meta = json.load(open(F + '.json')); types = meta['types']; kind = meta['system']; wet = meta.get('n_water', 0) > 0
    L = np.array(meta['box'][:2]); thw, tow = meta['type_hw'], meta['type_ow']
    isHname = np.array([t.lower().startswith('h') for t in types]); isOname = np.array([t.lower().startswith('o') for t in types])
    rows, pair_h, pair_hO, prof = [], None, None, {}
    bins = np.arange(0.0, 8.0001, 0.05); zb = np.arange(-6.0, 20.0001, 0.25); stages = [s for s in SLIDES + ['hold'] if os.path.isfile(F + '.%s.dump' % s)]
    rdf_near = np.zeros(80); rdf_far = np.zeros(80); nn_near = nn_far = 0; vnear = vfar = 0.0
    for st in stages:
        dat = read_dat(F + '.%s.dat' % st)
        for step, A in frames(F + '.%s.dump' % st):
            mol = A[:, 1].astype(int); t = A[:, 2].astype(int); X = A[:, 3:6].copy(); X[:, :2] = np.mod(X[:, :2], L)
            box = np.array([L[0], L[1], 1.0e4]); H = isHname[t - 1]; O = isOname[t - 1]
            sl = np.isin(mol, [4, 5]); sub = np.isin(mol, [1, 2, 3]); ow = t == tow; na = np.array(types)[t - 1] == 'Na'
            zs = np.sort(X[sub & O & ~ow, 2])[-200:].mean()                  # substrate surface: mean z of its 200 highest O
            Ssl = np.where(sl & ~H & (X[:, 2] < X[sl, 2].min() + 12))[0]; Ssub = np.where(sub & ~H & (X[:, 2] > zs - 10))[0]
            tsub = cKDTree(X[Ssub], boxsize=box)
            d1, _ = tsub.query(X[Ssl], k=1, distance_upper_bound=8.0)
            near = np.isfinite(d1) & (d1 < 6.0)
            # distances slider - substrate (no H), O-O only too
            if st != 'hold':
                pr = tsub.query_ball_point(X[Ssl[near]], 8.0)
                dd = []; ddO = []
                for i, p in zip(Ssl[near], pr):
                    if not p: continue
                    v = X[Ssub[p]] - X[i]; v[:, :2] -= L * np.round(v[:, :2] / L); r = np.linalg.norm(v, axis=1); dd.append(r)
                    if O[i]: ddO.append(r[O[Ssub[p]]])
                h1 = np.histogram(np.concatenate(dd) if dd else [], bins)[0]; h2 = np.histogram(np.concatenate(ddO) if ddO else [], bins)[0]
                pair_h = h1 if pair_h is None else pair_h + h1; pair_hO = h2 if pair_hO is None else pair_hO + h2
            # H-bonds across the contact (both ways), water
            Osl, Hsl = oh_pairs(X, box, np.where(sl & O)[0], np.where(sl & H)[0]); Osub, Hsub = oh_pairs(X, box, np.where(sub & O)[0], np.where(sub & H)[0])
            accsl = np.where(sl & O & (X[:, 2] < X[sl, 2].min() + 8))[0]; accsub = np.where(sub & O & (X[:, 2] > zs - 4))[0]
            hb = hbonds(X, box, Osl, Hsl, accsub) + hbonds(X, box, Osub, Hsub, accsl)
            row = dict(stage=st, step=int(step), t_ps=step / 1000.0, hb_across=hb, z_gap=float(X[Ssl, 2].min() - zs), n_near=int(near.sum()))
            if dat is not None:
                m = np.abs(dat['step'] - step) <= 500
                row.update(F_nN=float(dat['fs'][m].mean()) if m.any() else np.nan, d_A=float(np.interp(step, dat['step'], dat['xs'] - dat['xs'][0])))
            row['_d1'] = d1; row['_xy'] = X[Ssl, :2]
            # slider's lowest sheet over the substrate (smectite): its atoms within 2 A of the lowest slider layer
            if kind == 'smectite':
                low = Ssl[X[Ssl, 2] < X[Ssl, 2].min() + 2.0]; row['overlap_nm2'] = area_of(X[low, :2], L, 2.6)
            # water
            if wet:
                Ow = np.where(ow)[0]; Hw = np.where(t == thw)[0]; Ow2, Hw2 = oh_pairs(X, box, Ow, Hw)
                zw = X[Ow, 2] - zs; nearw = Ow[(zw > 0) & (zw < 10.0)]
                row['hb_water_surface'] = hbonds(X, box, Ow2, Hw2, np.r_[accsub, accsl]) + hbonds(X, box, np.r_[Osub, Osl], np.r_[Hsub, Hsl], Ow)
                selO = np.isin(Ow2, nearw); row['hb_water_water_1nm'] = hbonds(X, box, Ow2[selO], Hw2[selO], nearw)
                row['n_water_1nm'] = int(len(nearw))
                if st in ('hold', 'slide'):
                    farw = Ow[(zw > 12.0) & (zw < 25.0)]
                    for sel, acc_, nn in ((nearw, 'n', 0), (farw, 'f', 0)):
                        if len(sel) < 10: continue
                        tt = cKDTree(X[sel], boxsize=box); pp = tt.query_pairs(8.0, output_type='ndarray')
                        v = X[sel[pp[:, 0]]] - X[sel[pp[:, 1]]]; v[:, :2] -= L * np.round(v[:, :2] / L)
                        hh = np.histogram(np.linalg.norm(v, axis=1), np.linspace(0, 8, 81))[0] * 2.0
                        vol = L[0] * L[1] * (10.0 if acc_ == 'n' else 13.0)
                        if acc_ == 'n': rdf_near += hh; nn_near += len(sel); vnear += len(sel) ** 2 / vol
                        else: rdf_far += hh; nn_far += len(sel); vfar += len(sel) ** 2 / vol
            # density profiles under the slider (within 15 A of the axis of its lowest atoms) and away from it (> 35 A)
            if st in ('slide', 'hold'):
                c = X[Ssl[np.argsort(X[Ssl, 2])[:50]], :2].mean(0); v = X[:, :2] - c; v -= L * np.round(v / L); rr = np.linalg.norm(v, axis=1)
                for reg, rm in (('contact', rr < 15.0), ('open', rr > 35.0)):
                    area = (math.pi * 15.0 ** 2) if reg == 'contact' else (L[0] * L[1] - math.pi * 35.0 ** 2)
                    for key, msk in (('slider', sl & ~H), ('substrate', sub & ~H), ('Na', na), ('water_O', ow)):
                        hz = np.histogram(X[rm & msk, 2] - zs, zb)[0] / (area * 0.25)
                        k = (st, reg, key); prof[k] = prof.get(k, 0) + hz; prof[(st, reg, 'n')] = prof.get((st, reg, 'n'), 0) + (key == 'slider')
            rows.append(row)
    # threshold from the slider - substrate O-O distances: first minimum after the first peak (of counts / r^2)
    if pair_h is None: pair_h = pair_hO = np.zeros(len(bins) - 1)
    rc = 0.5 * (bins[1:] + bins[:-1]); gO = pair_hO / np.maximum(rc ** 2, 1e-6); g = pair_h / np.maximum(rc ** 2, 1e-6)
    sm = np.convolve(gO, np.ones(5) / 5, mode='same'); ip = int(np.argmax(np.where(rc < 4.0, sm, 0)))
    im = ip + int(np.argmin(sm[ip:ip + int(2.5 / 0.05)])); rmin = float(rc[im])
    if pair_hO[rc < 4.5].sum() < 50: rmin = 3.5        # no contact (a water film between): no minimum to find
    rlist = sorted(set(RS + (round(rmin, 2),)))
    for row in rows:
        for r in rlist + [round(x, 1) for x in np.arange(2.0, 5.01, 0.1)]:
            k = 'A_%.2f' % r
            if k in row: continue
            m = row['_d1'] < r; row[k] = area_of(row['_xy'][m], L, a.disc); row['n_%.2f' % r] = int(m.sum())
    sliding = [r for r in rows if r['stage'] != 'hold' and not (r['stage'] == 'slide' and r.get('d_A', 0) < a.skip)]
    out = dict(name=name, system=kind, wet=wet, r_min_OO=rmin, frames_sliding=len(sliding))
    # friction
    Fs = []
    for st in SLIDES:
        d = read_dat(F + '.%s.dat' % st)
        if d is None: continue
        x = d['xs'] - d['xs'][0]; m = x >= (a.skip if st == 'slide' else 0.0); Fs.append(d['fs'][m])
    Fs = np.concatenate(Fs); out.update(F_mean_nN=float(Fs.mean()), F_sd_nN=float(Fs.std()), mu_apparent=float(Fs.mean() / a.fn))
    for r in rlist: out['A_%.2f_nm2' % r] = float(np.mean([s['A_%.2f' % r] for s in sliding])); out['A_%.2f_sd' % r] = float(np.std([s['A_%.2f' % r] for s in sliding]))
    out['hb_across'] = float(np.mean([s['hb_across'] for s in sliding])); out['hb_across_sd'] = float(np.std([s['hb_across'] for s in sliding]))
    if kind == 'smectite': out['overlap_nm2'] = float(np.mean([s['overlap_nm2'] for s in sliding]))
    if wet:
        for k in ('hb_water_surface', 'hb_water_water_1nm', 'n_water_1nm'): out[k] = float(np.mean([s[k] for s in sliding]))
    # Hertz (silica cap)
    if kind == 'silica':
        Es = a.E / (2 * (1 - a.nu ** 2)); R = meta.get('R', 36.0) * 1e-10
        aH = (3 * a.fn * 1e-9 * R / (4 * Es * 1e9)) ** (1 / 3); AH = math.pi * aH ** 2 * 1e18
        rr = np.arange(2.0, 5.01, 0.1); Ar = np.array([np.mean([s['A_%.2f' % round(x, 1)] for s in sliding]) for x in rr])
        out.update(E_star_GPa=Es, A_hertz_nm2=AH, r_hertz=float(np.interp(AH, Ar, rr)) if Ar.max() >= AH >= Ar.min() else (float('nan') if AH > Ar.max() else float(rr[0])))
    # stick-slip: friction against area, frame by frame
    FA = np.array([(s['F_nN'], s['A_%.2f' % round(rmin, 2)]) for s in sliding if np.isfinite(s.get('F_nN', np.nan))])
    if len(FA) > 5 and np.ptp(FA[:, 0]) > 0 and np.ptp(FA[:, 1]) > 0:
        out['corr_F_A'] = float(np.corrcoef(FA[:, 0], FA[:, 1])[0, 1]); p = np.polyfit(FA[:, 1], FA[:, 0], 1); out['dF_dA_nN_per_nm2'] = float(p[0])
    # files
    keys = ['stage', 'step', 't_ps', 'd_A', 'F_nN', 'z_gap', 'hb_across'] + ['A_%.2f' % r for r in rlist] + ['n_%.2f' % r for r in rlist] + \
           [k for k in ('overlap_nm2', 'hb_water_surface', 'hb_water_water_1nm', 'n_water_1nm') if k in rows[0]]
    with open(os.path.join(a.o, 'wang_frames_%s.csv' % name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(keys); [w.writerow([r.get(k, '') for k in keys]) for r in rows]
    zc = 0.5 * (zb[1:] + zb[:-1]); P = {}
    with open(os.path.join(a.o, 'wang_profile_%s.csv' % name), 'w', newline='') as f:
        w = csv.writer(f); cols = sorted({k[:3] for k in prof if k[2] != 'n'}); w.writerow(['z_A'] + ['%s_%s_%s' % c for c in cols])
        for c in cols: P[c] = prof[c] / max(prof[(c[0], c[1], 'n')], 1)
        for i, z in enumerate(zc): w.writerow(['%.3f' % z] + ['%.5f' % P[c][i] for c in cols])
    rr = np.round(np.arange(2.0, 5.01, 0.1), 1)
    with open(os.path.join(a.o, 'wang_area_r_%s.csv' % name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['r_A', 'area_nm2_mean', 'area_nm2_sd', 'contact_atoms_mean'])
        for x in rr:
            v = [s['A_%.2f' % x] for s in sliding]; w.writerow(['%.1f' % x, '%.4f' % np.mean(v), '%.4f' % np.std(v), '%.1f' % np.mean([s['n_%.2f' % x] for s in sliding])])
    with open(os.path.join(a.o, 'wang_pairdist_%s.csv' % name), 'w', newline='') as f:
        w = csv.writer(f); w.writerow(['r_A', 'all_but_H_per_r2', 'O_O_per_r2']); [w.writerow(['%.3f' % x, '%.6g' % y, '%.6g' % z]) for x, y, z in zip(rc, g, gO)]
    res = dict(out=out, rows=rows, sliding=sliding, rc=rc, g=g, gO=gO, rmin=rmin, rlist=rlist, zc=zc, P=P, FA=FA)
    if nn_near:
        r8 = np.linspace(0.05, 7.95, 80); shell = 4 * math.pi * r8 ** 2 * 0.1
        res['rdf'] = (r8, rdf_near / (vnear * shell), rdf_far / (max(vfar, 1e-9) * shell))
        with open(os.path.join(a.o, 'wang_water_rdf_%s.csv' % name), 'w', newline='') as f:
            w = csv.writer(f); w.writerow(['r_A', 'g_OO_within_1nm', 'g_OO_12_25A'])
            [w.writerow(['%.2f' % x, '%.4f' % y, '%.4f' % z]) for x, y, z in zip(r8, *res['rdf'][1:])]
    return res


def figure(name, R):
    import matplotlib; matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    o = R['out']; col = HUE.get(o['system'], INK); lab = '%s, %s' % ('silica glass' if o['system'] == 'silica' else 'smectite', 'water' if o['wet'] else 'dry')
    wet = 'rdf' in R; fig, axs = plt.subplots(2, 4 if wet else 3, figsize=(22.5 if wet else 17, 9.4), dpi=150)
    def sty(ax, t):
        for s in ('top', 'right'): ax.spines[s].set_visible(False)
        for s in ('left', 'bottom'): ax.spines[s].set_color(MUTE)
        ax.tick_params(colors=MUTE, labelsize=10); ax.grid(True, color=GRID, lw=0.8); ax.set_axisbelow(True); ax.set_title(t, loc='left', fontsize=12, fontweight='bold', color=INK)
    rk = 'A_%.2f' % round(R['rmin'], 2)
    # (a) friction and area along the first slide
    S = [r for r in R['rows'] if r['stage'] == 'slide']
    ax = axs[0, 0]; sty(ax, 'First slide: friction (spring force)')
    d = read_dat(os.path.join(a.folder, name + '.slide.dat'))
    if d is not None: ax.plot(d['xs'] - d['xs'][0], d['fs'], color=col, lw=0.8)
    ax.plot([r['d_A'] for r in S], [r['F_nN'] for r in S], 'o', ms=4, color=INK, label='at the frames')
    ax.set_xlabel('Spring-end displacement (Å)'); ax.set_ylabel('nN'); ax.legend(frameon=False, fontsize=9, loc='lower right')
    ax = axs[1, 0]; sty(ax, 'First slide: contact area (r = %.2f Å)' % R['rmin'])
    ax.plot([r['d_A'] for r in S], [r[rk] for r in S], '-o', ms=4, color=col)
    ax.set_xlabel('Spring-end displacement (Å)'); ax.set_ylabel('nm²')
    # (b) friction against area, all sliding frames
    ax = axs[0, 1]; sty(ax, 'Friction against contact area (every frame of sliding)')
    FA = R['FA']
    if len(FA):
        ax.plot(FA[:, 1], FA[:, 0], 'o', ms=4, color=col, alpha=0.75)
        if 'corr_F_A' in o:
            xx = np.linspace(FA[:, 1].min(), FA[:, 1].max(), 2); p = np.polyfit(FA[:, 1], FA[:, 0], 1); ax.plot(xx, np.polyval(p, xx), color=INK, lw=1.2)
            ax.text(0.03, 0.95, 'r = %.2f, slope %.2f nN/nm²' % (o['corr_F_A'], p[0]), transform=ax.transAxes, va='top', fontsize=10, color=INK)
    ax.set_xlabel('Contact area (nm²)'); ax.set_ylabel('Spring force (nN)')
    # (c) slider - substrate distances
    ax = axs[1, 1]; sty(ax, 'Slider–substrate distances (count / r²)')
    rc = R['rc']; ax.plot(rc, R['gO'] / R['gO'].max(), color=col, lw=1.5, label='O–O'); ax.plot(rc, R['g'] / R['g'].max(), color=MUTE, lw=1.0, label='all atoms but H')
    ax.axvline(R['rmin'], color=INK, ls=(0, (3, 2)), lw=1); ax.text(R['rmin'] + 0.08, 0.95, 'first minimum %.2f Å' % R['rmin'], fontsize=10, color=INK, va='top')
    ax.set_xlim(1.0, 8.0); ax.set_xlabel('r (Å)'); ax.set_ylabel('relative'); ax.legend(frameon=False, fontsize=9, loc='lower right')
    # (d) area against threshold
    ax = axs[0, 2]; sty(ax, 'Contact area against the threshold r')
    rr = np.arange(2.0, 5.01, 0.1); Ar = [np.mean([s['A_%.2f' % round(x, 1)] for s in R['sliding']]) for x in rr]
    ax.plot(rr, Ar, color=col, lw=1.8)
    for r in R['rlist']: ax.plot([r], [o['A_%.2f_nm2' % r]], 'o', ms=6, color=INK if abs(r - R['rmin']) < 1e-6 else MUTE)
    if 'A_hertz_nm2' in o:
        ax.axhline(o['A_hertz_nm2'], color=INK, lw=1, ls=(0, (3, 2))); ax.text(2.05, o['A_hertz_nm2'], ' Hertz %.2f nm² (F_N %.0f nN, E* %.0f GPa)' % (o['A_hertz_nm2'], a.fn, o['E_star_GPa']), va='bottom', fontsize=9, color=INK)
    if 'overlap_nm2' in o: ax.axhline(o['overlap_nm2'], color=MUTE, lw=1, ls=(0, (1, 2))); ax.text(2.05, o['overlap_nm2'], ' overlap of the sheets %.1f nm²' % o['overlap_nm2'], va='bottom', fontsize=9, color=MUTE)
    ax.set_xlabel('r (Å)'); ax.set_ylabel('nm² (mean of the sliding frames)')
    # (e) profile
    ax = axs[1, 2]; sty(ax, 'Density profile under the slider (first slide)')
    P = R['P']; zc = R['zc']
    for key, c_, l_ in (('substrate', MUTE, 'substrate'), ('slider', col, 'slider'), ('Na', '#7A4FC0', 'Na⁺ ×10'), ('water_O', '#5E9BC8', 'water O')):
        k = ('slide', 'contact', key)
        if k in P and P[k].sum() > 0: ax.plot(zc, P[k] * (10 if key == 'Na' else 1), color=c_, lw=1.5, label=l_)
    ax.set_xlabel('Height above the substrate surface (Å)'); ax.set_ylabel('atoms / Å³'); ax.legend(frameon=False, fontsize=9); ax.set_xlim(-6, 14)
    if wet:   # water: O-O RDF near the surface and farther away; water density away from the slider (layering)
        r8, gn, gf = R['rdf']; ax = axs[0, 3]; sty(ax, 'Water O–O RDF')
        ax.plot(r8, gn, color='#2A6F9E', lw=1.8, label='within 1 nm of the substrate'); ax.plot(r8, gf, color=MUTE, lw=1.2, label='12–25 Å above it')
        ax.set_xlim(2.0, 8.0); ax.set_xlabel('r (Å)'); ax.set_ylabel('g(r) (slab, not corrected for its edges)'); ax.legend(frameon=False, fontsize=9)
        ax = axs[1, 3]; sty(ax, 'Water away from the slider (open surface)')
        for st_, c_, l_ in (('slide', '#2A6F9E', 'sliding'), ('hold', INK, 'hold')):
            k = (st_, 'open', 'water_O')
            if k in P and P[k].sum() > 0: ax.plot(zc, P[k], color=c_, lw=1.5, label=l_)
        k = ('slide', 'open', 'Na')
        if k in P and P[k].sum() > 0: ax.plot(zc, P[k] * 10, color='#7A4FC0', lw=1.2, label='Na⁺ ×10')
        ax.set_xlim(-2, 16); ax.set_xlabel('Height above the substrate surface (Å)'); ax.set_ylabel('atoms / Å³'); ax.legend(frameon=False, fontsize=9)
    fig.suptitle('%s — analyses of Wang, Meng et al. (load %.0f nN, 300 K)' % (lab, a.fn), x=0.01, ha='left', fontsize=14, fontweight='bold', color=INK)
    fig.tight_layout(); fig.savefig(os.path.join(a.o, 'fig_wang_%s.png' % name), facecolor='white'); plt.close(fig)


names = a.n or sorted(f[:-5] for f in os.listdir(a.folder) if f.endswith('.json') and os.path.isfile(os.path.join(a.folder, f[:-5] + '.slide.dump')))
summ = []
for nm in names:
    R = analyse(nm); figure(nm, R); o = R['out']; summ.append(o)
    print('%-14s mu_app %.2f (F %.2f +- %.2f nN);  r_min(O-O) %.2f A;  area (nm2): %s;  H-bonds across %.1f%s%s%s' % (
        nm, o['mu_apparent'], o['F_mean_nN'], o['F_sd_nN'], o['r_min_OO'], ', '.join('%.2f A %.2f' % (r, o['A_%.2f_nm2' % r]) for r in R['rlist']), o['hb_across'],
        ('; Hertz %.2f nm2 -> r %.2f A' % (o['A_hertz_nm2'], o['r_hertz'])) if 'A_hertz_nm2' in o else '', ('; overlap %.1f nm2' % o['overlap_nm2']) if 'overlap_nm2' in o else '',
        ('; F-A r %.2f, %.2f nN/nm2' % (o['corr_F_A'], o['dF_dA_nN_per_nm2'])) if 'corr_F_A' in o else ''))
fs = os.path.join(a.o, 'wang_summary.csv')     # rows of other systems analysed before are kept (a row is replaced when its name is analysed again)
if os.path.isfile(fs):
    done = {o['name'] for o in summ}; summ = [r for r in csv.DictReader(open(fs)) if r.get('name') not in done] + summ
keys = sorted({k for o in summ for k in o}, key=lambda k: (k not in ('name', 'system', 'wet'), k))
with open(fs, 'w', newline='') as f:
    w = csv.writer(f); w.writerow(keys); [w.writerow([o.get(k, '') for k in keys]) for o in summ]
