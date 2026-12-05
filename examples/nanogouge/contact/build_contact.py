#!/usr/bin/env python3
"""One nano-contact for slide-hold-slide (in.contact): a slider pressed on a flat substrate, with or without water.

  silica    a spherical cap (radius --R, height --h) of silica glass on a slab of silica glass (--tsub thick), both cut from BKS glasses
            (in.glass -> glass.data) and every cut O-Si bond closed by a silanol (O-H).  Force field: BKS + the 30-6 term between the
            Si and O of the glass; silanol H +0.425, silanol O -1.025 (so Si(+2.4) + 4 x 0.6 is neutral); water flexible SPC as in the
            clay runs; water - glass: Coulomb and the Lennard-Jones terms of ClayFF (O 0.1554 kcal/mol, 3.1655 A; Si of ClayFF st).
  smectite  the edge-bearing Na-montmorillonite particle of the gouge runs (ClayFF + edge terms, 2,292 atoms), --nslider of them stacked,
            on --nsub periodic layers of the same lattice and octahedral charge, all in ideal stacking: the six-rings of facing surfaces
            aligned, basal spacing --d0 (dry) and Na+ at the ring centres at mid-gap.  The periodic layer is the particle's interior
            cell repeated --na x --nb times, with Mg at random octahedral sites (no two neighbours), the charges and types of the particle.
  mixed     the silica cap of 'silica' on the periodic smectite layers of 'smectite' (--nsub layers, Na+ of half a layer charge at the
            ring centres of the top face): a grain of amorphous silica on clay.  Inside the glass BKS as in 'silica', inside the clay
            ClayFF as in 'smectite'; between glass and clay (and Na+, water) Coulomb with the charges of each model and the
            Lennard-Jones terms of ClayFF, the glass atoms taken as ClayFF st (Si), ob (O), oh (silanol O), ho (H; no term), mixed as
            in ClayFF.  So no bond can form between glass and clay (the basal surface of the clay is taken as inert), and the two
            charge scales (Si +2.4 in BKS, +2.1 in ClayFF) meet at the interface: the adhesion glass - clay is a model assumption.
  --water 1 fills the space from the substrate up to 5 A above the slider with water (0.0334 molecules/A3), also the gap of the contact,
            which is then --gap-wet wide (the load squeezes it); --water 0: the contact starts --gap-dry open (smectite: the dry spacing).

Molecule IDs (the groups of in.contact): 1 held (substrate bottom), 2 thermostat layer, 3 free substrate, 4 free slider, 5 rigid part
of the slider (driven and loaded), 6 Na+ (smectite), >= 100 water.  x, y periodic, z not (in.contact: boundary p p f).
  python3 build_contact.py --system silica --water 1 --glass-sub glass_sub/glass.data --glass-cap glass_cap/glass.data -o silica_wet
  python3 build_contact.py --system mixed --water 0 --glass-cap glass_cap/glass.data --particle particle.data --particle-settings particle.settings -o mixed_dry
  python3 build_contact.py --system smectite --water 0 --particle ../../montmorillonite_edge/out_clay_montmorillonite/system.data \
        --particle-settings ../../montmorillonite_edge/out_clay_montmorillonite/system.settings -o smectite_dry
numpy and scipy.
"""
import argparse, json, math, re, sys
import numpy as np
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument('--system', required=True, choices=['silica', 'smectite', 'mixed'])
ap.add_argument('--water', type=int, default=1)
ap.add_argument('-o', '--out', required=True, help='prefix: <out>.data, <out>.settings, <out>.json')
ap.add_argument('--seed', type=int, default=1)
ap.add_argument('--gap-dry', type=float, default=3.0, help='silica: A between the lowest slider atom and the substrate under it (mixed: and the Na+ on the clay)')
ap.add_argument('--gap-wet', type=float, default=8.0, help='A of water-filled gap of the contact at the start')
ap.add_argument('--glass-sub'); ap.add_argument('--glass-cap')
ap.add_argument('--R', type=float, default=36.0); ap.add_argument('--h', type=float, default=25.0)
ap.add_argument('--tsub', type=float, default=22.0); ap.add_argument('--trigid', type=float, default=6.0)
ap.add_argument('--particle'); ap.add_argument('--particle-settings')
ap.add_argument('--na', type=int, default=20); ap.add_argument('--nb', type=int, default=10)
ap.add_argument('--nsub', type=int, default=2); ap.add_argument('--nslider', type=int, default=2)
ap.add_argument('--d0', type=float, default=9.6, help='dry basal spacing, A')
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
BIG = 1.0e4
M_H, M_O = 1.00794, 15.9994


def read_data(path):
    d = dict(mass={}, name={}, atoms=[], bonds=[], angles=[], box={})
    sec = None
    for l in open(path):
        s = l.strip()
        if not s: continue
        w = s.split()
        if w[0] in ('Masses', 'Atoms', 'Bonds', 'Angles', 'Velocities', 'Pair', 'Bond', 'Angle', 'PairIJ'): sec = w[0]; continue
        if len(w) >= 4 and w[2] in ('xlo', 'ylo', 'zlo'): d['box'][w[2][0]] = (float(w[0]), float(w[1])); continue
        if sec == 'Masses': d['mass'][int(w[0])] = float(w[1]); d['name'][int(w[0])] = s.split('#')[1].strip() if '#' in s else w[0]
        elif sec == 'Atoms' and len(w) >= 7: d['atoms'].append([float(v) for v in w[:7]])
        elif sec == 'Bonds' and len(w) >= 4: d['bonds'].append([int(v) for v in w[:4]])
        elif sec == 'Angles' and len(w) >= 5: d['angles'].append([int(v) for v in w[:5]])
    A = np.array(d['atoms']); A = A[np.argsort(A[:, 0])]
    assert np.array_equal(A[:, 0].astype(int), np.arange(1, len(A) + 1)), 'atom ids must be 1..N'
    d['type'] = A[:, 2].astype(int); d['q'] = A[:, 3]; d['x'] = A[:, 4:7]
    d['bonds'] = np.array(d['bonds'], int).reshape(-1, 4); d['angles'] = np.array(d['angles'], int).reshape(-1, 5)
    return d


class Sys:
    """atoms, bonds, angles of the whole system; pieces are added with their own (0-based) atom indices"""
    def __init__(self): self.t, self.q, self.x, self.mol, self.bonds, self.angles = [], [], [], [], [], []
    def n(self): return sum(len(v) for v in self.t)
    def add(self, t, q, x, mol, bonds=(), angles=()):
        o = self.n()
        self.t.append(np.asarray(t, int)); self.q.append(np.asarray(q, float)); self.x.append(np.asarray(x, float).reshape(-1, 3))
        self.mol.append(np.broadcast_to(np.asarray(mol, int), (len(t),)).copy())
        self.bonds += [(b[0], b[1] + o + 1, b[2] + o + 1) for b in bonds]
        self.angles += [(g[0], g[1] + o + 1, g[2] + o + 1, g[3] + o + 1) for g in angles]
    def arrays(self): return np.concatenate(self.t), np.concatenate(self.q), np.vstack(self.x), np.concatenate(self.mol)


def water(S, Lx, Ly, z0, z1, T_HW, T_OW, B_W, A_W, mol0=100):
    """SPC water on a grid (0.0334 /A3) between z0 and z1, away from every atom already in S"""
    t, q, x, mol = S.arrays()
    sp = (1 / 0.0334) ** (1 / 3)
    nx, ny, nz = int(Lx / sp), int(Ly / sp), max(1, int((z1 - z0) / sp))
    g = np.stack(np.meshgrid((np.arange(nx) + 0.5) * Lx / nx, (np.arange(ny) + 0.5) * Ly / ny, z0 + (np.arange(nz) + 0.5) * (z1 - z0) / nz,
                             indexing='ij'), -1).reshape(-1, 3)
    g += rng.uniform(-0.15, 0.15, g.shape)
    xs = x.copy(); xs[:, 0] %= Lx; xs[:, 1] %= Ly; zref = min(xs[:, 2].min(), z0) - 5; xs[:, 2] -= zref
    gs = g.copy(); gs[:, 0] %= Lx; gs[:, 1] %= Ly; gs[:, 2] -= zref
    for v in (xs, gs): v[:, 0][v[:, 0] >= Lx] = 0.0; v[:, 1][v[:, 1] >= Ly] = 0.0
    box = [Lx, Ly, BIG]
    heavy = np.array([m > 1.5 for m in MASS])[t - 1]
    ok = (cKDTree(xs[heavy], boxsize=box).query(gs, k=1)[0] > 2.6) & (cKDTree(xs[~heavy], boxsize=box).query(gs, k=1)[0] > 1.7 if (~heavy).any() else True)
    g = g[ok]; n = len(g)
    # random orientations: H at 1.0 A, H-O-H 109.47 deg
    u = rng.normal(size=(n, 3)); u /= np.linalg.norm(u, axis=1)[:, None]
    v = np.cross(u, rng.normal(size=(n, 3))); v /= np.linalg.norm(v, axis=1)[:, None]
    hf = math.radians(109.47 / 2)
    h1 = g + math.cos(hf) * u + math.sin(hf) * v; h2 = g + math.cos(hf) * u - math.sin(hf) * v
    X = np.stack([g, h1, h2], 1).reshape(-1, 3)
    T = np.tile([T_OW, T_HW, T_HW], n); Q = np.tile([-0.82, 0.41, 0.41], n)
    M = np.repeat(mol0 + np.arange(n), 3)
    S.add(T, Q, X, M, bonds=[(B_W, 3 * i, 3 * i + k) for i in range(n) for k in (1, 2)], angles=[(A_W, 3 * i + 1, 3 * i, 3 * i + 2) for i in range(n)])
    return n


# ================================================================ silica glass
def silica_piece(glass, inside, outward, T):
    """Si kept by inside(x) with all their O; O left with one Si -> silanol.  Returns types, charges, positions (wrapped as the glass),
    bonds, angles, and the number of Si, bridging O, silanols"""
    L = np.array([glass['box'][c][1] - glass['box'][c][0] for c in 'xyz']); lo = np.array([glass['box'][c][0] for c in 'xyz'])
    x = np.mod(glass['x'] - lo, L); x[x >= L] = 0.0
    xsi, xo = x[glass['type'] == 1], x[glass['type'] == 2]
    nb = cKDTree(xo, boxsize=L).query_ball_point(xsi, r=2.0)
    ps = np.repeat(np.arange(len(xsi)), [len(v) for v in nb]); po = np.concatenate([np.asarray(v, int) for v in nb])
    n_o = np.bincount(ps, minlength=len(xsi))
    keep = inside(xsi)
    while True:
        k = keep[ps]
        cnt = np.bincount(po[k], minlength=len(xo))
        br = np.bincount(ps, weights=k & (cnt[po] >= 2), minlength=len(xsi))
        sil = np.bincount(ps, weights=k & (cnt[po] == 1), minlength=len(xsi))
        bad = keep & ((br < 2) | ((n_o < 4) & (sil > 0)))          # Si(OH)3, Si(OH)4, and under-coordinated Si at the surface: off
        if not bad.any(): break
        keep &= ~bad
    isi = np.where(keep)[0]; io = np.where(cnt > 0)[0]; silanol = cnt[io] == 1
    Xsi, Xo = xsi[isi], xo[io]
    heavy = np.vstack([Xsi, Xo]); th = cKDTree(heavy, boxsize=L)
    # each silanol: its Si, the cone of H positions (O-H 1.0 A, Si-O-H 109.47 deg), the azimuth farthest from the other atoms, outward preferred
    ks = np.where(silanol)[0]
    simap = -np.ones(len(xsi), int); simap[isi] = np.arange(len(isi))
    omap = -np.ones(len(xo), int); omap[io] = np.arange(len(io))
    k = keep[ps] & (cnt[po] == 1)
    si_of = np.zeros(len(io), int); si_of[omap[po[k]]] = simap[ps[k]]
    O = Xo[ks]; Sx = Xsi[si_of[ks]]
    v = O - Sx; v -= L * np.round(v / L); v /= np.linalg.norm(v, axis=1)[:, None]
    out = outward(O); w0 = out - (out * v).sum(1)[:, None] * v
    small = np.linalg.norm(w0, axis=1) < 1e-6; w0[small] = np.cross(v[small], [1.0, 0.0, 0.0])
    w0 /= np.linalg.norm(w0, axis=1)[:, None]; w1 = np.cross(v, w0)
    ang = math.radians(180 - 109.47); phis = np.linspace(0, 2 * math.pi, 36, endpoint=False)
    rel = math.cos(ang) * v[:, None, :] + math.sin(ang) * (np.cos(phis)[None, :, None] * w0[:, None, :] + np.sin(phis)[None, :, None] * w1[:, None, :])
    cand = O[:, None, :] + rel
    cw = np.mod(cand.reshape(-1, 3), L); cw[cw >= L] = 0.0
    d, idx = th.query(cw, k=2)
    own = np.repeat(len(Xsi) + ks, len(phis))
    dh = np.where(idx[:, 0] == own, d[:, 1], d[:, 0]).reshape(len(ks), -1)
    bonus = 0.3 * (rel * out[:, None, :]).sum(2)
    H = cand[np.arange(len(ks)), np.argmax(dh + bonus, axis=1)]
    for sweep in range(3):                                           # then the other H too
        hw = np.mod(H, L); hw[hw >= L] = 0.0
        d2, i2 = cKDTree(hw, boxsize=L).query(cw, k=2)
        me = np.repeat(np.arange(len(ks)), len(phis))
        dhh = np.where(i2[:, 0] == me, d2[:, 1], d2[:, 0]).reshape(len(ks), -1)
        H = cand[np.arange(len(ks)), np.argmax(np.minimum(dh, dhh) + bonus, axis=1)]
    hw = np.mod(H, L); hw[hw >= L] = 0.0
    dmin_hh = cKDTree(hw, boxsize=L).query(hw, k=2)[0][:, 1].min() if len(ks) > 1 else 9.9
    nsi, no, nh = len(Xsi), len(Xo), len(ks)
    t = np.concatenate([np.full(nsi, T['si']), np.where(silanol, T['oh'], T['ob']), np.full(nh, T['ho'])])
    q = np.concatenate([np.full(nsi, 2.4), np.where(silanol, -1.025, -1.2), np.full(nh, 0.425)])
    res = q.sum(); q[nsi:nsi + no][~silanol] -= res / (~silanol).sum()   # the few mis-coordinated atoms of a glass: spread over the bridging O
    X = np.vstack([Xsi, Xo, H])
    bonds = [(1, nsi + k_, nsi + no + i) for i, k_ in enumerate(ks)]
    angles = [(1, si_of[k_], nsi + k_, nsi + no + i) for i, k_ in enumerate(ks)]
    info = dict(n_si=int(nsi), n_o_bridging=int((~silanol).sum()), n_silanol=int(nh), charge_spread=float(res), closest_HH=float(dmin_hh),
                si_coordination={int(c): int(v_) for c, v_ in zip(*np.unique(n_o[isi], return_counts=True))})
    return t, q, X, bonds, angles, info, L


def silica_cap(T):
    """the spherical cap (apex down, lowest atom at z = 0, axis at x = y = 0): types, charges, positions, molecule IDs, bonds, angles, info"""
    gc = read_data(a.glass_cap)
    Lc = np.array([gc['box'][c][1] - gc['box'][c][0] for c in 'xyz'])
    rb = math.sqrt(a.R ** 2 - (a.R - a.h) ** 2)
    assert 2 * rb + 8 < min(Lc[0], Lc[1]) and a.h + 6 < Lc[2], f'cap glass too small for base diameter {2 * rb:.1f} A, height {a.h} A'
    C = np.array([Lc[0] / 2, Lc[1] / 2, 3.0 + a.R])

    def out_cap(o):
        r = o - C; d = np.linalg.norm(r, axis=1)
        n = r / d[:, None]; flat = d < a.R - 3.0; n[flat] = [0.0, 0.0, 1.0]
        return n
    t2, q2, X2, bonds2, angles2, info_c, _ = silica_piece(gc, lambda x: (np.linalg.norm(x - C, axis=1) < a.R) & (x[:, 2] < 3.0 + a.h), out_cap, T)
    nheavy2 = info_c['n_si'] + info_c['n_o_bridging'] + info_c['n_silanol']
    zat2 = X2[:, 2].copy(); zat2[nheavy2:] = X2[[b[1] for b in bonds2], 2]
    mol2 = np.where(zat2 > 3.0 + a.h - a.trigid, 5, 4)
    X2 = X2 - [C[0], C[1], 0.0]; X2[:, 2] -= X2[t2 != T['ho'], 2].min()
    return t2, q2, X2, mol2, bonds2, angles2, info_c, rb


def bks_lines(si, ob, oh):
    """pair_coeff lines of the glass: BKS, the 30-6 term, and the ClayFF O-O term of the silanol O"""
    ev = 23.060549; cm = (30 / 24) * (30 / 6) ** (6 / 24)
    st = [f'pair_coeff {si} {si} buck/coul/long 0.0 1.0 0.0  # Si-Si: Coulomb only']
    for i, j in ((si, ob), (si, oh)): st.append(f'pair_coeff {i} {j} buck/coul/long {18003.7572 * ev:.4f} {1 / 4.87318:.6f} {133.5381 * ev:.4f}  # Si-O (BKS)')
    for i, j in ((ob, ob), (ob, oh), (oh, oh)): st.append(f'pair_coeff {i} {j} buck/coul/long {1388.7730 * ev:.4f} {1 / 2.76:.6f} {175.0 * ev:.4f}  # O-O (BKS)')
    for i, j in ((si, ob), (si, oh)): st.append(f'pair_coeff {i} {j} mie/cut {4 * 3.0976e-3 * ev / cm:.6f} 1.3136 30 6  # Si-O 30-6')
    for i, j in ((ob, ob), (ob, oh), (oh, oh)): st.append(f'pair_coeff {i} {j} mie/cut {4 * 1.0511e-3 * ev / cm:.6f} 1.7792 30 6  # O-O 30-6')
    # a silanol H has no core (ClayFF, SPC): the O it bonds to must be kept away by the O-O term.  The BKS O-O term is too soft for that
    # (two silanols H-bonded to each other collapse), so the silanol O gets the O-O Lennard-Jones term of ClayFF on top, as water O has
    for i, j in ((ob, oh), (oh, oh)): st.append(f'pair_coeff {i} {j} lj/cut 0.1554 3.1655413252962536  # silanol O - O: ClayFF O-O on top of BKS')
    return st


def build_silica():
    T = dict(si=1, ob=2, oh=3, ho=4, hw=5, ow=6)
    global MASS, NAMES
    NAMES = ['si', 'ob', 'oh', 'ho', 'hw', 'ow']; MASS = [28.0855, M_O, M_O, M_H, M_H, M_O]
    gs = read_data(a.glass_sub)
    # ---- substrate: a slab z0 < z < z0 + tsub of the glass, periodic in x, y
    z0 = 3.0
    Lg = gs['box']['z'][1] - gs['box']['z'][0]
    assert z0 + a.tsub + 3 < Lg, 'substrate glass too thin'
    zm = z0 + a.tsub / 2
    t, q, X, bonds, angles, info_s, L = silica_piece(gs, lambda x: (x[:, 2] > z0) & (x[:, 2] < z0 + a.tsub),
                                                    lambda o: np.stack([0 * o[:, 0], 0 * o[:, 0], np.sign(o[:, 2] - zm)], 1), T)
    Lx, Ly = L[0], L[1]
    nheavy = info_s['n_si'] + info_s['n_o_bridging'] + info_s['n_silanol']
    zat = X[:, 2].copy(); zat[nheavy:] = X[[b[1] for b in bonds], 2]                    # an H goes with its O
    mol = np.where(zat < z0 + 5.0, 1, np.where(zat < z0 + 11.0, 2, 3))
    S = Sys(); S.add(t, q, X, mol, bonds, angles)
    xc, yc = Lx / 2, Ly / 2
    near = (np.hypot(X[:, 0] - xc, X[:, 1] - yc) < 10.0) & (t != T['ho'])
    z_surf = X[near, 2].max()                                                              # height of the substrate under the apex
    z_surf_mean = np.sort(X[t != T['ho'], 2])[-200:].mean()
    # ---- slider: spherical cap, apex down
    t2, q2, X2, mol2, bonds2, angles2, info_c, rb = silica_cap(T)
    gap = a.gap_wet if a.water else a.gap_dry
    X2 = X2 + [xc, yc, z_surf + gap]
    S.add(t2, q2, X2, mol2, bonds2, angles2)
    z_slider_top = X2[:, 2].max()
    nw = 0
    if a.water: nw = water(S, Lx, Ly, z_surf_mean - 3.0, z_slider_top + 5.0, T['hw'], T['ow'], 2, 2)
    e_sio = math.sqrt(1.8405e-6 * 0.1554); s_sio = 0.5 * (3.302 + 3.1655413252962536)
    st = ['# generated by build_contact.py: silica glass (BKS + 30-6 term), silanols and flexible SPC water (ClayFF terms)',
          'pair_style hybrid/overlay buck/coul/long 10.0 lj/cut/coul/long 10.0 mie/cut 3.5 lj/cut 10.0'] + bks_lines(1, 2, 3)
    for i in range(1, 7):
        for j in range(max(i, 4), 7):
            if (i, j) == (1, 6): st.append(f'pair_coeff 1 6 lj/cut/coul/long {e_sio:.6e} {s_sio:.4f}  # Si - water O (ClayFF st, ow)')
            elif i in (2, 3, 6) and j == 6: st.append(f'pair_coeff {i} 6 lj/cut/coul/long 0.1554 3.1655413252962536  # O - water O')
            else: st.append(f'pair_coeff {i} {j} lj/cut/coul/long 0.0 0.0')
    st += ['bond_coeff 1 553.935 1.0  # O-H (silanol; ClayFF edge)', 'bond_coeff 2 554.1349 1.0  # O-H (water)',
           'angle_coeff 1 30.0191 109.47  # Si-O-H (ClayFF edge)', 'angle_coeff 2 45.7696 109.47  # H-O-H (water)']
    meta = dict(system='silica', substrate=info_s, slider=info_c, R=a.R, h=a.h, base_radius=rb, tsub=a.tsub, gap=gap, n_water=nw,
                z_surface=float(z_surf), clay_types=[], solid_types=[1, 2, 3, 4], type_hw=5, type_ow=6, types=NAMES,
                silanol_per_nm2_substrate=float(info_s['n_silanol'] / (2 * Lx * Ly) * 100), silanol_angle_type=1)
    return S, Lx, Ly, st, meta, 2, 2


# ================================================================ smectite
def build_smectite():
    global MASS, NAMES
    P = read_data(a.particle); mixed = a.system == 'mixed'
    ntp = max(P['mass']); NAMES = [P['name'][i] for i in range(1, ntp + 1)] + ['hw', 'ow'] + (['si_g', 'ob_g', 'oh_g', 'ho_g'] if mixed else [])
    MASS = [P['mass'][i] for i in range(1, ntp + 1)] + [M_H, M_O] + ([28.0855, M_O, M_O, M_H] if mixed else [])
    T = {n: i + 1 for i, n in enumerate(NAMES)}
    t, q, x = P['type'], P['q'], P['x']
    QT = {k: float(np.round(q[t == k].mean(), 6)) for k in np.unique(t)}
    oct_i = np.isin(t, [T['ao'], T['mgo']]); z_oct = x[oct_i, 2].mean()
    # ---- lattice a (x), b (y) from the interior octahedral cations
    xo_ = x[oct_i]; d = (xo_[:, None, :2] - xo_[None, :, :2]).reshape(-1, 2)
    la = d[(np.abs(d[:, 0] - 5.2) < 0.4) & (np.abs(d[:, 1]) < 0.4), 0].mean()
    lb = d[(np.abs(d[:, 0]) < 0.4) & (np.abs(d[:, 1] - 9.0) < 0.5), 1].mean()
    # ---- the interior cell: 40 atoms (8 Si, 4 Al, 24 O, 4 H), types back to those without Mg
    pristine = {T['mgo']: T['ao'], T['obos']: T['ob'], T['ohs']: T['oh']}
    interior = {T['ao'], T['mgo'], T['ob'], T['obos'], T['oh'], T['ohs'], T['st'], T['ho']}
    cen = x[oct_i, :2].mean(0); best = None
    for ox in np.arange(-la / 2, la / 2, 0.37):
        for oy in np.arange(-lb / 2, lb / 2, 0.41):
            o = cen + [ox, oy]
            f = (x[:, :2] - o) / [la, lb]
            m = (f[:, 0] >= 0) & (f[:, 0] < 1) & (f[:, 1] >= 0) & (f[:, 1] < 1) & (t != T['Na'])
            if m.sum() != 40 or not set(t[m]) <= interior: continue
            margin = np.minimum(f[m], 1 - f[m]).min(0) @ [la, lb]
            if best is None or margin > best[0]: best = (margin, o, np.where(m)[0])
    assert best is not None, 'no interior cell of 40 atoms found'
    _, o, ic = best
    ct = np.array([pristine.get(k, k) for k in t[ic]]); cx = x[ic] - [o[0], o[1], z_oct]
    comp = {NAMES[k - 1]: int((ct == k).sum()) for k in np.unique(ct)}
    assert comp == dict(ao=4, ho=4, ob=20, oh=4, st=8), comp

    def layer(n_mg):
        """the periodic layer (na x nb cells) in the particle's frame (same lattice position); returns types, charges, positions, bonds, angles"""
        ij = np.array([(i, j) for i in range(a.na) for j in range(a.nb)], float)
        X = (cx[None, :, :] + np.concatenate([ij * [la, lb], np.zeros((len(ij), 1))], 1)[:, None, :]).reshape(-1, 3) + [o[0], o[1], z_oct]
        tt = np.tile(ct, len(ij)); L2 = np.array([a.na * la, a.nb * lb])
        w = X.copy(); w[:, :2] = np.mod(X[:, :2] - o, L2); w[:, :2][w[:, :2] >= L2] = 0.0; w[:, 2] -= w[:, 2].min() - 1.0
        tree = cKDTree(w, boxsize=[L2[0], L2[1], BIG])
        io = np.where(tt == T['ao'])[0]
        # Mg at random octahedral sites, no two within 5.5 A (no shared O)
        chosen = []; order = rng.permutation(len(io)); tr = cKDTree(w[io], boxsize=[L2[0], L2[1], BIG]); blocked = np.zeros(len(io), bool)
        for k in order:
            if len(chosen) == n_mg: break
            if blocked[k]: continue
            chosen.append(k); blocked[tr.query_ball_point(w[io[k]], 5.5)] = True
        assert len(chosen) == n_mg, 'could not place the Mg apart'
        for k in chosen:
            i = io[k]; tt[i] = T['mgo']
            for j in tree.query_ball_point(w[i], 2.35):
                if tt[j] == T['ob']: tt[j] = T['obos']
                elif tt[j] == T['oh']: tt[j] = T['ohs']
        qq = np.array([QT[k] for k in tt])
        bonds, angles = [], []
        ih = np.where(tt == T['ho'])[0]; th = cKDTree(w[ih], boxsize=[L2[0], L2[1], BIG])
        im = np.where(np.isin(tt, [T['ao'], T['mgo']]))[0]; tm = cKDTree(w[im], boxsize=[L2[0], L2[1], BIG])
        for i in np.where(np.isin(tt, [T['oh'], T['ohs']]))[0]:
            dh, jh = th.query(w[i]); assert dh < 1.1
            bonds.append((1, i, ih[jh]))
            ms = tm.query_ball_point(w[i], 2.35); assert len(ms) == 2
            for m in ms: angles.append((1 if tt[im[m]] == T['ao'] else 3, im[m], i, ih[jh]))
        return tt, qq, X, bonds, angles

    n_oct = a.na * a.nb * 4
    n_mg = int(round(n_oct * (t == T['Na']).sum() / np.isin(t, [T['ao'], T['mgo'], T['ala'], T['alb'], T['mga'], T['mgb']]).sum()))
    Lx, Ly = a.na * la, a.nb * lb
    # ---- ideal stacking: the upper layer is shifted so that the six-rings (of Si) of its lower face lie over those of the upper face
    #      below (the Si of the two facing sheets one over the other, the cavities facing each other, Na+ between them)
    cell = np.array([la, lb])

    def ring_centres(si):                                # the two points of the cell farthest (in xy) from the Si of one sheet
        g = np.stack(np.meshgrid(np.arange(0, la, 0.02), np.arange(0, lb, 0.02), indexing='ij'), -1).reshape(-1, 2)
        w = np.mod(si, cell); w[w >= cell] = 0.0
        c = g[np.argmax(cKDTree(w, boxsize=cell).query(g)[0])]
        return np.array([c, np.mod(c + cell / 2, cell)])
    up = ring_centres(cx[(ct == T['st']) & (cx[:, 2] > 0), :2]); dn = ring_centres(cx[(ct == T['st']) & (cx[:, 2] < 0), :2])
    cand = [(u - d_ + [i * la / 2, j * lb / 2]) for u in up for d_ in dn for i in range(-4, 5) for j in range(-4, 5) if (i + j) % 2 == 0]
    s = min(cand, key=lambda v: (round(np.hypot(*v), 3), -v[0]))
    zb_hi = cx[ct == T['ob'], 2].max(); zb_lo = cx[ct == T['ob'], 2].min()          # basal O planes relative to the octahedral plane
    gap0 = a.d0 - (zb_hi - zb_lo)
    d_c = a.d0 + (a.gap_wet - gap0 if a.water else 0.0)                                  # spacing of the contact (slider on substrate)
    S = Sys()
    ring_up = lambda shift: (np.concatenate([(up + [i * la, j * lb]) for i in range(a.na) for j in range(a.nb)]) + o + shift[:2])
    # particle frame: slider particle 0 as in the file; substrate layer k (k = 0 the top one) shifted by -(s, d_c) - k (s, d0)
    info = dict(n_mg_per_layer=n_mg, a=float(la), b=float(lb), stacking_shift=[float(s[0]), float(s[1])], d0=a.d0, d_contact=float(d_c))
    na_x, used = [], []
    for k in range(a.nsub - 1, -1, -1):                                                  # bottom layer first
        sh = -np.array([s[0], s[1], d_c]) - k * np.array([s[0], s[1], a.d0])
        tt, qq, X, bonds, angles = layer(n_mg)
        X = X + sh
        if k == a.nsub - 1:
            mol = np.where(np.isin(tt, [T['ao'], T['mgo']]), 1, 2)
        else: mol = 3
        S.add(tt, qq, X, mol, bonds, angles)
        centres = ring_up(sh)                                                             # ring centres of this layer's upper face
        zmid_up = z_oct + sh[2] + zb_hi + gap0 / 2
        if k == a.nsub - 1:                                                               # Na under the lowest layer: half a layer charge
            cdn = np.concatenate([(dn + [i * la, j * lb]) for i in range(a.na) for j in range(a.nb)]) + o + sh[:2]
            pick = rng.choice(len(cdn), n_mg // 2, replace=False)
            na_x.append(np.column_stack([cdn[pick], np.full(len(pick), z_oct + sh[2] + zb_lo - gap0 / 2)])); n_bottom = len(pick)
        n_here = n_mg if k > 0 else n_mg - n_mg // 2                                      # a full interlayer inside the substrate; half on its top face
        if k == 0: top_centres, top_z = centres, zmid_up
        else:
            pick = rng.choice(len(centres), n_here, replace=False)
            na_x.append(np.column_stack([centres[pick], np.full(n_here, zmid_up)]))
    pm = t != T['Na']
    if mixed: return mixed_rest(S, T, QT, n_mg, na_x, top_centres, top_z, z_oct - d_c + zb_hi, x[pm, :2].mean(0), Lx, Ly, ntp, info, n_bottom)
    # ---- slider: nslider particles; each has 24 Na in the file (all under it): half under, half over (a tactoid in ideal stacking)
    pna = x[t == T['Na']]
    sl_oct = np.isin(t[pm], [T['ao'], T['mgo'], T['ala'], T['alb'], T['mga'], T['mgb']])
    idmap = -np.ones(len(t), int); idmap[pm] = np.arange(pm.sum())
    pb = [(b[1], idmap[b[2] - 1], idmap[b[3] - 1]) for b in P['bonds']]; pg = [(g[1], idmap[g[2] - 1], idmap[g[3] - 1], idmap[g[4] - 1]) for g in P['angles']]
    assert min(min(b[1:]) for b in pb) >= 0 and min(min(g[1:]) for g in pg) >= 0
    xy_dn_all = np.concatenate([(dn + [i * la, j * lb]) for i in range(-8, 9) for j in range(-5, 6)]) + o      # ring centres of a particle's lower face
    snap = lambda p: xy_dn_all[np.argmin(np.linalg.norm(xy_dn_all[None] - p[:, None, :2], axis=2), axis=1)]
    pxy = snap(pna); nNa = len(pna); half = rng.permutation(nNa)
    z_slider_top = -BIG
    for k in range(a.nslider):
        sh = k * np.array([s[0], s[1], a.d0])
        S.add(t[pm], q[pm], x[pm] + sh, np.where(sl_oct, 5, 4), pb, pg)
        z_slider_top = max(z_slider_top, (x[pm] + sh)[:, 2].max())
        below = pxy[half[:nNa // 2]] + sh[:2]; above = pxy[half[nNa // 2:]] + sh[:2] + s             # upper ring centres = lower ones + s
        zdn = z_oct + sh[2] + zb_lo - gap0 / 2; zup = z_oct + sh[2] + zb_hi + gap0 / 2
        if k == 0:                                                                                # the contact: these Na first, then the substrate's
            na_x.append(np.column_stack([below, np.full(len(below), zdn)]))
            free = np.ones(len(top_centres), bool)
            dd = np.linalg.norm((top_centres[:, None, :] - below[None]) - np.round((top_centres[:, None, :] - below[None]) / [Lx, Ly]) * [Lx, Ly], axis=2)
            free[dd.min(1) < 1.0] = False
            pick = rng.choice(np.where(free)[0], n_mg - n_mg // 2, replace=False)
            na_x.append(np.column_stack([top_centres[pick], np.full(len(pick), top_z)]))
        else: na_x.append(np.column_stack([below, np.full(len(below), zdn)]))
        if k > 0 or True: na_x.append(np.column_stack([above, np.full(len(above), zup)]))
    NA = np.vstack(na_x)
    # two Na on one site (the upper Na of a particle and the lower Na of the next): move the second to a free ring centre nearby
    for i in range(len(NA)):
        dd = np.linalg.norm(NA[:i] - NA[i], axis=1) if i else np.array([9.9])
        if dd.min() < 2.0:
            c = xy_dn_all + (NA[i, :2] - snap(NA[i:i + 1])[0])
            c = c[np.argsort(np.linalg.norm(c - NA[i, :2], axis=1))]
            for p in c[1:40]:
                if np.linalg.norm(NA[:i] - [p[0], p[1], NA[i, 2]], axis=1).min() > 4.0 and np.hypot(*(p - x[pm, :2].mean(0))) < 24.0: NA[i, :2] = p; break
    S.add(np.full(len(NA), T['Na']), np.full(len(NA), QT[T['Na']]), NA, 6)
    tt, qq, X, mol = S.arrays()
    z_surface = X[mol == 3, 2].max()
    nw = 0
    if a.water: nw = water(S, Lx, Ly, z_surface + 0.5, z_slider_top + 5.0, T['hw'], T['ow'], 2, 7)
    st = ['# generated by build_contact.py: the pair_coeff / bond_coeff / angle_coeff lines of the particle are those of soapff-gui (ClayFF + edge terms)',
          'pair_style lj/cut/coul/long 10.0', 'pair_modify mix arithmetic tail no']
    st += [l.strip() for l in open(a.particle_settings) if re.match(r'^(pair_coeff|bond_coeff|angle_coeff)\s', l)]
    st += [f'pair_coeff {T["hw"]} {T["hw"]} 0.0 0.0  # hw', f'pair_coeff {T["ow"]} {T["ow"]} 0.1554 3.1655413252962536  # ow',
           'bond_coeff 2 554.1349 1.0  # O-H (water)', 'angle_coeff 7 45.7696 109.47  # HOH (water)']
    info.update(n_na=int(len(NA)), n_na_bottom=int(n_bottom), particle_atoms=int(pm.sum()))
    meta = dict(system='smectite', n_water=nw, z_surface=float(z_surface), clay_types=list(range(1, ntp + 1)), solid_types=list(range(1, ntp + 1)),
                type_hw=T['hw'], type_ow=T['ow'], types=NAMES, nsub=a.nsub, nslider=a.nslider, **info)
    # origin of the box: the particle in the middle
    c = x[pm, :2].mean(0); S.shift = np.array([Lx / 2 - c[0], Ly / 2 - c[1], 0.0])
    return S, Lx, Ly, st, meta, 2, 7


def mixed_rest(S, T, QT, n_mg, na_x, top_centres, top_z, z_basal, centre, Lx, Ly, ntp, info, n_bottom):
    """'mixed': the Na+ of the top face of the clay, the silica cap over the middle of the box, water, and the force field"""
    pick = rng.choice(len(top_centres), n_mg - n_mg // 2, replace=False)
    na_x.append(np.column_stack([top_centres[pick], np.full(len(pick), top_z)]))
    NA = np.vstack(na_x); S.add(np.full(len(NA), T['Na']), np.full(len(NA), QT[T['Na']]), NA, 6)
    Tg = dict(si=T['si_g'], ob=T['ob_g'], oh=T['oh_g'], ho=T['ho_g'])
    t2, q2, X2, mol2, bonds2, angles2, info_c, rb = silica_cap(Tg)
    gap = a.gap_wet if a.water else a.gap_dry
    z_cap = (z_basal + gap) if a.water else (top_z + gap)                   # dry: above the Na+ that lie on the clay
    X2 = X2 + [centre[0], centre[1], z_cap]
    S.add(t2, q2, X2, mol2, [(3, b[1], b[2]) for b in bonds2], [(8, g[1], g[2], g[3]) for g in angles2])
    nw = water(S, Lx, Ly, z_basal + 0.5, X2[:, 2].max() + 5.0, T['hw'], T['ow'], 2, 7) if a.water else 0
    # ---- force field: ClayFF terms between all pairs but those inside the glass, which are BKS
    lj = {}
    for l in open(a.particle_settings):
        m = re.match(r'^pair_coeff\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)', l)
        if m: assert m.group(1) == m.group(2), 'particle settings: only pair_coeff i i lines are understood'; lj[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
    assert set(lj) == set(range(1, ntp + 1)), 'particle settings: a pair_coeff i i line for every type is needed'
    lj[T['hw']] = (0.0, 0.0); lj[T['ow']] = (0.1554, 3.1655413252962536)
    lj[Tg['si']] = (1.8405e-6, 3.302); lj[Tg['ob']] = lj[Tg['oh']] = (0.1554, 3.1655413252962536); lj[Tg['ho']] = (0.0, 0.0)
    G = set(Tg.values()); nt = len(NAMES)
    st = ['# generated by build_contact.py --system mixed: silica glass (BKS + 30-6 term, silanols) on smectite (ClayFF + edge terms of soapff-gui),',
          '# flexible SPC water; glass - clay / Na+ / water: Coulomb and the Lennard-Jones terms of ClayFF (glass: st, ob, oh, ho), arithmetic mixing',
          'pair_style hybrid/overlay buck/coul/long 10.0 lj/cut/coul/long 10.0 mie/cut 3.5 lj/cut 10.0'] + bks_lines(Tg['si'], Tg['ob'], Tg['oh'])
    for i in range(1, nt + 1):
        for j in range(i, nt + 1):
            if i in G and j in G:
                if Tg['ho'] in (i, j): st.append(f'pair_coeff {i} {j} lj/cut/coul/long 0.0 0.0  # {NAMES[i - 1]} - {NAMES[j - 1]}: Coulomb only')
                continue
            e = math.sqrt(lj[i][0] * lj[j][0]); sg = 0.5 * (lj[i][1] + lj[j][1]) if e > 0 else 0.0
            st.append(f'pair_coeff {i} {j} lj/cut/coul/long {e:.6e} {sg:.6f}  # {NAMES[i - 1]} - {NAMES[j - 1]}')
    st += [l.strip() for l in open(a.particle_settings) if re.match(r'^(bond_coeff|angle_coeff)\s', l)]
    st += ['bond_coeff 2 554.1349 1.0  # O-H (water)', 'angle_coeff 7 45.7696 109.47  # HOH (water)',
           'bond_coeff 3 553.935 1.0  # O-H (silanol of the glass; ClayFF edge)', 'angle_coeff 8 30.0191 109.47  # Si-O-H (silanol of the glass; ClayFF edge)']
    tt, qq, X, mol = S.arrays()
    info.update(n_na=int(len(NA)), n_na_bottom=int(n_bottom), n_na_top=int(len(pick)))
    info.pop('d_contact', None)
    meta = dict(system='mixed', n_water=nw, z_surface=float(X[mol == 3, 2].max()), clay_types=list(range(1, ntp + 1)),
                solid_types=list(range(1, ntp + 1)) + sorted(G), type_hw=T['hw'], type_ow=T['ow'], types=NAMES, nsub=a.nsub, slider=info_c, R=a.R, h=a.h,
                base_radius=rb, gap=gap, silanol_angle_type=8, **info)
    S.shift = np.array([Lx / 2 - centre[0], Ly / 2 - centre[1], 0.0])
    return S, Lx, Ly, st, meta, 3, 8


S, Lx, Ly, settings, meta, nbt, nat = build_silica() if a.system == 'silica' else build_smectite()
t, q, X, mol = S.arrays()
if hasattr(S, 'shift'): X = X + S.shift
IM = np.floor(X[:, :2] / [Lx, Ly]).astype(int); X[:, :2] -= IM * [Lx, Ly]          # wrapped, with the image flags (bonded atoms stay consistent)
zlo = X[:, 2].min() - 5.0; X[:, 2] -= zlo
zhi = X[:, 2].max() + 15.0          # in.contact adds the empty space of the slab correction (kspace_modify slab)
assert abs(q.sum()) < 1e-6 * len(q) + 1e-4, f'net charge {q.sum()}'
cnt = {int(m): int((mol == m).sum()) for m in range(1, 7)}
mass = np.array(MASS)[t - 1]
meta.update(n_atoms=int(len(t)), box=[float(Lx), float(Ly), float(zhi)], net_charge=float(q.sum()), mol_counts=cnt, n_rigid=cnt[5],
            mass_rigid=float(mass[mol == 5].sum()), mass_slider=float(mass[(mol == 4) | (mol == 5)].sum()), water=int(a.water),
            z_slider_top=float(X[(mol == 4) | (mol == 5), 2].max()), z_surface=float(meta['z_surface'] - zlo), n_bond_types=nbt, n_angle_types=nat)
with open(a.out + '.data', 'w') as f:
    f.write(f'nano-contact {a.system}, water {a.water} (build_contact.py --seed {a.seed})\n\n{len(t)} atoms\n{len(MASS)} atom types\n{len(S.bonds)} bonds\n{nbt} bond types\n'
            f'{len(S.angles)} angles\n{nat} angle types\n\n0.0 {Lx:.6f} xlo xhi\n0.0 {Ly:.6f} ylo yhi\n0.0 {zhi:.6f} zlo zhi\n\nMasses\n\n')
    f.write(''.join(f'{i + 1} {m:.5f}  # {n}\n' for i, (m, n) in enumerate(zip(MASS, NAMES))))
    f.write('\nAtoms  # full\n\n' + ''.join(f'{i + 1} {mol[i]} {t[i]} {q[i]:.8f} {X[i, 0]:.5f} {X[i, 1]:.5f} {X[i, 2]:.5f} {IM[i, 0]} {IM[i, 1]} 0\n' for i in range(len(t))))
    f.write('\nBonds\n\n' + ''.join(f'{i + 1} {b[0]} {b[1]} {b[2]}\n' for i, b in enumerate(S.bonds)))
    f.write('\nAngles\n\n' + ''.join(f'{i + 1} {g[0]} {g[1]} {g[2]} {g[3]}\n' for i, g in enumerate(S.angles)))
open(a.out + '.settings', 'w').write('\n'.join(settings) + '\n')
json.dump(meta, open(a.out + '.json', 'w'), indent=1)
print(f'{a.out}.data: {len(t)} atoms, box {Lx:.2f} x {Ly:.2f} x {zhi:.2f} A, net charge {q.sum():+.1e}, held {cnt[1]}, thermostat {cnt[2]}, free substrate {cnt[3]}, '
      f'free slider {cnt[4]}, rigid {cnt[5]}, Na {cnt[6]}, water {meta["n_water"]} molecules')
print(json.dumps({k: v for k, v in meta.items() if k not in ('types', 'clay_types', 'solid_types', 'mol_counts')})[:1500])
