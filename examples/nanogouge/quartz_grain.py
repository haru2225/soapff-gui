#!/usr/bin/env python3
"""One hydroxylated alpha-quartz grain in the ClayFF types of the montmorillonite edge particle, for build_gouge.py --particle-data:
a quartz gouge made and sheared exactly as the clay gouge (same atom types, force field, water, in.all, in.06_shs), to compare their healing.

The grain: alpha-quartz (Levien et al. 1980: a 4.9134, c 5.4052 A), cut by a convex polyhedron of --planes random planes at distances
R (0.9-1.1) from the centre (an angular, roughly equant grain), R set so that its mass is --mass (default: that of the clay particle).
Si with fewer than two bridging O (Q0, Q1) are taken off until there are none; then every O with one Si is a silanol: O of the clay edge
silanol (type oed, -0.95) + H (ho, 0.425) at 1.0 A, Si-O-H 109.47 deg, turned away from the grain; every O with two Si is ob (-1.05);
Si is st (2.1).  So the grain is neutral (each Si 4 O).  Bonds: O-H (bond type 1); angles: Si-O-H (the clay's "MOH-Si-surface", type 5).
ClayFF holds the quartz by its non-bonded terms only (Cygan et al. 2004).
  python3 quartz_grain.py --like ../montmorillonite_edge/out_clay_montmorillonite/system.data -o quartz_grain.data
  then: python3 build_gouge.py --particle-data quartz_grain.data --particle-settings ../montmorillonite_edge/out_clay_montmorillonite/system.settings ...
numpy only.
"""
import argparse, math
import numpy as np

ap = argparse.ArgumentParser()
ap.add_argument('--like', required=True, help='data file of the clay particle: its types (Masses) are kept, and its mass is the default --mass')
ap.add_argument('--mass', type=float, default=0.0, help='amu of the grain (default: that of the --like particle)')
ap.add_argument('--planes', type=int, default=20, help='planes of the polyhedron')
ap.add_argument('--seed', type=int, default=3)
ap.add_argument('-o', '--out', default='quartz_grain.data')
a = ap.parse_args()
rng = np.random.default_rng(a.seed)

# ---------------------------------------------------------------- types of the clay particle
L = open(a.like).read().split('\n')
mass_t, name_t, sec, like_mass = {}, {}, None, 0.0
for l in L:
    s = l.strip()
    if not s: continue
    if s.split()[0] in ('Masses', 'Atoms', 'Bonds', 'Angles', 'Velocities'): sec = s.split()[0]; continue
    p = s.split()
    if sec == 'Masses': mass_t[int(p[0])] = float(p[1]); name_t[int(p[0])] = s.split('#')[1].strip()
    elif sec == 'Atoms' and len(p) >= 7: like_mass += mass_t[int(p[2])]
ntypes = max(mass_t)
T = {n: t for t, n in name_t.items()}
T_SI, T_OB, T_OH, T_H = T['st'], T['ob'], T['oed'], T['ho']
Q = {T_SI: 2.1, T_OB: -1.05, T_OH: -0.95, T_H: 0.425}
B_OH, A_SIOH = 1, 5
target = a.mass if a.mass > 0 else like_mass

# ---------------------------------------------------------------- alpha-quartz (space group P3_2 21), found from the ops so that every Si has 4 O at 1.6 A
A, C = 4.9134, 5.4052
H = np.array([[A, 0, 0], [-A / 2, A * math.sqrt(3) / 2, 0], [0, 0, C]])
OPS = [lambda x, y, z: (x, y, z), lambda x, y, z: (-y, x - y, z + 2 / 3), lambda x, y, z: (-x + y, -x, z + 1 / 3),
       lambda x, y, z: (y, x, -z), lambda x, y, z: (x - y, -y, -z + 1 / 3), lambda x, y, z: (-x, -x + y, -z + 2 / 3)]


def orbit(p):
    out = []
    for op in OPS:
        f = np.mod(np.array(op(*p)), 1.0)
        if not any(np.allclose(np.mod(f - g + 0.5, 1) - 0.5, 0, atol=1e-4) for g in out): out.append(f)
    return out


# Levien et al. (1980) Si (0.4697, 0, 0), O (0.4135, 0.2669, 0.1191) in the origin of these ops: Si z + 2/3, O z - 1/3
si_f, o_f = np.array(orbit((0.4697, 0.0, 2 / 3))), np.array(orbit((0.4135, 0.2669, 0.1191 - 1 / 3)))
dso = max(np.sort(np.linalg.norm((np.mod(o_f - s + 0.5, 1) - 0.5) @ H, axis=1))[3] for s in si_f)
assert len(si_f) == 3 and len(o_f) == 6 and dso < 1.65, 'not alpha-quartz'
print(f'alpha-quartz cell: 3 Si, 6 O, Si-O {dso:.3f} A')

n = 12
grid = np.array([(i, j, k) for i in range(-n, n) for j in range(-n, n) for k in range(-n, n)], float)
SI = ((grid[:, None, :] + si_f[None]) @ H).reshape(-1, 3)
OX = ((grid[:, None, :] + o_f[None]) @ H).reshape(-1, 3)
shift = SI.mean(0); SI -= shift; OX -= shift
SI = SI[np.linalg.norm(SI, axis=1) < 45.0]          # well inside the block: every Si has its 4 O
try:
    from scipy.spatial import cKDTree
    NB = np.array(cKDTree(OX).query(SI, k=4)[1])
except Exception:
    NB = np.array([np.argsort(np.linalg.norm(OX - s, axis=1))[:4] for s in SI])
assert np.linalg.norm(OX[NB] - SI[:, None, :], axis=2).max() < 1.7

# plane normals spread over the sphere (Fibonacci points turned at random, each tilted by up to ~15 deg): an equant, angular grain
k_ = np.arange(a.planes) + 0.5; th_ = np.arccos(1 - 2 * k_ / a.planes); ph_ = math.pi * (1 + 5 ** 0.5) * k_
normals = np.stack([np.sin(th_) * np.cos(ph_), np.sin(th_) * np.sin(ph_), np.cos(th_)], 1) + 0.25 * rng.normal(size=(a.planes, 3))
normals /= np.linalg.norm(normals, axis=1)[:, None]
qr_ = np.linalg.qr(rng.normal(size=(3, 3)))[0]; normals = normals @ qr_
fac = 0.90 + 0.20 * rng.random(a.planes)


def grain(R):
    keep = np.all(SI @ normals.T <= R * fac, axis=1) & (np.linalg.norm(SI, axis=1) < 1.3 * R)
    while True:
        o_cnt = np.bincount(NB[keep].ravel(), minlength=len(OX))
        bridging = (o_cnt[NB] == 2).sum(1)
        bad = keep & (bridging < 2)
        if not bad.any(): return keep, o_cnt
        keep &= ~bad


def mass_of(keep, o_cnt):
    return keep.sum() * 28.0855 + (o_cnt > 0).sum() * 15.9994 + (o_cnt == 1).sum() * 1.00794


lo, hi = 8.0, 40.0
for _ in range(40):
    R = 0.5 * (lo + hi); keep, o_cnt = grain(R)
    if mass_of(keep, o_cnt) < target: lo = R
    else: hi = R
keep, o_cnt = grain(R)
isi = np.where(keep)[0]; io = np.where(o_cnt > 0)[0]
xsi, xo = SI[isi], OX[io]
silanol = o_cnt[io] == 1
cen = np.vstack([xsi, xo]).mean(0)

# H of each silanol: O-H 1.0 A, Si-O-H 109.47 deg, the azimuth (36 tried) farthest from every other atom; two sweeps over all H
allx = np.vstack([xsi, xo])
ks = np.where(silanol)[0]
frames = []
for k in ks:
    o = xo[k]; s = xsi[np.argmin(np.linalg.norm(xsi - o, axis=1))]
    v = (o - s) / np.linalg.norm(o - s)
    out = o - cen; w0 = out - (out @ v) * v
    if np.linalg.norm(w0) < 1e-6: w0 = np.cross(v, [1.0, 0.0, 0.0])
    w0 = w0 / np.linalg.norm(w0); w1 = np.cross(v, w0)
    frames.append((o, v, w0, w1))
ang = math.radians(180 - 109.47)
phis = np.linspace(0, 2 * math.pi, 36, endpoint=False)
cand = np.array([[o + math.cos(ang) * v + math.sin(ang) * (math.cos(f) * w0 + math.sin(f) * w1) for f in phis] for o, v, w0, w1 in frames])
hs = cand[:, 0].copy()                                             # start: all outward
own = len(xsi) + ks                                                # index of the own O in allx
for sweep in range(3):
    for i in range(len(ks)):
        d_x = np.linalg.norm(cand[i][:, None, :] - allx[None], axis=2); d_x[:, own[i]] = 9.9
        oth = np.delete(hs, i, axis=0)
        d_h = np.linalg.norm(cand[i][:, None, :] - oth[None], axis=2)
        score = np.minimum(d_x.min(1), d_h.min(1)) - 0.02 * np.arange(len(phis)) / len(phis)   # outward wins a tie
        hs[i] = cand[i][np.argmax(score)]

# ---------------------------------------------------------------- write (atoms: Si, O, H; mol 1)
types = [T_SI] * len(xsi) + [T_OH if s else T_OB for s in silanol] + [T_H] * len(hs)
xyz = np.vstack([xsi, xo, hs]); xyz -= xyz.mean(0)
q = np.array([Q[t] for t in types])
nsi, no = len(xsi), len(xo)
o_ids = nsi + 1 + np.where(silanol)[0]; h_ids = nsi + no + 1 + np.arange(len(hs))
bonds = [(B_OH, oi, hi) for oi, hi in zip(o_ids, h_ids)]
angles = []
for k, (oi, hi) in enumerate(zip(o_ids, h_ids)):
    o = xyz[oi - 1]; s = np.argmin(np.linalg.norm(xyz[:nsi] - o, axis=1)) + 1
    angles.append((A_SIOH, s, oi, hi))
Lb = np.ptp(xyz, axis=0).max() + 20
with open(a.out, 'w') as f:
    f.write(f'alpha-quartz grain, hydroxylated, ClayFF types of {a.like} (quartz_grain.py --seed {a.seed} --planes {a.planes})\n\n')
    f.write(f'{len(xyz)} atoms\n{ntypes} atom types\n{len(bonds)} bonds\n{max(1, B_OH)} bond types\n{len(angles)} angles\n6 angle types\n\n')
    for ax in 'xyz': f.write(f'{-Lb / 2:.5f} {Lb / 2:.5f} {ax}lo {ax}hi\n')
    f.write('\nMasses\n\n' + ''.join(f'{t} {mass_t[t]:.5f}  # {name_t[t]}\n' for t in sorted(mass_t)))
    f.write('\nAtoms  # full\n\n' + ''.join(f'{i + 1} 1 {t} {qq:.8f} {x[0]:.5f} {x[1]:.5f} {x[2]:.5f} 0 0 0\n' for i, (t, qq, x) in enumerate(zip(types, q, xyz))))
    f.write('\nBonds\n\n' + ''.join(f'{i + 1} {b[0]} {b[1]} {b[2]}\n' for i, b in enumerate(bonds)))
    f.write('\nAngles\n\n' + ''.join(f'{i + 1} {g[0]} {g[1]} {g[2]} {g[3]}\n' for i, g in enumerate(angles)))
nq = np.zeros(5, int)
for i in range(nsi):
    nb = np.where(np.linalg.norm(xo - xsi[i], axis=1) < 1.8)[0]; nq[(~silanol[nb]).sum()] += 1
mass = sum(mass_t[t] for t in types); ext = np.ptp(xyz @ np.linalg.eigh(np.cov(xyz.T))[1], axis=0)
print(f'{a.out}: {len(xyz)} atoms ({nsi} Si, {no - silanol.sum()} ob, {silanol.sum()} OH), mass {mass:.0f} amu (target {target:.0f}), '
      f'net charge {q.sum():+.2e}, R {R:.1f} A, extent {ext[0]:.1f} x {ext[1]:.1f} x {ext[2]:.1f} A, '
      f'OH {silanol.sum() / (4 * math.pi * (0.5 * ext.mean()) ** 2) * 100:.1f} /nm2 (sphere estimate), Q4..Q2 {nq[4]} {nq[3]} {nq[2]}, '
      f'closest atom to an H (not its O) {min(np.sort(np.linalg.norm(xyz - xyz[hi - 1], axis=1))[2] for hi in h_ids):.2f} A')
