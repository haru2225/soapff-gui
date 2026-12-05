#!/usr/bin/env python3
"""One grain of silica glass for build_gouge.py --grain-data: a mixed gouge of smectite particles and grains of amorphous silica.

The grain: a sphere of radius --R (A) cut from a BKS silica glass (contact/in.glass -> glass.data).  Every Si inside the sphere is kept
with all its O; an O left with one Si becomes a silanol (O-H 1.0 A, Si-O-H 109.47 deg, the H turned outward); Si(OH)3, Si(OH)4 and
under-coordinated Si of the surface are taken off (as contact/build_contact.py does for its cap and slab).
Types: those of the clay particle (--like, kept as they are) and four more for the glass: si_g (+2.4), ob_g (-1.2), oh_g (silanol O,
-1.025), ho_g (+0.425), so that Si(+2.4) + 4 x (-0.6) is neutral; the charge of the few mis-coordinated atoms of a glass is spread over
the bridging O.  Bonds: the silanol O-H (one bond type after the particle's); angles: Si-O-H (one angle type after the particle's).
The force field (BKS inside the glass, ClayFF terms between glass and everything else) is written by build_gouge.py.
The glass box must be wider than 2 R + 4 A each way; --rep nx ny nz repeats the (periodic) glass first when it is not: the grain then
holds two copies of some of the glass, so a glass large enough is the better way (in.glass -var lx 46 -var ly 46 -var lz 46 for R = 20).
  python3 silica_grain.py --glass glass.data --like ../montmorillonite_edge/out_clay_montmorillonite/system.data --R 20 -o silica_grain.data
numpy and scipy.
"""
import argparse, math
import numpy as np
from scipy.spatial import cKDTree

ap = argparse.ArgumentParser()
ap.add_argument('--glass', required=True, help='BKS glass (types 1 Si, 2 O), periodic')
ap.add_argument('--like', required=True, help='data file of the clay particle: its types (Masses) are kept')
ap.add_argument('--R', type=float, default=20.0, help='radius of the grain, A')
ap.add_argument('--rep', type=int, nargs=3, default=[1, 1, 1], help='repeat the glass nx ny nz times first')
ap.add_argument('--seed', type=int, default=1, help='where in the glass the grain is cut')
ap.add_argument('-o', '--out', default='silica_grain.data')
a = ap.parse_args()
rng = np.random.default_rng(a.seed)
M_SI, M_O, M_H = 28.0855, 15.9994, 1.00794

# ---------------------------------------------------------------- types of the clay particle
mass_t, name_t, sec, nbt, nat = {}, {}, None, 0, 0
for l in open(a.like):
    s = l.strip()
    if not s: continue
    p = s.split()
    if p[0] in ('Masses', 'Atoms', 'Bonds', 'Angles', 'Velocities'): sec = p[0]; continue
    if sec == 'Masses': mass_t[int(p[0])] = float(p[1]); name_t[int(p[0])] = s.split('#')[1].strip() if '#' in s else p[0]
    elif sec == 'Bonds' and len(p) >= 4: nbt = max(nbt, int(p[1]))
    elif sec == 'Angles' and len(p) >= 5: nat = max(nat, int(p[1]))
ntp = max(mass_t)
T = dict(si=ntp + 1, ob=ntp + 2, oh=ntp + 3, ho=ntp + 4); B_OH, A_SIOH = nbt + 1, nat + 1

# ---------------------------------------------------------------- the glass
box, atoms, sec = {}, [], None
for l in open(a.glass):
    p = l.split()
    if not p: continue
    if len(p) >= 4 and p[2] in ('xlo', 'ylo', 'zlo'): box[p[2][0]] = (float(p[0]), float(p[1])); continue
    if p[0] in ('Masses', 'Atoms', 'Bonds', 'Angles', 'Velocities'): sec = p[0]; continue
    if sec == 'Atoms' and len(p) >= 7: atoms.append((int(p[2]), float(p[4]), float(p[5]), float(p[6])))
G = np.array(atoms); L = np.array([box[c][1] - box[c][0] for c in 'xyz']); lo = np.array([box[c][0] for c in 'xyz'])
x = np.mod(G[:, 1:4] - lo, L); x[x >= L] = 0.0; gt = G[:, 0].astype(int)
if a.rep != [1, 1, 1]:
    sh = np.array([(i, j, k) for i in range(a.rep[0]) for j in range(a.rep[1]) for k in range(a.rep[2])], float) * L
    x = (x[None] + sh[:, None]).reshape(-1, 3); gt = np.tile(gt, len(sh)); L = L * a.rep
    print(f'the glass repeated {a.rep[0]} x {a.rep[1]} x {a.rep[2]}: the grain holds copies of the same glass where it is wider than one box')
assert (L > 2 * a.R + 4).all(), f'glass box {L.round(1)} A too small for a grain of radius {a.R} A (needs 2 R + 4 A each way; --rep, or a larger glass)'
x = np.mod(x + rng.random(3) * L, L); x[x >= L] = 0.0                 # the sphere at a random place of the glass
C = L / 2
xsi, xo = x[gt == 1], x[gt == 2]
nb = cKDTree(xo, boxsize=L).query_ball_point(xsi, r=2.0)
ps = np.repeat(np.arange(len(xsi)), [len(v) for v in nb]); po = np.concatenate([np.asarray(v, int) for v in nb])
n_o = np.bincount(ps, minlength=len(xsi))
keep = np.linalg.norm(xsi - C, axis=1) < a.R
while True:
    k = keep[ps]; cnt = np.bincount(po[k], minlength=len(xo))
    br = np.bincount(ps, weights=k & (cnt[po] >= 2), minlength=len(xsi)); sil = np.bincount(ps, weights=k & (cnt[po] == 1), minlength=len(xsi))
    bad = keep & ((br < 2) | ((n_o < 4) & (sil > 0)))                 # Si(OH)3, Si(OH)4, under-coordinated Si at the surface: off
    if not bad.any(): break
    keep &= ~bad
isi = np.where(keep)[0]; io = np.where(cnt > 0)[0]; silanol = cnt[io] == 1
Xsi = xsi[isi]; Xo = xo[io]; Xo = Xo - L * np.round((Xo - C) / L)       # the O next to the sphere, whole
heavy = np.vstack([Xsi, Xo]); th = cKDTree(heavy)
ks = np.where(silanol)[0]
simap = -np.ones(len(xsi), int); simap[isi] = np.arange(len(isi)); omap = -np.ones(len(xo), int); omap[io] = np.arange(len(io))
k = keep[ps] & (cnt[po] == 1); si_of = np.zeros(len(io), int); si_of[omap[po[k]]] = simap[ps[k]]
O = Xo[ks]; Sx = Xsi[si_of[ks]]
v = O - Sx; v /= np.linalg.norm(v, axis=1)[:, None]
out = O - C; out /= np.linalg.norm(out, axis=1)[:, None]
w0 = out - (out * v).sum(1)[:, None] * v; small = np.linalg.norm(w0, axis=1) < 1e-6; w0[small] = np.cross(v[small], [1.0, 0.0, 0.0])
w0 /= np.linalg.norm(w0, axis=1)[:, None]; w1 = np.cross(v, w0)
ang = math.radians(180 - 109.47); phis = np.linspace(0, 2 * math.pi, 36, endpoint=False)
rel = math.cos(ang) * v[:, None, :] + math.sin(ang) * (np.cos(phis)[None, :, None] * w0[:, None, :] + np.sin(phis)[None, :, None] * w1[:, None, :])
cand = O[:, None, :] + rel; cw = cand.reshape(-1, 3)
d, idx = th.query(cw, k=2); own = np.repeat(len(Xsi) + ks, len(phis))
dh = np.where(idx[:, 0] == own, d[:, 1], d[:, 0]).reshape(len(ks), -1); bonus = 0.3 * (rel * out[:, None, :]).sum(2)
H = cand[np.arange(len(ks)), np.argmax(dh + bonus, axis=1)]
for sweep in range(3):                                                    # then away from the other H too
    d2, i2 = cKDTree(H).query(cw, k=2); me = np.repeat(np.arange(len(ks)), len(phis))
    dhh = np.where(i2[:, 0] == me, d2[:, 1], d2[:, 0]).reshape(len(ks), -1)
    H = cand[np.arange(len(ks)), np.argmax(np.minimum(dh, dhh) + bonus, axis=1)]
nsi, no, nh = len(Xsi), len(Xo), len(ks)
t = np.concatenate([np.full(nsi, T['si']), np.where(silanol, T['oh'], T['ob']), np.full(nh, T['ho'])])
q = np.concatenate([np.full(nsi, 2.4), np.where(silanol, -1.025, -1.2), np.full(nh, 0.425)])
res = q.sum(); q[nsi:nsi + no][~silanol] -= res / (~silanol).sum()
X = np.vstack([Xsi, Xo, H]); m = np.concatenate([np.full(nsi, M_SI), np.full(no, M_O), np.full(nh, M_H)])
X = X - (X * m[:, None]).sum(0) / m.sum()
bonds = [(B_OH, nsi + k_ + 1, nsi + no + i + 1) for i, k_ in enumerate(ks)]
angles = [(A_SIOH, si_of[k_] + 1, nsi + k_ + 1, nsi + no + i + 1) for i, k_ in enumerate(ks)]
rmax = np.linalg.norm(X, axis=1).max(); area = 4 * math.pi * a.R ** 2 / 100
cn = dict(zip(*np.unique(n_o[isi], return_counts=True)))
print(f'grain: {len(t)} atoms ({nsi} Si, {no - nh} bridging O, {nh} silanols = {nh / area:.1f} per nm2), mass {m.sum():.0f} amu, radius {a.R} A (farthest atom {rmax:.1f} A), '
      f'net charge {q.sum():+.1e} (spread {res:+.2f} e), Si coordination {({int(k_): int(v_) for k_, v_ in cn.items()})}, closest H-H {cKDTree(H).query(H, k=2)[0][:, 1].min():.2f} A')
with open(a.out, 'w') as f:
    f.write(f'grain of silica glass, radius {a.R} A, {nsi} SiO2 units with {nh} silanols (silica_grain.py --seed {a.seed}; BKS charges)\n\n')
    f.write(f'{len(t)} atoms\n{ntp + 4} atom types\n{len(bonds)} bonds\n{B_OH} bond types\n{len(angles)} angles\n{A_SIOH} angle types\n\n')
    for c in 'xyz': f.write(f'{-rmax - 5:.4f} {rmax + 5:.4f} {c}lo {c}hi\n')
    f.write('\nMasses\n\n' + ''.join(f'{i} {mass_t[i]:.5f}  # {name_t[i]}\n' for i in range(1, ntp + 1)))
    f.write(f'{T["si"]} {M_SI}  # si_g\n{T["ob"]} {M_O}  # ob_g\n{T["oh"]} {M_O}  # oh_g\n{T["ho"]} {M_H}  # ho_g\n')
    f.write('\nAtoms  # full\n\n' + ''.join(f'{i + 1} 1 {t[i]} {q[i]:.8f} {X[i, 0]:.5f} {X[i, 1]:.5f} {X[i, 2]:.5f}\n' for i in range(len(t))))
    f.write('\nBonds\n\n' + ''.join(f'{i + 1} {b[0]} {b[1]} {b[2]}\n' for i, b in enumerate(bonds)))
    f.write('\nAngles\n\n' + ''.join(f'{i + 1} {g[0]} {g[1]} {g[2]} {g[3]}\n' for i, g in enumerate(angles)))
print(f'wrote {a.out}')
