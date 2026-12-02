#!/usr/bin/env python3
"""Two Na-montmorillonite edge particles (Underwood & Bourg 2020; the particle of the nanogouge runs) face to face at the layer spacing --d001,
with water in the interlayer (--nw layers) and a bulk water reservoir all around: the interlayer exchanges water with the reservoir through
the edges.  In LAMMPS (in.hyd) a load pushes the two particles together (effective normal stress sigma'), the reservoir is held at the fluid
pressure Pf by the barostat, and the interlayer water and d001 are followed at each temperature.

  python3 build_hyd.py --particle-data system.data --particle-settings system.settings -o hyd
writes hyd.data, hyd.settings, hyd.json (atom types of the particle as in the file, then hw, ow; the area of the particle for the load)
Na: the 24 Na of the particle sit on one side of it; the upper particle's Na are put in the interlayer (24 = the charge of a half layer on each
side), half of the lower particle's Na on its lower face and half on the upper face of the upper particle.
"""
import argparse, json, re
import numpy as np
from scipy.spatial import cKDTree, ConvexHull, Delaunay

p = argparse.ArgumentParser()
p.add_argument('--particle-data', required=True)
p.add_argument('--particle-settings', required=True)
p.add_argument('--d001', type=float, default=15.5, help='A: initial layer spacing (Na: 1W ~12.4, 2W ~15.5, 3W ~18.7)')
p.add_argument('--nw', type=int, default=2, help='water layers put in the interlayer (1, 2 or 3)')
p.add_argument('--wpuc', type=float, default=None, help='H2O per unit cell O20(OH)4 (46.5 A2) in the interlayer (default 1W 3.5, 2W 6.7, 3W 14.8)')
p.add_argument('--margin', type=float, default=9.0, help='A of water between the particles and the box faces (x, y, z)')
p.add_argument('--water-mind', type=float, default=2.6, help='A: water O to clay atom, at least')
p.add_argument('--seed', type=int, default=1)
p.add_argument('-o', '--out', default='hyd')
a = p.parse_args()
rng = np.random.default_rng(a.seed)

# ---------------------------------------------------------------- particle
sec = None; masses = {}; atoms = []; bonds = []; angles = []
for l in open(a.particle_data):
    s = l.strip()
    if not s: continue
    if s.startswith('Masses'): sec = 'm'; continue
    if s.startswith('Atoms'): sec = 'a'; continue
    if s.startswith('Bonds'): sec = 'b'; continue
    if s.startswith('Angles'): sec = 'g'; continue
    if s.startswith('Velocities'): sec = None; continue
    pp = s.split()
    if sec == 'm': masses[int(pp[0])] = (float(pp[1]), s.split('#')[1].strip() if '#' in s else '')
    elif sec == 'a' and len(pp) >= 7: atoms.append((int(pp[0]), int(pp[2]), float(pp[3]), float(pp[4]), float(pp[5]), float(pp[6])))
    elif sec == 'b' and len(pp) >= 4: bonds.append(tuple(int(v) for v in pp[:4]))
    elif sec == 'g' and len(pp) >= 5: angles.append(tuple(int(v) for v in pp[:5]))
atoms.sort()
ptype = np.array([x[1] for x in atoms]); pq = np.array([x[2] for x in atoms]); pos = np.array([[x[3], x[4], x[5]] for x in atoms])
natp = len(atoms); ntp = max(masses); n_bt = max(b[1] for b in bonds); n_at = max(g[1] for g in angles)
T_NA = [t for t in masses if masses[t][1] == 'Na'][0]
isna = ptype == T_NA; layer = ~isna
pos = pos - pos[layer].mean(0)
w, v = np.linalg.eigh(np.cov(pos[layer].T)); pos = pos @ v[:, ::-1]          # x, y in the layer, z its normal
if pos[isna, 2].mean() > 0: pos = pos * np.array([1, -1, -1])                 # Na below the layer (180 deg about x)
zl = pos[layer, 2]; thick = zl.max() - zl.min()
hull = ConvexHull(pos[layer, :2]); area = hull.volume                          # A^2, the footprint of the particle
mass_layer = sum(masses[t][0] for t in ptype[layer])
print(f'particle: {natp} atoms ({isna.sum()} Na, type {T_NA}), layer thickness {thick:.2f} A (O to O), footprint {area:.0f} A2 '
      f'(= {area / 46.5:.1f} unit cells), Na {pos[isna, 2].mean():.2f} A below the centre')

# ---------------------------------------------------------------- two particles: lower (mol 1) at -d/2, upper (mol 2) at +d/2
d = a.d001
P1 = pos + [0, 0, -d / 2]; P2 = pos + [0, 0, d / 2]
na1 = np.where(isna)[0]
# half of the lower particle's Na: to the upper face of the upper particle (mirror of their place below the lower one)
move = na1[np.argsort(P1[na1, 0] + 0.37 * P1[na1, 1])][::2]
zs_low = P1[na1, 2].mean(); depth = (P1[layer, 2].min()) - zs_low                # Na below the lower surface O plane
P1[move, 2] = P2[layer, 2].max() + depth
clay = np.vstack([P1, P2]); ctype = np.r_[ptype, ptype]; cq = np.r_[pq, pq]; cmol = np.r_[np.ones(natp, int), 2 * np.ones(natp, int)]
lo = clay.min(0) - a.margin; hi = clay.max(0) + a.margin
L = hi - lo; clay = clay - lo; cen = clay[np.r_[layer, layer]].mean(0)

# ---------------------------------------------------------------- water
M_H, M_O = 1.00794, 15.9994; Q_H, Q_O = 0.41, -0.82; M_W = 2 * M_H + M_O
th = np.deg2rad(109.47)
wat0 = np.array([[0, 0, 0], [np.sin(th / 2), 0, np.cos(th / 2)], [-np.sin(th / 2), 0, np.cos(th / 2)]])
wat0 -= (wat0 * np.array([M_O, M_H, M_H])[:, None]).sum(0) / M_W
tree = cKDTree(clay, boxsize=L)
tri = Delaunay(pos[layer, :2])
z_up = cen[2] + d / 2 - thick / 2; z_dn = cen[2] - d / 2 + thick / 2              # surface O planes facing the interlayer
inside = lambda xy: tri.find_simplex(xy - cen[:2]) >= 0
# bulk: liquid-density grid outside the interlayer prism
ng = np.ceil(L / 3.10).astype(int); g = (np.indices(ng).reshape(3, -1).T + 0.5) * (L / ng)
g = (g + (rng.random(g.shape) - 0.5) * 0.2 * (L / ng)) % L
dd, _ = tree.query(g); g = g[dd > a.water_mind]
g = g[~(inside(g[:, :2]) & (g[:, 2] > z_dn - 0.5) & (g[:, 2] < z_up + 0.5))]
# interlayer: nw planes, the amount per area of --wpuc
wpuc = a.wpuc if a.wpuc is not None else {1: 3.5, 2: 6.7, 3: 14.8}[a.nw]
zmid = 0.5 * (z_up + z_dn); planes = {1: [0.0], 2: [-1.45, 1.45], 3: [-2.9, 0.0, 2.9]}[a.nw]
n_il = int(round(wpuc * area / 46.5)); per = n_il / len(planes); s = np.sqrt(area / per)
gi = []
for k, dz in enumerate(planes):
    x0 = np.arange(cen[0] - 50, cen[0] + 50, s) + (k % 2) * s / 2; y0 = np.arange(cen[1] - 50, cen[1] + 50, s) + (k % 2) * s / 2
    xx, yy = np.meshgrid(x0, y0); q = np.c_[xx.ravel(), yy.ravel(), np.full(xx.size, zmid + dz)]
    q = q[inside(q[:, :2])]
    dq, _ = tree.query(q); gi.append(q[dq > 2.3])
gi = np.vstack(gi)
print(f'interlayer: {len(gi)} water put ({n_il} asked, {wpuc} per unit cell, {len(planes)} planes, spacing {s:.2f} A); bulk {len(g)} water')
W = np.vstack([gi, g]); n_w = len(W)
wxyz = np.empty((n_w, 3, 3))
for i in range(n_w):
    qq = rng.normal(size=4); qq /= np.linalg.norm(qq); w_, x, y, z = qq
    R = np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w_), 2 * (x * z + y * w_)], [2 * (x * y + z * w_), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w_)],
                  [2 * (x * z - y * w_), 2 * (y * z + x * w_), 1 - 2 * (x * x + y * y)]])
    wxyz[i] = wat0 @ R.T + W[i]

# ---------------------------------------------------------------- write
T_HW, T_OW = ntp + 1, ntp + 2; B_W = n_bt + 1; A_W = n_at + 1
nat = 2 * natp + 3 * n_w
with open(f'{a.out}.data', 'w') as f:
    f.write(f'2 Na-montmorillonite edge particles, d001 {d} A, {a.nw}W interlayer ({len(gi)} water), {n_w} flexible SPC water in all (build_hyd.py)\n\n')
    f.write(f'{nat} atoms\n{ntp + 2} atom types\n{2 * len(bonds) + 2 * n_w} bonds\n{n_bt + 1} bond types\n{2 * len(angles) + n_w} angles\n{n_at + 1} angle types\n\n')
    for k, lab in enumerate('xyz'): f.write(f'0.0 {L[k]:.6f} {lab}lo {lab}hi\n')
    f.write('\nMasses\n\n')
    for t in range(1, ntp + 1): f.write(f'{t} {masses[t][0]:.5f}  # {masses[t][1]}\n')
    f.write(f'{T_HW} {M_H}  # hw\n{T_OW} {M_O}  # ow\n\nAtoms # full\n\n')
    for i in range(2 * natp):
        f.write(f'{i + 1} {cmol[i]} {ctype[i]} {cq[i]:.8f} {clay[i, 0]:.5f} {clay[i, 1]:.5f} {clay[i, 2]:.5f} 0 0 0\n')
    base = 2 * natp
    for i in range(n_w):
        for j, (t, q) in enumerate(((T_OW, Q_O), (T_HW, Q_H), (T_HW, Q_H))):
            x = wxyz[i, j] % L
            f.write(f'{base + 3 * i + j + 1} {3 + i} {t} {q:.8f} {x[0]:.5f} {x[1]:.5f} {x[2]:.5f} 0 0 0\n')
    f.write('\nBonds\n\n'); bi = 0
    for k in range(2):
        for b in bonds: bi += 1; f.write(f'{bi} {b[1]} {b[2] + k * natp} {b[3] + k * natp}\n')
    for i in range(n_w):
        o = base + 3 * i + 1
        bi += 1; f.write(f'{bi} {B_W} {o} {o + 1}\n'); bi += 1; f.write(f'{bi} {B_W} {o} {o + 2}\n')
    f.write('\nAngles\n\n'); gi_ = 0
    for k in range(2):
        for g_ in angles: gi_ += 1; f.write(f'{gi_} {g_[1]} {g_[2] + k * natp} {g_[3] + k * natp} {g_[4] + k * natp}\n')
    for i in range(n_w):
        o = base + 3 * i + 1; gi_ += 1; f.write(f'{gi_} {A_W} {o + 1} {o} {o + 2}\n')
coef = [l for l in open(a.particle_settings).read().split('\n') if re.match(r'^(pair_coeff|bond_coeff|angle_coeff)\s', l)]
with open(f'{a.out}.settings', 'w') as f:
    f.write('# Na-montmorillonite edge particle (Underwood & Bourg 2020; ClayFF) + flexible SPC water (ClayFF), as the nanogouge runs (build_gouge.py)\n')
    for l in coef: f.write(l + '\n')
    f.write(f'pair_coeff {T_HW} {T_HW} 0.0 0.0  # hw\npair_coeff {T_OW} {T_OW} 0.1554 3.1655413252962536  # ow\n')
    f.write(f'bond_coeff {B_W} 554.1349 1.0  # O-H (water)\nangle_coeff {A_W} 45.7696 109.47  # HOH (water)\n')
# a cylinder for counting interlayer water: about the clay centre, radius = inscribed radius of the footprint about it - 6 A
hv = pos[layer, :2][hull.vertices]; ed = np.roll(hv, -1, 0) - hv
dist = np.abs(np.cross(ed, -hv)) / np.linalg.norm(ed, axis=1)        # distance from the centre (0, 0) to each hull edge
r_in = float(dist.min()); r_cnt = r_in - 6.0
print(f'counting cylinder: radius {r_cnt:.1f} A (inscribed {r_in:.1f} A), {np.pi * r_cnt ** 2 / 46.5:.1f} unit cells')
json.dump(dict(cx=float(cen[0]), cy=float(cen[1]), cz=float(cen[2]), r_in=r_in, r_cnt=r_cnt, area=float(area), thick=float(thick), d001=d, nw=a.nw, n_il0=int(len(gi)), n_water=int(n_w), atoms=int(nat), box=L.tolist(),
               type_na=int(T_NA), type_hw=int(T_HW), type_ow=int(T_OW), n_clay_types=int(ntp), atoms_per_particle=int(natp),
               n_layer_atoms=int(layer.sum()), mass_layer_amu=float(mass_layer), hull_xy=(pos[layer, :2][hull.vertices]).round(3).tolist()),
          open(f'{a.out}.json', 'w'), indent=1)
print(f'box {L[0]:.1f} x {L[1]:.1f} x {L[2]:.1f} A, {nat} atoms; wrote {a.out}.data/.settings/.json')
