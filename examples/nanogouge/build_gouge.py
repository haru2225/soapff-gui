#!/usr/bin/env python3
"""Build a disordered assemblage of N edge-bearing Na-montmorillonite nanoparticles in water (LAMMPS data file).

After Underwood & Bourg, J. Phys. Chem. C 124, 3702 (2020): particles are added one by one with a random position and
orientation (no overlap) in a periodic box, NCONF independent configurations are generated, and the most randomly oriented
one (lowest order parameter S) is kept; it is then solvated at a water-to-clay mass ratio m_w/m_c (paper: about 3).

The particle is the one soapff-gui writes for the optional library "Montmorillonite edge"
(../montmorillonite_edge/out_clay_montmorillonite/system.data); its ClayFF/Lammers edge force field is copied as it is.
Water is the flexible SPC water of ClayFF (Cygan et al. 2004). Needs numpy (and scipy.spatial when it is there; without it, or with a
broken scipy, a cell list in numpy does the same, a little slower).

    python build_gouge.py -n 12 --mwmc 3.0 --nconf 300 --seed 1 -o gouge_N12

A mixed gouge: --grain-data <a grain of silica_grain.py> --ngrain <number> puts grains of silica glass among the clay particles (placed
first, at random).  The water content is then m_w / (clay + grains), and the force field is a hybrid: BKS (+ the 30-6 term) inside the
glass; between glass and clay, Na+, water the Coulomb term with the charges of each model and the Lennard-Jones terms of ClayFF (the glass
atoms as ClayFF st, ob, oh, ho), so no bond forms between a grain and the clay; two grains that touch interact by BKS (they can weld).
    python build_gouge.py -n 40 --grain-data silica_grain.data --ngrain 14 --mwmc 0.05 --box-mwmc 2 --aspect 1 --nconf 10 -o gouge
-n 0 with grains: a gouge of silica glass alone (the clay particle's data file still gives the types and the force field of the water):
    python build_gouge.py -n 0 --grain-data silica_grain.data --ngrain 54 --mwmc 0.05 --box-mwmc 2 --aspect 1 --nconf 1 -o gouge
"""
import argparse, json, os, re, sys
import numpy as np
from itertools import product


class CellTree:
    """numpy stand-in for scipy.spatial.cKDTree, for the two uses here: count_neighbors(other, r) = pairs closer than r, and query(x) =
    distance to the nearest point (exact up to rq, inf beyond).  boxsize: periodic box; without it the points are not periodic."""

    def __init__(self, x, boxsize=None, rq=6.0):
        self.x = np.asarray(x, float).reshape(-1, 3); self.L = None if boxsize is None else np.asarray(boxsize, float); self.rq = rq

    @staticmethod
    def _pairs(a, b, L, h):
        """all (ia, ib) of a and b in the same or neighbouring cells (cells >= h) of the periodic box L, one offset at a time"""
        nc = np.maximum(np.floor(L / h).astype(int), 1); cs = L / nc
        cell = lambda x: np.floor((x % L) / cs).astype(int) % nc
        key = lambda c: (c[:, 0] * nc[1] + c[:, 1]) * nc[2] + c[:, 2]
        kb = key(cell(b)); ob = np.argsort(kb, kind='mergesort'); ks = kb[ob]; ca = cell(a)
        for off in {tuple(int(o) % int(n) for o, n in zip(o3, nc)) for o3 in product((-1, 0, 1), repeat=3)}:
            kn = key((ca + np.array(off)) % nc)
            st = np.searchsorted(ks, kn, 'left'); cnt = np.searchsorted(ks, kn, 'right') - st
            tot = int(cnt.sum())
            if tot == 0: continue
            ia = np.repeat(np.arange(len(a)), cnt)
            ib = ob[np.repeat(st, cnt) + np.arange(tot) - np.repeat(np.cumsum(cnt) - cnt, cnt)]
            yield ia, ib

    def _frame(self, other_x, h):
        if self.L is not None: return self.x, other_x, self.L
        allx = np.vstack([self.x, other_x]); lo = allx.min(0) - 2 * h
        return self.x - lo, other_x - lo, allx.max(0) - lo + 2 * h      # a box so large that no pair goes across it

    def count_neighbors(self, other, r):
        a, b, L = self._frame(other.x, r); n = 0
        for ia, ib in self._pairs(a, b, L, r):
            d = a[ia] - b[ib]; d -= L * np.round(d / L); n += int(((d * d).sum(1) < r * r).sum())
        return n

    def query(self, x):
        x = np.asarray(x, float).reshape(-1, 3); a, b, L = self._frame(x, self.rq) if self.L is None else (self.x, x, self.L)
        best = np.full(len(x), np.inf)
        for ib, ia in self._pairs(b, a, L, self.rq):                  # ib: the query points
            d = b[ib] - a[ia]; d -= L * np.round(d / L); np.minimum.at(best, ib, (d * d).sum(1))
        best = np.sqrt(best); best[best > self.rq] = np.inf
        return best, np.full(len(x), -1)


try:
    if os.environ.get('NANOGOUGE_NOSCIPY'): raise ImportError('NANOGOUGE_NOSCIPY')
    from scipy.spatial import cKDTree
except Exception as e:                    # no scipy, or one that does not import (e.g. built for another numpy)
    print(f'(no scipy.spatial: {e}; using a numpy cell list instead)')
    cKDTree = CellTree

p = argparse.ArgumentParser()
import os
_here = os.path.dirname(os.path.abspath(__file__))
_pk = _here if os.path.exists(os.path.join(_here, 'particle.data')) else os.path.join(_here, '..', 'montmorillonite_edge', 'out_clay_montmorillonite')
p.add_argument('--particle-data', default=os.path.join(_pk, 'particle.data' if _pk == _here else 'system.data'), help='LAMMPS data file of one particle (soapff-gui)')
p.add_argument('--particle-settings', default=os.path.join(_pk, 'particle.settings' if _pk == _here else 'system.settings'), help='its settings file')
p.add_argument('-n', type=int, default=12, help='number of particles (0 with --grain-data: grains of silica glass alone)')
p.add_argument('--mwmc', type=float, default=3.0, help='initial water / clay mass ratio (paper: ~3)')
p.add_argument('--aspect', type=float, default=40 / 24, help='Lz / Lx = Lz / Ly of the box (paper: 40 nm / 24 nm)')
p.add_argument('--nconf', type=int, default=300, help='number of random configurations; the lowest-S one is kept (paper: 300)')
p.add_argument('--mind', type=float, default=3.5, help='minimum atom-atom distance between two particles (A)')
p.add_argument('--water-mind', type=float, default=2.6, help='minimum distance water O to a clay atom (A)')
p.add_argument('--clay-density', type=float, default=2.7, help='g/cm3, to size the box')
p.add_argument('--stack', type=int, default=1, help='particles per stack: 1 = single particles at random (U&B 2020); k > 1: stacks (tactoids) of k particles '
               'face to face at the layer spacing --d001, each turned at random about its normal; the stacks are placed and oriented at random')
p.add_argument('--d001', type=float, default=15.5, help='A: layer spacing inside a stack (Na-montmorillonite: 2 water layers ~15.5, 1 layer ~12.5)')
p.add_argument('--tilt', type=float, default=90.0, help='deg: the normal of each particle (stack) within this angle of z (90 = random orientation, '
               'nominally randomly oriented; 10 = preferentially oriented, the layers about parallel to the shear plane)')
p.add_argument('--box-mwmc', type=float, default=None, help='size the box as for this water content (default --mwmc); larger than --mwmc: a loose '
               'structure (the particles at random need room) with the water of --mwmc on the clay surfaces first (adsorbed, interlayers), '
               'to be compacted by LAMMPS (in.all c01 iso / z, p01)')
p.add_argument('--lx', type=float, default=0.0, help='A: Lx = Ly of the box, Lz from the volume (default 0: from --aspect)')
p.add_argument('--grain-data', default=None, help='data file of one grain of silica glass (silica_grain.py): a mixed gouge')
p.add_argument('--ngrain', type=int, default=0, help='number of grains (with --grain-data)')
p.add_argument('--grain-density', type=float, default=2.2, help='g/cm3, to size the box')
p.add_argument('--seed', type=int, default=1)
p.add_argument('-o', '--out', default='gouge')
a = p.parse_args()
class _OldRng:                                    # numpy < 1.17 has no default_rng
    def __init__(self, seed): self.r = np.random.RandomState(seed)
    def random(self, size=None): return self.r.random_sample(size)
    def normal(self, size=None): return self.r.normal(size=size)
    def permutation(self, n): return self.r.permutation(n)
rng = np.random.default_rng(a.seed) if hasattr(np.random, 'default_rng') else _OldRng(a.seed)
os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True)

# ---------------------------------------------------------------- read the particle (LAMMPS data, atom_style full)
def read_particle(path):
  txt = open(path).read().split('\n')
  sec = None; masses = {}; atoms = []; bonds = []; angles = []; box = {}
  for l in txt:
      s = l.strip()
      if not s: continue
      m = re.match(r'^(\S+)\s+(\S+)\s+([xyz])lo\s+[xyz]hi', s)
      if m: box[m.group(3)] = (float(m.group(1)), float(m.group(2))); continue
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
  return masses, atoms, bonds, angles


masses, atoms, bonds, angles = read_particle(a.particle_data)
ptype = np.array([x[1] for x in atoms]); pq = np.array([x[2] for x in atoms]); pos0 = np.array([[x[3], x[4], x[5]] for x in atoms])
natp = len(atoms); ntp = max(masses)
n_bt = max(b[1] for b in bonds); n_at = max(g[1] for g in angles)
mass_p = sum(masses[t][0] for t in ptype)
settings = open(a.particle_settings).read().split('\n')
coef = [l for l in settings if re.match(r'^(pair_coeff|bond_coeff|angle_coeff)\s', l)]
# the particle sits whole in its box: centre it, find its disk radius and thickness
cen = pos0.mean(0); pos0 = pos0 - cen
w, v = np.linalg.eigh(np.cov(pos0.T)); normal0 = v[:, 0]
pos0 = pos0 @ v[:, ::-1]                      # x,y in the plane of the layer, z = normal
R = np.sqrt((pos0[:, :2] ** 2).sum(1)).max(); thick = np.ptp(pos0[:, 2])
nNa = int((np.array([masses[t][1] for t in ptype]) == 'Na').sum())
print(f'particle: {natp} atoms, mass {mass_p:.0f} amu, radius {R:.1f} A, thickness {thick:.1f} A, {nNa} Na, {len(bonds)} bonds, {len(angles)} angles')
# ---------------------------------------------------------------- the grain of a mixed gouge (silica_grain.py)
NG = a.ngrain if a.grain_data else 0
gbonds, gangles, natg, mass_g, Rg, ntp_c = [], [], 0, 0.0, 0.0, ntp
if NG:
    gm, gatoms, gbonds, gangles = read_particle(a.grain_data)
    assert all(abs(gm[t][0] - masses[t][0]) < 1e-3 for t in masses), 'the grain must have the types of the particle first (silica_grain.py --like <the particle>)'
    gnames = [gm[t][1] for t in sorted(gm) if t > ntp]
    assert gnames == ['si_g', 'ob_g', 'oh_g', 'ho_g'], f'grain types after the particle\'s: {gnames} (expected si_g ob_g oh_g ho_g of silica_grain.py)'
    masses = gm; ntp = max(gm)
    gtype = np.array([x[1] for x in gatoms]); gq = np.array([x[2] for x in gatoms]); gpos0 = np.array([[x[3], x[4], x[5]] for x in gatoms])
    gpos0 = gpos0 - gpos0.mean(0); natg = len(gatoms); mass_g = sum(gm[t][0] for t in gtype); Rg = np.sqrt((gpos0 ** 2).sum(1)).max()
    n_bt = max(n_bt, max(b[1] for b in gbonds)); n_at = max(n_at, max(g[1] for g in gangles))
    print(f'grain: {natg} atoms, mass {mass_g:.0f} amu, radius {Rg:.1f} A; {NG} grains = {100 * NG * mass_g / (NG * mass_g + a.n * mass_p):.1f} % of the solid mass')
if a.n == 0 and not NG: sys.exit('-n 0: only with grains (--grain-data, --ngrain): a gouge of silica glass alone')
mass_solid = a.n * mass_p + NG * mass_g

# ---------------------------------------------------------------- water (flexible SPC, ClayFF)
T_HW, T_OW = ntp + 1, ntp + 2; B_W = n_bt + 1; A_W = n_at + 1
M_H, M_O = 1.00794, 15.9994; Q_H, Q_O = 0.41, -0.82; M_W = 2 * M_H + M_O
r_oh, th = 1.0, np.deg2rad(109.47)
wat0 = np.array([[0, 0, 0], [r_oh * np.sin(th / 2), 0, r_oh * np.cos(th / 2)], [-r_oh * np.sin(th / 2), 0, r_oh * np.cos(th / 2)]])
wat0 -= (wat0 * np.array([M_O, M_H, M_H])[:, None]).sum(0) / M_W          # about the centre of mass

# ---------------------------------------------------------------- box
n_w = int(round(a.mwmc * mass_solid / M_W))
bw = a.mwmc if a.box_mwmc is None else max(a.box_mwmc, a.mwmc); loose = bw > a.mwmc
V = a.n * mass_p * 1.66054 / a.clay_density + NG * mass_g * 1.66054 / a.grain_density + int(round(bw * mass_solid / M_W)) * 29.9   # A^3  (1 amu/(g/cm3) = 1.66054 A^3; water 29.9 A^3)
if a.lx > 0: L = np.array([a.lx, a.lx, V / a.lx ** 2])
else: Lx = (V / a.aspect) ** (1 / 3); L = np.array([Lx, Lx, a.aspect * Lx])
if loose: print(f'loose structure: the box of m_w/m_c {bw}, the water of m_w/m_c {a.mwmc} on the clay surfaces first')
print(f'N={a.n}' + (f' + {NG} grains' if NG else '') + f': {n_w} water, box {L[0]:.1f} x {L[1]:.1f} x {L[2]:.1f} A, {(a.n * natp + NG * natg + 3 * n_w)} atoms')

def rotmat(q):
    q = q / np.linalg.norm(q); w, x, y, z = q
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])

def mic(d): return d - L * np.round(d / L)

def order_S(Rms):
    if not Rms: return 0.0                     # no clay particle (grains of glass alone)
    Q = np.zeros((3, 3))
    for Rm in Rms:
        n = Rm[:, 2]; Q += 1.5 * np.outer(n, n) - 0.5 * np.eye(3)
    return np.linalg.eigvalsh(Q / len(Rms))[-1]

def rotz(phi):
    c, s_ = np.cos(phi), np.sin(phi)
    return np.array([[c, -s_, 0], [s_, c, 0], [0, 0, 1]])

def roty(t):
    c, s_ = np.cos(t), np.sin(t)
    return np.array([[c, 0, s_], [0, 1, 0], [-s_, 0, c]])

def rand_rot():
    """a random orientation; with --tilt < 90 the normal (z of the particle frame) within tilt of z, uniform on that cap"""
    if a.tilt >= 90: return rotmat(rng.normal(size=4))
    ct = 1 - rng.random() * (1 - np.cos(np.radians(a.tilt)))
    return rotz(rng.random() * 2 * np.pi) @ roty(np.arccos(ct)) @ rotz(rng.random() * 2 * np.pi)

def make_stack(ks):
    """ks particles face to face along z (particle frame): (offset, rotation) of each; the spacing grows by 0.5 A until no two atoms of
    neighbouring particles are closer than --mind"""
    d = a.d001
    while True:
        rel = [(np.r_[(rng.random(2) - 0.5) * 0.2 * R, (j - (ks - 1) / 2) * d], rotz(rng.random() * 2 * np.pi)) for j in range(ks)]
        xs = [pos0 @ Rz.T + off for off, Rz in rel]
        if all(cKDTree(xs[j]).count_neighbors(cKDTree(xs[j + 1]), a.mind) == 0 for j in range(ks - 1)):
            return rel, d
        d += 0.5

def place_grains():
    """the grains of a mixed gouge, at random, before the clay: [(centre, positions, tree, rotation, radius)] or None"""
    gr = []
    for i in range(NG):
        for t in range(5000):
            c = rng.random(3) * L; Rm = rotmat(rng.normal(size=4)); xyz = (gpos0 @ Rm.T + c) % L; tr = cKDTree(xyz, boxsize=L)
            if all(np.linalg.norm(mic(c - g[0])) > 2 * Rg + 2 or tr.count_neighbors(g[2], a.mind) == 0 for g in gr): gr.append((c, xyz, tr, Rm, Rg)); break
        else: return None
    return gr

best = None
for k in range(a.nconf if a.stack <= 1 else 0):
    out = []; Rms = []
    ok = True
    grains = place_grains()
    if grains is None: continue
    for i in range(a.n):
        for t in range(5000):
            c = rng.random(3) * L; Rm = rand_rot()
            xyz = (pos0 @ Rm.T + c) % L
            tr = cKDTree(xyz, boxsize=L); good = True
            for (c2, x2, tr2, _, R2) in [(o[0], o[1], o[2], o[3], R) for o in out] + grains:
                if np.linalg.norm(mic(c - c2)) > R + R2 + 2: continue
                if tr.count_neighbors(tr2, a.mind) > 0: good = False; break
            if good: out.append((c, xyz, tr, Rm)); Rms.append(Rm); break
        else: ok = False; break
    if not ok:
        if a.nconf <= 50: print(f'  config {k + 1} of {a.nconf}: the particles did not all fit', flush=True)
        continue
    S = order_S(Rms)
    if best is None or S < best[0]: best = (S, out, Rms, k, grains)
    if a.nconf <= 50 or (k + 1) % 50 == 0: print(f'  config {k + 1} of {a.nconf}: S = {S:.3f}, best S = {best[0]:.3f}', flush=True)
# stacks of a.stack particles (the last one smaller when a.n is not a multiple), placed as rigid units
for k in range(a.nconf if a.stack > 1 else 0):
    out = []; Rms = []; dmax = 0.0
    ok = True
    grains = place_grains()
    if grains is None: continue
    units = [(g[0], g[2], g[4]) for g in grains]
    sizes = [a.stack] * (a.n // a.stack) + ([a.n % a.stack] if a.n % a.stack else [])
    for ks in sizes:
        rel, d = make_stack(ks); dmax = max(dmax, d)
        Ru = np.sqrt((1.1 * R) ** 2 + (0.5 * ((ks - 1) * d + thick)) ** 2)
        for t in range(5000):
            c = rng.random(3) * L; Rm = rand_rot()
            parts = [((c + Rm @ off) % L, Rm @ Rz) for off, Rz in rel]
            xyzs = [(pos0 @ Rp.T + cp) % L for cp, Rp in parts]
            tr = cKDTree(np.vstack(xyzs), boxsize=L); good = True
            for (c2, tr2, Ru2) in units:
                if np.linalg.norm(mic(c - c2)) > Ru + Ru2 + 2: continue
                if tr.count_neighbors(tr2, a.mind) > 0: good = False; break
            if good:
                units.append((c, tr, Ru))
                for (cp, Rp), xyz in zip(parts, xyzs): out.append((cp, xyz, None, Rp)); Rms.append(Rp)
                break
        else: ok = False; break
    if not ok: continue
    S = order_S(Rms)
    if best is None or S < best[0]: best = (S, out, Rms, k, grains)
    if (k + 1) % 50 == 0: print(f'  config {k + 1}: best S = {best[0]:.3f}' if best else f'  config {k + 1}: none placed')
if a.stack > 1 and best is not None:
    print(f'stacks of {a.stack} particles (sizes {sizes}), layer spacing {dmax:.1f} A (asked {a.d001} A)')
if best is None: sys.exit('could not place the particles: use fewer particles, a larger --mwmc (bigger box) or --mind smaller')
S, out, Rms, kb, grains = best
print(f'kept configuration {kb} with S = {S:.3f}')
clay_xyz = np.vstack([o[1] for o in out] + [g[1] for g in grains])

# ---------------------------------------------------------------- water on a jittered grid, random orientation
tree_c = cKDTree(clay_xyz, boxsize=L)
samp = rng.random((200000, 3)) * L; dd, _ = tree_c.query(samp); ffree = (dd > a.water_mind).mean()
if n_w == 0:
    print(f'free volume fraction {ffree:.3f}; no water (dry)'); g = np.zeros((0, 3))
elif loose:
    # liquid-density grid; the sites nearest to the clay first: water on the surfaces and in the interlayers of the stacks, the rest empty
    ng = np.ceil(L / 3.10).astype(int); g = (np.indices(ng).reshape(3, -1).T + 0.5) * (L / ng)
    g = (g + (rng.random(g.shape) - 0.5) * 0.15 * (L / ng)) % L
    dd, _ = tree_c.query(g); keep = dd > a.water_mind; g, dd = g[keep], dd[keep]
    if len(g) < n_w: sys.exit(f'only {len(g)} water sites for {n_w} molecules')
    o = np.argsort(dd + rng.random(len(dd)) * 0.3)[:n_w]; g = g[o]
    print(f'free volume fraction {ffree:.3f}; water on the clay: the sites up to {dd[o].max():.2f} A from a clay atom (liquid density)')
else:
    spacing = (ffree * L.prod() / n_w) ** (1 / 3)
    print(f'free volume fraction {ffree:.3f}; water grid spacing {spacing:.2f} A (liquid water: 3.10 A)')
    if spacing < 2.75: sys.exit('too much water for the free volume: lower --mwmc or --water-mind')
    ng = np.ceil(L / (spacing * 0.93)).astype(int); g = (np.indices(ng).reshape(3, -1).T + 0.5) * (L / ng)
    g = (g + (rng.random(g.shape) - 0.5) * 0.25 * (L / ng)) % L
    dd, _ = tree_c.query(g); g = g[dd > a.water_mind]
    if len(g) < n_w: sys.exit(f'only {len(g)} water sites for {n_w} molecules')
    g = g[rng.permutation(len(g))[:n_w]]
wxyz = np.empty((n_w, 3, 3))
for i in range(n_w): wxyz[i] = (wat0 @ rotmat(rng.normal(size=4)).T) + g[i]

# ---------------------------------------------------------------- write data + settings
ntypes = ntp + 2; nsol = a.n * natp + NG * natg; nat = nsol + 3 * n_w
with open(f'{a.out}.data', 'w') as f:
    f.write(f'{a.n} Na-montmorillonite edge particles' + (f' in stacks of {a.stack} (d001 {a.d001} A)' if a.stack > 1 else '') + (f' + {NG} grains of silica glass' if NG else '') + f' + {n_w} flexible SPC water (build_gouge.py), S = {S:.3f}\n\n')
    f.write(f'{nat} atoms\n{ntypes} atom types\n{a.n * len(bonds) + NG * len(gbonds) + 2 * n_w} bonds\n{n_bt + 1} bond types\n{a.n * len(angles) + NG * len(gangles) + n_w} angles\n{n_at + 1} angle types\n\n')
    for d, lab in zip(range(3), 'xyz'): f.write(f'0.0 {L[d]:.6f} {lab}lo {lab}hi\n')
    f.write('\nMasses\n\n')
    for t in range(1, ntp + 1): f.write(f'{t} {masses[t][0]:.5f}  # {masses[t][1]}\n')
    f.write(f'{T_HW} {M_H}  # hw\n{T_OW} {M_O}  # ow\n\nAtoms # full\n\n')
    aid = 0
    def wr(i, mol, t, q, x):
        f.write(f'{i} {mol} {t} {q:.8f} {x[0]:.5f} {x[1]:.5f} {x[2]:.5f} 0 0 0\n')
    for pi, (c, xyz, tr, Rm) in enumerate(out):
        # keep each particle whole: unwrapped positions about its centre, placed inside the box by shifting the whole particle
        full = pos0 @ Rm.T + c
        for j in range(natp): wr(pi * natp + j + 1, pi + 1, int(ptype[j]), pq[j], full[j])
    for gi_, (c, xyz, tr, Rm, _) in enumerate(grains):                    # the grains after the clay particles: molecules n+1 .. n+NG
        full = gpos0 @ Rm.T + c
        for j in range(natg): wr(a.n * natp + gi_ * natg + j + 1, a.n + gi_ + 1, int(gtype[j]), gq[j], full[j])
    base = nsol
    for i in range(n_w):
        for j, (t, q) in enumerate(((T_OW, Q_O), (T_HW, Q_H), (T_HW, Q_H))): wr(base + 3 * i + j + 1, a.n + NG + 1 + i, t, q, wxyz[i, j])
    f.write('\nBonds\n\n'); bi = 0
    for pi in range(a.n):
        for b in bonds: bi += 1; f.write(f'{bi} {b[1]} {b[2] + pi * natp} {b[3] + pi * natp}\n')
    for gi_ in range(NG):
        o = a.n * natp + gi_ * natg
        for b in gbonds: bi += 1; f.write(f'{bi} {b[1]} {b[2] + o} {b[3] + o}\n')
    for i in range(n_w):
        o = base + 3 * i + 1
        bi += 1; f.write(f'{bi} {B_W} {o} {o + 1}\n'); bi += 1; f.write(f'{bi} {B_W} {o} {o + 2}\n')
    f.write('\nAngles\n\n'); gi = 0
    for pi in range(a.n):
        for g_ in angles: gi += 1; f.write(f'{gi} {g_[1]} {g_[2] + pi * natp} {g_[3] + pi * natp} {g_[4] + pi * natp}\n')
    for gi_ in range(NG):
        o = a.n * natp + gi_ * natg
        for g_ in gangles: gi += 1; f.write(f'{gi} {g_[1]} {g_[2] + o} {g_[3] + o} {g_[4] + o}\n')
    for i in range(n_w):
        o = base + 3 * i + 1; gi += 1; f.write(f'{gi} {A_W} {o + 1} {o} {o + 2}\n')
# the data file keeps the particles unwrapped about their centres; LAMMPS wraps them with `change_box all ... remap` / run start
names = {t: masses[t][1] for t in masses}
with open(f'{a.out}.settings', 'w') as f:
    f.write('# force field: Na-montmorillonite edge particle (Underwood & Bourg 2020, after Lammers et al.; ClayFF) + flexible SPC water (ClayFF, Cygan et al. 2004)\n')
    f.write('# generated by build_gouge.py; the pair_coeff / bond_coeff / angle_coeff lines of the particle are those of soapff-gui\n')
    if not NG:
        for l in coef: f.write(l + '\n')
        f.write(f'pair_coeff {T_HW} {T_HW} 0.0 0.0  # hw\npair_coeff {T_OW} {T_OW} 0.1554 3.1655413252962536  # ow\n')
    else:
        # mixed gouge: BKS + 30-6 inside the glass (types si_g, ob_g, oh_g, ho_g); every other pair Coulomb + the Lennard-Jones term of
        # ClayFF, the glass atoms as ClayFF st, ob, oh, ho, arithmetic mixing.  ${rc}: the real-space cutoff of the input (in.init / in.all).
        # The pair_coeff lines of a hybrid style are not kept in a restart file: in.all includes this file again after read_restart.
        lj = {}
        for l in coef:
            m = re.match(r'^pair_coeff\s+(\d+)\s+(\d+)\s+(\S+)\s+(\S+)', l)
            if m:
                if m.group(1) != m.group(2): sys.exit('particle settings: only "pair_coeff i i" lines are understood for a mixed gouge')
                lj[int(m.group(1))] = (float(m.group(3)), float(m.group(4)))
        si, ob, oh, ho = ntp_c + 1, ntp_c + 2, ntp_c + 3, ntp_c + 4
        lj[si] = (1.8405e-6, 3.302); lj[ob] = lj[oh] = (0.1554, 3.1655413252962536); lj[ho] = (0.0, 0.0)
        lj[T_HW] = (0.0, 0.0); lj[T_OW] = (0.1554, 3.1655413252962536)
        if set(lj) != set(range(1, ntypes + 1)): sys.exit('particle settings: a "pair_coeff i i" line is needed for every type of the particle')
        nm = {**{t: masses[t][1] for t in masses}, T_HW: 'hw', T_OW: 'ow'}; ev = 23.060549; cm = (30 / 24) * (30 / 6) ** (6 / 24); G = (si, ob, oh, ho)
        f.write('# mixed gouge: grains of silica glass (BKS + 30-6 term, silanols) among the clay particles; glass - clay / Na+ / water: Coulomb + ClayFF Lennard-Jones\n')
        f.write('pair_style hybrid/overlay buck/coul/long 10.0 ${rc} lj/cut/coul/long ${rc} mie/cut 3.5 lj/cut 10.0\n')
        f.write(f'pair_coeff {si} {si} buck/coul/long 0.0 1.0 0.0  # Si-Si: Coulomb only\n')
        for i, j in ((si, ob), (si, oh)): f.write(f'pair_coeff {i} {j} buck/coul/long {18003.7572 * ev:.4f} {1 / 4.87318:.6f} {133.5381 * ev:.4f}  # Si-O (BKS)\n')
        for i, j in ((ob, ob), (ob, oh), (oh, oh)): f.write(f'pair_coeff {i} {j} buck/coul/long {1388.7730 * ev:.4f} {1 / 2.76:.6f} {175.0 * ev:.4f}  # O-O (BKS)\n')
        for i, j in ((si, ob), (si, oh)): f.write(f'pair_coeff {i} {j} mie/cut {4 * 3.0976e-3 * ev / cm:.6f} 1.3136 30 6  # Si-O 30-6\n')
        for i, j in ((ob, ob), (ob, oh), (oh, oh)): f.write(f'pair_coeff {i} {j} mie/cut {4 * 1.0511e-3 * ev / cm:.6f} 1.7792 30 6  # O-O 30-6\n')
        for i, j in ((ob, oh), (oh, oh)): f.write(f'pair_coeff {i} {j} lj/cut 0.1554 3.1655413252962536  # silanol O - O: ClayFF O-O on top of BKS (the H has no core)\n')
        for i in range(1, ntypes + 1):
            for j in range(i, ntypes + 1):
                if i in G and j in G:
                    if ho in (i, j): f.write(f'pair_coeff {i} {j} lj/cut/coul/long 0.0 0.0  # {nm[i]} - {nm[j]}: Coulomb only\n')
                    continue
                e = (lj[i][0] * lj[j][0]) ** 0.5; sg = 0.5 * (lj[i][1] + lj[j][1]) if e > 0 else 0.0
                f.write(f'pair_coeff {i} {j} lj/cut/coul/long {e:.6e} {sg:.6f}  # {nm[i]} - {nm[j]}\n')
        for l in coef:
            if not l.startswith('pair_coeff'): f.write(l + '\n')
        f.write(f'bond_coeff {n_bt} 553.935 1.0  # O-H (silanol of the glass; ClayFF edge)\nangle_coeff {n_at} 30.0191 109.47  # Si-O-H (silanol of the glass; ClayFF edge)\n')
    f.write(f'bond_coeff {B_W} 554.1349 1.0  # O-H (water)\nangle_coeff {A_W} 45.7696 109.47  # HOH (water)\n')
json.dump(dict(n_particles=a.n, n_water=n_w, atoms_per_particle=natp, n_atom_types=ntypes, type_hw=T_HW, type_ow=T_OW, clay_types=list(range(1, ntp_c + 1)),
               n_grains=NG, atoms_per_grain=natg, mass_grain_amu=NG * mass_g, grain_types=list(range(ntp_c + 1, ntp + 1)), n_solid_types=ntp, grain_radius=float(Rg),
               mass_clay_amu=a.n * mass_p, S_initial=float(S), box=L.tolist(), seed=a.seed, nconf=a.nconf, mwmc=a.mwmc, stack=a.stack, d001=a.d001, tilt=a.tilt, box_mwmc=bw, lx=float(L[0])), open(f'{a.out}.json', 'w'), indent=1)
print(f'wrote {a.out}.data, {a.out}.settings, {a.out}.json')
