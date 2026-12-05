#!/usr/bin/env python3
"""Pictures (OVITO) of the contact atoms of a frame of a nano-contact run: what contact_wang.py counts as the real contact area.
  python3 render_contact_area.py <folder> <name> <stage> <timestep> <out prefix> [--r 3.8] [--half 45] [--size 1400]
Writes <out prefix>_side.png: a 12 A thick slice through the middle of the contact seen along y (substrate pale, slider in the colour of its
mineral, contact atoms amber, Na+ violet; water left out), and <out prefix>_foot.png: the slider seen from below, its atoms (no H) within
8 A of its lowest atom, contact atoms amber; both orthographic, the slider centred, --half A from the centre to the edge of the picture
(the same scale for every picture of the same --half and --size).  Contact atom: slider atom (no H) closer than --r to a substrate atom (no H).
Prints the number of contact atoms and their area (discs of 1.6 A seen from above, as contact_wang.py).
"""
import argparse, json, os, sys
import numpy as np
from scipy.spatial import cKDTree
from ovito.io import import_file
from ovito.vis import Viewport, TachyonRenderer
from ovito.modifiers import DeleteSelectedModifier
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ap = argparse.ArgumentParser()
ap.add_argument('folder'); ap.add_argument('name'); ap.add_argument('stage'); ap.add_argument('step', type=int); ap.add_argument('out')
ap.add_argument('--r', type=float, default=3.8); ap.add_argument('--half', type=float, default=45.0); ap.add_argument('--size', type=int, default=1400)
ap.add_argument('--zlo', type=float, default=14.0, help='side view: A below the substrate surface shown'); ap.add_argument('--zhi', type=float, default=30.0)
a = ap.parse_args()
meta = json.load(open(os.path.join(a.folder, a.name + '.json'))); names = meta['types']; L = np.array(meta['box'][:2])
HUE = {'silica': (0.66, 0.28, 0.12), 'smectite': (0.16, 0.44, 0.62)}[meta['system']]
PALE = {'silica': (0.89, 0.80, 0.74), 'smectite': (0.78, 0.85, 0.90)}[meta['system']]
AMBER, NA, HCOL = (0.96, 0.69, 0.20), (0.48, 0.31, 0.75), (0.93, 0.93, 0.93)
isH = np.array([n.lower().startswith('h') for n in names]); isNa = np.array([n == 'Na' for n in names])
water = [meta['type_hw'], meta['type_ow']]

fn = os.path.join(a.folder, '%s.%s.dump' % (a.name, a.stage))
steps = []
with open(fn) as f:
    prev = ''
    for l in f:
        if prev.startswith('ITEM: TIMESTEP'): steps.append(int(l))
        prev = l
frame = steps.index(a.step)
pipe = import_file(fn)
info = {}


def make(view):
  def contact(fr, data):
      p = data.particles_
      t = np.array(p['Particle Type']); mol = np.array(p['Molecule Identifier']); X = np.array(p['Position']).copy()
      sl = np.isin(mol, [4, 5]); sub = np.isin(mol, [1, 2, 3]); H = isH[t - 1]; wat = np.isin(t, water); na = isNa[t - 1]
      low = sl & ~H & (X[:, 2] < X[sl & ~H, 2].min() + 8.0)
      # centre the slider's lowest part, wrap x, y
      ang = 2 * np.pi * X[low, :2] / L; c = np.arctan2(np.sin(ang).mean(0), np.cos(ang).mean(0)) * L / (2 * np.pi)
      X[:, :2] = np.mod(X[:, :2] - c + L / 2, L)
      box = np.array([L[0], L[1], 1e4]); S = np.where(sub & ~H)[0]; Q = np.where(sl & ~H)[0]
      Z = X + [0.0, 0.0, 1000.0]; d, _ = cKDTree(Z[S], boxsize=box).query(Z[Q], k=1, distance_upper_bound=a.r + 1)
      con = np.zeros(len(t), bool); con[Q[d < a.r]] = True
      zs = np.sort(X[sub & ~H & ~wat, 2])[-200:].mean()
      col = np.tile(PALE, (len(t), 1)); col[sl] = HUE; col[H] = HCOL; col[na] = NA; col[con] = AMBER
      rad = np.where(H, 0.5, np.where(na, 1.25, 1.0))
      if view == 'side':
          keep = (np.abs(X[:, 1] - L[1] / 2) < 6.0) & ~wat & (X[:, 2] > zs - a.zlo) & (X[:, 2] < zs + a.zhi)
      else:
          keep = low | (con & ~H)
          rad = np.where(keep, 1.6, rad)        # seen from below: the 1.6 A discs of the area
      p.create_property('Position', data=X); p.create_property('Color', data=col); p.create_property('Radius', data=rad)
      p.create_property('Selection', data=(~keep).astype(int))
      data.cell_.vis.enabled = False
      info.update(n_contact=int(con.sum()), zs=float(zs), zlow=float(X[low, 2].min()), area=area(X[con, :2]))

  return contact

def area(xy, rdisc=1.6, h=0.5):
    nx, ny = int(round(L[0] / h)), int(round(L[1] / h)); hx, hy = L[0] / nx, L[1] / ny; g = np.zeros((nx, ny), bool)
    k = int(np.ceil(rdisc / min(hx, hy))); ox, oy = np.meshgrid(np.arange(-k, k + 1), np.arange(-k, k + 1), indexing='ij')
    m = (ox * hx) ** 2 + (oy * hy) ** 2 <= rdisc ** 2; ox, oy = ox[m], oy[m]
    ix = np.floor(np.mod(xy[:, 0], L[0]) / hx).astype(int); iy = np.floor(np.mod(xy[:, 1], L[1]) / hy).astype(int)
    g[np.mod(ix[:, None] + ox[None], nx), np.mod(iy[:, None] + oy[None], ny)] = True
    return float(g.sum() * hx * hy / 100.0)


pipe.modifiers.append(make('side')); pipe.modifiers.append(DeleteSelectedModifier()); pipe.add_to_scene()
# orthographic: fov is half the height of the picture in A; the width follows from the aspect ratio
for view in ('side', 'foot'):
    pipe.modifiers[0] = make(view); pipe.compute(frame)
    if view == 'side':
        hh = 0.5 * (a.zlo + a.zhi); zc = info['zs'] + 0.5 * (a.zhi - a.zlo)
        vp = Viewport(type=Viewport.Type.Ortho, camera_pos=(L[0] / 2, -200.0, zc), camera_dir=(0.0, 1.0, 0.0), camera_up=(0.0, 0.0, 1.0), fov=hh)
        size = (a.size, int(round(a.size * hh / a.half)))
    else:   # from below (the contact atoms are the lowest), x to the right as in the side view, so y points down
        vp = Viewport(type=Viewport.Type.Ortho, camera_pos=(L[0] / 2, L[1] / 2, -200.0), camera_dir=(0.0, 0.0, 1.0), camera_up=(0.0, -1.0, 0.0), fov=a.half)
        size = (a.size, a.size)
    out = '%s_%s.png' % (a.out, view)
    vp.render_image(size=size, filename=out, frame=frame, alpha=False, background=(1.0, 1.0, 1.0),
                    renderer=TachyonRenderer(ambient_occlusion=True, shadows=False))
print('%s %s step %d (frame %d): %d contact atoms (r %.2f A), area %.2f nm2' % (a.name, a.stage, a.step, frame, info['n_contact'], a.r, info['area']))
