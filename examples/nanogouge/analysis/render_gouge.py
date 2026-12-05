#!/usr/bin/env python3
"""Picture of a gouge of build_gouge.py (a data file, atom_style full) with OVITO (pip install ovito; software renderer, no display needed).
  python3 render_gouge.py <gouge.data> <out.png> [--water 0|1] [--dir x y z] [--size W H] [--slab y0 y1]
Colours by material: clay particles blue (cations dark, O light), grains of silica glass (types *_g of a mixed gouge) brown (Si dark, O light),
Na+ violet, water pale and half transparent (--water 0: left out).  --slab: only the atoms of the molecules whose centre has y0 < y < y1 (A).
"""
import argparse
import numpy as np
from ovito.io import import_file
from ovito.vis import Viewport, TachyonRenderer
from ovito.modifiers import DeleteSelectedModifier

ap = argparse.ArgumentParser()
ap.add_argument('data'); ap.add_argument('out')
ap.add_argument('--water', type=int, default=1); ap.add_argument('--dir', type=float, nargs=3, default=[0.55, 1.0, -0.42])
ap.add_argument('--size', type=int, nargs=2, default=[1800, 1500]); ap.add_argument('--slab', type=float, nargs=2, default=None)
a = ap.parse_args()

names, sec = {}, None
for l in open(a.data):
    s = l.strip()
    if s.startswith('Masses'): sec = 'm'; continue
    if s.startswith('Atoms'): break
    if sec == 'm' and s: names[int(s.split()[0])] = s.split('#')[1].strip() if '#' in s else ''


def look(n):
    """colour, radius, transparency of a type name"""
    if n == 'hw': return (0.93, 0.96, 1.0), 0.40, 0.45
    if n == 'ow': return (0.62, 0.80, 0.95), 0.80, 0.45
    if n == 'Na': return (0.56, 0.36, 0.86), 1.25, 0.0
    if n.endswith('_g'):                                     # silica glass
        if n.startswith('si'): return (0.60, 0.24, 0.09), 1.05, 0.0
        if n.startswith('h'): return (0.99, 0.93, 0.86), 0.48, 0.0
        return (0.90, 0.62, 0.42), 0.95, 0.0
    if n.startswith('h'): return (0.92, 0.96, 1.0), 0.48, 0.0     # clay
    if n.startswith('o'): return (0.56, 0.75, 0.90), 0.95, 0.0
    return (0.13, 0.36, 0.56), 1.05, 0.0                     # st, ao, mgo, edge cations


pipeline = import_file(a.data, atom_style='full')


def style(frame, data):
    p = data.particles_
    t = np.array(p['Particle Type']); mol = np.array(p['Molecule Identifier']); pos = np.array(p['Position'])
    col = np.zeros((len(t), 3)); rad = np.ones(len(t)); tr = np.zeros(len(t)); water = np.zeros(len(t), bool)
    for k, n in names.items():
        m = t == k; col[m], rad[m], tr[m] = look(n); water |= m & (n in ('hw', 'ow'))
    sel = np.zeros(len(t), bool)
    if not a.water: sel |= water
    if a.slab is not None:
        ym = np.bincount(mol, weights=pos[:, 1]) / np.maximum(np.bincount(mol), 1)
        sel |= (ym[mol] < a.slab[0]) | (ym[mol] > a.slab[1])
    p.create_property('Color', data=col); p.create_property('Radius', data=rad); p.create_property('Transparency', data=tr)
    p.create_property('Selection', data=sel.astype(int))
    data.cell_.vis.rendering_color = (0.45, 0.47, 0.50); data.cell_.vis.line_width = 0.5


pipeline.modifiers.append(style); pipeline.modifiers.append(DeleteSelectedModifier())
pipeline.add_to_scene()
vp = Viewport(type=Viewport.Type.Perspective, camera_dir=tuple(a.dir))
vp.zoom_all(size=tuple(a.size))
vp.render_image(filename=a.out, size=tuple(a.size), background=(1.0, 1.0, 1.0), renderer=TachyonRenderer(ambient_occlusion=True, shadows=False))
print('wrote', a.out)
