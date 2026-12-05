#!/usr/bin/env python3
"""Pictures of a nano-contact of build_contact.py with OVITO (pip install ovito; software renderer, no display needed).
  python3 render_contact.py <name> <name.data | dump file> <out.png> [persp | side] [frame]
  persp: from the front and above; the water in front of the middle of the slider is taken away (the slider is seen in the water)
  side:  a 12 A thick slice through the middle of the contact, seen along y (orthographic)
<name>.json (types) must be in the folder.  Colours: Si sand, O red, H of the solid orange, Al blue-grey, Mg green, Na violet, water blue/white.
"""
import sys, json, math
import numpy as np
from ovito.io import import_file
from ovito.vis import Viewport, TachyonRenderer
from ovito.modifiers import DeleteSelectedModifier

name, src, out = sys.argv[1:4]
view = sys.argv[4] if len(sys.argv) > 4 else 'persp'
frame = int(sys.argv[5]) if len(sys.argv) > 5 else -1
meta = json.load(open(name + '.json'))
names = meta['types']; thw, tow = meta['type_hw'], meta['type_ow']
Lx, Ly = meta['box'][0], meta['box'][1]


def kind(n):
    if n in ('hw',): return 'Hw'
    if n in ('ow',): return 'Ow'
    if n in ('Na',): return 'Na'
    if n.startswith('si') or n == 'st': return 'Si'
    if n.startswith('al') or n == 'ao': return 'Al'
    if n.startswith('mg'): return 'Mg'
    if n.startswith('h'): return 'H'
    return 'O'


COL = dict(Si=(0.93, 0.82, 0.55), O=(0.84, 0.22, 0.16), H=(1.0, 0.62, 0.22), Al=(0.52, 0.62, 0.78), Mg=(0.30, 0.68, 0.40), Na=(0.56, 0.36, 0.86),
           Ow=(0.36, 0.62, 0.92), Hw=(0.96, 0.97, 1.0))
RAD = dict(Si=1.05, O=0.95, H=0.48, Al=1.05, Mg=1.05, Na=1.25, Ow=0.90, Hw=0.45)
pipeline = import_file(src, atom_style='full') if src.endswith('.data') else import_file(src)
nf = pipeline.source.num_frames
frame = nf - 1 if frame < 0 else frame


def style(fr, data):
    p = data.particles_
    t = np.array(p['Particle Type']); mol = np.array(p['Molecule Identifier']); pos = np.array(p['Position'])
    col = np.zeros((len(t), 3)); rad = np.ones(len(t)); tr = np.zeros(len(t))
    for i, n in enumerate(names):
        m = t == i + 1; col[m] = COL[kind(n)]; rad[m] = RAD[kind(n)]
    water = np.isin(t, [thw, tow]); slider = np.isin(mol, [4, 5])
    yc = pos[slider, 1].mean() if slider.any() else Ly / 2
    ymol = np.full(int(mol.max()) + 2, 1e9); isO = t == tow; ymol[mol[isO]] = pos[isO, 1]      # y of the O of each water molecule
    keep = np.ones(len(t), bool)
    if view == 'persp':
        keep[water] = ymol[mol[water]] > yc + 1.0
        tr[water] = 0.35
    else:
        keep = np.abs(pos[:, 1] - yc) < 6.0
        keep[water] = np.abs(ymol[mol[water]] - yc) < 6.0
    p.create_property('Color', data=col); p.create_property('Radius', data=rad); p.create_property('Transparency', data=tr)
    p.create_property('Selection', data=(~keep).astype(int))
    data.cell_.vis.enabled = False


pipeline.modifiers.append(style)
pipeline.modifiers.append(DeleteSelectedModifier())
pipeline.add_to_scene()
d = pipeline.compute(frame)
pos = np.array(d.particles['Position']); c = 0.5 * (pos.min(0) + pos.max(0))
if view == 'persp':
    direction = (0.0, 1.0, -0.42)
    vp = Viewport(type=Viewport.Type.Perspective, camera_dir=direction, fov=math.radians(28.0))
    size = (2000, 1300)
else:
    vp = Viewport(type=Viewport.Type.Ortho, camera_dir=(0.0, 1.0, 0.0))
    size = (2000, 1150)
vp.zoom_all(size=size)
vp.render_image(size=size, filename=out, frame=frame, alpha=True, renderer=TachyonRenderer(ambient_occlusion=True, shadows=False))
print(out, 'frame', frame, 'of', nf, 'atoms shown', len(pos))
