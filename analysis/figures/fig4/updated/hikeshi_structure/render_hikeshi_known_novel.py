#!/usr/bin/env python3
# Fig. 4G structures (2026-12-18). Renders the known and novel HIKESHI proteins in ONE orientation, with the residues the novel
# protein lacks highlighted on the known structure.
#   Known: our AlphaFold Server prediction for HIKESHI-201 / ENST00000278483, 197 aa (fold_hikeshi_con_model_0.cif, top-ranked of 5;
#          pTM 0.66). Sequence identical to UniProt Q53FT3. (AF-Q53FT3-F1-model_v6.pdb, the AlphaFold DB model, is kept here for
#          reference only, so that both proteins come from the same predictor.)
#   Novel: our AlphaFold Server prediction for BambuTx9799 (fold_hikeshi_novel_model_0.cif, top-ranked of 5; pTM 0.66).
#          Its sequence = residues 1-179 of the known protein: the premature termination codon falls directly after K179.
#   The novel model is superposed onto the known one on CA atoms of residues 1-179 (RMSD printed). Both are coloured by
#   pLDDT with the AlphaFold palette (>90 dark blue, 70-90 light blue, 50-70 yellow, <50 orange; shades below). Residues 180-197 of the known
#   protein, absent from the novel one, are red (#D7191C, chosen to stand apart from the orange of pLDDT < 50).
#   View: the N-terminal Hikeshi-like domain (Pfam PF05603, residues 6-128) sits on the right and the C-terminal helices on the
#   left, as in our earlier panel G.
# Run from the project root (~1 min, single core): py_env_pymol/bin/python analysis/figures/fig4/updated/hikeshi_structure/render_hikeshi_known_novel.py
# Output in this folder: hikeshi_known_structure.pdf and hikeshi_novel_structure.pdf. Both are lossless raster renders at 600 dpi on white,
# with the same view and zoom, cropped to the SAME box so they keep one scale; renders_info.txt gives the superposition RMSD and the
# pLDDT of the lost residues. The ray-traced PNGs are intermediates in a temporary folder (outputs are PDF only).
import os, tempfile
import numpy as np
import img2pdf
from PIL import Image
from pymol import cmd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.environ.get("HIKESHI_OUT", HERE)                       # override only for lighting trials
# Lighting: matte, with more directional shading than PyMOL's flat look, tuned so the AlphaFold pLDDT colours read like the
# our earlier AlphaFold Server (Mol*) images of panel G.
LIGHT = dict(ambient=0.14, direct=0.45, reflect=0.45, specular=0.2, shininess=40)
if os.environ.get("HIKESHI_LIGHT"):
    LIGHT.update({k: float(v) for k, v in (kv.split("=") for kv in os.environ["HIKESHI_LIGHT"].split(","))})
KNOWN = os.path.join(HERE, "fold_hikeshi_con_model_0.cif")
NOVEL = os.path.join(HERE, "fold_hikeshi_novel_model_0.cif")
LOST = "180-197"; LOST_COL = "0xD7191C"
W, H = 1500, 1030                       # page slots are ~112 x 77 pt each
TILT_DEG = -22                          # domain upper right, helices lower left

cmd.load(KNOWN, "known"); cmd.load(NOVEL, "novel")
cmd.remove("hydro or solvent")
cmd.alter("all", "chain='A'"); cmd.sort()
n_k = cmd.count_atoms("known and name CA"); n_n = cmd.count_atoms("novel and name CA")
assert (n_k, n_n) == (197, 179), (n_k, n_n)
rms = cmd.pair_fit("novel and resi 1-179 and name CA", "known and resi 1-179 and name CA")

# put both in a frame where x runs from the C-terminal helices (left) to the N-terminal domain (right)
xyz = cmd.get_coords("known and name CA")
ctr = xyz.mean(0)
dom = cmd.get_coords("known and resi 6-128 and name CA").mean(0)
hel = cmd.get_coords("known and resi 130-197 and name CA").mean(0)
x = dom - hel; x /= np.linalg.norm(x)
c = xyz - ctr; c_perp = c - np.outer(c @ x, x)
y = np.linalg.svd(c_perp, full_matrices=False)[2][0]; y -= (y @ x) * x; y /= np.linalg.norm(y)
z = np.cross(x, y)
R = np.vstack([x, y, z])
t = np.deg2rad(TILT_DEG); Rz = np.array([[np.cos(t), -np.sin(t), 0], [np.sin(t), np.cos(t), 0], [0, 0, 1]])
R = Rz @ R
M = np.eye(4); M[:3, :3] = R; M[:3, 3] = -R @ ctr
for o in ("known", "novel"):
    cmd.transform_selection(o, list(M.flatten()))

# AlphaFold pLDDT colours (B-factor = pLDDT in both files)
# the AlphaFold palette, toned down (bluer-grey dark blue, softer light blue and yellow) so that, rendered, it matches the shades
# of our earlier AlphaFold Server images (measured medians there: #2C51A2, #539DBA, #D1B735)
PLDDT_COLS = dict(af_vh=os.environ.get("HIKESHI_VH", "0x3664C8"), af_h=os.environ.get("HIKESHI_H", "0x63BBDD"),
                  af_l=os.environ.get("HIKESHI_L", "0xFFE042"), af_vl="0xFF7D45")
for name, hexcol in PLDDT_COLS.items():
    cmd.set_color(name, [int(hexcol[i:i + 2], 16) / 255 for i in (2, 4, 6)])
cmd.set_color("lost", [int(LOST_COL[i:i + 2], 16) / 255 for i in (2, 4, 6)])
cmd.hide("everything"); cmd.show("cartoon")
cmd.color("af_vl", "all"); cmd.color("af_l", "b > 50"); cmd.color("af_h", "b > 70"); cmd.color("af_vh", "b > 90")
cmd.color("lost", f"known and resi {LOST}")
cmd.set("cartoon_fancy_helices", 0); cmd.set("cartoon_transparency", 0)
cmd.set("ray_opaque_background", 0); cmd.bg_color("white")
cmd.set("ray_trace_mode", 0); cmd.set("antialias", 2)
for k, v in LIGHT.items():
    cmd.set(k, v)
cmd.set("ray_shadows", 0); cmd.set("depth_cue", 0)

# one view for both: identity rotation, centred on the known protein, zoomed to fit it
cmd.orient("known"); v = list(cmd.get_view())
v[0:9] = [1, 0, 0, 0, 1, 0, 0, 0, 1]
cmd.set_view(v); cmd.zoom("known", buffer=1.5, complete=1)
cmd.center("known")
view = cmd.get_view()
tmp = tempfile.mkdtemp()
png = {o: os.path.join(tmp, f"{o}.png") for o in ("known", "novel")}
for o in ("known", "novel"):
    cmd.disable("all"); cmd.enable(o); cmd.set_view(view)
    cmd.png(png[o], width=W, height=H, dpi=600, ray=1)
ims = {o: Image.open(png[o]).convert("RGBA") for o in png}
boxes = [np.array(im.getchannel("A").point(lambda a: 255 if a > 8 else 0).getbbox()) for im in ims.values()]
box = np.concatenate([np.min(boxes, 0)[:2], np.max(boxes, 0)[2:]])
pad = int(0.02 * W); box = (max(box[0] - pad, 0), max(box[1] - pad, 0), min(box[2] + pad, W), min(box[3] + pad, H))
for o, im in ims.items():
    white = Image.new("RGBA", im.size, (255, 255, 255, 255)); white.alpha_composite(im)
    crop = os.path.join(tmp, f"{o}_crop.png")
    white.crop(box).convert("RGB").save(crop, dpi=(600, 600))
    with open(os.path.join(OUT, f"hikeshi_{o}_structure.pdf"), "wb") as fh:   # lossless (Flate), not JPEG
        fh.write(img2pdf.convert(crop))
    if os.environ.get("HIKESHI_KEEP_PNG"):
        os.replace(crop, os.path.join(OUT, f"{o}_crop.png"))
    else:
        os.remove(crop)
    os.remove(png[o])
os.rmdir(tmp)
print("common crop box (px):", box, "-> aspect %.3f" % ((box[2] - box[0]) / (box[3] - box[1])))

pl_lost = [a.b for a in cmd.get_model(f"known and resi {LOST} and name CA").atom]
pl_tail = [a.b for a in cmd.get_model("novel and resi 170-179 and name CA").atom]
info = (f"novel (179 aa) superposed on known (197 aa), CA residues 1-179: RMSD {rms:.2f} A\n"
        f"known pLDDT, residues 180-197 (lost in novel): mean {np.mean(pl_lost):.1f}, range {min(pl_lost):.0f}-{max(pl_lost):.0f}\n"
        f"novel pLDDT, residues 170-179: mean {np.mean(pl_tail):.1f}\n")
open(os.path.join(OUT, "renders_info.txt"), "w").write(info); print(info)
