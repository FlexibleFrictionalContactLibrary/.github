#!/usr/bin/env python3
"""The ffclib logo: the pattern of a system [M, G, H; G^T, -C, 0; H^T, 0, 0], the name in its zero contact block.

The system is constructed, with the structure of real problems:
- M: rigid bodies (3 translational dofs with a diagonal mass, then a full 3x3 inertia) followed by a small finite
  element mesh (2 x 4 nodes, quadrilaterals, consistent mass: nodes of one element coupled, M_scalar (x) I_3).
- G: hinges between the rigid bodies (translation rows: e_k and r x e_k on both bodies; rotation rows: the axes
  perpendicular to the hinge on both), two mesh nodes attached to the last rigid body (compliant rows: C diagonal there,
  zero for the hinges).
- H: contacts with columns (normal, tangent, tangent); each side of a contact gets the pattern of a contact block of a
  real problem of ffclib-library (stacked_spheres, BoxStacks, cardhouse, KaplasTower, cubes_H8); the contacts of one
  pair are not adjacent, as in siconos's files.

    python3 profile/make_logo.py

writes logo.svg (light background), logo-dark.svg (dark background), icon.png and icon-dark.png (GitHub avatar on a
light or dark card, 1024 x 1024 pixels) next to this script. Needs pdflatex with TikZ and Fira Sans, and pdftocairo (poppler).
"""
import pathlib
import subprocess
import tempfile

import numpy as np

RIGID = 3
NODES_X, NODES_Y = 4, 2
NODES = NODES_X * NODES_Y
NV = 6 * RIGID + 3 * NODES
ICON_PIXELS = 1024


def rigid(b):
    return 6 * b


def node(k):
    return 6 * RIGID + 3 * k


def mass():
    M = np.zeros((NV, NV), dtype=bool)
    for b in range(RIGID):
        o = rigid(b)
        M[o:o + 3, o:o + 3] = np.eye(3, dtype=bool)
        M[o + 3:o + 6, o + 3:o + 6] = True
    # node k = column c, row r of the mesh, numbered column by column; nodes of one quadrilateral are coupled
    for k in range(NODES):
        for l in range(NODES):
            if abs(k // NODES_Y - l // NODES_Y) <= 1:
                M[node(k):node(k) + 3, node(l):node(l) + 3] |= np.eye(3, dtype=bool)
    return M


def rigid_translation(col, b, k):
    """Force direction e_k on rigid body b: translation e_k, rotation r x e_k (the two entries other than k)."""
    o = rigid(b)
    col[o + k] = True
    col[o + 3 + (k + 1) % 3] = col[o + 3 + (k + 2) % 3] = True


def bilateral():
    """G and the rows with compliance."""
    cols, compliant = [], []
    hinges = [(0, 1, False), (1, 2, True)]  # (body 1, body 2, hinge axis not aligned with the body basis)
    for b1, b2, skew in hinges:
        for k in range(3):  # translation rows
            c = np.zeros(NV, dtype=bool)
            rigid_translation(c, b1, k)
            rigid_translation(c, b2, k)
            cols.append(c)
            compliant.append(False)
        for k in (1, 2):  # rotation rows perpendicular to the hinge axis
            c = np.zeros(NV, dtype=bool)
            for b in (b1, b2):
                o = rigid(b)
                if skew:
                    c[o + 3:o + 6] = True
                else:
                    c[o + 3 + k] = True
            cols.append(c)
            compliant.append(False)
    for n in (0, 1):  # mesh nodes attached to the last rigid body
        for k in range(3):
            c = np.zeros(NV, dtype=bool)
            rigid_translation(c, RIGID - 1, k)
            c[node(n) + k] = True
            cols.append(c)
            compliant.append(True)
    return np.array(cols).T, np.array(compliant)


# Patterns of one side of a contact block (rows of the body, columns normal, tangent, tangent) in real problems.
SPHERE_GROUND = ["x..", "..x", ".x.", ".xx", ".xx", ".xx"]   # stacked_spheres: axis-aligned basis, r parallel to n
SPHERE_SPHERE = ["xxx", "xxx", "xxx", ".xx", ".xx", ".xx"]   # stacked_spheres
BOX_FLAT = [".x.", "..x", "x..", "xxx", "xxx", "xxx"]        # BoxStacks
CARD = ["x.x", "xx.", "xxx", "xxx", "xxx", "xxx"]            # cardhouse
KAPLA = ["xx.", "..x", "xx.", "xxx", "xxx", "xxx"]           # KaplasTower
NODE_GROUND = ["x..", "..x", ".x."]                          # axis-aligned basis on a mesh node
NODE = ["xxx", "xxx", "xxx"]                                 # cubes_H8


def contacts():
    """H from contacts given as lists of sides (first row of the body or node, pattern); the ground has no side."""
    r, nd = rigid, node
    pairs = [[(r(1), SPHERE_GROUND)], [(r(0), SPHERE_SPHERE), (r(2), SPHERE_SPHERE)], [(nd(3), NODE_GROUND)],
             [(r(1), SPHERE_GROUND)], [(r(2), CARD), (nd(4), NODE)], [(r(0), BOX_FLAT)], [(nd(5), NODE_GROUND)],
             [(r(0), KAPLA), (r(2), KAPLA)], [(nd(6), NODE), (r(1), CARD)], [(r(0), BOX_FLAT)], [(nd(7), NODE_GROUND)],
             [(r(2), SPHERE_GROUND)], [(nd(2), NODE_GROUND)], [(r(0), KAPLA), (r(2), KAPLA)]]
    H = np.zeros((NV, 3 * len(pairs)), dtype=bool)
    for c, sides in enumerate(pairs):
        for row0, pattern in sides:
            for i, line in enumerate(pattern):
                H[row0 + i, 3 * c:3 * c + 3] = [ch == "x" for ch in line]
    return H


def rectangles(A):
    """True cells of A as rectangles (row, col, height, width): runs per row, identical runs of consecutive rows merged."""
    open_runs, done = {}, []
    for i in range(A.shape[0] + 1):
        runs = set()
        if i < A.shape[0]:
            j, row = 0, A[i]
            while j < len(row):
                if row[j]:
                    k = j
                    while k < len(row) and row[k]:
                        k += 1
                    runs.add((j, k - j))
                    j = k
                else:
                    j += 1
        new_open = {r: s for r, s in open_runs.items() if r in runs}
        done += [(s, r[0], i - s, r[1]) for r, s in open_runs.items() if r not in runs]
        new_open.update({r: i for r in runs if r not in new_open})
        open_runs = new_open
    return done


def fills(A, row0, col0, colour, gap):
    """Each cell a square shrunk by `gap` on every side, so that neighbouring cells stay apart."""
    return [f"\\fill[{colour}] ({col0 + j + gap:g},{-(row0 + i + gap):g}) rectangle +({w - 2 * gap:g},{-(h - 2 * gap):g});"
            for i, j, h, w in rectangles(A)]


# Colours for a light background and for a dark one (the dark ones after GitHub's dark theme: text E6EDF3, muted
# 9198A1); blue and orange brighter on the dark background. The background is used by the icon only.
LIGHT = {"ffcMass": "1B1F24", "ffcBilateral": "1F6FB2", "ffcContact": "D9541E", "ffcName": "1B1F24",
         "ffcSub": "57606A", "ffcRule": "C8CED6", "ffcBackground": "FFFFFF"}
DARK = {"ffcMass": "E6EDF3", "ffcBilateral": "4C9BE8", "ffcContact": "F0703A", "ffcName": "E6EDF3",
        "ffcSub": "9198A1", "ffcRule": "3D444D", "ffcBackground": "0D1117"}


def picture(colours, icon):
    """The TikZ document: the logo with subtitle, or the icon (name only, cells without gaps, thicker lines, on an
    opaque card with rounded corners)."""
    unit_mm = 0.85
    rule_width, bracket_width, gap = ("0.5pt", "2pt", 0.0) if icon else ("0.3pt", "1.2pt", 0.06)
    M = mass()
    G, compliant = bilateral()
    H = contacts()
    nv, nb, nh = NV, G.shape[1], H.shape[1]
    n = nv + nb + nh
    body = fills(M, 0, 0, "ffcMass", gap)
    body += fills(G, 0, nv, "ffcBilateral", gap) + fills(G.T, nv, 0, "ffcBilateral", gap)
    body += fills(np.diag(compliant), nv, nv, "ffcBilateral", gap)
    body += fills(H, 0, nv + nb, "ffcContact", gap) + fills(H.T, nv + nb, 0, "ffcContact", gap)
    e = 0.012 * n  # overhang of the block lines
    for end in (nv, nv + nb):
        body.append(f"\\draw[ffcRule, line width={rule_width}] ({end},{e:g}) -- ({end},{-n - e:g}) ({-e:g},{-end}) -- ({n + e:g},{-end});")
    a, arm = 2.5 * e, 0.035 * n  # brackets: distance from the entries, length of their arms
    for x, s in ((-a, 1), (n + a, -1)):
        body.append(f"\\draw[ffcMass, line width={bracket_width}] ({x + s * arm:g},{a:g}) -- ({x:g},{a:g}) -- ({x:g},{-n - a:g}) -- ({x + s * arm:g},{-n - a:g});")
    if icon:
        m = a + 0.04 * n
        body.insert(0, f"\\fill[ffcBackground, rounded corners={0.04 * n * unit_mm:.1f}mm] ({-m:g},{m:g}) rectangle ({n + m:g},{-n - m:g});")
    z0 = nv + nb  # the zero block [z0, n) x [z0, n)
    cx, cy, width = (z0 + n) / 2, -(z0 + n) / 2, f"{0.82 * (n - z0) * unit_mm:.1f}mm"
    if icon:
        body.append(f"\\node[ffcName, inner sep=0] at ({cx:g},{cy:g}) {{\\resizebox{{{width}}}{{!}}{{\\bfseries ffclib}}}};")
    else:
        body.append(f"\\node[ffcName, anchor=base, inner sep=0] at ({cx:g},{cy - 0.015 * n:g}) {{\\resizebox{{{width}}}{{!}}{{\\bfseries ffclib}}}};")
        body.append(f"\\node[ffcSub, anchor=north, inner sep=0] at ({cx:g},{cy - 0.06 * n:g}) "
                    f"{{\\resizebox{{{width}}}{{!}}{{\\begin{{tabular}}{{@{{}}c@{{}}}}flexible frictional\\\\contact library\\end{{tabular}}}}}};")
    border = "0pt" if icon else "3mm"
    head = [f"\\documentclass[tikz,border={border}]{{standalone}}", "\\usepackage[sfdefault]{FiraSans}", "\\usepackage{graphicx}"]
    head += [f"\\definecolor{{{name}}}{{HTML}}{{{value}}}" for name, value in colours.items()]
    head += ["\\begin{document}", f"\\begin{{tikzpicture}}[x={unit_mm}mm,y={unit_mm}mm]"]
    return "\n".join(head + body + ["\\end{tikzpicture}", "\\end{document}"]) + "\n"


def pdf(tex, name, build):
    (build / f"{name}.tex").write_text(tex)
    subprocess.run(["pdflatex", "-interaction=batchmode", "-halt-on-error", f"{name}.tex"], cwd=build, check=True,
                   stdout=subprocess.DEVNULL)
    return build / f"{name}.pdf"


def main():
    here = pathlib.Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as tmp:
        build = pathlib.Path(tmp)
        for name, colours in (("logo", LIGHT), ("logo-dark", DARK)):
            subprocess.run(["pdftocairo", "-svg", pdf(picture(colours, False), name, build), here / f"{name}.svg"], check=True)
        for name, colours in (("icon", LIGHT), ("icon-dark", DARK)):
            subprocess.run(["pdftocairo", "-png", "-transp", "-singlefile", "-scale-to", str(ICON_PIXELS), pdf(picture(colours, True), name, build),
                            here / name], check=True)
    print(f"written: {here}/logo.svg, logo-dark.svg, icon.png, icon-dark.png")


if __name__ == "__main__":
    main()
