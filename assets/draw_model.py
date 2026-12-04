"""Render the canonical ten-cube example and export its oriented boundary mesh.

Run with Python 3.10+, NumPy and Matplotlib. The model uses 10 mm per cube.
"""
from collections import Counter
from itertools import pairwise
import json
from pathlib import Path
import struct

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Polygon, Rectangle

OUT = Path(__file__).resolve().parent
MM_PER_CUBE = 10
INK = "#233f51"
TEXT = "#24313b"
COLORS = {1: np.array((.93, .65, .39)), 2: np.array((.36, .68, .71))}
RIGHT = np.array((1, 1, 0)) / np.sqrt(2)
UP = np.array((-1, 1, 2)) / np.sqrt(6)
TOWARD = np.cross(RIGHT, UP)


def boundary_quads(cells):
    """Use cyclic tangent axes so every square is counterclockwise from outside."""
    quads = {}
    for p in sorted(cells):
        for axis in range(3):
            for sign in (-1, 1):
                neighbor = list(p)
                neighbor[axis] += sign
                if tuple(neighbor) in cells:
                    continue
                origin = list(p)
                origin[axis] += int(sign == 1)
                u, v = (axis + 1) % 3, (axis + 2) % 3
                quad = []
                for du, dv in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    corner = origin.copy()
                    corner[u] += du
                    corner[v] += dv
                    quad.append(tuple(corner))
                if sign < 0:
                    quad.reverse()
                quads[(axis, sign, tuple(origin))] = quad
    return quads


def face_areas(quads):
    remaining = set(quads)
    sizes = {}
    while remaining:
        plane, sign, root = remaining.pop()
        patch = [root]
        for p in patch:
            for axis in range(3):
                if axis == plane:
                    continue
                for step in (-1, 1):
                    q = list(p)
                    q[axis] += step
                    key = (plane, sign, tuple(q))
                    if key in remaining:
                        remaining.remove(key)
                        patch.append(tuple(q))
        for p in patch:
            sizes[(plane, sign, p)] = len(patch)
    return sizes


def write_stl(quads, filename):
    header = b"Square-domino polycube, canonical representative; coordinates in mm"
    records = []
    for (axis, sign, _), (a, b, c, d) in quads.items():
        normal = [int(i == axis) * sign for i in range(3)]
        for vertices in ((a, b, c), (a, c, d)):
            xyz = [coord * MM_PER_CUBE for point in vertices for coord in point]
            records.append(struct.pack("<12fH", *normal, *xyz, 0))
    data = header.ljust(80, b" ") + struct.pack("<I", len(records)) + b"".join(records)
    (OUT / filename).write_bytes(data)


def project(points):
    xyz = np.asarray(points)
    return np.column_stack((xyz @ RIGHT, xyz @ UP))


def draw_solid(ax, quads, areas):
    incidence = Counter()
    visible = []
    for (axis, sign, origin), quad in quads.items():
        if TOWARD[axis] * sign <= 0:
            continue
        for a, b in pairwise(quad + quad[:1]):
            incidence[axis, sign, tuple(sorted((a, b)))] += 1
        key = (axis, sign, origin)
        visible.append((float(np.mean(quad, axis=0) @ TOWARD), key, quad))
    for i, (_, key, quad) in enumerate(sorted(visible)):
        axis, sign, _ = key
        coords = project(quad)
        # Directional shading keeps perpendicular faces distinct in grayscale too.
        color = COLORS[areas[key]] * (.87, .96, 1.0)[axis]
        ax.add_patch(Polygon(coords, facecolor=color, edgecolor="none", zorder=2*i))
        for a, b in pairwise(quad + quad[:1]):
            seam = incidence[axis, sign, tuple(sorted((a, b)))] == 2
            segment = project([a, b])
            ax.plot(*segment.T, color="#54747a" if seam else INK,
                    lw=.51 if seam else 1.05, solid_capstyle="round", zorder=2*i+1)
    pts = project([q for _, _, face in visible for q in face])
    ax.set_xlim(pts[:,0].min()-.15, pts[:,0].max()+.15)
    ax.set_ylim(pts[:,1].min()-.12, pts[:,1].max()+.12)
    ax.set_aspect("equal")
    ax.axis("off")


def draw_layers_and_key(fig, cells):
    width, depth, height = (max(p[i] for p in cells) + 1 for i in range(3))
    left = .46
    fig.text(left, .865, "Horizontal layers", weight="semibold", color=TEXT, fontsize=10)
    fig.text(left, .765, "x increases to the right, y downwards.", color=TEXT, fontsize=7.8)
    for z in range(height):
        ax = fig.add_axes([left + z * .181, .31, .149, .34])
        for x in range(width):
            for y in range(depth):
                ax.add_patch(Rectangle((x,y), 1, 1,
                             facecolor="#526e7b" if (x,y,z) in cells else "white",
                             edgecolor="#a7bac4", lw=.55))
        ax.set(xlim=(-.03, width+.03), ylim=(depth+.03, -.03), aspect="equal")
        ax.set_title(f"z = {z}", fontsize=8, color=TEXT, pad=2)
        ax.axis("off")
    for j, label in enumerate(("Square", "Domino"), 1):
        x = left + (j-1)*.256
        fig.add_artist(Rectangle((x, .12), .028*j, .078,
                                 transform=fig.transFigure, facecolor=COLORS[j],
                                 edgecolor=INK, lw=.74))
        if j == 2:
            fig.add_artist(plt.Line2D([x+.028, x+.028], [.12,.198],
                                      transform=fig.transFigure, color="#54747a", lw=.5))
        fig.text(x+.028*j+.013, .159, label, va="center", fontsize=8, color=TEXT)


def draw_manifold():
    data = json.loads((OUT.parent / "data" / "manifold.json").read_text())
    cells = set(map(tuple, data["cells"]))
    quads = boundary_quads(cells)
    sizes = face_areas(quads)
    if Counter(sizes.values()) != Counter({1:48, 2:96}):
        raise ValueError("Unexpected surface of the four-module example.")
    write_stl(quads, "manifold.stl")
    module = {(0,0,0), (-1,0,0), (1,0,0), (0,-1,0), (0,1,0)}
    module.update((0,0,z) for z in (-2,-1,1,2))
    single = boundary_quads(module)
    fig = plt.figure(figsize=(6.6, 2.6))
    draw_solid(fig.add_axes([.00,.08,.24,.78]), single, face_areas(single))
    draw_solid(fig.add_axes([.27,.06,.43,.83]), quads, sizes)
    for x, label in ((.122,"One module"),(.487,"Four joined modules"),(.851,"Central layer")):
        fig.text(x,.94,label,ha="center",va="center",color=TEXT,weight="semibold",fontsize=9.0)
    for x in (.25,.71):
        fig.add_artist(plt.Line2D([x,x],[.11,.85],transform=fig.transFigure,color="#d9e1e3",lw=.65))
    hubs = {tuple(h) for h in data["hubs"]}
    ax = fig.add_axes([.746, .22, .220, .55])
    z = next(iter(hubs))[2]
    for x in range(6):
        for y in range(6):
            p = (x,y,z)
            col = "#233f51" if p in hubs else "#8fabba" if p in cells else "white"
            ax.add_patch(Rectangle((x,y),1,1,facecolor=col,edgecolor="#a5b8c1",lw=.48))
    ax.set(xlim=(-.03,6.03), ylim=(6.03,-.03), aspect="equal")
    ax.axis("off")
    fig.text(.85,.17,"Dark cells are hubs.",ha="center",va="center",fontsize=7,color=TEXT)
    fig.savefig(OUT / "manifold.pdf", metadata={"Title":"A manifold balanced square-domino polycube",
                                                "Author":"Yusuke Saito"})
    fig.savefig(OUT / "manifold.png", dpi=230)
    plt.close(fig)


def main():
    info = json.loads((OUT.parent / "data" / "balanced.json").read_text())
    cells = set(map(tuple, info["shapes"][0]["cells"]))
    quads = boundary_quads(cells)
    sizes = face_areas(quads)
    if Counter(sizes.values()) != Counter({1:14, 2:28}):
        raise ValueError("Expected 14 square faces and 28 unit squares in domino faces.")
    write_stl(quads, "minimum.stl")
    plt.rcParams.update({"font.family": "DejaVu Sans", "pdf.fonttype": 42,
                         "savefig.facecolor": "white"})
    fig = plt.figure(figsize=(6.6, 2.75))
    draw_solid(fig.add_axes([.004, .07, .405, .90]), quads, sizes)
    fig.add_artist(plt.Line2D([.425,.425], [.12,.88], transform=fig.transFigure,
                              color="#d7dfe4", lw=.7))
    draw_layers_and_key(fig, cells)
    fig.savefig(OUT / "minimum.pdf", metadata={"Title":"The ten-cube square-domino polycube",
                                               "Author":"Yusuke Saito"})
    fig.savefig(OUT / "minimum.png", dpi=230)
    plt.close(fig)


if __name__ == "__main__":
    main()
    draw_manifold()
