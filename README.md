# Polycubes with equally many square and domino faces

**Yusuke Saito** · December 4, 2026 · Unrefereed preprint

[Paper (PDF)](paper/main.pdf) · [日本語解説](README.ja.md) · [Rotate the 3D model](assets/minimum.stl)

How few faces of each kind can a solid have if every face is either a unit square or a domino, and both occur equally often?

**The minimum is fourteen of each.** Exactly one polycube attains it up to translation and proper rotation, across all volumes. It consists of ten cubes. George Sicherman supplied this construction for Erich Friedman's June 2014 *Math Magic*, where the table records fourteen as the smallest known value. This paper proves the lower bound by hand and gives a reproducible uniqueness proof. [Original question and tables](https://erich-friedman.github.io/mathmagic/0614.html)

![Perspective view of the ten-cube minimizer and its three coordinate layers](assets/minimum.png)

## What counts as a face?

Glue unit lattice cubes face to face. A boundary face consists of all exposed unit squares reachable from one another by crossing shared edges in one plane, with the same outward normal. For example, two coplanar squares meeting only at a corner belong to different faces unless another edge-connected path joins them. At the minimum there are 28 faces covering 42 unit squares.

## Why fourteen?

If there are $n$ faces of each area, the surface area is $3n$. Counting faces of individual cubes shows that the surface area is even, so it suffices to rule out a balanced solid with at most twelve faces of each kind. Projection bounds show that a smaller balanced solid would have to fit tightly in a box of dimensions 3 × 3 × 3 or 3 × 3 × 4. A local count excludes the first box. In the second, two of the planar projections are so small that connections between successive layers must be bridges. This forces an incompatible surface area. The complete argument occupies Sections 2 and 3 of the paper.

For uniqueness, the first search lists every polycube of surface area at most 42 whose faces have area one or two. It finds twelve classes up to all isometries. A second search builds the solids over small planar projections. Both recover the same ten coordinates. Reflection through the middle layer fixes the extremal shape, so its mirror image belongs to the same proper-rotation class. [Coordinate certificate](data/balanced.json)

## If the boundary must be a surface

The historical example touches itself along two unit edges. Four boundary squares meet at each of them. Requiring every boundary point to have a disk neighborhood gives a different minimum problem. Enumeration excludes all regular examples with fewer than 22 faces of each kind. A ring of four nine-cube modules gives 48 of each kind on a regular solid torus of volume 36. Its central tunnel is visible in the section below. The exact regular minimum remains open here.

![Nine-cube module, a four-module solid torus, and a section through its tunnel](assets/manifold.png)

Extending a tail from one corner of the ring realizes exactly 12h square faces and 12h domino faces with 9h cubes for every integer h ≥ 4. [Torus model](assets/manifold.stl) · [Coordinates](data/manifold.json)

## Reproduce the computations

The searches use C++17. The coordinate and mesh verifier uses Python 3.10 or later and its standard library. Run from the repository root.

```sh
c++ -O3 -std=c++17 enumerate.cpp -o /tmp/sd-boxes
c++ -O3 -std=c++17 projection.cpp -o /tmp/sd-projections
c++ -O3 -std=c++17 regular.cpp -o /tmp/sd-regular
/tmp/sd-boxes
/tmp/sd-boxes --json | diff -u data/balanced.json -
/tmp/sd-projections
/tmp/sd-projections --extended
/tmp/sd-regular 20
python3 verify_models.py
```

The first search checks 53 bounding boxes and 321 footprint choices. The default projection search starts from the 164 free polyominoes of sizes one through seven. Extended mode increases the surface-area limit to 54, excluding multiplicities 16 and 18 even for boundaries with self-contacts. The targeted search at multiplicity 20 excludes any solid without a four-sheet boundary edge. The Python verifier counts oriented faces from their coordinates, checks edge incidences and vertex links, and compares the oriented STL triangles with the exposed unit squares. The STL models use 10 mm per cube. To regenerate the figures and meshes, install NumPy and Matplotlib and run `python3 assets/draw_model.py`. To rebuild the paper, run `pdflatex main.tex` twice from `paper/`.

OpenAI Codex assisted with the proofs, software, figures and drafting. Code is distributed under the [MIT License](LICENSE). The text, figures, data and models are distributed under [CC BY 4.0](LICENSE-docs).
