"""Independently verify the polycube coordinates, face census and binary STL."""
from collections import Counter, defaultdict
from itertools import pairwise
import json
from pathlib import Path
import struct

ROOT = Path(__file__).resolve().parent
MM = 10
UNIT = tuple(tuple(int(i == axis) for i in range(3)) for axis in range(3))
DIRECTIONS = [tuple(s * v for v in e) for e in UNIT for s in (-1, 1)]


def add(p, v):
    return tuple(a + b for a, b in zip(p, v))


def connected_components(vertices, adjacent):
    available = set(vertices)
    while available:
        part = [available.pop()]
        for p in part:
            fresh = available.intersection(adjacent(p))
            available.difference_update(fresh)
            part.extend(fresh)
        yield part


def edge(a, b):
    return tuple(sorted((a, b)))


def exposed_squares(cells):
    """An oriented square is its outward unit normal and lexicographically least corner."""
    boundary = set()
    for p in cells:
        for direction in DIRECTIONS:
            if add(p, direction) in cells:
                continue
            corner = tuple(v + max(s, 0) for v, s in zip(p, direction))
            boundary.add((direction, corner))
    return boundary


def geometry(boundary):
    labels = defaultdict(set)
    edge_use = Counter()
    links = defaultdict(lambda: defaultdict(set))
    for normal, corner in boundary:
        axis = next(i for i in range(3) if normal[i])
        labels[(normal,corner[axis])].add(corner)
        u, v = [t for t in UNIT if t[axis] == 0]
        a, b, c, d = corner, add(corner, u), add(add(corner, u), v), add(corner, v)
        for p, q in pairwise((a, b, c, d, a)):
            edge_use[edge(p, q)] += 1
        for p, q, r in ((a,b,c), (b,c,d), (c,d,a), (d,a,b)):
            links[q][p].add(r)
            links[q][r].add(p)

    faces = defaultdict(Counter)
    for (normal, _), corners in labels.items():
        patches = connected_components(corners, lambda p: [add(p, d) for d in DIRECTIONS])
        faces[normal].update(map(len, patches))
    singular_edges = sorted((e, n) for e,n in edge_use.items() if n != 2)
    singular_vertices = []
    for p, graph in links.items():
        if any(len(q) != 2 for q in graph.values()) or len(list(
                connected_components(graph, graph.__getitem__))) != 1:
            singular_vertices.append(p)
    return faces, singular_edges, sorted(singular_vertices), len(links)-len(edge_use)+len(boundary)


def verify_stl(path, expected):
    """Compare oriented triangles to the two triangles forming each expected square."""
    data = path.read_bytes()
    n, = struct.unpack_from("<I", data, 80)
    if len(data) != 84 + 50*n or n != 2*len(expected):
        raise ValueError("Unexpected length or triangle count in the STL.")
    triangles = defaultdict(list)
    for record in struct.iter_unpack("<12fH", data[84:]):
        normal = record[:3]
        if normal not in DIRECTIONS:
            raise ValueError("Unexpected triangle normal.")
        vertices = (record[3:6], record[6:9], record[9:12])
        if any(coord % MM for p in vertices for coord in p):
            raise ValueError("A triangle is off the lattice.")
        a, b, c = (tuple(int(q//MM) for q in p) for p in vertices)
        u = tuple(t-s for s,t in zip(a,b))
        v = tuple(t-s for s,t in zip(a,c))
        cross = tuple(u[(i+1)%3]*v[(i+2)%3]-u[(i+2)%3]*v[(i+1)%3] for i in range(3))
        if cross != normal:
            raise ValueError("Triangle has wrong area or orientation.")
        coords = list(zip(a, b, c))
        if any(max(col)-min(col) != 1-abs(k) for col, k in zip(coords, normal)):
            raise ValueError("Triangle does not span one unit lattice square.")
        key = (normal, tuple(map(min,coords)))
        triangles[key].append(set((a,b,c)))
    if set(triangles) != expected:
        raise ValueError("The boundary encoded in the STL differs from the coordinates.")
    for pair in triangles.values():
        if len(pair) != 2 or len(pair[0] | pair[1]) != 4:
            raise ValueError("Missing corner or duplicated triangle.")
        diagonal = pair[0] & pair[1]
        a, b = diagonal
        if sum(abs(s-t) for s,t in zip(a,b)) != 2:
            raise ValueError("Overlapping triangles: common edge is not a diagonal.")
    return n


def check_record(record, filename, expected_bad_edges, expected_chi):
    cells = set(map(tuple, record["cells"]))
    if len(cells) != len(record["cells"]) or len(cells) != record["volume"]:
        raise ValueError("The coordinate list has duplicate cubes or wrong volume.")
    if len(list(connected_components(cells, lambda p: [add(p,d) for d in DIRECTIONS]))) != 1:
        raise ValueError("The cubes are not face-connected.")
    boundary = exposed_squares(cells)
    faces, singular_edges, singular_vertices, chi = geometry(boundary)
    counts = sum(faces.values(), Counter())
    n = record["multiplicity"]
    if counts != Counter({1:n, 2:n}) or len(boundary) != 3*n:
        raise ValueError(f"Unexpected face histogram {counts}")
    if chi != expected_chi:
        raise ValueError(f"Unexpected Euler characteristic {chi}.")
    if singular_edges != expected_bad_edges:
        raise ValueError(f"Unexpected singular edges {singular_edges}")
    bad_vertices_expected = {v for e, _ in expected_bad_edges for v in e}
    if set(singular_vertices) != bad_vertices_expected:
        raise ValueError(f"Unexpected singular vertices {singular_vertices}")
    triangles = verify_stl(ROOT / "assets" / filename, boundary)
    print(f"{filename}: {len(cells)} cubes, {n} square faces and {n} domino faces.")
    print("Outward normal | squares | dominoes")
    for normal, counts in sorted(faces.items()):
        print(f"  {str(normal):>12} | {counts[1]:7} | {counts[2]:8}")
    print(f"Boundary Euler characteristic: {chi}; STL: {len(boundary)} squares, {triangles} triangles.")
    for e, degree in singular_edges:
        print(f"Unit boundary edge {e} has {degree} incident squares.")
    return cells


def check_module_series():
    """Check both local counts in the general construction and four tail extensions."""
    offsets = set(DIRECTIONS) | {(0,0,0), (0,0,-2), (0,0,2)}
    h0 = (0,0,0)
    h1 = (3,0,0)
    cycle = {(0,0,0),(3,0,0),(0,3,0),(3,3,0)}
    trials = [({h0}, {1:22, 2:8}, 2), ({h0,h1}, {1:34, 2:20}, 2)]
    for length in range(5):
        hubs = cycle | {(-3*j,0,0) for j in range(1,length+1)}
        trials.append((hubs, {1:12*len(hubs), 2:12*len(hubs)}, 0))
    for hubs, expected, expected_chi in trials:
        cells = {add(h, d) for h in hubs for d in offsets}
        faces, bad_edges, bad_vertices, chi = geometry(exposed_squares(cells))
        if (len(cells) != 9*len(hubs) or sum(faces.values(),Counter()) != expected
                or bad_edges or bad_vertices or chi != expected_chi):
            raise ValueError("A local junction or cycle with a tail failed verification.")
    print("Module and single junction verified; cycle with tails checked for 4 to 8 hubs.")


def main():
    result = json.loads((ROOT / "data" / "balanced.json").read_text())
    if len(result["shapes"]) != 1:
        raise ValueError("Expected one canonical example.")
    shape = result["shapes"][0]
    expected = [(((0,1,1),(1,1,1)),4), (((0,1,2),(1,1,2)),4)]
    check_record(shape, "minimum.stl", expected, 2)

    regular = json.loads((ROOT / "data" / "manifold.json").read_text())
    hubs = set(map(tuple, regular["hubs"]))
    offsets = set(DIRECTIONS) | {(0,0,0), (0,0,-2), (0,0,2)}
    modular = {add(h, d) for h in hubs for d in offsets}
    if set(map(tuple, regular["cells"])) != modular:
        raise ValueError("The manifold example differs from its four modules.")
    check_record(regular, "manifold.stl", [], 0)
    check_module_series()


if __name__ == "__main__":
    main()
