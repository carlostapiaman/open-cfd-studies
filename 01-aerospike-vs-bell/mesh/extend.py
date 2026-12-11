"""A thesis mesh (aerospike or bell) with more space around it: the thesis cells are kept untouched, stretched quads are grown out of
its left and right edges (along the flow); the space above is filled with triangles (gmsh),
because quads grown out of the thin columns at the nozzle lip were 0.1 mm wide and 100 mm tall. Usage:  python extend.py <thesis mesh.su2> <out.su2> [first cell left, right, m]"""
import sys
from pathlib import Path

import numpy as np

src, out = Path(sys.argv[1]), Path(sys.argv[2])
X_LEFT, X_RIGHT, R_TOP = -1.0, 1.5, 1.2                                   # new edges [m]
G_LEFT, G_RIGHT = 1.10, 1.06                                 # growth of the cells, outwards
D_LEFT, D_RIGHT = (float(v) for v in sys.argv[3:5]) if len(sys.argv) > 4 else (2.7e-3, 0.65e-3)                          # first new cell = the thesis mesh's last one

t = src.read_text().split("\n")
at = lambda s: next(k for k, l in enumerate(t) if l.startswith(s))
i, e = at("NPOIN"), at("NELEM")
n, ne = int(t[i].split("=")[1].split()[0]), int(t[e].split("=")[1])
P = np.array([[float(x) for x in l.split()[:2]] for l in t[i + 1:i + 1 + n]])
Q = np.array([[int(x) for x in l.split()[1:5]] for l in t[e + 1:e + 1 + ne]])
M = {}
k = at("NMARK")
while k < len(t):
    if t[k].startswith("MARKER_TAG"):
        tag, m = t[k].split("=")[1].strip(), int(t[k + 1].split("=")[1])
        M[tag] = np.array([[int(x) for x in l.split()[1:3]] for l in t[k + 2:k + 2 + m]])
        k += m
    k += 1


def stations(d0, g, length):
    """Offsets 0..length: first cell d0 (scaled a little), each next one g times longer."""
    N = int(np.ceil(np.log(1 + length * (g - 1) / d0) / np.log(g)))
    s = np.concatenate([[0], np.cumsum(g ** np.arange(N))])
    return s / s[-1] * length


side = lambda tag, c: np.array(sorted(set(M[tag].ravel().tolist()), key=lambda q: P[q, c]))
left, right, top = side("downstream_outlet", 1), side("freestream_inlet", 1), side("farfield", 0)
assert left[-1] == top[0] and right[-1] == top[-1], "edges do not meet"
xl = P[left[0], 0] - stations(D_LEFT, G_LEFT, P[left[0], 0] - X_LEFT)     # going left
xr = P[right[0], 0] + stations(D_RIGHT, G_RIGHT, X_RIGHT - P[right[0], 0])
pts, new = list(map(tuple, P)), []


def grow(base, stat, axis):
    """Columns of nodes grown out of a row of existing nodes; returns node ids [station, row]."""
    ids = [np.asarray(base)]
    for s in stat[1:]:
        row = []
        for q in base:
            x = list(pts[q]); x[axis] = s
            row.append(len(pts)); pts.append(tuple(x))
        ids.append(np.array(row))
    return np.array(ids)


L = grow(left, xl, 0)                                                     # [station, along r]
R = grow(right, xr, 0)
base = np.concatenate([L[::-1, -1][:-1], top, R[1:, -1]])                  # bottom edge of the space above, left to right

for B in (L, R):
    for a in range(B.shape[0] - 1):
        for b in range(B.shape[1] - 1):
            c = [B[a, b], B[a + 1, b], B[a + 1, b + 1], B[a, b + 1]]
            p = np.array([pts[q] for q in c])
            area = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
            new.append(c if area > 0 else c[::-1])
pts = np.array(pts)
import gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Verbosity", 1)
g = gmsh.model.geo
v = {int(q): g.addPoint(pts[q, 0], pts[q, 1], 0) for q in base}
low = [g.addLine(v[int(a)], v[int(b)]) for a, b in zip(base[:-1], base[1:])]
c1 = g.addPoint(X_RIGHT, R_TOP, 0); c2 = g.addPoint(X_LEFT, R_TOP, 0)
lr, lt, ll = g.addLine(v[int(base[-1])], c1), g.addLine(c1, c2), g.addLine(c2, v[int(base[0])])
for c in low:
    g.mesh.setTransfiniteCurve(c, 2)                                       # keep the existing edges as they are
g.mesh.setTransfiniteCurve(lr, 22, "Progression", 1.06); g.mesh.setTransfiniteCurve(ll, 22, "Progression", -1.06); g.mesh.setTransfiniteCurve(lt, 36)
sf = g.addPlaneSurface([g.addCurveLoop(low + [lr, lt, ll])])
g.synchronize()
gmsh.option.setNumber("Mesh.Algorithm", 6); gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
gmsh.model.mesh.generate(2); gmsh.model.mesh.optimize("Laplace2D")
ids, xyz, _ = gmsh.model.mesh.getNodes()
xyz = xyz.reshape(-1, 3)[:, :2]
known = {(round(x, 9), round(r, 9)): int(q) for q in base for x, r in [pts[q]]}
num, extra = {}, []
for tag, (x, r) in zip(ids, xyz):
    q = known.get((round(x, 9), round(r, 9)))
    if q is None:
        q = len(pts) + len(extra); extra.append((x, r))
    num[int(tag)] = q
tri = np.array([num[int(q)] for q in gmsh.model.mesh.getElementsByType(2, sf)[1]]).reshape(-1, 3)
outer = {name: np.array([num[int(q)] for q in gmsh.model.mesh.getElementsByType(1, c)[1]]).reshape(-1, 2) for name, c in (("r", lr), ("t", lt), ("l", ll))}
gmsh.finalize()
pts = np.vstack([pts, np.array(extra)])
used = set(map(int, np.unique(tri)))
assert all(int(q) in used for q in base), "gmsh did not keep the edge points"
seg = lambda row: np.array([[row[j], row[j + 1]] for j in range(len(row) - 1)])
M["booster_side"] = np.vstack([M["booster_side"], seg(L[:, 0])])
M["axis"] = np.vstack([M["axis"], seg(R[:, 0])])
M["downstream_outlet"] = np.vstack([seg(L[-1]), outer["l"]])
M["freestream_inlet"] = np.vstack([seg(R[-1]), outer["r"]])
M["farfield"] = outer["t"]

A = np.vstack([Q, np.array(new)])
def areas(C):
    p = pts[C]
    return 0.5 * np.sum(p[:, :, 0] * np.roll(p[:, :, 1], -1, 1) - np.roll(p[:, :, 0], -1, 1) * p[:, :, 1], 1)
tri[areas(tri) < 0] = tri[areas(tri) < 0][:, ::-1]
print(f"{len(Q)} thesis cells + {len(new)} quads + {len(tri)} triangles = {len(A) + len(tri)}; points {n} -> {len(pts)}; negative areas {(areas(A) <= 0).sum() + (areas(tri) <= 0).sum()}")
e3 = np.stack([np.linalg.norm(pts[tri[:, j]] - pts[tri[:, (j + 1) % 3]], axis=1) for j in range(3)], 1)
print(f"triangles: sides {e3.min()*1e3:.2f}..{e3.max()*1e3:.0f} mm, longest/shortest side median {np.median(e3.max(1)/e3.min(1)):.2f}, max {(e3.max(1)/e3.min(1)).max():.1f}")
# every edge belongs to two cells, or to one cell and one boundary
E = np.sort(np.vstack([A[:, [j, (j + 1) % 4]] for j in range(4)] + [tri[:, [j, (j + 1) % 3]] for j in range(3)]), 1)
u, cnt = np.unique(E[:, 0] * len(pts) + E[:, 1], return_counts=True)
B = np.sort(np.vstack(list(M.values())), 1)
bk = np.sort(B[:, 0] * len(pts) + B[:, 1])
print("edges used by more than 2 cells:", (cnt > 2).sum(), "| outer edges = boundary edges:", np.array_equal(np.sort(u[cnt == 1]), bk), "| duplicate points:", len(pts) - len(np.unique(pts.round(10), axis=0)))
with out.open("w") as f:
    f.write("% thesis aerospike mesh (Fluent) with more space around it; x = axis, y = radius [m]\nNDIME= 2\n")
    f.write(f"NELEM= {len(A) + len(tri)}\n" + "".join(f"9 {c[0]} {c[1]} {c[2]} {c[3]} {j}\n" for j, c in enumerate(A))
            + "".join(f"5 {c[0]} {c[1]} {c[2]} {len(A) + j}\n" for j, c in enumerate(tri)))
    f.write(f"NPOIN= {len(pts)}\n" + "".join(f"{x:.12e} {r:.12e} {j}\n" for j, (x, r) in enumerate(pts)))
    f.write(f"NMARK= {len(M)}\n")
    for tag, s in M.items():
        f.write(f"MARKER_TAG= {tag}\nMARKER_ELEMS= {len(s)}\n" + "".join(f"3 {a} {b}\n" for a, b in s))
for tag, s in M.items():
    q = pts[np.unique(s)] * 1e3
    print(f"  {tag:18s} {len(s):5d} edges  x {q[:,0].min():8.1f}..{q[:,0].max():8.1f}  r {q[:,1].min():7.1f}..{q[:,1].max():7.1f} mm")
