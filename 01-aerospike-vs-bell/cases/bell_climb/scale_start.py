"""New start for the next height: only the outside air is thinned to p_new / p_old (same temperature and speed).
The gas inside the engine and the bell keeps its state (the chamber pressure does not change with height); along the jet the
factor goes smoothly from 1 at the bell's exit to p_new / p_old 10 mm behind it."""
import array
import struct
import sys

src, dst, f = sys.argv[1], sys.argv[2], float(sys.argv[3])
XE, RE = 16.125e-3, 9.5e-3        # bell exit


def factor(x, r):
    if x < 3.3e-3:
        return 1.0 if r < 20e-3 else f                                    # chamber and throat; the booster lies between
    if x <= XE:
        return 1.0 if r < 8.4e-3 + (x - 3.3e-3) / (XE - 3.3e-3) * 1.1e-3 else f     # line through the middle of the bell's wall
    if r > RE:
        return f
    t = min((x - XE) / 10e-3, 1.0)
    return 1.0 + (f - 1.0) * t * t * (3 - 2 * t)


b = bytearray(open(src, "rb").read())
magic, nf, n = struct.unpack_from("iii", b, 0)
assert magic == 535532, magic
off = 5 * 4
names = [bytes(b[off + i * 33:off + (i + 1) * 33]).split(bytes(1))[0].decode() for i in range(nf)]
start = off + nf * 33
d = array.array("d"); d.frombytes(bytes(b[start:start + nf * n * 8]))
jx, jy = names.index("x"), names.index("y")
cols = [names.index(c) for c in ("Density", "Momentum_x", "Momentum_y", "Energy")]
kept = 0
for i in range(n):
    w = factor(d[i * nf + jx], d[i * nf + jy])
    kept += w == 1.0
    for j in cols:
        d[i * nf + j] *= w
b[start:start + nf * n * 8] = d.tobytes()
open(dst, "wb").write(b)
print("outside air scaled by", f, "points", n, "kept", kept)
