"""New start from the previous height's result: density, momentum and energy scaled by p_new / p_old (same temperature and speed)."""
import array
import struct
import sys

src, dst, f = sys.argv[1], sys.argv[2], float(sys.argv[3])
b = bytearray(open(src, "rb").read())
magic, nf, n = struct.unpack_from("iii", b, 0)
assert magic == 535532, magic
off = 5 * 4
names = [bytes(b[off + i * 33:off + (i + 1) * 33]).split(bytes(1))[0].decode() for i in range(nf)]
start = off + nf * 33
d = array.array("d"); d.frombytes(bytes(b[start:start + nf * n * 8]))
for c in ("Density", "Momentum_x", "Momentum_y", "Energy"):
    j = names.index(c)
    d[j::nf] = array.array("d", (v * f for v in d[j::nf]))
b[start:start + nf * n * 8] = d.tobytes()
open(dst, "wb").write(b)
print("scaled by", f, "points", n, "fields", names[:8])
