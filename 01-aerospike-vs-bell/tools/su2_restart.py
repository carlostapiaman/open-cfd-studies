"""Read / write SU2 binary restart files (v7/v8 layout): magic, nFields, nPoints, names, data, metadata."""
import struct
import numpy as np

MAGIC = 535532
NAME = 33          # CGNS_STRING_SIZE


def read(path):
    b = open(path, "rb").read()
    magic, nf, npnt = struct.unpack_from("iii", b, 0)
    assert magic == MAGIC, magic
    # header: 5 ints in v7+ (magic, nFields, nPoints, ...)? find the names by scanning
    off = 5 * 4
    names = [b[off + i * NAME: off + (i + 1) * NAME].split(b"\0")[0].decode() for i in range(nf)]
    if not all(n.isprintable() and n for n in names):
        off = 3 * 4
        names = [b[off + i * NAME: off + (i + 1) * NAME].split(b"\0")[0].decode() for i in range(nf)]
    head_end = off + nf * NAME
    data = np.frombuffer(b, dtype="<f8", count=nf * npnt, offset=head_end).reshape(npnt, nf)
    tail = b[head_end + nf * npnt * 8:]
    head = b[:head_end]
    return {"names": names, "data": data.copy(), "head": head, "tail": tail, "ints": struct.unpack_from("iiiii", b, 0)}


def blank(mesh_su2, names=("x", "y", "Density", "Momentum_x", "Momentum_y", "Energy", "Turb_Kin_Energy", "Omega")):
    """An empty restart for a 2D SU2 mesh (points in the mesh file's order), to be filled field by field."""
    lines = open(mesh_su2).read().splitlines()
    i = next(k for k, l in enumerate(lines) if l.startswith("NPOIN="))
    n = int(lines[i].split("=")[1].split()[0])
    xy = np.array([[float(v) for v in lines[i + 1 + j].split()[:2]] for j in range(n)])
    nf = len(names)
    head = struct.pack("iiiii", MAGIC, nf, n, nf, 0) + b"".join(nm.encode().ljust(NAME, b"\0") for nm in names)
    data = np.zeros((n, nf))
    data[:, :2] = xy
    return {"names": list(names), "data": data, "head": head, "tail": b"", "ints": (MAGIC, nf, n, nf, 0)}


def write(path, r):
    with open(path, "wb") as f:
        f.write(r["head"])
        f.write(np.ascontiguousarray(r["data"], dtype="<f8").tobytes())
        f.write(r["tail"])


if __name__ == "__main__":
    import sys
    r = read(sys.argv[1])
    print("ints", r["ints"], "names", r["names"], "tail bytes", len(r["tail"]))
    d = r["data"]
    for i, n in enumerate(r["names"]):
        print(f"  {n:20s} min {d[:, i].min():12.5g}  max {d[:, i].max():12.5g}  median {np.median(d[:, i]):12.5g}")
