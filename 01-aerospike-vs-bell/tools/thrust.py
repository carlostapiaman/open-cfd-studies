"""Thrust, mass flow and specific impulse of every finished result in a case folder.

    python tools/thrust.py cases/aerospike_climb

A result is a volume file (vol_solution.vtu or height_XX.Xkm.vtu) with the history file of the same run (history.csv or
height_XX.Xkm.csv). Thrust = what the gas brings in through the engine inlet (momentum + pressure above ambient) minus the
force the gas puts on the walls, both along the axis. This counts the whole jet, wherever it goes, and needs no exit plane.
Needs numpy and pyvista (pip install numpy pyvista)."""
import csv
import re
import sys
from pathlib import Path

import numpy as np
import pyvista as pv

G0 = 9.80665
ISA = {"00.0": 101325, "02.0": 79495, "04.0": 61640, "06.0": 47181, "08.0": 35600, "10.0": 26436, "12.0": 19330, "14.0": 14102, "15.8": 10670}


def inlet_edges(mesh):
    """Point indices of the boundary edges of the engine inlet (chamber_inlet or nozzle_inlet) in an SU2 mesh."""
    lines = mesh.read_text().split("\n")
    for k, line in enumerate(lines):
        if line.startswith("MARKER_TAG=") and line.split("=")[1].strip() in ("chamber_inlet", "nozzle_inlet"):
            n = int(lines[k + 1].split("=")[1])
            return np.array([[int(v) for v in lines[k + 2 + i].split()[1:3]] for i in range(n)])
    sys.exit(f"{mesh}: no chamber_inlet or nozzle_inlet marker")


def one(vtu, hist, edges, pa):
    m = pv.read(vtu)
    xy = np.asarray(m.points)[:, :2]
    p, rho, ux = (np.asarray(m.point_data[n]) for n in ("Pressure", "Density", "Velocity"))
    ux = ux[:, 0]
    mid = lambda a: 0.5 * (a[edges[:, 0]] + a[edges[:, 1]])
    ring = np.pi * np.abs(xy[edges[:, 1], 1] ** 2 - xy[edges[:, 0], 1] ** 2)       # area of each inlet ring (axisymmetric)
    push = float(np.sum((mid(p) - pa + mid(rho) * mid(ux) ** 2) * ring))
    mdot = float(np.sum(mid(rho) * mid(ux) * ring))
    rows = list(csv.reader(open(hist)))
    head = [h.strip().strip('"') for h in rows[0]]
    d = np.array([[float(v) for v in r] for r in rows[1:] if len(r) == len(head)])
    wall = float((d[:, head.index("CFx")] * d[:, head.index("RefForce")])[-200:].mean())   # last 200 iterations
    t = push - wall
    return t, mdot, t / (mdot * G0)


case = Path(sys.argv[1])
edges = inlet_edges(case / "mesh.su2")
print(f"{'result':22s} {'ambient Pa':>10s} {'thrust N':>9s} {'flow kg/s':>10s} {'Isp s':>6s}")
for vtu in sorted(case.glob("height_*km.vtu")) or [case / "vol_solution.vtu"]:
    h = re.search(r"height_(\d\d\.\d)km", vtu.name)
    pa = ISA[h.group(1)] if h else 101325
    hist = vtu.with_suffix(".csv") if h else case / "history.csv"
    t, mdot, isp = one(vtu, hist, edges, pa)
    print(f"{vtu.name:22s} {pa:10d} {t:9.2f} {mdot:10.5f} {isp:6.1f}")
