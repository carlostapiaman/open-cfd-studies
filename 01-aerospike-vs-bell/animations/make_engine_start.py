"""Aerospike vs bell turning on at sea level, in the layout of the climb movie: both jets (mirrored, same colors as the
climb) on the left, the engine pressure over time on the right. Needs the results of cases/aerospike_engine_start and
bell_engine_start. Writes PNG frames (12 per second) into OUTDIR.
Usage: python animations/make_engine_start.py OUTDIR [picture ...]   (a picture is 0..100, 0 = engine off; without one, all frames)"""
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "tools"))
import su2_restart as sr

R = Path(__file__).resolve().parent.parent / "cases"
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
CASES = {"Aerospike": R / "aerospike_engine_start", "Bell": R / "bell_engine_start"}
DT, RAMP, P0, P1 = 2e-6, 500, 101400.0, 480000.0
COL = {"Aerospike": "#3987e5", "Bell": "#d95926"}
BG, INK, SOFT, GRID = "#0d0d0d", "#ffffff", "#c3c2b7", "#2c2c2a"
X0, X1, Y1, NX, NY = -30.0, 400.0, 76.0, 1440, 254            # jet picture: the same window as the climb movie
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})
MESH = {}


def mesh(name):
    """Points (mm) and triangles of a case's mesh; four-sided cells are cut in two."""
    if name not in MESH:
        t = (CASES[name] / "mesh.su2").read_text().split("\n")
        e = next(k for k, l in enumerate(t) if l.startswith("NELEM")); tri = []
        for l in t[e + 1:e + 1 + int(t[e].split("=")[1])]:
            c = [int(v) for v in l.split()]; tri.append(c[1:4])
            if c[0] == 9: tri.append([c[1], c[3], c[4]])
        p = next(k for k, l in enumerate(t) if l.startswith("NPOIN")); n = int(t[p].split("=")[1].split()[0])
        MESH[name] = (np.array([l.split()[:2] for l in t[p + 1:p + 1 + n]], float) * 1e3, np.array(tri))
    return MESH[name]


def bary(xy, tri, ids, P):
    a, b, c = xy[tri[ids, 0]], xy[tri[ids, 1]], xy[tri[ids, 2]]
    det = (b[:, 1] - c[:, 1]) * (a[:, 0] - c[:, 0]) + (c[:, 0] - b[:, 0]) * (a[:, 1] - c[:, 1])
    w0 = ((b[:, 1] - c[:, 1]) * (P[:, 0] - c[:, 0]) + (c[:, 0] - b[:, 0]) * (P[:, 1] - c[:, 1])) / det
    w1 = ((c[:, 1] - a[:, 1]) * (P[:, 0] - c[:, 0]) + (a[:, 0] - c[:, 0]) * (P[:, 1] - c[:, 1])) / det
    return np.c_[w0, w1, 1 - w0 - w1]


def weights(name, tag, x0, x1, y1, nx, ny):
    """For every pixel: the three mesh points around it and their shares. Worked out once, then kept in OUTDIR."""
    f = OUT / f"cache_{name}_{tag}.npz"
    if f.exists():
        d = np.load(f); return d["idx"], d["w"]
    xy, tri = mesh(name)
    gx, gy = np.meshgrid(np.linspace(x0, x1, nx), np.linspace(.02, y1, ny))
    P = np.c_[gx.ravel(), gy.ravel(), np.zeros(gx.size)]
    g = pv.UnstructuredGrid({pv.CellType.TRIANGLE: tri}, np.c_[xy, np.zeros(len(xy))])
    ids = np.asarray(g.find_containing_cell(P))
    bad = np.flatnonzero(ids < 0)                      # in the body, or exactly on a cell edge: try the nearest cell
    if len(bad):
        near = np.asarray(g.find_closest_cell(P[bad])); ok = bary(xy, tri, near, P[bad]).min(1) > -1e-3
        ids[bad[ok]] = near[ok]
    w = bary(xy, tri, np.maximum(ids, 0), P); w[ids < 0] = np.nan
    idx = tri[np.maximum(ids, 0)]
    np.savez(f, idx=idx, w=w); return idx, w


W = {n: weights(n, "jet", X0, X1, Y1, NX, NY) for n in CASES}
have = [{f.name for f in c.glob("frame_*.dat")} for c in CASES.values()]
NAMES = ["engine_off.dat"] + sorted(have[0] & have[1])
cm = plt.get_cmap("inferno").copy(); cm.set_bad("#5f5e59")


def mach(name, nm):
    """Mach number in the jet window at one saved moment."""
    r = sr.read(CASES[name] / nm); g = lambda n: r["data"][:, r["names"].index(n)]
    rho = g("Density"); u, v, k = g("Momentum_x") / rho, g("Momentum_y") / rho, g("Turb_Kin_Energy")
    p = 0.399 * (g("Energy") - 0.5 * rho * (u * u + v * v) - rho * k)
    M = np.sqrt((u * u + v * v) / (1.399 * np.maximum(p, 1.0) / rho))
    idx, w = W[name]
    return (M[idx] * w).sum(1).reshape(NY, NX)


def engine_bar(t):
    """Engine pressure (bar) at time t (ms): the smooth rise the time run was given."""
    s = np.minimum(np.asarray(t, float) / (RAMP * DT * 1e3), 1)
    return (P0 + (P1 - P0) * s * s * (3 - 2 * s)) / 1e5


def draw(q, path):
    nm = NAMES[q]; t = 0.0 if q == 0 else (int(nm[6:11]) + 1) * DT * 1e3
    fig = plt.figure(figsize=(16, 9), dpi=100, facecolor=BG)
    fig.text(.025, .945, "Aerospike vs bell nozzle: the engine turns on at sea level", fontsize=20, weight="bold", va="center")
    fig.text(.025, .903, "Speed of the exhaust jet while the engine pressure rises from 1 to 4.8 bar in 1 millisecond", fontsize=13, color=SOFT, va="center")
    for j, n in enumerate(CASES):
        a = mach(n, nm)
        ax = fig.add_axes([.025, .49 - j * .405, .632, .375])
        im = ax.imshow(np.vstack([a[::-1], a]), extent=(X0, X1, -Y1, Y1), origin="lower", aspect="auto", cmap=cm, norm=matplotlib.colors.PowerNorm(.7, 0, 3), interpolation="bilinear")
        ax.set_xticks([]); ax.set_yticks([])
        for sp in ax.spines.values(): sp.set_visible(False)
        ax.add_patch(plt.Rectangle((.019, .865), .011, .08, transform=ax.transAxes, color=COL[n]))
        ax.text(.04, .905, n, transform=ax.transAxes, fontsize=18, weight="bold", va="center")
        if j:
            ax.plot([292, 392], [-66, -66], color=SOFT, lw=2); ax.text(342, -61, "100 mm", color=SOFT, fontsize=11, ha="center")
    cax = fig.add_axes([.025, .052, .27, .014]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 1, 2, 3]); cb.outline.set_visible(False)
    cax.tick_params(length=0, labelsize=10)
    fig.text(.305, .058, "Mach number (1 = speed of sound)", fontsize=11, color=SOFT, va="center")
    fig.text(.025, .012, "Simulated in time steps of 2 microseconds. The movie shows one picture every 20 microseconds.", fontsize=10, color=SOFT, va="center")
    fig.text(.685, .935, "Time", fontsize=13, color=SOFT, va="center"); fig.text(.685, .875, f"{t:.2f} ms", fontsize=28, weight="bold", va="center")
    fig.text(.975, .935, "Engine pressure", fontsize=13, color=SOFT, va="center", ha="right"); fig.text(.975, .875, f"{engine_bar(t):.2f} bar", fontsize=28, weight="bold", va="center", ha="right")
    fig.text(.685, .793, "Engine pressure (bar)", fontsize=14, weight="bold", va="center")
    fig.text(.685, .758, "The same rise for both engines", fontsize=11, color=SOFT, va="center")
    ax = fig.add_axes([.712, .135, .263, .585], facecolor=BG)
    tt = np.linspace(0, 2, 401); ax.plot(tt, engine_bar(tt), color=INK, lw=2, alpha=.3)
    ax.plot(tt[tt <= t + 1e-9], engine_bar(tt[tt <= t + 1e-9]), color=INK, lw=2.5, solid_capstyle="round")
    ax.plot([t], [engine_bar(t)], "o", color=INK, ms=11, mec=BG, mew=2, zorder=5)
    ax.set_xlim(-.06, 2.06); ax.set_ylim(0, 5.3); ax.grid(axis="y", color=GRID, lw=1); ax.set_axisbelow(True)
    ax.set_xticks([0, .5, 1, 1.5, 2]); ax.set_xticklabels(["0", "0.5", "1", "1.5", "2"]); ax.set_xlabel("Time (ms)", fontsize=11); ax.set_yticks([0, 1, 2, 3, 4, 5])
    ax.tick_params(length=0, labelsize=11)
    for sp in ax.spines.values(): sp.set_visible(False)
    fig.savefig(path, facecolor=BG); plt.close(fig)


if len(sys.argv) > 2:
    for a in sys.argv[2:]: draw(int(a), OUT / f"try_{a}.png")
else:
    FIRST, LAST = 6, 24                                # the engine-off picture and the last one stay on screen a little longer
    for f in OUT.glob("v_*.png"): f.unlink()
    k = 0
    for q in range(len(NAMES)):
        o = OUT / f"v_{k:04d}.png"; draw(q, o); k += 1
        for _ in range((FIRST if q == 0 else LAST if q == len(NAMES) - 1 else 1) - 1):
            (OUT / f"v_{k:04d}.png").symlink_to(o.name); k += 1
    print(len(NAMES), "pictures,", k, "frames")
