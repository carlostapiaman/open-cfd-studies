"""Aerospike vs bell during the climb: both jets (mirrored, same colors) and the thrust and Isp charts.
Needs the results of cases/aerospike_sea_level, aerospike_climb and bell_climb. Writes PNG frames (20 per second) into OUTDIR.
Usage: python animations/make_climb.py OUTDIR [moment ...]   (a moment is 0..8 in heights; without one, all frames of the movie)"""
import sys
from pathlib import Path
import matplotlib; matplotlib.use("Agg")
import matplotlib.colors
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv

R = Path(__file__).resolve().parent.parent / "cases"
OUT = Path(sys.argv[1]); OUT.mkdir(parents=True, exist_ok=True)
KM = [0, 2, 4, 6, 8, 10, 12, 14, 15.8]
PA = [101325, 79495, 61640, 47181, 35600, 26436, 19330, 14102, 10670]
# from tools/thrust.py on each case's results
THRUST = {"Aerospike": [28.70, 30.56, 32.20, 33.79, 35.18, 36.42, 37.71, 38.92, 39.85], "Bell": [24.95, 26.45, 28.58, 31.03, 33.54, 35.92, 37.92, 39.36, 40.32]}
ISP = {"Aerospike": [46.9, 49.8, 52.5, 55.1, 57.4, 59.4, 61.5, 63.5, 65.0], "Bell": [39.0, 41.3, 44.7, 48.6, 52.5, 56.2, 59.4, 61.6, 63.1]}
COL = {"Aerospike": "#3987e5", "Bell": "#d95926"}
BG, PANEL, INK, SOFT, GRID = "#0d0d0d", "#1a1a19", "#ffffff", "#c3c2b7", "#2c2c2a"
X0, X1, Y1 = -30.0, 400.0, 76.0
NX, NY = 1440, 254
plt.rcParams.update({"font.family": "DejaVu Sans", "text.color": INK, "axes.labelcolor": SOFT, "xtick.color": SOFT, "ytick.color": SOFT})


def field(name, i):
    f = OUT / f"cache_{name}_{i}.npy"
    if f.exists(): return np.load(f)
    if name == "Aerospike": v = R / (f"aerospike_climb/height_{KM[i]:04.1f}km.vtu" if i else "aerospike_sea_level/vol_solution.vtu")
    else: v = R / f"bell_climb/height_{KM[i]:04.1f}km.vtu"
    m = pv.read(v)
    g = pv.ImageData(dimensions=(NX, NY, 1), spacing=((X1 - X0) / (NX - 1) * 1e-3, (Y1 - .02) / (NY - 1) * 1e-3, 1.0), origin=(X0 * 1e-3, .02e-3, 0.0))
    s = g.sample(m)
    a = np.where(np.asarray(s["vtkValidPointMask"], bool), np.asarray(s["Mach"]), np.nan).reshape(NY, NX)
    np.save(f, a); return a


F = {n: [field(n, i) for i in range(9)] for n in COL}
cm = plt.get_cmap("inferno").copy(); cm.set_bad("#5f5e59")


def draw(t, path):
    k = min(int(t), 7); w = t - k; h = np.interp(t, range(9), KM); pa = np.interp(t, range(9), PA)
    fig = plt.figure(figsize=(16, 9), dpi=100, facecolor=BG)
    fig.text(.025, .945, "Aerospike vs bell nozzle: climbing from the ground to 15.8 km", fontsize=20, weight="bold", va="center")
    fig.text(.025, .903, "Speed of the exhaust jet, same engine pressure (4.8 bar)", fontsize=13, color=SOFT, va="center")
    for j, n in enumerate(("Aerospike", "Bell")):
        ax = fig.add_axes([.025, .49 - j * .405, .632, .375])
        a = (1 - w) * F[n][k] + w * F[n][k + 1]
        im = ax.imshow(np.vstack([a[::-1], a]), extent=(X0, X1, -Y1, Y1), origin="lower", aspect="auto", cmap=cm, norm=matplotlib.colors.PowerNorm(.7, 0, 4.5), interpolation="bilinear")
        ax.set_xticks([]); ax.set_yticks([])
        for s in ax.spines.values(): s.set_visible(False)
        ax.add_patch(plt.Rectangle((.019, .865), .011, .08, transform=ax.transAxes, color=COL[n]))
        ax.text(.04, .905, n, transform=ax.transAxes, fontsize=18, weight="bold", va="center")
        ax.text(.981, .905, f"{np.interp(t, range(9), THRUST[n]) + 1e-6:.1f} N", transform=ax.transAxes, fontsize=20, weight="bold", va="center", ha="right")
        if j:
            ax.plot([292, 392], [-66, -66], color=SOFT, lw=2); ax.text(342, -61, "100 mm", color=SOFT, fontsize=11, ha="center")
    cax = fig.add_axes([.025, .052, .27, .014]); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 1, 2, 3, 4]); cb.outline.set_visible(False)
    cax.tick_params(length=0, labelsize=10)
    fig.text(.305, .058, "Mach number (1 = speed of sound)", fontsize=11, color=SOFT, va="center")
    fig.text(.025, .012, "Simulated at 9 heights. Between them the picture only fades from one to the next.", fontsize=10, color=SOFT, va="center")
    fig.text(.685, .935, "Height", fontsize=13, color=SOFT, va="center"); fig.text(.685, .875, f"{h:.1f} km", fontsize=28, weight="bold", va="center")
    fig.text(.975, .935, "Outside air pressure", fontsize=13, color=SOFT, va="center", ha="right"); fig.text(.975, .875, f"{pa/1e5:.2f} bar", fontsize=28, weight="bold", va="center", ha="right")
    for d, title, lim, b, fmt in ((THRUST, "Thrust (newton)", (22, 43), .475, "{:.1f}"), (ISP, "Specific impulse, Isp (seconds)", (35, 69), .07, "{:.0f}")):
        ax = fig.add_axes([.712, b, .263, .295], facecolor=BG)
        fig.text(.685, b + .318, title, fontsize=14, weight="bold", va="center")
        for n in COL:
            ax.plot(KM, d[n], color=COL[n], lw=2, alpha=.3)
            xs = [q for q in KM if q <= h]; ax.plot(xs + [h], d[n][:len(xs)] + [np.interp(h, KM, d[n])], color=COL[n], lw=2.5, solid_capstyle="round")
            ax.plot([h], [np.interp(h, KM, d[n])], "o", color=COL[n], ms=11, mec=BG, mew=2, zorder=5)
        dy = (lim[1] - lim[0]) * .085
        ax.text(2.6, np.interp(2.6, KM, d["Aerospike"]) + dy * 1.5, "Aerospike", color=INK, fontsize=12, ha="center", va="center")
        ax.text(5.4, np.interp(5.4, KM, d["Bell"]) - dy * 1.3, "Bell", color=INK, fontsize=12, ha="left", va="center")
        ax.set_xlim(-.4, 16.4); ax.set_ylim(*lim); ax.grid(axis="y", color=GRID, lw=1); ax.set_axisbelow(True)
        ax.set_xticks([0, 4, 8, 12, 15.8]); ax.set_xticklabels(["0", "4", "8", "12", "15.8"]); ax.set_xlabel("Height (km)", fontsize=11); ax.locator_params(axis="y", nbins=5)
        ax.tick_params(length=0, labelsize=11)
        for s in ax.spines.values(): s.set_visible(False)
    fig.savefig(path, facecolor=BG); plt.close(fig)


if len(sys.argv) > 2:
    for a in sys.argv[2:]: draw(float(a), OUT / f"try_{a}.png")
else:
    FPS, HOLD, FADE = 20, 14, 10
    ts = []
    for i in range(9):
        ts += [float(i)] * (HOLD if i < 8 else 40)
        if i < 8: ts += [i + 3 * (u := q / (FADE + 1)) ** 2 - 2 * u ** 3 for q in range(1, FADE + 1)]
    for f in OUT.glob("v_*.png"): f.unlink()
    prev = None
    for q, t in enumerate(ts):
        o = OUT / f"v_{q:04d}.png"
        if prev and prev[0] == t: o.symlink_to(prev[1].name)
        else: draw(t, o); prev = (t, o)
    print(len(ts), "frames", len(ts) / FPS, "s")
