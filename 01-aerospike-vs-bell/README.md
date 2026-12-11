# Aerospike vs bell nozzle

In 2022 my diploma thesis at TU Dresden compared an aerospike and a bell nozzle for a landing burn, simulated in ANSYS Fluent
([thesis, meshes and Fluent cases](https://github.com/carlostapiaman/DiplomaThesis)). This study repeats it with the open-source
solver [SU2](https://su2code.github.io) and goes further: a climb from sea level to 15.8 km and the first 2 milliseconds of the
engine turning on.

![Aerospike and bell jets at 11 km during the climb](media/climb_11km.png)

Videos: [the climb](media/aerospike_vs_bell_climb.mp4), [the engine start](media/aerospike_vs_bell_engine_start.mp4).

## What is simulated

- **Engine:** cold air (293 K) at 4.8 bar in the chamber, the thesis's test condition. Same chamber for both nozzles.
- **Nozzles:** the thesis geometries. The aerospike is truncated and designed for 0.1067 bar (about 15.8 km), the bell for the same pressure ratio.
- **Model:** 2D axisymmetric, steady or time-accurate RANS with the k-omega SST turbulence model, ideal gas with Sutherland viscosity. Settings follow the thesis Fluent set-up where SU2 allows.
- **Space around the nozzle:** the thesis mesh, untouched, with extra cells around it so that the jet and pressure waves can leave (1.5 m downstream, 1.2 m radius).

## Cases

| Folder | What it does | Time on 16 vCPU |
|--------|--------------|-----------------|
| `cases/aerospike_sea_level` | Engine running at sea level, steady. Starts from still air, raises the chamber pressure in steps. | about 30 min |
| `cases/bell_sea_level` | The same for the bell. | 29 min |
| `cases/aerospike_climb` | 8 heights, 2 to 15.8 km (ISA pressures), each started from the one below. Needs `aerospike_sea_level` first. | 52 min |
| `cases/bell_climb` | 9 heights, 0 to 15.8 km. Needs `bell_sea_level` first. | about 1 h |
| `cases/aerospike_engine_start` | The engine turns on at sea level: chamber pressure from 1 to 4.8 bar in 1 ms, followed for 2 ms in steps of 2 microseconds. | 41 min |
| `cases/bell_engine_start` | The same for the bell. | 69 min |

Each case folder holds an `Allrun` script and the SU2 settings in `case.cfg`. `common.sh` downloads SU2 once and unpacks the mesh
from `mesh/`. Each run cost me well under 1 euro on a rented cloud server.

## How to run

You need Linux (Windows: WSL works), an x86 CPU with AVX2 (the prebuilt SU2 binaries need it), `curl`, `xz` and Python 3 with
`numpy`, `pyvista` and `matplotlib` (`pip install numpy pyvista matplotlib`).

```bash
git clone https://github.com/carlostapiaman/open-cfd-studies.git
cd open-cfd-studies/01-aerospike-vs-bell
bash cases/aerospike_sea_level/Allrun          # downloads SU2 8.6.0 into ~/su2 on the first run
bash cases/aerospike_climb/Allrun
python3 tools/thrust.py cases/aerospike_sea_level
python3 tools/thrust.py cases/aerospike_climb
```

To use your own SU2 build, set `SU2_BIN=/path/to/SU2_CFD`. SU2 uses all cores (`-t $(nproc)`).

**Movies:** `python3 animations/make_climb.py frames/` writes the PNG frames of the climb video (needs both sea-level and both
climb cases), `animations/make_engine_start.py` those of the engine-start video. Join them with ffmpeg, for example
`ffmpeg -framerate 20 -i frames/v_%04d.png -vf format=yuv420p -c:v libx264 -crf 16 climb.mp4` (use `-framerate 12` for the engine start).

## Results

**Thrust** = what the gas brings in through the engine inlet (momentum and pressure above ambient) minus the axial force on all
walls. It counts the whole jet and needs no exit plane (`tools/thrust.py`). Isp is thrust divided by mass flow and g0.

| Height (km) | 0 | 2 | 4 | 6 | 8 | 10 | 12 | 14 | 15.8 |
|---|---|---|---|---|---|---|---|---|---|
| Ambient (bar) | 1.013 | 0.795 | 0.616 | 0.472 | 0.356 | 0.264 | 0.193 | 0.141 | 0.107 |
| Aerospike thrust (N) | 28.70 | 30.56 | 32.20 | 33.79 | 35.18 | 36.42 | 37.71 | 38.92 | 39.85 |
| Bell thrust (N) | 24.95 | 26.45 | 28.58 | 31.03 | 33.54 | 35.92 | 37.92 | 39.36 | 40.32 |
| Aerospike Isp (s) | 46.9 | 49.8 | 52.5 | 55.1 | 57.4 | 59.4 | 61.5 | 63.5 | 65.0 |
| Bell Isp (s) | 39.0 | 41.3 | 44.7 | 48.6 | 52.5 | 56.2 | 59.4 | 61.6 | 63.1 |

Mass flow: aerospike 0.0625 kg/s, bell 0.0652 kg/s. At sea level the aerospike gives 15 % more thrust and 20 % more Isp. The bell
catches up in thrust between 10 and 12 km, close to its design pressure; per kilogram of gas the aerospike stays ahead at every height.

**Comparison with the thesis.** On the thesis's own domain, SU2 reproduced the Fluent results of the aerospike cases within about
2 % (thrust -1.2 to -2.3 %, mass flow about -1.1 %), using the thesis's exit-plane thrust formula. Those comparison set-ups are not
in this folder yet. The cases here use a larger domain and the wall-force thrust above, so their numbers are not one-to-one with the
thesis tables.

## Known limits

- **Outside air:** only the pressure changes with height. Air temperature (293 K) and the 30 m/s air stream stay as at sea level; no flight speed.
- **Far jet:** from 10 km up, parts of the jet 100 mm or more behind the nozzle were still changing slowly when the runs stopped. Thrust and the wall forces had settled.
- **Bell at 4 km:** 11 mesh points next to the bell exit show impossible values (Mach far above 5). They are local; the thrust is in line with the heights around it.
- **Different limiter settings:** the bell needed a smaller limiter coefficient (0.0005) and an entropy fix to survive the climb; the aerospike climb used the sea-level settings (0.05). A check at 8 km with the bell's settings changed the aerospike thrust by -0.4 %.
- **Engine start:** each time step does at most 15 inner iterations; in the aerospike run more than half the steps hit that limit, so they are not fully converged. Read it as a qualitative picture of the start-up.
- **Hot spots:** a few points at the nozzle lips reach about 400 to 420 K although the gas enters at 293 K.
- **Climb video:** the solver ran at 9 heights; the pictures between them are fades.
- **Bell climb script:** the bell results above came from the same settings run in two parts; `cases/bell_climb/Allrun` runs the whole chain in one go and has not been run end to end in exactly this form.

## Files

```
common.sh            finds or downloads SU2, unpacks a mesh
mesh/                aerospike.su2.xz, bell.su2.xz (thesis meshes with the extra space), extend.py (how the space was added; needs gmsh)
cases/<case>/        Allrun + case.cfg (+ scale_start.py for the climbs: scales the air to the next height's pressure)
tools/thrust.py      thrust, mass flow and Isp of a case's results
tools/su2_restart.py reads SU2 binary restart files (used by the engine-start movie)
animations/          scripts for the two videos
media/               the two videos
```
