# Is Agamemnon's helmet aerodynamic?

**A CFD study of the crested helmet of King Agamemnon from Christopher Nolan's *The Odyssey*.**

[![OpenFOAM](https://img.shields.io/badge/OpenFOAM-v1912%20(ESI)-0b4f9c)](https://www.openfoam.com)
[![Python](https://img.shields.io/badge/python-3.10%2B-3776ab)](https://www.python.org)
[![License: MIT](https://img.shields.io/badge/license-MIT-green)](LICENSE)

This repository contains everything needed to reproduce the paper's results: the OpenFOAM case, a Python
post-processing package, the verification and validation studies, and every number and figure reported.

<p align="center">
  <img src="results/figures/cp_views.png" width="900" alt="Surface pressure coefficient on the helmet from three views">
  <br><em>Surface pressure coefficient at 8 m/s: red is stagnation on the face guard and crest edge, blue is suction.</em>
</p>

## The answer

**No.** At 8 m/s the helmet behaves as a classic bluff body.

| Quantity (isolated helmet, 8 m/s, head-on) | Value |
|---|---|
| Drag coefficient, C_D (on frontal area 0.0858 m²) | **0.577 ± 0.017** (±3.1% grid uncertainty) |
| Drag force | 1.94 N |
| Share of drag from pressure (vs friction) | 98% |
| Boundary-layer separation around the bowl | ~90° from the face (~70° at cheek level) |
| Backward pitching moment on the neck | 0.446 N·m |
| Drag split: bowl + face guard / crest / spine | 68% / 26% / 6% |
| Neck-moment split: bowl / crest / spine | 44% / 57% / ≈0% |

The crest causes a quarter of the drag but more than half of the neck moment, because it sits high above the neck.
With a wearer and a crosswind it dominates the loads: at 60° yaw the neck moment is **5.5× the head-on value**.

<p align="center">
  <img src="results/figures/centreplane_U.png" width="49%" alt="Streamwise velocity on the centre plane">
  <img src="results/figures/wake_sections.png" width="49%" alt="Wake cross-sections of total-pressure coefficient">
  <br><em>Left: streamwise velocity on the centre plane (blue = reversed flow). Right: the two-lobed wake 0.6 m and 1.2 m downstream.</em>
</p>

## Method

| | |
|---|---|
| Geometry | Blender model, 1.42M triangles in 2,783 shells, split into `body`, `crest` and `spine` wall patches; scaled to 0.75 m overall height |
| Domain | 6.0 × 2.5 × 2.6 m virtual wind tunnel, 1.3% blockage |
| Mesh | blockMesh + snappyHexMesh, 572,286 cells (94.5% hex), 6.25 mm surface cells |
| Flow | Incompressible air, U = 8 m/s, Re = 3.4×10⁵ (length) / 1.1×10⁵ (width) |
| Model | Steady RANS, k-ω SST, standard wall functions (mean y⁺ 21–36) |
| Solver | simpleFoam (SIMPLEC), linear-upwind U, upwind k/ω, GAMG pressure |
| Averaging | 23 saved solutions, iterations 700–1,200 |
| Forces | Pressure + wall-shear integration per patch in Python (`src/agamemnon_cfd/forces.py`); moments about the neck-opening centre |

```mermaid
flowchart LR
    A[agamenonfinal.stl] -->|prep| B[body / crest / spine STLs]
    B --> C[blockMesh + snappyHexMesh]
    C --> D[simpleFoam<br/>0 to 1200 iterations]
    D --> E[forces + summary]
    D --> F[separation + wake]
    D --> G[figures + charts]
```

## Repository layout

```
case/                  OpenFOAM case: system/, constant/, 0.orig/
src/agamemnon_cfd/     Python package
  geometry.py            split, scale and orient the STL; projected areas
  forces.py              force and moment integration from saved fields
  stats.py               convergence-window averages -> summary.json
  separation.py          separation angle from wall-shear sign
  wake.py                wake area and recirculation length
  figures.py             paper figures and charts
  foamio.py, vtkio.py    ASCII OpenFOAM and VTK readers
studies/study.py       grid convergence, sphere validation, yaw sweep
results/               every reported number, figure and log (see below)
assets/fonts/          fonts used in figure labels (SIL OFL)
geometry/              place the source STL here (not committed, 71 MB)
Allrun / Allclean      full pipeline / reset the case
```

## Reproducing the results

**Requirements:** OpenFOAM v1912 or newer (ESI/openfoam.com), Python 3.10+, and `xvfb-run` for off-screen rendering on headless Linux.

```bash
git clone https://github.com/emtypyie/CFD-Research && cd CFD-Research
pip install -r requirements.txt
source /usr/share/openfoam/etc/bashrc         # or your OpenFOAM install's etc/bashrc
cp /path/to/agamenonfinal.stl geometry/
./Allrun -np 2                                # about 45 min on 2 cores
```

`Allrun` prepares the geometry, meshes, solves in two stages (iterations 0–700 settling, then 700–1,200 sampled every 20),
reconstructs, exports VTK and runs the full post-processing. Results land in `results/`.

Run individual steps with:

```bash
export PYTHONPATH=$PWD/src
python -m agamemnon_cfd prep         # STL -> case/constant/triSurface + results/geometry.json
python -m agamemnon_cfd forces       # forces for every saved time -> results/forces/
python -m agamemnon_cfd summary      # averages -> results/summary.json, cd_history.csv
python -m agamemnon_cfd separation   # -> results/separation.json
python -m agamemnon_cfd wake         # -> results/wake.json
python -m agamemnon_cfd figures      # -> results/figures/
python -m agamemnon_cfd charts
python -m agamemnon_cfd post         # all of the above after a solve
```

Use `AGAMEMNON_CASE=/path/to/case` or `AGAMEMNON_STL=/path/to/file.stl` to point elsewhere. `./Allclean` resets the case.

## Verification and validation

```bash
python studies/study.py all       # 7 cases, about 4 h on 2 cores
python studies/study.py report    # -> results/studies.json
```

**Grid convergence** (Celik et al. 2008, order capped at 2):

| Mesh | Cells | C_D | Neck moment (N·m) |
|---|---|---|---|
| Coarse | 272,637 | 0.522 | 0.412 |
| Medium (reported) | 572,286 | 0.577 | 0.446 |
| Fine | 1,168,620 | 0.582 | 0.460 |
| Extrapolated | — | 0.591 | 0.481 |
| GCI, medium mesh | — | **3.1%** | **9.5%** |

**Sphere benchmark** (D = 0.209 m, Re_D = 1.1×10⁵, identical settings): C_D = 0.074 with separation at about 138°.
Experiments at this Reynolds number give C_D ≈ 0.46 with separation near 80°. The model therefore behaves as a fully
turbulent boundary layer, like a sphere past the drag crisis. The helmet still separates at about 90° in the same model,
so its separation is set by its sharp edges, and its drag is best read as a lower bound.

**Wearer and crosswind** (head-and-shoulders mannequin; loads on the helmet only):

| Yaw | Drag (N) | Side force (N) | Neck moment (N·m) |
|---|---|---|---|
| 0° | 2.58 | 0.75 | 0.75 |
| 30° | 6.27 | 5.62 | 3.08 |
| 60° | 10.52 | 3.99 | 4.11 |
| 90° | 11.55 | 0.55 | 4.08 |

<p align="center">
  <img src="results/figures/chart_yaw.png" width="700" alt="Helmet force and neck moment versus yaw angle">
</p>

## Output files

| File | Contents |
|---|---|
| `results/summary.json` | Averaged forces, coefficients, moments and per-component shares |
| `results/cd_history.csv` | C_D, C_L, C_S, F_x and M_y at every saved iteration |
| `results/forces/forces_<iter>.json` | Full per-patch force and moment breakdown at each iteration |
| `results/studies.json` | Grid-convergence, sphere and yaw-sweep results |
| `results/geometry.json` | Shell counts, scale factor, frontal and side areas per patch |
| `results/separation.json` | Wall-shear and C_p versus angle around the bowl at three heights |
| `results/wake.json` | Wake area at 0.6, 1.2 and 2.0 m; recirculation length |
| `results/figures/` | All paper figures and charts |
| `results/logs/` | blockMesh, snappyHexMesh, checkMesh and simpleFoam logs |

## Limitations

- **Steady RANS.** It captures the mean wake but not vortex-shedding frequencies or peak gust loads.
- **Turbulent boundary layer everywhere.** k-ω SST with wall functions misses laminar separation on smooth surfaces (see the sphere benchmark). A transition model (k-ω SST-LM) on a wall-resolved mesh would address this.
- **Simplified wearer.** The mannequin is a geometric bust without arms or hair; the yaw cases use the medium mesh only.
- **Crest bristles.** Strands thinner than 6.25 mm are not resolved individually, so the crest behaves as a semi-solid fan.
- **Python force integration.** The `forces` function object crashes in the Ubuntu-packaged OpenFOAM v1912, so forces are integrated from the saved fields using the same formulas. A ready-to-use `forceCoeffs` block is commented in `case/system/controlDict` for builds where it works. Fields are written in ASCII for this reason.

## Citation

If you use this code or data, please cite:

```bibtex
@software{das2026agamemnon,
  author  = {Das, Subhadeep},
  title   = {Agamemnon helmet CFD: OpenFOAM case, post-processing code and results},
  year    = {2026},
  version = {1.1.0},
  url     = {https://github.com/emtypyie/CFD-Research}
}
```

Machine-readable metadata is in [`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json).

## License

Code and data: [MIT](LICENSE). Fonts in `assets/fonts/`: SIL Open Font License (see the included licence files).

*The Odyssey* and its designs belong to their respective owners. This is an independent technical study of a fan-made
3D model and is not affiliated with or endorsed by the film's makers.

---

**Subhadeep Das** ("emtypyie") · Emtypyie&Co · Visrodeck Technologies · [ORCID 0009-0008-8412-6239](https://orcid.org/0009-0008-8412-6239)
