# Agamemnon helmet CFD

Is King Agamemnon's helmet from Christopher Nolan's *The Odyssey* aerodynamic?
A steady RANS (k-omega SST) OpenFOAM study at 8 m/s, with Python post-processing, verification/validation studies and the paper figures.

**Result (iterations 700-1200, 23 samples):** C_D = 0.577 ± 0.017 on A = 0.0858 m², drag 1.94 N, 98% pressure drag,
neck pitching moment 0.446 N·m. Drag share body 68% / crest 26% / spine 6%; the crest causes 57% of the moment. Not aerodynamic.

## Layout
```
case/                 OpenFOAM case (system/, constant/, 0.orig/)
src/agamemnon_cfd/    Python package: geometry prep, force integration, stats, separation, wake, figures
studies/              grid convergence, sphere validation, mannequin yaw sweep (study.py)
assets/fonts/         fonts used in figure labels (OFL)
geometry/             put agamenonfinal.stl here (not committed)
results/              summary.json, studies.json, cd_history.csv, forces/, separation.json, wake.json, geometry.json, figures/, logs/
Allrun / Allclean     full pipeline / reset
```

## Run
```bash
pip install -r requirements.txt              # Python >= 3.10
source /usr/share/openfoam/etc/bashrc        # OpenFOAM v1912+ (ESI)
cp /path/to/agamenonfinal.stl geometry/
./Allrun -np 2                               # ~45 min on 2 cores, ~10 GB of ascii time dirs
```
Steps: `prep` (split, scale 0.586 to 0.75 m, rotate so flow is +x) -> blockMesh -> snappyHexMesh (572k cells) ->
simpleFoam 0-700 then 700-1200 writing every 20 -> reconstructPar -> foamToVTK -> `python -m agamemnon_cfd post`.

Individual steps: `PYTHONPATH=src python -m agamemnon_cfd {prep|forces|summary|separation|wake|figures|charts|post}`.
Point at another case/STL with `AGAMEMNON_CASE=...` / `AGAMEMNON_STL=...`. Off-screen rendering on Linux needs `xvfb-run`.

## Verification, validation and yaw studies
```bash
python studies/study.py all      # sphere benchmark, coarse/fine grids, mannequin at 0/30/60/90 deg yaw (~4 h on 2 cores)
python studies/study.py report   # -> results/studies.json (GCI, sphere, yaw table)
```
| Study | Result |
|---|---|
| Grid (273k / 572k / 1.17M cells) | C_D 0.522 / 0.577 / 0.582, extrapolated 0.591, GCI(medium) 3.1%; neck moment GCI 9.5% |
| Sphere, Re_D = 1.1e5 | C_D 0.074, separation ~138 deg: the model behaves as a fully turbulent boundary layer (supercritical sphere) |
| Mannequin, 0/30/60/90 deg yaw | helmet drag 2.6 / 6.3 / 10.5 / 11.6 N; total neck moment 0.75 / 3.1 / 4.1 / 4.1 N m |

## Notes and known limitations
- Forces are integrated in Python (`forces.py`) because the `forces` function object crashes in the Ubuntu-packaged v1912.
  It reproduces the function object's formulas (pressure + wall-function shear); a commented forceCoeffs block is in controlDict.
- Fields are written in ASCII so the post-processor can read them.
- Steady RANS with wall functions (turbulent boundary layer everywhere); simplified mannequin; yaw cases on the medium mesh. See the paper's limitations section.
- Separation (results/separation.json): about 70° at cheek level, about 90° at mid-bowl; the upper bowl (z = 0.32 m) does not separate.

Author: Subhadeep Das (emtypyie), Emtypyie&Co · Visrodeck Technologies
