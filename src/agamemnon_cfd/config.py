"""Shared physical constants, reference values and paths.

Coordinate system (after geometry prep): flow along +x hitting the face first,
z up, y lateral, origin at the centre of the neck opening in the helmet rim plane.
"""
from pathlib import Path
import os

ROOT = Path(os.environ.get("AGAMEMNON_ROOT", Path(__file__).resolve().parents[2]))
CASE = Path(os.environ.get("AGAMEMNON_CASE", ROOT / "case"))
RESULTS = ROOT / "results"
FIGURES = RESULTS / "figures"
ASSETS = ROOT / "assets"
SOURCE_STL = Path(os.environ.get("AGAMEMNON_STL", ROOT / "geometry" / "agamenonfinal.stl"))
TRISURFACE = CASE / "constant" / "triSurface"

# Flow
RHO = 1.225            # kg/m^3
NU = 1.5e-5            # m^2/s
UINF = 8.0             # m/s
Q_KIN = 0.5 * UINF**2  # kinematic dynamic pressure (OpenFOAM p is p/rho)
Q = RHO * Q_KIN        # Pa

# Geometry
TARGET_HEIGHT = 0.75   # m, overall helmet height incl. crest
AREF = 0.085775        # m^2, frontal area after scaling (geometry.py recomputes it)
LREF = 0.38            # m, body length
PIVOT = (0.0, 0.0, 0.0)  # moment reference: centre of the neck opening
WALLS = ("body", "crest", "spine")

# Averaging window for reported values (iterations)
AVG_START = 700
