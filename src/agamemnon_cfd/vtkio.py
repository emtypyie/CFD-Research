"""Load foamToVTK (-legacy) output for a given time."""
import glob
import pyvista as pv

from . import config as C


def _one(pattern):
    hits = sorted(glob.glob(str(pattern)))
    if not hits:
        raise SystemExit(f"no VTK file matching {pattern}; run `foamToVTK -legacy -time <t>` in the case")
    return hits[0]


def volume(time, case=C.CASE):
    return pv.read(_one(case / "VTK" / f"*_{time}.vtk"))


def surface(time, case=C.CASE):
    s = pv.merge([pv.read(_one(case / "VTK" / p / f"*_{time}.vtk")) for p in C.WALLS]).cell_data_to_point_data()
    s["Cp"] = s["p"] / C.Q_KIN
    return s
