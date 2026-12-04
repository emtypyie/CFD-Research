"""Wake size (total-pressure deficit area) and recirculation length from foamToVTK output."""
import json
import numpy as np
import pyvista as pv

from . import config as C
from .vtkio import volume


def run(time, stations=(0.6, 1.2, 2.0), threshold=0.9):
    v = volume(time); out = {"threshold_Cpt": threshold, "stations": {}}
    for xx in stations:
        s = v.slice(normal="x", origin=(xx, 0, 0)).compute_cell_sizes(); c = s.cell_data
        cpt = (c["p"] + 0.5 * (c["U"] ** 2).sum(1)) / C.Q_KIN
        m = cpt < threshold; cen = s.cell_centers().points[m]
        a = float(s["Area"][m].sum())
        out["stations"][str(xx)] = dict(area_m2=a, area_over_Aref=a / C.AREF,
                                        y=[float(cen[:, 1].min()), float(cen[:, 1].max())],
                                        z=[float(cen[:, 2].min()), float(cen[:, 2].max())])
        print(f"x = {xx:.1f} m: wake area {a:.3f} m^2 ({a / C.AREF:.2f} x frontal)")
    c = v.slice(normal="y", origin=(0, 0, 0)); u = c.cell_data["U"][:, 0]; pts = c.cell_centers().points
    k = (u < 0) & (pts[:, 0] > 0.15)
    out["recirculation_end_x_m"] = float(pts[k, 0].max()) if k.any() else None
    print(f"recirculation ends at x = {out['recirculation_end_x_m']}")
    json.dump(out, open(C.RESULTS / "wake.json", "w"), indent=1)
    return out
