"""Locate boundary-layer separation around the bowl from the sign of the wall shear.

For horizontal bands of the body patch, faces are binned by azimuth phi (0 deg = front
stagnation point, 180 deg = back). The azimuthal shear component tau_phi turns negative
where the flow separates.
"""
import json
import numpy as np

from . import config as C
from .forces import wall_geometry, wall_shear
from .foamio import read_field, patch_values


def run(time, case=C.CASE, heights=(0.15, 0.25, 0.32), band=0.012):
    g = wall_geometry(case); G = g["body"]
    U, _ = read_field(case / str(time) / "U", vector=True)
    p, _ = read_field(case / str(time) / "p")
    _, nbf = read_field(case / str(time) / "nut")
    tau, _ = wall_shear(G, U, patch_values(nbf, "body", G["n"]))
    Cf = G["Cf"]; out = {}
    for zc in heights:
        m = np.abs(Cf[:, 2] - zc) < band
        x, y = Cf[m, 0], Cf[m, 1]
        phi = np.degrees(np.arctan2(np.abs(y), -x)); r = np.hypot(x, y)
        ephi = np.stack([np.sin(np.radians(phi)), np.sign(y) * np.cos(np.radians(phi)), 0 * phi], 1)
        tphi = np.einsum("ij,ij->i", tau[m], ephi); cp = p[G["cell"]][m] / C.Q_KIN
        rows, sep = [], None
        for a in range(0, 180, 10):
            k = (phi >= a) & (phi < a + 10)
            if not k.any():
                continue
            kk = k & (r >= np.percentile(r[k], 60))        # outer skin only
            t, c = float(np.median(tphi[kk])), float(np.median(cp[kk]))
            rows.append(dict(phi=a + 5, tau_phi=t, cp=c))
            if sep is None and a > 20 and t < 0:
                sep = a
        if sep is not None and sep >= 160:          # reversal only at the very back: not a shoulder separation
            sep = None
        peak = max(r["tau_phi"] for r in rows)
        dip = min((r for r in rows if 60 <= r["phi"] <= 120), key=lambda r: r["tau_phi"])
        out[f"z={zc}"] = dict(separation_deg=sep, min_shear_60_120_deg=dip["phi"],
                              min_shear_ratio=dip["tau_phi"] / peak, bins=rows)
        if sep is not None:
            print(f"z = {zc:.2f} m: wall shear reverses (separation) at ~{sep} deg from the front (10 deg bins)")
        else:
            print(f"z = {zc:.2f} m: no reversal; shear dips to {100 * dip['tau_phi'] / peak:.0f}% of peak at ~{dip['phi']} deg, flow stays attached")
    json.dump(out, open(C.RESULTS / "separation.json", "w"), indent=1)
    return out
