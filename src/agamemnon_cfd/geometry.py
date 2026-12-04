"""Turn the Blender STL into three scaled, oriented CFD wall patches.

Steps: split the mesh into shells -> classify into body / crest / spine ->
scale to TARGET_HEIGHT -> rotate so the face points to -x (flow +x) ->
move the origin to the centre of the neck opening -> write triSurface/*.stl.
Also reports projected frontal (y-z) and side (x-z) areas per patch.
"""
import json
from pathlib import Path

import numpy as np
import trimesh
from matplotlib.path import Path as MPath

from . import config as C

# Source STL: Z up, face toward +Y. Rotation maps old +Y -> new -X (flow +x hits the face).
R_SRC_TO_CFD = np.array([[0, -1, 0], [1, 0, 0], [0, 0, 1]])


def classify(parts):
    """Largest shell = body; small shells low at the back = spine; everything else = crest."""
    body = max(parts, key=lambda p: len(p.faces))
    groups = {"body": [body], "crest": [], "spine": []}
    for p in parts:
        if p is body:
            continue
        c = p.bounds.mean(0)
        (groups["spine"] if (c[1] < -0.28 and c[2] < 1.30) else groups["crest"]).append(p)
    return groups, body


def projected_area(mesh, axes, res=0.001):
    """Rasterised projected area of a triangle mesh on the plane of the two given axes."""
    tri = mesh.vertices[mesh.faces][:, :, axes]
    lo0 = tri.reshape(-1, 2).min(0); hi0 = tri.reshape(-1, 2).max(0)
    n = ((hi0 - lo0) / res).astype(int) + 2
    img = np.zeros(n, bool)
    for t in tri:
        lo = np.floor((t.min(0) - lo0) / res).astype(int); hi = np.ceil((t.max(0) - lo0) / res).astype(int) + 1
        if (hi - lo).prod() <= 4:
            img[lo[0]:hi[0], lo[1]:hi[1]] = True; continue
        a, b = np.mgrid[lo[0]:hi[0], lo[1]:hi[1]]
        pts = np.c_[a.ravel() * res + lo0[0], b.ravel() * res + lo0[1]]
        inside = MPath(t).contains_points(pts, radius=1e-9)
        img[a.ravel()[inside], b.ravel()[inside]] = True
    return img.sum() * res * res


def prepare(stl=C.SOURCE_STL, out=C.TRISURFACE, height=C.TARGET_HEIGHT, areas=True):
    stl = Path(stl); out = Path(out); out.mkdir(parents=True, exist_ok=True)
    if not stl.exists():
        raise SystemExit(f"source STL not found: {stl} (set AGAMEMNON_STL or copy it to geometry/)")
    m = trimesh.load(stl)
    s = height / m.extents[2]
    parts = m.split(only_watertight=False)
    groups, body = classify(parts)
    b = body.bounds
    origin = np.array([(b[0, 0] + b[1, 0]) / 2, (b[0, 1] + b[1, 1]) / 2, b[0, 2]])   # neck opening centre
    info = dict(source=str(stl), source_triangles=int(len(m.faces)), shells=len(parts),
                source_height_m=float(m.extents[2]), scale=float(s), patches={})
    meshes = {}
    for k, v in groups.items():
        g = trimesh.util.concatenate(v)
        g.vertices = ((g.vertices - origin) * s) @ R_SRC_TO_CFD.T
        g.export(out / f"{k}.stl")
        meshes[k] = g
        info["patches"][k] = dict(shells=len(v), triangles=int(len(g.faces)), bounds=np.round(g.bounds, 4).tolist())
    allm = trimesh.util.concatenate(list(meshes.values()))
    info["bounds"] = np.round(allm.bounds, 4).tolist()
    if areas:
        info["frontal_area_m2"] = projected_area(allm, [1, 2])
        info["side_area_m2"] = projected_area(allm, [0, 2], 0.004)
        for k, g in meshes.items():
            info["patches"][k]["frontal_area_m2"] = projected_area(g, [1, 2], 0.002)
            info["patches"][k]["side_area_m2"] = projected_area(g, [0, 2], 0.004)
    C.RESULTS.mkdir(parents=True, exist_ok=True)
    json.dump(info, open(C.RESULTS / "geometry.json", "w"), indent=1)
    print(f"scale {s:.4f}, {len(parts)} shells -> " + ", ".join(f"{k}: {p['shells']}" for k, p in info["patches"].items()))
    if areas:
        print(f"frontal area {info['frontal_area_m2']:.5f} m^2 (config.AREF = {C.AREF})")
    return info
