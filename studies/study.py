"""Verification / validation / yaw studies built from the main case.

  python studies/study.py make  <name> [--bg 0.1] [--geom helmet|sphere] [--mannequin] [--yaw 0] [--end 600]
  python studies/study.py run   <name> [-np 2]
  python studies/study.py all                       # the full study list below, sequentially
  python studies/study.py report                    # GCI, sphere validation, yaw table -> results/studies.json

Each study case lives in studies/cases/<name>/. Forces are sampled every --every iterations from
--from to --end and averaged; only the last time directory is kept on disk.
"""
import argparse, json, math, shutil, subprocess, sys
from pathlib import Path

import numpy as np
import trimesh

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from agamemnon_cfd import config as C            # noqa: E402
from agamemnon_cfd.forces import forces_at       # noqa: E402
from agamemnon_cfd.geometry import projected_area  # noqa: E402

CASES = ROOT / "studies" / "cases"
BASE_TRI = Path(__import__("os").environ.get("AGAMEMNON_TRI", C.TRISURFACE))
DOMAIN = ((-1.5, 4.5), (-1.25, 1.25), (-1.0, 1.6))
SPHERE_D = 0.209          # helmet width -> same Re_D = 1.1e5
SPHERE_C = (0.0, 0.0, 0.33)

STUDIES = [  # name, kwargs
    ("sphere_m", dict(geom="sphere", bg=0.1)),
    ("helmet_coarse", dict(bg=0.13)),
    ("helmet_fine", dict(bg=0.077)),
    ("man_yaw00", dict(mannequin=True, yaw=0)),
    ("man_yaw30", dict(mannequin=True, yaw=30)),
    ("man_yaw60", dict(mannequin=True, yaw=60)),
    ("man_yaw90", dict(mannequin=True, yaw=90)),
]


def rotz(deg):
    a = math.radians(deg)
    return np.array([[math.cos(a), -math.sin(a), 0], [math.sin(a), math.cos(a), 0], [0, 0, 1]])


def mannequin():
    """Head-neck-shoulders bust: the helmet's closing volume is the head; neck + torso standing on the floor."""
    neck = trimesh.creation.cylinder(radius=0.055, height=0.22, sections=48)
    neck.apply_translation((0.02, 0, -0.08))
    torso = trimesh.creation.cylinder(radius=1.0, height=0.95, sections=64)
    torso.apply_scale((0.12, 0.21, 1.0)); torso.apply_translation((0.03, 0, -0.20 - 0.475 - 0.0))
    shoulders = trimesh.creation.icosphere(subdivisions=4, radius=1.0)
    shoulders.apply_scale((0.12, 0.21, 0.08)); shoulders.apply_translation((0.03, 0, -0.20))
    return trimesh.util.concatenate([neck, torso, shoulders])


def make(name, bg=0.1, geom="helmet", mannequin_on=False, yaw=0.0, end=600, start=300, every=50):
    d = CASES / name
    if d.exists():
        shutil.rmtree(d)
    shutil.copytree(C.CASE / "system", d / "system")
    shutil.copytree(C.CASE / "0.orig", d / "0")
    (d / "constant" / "triSurface").mkdir(parents=True)
    for f in ("transportProperties", "turbulenceProperties"):
        shutil.copy(C.CASE / "constant" / f, d / "constant" / f)
    R = rotz(yaw)
    surfaces = {}
    if geom == "sphere":
        s = trimesh.creation.icosphere(subdivisions=6, radius=SPHERE_D / 2); s.apply_translation(SPHERE_C)
        surfaces["sphere"] = s
    else:
        for w in C.WALLS:
            m = trimesh.load(BASE_TRI / f"{w}.stl"); m.vertices = m.vertices @ R.T; surfaces[w] = m
    if mannequin_on:
        m = mannequin(); m.vertices = m.vertices @ R.T; surfaces["mannequin"] = m
    for k, m in surfaces.items():
        m.export(d / "constant" / "triSurface" / f"{k}.stl")
    walls = ["sphere"] if geom == "sphere" else list(C.WALLS)
    aref = math.pi * SPHERE_D ** 2 / 4 if geom == "sphere" else projected_area(
        trimesh.util.concatenate([surfaces[w] for w in walls]), [1, 2], 0.002)
    # blockMesh resolution from background cell size
    n = [max(4, round((b - a) / bg)) for a, b in DOMAIN]
    bm = (d / "system" / "blockMeshDict").read_text()
    import re
    bm = re.sub(r"\(\d+ \d+ \d+\) simpleGrading", f"({n[0]} {n[1]} {n[2]}) simpleGrading", bm)
    (d / "system" / "blockMeshDict").write_text(bm)
    sh = (d / "system" / "snappyHexMeshDict").read_text()
    geo = "".join(f" {k}.stl {{type triSurfaceMesh; name {k};}}\n" for k in surfaces)
    sh = re.sub(r" body\.stl.*?spine\.stl \{type triSurfaceMesh; name spine;\}\n", geo, sh, flags=re.S)
    lev = "".join(f" {k} {{level ({3 if k == 'mannequin' else 4} {3 if k == 'mannequin' else 4}); patchInfo{{type wall;}}}}" for k in surfaces)
    sh = re.sub(r"refinementSurfaces \{.*?\} \}\n", "refinementSurfaces {" + lev + " }\n", sh, flags=re.S)
    # keep the seed point off cell faces for any background size
    sh = re.sub(r"locationInMesh \([^)]*\)", "locationInMesh (-1.2345 0.9137 1.2713)", sh)
    if mannequin_on or yaw:                        # side-on helmet + shoulders need wider refinement boxes
        sh = sh.replace("min (-0.45 -0.22 -0.15); max (0.9 0.22 0.78)", "min (-0.45 -0.40 -0.35); max (0.9 0.40 0.78)")
        sh = sh.replace("min (-0.6 -0.4 -0.3); max (2.5 0.4 0.95)", "min (-0.6 -0.55 -0.5); max (2.5 0.55 0.95)")
    (d / "system" / "snappyHexMeshDict").write_text(sh)
    wall_re = "(" + "|".join(surfaces) + ")"
    for f in (d / "0").iterdir():
        f.write_text(f.read_text().replace('"(body|crest|spine)"', f'"{wall_re}"'))
    cd = (d / "system" / "controlDict").read_text()
    cd = re.sub(r"\nendTime\s+\d+;", f"\nendTime           {end};", cd)
    cd = re.sub(r"\nwriteInterval\s+\d+;", f"\nwriteInterval     {every};", cd)
    (d / "system" / "controlDict").write_text(cd)
    meta = dict(name=name, bg=bg, geom=geom, mannequin=mannequin_on, yaw=yaw, end=end, start=start, every=every,
                walls=walls, aref=aref, cells_blockMesh=n)
    json.dump(meta, open(d / "study.json", "w"), indent=1)
    print(f"made {name}: background {n}, Aref {aref:.4f} m^2, surfaces {list(surfaces)}")
    return d


def sh(cmd, cwd, log):
    with open(cwd / log, "w") as f:
        r = subprocess.run(["bash", "-lc", f"source /usr/share/openfoam/etc/bashrc >/dev/null 2>&1; {cmd}"], cwd=cwd, stdout=f, stderr=subprocess.STDOUT)
    if r.returncode:
        raise SystemExit(f"{cmd} failed in {cwd}, see {log}")


def run(name, np_=2):
    d = CASES / name; meta = json.load(open(d / "study.json"))
    sh("blockMesh", d, "log.blockMesh")
    sh("snappyHexMesh -overwrite", d, "log.snappyHexMesh")
    sh("checkMesh", d, "log.checkMesh")
    sh("foamFormatConvert", d, "log.foamFormatConvert")
    sh("decomposePar -force", d, "log.decomposePar")
    sh(f"mpirun --allow-run-as-root --oversubscribe -np {np_} simpleFoam -parallel", d, "log.simpleFoam")
    sh("reconstructPar", d, "log.reconstructPar")
    times = sorted([p.name for p in d.iterdir() if p.name.replace(".", "").isdigit() and float(p.name) >= meta["start"]], key=float)
    out = {}
    for t in times:
        r = forces_at(t, d, aref=meta["aref"], walls=tuple(meta["walls"]),
                      pivot=SPHERE_C if meta["geom"] == "sphere" else C.PIVOT)
        out[t] = r
    json.dump(out, open(d / "forces.json", "w"))
    cells = int(next(l.split()[-1] for l in open(d / "log.checkMesh") if l.strip().startswith("cells:")))
    meta["cells"] = cells; json.dump(meta, open(d / "study.json", "w"), indent=1)
    last = times[-1]
    sh(f"foamToVTK -legacy -time {last}", d, "log.foamToVTK")
    for p in list(d.iterdir()):                    # free disk: keep only the last time
        if (p.name.replace(".", "").isdigit() and p.name not in ("0", last)) or p.name.startswith("processor"):
            shutil.rmtree(p)
    cd = np.array([r["total"]["Cd"] for r in out.values()])
    print(f"{name}: {cells} cells, Cd = {cd.mean():.4f} +/- {cd.std():.4f} over {len(cd)} samples")


def _mean(name, fn):
    F = json.load(open(CASES / name / "forces.json"))
    v = np.array([fn(r) for r in F.values()]); return float(v.mean()), float(v.std())


def report():
    out = {}
    # --- grid convergence (Celik et al. 2008 GCI) on Cd and neck moment, helmet alone ---
    g = [("helmet_fine", None), ("helmet_medium", None), ("helmet_coarse", None)]
    N = {"helmet_fine": json.load(open(CASES / "helmet_fine" / "study.json"))["cells"],
         "helmet_medium": 572286,
         "helmet_coarse": json.load(open(CASES / "helmet_coarse" / "study.json"))["cells"]}
    med = json.load(open(C.RESULTS / "summary.json"))
    vals = {"Cd": {"helmet_medium": med["Cd"]["mean"]}, "My": {"helmet_medium": med["My"]["mean"]}}
    for k in ("helmet_fine", "helmet_coarse"):
        vals["Cd"][k] = _mean(k, lambda r: r["total"]["F"][0])[0] / (C.Q * C.AREF)   # same reference area for all grids
        vals["My"][k] = _mean(k, lambda r: r["total"]["M"][1])[0]
    h = {k: (1.0 / N[k]) ** (1 / 3) for k in N}
    r21 = h["helmet_medium"] / h["helmet_fine"]; r32 = h["helmet_coarse"] / h["helmet_medium"]
    gci = {}
    for q in ("Cd", "My"):
        f1, f2, f3 = vals[q]["helmet_fine"], vals[q]["helmet_medium"], vals[q]["helmet_coarse"]
        e21, e32 = f2 - f1, f3 - f2
        s = np.sign(e32 / e21) if e21 != 0 else 1.0
        p = 2.0
        if e21 != 0 and e32 != 0 and s > 0:            # monotonic: iterate for observed order
            for _ in range(50):
                qp = math.log((r21 ** p - s) / (r32 ** p - s))
                p = abs(math.log(abs(e32 / e21)) + qp) / math.log(r21)
        p_obs = p
        p = min(p, 2.0)        # cap at the scheme's formal order (conservative, Roache)
        f_ext = (r21 ** p * f1 - f2) / (r21 ** p - 1)
        gci_fine = 1.25 * abs((f1 - f2) / f1) / (r21 ** p - 1)
        gci[q] = dict(fine=f1, medium=f2, coarse=f3, monotonic=bool(s > 0), observed_order=p_obs, order_used=p, extrapolated=f_ext,
                      GCI_fine_pct=100 * gci_fine, GCI_medium_pct=100 * gci_fine * r21 ** p)
    out["grid"] = dict(cells=N, r21=r21, r32=r32, **gci)
    # --- sphere validation ---
    cd, sd = _mean("sphere_m", lambda r: r["total"]["Cd"])
    out["sphere"] = dict(Re=C.UINF * SPHERE_D / C.NU, Cd=cd, Cd_std=sd, cells=json.load(open(CASES / "sphere_m" / "study.json"))["cells"])
    # --- yaw sweep with mannequin (helmet loads only) ---
    yaw = {}
    for name, kw in STUDIES:
        if not name.startswith("man_") or not (CASES / name / "forces.json").exists():
            continue
        meta = json.load(open(CASES / name / "study.json")); a = math.radians(meta["yaw"])
        F = json.load(open(CASES / name / "forces.json"))
        Fw = np.array([r["total"]["F"] for r in F.values()]).mean(0)
        Mw = np.array([r["total"]["M"] for r in F.values()]).mean(0)
        Rinv = rotz(-meta["yaw"])                    # wind axes -> helmet axes
        Mh = Rinv @ Mw
        comp = {w: float(np.mean([r[w]["Fp"][0] + r[w]["Fv"][0] for r in F.values()])) for w in C.WALLS}
        yaw[meta["yaw"]] = dict(cells=meta["cells"], drag_N=Fw[0], side_N=Fw[1], lift_N=Fw[2], Aproj=meta["aref"],
                                Cd_own_area=Fw[0] / (C.Q * meta["aref"]), Cd_frontal0=Fw[0] / (C.Q * C.AREF),
                                M_roll_Nm=Mh[0], M_pitch_Nm=Mh[1], M_yaw_Nm=Mh[2], M_total_Nm=float(np.linalg.norm(Mh)),
                                drag_by_part_N=comp)
    out["yaw"] = yaw
    json.dump(json.loads(json.dumps(out, default=float)), open(C.RESULTS / "studies.json", "w"), indent=1)
    print(json.dumps(json.loads(json.dumps(out, default=float)), indent=1))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["make", "run", "all", "report"]); ap.add_argument("name", nargs="?")
    ap.add_argument("--bg", type=float, default=0.1); ap.add_argument("--geom", default="helmet")
    ap.add_argument("--mannequin", action="store_true"); ap.add_argument("--yaw", type=float, default=0)
    ap.add_argument("--end", type=int, default=600); ap.add_argument("-np", type=int, default=2)
    a = ap.parse_args()
    if a.cmd == "make":
        make(a.name, a.bg, a.geom, a.mannequin, a.yaw, a.end)
    elif a.cmd == "run":
        run(a.name, a.np)
    elif a.cmd == "all":
        for name, kw in STUDIES:
            if (CASES / name / "forces.json").exists():
                print("skip", name); continue
            make(name, kw.get("bg", 0.1), kw.get("geom", "helmet"), kw.get("mannequin", False), kw.get("yaw", 0))
            run(name, a.np)
    else:
        report()
