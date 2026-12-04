"""Average the per-iteration force files over the converged window -> results/summary.json."""
import csv
import glob
import json
import re
from pathlib import Path

import numpy as np

from . import config as C


def load(folder=C.RESULTS / "forces"):
    R = {}
    for f in glob.glob(str(Path(folder) / "forces_*.json")):
        R[int(float(re.search(r"forces_([\d.]+)\.json", f).group(1)))] = json.load(open(f))
    return dict(sorted(R.items()))


def summarise(folder=C.RESULTS / "forces", start=C.AVG_START, out=C.RESULTS / "summary.json"):
    R = load(folder)
    win = [t for t in R if t >= start]
    if not win:
        raise SystemExit(f"no force files at or after iteration {start}")

    def st(fn):
        v = np.array([fn(R[t]) for t in win]); return dict(mean=v.mean(), std=v.std(), min=v.min(), max=v.max())

    T = lambda k, i: (lambda r: r["total"][k][i])
    s = dict(samples=len(win), window=[win[0], win[-1]],
             Cd=st(lambda r: r["total"]["Cd"]), Cl=st(lambda r: r["total"]["Cl"]), Cs=st(lambda r: r["total"]["Cs"]),
             Fx=st(T("F", 0)), Fy=st(T("F", 1)), Fz=st(T("F", 2)), Fv_x=st(T("Fv", 0)),
             Mx=st(T("M", 0)), My=st(T("M", 1)), Mz=st(T("M", 2)), components={})
    for w in C.WALLS:
        s["components"][w] = dict(
            Fx=st(lambda r, w=w: r[w]["Fp"][0] + r[w]["Fv"][0])["mean"],
            Fz=st(lambda r, w=w: r[w]["Fp"][2] + r[w]["Fv"][2])["mean"],
            My=st(lambda r, w=w: r[w]["M"][1])["mean"],
            yplus_mean=st(lambda r, w=w: r[w]["yplus_mean"])["mean"],
            yplus_max=max(R[t][w]["yplus_max"] for t in win))
    tot = s["Fx"]["mean"]
    for w in C.WALLS:
        s["components"][w]["drag_share"] = s["components"][w]["Fx"] / tot
        s["components"][w]["moment_share"] = s["components"][w]["My"] / s["My"]["mean"]
    s["CdA"] = s["Cd"]["mean"] * C.AREF
    s["lever_arm_m"] = s["My"]["mean"] / tot
    s["viscous_share"] = s["Fv_x"]["mean"] / tot
    s = json.loads(json.dumps(s, default=float))
    json.dump(s, open(out, "w"), indent=1)
    with open(Path(out).with_name("cd_history.csv"), "w", newline="") as f:
        wr = csv.writer(f); wr.writerow(["iteration", "Cd", "Cl", "Cs", "Fx_N", "My_Nm"])
        for t, r in R.items():
            wr.writerow([t, r["total"]["Cd"], r["total"]["Cl"], r["total"]["Cs"], r["total"]["F"][0], r["total"]["M"][1]])
    print(f"Cd = {s['Cd']['mean']:.3f} +/- {s['Cd']['std']:.3f}  ({s['samples']} samples, it {win[0]}-{win[-1]})")
    print(f"Fx = {tot:.3f} N, My = {s['My']['mean']:.3f} N m, viscous share {100*s['viscous_share']:.1f}%")
    for w in C.WALLS:
        c = s["components"][w]; print(f"  {w:6s} drag {100*c['drag_share']:5.1f}%  moment {100*c['moment_share']:5.1f}%")
    return s
