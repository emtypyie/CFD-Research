"""Integrate aerodynamic forces and moments on the helmet patches.

Reproduces OpenFOAM's `forces` function object from saved ASCII fields:
    pressure force  F_p = rho * sum(p_f * S_f)            (S_f points into the body)
    viscous force   F_v = rho * sum((nu + nut_w) * U_t,P / d_P * |S_f|)
with U_t,P the tangential velocity in the wall-adjacent cell and d_P its centre's
wall distance, as used with standard wall functions. Moments are r x F about PIVOT.
"""
import json
import pickle
from pathlib import Path

import numpy as np

from . import config as C
from .foamio import (read_boundary, read_faces, read_field, read_labels,
                     read_vectors, patch_values, time_dirs)


def wall_geometry(case=C.CASE, cache=True, walls=C.WALLS):
    """Face centres/areas of the wall patches plus owner-cell wall distance (cached)."""
    case = Path(case)
    cache_file = case / f"wallgeom_{'_'.join(walls)}.pkl"
    if cache and cache_file.exists():
        return pickle.load(open(cache_file, "rb"))
    pm = case / "constant" / "polyMesh"
    pts = read_vectors(pm / "points")
    sizes, flat = read_faces(pm / "faces")
    owner = read_labels(pm / "owner")
    neigh = read_labels(pm / "neighbour")
    bnd = read_boundary(pm / "boundary")
    offs = np.r_[0, np.cumsum(sizes)]
    nF = len(sizes)
    Cf = np.zeros((nF, 3)); Sf = np.zeros((nF, 3))
    for k in np.unique(sizes):                      # triangle fan per polygon size
        idx = np.where(sizes == k)[0]
        P = pts[flat[offs[idx][:, None] + np.arange(k)]]
        c0 = P.mean(1)
        S = np.zeros((len(idx), 3)); Cc = np.zeros((len(idx), 3)); A = np.zeros(len(idx))
        for j in range(k):
            a, b = P[:, j], P[:, (j + 1) % k]
            s = 0.5 * np.cross(a - c0, b - c0); m = np.linalg.norm(s, axis=1)
            S += s; Cc += m[:, None] * (a + b + c0) / 3; A += m
        Sf[idx] = S; Cf[idx] = Cc / np.maximum(A, 1e-300)[:, None]
    nC = max(owner.max(), neigh.max()) + 1
    w = np.linalg.norm(Sf, axis=1)
    num = np.zeros((nC, 3)); den = np.zeros(nC); nI = len(neigh)
    for cells, rng in ((owner, slice(None)), (neigh, slice(0, nI))):
        np.add.at(num, cells, Cf[rng] * w[rng, None]); np.add.at(den, cells, w[rng])
    Ccell = num / den[:, None]
    g = {}
    for p in walls:
        n, st = bnd[p]
        f = np.arange(st, st + n)
        g[p] = dict(n=n, cell=owner[f], Sf=Sf[f], Cf=Cf[f],
                    d=np.einsum("ij,ij->i", Cf[f] - Ccell[owner[f]], Sf[f] / w[f, None]))
    if cache:
        pickle.dump(g, open(cache_file, "wb"))
    return g


def wall_shear(G, U, nut_w):
    """Kinematic wall shear stress vector on the body side, per face."""
    A = np.linalg.norm(G["Sf"], axis=1); n = G["Sf"] / A[:, None]
    Up = U[G["cell"]]
    Ut = Up - np.einsum("ij,ij->i", Up, n)[:, None] * n
    return (C.NU + nut_w)[:, None] * Ut / np.abs(G["d"])[:, None], A


def forces_at(time, case=C.CASE, aref=C.AREF, walls=C.WALLS, pivot=C.PIVOT):
    case = Path(case); g = wall_geometry(case, walls=walls); tdir = case / str(time)
    p, _ = read_field(tdir / "p")
    U, _ = read_field(tdir / "U", vector=True)
    _, nbf = read_field(tdir / "nut")
    pivot = np.array(pivot); res = {}
    for name in walls:
        G = g[name]; c = G["cell"]; Sf = G["Sf"]
        tau, A = wall_shear(G, U, patch_values(nbf, name, G["n"]))
        pf = p[c]                                   # zeroGradient wall pressure
        Fp = C.RHO * (pf[:, None] * Sf).sum(0)
        Fv = C.RHO * (tau * A[:, None]).sum(0)
        r = G["Cf"] - pivot
        Mp = C.RHO * np.cross(r, pf[:, None] * Sf).sum(0)
        Mv = C.RHO * np.cross(r, tau * A[:, None]).sum(0)
        yplus = np.sqrt(np.linalg.norm(tau, axis=1)) * np.abs(G["d"]) / C.NU
        res[name] = dict(Fp=Fp.tolist(), Fv=Fv.tolist(), M=(Mp + Mv).tolist(), area=float(A.sum()),
                         yplus_mean=float(np.average(yplus, weights=A)),
                         yplus_max=float(yplus.max()), yplus_min=float(yplus.min()))
    tot = {k: np.sum([res[w][k] for w in walls], 0) for k in ("Fp", "Fv", "M")}
    F = tot["Fp"] + tot["Fv"]; qA = C.Q * aref
    res["total"] = dict(Fp=tot["Fp"].tolist(), Fv=tot["Fv"].tolist(), M=tot["M"].tolist(), F=F.tolist(),
                        Cd=F[0] / qA, Cs=F[1] / qA, Cl=F[2] / qA)
    return res


def run(case=C.CASE, out=C.RESULTS / "forces", times=None, overwrite=False):
    """Integrate forces for every saved time (or the given ones) into results/forces/forces_<t>.json."""
    out = Path(out); out.mkdir(parents=True, exist_ok=True)
    for t in times or time_dirs(case):
        f = out / f"forces_{t}.json"
        if f.exists() and not overwrite:
            continue
        r = forces_at(t, case)
        json.dump(r, open(f, "w"), indent=1)
        print(f"t={t:>6}  Cd={r['total']['Cd']:.4f}  Fx={r['total']['F'][0]:.3f} N  My={r['total']['M'][1]:.3f} N m")
