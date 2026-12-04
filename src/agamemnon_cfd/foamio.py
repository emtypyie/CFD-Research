"""Minimal readers for ASCII OpenFOAM polyMesh and field files."""
import re
import numpy as np


def _body(path):
    txt = open(path).read()
    txt = re.sub(r"/\*.*?\*/", "", txt, flags=re.S)
    txt = re.sub(r"//[^\n]*", "", txt)
    return txt[txt.index("}", txt.index("FoamFile")) + 1:]


def read_labels(path):
    s = _body(path)
    m = re.search(r"(\d+)\s*\(", s)
    n = int(m.group(1)); s = s[m.end():]
    return np.array(s[: s.rindex(")")].split()[:n], dtype=np.int64)


def read_vectors(path):
    s = _body(path)
    m = re.search(r"(\d+)\s*\(", s)
    n = int(m.group(1)); s = s[m.end():]
    return np.array([r.split() for r in re.findall(r"\(([^()]*)\)", s)[:n]], dtype=float)


def read_faces(path):
    s = _body(path)
    m = re.search(r"(\d+)\s*\(", s)
    n = int(m.group(1)); s = s[m.end():]
    sizes, flat = [], []
    for mm in re.finditer(r"(\d+)\(([^()]*)\)", s):
        v = mm.group(2).split(); sizes.append(len(v)); flat.extend(v)
        if len(sizes) == n:
            break
    return np.array(sizes), np.array(flat, dtype=np.int64)


def read_boundary(path):
    out = {}
    for m in re.finditer(r"(\w+)\s*\{([^{}]*)\}", _body(path)):
        d = m.group(2)
        out[m.group(1)] = (int(re.search(r"nFaces\s+(\d+)", d).group(1)),
                           int(re.search(r"startFace\s+(\d+)", d).group(1)))
    return out


def read_field(path, vector=False):
    """Return (internalField array, boundaryField text). Field must be nonuniform ASCII."""
    txt = _body(path)
    seg = txt[txt.index("internalField"):]
    m = re.search(r"nonuniform\s+List<\w+>\s*(\d+)\s*\(", seg)
    if not m:
        raise ValueError(f"{path}: internalField is uniform or binary; write fields in ascii")
    n = int(m.group(1)); s = seg[m.end():]
    if vector:
        arr = np.array([r.split() for r in re.findall(r"\(([^()]*)\)", s[: n * 60 + 100])[:n]], dtype=float)
    else:
        arr = np.array(s.split(None, n)[:n], dtype=float)
    return arr, txt[txt.index("boundaryField"):]


def patch_values(bf, patch, n):
    """Scalar boundary values of one patch (nonuniform or uniform 'value' entry)."""
    m = re.search(patch + r"\s*\{(.*?)\n\s*\}", bf, re.S)
    blk = m.group(1)
    mm = re.search(r"value\s+nonuniform\s+List<\w+>\s*(\d+)\s*\(", blk)
    if mm:
        return np.array(blk[mm.end():].split()[:n], dtype=float)
    mm = re.search(r"value\s+uniform\s+([^;]+);", blk)
    return np.full(n, float(mm.group(1))) if mm else None


def time_dirs(case):
    """Numeric time directories in a (reconstructed) case, sorted, excluding 0."""
    from pathlib import Path
    out = []
    for p in Path(case).iterdir():
        try:
            t = float(p.name)
        except ValueError:
            continue
        if t > 0 and (p / "U").exists():
            out.append(p.name)
    return sorted(out, key=float)
