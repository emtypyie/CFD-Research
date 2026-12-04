"""Command line: python -m agamemnon_cfd <command> [options]

  prep        split/scale/orient the source STL into case/constant/triSurface
  forces      integrate forces + moments for every saved time
  summary     average the converged window -> results/summary.json, cd_history.csv
  separation  separation angle around the bowl (needs a saved time)
  wake        wake area + recirculation length (needs foamToVTK output)
  figures     paper figures (needs foamToVTK output)
  charts      convergence + neck-moment charts (needs summary)
  post        forces, summary, separation, wake, figures, charts in one go
"""
import argparse

from . import config as C


def main():
    ap = argparse.ArgumentParser(prog="agamemnon_cfd", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["prep", "forces", "summary", "separation", "wake", "figures", "charts", "post"])
    ap.add_argument("--time", default=None, help="solution time for separation/wake/figures (default: latest)")
    ap.add_argument("--stl", default=str(C.SOURCE_STL), help="source STL for prep")
    ap.add_argument("--overwrite", action="store_true", help="recompute existing force files")
    a = ap.parse_args()

    def latest():
        from .foamio import time_dirs
        t = time_dirs(C.CASE)
        if not t:
            raise SystemExit("no saved time directories in the case (run reconstructPar?)")
        return a.time or t[-1]

    if a.command == "prep":
        from .geometry import prepare; prepare(a.stl)
    if a.command in ("forces", "post"):
        from .forces import run; run(overwrite=a.overwrite)
    if a.command in ("summary", "post"):
        from .stats import summarise; summarise()
    if a.command in ("separation", "post"):
        from .separation import run; run(latest())
    if a.command in ("wake", "post"):
        from .wake import run; run(latest())
    if a.command in ("figures", "post"):
        from .figures import flow_figures; flow_figures(latest())
    if a.command in ("charts", "post"):
        from .figures import charts; charts()


if __name__ == "__main__":
    main()
