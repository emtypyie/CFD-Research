"""Paper figures: surface Cp views, centre-plane fields, wake sections, Q-criterion, charts."""
import json

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyvista as pv
from PIL import Image, ImageChops, ImageDraw, ImageFont

from . import config as C
from .vtkio import surface, volume

pv.OFF_SCREEN = True
SB = dict(title_font_size=16, label_font_size=13, n_labels=5, fmt="%.2f", color="black", vertical=True,
          position_x=0.86, position_y=0.15, height=0.7, width=0.05)


def _shot(p, path, cpos, zoom=1.0):
    p.camera_position = cpos; p.camera.zoom(zoom); p.screenshot(str(path)); p.close()


def _trim(path, pad=20):
    im = Image.open(path).convert("RGB")
    bbox = ImageChops.difference(im, Image.new("RGB", im.size, im.getpixel((2, 2)))).getbbox()
    if bbox:
        im = im.crop((max(0, bbox[0] - pad), max(0, bbox[1] - pad), min(im.width, bbox[2] + pad), min(im.height, bbox[3] + pad)))
    im.save(path)


def flow_figures(time, out=C.FIGURES):
    out.mkdir(parents=True, exist_ok=True)
    vol = volume(time).cell_data_to_point_data()
    vol["Ux/U0"] = vol["U"][:, 0] / C.UINF; vol["Cp"] = vol["p"] / C.Q_KIN; vol["Umag"] = np.linalg.norm(vol["U"], axis=1)
    surf = surface(time)
    views = {"cp_front": [(-1.6, -1.1, 0.75), (0, 0, 0.33), (0, 0, 1)],
             "cp_side": [(0, -2.0, 0.33), (0, 0, 0.33), (0, 0, 1)],
             "cp_rear": [(1.6, 1.1, 0.75), (0, 0, 0.33), (0, 0, 1)]}
    for nm, cpos in views.items():
        p = pv.Plotter(window_size=(1400, 1100)); p.set_background("white")
        p.add_mesh(surf, scalars="Cp", cmap="RdBu_r", clim=(-1.2, 1.0), scalar_bar_args=dict(title="Cp", **SB), smooth_shading=True)
        _shot(p, out / f"{nm}.png", cpos, 1.25); _trim(out / f"{nm}.png")
    clip = vol.slice(normal="y", origin=(0, 0, 0)).clip_box([-0.8, 2.2, -1, 1, -0.45, 1.25], invert=False)
    edge = surf.slice(normal="y", origin=(0, 0.0005, 0))
    side = [(0.7, -4.5, 0.4), (0.7, 0, 0.4), (0, 0, 1)]
    for nm, sc, cm, lim, title in [("centreplane_U", "Ux/U0", "RdBu_r", (-0.3, 1.3), "Ux / U0"),
                                   ("centreplane_Cp", "Cp", "RdBu_r", (-1.0, 1.0), "Cp")]:
        p = pv.Plotter(window_size=(1800, 1000)); p.set_background("white")
        p.add_mesh(clip, scalars=sc, cmap=cm, clim=lim, scalar_bar_args=dict(title=title, **SB))
        p.add_mesh(edge, color="black", line_width=3); _shot(p, out / f"{nm}.png", side, 1.55)
    hz = vol.slice(normal="z", origin=(0, 0, 0.25)).clip_box([-0.8, 2.2, -0.7, 0.7, -1, 2], invert=False)
    p = pv.Plotter(window_size=(1800, 900)); p.set_background("white")
    p.add_mesh(hz, scalars="Ux/U0", cmap="RdBu_r", clim=(-0.3, 1.3), scalar_bar_args=dict(title="Ux / U0", **SB))
    p.add_mesh(surf.slice(normal="z", origin=(0, 0, 0.25)), color="black", line_width=3)
    _shot(p, out / "plan_z025_U.png", [(0.7, 0, 4.0), (0.7, 0, 0.25), (0, 1, 0)], 1.6)
    panels = []
    for xx in (0.6, 1.2):
        cs = vol.slice(normal="x", origin=(xx, 0, 0)).clip_box([xx - 1, xx + 1, -0.6, 0.6, -0.4, 1.1], invert=False)
        cs["Cpt"] = (cs["p"] + 0.5 * np.sum(cs["U"] ** 2, axis=1)) / C.Q_KIN
        p = pv.Plotter(window_size=(1000, 1100)); p.set_background("white")
        p.add_mesh(cs, scalars="Cpt", cmap="magma", clim=(0, 1), scalar_bar_args=dict(title="Cp,total", **SB))
        f = out / f"wake_x{xx:.1f}.png"; _shot(p, f, [(xx + 3, 0, 0.35), (xx, 0, 0.35), (0, 0, 1)], 1.7); panels.append(f)
    a, b = Image.open(panels[0]).convert("RGB"), Image.open(panels[1]).convert("RGB")
    Wim = Image.new("RGB", (a.width + b.width, a.height + 60), "white"); Wim.paste(a, (0, 60)); Wim.paste(b, (a.width, 60))
    d = ImageDraw.Draw(Wim); font = ImageFont.truetype(str(C.ASSETS / "fonts" / "DMSans-Variable.ttf"), 34)
    d.text((40, 12), "x = 0.6 m downstream", fill="black", font=font); d.text((a.width + 40, 12), "x = 1.2 m downstream", fill="black", font=font)
    Wim.save(out / "wake_sections.png")
    sub = vol.clip_box([-0.6, 1.8, -0.5, 0.5, -0.3, 1.0], invert=False)
    g = sub.compute_derivative(scalars="U", gradient="G")["G"].reshape(-1, 3, 3)
    S = 0.5 * (g + g.transpose(0, 2, 1)); Wt = 0.5 * (g - g.transpose(0, 2, 1))
    sub["Q"] = 0.5 * (np.sum(Wt * Wt, axis=(1, 2)) - np.sum(S * S, axis=(1, 2)))
    iso = sub.contour([2000.0], scalars="Q")
    p = pv.Plotter(window_size=(1800, 1000)); p.set_background("white"); p.add_mesh(surf, color="lightgray", smooth_shading=True)
    if iso.n_points:
        p.add_mesh(iso, scalars="Umag", cmap="viridis", clim=(0, 10), scalar_bar_args=dict(title="|U| m/s", **SB), opacity=0.85)
    _shot(p, out / "q_criterion.png", [(-0.9, -2.6, 1.6), (0.5, 0, 0.3), (0, 0, 1)], 1.35); _trim(out / "q_criterion.png")
    # three Cp views side by side
    font = ImageFont.truetype(str(C.ASSETS / "fonts" / "DMSans-Variable.ttf"), 40)
    ims = [Image.open(out / f"{n}.png").convert("RGB") for n in views]
    ims = [i.resize((int(i.width * 900 / i.height), 900)) for i in ims]
    comp = Image.new("RGB", (sum(i.width for i in ims) + 40, 970), "white"); x = 0
    for i, lab in zip(ims, ["(a) front three-quarter", "(b) side", "(c) rear three-quarter"]):
        comp.paste(i, (x, 70)); ImageDraw.Draw(comp).text((x + 30, 10), lab, fill="black", font=font); x += i.width + 20
    comp.save(out / "cp_views.png")
    print(f"flow figures written to {out}")


def charts(out=C.FIGURES):
    out.mkdir(parents=True, exist_ok=True)
    s = json.load(open(C.RESULTS / "summary.json"))
    import csv
    rows = list(csv.DictReader(open(C.RESULTS / "cd_history.csv")))
    it = np.array([int(r["iteration"]) for r in rows]); cd = np.array([float(r["Cd"]) for r in rows])
    m, sd, w0 = s["Cd"]["mean"], s["Cd"]["std"], s["window"][0]
    plt.rcParams.update({"font.family": "DejaVu Serif", "font.size": 10})
    fig, ax = plt.subplots(figsize=(7, 3.0), dpi=200)
    ax.fill_between([w0, it.max()], m - sd, m + sd, color="#1f6fd1", alpha=0.12, lw=0)
    ax.plot(it, cd, "-o", color="0.6", ms=3, lw=1.2); ax.hlines(m, w0, it.max(), color="#1f6fd1", lw=2.2)
    ax.axvline(w0, color="0.4", ls="--", lw=0.8); ax.text(w0 + 12, 0.643, "averaging window", color="0.35", fontsize=9)
    ax.text(it.max(), 0.633, f"mean {m:.3f} ± {sd:.3f} (1σ)", ha="right", color="#1f6fd1", fontsize=9, fontweight="bold")
    ax.set_ylim(0.50, 0.65); ax.set_xlim(0, it.max() + 20); ax.set_xlabel("SIMPLE iteration"); ax.set_ylabel("$C_D$")
    for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
    ax.grid(axis="y", color="0.9"); fig.tight_layout(); fig.savefig(out / "chart_convergence.png"); plt.close(fig)
    My8 = s["My"]["mean"]; U = np.linspace(0, 30, 121)
    fig, ax = plt.subplots(figsize=(7, 3.0), dpi=200)
    ax.plot(U, My8 * (U / C.UINF) ** 2, color="#1f6fd1", lw=2.2)
    for v, lab in [(15, "Max neck flexion, women: 15 N·m"), (30, "Max neck flexion, men: 30 N·m")]:   # Vasavada et al. 2001
        ax.axhline(v, color="0.45", ls="--", lw=0.9); ax.text(0.5, v + 0.7, lab, color="0.35", fontsize=9)
    for u, lab in [(C.UINF, "CFD"), (25, "storm")]:
        v = My8 * (u / C.UINF) ** 2; ax.plot(u, v, "o", color="#1f6fd1", ms=6)
        ax.text(u, v + 1.6, f"{lab}, {u:g} m/s: {v:.2g} N·m", ha="center", fontsize=9)
    ax.set_xlim(0, 30); ax.set_ylim(0, 33); ax.set_xlabel("Wind speed (m/s)"); ax.set_ylabel("Pitching moment (N·m)")
    for sp in ["top", "right"]: ax.spines[sp].set_visible(False)
    ax.grid(axis="y", color="0.9"); fig.tight_layout(); fig.savefig(out / "chart_neck_moment.png"); plt.close(fig)
    print(f"charts written to {out}")
