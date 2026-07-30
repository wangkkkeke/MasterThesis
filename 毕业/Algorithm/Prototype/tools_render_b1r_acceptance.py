# -*- coding: utf-8 -*-
import glob
import os
import re
from pathlib import Path
import pyvista as pv

ROOT = Path(__file__).resolve().parent
BASE = ROOT / "Result" / "B1R"
FIG = BASE / "fig"
FIG.mkdir(parents=True, exist_ok=True)


def latest_step(pattern):
    vals = []
    for p in glob.glob(str(pattern)):
        m = re.search(r"_(\d{6})\.vtk$", os.path.basename(p))
        if m:
            vals.append(int(m.group(1)))
    if not vals:
        raise RuntimeError(f"no files for {pattern}")
    return max(vals)

step = latest_step(BASE / "physical" / "physical_*.vtk")
tag = f"{step:06d}"

BG = "white"
WIN = (1800, 1100)
CAM_POS = [(0.35, -0.55, 0.22), (0.10, 0.0, 0.0), (0.0, 0.0, 1.0)]


def setup_plotter(title):
    p = pv.Plotter(off_screen=True, window_size=WIN)
    p.set_background(BG)
    p.add_axes(line_width=2)
    p.add_text(title, position="upper_left", font_size=16, color="black")
    return p


def save_plot(plotter, out_png):
    plotter.camera_position = CAM_POS
    plotter.show(screenshot=str(out_png), auto_close=True)


mesh_tet = pv.read(BASE / "mesh" / f"tet_{tag}.vtk")
mesh_sphere = pv.read(BASE / "mesh" / f"sphere_{tag}.vtk")
mesh_bond = pv.read(BASE / "mesh" / f"bond_{tag}.vtk")

p = setup_plotter(f"Mesh View  step={tag}")
p.add_mesh(mesh_tet, style="wireframe", color="gray", line_width=0.8, opacity=0.45)
p.add_mesh(mesh_sphere, render_points_as_spheres=True, point_size=6,
           scalars="motion_mode", cmap=["royalblue", "crimson"], clim=[0, 1],
           scalar_bar_args={"title": "motion_mode", "vertical": True})
p.add_mesh(mesh_bond, color="black", line_width=1.2, opacity=0.5)
save_plot(p, FIG / "mesh.png")

hybrid = pv.read(BASE / "hybrid" / f"hybrid_{tag}.vtk")
cell_kind = hybrid.cell_data.get("cell_kind")
if cell_kind is not None:
    tet_ids = [i for i, v in enumerate(cell_kind) if int(v) == 0]
    sph_ids = [i for i, v in enumerate(cell_kind) if int(v) == 1]
    h_tet = hybrid.extract_cells(tet_ids) if tet_ids else None
    h_sph = hybrid.extract_cells(sph_ids) if sph_ids else None
else:
    h_tet = hybrid
    h_sph = None

p = setup_plotter(f"Hybrid View  step={tag}")
if h_tet is not None:
    p.add_mesh(h_tet, style="wireframe", color="dimgray", opacity=0.25, line_width=0.7)
if h_sph is not None:
    p.add_mesh(h_sph, render_points_as_spheres=True, point_size=6,
               scalars="u_mag", cmap="viridis",
               scalar_bar_args={"title": "u_mag", "vertical": True})
else:
    p.add_mesh(hybrid, scalars="u_mag", cmap="viridis",
               scalar_bar_args={"title": "u_mag", "vertical": True})
save_plot(p, FIG / "hybrid.png")

physical = pv.read(BASE / "physical" / f"physical_{tag}.vtk")
p = setup_plotter(f"Physical View  step={tag}")
p.add_mesh(physical, scalars="u_mag", cmap="turbo",
           scalar_bar_args={"title": "u_mag", "vertical": True}, show_edges=False)
save_plot(p, FIG / "physical.png")

host = pv.read(BASE / "debug" / f"host_{tag}.vtk")
mapf = pv.read(BASE / "debug" / f"mapping_{tag}.vtk")

p = setup_plotter(f"Debug View  step={tag}")
p.add_mesh(host, render_points_as_spheres=True, point_size=5,
           scalars="hostTet", cmap="tab20", opacity=0.9,
           scalar_bar_args={"title": "hostTet", "vertical": True})
p.add_mesh(mapf, render_points_as_spheres=True, point_size=9, color="gold")
save_plot(p, FIG / "debug.png")

print("generated:")
for name in ["mesh.png", "hybrid.png", "physical.png", "debug.png"]:
    print(str(FIG / name))
