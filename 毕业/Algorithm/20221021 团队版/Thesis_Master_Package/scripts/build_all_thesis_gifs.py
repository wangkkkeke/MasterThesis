# -*- coding: utf-8 -*-
"""
Master GIF generator for ALL thesis benchmarks (PyVista off-screen + PIL animated GIF).
Outputs crisp, presentation-ready looping GIFs into:
  D:\WK\毕业\Algorithm\20221021 团队版\Thesis_Master_Package\gifs\
"""
import re
from pathlib import Path
import numpy as np
import pyvista as pv
from PIL import Image

pv.OFF_SCREEN = True

BASE = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
GIF_DIR = BASE / "Thesis_Master_Package" / "gifs"
GIF_DIR.mkdir(parents=True, exist_ok=True)


def list_steps(folder: Path, prefix: str, tag: str = "M") -> list[int]:
    pat = re.compile(rf"^{re.escape(prefix)}-{re.escape(tag)}-(\d+)\.vtk$")
    steps = []
    for p in folder.glob(f"{prefix}-{tag}-*.vtk"):
        m = pat.match(p.name)
        if m:
            steps.append(int(m.group(1)))
    return sorted(steps)


def subsample_steps(steps: list[int], max_frames: int = 14) -> list[int]:
    if len(steps) <= max_frames:
        return steps
    idx = np.linspace(0, len(steps) - 1, max_frames).round().astype(int)
    idx = sorted(set(idx.tolist()))
    return [steps[i] for i in idx]


def save_gif(frames: list[np.ndarray], out_path: Path, duration_ms: int = 260) -> None:
    imgs = [Image.fromarray(f).convert("P", palette=Image.ADAPTIVE, colors=256) for f in frames]
    # Pause slightly longer on last frame so viewer sees final state clearly
    durations = [duration_ms] * len(imgs)
    durations[-1] = duration_ms * 4
    imgs[0].save(
        out_path,
        save_all=True,
        append_images=imgs[1:],
        optimize=True,
        duration=durations,
        loop=0,
    )
    mb = out_path.stat().st_size / (1024 * 1024)
    print(f"  -> Saved {out_path.name} ({len(imgs)} frames, {mb:.2f} MB)", flush=True)


def render_generic_gif(
    case_dir: Path,
    prefix: str,
    out_name: str,
    title_fn,
    mode: str = "fracture",
    max_frames: int = 14,
    cam_fn=None,
    win_size=(960, 540),
    scalar_axis: int = 1,
    scalar_scale: float = 1e3,
    scalar_label: str = "Disp (mm)",
    fixed_clim=None,
    dem_opacity: float = 0.85,
    bond_lw: float = 3.5,
    duration_ms: int = 250,
    sphere_res: int = 8,
    min_step: int = 0,
):
    steps = [s for s in list_steps(case_dir, prefix, "M") if s >= min_step]
    if not steps:
        print(f"[SKIP] No M-*.vtk found in {case_dir} for {prefix}", flush=True)
        return
    sel = subsample_steps(steps, max_frames=max_frames)
    m0 = pv.read(case_dir / f"{prefix}-M-{steps[0]}.vtk")
    p0_path = case_dir / f"{prefix}-dem-particles-{steps[0]}.vtk"
    has_dem = p0_path.exists()
    p0 = pv.read(p0_path) if has_dem else None

    # Pre-scan clim from last frame if disp/vel mode and no fixed_clim
    clim = fixed_clim
    if mode in ("disp", "vel") and clim is None:
        ml = pv.read(case_dir / f"{prefix}-M-{sel[-1]}.vtk")
        if mode == "disp":
            val = (ml.points[:, scalar_axis] - m0.points[:, scalar_axis]) * scalar_scale
        else:
            vk = next((k for k in ml.point_data.keys() if "vel" in k.lower()), None)
            val = ml[vk][:, scalar_axis] * scalar_scale if vk else np.zeros(ml.n_points)
        lo, hi = float(np.percentile(val, 1)), float(np.percentile(val, 99))
        if abs(hi - lo) < 1e-12:
            lo, hi = -1.0, 1.0
        clim = [lo, hi]

    frames = []
    for s in sel:
        pl = pv.Plotter(off_screen=True, window_size=win_size)
        pl.set_background("white")
        m = pv.read(case_dir / f"{prefix}-M-{s}.vtk")

        if mode in ("disp", "vel"):
            if mode == "disp":
                vals_m = (m.points[:, scalar_axis] - m0.points[:, scalar_axis]) * scalar_scale
            else:
                vk = next((k for k in m.point_data.keys() if k in ("V", "velocity") or "vel" in k.lower()), None)
                vals_m = m[vk][:, scalar_axis] * scalar_scale if vk else np.zeros(m.n_points)
            m["val"] = vals_m
            pl.add_mesh(
                m, scalars="val", cmap="turbo" if mode == "vel" else "coolwarm", clim=clim, show_edges=(mode != "vel"),
                edge_color="#666666", line_width=0.35,
                scalar_bar_args={"title": scalar_label, "vertical": False, "width": 0.45,
                                 "position_x": 0.27, "position_y": 0.03, "title_font_size": 12, "label_font_size": 10},
            )
            if has_dem:
                p = pv.read(case_dir / f"{prefix}-dem-particles-{s}.vtk")
                if mode == "disp":
                    vals_p = (p.points[:, scalar_axis] - p0.points[:, scalar_axis]) * scalar_scale
                else:
                    vk = next((k for k in p.point_data.keys() if k in ("V", "velocity") or "vel" in k.lower()), None)
                    vals_p = p[vk][:, scalar_axis] * scalar_scale if vk else np.zeros(p.n_points)
                p["val"] = vals_p
                rad = p["radius"] if "radius" in p.point_data else np.full(p.n_points, 0.001)
                p["dia"] = rad * 2.0
                g = p.glyph(geom=pv.Sphere(radius=0.5, theta_resolution=sphere_res, phi_resolution=sphere_res), scale="dia", orient=False)
                pl.add_mesh(g, scalars="val", cmap="turbo" if mode == "vel" else "coolwarm", clim=clim, show_scalar_bar=False, smooth_shading=True)
        else:
            # Fracture mode: clean light-blue FEM + warm-sand DEM + bright-red broken bonds
            pl.add_mesh(m, color="#90CAF9", show_edges=True, edge_color="#546E7A", line_width=0.35, opacity=0.72)
            if has_dem:
                p = pv.read(case_dir / f"{prefix}-dem-particles-{s}.vtk")
                rad = p["radius"] if "radius" in p.point_data else np.full(p.n_points, 0.001)
                p["dia"] = rad * 2.0
                g = p.glyph(geom=pv.Sphere(radius=0.5, theta_resolution=sphere_res, phi_resolution=sphere_res), scale="dia", orient=False)
                pl.add_mesh(g, color="#E6C9A8", opacity=dem_opacity, smooth_shading=True)
            b_path = case_dir / f"{prefix}-dem-bonds-{s}.vtk"
            if b_path.exists():
                b = pv.read(b_path)
                if "broken" in b.cell_data or "broken" in b.point_data:
                    brk = b.threshold(0.5, scalars="broken")
                    if brk.n_cells > 0:
                        pl.add_mesh(brk, color="#D50000", line_width=bond_lw, render_lines_as_tubes=True)

        if cam_fn is not None:
            cam_fn(pl, m0)
        else:
            pl.view_xy()
            pl.camera.zoom(1.15)
        pl.add_text(title_fn(s), position="upper_left", font_size=12, color="black")
        img = pl.screenshot(return_img=True)
        pl.close()
        frames.append(img)

    save_gif(frames, GIF_DIR / out_name, duration_ms=duration_ms)


def main():
    print("=== Generating ALL Thesis Benchmark GIFs ===", flush=True)

    # 01. §4.1 P1 Uniaxial Tension (U3_TensMatch_T_slow)
    print("[01] §4.1 P1 Uniaxial Coordination...", flush=True)
    render_generic_gif(
        BASE / "P1_uniaxial_coordination_benchmark" / "formal_run" / "out-U3_TensMatch_T_slow",
        "U3_TensMatch_T_slow",
        "01_Ch4_1_Uniaxial_P1_U3_TensMatch.gif",
        lambda s: f"Ch4.1 P1 Uniaxial Tension (U3_TensMatch_T_slow) | Step {s:5d}",
        mode="disp", max_frames=13, scalar_axis=1, scalar_scale=1e6, scalar_label="Axial Disp uy (um)",
        fixed_clim=[-30.0, 0.0],
        cam_fn=lambda pl, m: (setattr(pl, "camera_position", [(m.center[0]+0.068, m.center[1], m.center[2]+0.048), m.center, (0,0,1)]), pl.camera.zoom(1.32)),
    )

    # 02. §4.2 Cantilever C2 Large Bending
    print("[02] §4.2 Cantilever Bending C2...", flush=True)
    render_generic_gif(
        BASE / "out-cantilever_quasistatic_C2",
        "cantilever_quasistatic_C2",
        "02_Ch4_2_Cantilever_C2_Symbiotic.gif",
        lambda s: f"Ch4.2 Cantilever Large Bending (C2 Symbiotic) | Step {s:5d}",
        mode="disp", max_frames=13, scalar_axis=1, scalar_scale=1e3, scalar_label="Deflection uy (mm)",
        cam_fn=lambda pl, m: (pl.view_xy(), pl.camera.zoom(1.22)),
    )

    # 03. §4.3 P0 Elastic Stress Wave (Model C-match)
    print("[03] §4.3 P0 Stress Wave Propagation...", flush=True)
    render_generic_gif(
        BASE / "P0_stress_wave_benchmark" / "formal_46000" / "out-P0_C_match_coupled",
        "P0_C_match_coupled",
        "03_Ch4_3_StressWave_P0_ModelC.gif",
        lambda s: f"Ch4.3 P0 Elastic Stress Wave (Model C-match, Full Bar) | t = {s*2.5e-3:.1f} us (Step {s})",
        mode="vel", max_frames=24, scalar_axis=1, scalar_scale=-1e3, scalar_label="Wave Speed -vy (mm/s)",
        fixed_clim=[-2.0, 14.0], duration_ms=180,
        cam_fn=lambda pl, m: (setattr(pl, "camera_position", [(m.center[0]+0.52, m.center[1], m.center[2]+0.16), m.center, (0,0,1)]), pl.camera.zoom(1.08)),
    )

    # 04. §5.2a Brazilian Disc Splitting
    print("[04] §5.2a Brazilian Disc Splitting...", flush=True)
    render_generic_gif(
        BASE / "out-brazil_symbiotic_vy10",
        "brazil_symbiotic",
        "04_Ch5_2a_BrazilSplit.gif",
        lambda s: f"Ch5.2a Brazilian Disc Splitting (Symbiotic) | Step {s:5d}",
        mode="fracture", max_frames=14, dem_opacity=0.65, bond_lw=4.0,
        cam_fn=lambda pl, m: (pl.view_xy(), pl.camera.zoom(1.18)),
    )

    # 05. §5.2b Cornejo 3D Skew-Notched Beam (Stage 4 S4c)
    print("[05] §5.2b Cornejo 3D Skew-Notched Beam (Stage 4 S4c)...", flush=True)
    render_generic_gif(
        BASE / "Cornejo_skew_G2" / "stage4_hcp_fracture" / "S4c_sharp2mm_skew45_b1116" / "out-Cornejo_stage4_S4c_sharp2mm_skew45",
        "Cornejo_stage4_S4c_sharp2mm_skew45",
        "05_Ch5_2b_Cornejo_SkewFracture.gif",
        lambda s: f"Ch5.2b Cornejo 3D Skew-Notched Beam (Stage 4 S4c) | Step {s:,}",
        mode="fracture", max_frames=14, dem_opacity=0.25, bond_lw=4.5, min_step=260000,
        cam_fn=lambda pl, m: (setattr(pl, "camera_position", [(0.085, 0.045, 0.225), (0.0, 0.030, 0.0), (0,1,0)]), pl.camera.zoom(1.42)),
    )

    # 06. §5.3 Mode-I Dynamic Cracked Plate (W60)
    print("[06] §5.3 Mode-I Dynamic Cracked Plate (W60)...", flush=True)
    render_generic_gif(
        BASE / "ModeI_layered_plate" / "stage1_full" / "out-M1_W60_v2p0_800us",
        "M1_W60_v2p0_800us",
        "06_Ch5_3_ModeI_W60_CrackProp.gif",
        lambda s: f"Ch5.3 Mode-I Dynamic Crack Plate (W60) | t = {s*0.04:.0f} us (Step {s})",
        mode="fracture", max_frames=15, dem_opacity=0.68, bond_lw=3.8, min_step=6000,
        cam_fn=lambda pl, m: (pl.view_xy(), pl.camera.zoom(1.22)),
    )

    # 07. §5.5 TBM Disc Cutter Rock Cutting (Symbiotic)
    print("[07] §5.5 TBM Disc Cutter Rock-Cutting...", flush=True)
    render_generic_gif(
        BASE / "out-disc_cutter_roll_sym_iface2_e104_full_st158",
        "disc_cutter_roll_sym_iface2_e104_full_st158",
        "07_Ch5_5_DiscCutter_Symbiotic.gif",
        lambda s: f"Ch5.5 TBM Disc Cutter 3D Rock-Cutting (Symbiotic) | Step {s:5d}",
        mode="fracture", max_frames=14, dem_opacity=0.78, bond_lw=3.2,
        cam_fn=lambda pl, m: (pl.view_isometric(), pl.camera.zoom(1.25)),
    )

    print("\nALL 7 COMPLETED BENCHMARK GIFs GENERATED!", flush=True)


if __name__ == "__main__":
    main()
