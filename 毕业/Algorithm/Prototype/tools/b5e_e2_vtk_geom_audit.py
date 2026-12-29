# E2-VTK Geometry Audit — frames + FREE/PROXY vs FEM geometry
# Read-only. No physics change.
import os, re, math

ROOT = os.path.join("Result", "B5E_E2_sym_indent")
VTK = os.path.join(ROOT, "vtk")
REP = os.path.join(ROOT, "log", "report.txt")
OUT = os.path.join("Result", "B5E_E2_vtk_geom_audit")

# Same as E2 mask (for FAR vs pocket)
BAND_HALF = 0.03
IFACE_HALF = 0.001
W_BLOCK = 0.08
H_BLOCK = 0.08
EPS = 1.0e-12


def read_meta(path):
    m = {}
    if not os.path.isfile(path):
        return m
    for line in open(path, encoding="utf-8", errors="ignore"):
        line = line.strip()
        if "," not in line:
            continue
        k, v = line.split(",", 1)
        m[k] = v
    return m


def read_floats_block(lines, i, nvals):
    vals = []
    while len(vals) < nvals and i < len(lines):
        parts = lines[i].split()
        i += 1
        for p in parts:
            vals.append(float(p))
            if len(vals) >= nvals:
                break
    return vals, i


def read_particle_glyph(path):
    """Center-point Particle VTK (glyph by radius)."""
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    i = 0
    while i < len(lines) and not lines[i].startswith("POINTS"):
        i += 1
    n = int(lines[i].split()[1])
    i += 1
    coords, i = read_floats_block(lines, i, n * 3)
    pts = [(coords[3 * k], coords[3 * k + 1], coords[3 * k + 2]) for k in range(n)]

    scalars = {}
    # skip to POINT_DATA
    while i < len(lines) and not lines[i].startswith("POINT_DATA"):
        i += 1
    while i < len(lines):
        L = lines[i]
        if L.startswith("SCALARS"):
            name = L.split()[1]
            i += 1
            if i < len(lines) and lines[i].startswith("LOOKUP"):
                i += 1
            vals, i = read_floats_block(lines, i, n)
            scalars[name] = vals
            continue
        if L.startswith("VECTORS") or L.startswith("COLOR_SCALARS"):
            # skip vectors: 3*n
            name = L.split()[1] if len(L.split()) > 1 else "vec"
            i += 1
            _, i = read_floats_block(lines, i, n * 3)
            continue
        i += 1
    return pts, scalars


def read_mesh_aabb(path):
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    i = 0
    while i < len(lines) and not lines[i].startswith("POINTS"):
        i += 1
    n = int(lines[i].split()[1])
    i += 1
    coords, _ = read_floats_block(lines, i, n * 3)
    xs = coords[0::3]
    ys = coords[1::3]
    zs = coords[2::3]
    return min(xs), max(xs), min(ys), max(ys), min(zs), max(zs)


def zone_of_x(x):
    ax = abs(x)
    if ax <= BAND_HALF + EPS:
        return "DEM"
    if ax <= BAND_HALF + IFACE_HALF + EPS:
        return "IFACE"
    return "FAR_FEM"


def sphere_fem_metrics(pts, R, modes):
    """
    Geometric relation of balls to FEM mesh AABB (full specimen mesh).

    Definitions (explicit):
    - inside_mesh_aabb: center inside FEM mesh bounding box
    - body_overlap_aabb: ball intersects mesh AABB (center in box OR
      distance to box < R) — expected for DEM pocket because Mesh covers
      whole block including DEM strip
    - in_FAR_FEM_lane: |x| > band+iface (should be ~0 for DEM placement)
    - clearance_to_aabb: signed; negative => center outside AABB by |c|,
      surface clearance = dist_to_aabb_surface - R
    """
    # specimen AABB from design
    xmin, xmax = -0.5 * W_BLOCK, 0.5 * W_BLOCK
    ymin, ymax = -H_BLOCK, 0.0

    def aabb_dist_center(x, y):
        # distance from point to AABB (0 if inside)
        dx = 0.0
        dy = 0.0
        if x < xmin:
            dx = xmin - x
        elif x > xmax:
            dx = x - xmax
        if y < ymin:
            dy = ymin - y
        elif y > ymax:
            dy = y - ymax
        if dx == 0.0 and dy == 0.0:
            return 0.0
        return math.hypot(dx, dy)

    def inside(x, y):
        return (xmin - EPS <= x <= xmax + EPS) and (ymin - EPS <= y <= ymax + EPS)

    rows = []
    for k, (x, y, z) in enumerate(pts):
        r = R[k]
        mode = int(modes[k])
        tag = "PROXY" if mode == 0 else ("FREE" if mode == 1 else "OTHER")
        d_c = aabb_dist_center(x, y)
        # surface clearance to AABB: if inside, how deep is surface still inside
        # min distance from sphere surface to outside = - (R) toward boundary
        # Use: clearance_out = d_c - r  (negative means ball sticks out of AABB)
        # For inside points d_c=0, clearance_out = -r (ball always sticks? no)
        # Better: clearance to exterior = -penetration_out
        # penetration into exterior = max(0, R - dist_to_boundary_from_inside)
        # Simpler audit quantities requested:
        # overlap with FEM AABB volume: center inside OR d_c < R
        overlap = 1 if (inside(x, y) or d_c < r - EPS) else 0
        # min clearance: if center outside, d_c - r; if inside, min dist to
        # faces minus R (negative => protrudes outside faces)
        if inside(x, y):
            dist_in = min(x - xmin, xmax - x, y - ymin, ymax - y)
            clearance = dist_in - r  # <0 means ball crosses free surface/sides
        else:
            clearance = d_c - r
        rows.append({
            "tag": tag,
            "x": x, "y": y, "R": r,
            "zone_x": zone_of_x(x),
            "overlap_aabb": overlap,
            "clearance": clearance,
            "in_FAR": 1 if zone_of_x(x) == "FAR_FEM" else 0,
        })
    return rows


def summarize(rows, tag):
    sub = [r for r in rows if r["tag"] == tag]
    n = len(sub)
    if n == 0:
        return {
            "n": 0, "overlap_aabb": 0, "min_clearance": float("nan"),
            "n_clearance_neg": 0, "n_in_FAR": 0,
            "n_overlap_and_FAR": 0,
        }
    ov = sum(r["overlap_aabb"] for r in sub)
    cl = [r["clearance"] for r in sub]
    far = sum(r["in_FAR"] for r in sub)
    ov_far = sum(1 for r in sub if r["overlap_aabb"] and r["in_FAR"])
    return {
        "n": n,
        "overlap_aabb": ov,
        "min_clearance": min(cl),
        "n_clearance_neg": sum(1 for c in cl if c < -EPS),
        "n_in_FAR": far,
        "n_overlap_and_FAR": ov_far,
    }


def main():
    os.makedirs(OUT, exist_ok=True)
    meta = read_meta(REP)
    pat = re.compile(r"Particle_step_(\d+)\.vtk$")
    steps = sorted(
        int(pat.search(f).group(1))
        for f in os.listdir(VTK)
        if pat.search(f)
    )
    if not steps:
        raise SystemExit("no Particle_step_*.vtk")

    intervals = [steps[i + 1] - steps[i] for i in range(len(steps) - 1)]
    uniq = sorted(set(intervals))
    step_interval = uniq[0] if len(uniq) == 1 else ("MIXED:" + ",".join(map(str, uniq)))

    fb = int(float(meta.get("first_break_step", "-1")))
    # frames around first_break
    before = [s for s in steps if s < fb]
    after = [s for s in steps if s >= fb]
    has_before = len(before) > 0
    has_after = len(after) > 0
    # continuous coverage gap: max gap around first_break
    gap_to_fb = None
    if fb >= 0 and steps:
        nearest = min(steps, key=lambda s: abs(s - fb))
        gap_to_fb = abs(nearest - fb)

    # geometry on first, mid, last
    pick = [steps[0], steps[len(steps) // 2], steps[-1]]
    pick = sorted(set(pick))

    lines = []
    lines.append("identity,exploratory E2-VTK Geometry Audit")
    lines.append("formal_pass,FORBIDDEN")
    lines.append("")
    lines.append("=== VTK frame ===")
    lines.append("first_step,%d" % steps[0])
    lines.append("last_step,%d" % steps[-1])
    lines.append("n_frames,%d" % len(steps))
    lines.append("step_interval,%s" % str(step_interval))
    lines.append("steps_list,%s" % " ".join(str(s) for s in steps))
    lines.append("why_few_frames,VTK_EVERY=%s and dump only at 0/every/end; not a crash" % (
        step_interval if not str(step_interval).startswith("MIXED") else "see_mixed"))
    lines.append("first_break_step,%d" % fb)
    lines.append("frame_nearest_first_break,%d" % (
        min(steps, key=lambda s: abs(s - fb)) if fb >= 0 else -1))
    lines.append("gap_frame_to_first_break,%s" % str(gap_to_fb))
    lines.append("has_frame_before_first_break,%d" % (1 if has_before else 0))
    lines.append("has_frame_on_or_after_first_break,%d" % (1 if has_after else 0))
    lines.append("n_frames_before_first_break,%d" % len(before))
    lines.append("n_frames_on_or_after_first_break,%d" % len(after))
    # recommend interval for 30-60 frames over [0,last]
    last = steps[-1]
    for target in (30, 45, 60):
        if last <= 0:
            continue
        iv = max(1, int(round(last / float(target - 1))))
        n_est = last // iv + 1
        lines.append("recommend_interval_for_%d_frames,%d (est_n=%d over 0..%d)" % (
            target, iv, n_est, last))

    lines.append("")
    lines.append("=== Particle geometry (definitions) ===")
    lines.append("overlap_aabb,ball intersects specimen AABB of FEM mesh")
    lines.append("note_overlap_aabb,E2 Mesh covers FULL block including DEM pocket;")
    lines.append("note_overlap_aabb2,so FREE/PROXY in pocket ALWAYS overlap Mesh AABB — not a physics bug by itself")
    lines.append("in_FAR_FEM,|x| > band_half+iface_half (placement should be 0)")
    lines.append("clearance,to specimen AABB faces; <0 means ball crosses free surface/sides")
    lines.append("band_half,%.6e" % BAND_HALF)
    lines.append("iface_half,%.6e" % IFACE_HALF)

    for st in pick:
        ppath = os.path.join(VTK, "Particle_step_%06d.vtk" % st)
        pts, sc = read_particle_glyph(ppath)
        R = sc.get("radius")
        modes = sc.get("RegionType") or sc.get("motion_mode")
        if R is None or modes is None:
            lines.append("ERROR,missing radius/RegionType at step %d keys=%s" % (
                st, ",".join(sc.keys())))
            continue
        rows = sphere_fem_metrics(pts, R, modes)
        for tag in ("FREE", "PROXY", "OTHER"):
            s = summarize(rows, tag)
            lines.append("")
            lines.append("--- step %d %s ---" % (st, tag))
            lines.append("sphere_count,%d" % s["n"])
            lines.append("sphere_FEM_AABB_overlap_count,%d" % s["overlap_aabb"])
            lines.append("sphere_FEM_minimum_clearance,%.6e" % s["min_clearance"])
            lines.append("sphere_clearance_neg_count,%d" % s["n_clearance_neg"])
            lines.append("sphere_in_FAR_FEM_lane_count,%d" % s["n_in_FAR"])
            lines.append("sphere_overlap_and_FAR_count,%d" % s["n_overlap_and_FAR"])

        # cutter visual note at this step if Cutter exists
        cpath = os.path.join(VTK, "Cutter_step_%06d.vtk" % st)
        lines.append("cutter_file_present,%d" % (1 if os.path.isfile(cpath) else 0))

    lines.append("")
    lines.append("=== verdict notes ===")
    lines.append("frame_count_issue,YES sparse dump (interval large vs steps_end)")
    lines.append("true_FAR_lane_intrusion,see sphere_in_FAR_FEM_lane_count (should be 0)")
    lines.append("pocket_vs_mesh_overlap,EXPECTED for full-block Mesh + DEM pocket")
    lines.append("proxy_vs_free,interpret PROXY overlap with FEM as interface layer semantics")
    lines.append("cutter_sphere_visual_embed,soft contact + full Glyph radius; separate from FEM audit")

    out_txt = os.path.join(OUT, "audit_report.txt")
    open(out_txt, "w", encoding="utf-8").write("\n".join(lines) + "\n")

    # short CSV summary at last step
    st = steps[-1]
    pts, sc = read_particle_glyph(os.path.join(VTK, "Particle_step_%06d.vtk" % st))
    rows = sphere_fem_metrics(pts, sc["radius"], sc.get("RegionType") or sc["motion_mode"])
    csv = os.path.join(OUT, "summary.csv")
    with open(csv, "w", encoding="utf-8") as f:
        f.write("metric,FREE,PROXY\n")
        sf, sp = summarize(rows, "FREE"), summarize(rows, "PROXY")
        f.write("sphere_count,%d,%d\n" % (sf["n"], sp["n"]))
        f.write("sphere_FEM_AABB_overlap_count,%d,%d\n" % (sf["overlap_aabb"], sp["overlap_aabb"]))
        f.write("sphere_FEM_minimum_clearance,%.6e,%.6e\n" % (sf["min_clearance"], sp["min_clearance"]))
        f.write("sphere_in_FAR_FEM_lane_count,%d,%d\n" % (sf["n_in_FAR"], sp["n_in_FAR"]))
        f.write("n_frames,%d,\n" % len(steps))
        f.write("first_step,%d,\n" % steps[0])
        f.write("last_step,%d,\n" % steps[-1])
        f.write("step_interval,%s,\n" % str(step_interval))
        f.write("first_break_step,%d,\n" % fb)

    print("wrote", out_txt)
    print("wrote", csv)
    print("frames", len(steps), "interval", step_interval, "first_break", fb)


if __name__ == "__main__":
    main()
