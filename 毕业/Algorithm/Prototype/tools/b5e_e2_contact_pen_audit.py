# E2 Contact Penetration Audit — read-only
# Channels: Cutter→DEM, FREE→FREE, FREE→PROXY, PROXY→FEM
# No physics parameter changes.
import os, re, math, csv

ROOT = os.path.join("Result", "B5E_E2_sym_indent")
VTK = os.path.join(ROOT, "vtk")
CURVE = os.path.join(ROOT, "curve", "force_penetration.csv")
OUT = os.path.join("Result", "B5E_E2_contact_pen_audit")

RC = 0.010
ALPHA = 0.55 * math.pi
BAND_HALF = 0.03
IFACE_HALF = 0.001
W_BLOCK = 0.08
H_BLOCK = 0.08
EPS = 1.0e-15

# overlap thresholds as fraction of Rmean
THR_FRAC = (0.05, 0.20, 0.50)


def read_floats(lines, i, n):
    vals = []
    while len(vals) < n and i < len(lines):
        for p in lines[i].split():
            vals.append(float(p))
            if len(vals) >= n:
                break
        i += 1
    return vals, i


def read_particle(path):
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    i = 0
    while not lines[i].startswith("POINTS"):
        i += 1
    n = int(lines[i].split()[1])
    i += 1
    coords, i = read_floats(lines, i, n * 3)
    pts = [(coords[3 * k], coords[3 * k + 1], coords[3 * k + 2]) for k in range(n)]
    sc = {}
    while i < len(lines) and not lines[i].startswith("POINT_DATA"):
        i += 1
    while i < len(lines):
        L = lines[i]
        if L.startswith("SCALARS"):
            name = L.split()[1]
            i += 1
            if i < len(lines) and lines[i].startswith("LOOKUP"):
                i += 1
            vals, i = read_floats(lines, i, n)
            sc[name] = vals
            continue
        if L.startswith("VECTORS") or L.startswith("COLOR"):
            i += 1
            _, i = read_floats(lines, i, n * 3)
            continue
        i += 1
    return pts, sc


def read_cutter_cy(path):
    """Last POINT in Cutter POLYDATA is arc center (cx, Cy, 0)."""
    lines = open(path, encoding="utf-8", errors="ignore").read().splitlines()
    i = 0
    while i < len(lines) and not lines[i].startswith("POINTS"):
        i += 1
    if i >= len(lines):
        return None, None
    n = int(lines[i].split()[1])
    i += 1
    coords, _ = read_floats(lines, i, n * 3)
    # center is last point
    cx = coords[3 * (n - 1)]
    cy = coords[3 * (n - 1) + 1]
    # R from first arc point distance to center
    x0, y0 = coords[0], coords[1]
    R = math.hypot(x0 - cx, y0 - cy)
    return cy, R


def load_delta_map(path):
    """step -> delta from force_penetration.csv"""
    m = {}
    if not os.path.isfile(path):
        return m
    with open(path, newline="", encoding="utf-8", errors="ignore") as f:
        rd = csv.DictReader(f)
        for row in rd:
            try:
                m[int(row["step"])] = float(row["delta"])
            except Exception:
                continue
    return m


def pair_overlaps(pts, R, idx_a, idx_b, same_set=False):
    """Return list of positive penetrations pen = Ri+Rj-d."""
    pens = []
    if same_set:
        ids = idx_a
        for a in range(len(ids)):
            ia = ids[a]
            for b in range(a + 1, len(ids)):
                ib = ids[b]
                dx = pts[ia][0] - pts[ib][0]
                dy = pts[ia][1] - pts[ib][1]
                dz = pts[ia][2] - pts[ib][2]
                d = math.sqrt(dx * dx + dy * dy + dz * dz)
                pen = R[ia] + R[ib] - d
                if pen > EPS:
                    pens.append(pen)
    else:
        for ia in idx_a:
            for ib in idx_b:
                dx = pts[ia][0] - pts[ib][0]
                dy = pts[ia][1] - pts[ib][1]
                dz = pts[ia][2] - pts[ib][2]
                d = math.sqrt(dx * dx + dy * dy + dz * dz)
                pen = R[ia] + R[ib] - d
                if pen > EPS:
                    pens.append(pen)
    return pens


def cutter_dem_pens(pts, R, modes, Cy, Rc):
    """Convex cutter: pen = Rc - (d - Rs), sector |atan2(x, Cy-y)| roughly via alpha."""
    pens = []
    if Cy is None or Rc is None or Rc <= 0:
        return pens
    for i, (x, y, z) in enumerate(pts):
        if int(modes[i]) != 1:  # FREE only (DEM contact targets FREE)
            continue
        # sector check: angle from downward (-y) about center
        vx, vy = x - 0.0, y - Cy
        d = math.hypot(vx, vy)
        if d < 1.0e-18:
            continue
        # ang from -y axis
        ang = math.atan2(vx, -vy)  # 0 = straight down into rock
        if abs(ang) > ALPHA + 1.0e-12:
            continue
        # also x window like plate
        if x < -1.5 * RC or x > 1.5 * RC:
            continue
        pen = Rc - (d - R[i])
        if pen > EPS:
            pens.append(pen)
            # also record y for localization later
    return pens


def cutter_dem_pens_detailed(pts, R, modes, Cy, Rc):
    """Return pens with (pen, x, y) for localization."""
    out = []
    if Cy is None or Rc is None or Rc <= 0:
        return out
    for i, (x, y, z) in enumerate(pts):
        if int(modes[i]) != 1:
            continue
        vx, vy = x - 0.0, y - Cy
        d = math.hypot(vx, vy)
        if d < 1.0e-18:
            continue
        ang = math.atan2(vx, -vy)
        if abs(ang) > ALPHA + 1.0e-12:
            continue
        if x < -1.5 * RC or x > 1.5 * RC:
            continue
        pen = Rc - (d - R[i])
        if pen > EPS:
            out.append((pen, x, y, i))
    return out


def proxy_fem_pens(pts, R, modes):
    """
    PROXY→FEM geometric penetration into FAR continuum lane:
      FAR: |x| > band_half + iface_half
    pen = how much ball intrudes into FAR half-planes.
    Also report intrusion past specimen free surface y=0 (optional channel note).
    """
    pens_far = []
    pens_top = []  # past y=0 free surface
    x_far = BAND_HALF + IFACE_HALF
    for i, (x, y, z) in enumerate(pts):
        if int(modes[i]) != 0:  # PROXY
            continue
        r = R[i]
        # into FAR: if |x|+something
        # distance to FAR half-plane boundary from DEM side:
        # FAR starts at x=±x_far. Intrusion if |x| + ? 
        # If center in IFACE/DEM, surface reaches FAR when |x| + r > x_far
        # pen_far = |x| + r - x_far if >0 when approaching from inside
        ax = abs(x)
        pen_far = (ax + r) - x_far
        if pen_far > EPS:
            pens_far.append(pen_far)
        # past free surface y=0: pen = y + r - 0
        pen_top = (y + r) - 0.0
        if pen_top > EPS:
            pens_top.append(pen_top)
    return pens_far, pens_top


def stats(pens, Rmean, thr_fracs):
    if not pens:
        return {
            "n": 0,
            "max": 0.0,
            "mean": 0.0,
            "max_over_R": 0.0,
            "n_thr": {f: 0 for f in thr_fracs},
        }
    mx = max(pens)
    mn = sum(pens) / len(pens)
    return {
        "n": len(pens),
        "max": mx,
        "mean": mn,
        "max_over_R": (mx / Rmean) if Rmean > 0 else 0.0,
        "n_thr": {f: sum(1 for p in pens if p > f * Rmean) for f in thr_fracs},
    }


def localize_cutter(dets, Rmean):
    """Among cutter contacts, fraction with |x|<Rc (near tip)."""
    if not dets:
        return 0, 0.0, 0
    near = [t for t in dets if abs(t[1]) <= RC]
    mx_all = max(t[0] for t in dets)
    mx_near = max((t[0] for t in near), default=0.0)
    return len(near), mx_near, len(dets)


def main():
    os.makedirs(OUT, exist_ok=True)
    delta_map = load_delta_map(CURVE)
    pat = re.compile(r"Particle_step_(\d+)\.vtk$")
    steps = sorted(
        int(pat.search(f).group(1))
        for f in os.listdir(VTK)
        if pat.search(f)
    )
    if not steps:
        raise SystemExit("no Particle frames")

    # CSV header
    thr_cols = []
    for ch in ("cutter_dem", "free_free", "free_proxy", "proxy_fem_far"):
        for f in THR_FRAC:
            thr_cols.append("%s_N_ov_gt_%.2fR" % (ch, f))

    rows_out = []
    report = []
    report.append("identity,exploratory E2 Contact Penetration Audit")
    report.append("formal_pass,FORBIDDEN")
    report.append("physics_changed,NO")
    report.append("channels,Cutter->DEM ; FREE->FREE ; FREE->PROXY ; PROXY->FEM(FAR lane)")
    report.append("PROXY->FEM_def,ball intrusion past |x|=band+iface into FAR continuum")
    report.append("Cutter->DEM_def,convex pen = Rc-(d-R) on FREE in sector")
    report.append("thresholds_Rmean_frac,%s" % ",".join("%.2f" % f for f in THR_FRAC))
    report.append("")

    for st in steps:
        ppath = os.path.join(VTK, "Particle_step_%06d.vtk" % st)
        cpath = os.path.join(VTK, "Cutter_step_%06d.vtk" % st)
        pts, sc = read_particle(ppath)
        R = sc["radius"]
        modes = sc.get("RegionType") or sc["motion_mode"]
        Rmean = sum(R) / len(R)

        free = [i for i in range(len(pts)) if int(modes[i]) == 1]
        proxy = [i for i in range(len(pts)) if int(modes[i]) == 0]

        Cy, Rc = (None, None)
        if os.path.isfile(cpath):
            Cy, Rc = read_cutter_cy(cpath)
        # fallback Cy from delta
        delta = delta_map.get(st)
        if delta is None and Cy is not None:
            # arc_cy0=RC, Cy = RC + offset, offset=-delta => delta = RC - Cy
            delta = RC - Cy
        if Cy is None and delta is not None:
            Cy = RC - delta
            Rc = RC

        det = cutter_dem_pens_detailed(pts, R, modes, Cy, Rc)
        pens_cd = [t[0] for t in det]
        pens_ff = pair_overlaps(pts, R, free, free, same_set=True)
        pens_fp = pair_overlaps(pts, R, free, proxy, same_set=False)
        pens_pf_far, pens_pf_top = proxy_fem_pens(pts, R, modes)

        s_cd = stats(pens_cd, Rmean, THR_FRAC)
        s_ff = stats(pens_ff, Rmean, THR_FRAC)
        s_fp = stats(pens_fp, Rmean, THR_FRAC)
        s_pf = stats(pens_pf_far, Rmean, THR_FRAC)
        s_pt = stats(pens_pf_top, Rmean, THR_FRAC)

        n_near, mx_near, n_cd = localize_cutter(det, Rmean)
        # FREE-FREE: how many of max-overlap pairs are in tip box |x|<1.5Rc, y>-2Rc
        tip_ff = 0
        tip_ff_pens = []
        for a in range(len(free)):
            ia = free[a]
            for b in range(a + 1, len(free)):
                ib = free[b]
                dx = pts[ia][0] - pts[ib][0]
                dy = pts[ia][1] - pts[ib][1]
                dz = pts[ia][2] - pts[ib][2]
                d = math.sqrt(dx * dx + dy * dy + dz * dz)
                pen = R[ia] + R[ib] - d
                if pen <= EPS:
                    continue
                xm = 0.5 * (pts[ia][0] + pts[ib][0])
                ym = 0.5 * (pts[ia][1] + pts[ib][1])
                if abs(xm) <= 1.5 * RC and ym > -2.0 * RC:
                    tip_ff += 1
                    tip_ff_pens.append(pen)
        tip_ff_max = max(tip_ff_pens) if tip_ff_pens else 0.0
        tip_ff_frac = (tip_ff / s_ff["n"]) if s_ff["n"] > 0 else 0.0

        row = {
            "step": st,
            "delta": delta if delta is not None else float("nan"),
            "Rmean": Rmean,
            "cutter_dem_max": s_cd["max"],
            "cutter_dem_max_over_R": s_cd["max_over_R"],
            "cutter_dem_mean": s_cd["mean"],
            "cutter_dem_N": s_cd["n"],
            "cutter_dem_N_near_tip": n_near,
            "cutter_dem_max_near_tip": mx_near,
            "free_free_max": s_ff["max"],
            "free_free_max_over_R": s_ff["max_over_R"],
            "free_free_mean": s_ff["mean"],
            "free_free_N": s_ff["n"],
            "free_free_N_tip_box": tip_ff,
            "free_free_tip_box_frac": tip_ff_frac,
            "free_free_max_in_tip_box": tip_ff_max,
            "free_proxy_max": s_fp["max"],
            "free_proxy_max_over_R": s_fp["max_over_R"],
            "free_proxy_mean": s_fp["mean"],
            "free_proxy_N": s_fp["n"],
            "proxy_fem_far_max": s_pf["max"],
            "proxy_fem_far_max_over_R": s_pf["max_over_R"],
            "proxy_fem_far_mean": s_pf["mean"],
            "proxy_fem_far_N": s_pf["n"],
            "proxy_top_surface_max": s_pt["max"],
            "proxy_top_surface_N": s_pt["n"],
        }
        for f in THR_FRAC:
            row["cutter_dem_N_gt_%.2fR" % f] = s_cd["n_thr"][f]
            row["free_free_N_gt_%.2fR" % f] = s_ff["n_thr"][f]
            row["free_proxy_N_gt_%.2fR" % f] = s_fp["n_thr"][f]
            row["proxy_fem_far_N_gt_%.2fR" % f] = s_pf["n_thr"][f]
        rows_out.append(row)

    # write time series CSV
    csv_path = os.path.join(OUT, "penetration_vs_step.csv")
    keys = list(rows_out[0].keys())
    with open(csv_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        for r in rows_out:
            w.writerow(r)

    # peak summary
    def peak(key):
        return max(rows_out, key=lambda r: r[key])

    report.append("=== peak over timeline ===")
    for label, kmax, kR in (
        ("Cutter->DEM", "cutter_dem_max", "cutter_dem_max_over_R"),
        ("FREE->FREE", "free_free_max", "free_free_max_over_R"),
        ("FREE->PROXY", "free_proxy_max", "free_proxy_max_over_R"),
        ("PROXY->FEM_FAR", "proxy_fem_far_max", "proxy_fem_far_max_over_R"),
    ):
        r = peak(kmax)
        report.append("%s_peak_max,%.6e" % (label, r[kmax]))
        report.append("%s_peak_max_over_R,%.6e" % (label, r[kR]))
        report.append("%s_peak_at_step,%d" % (label, r["step"]))
        report.append("%s_peak_at_delta,%.6e" % (label, r["delta"]))

    report.append("")
    report.append("=== localization (FREE->FREE) ===")
    r5500 = rows_out[-1]
    report.append("at_last_step,%d" % r5500["step"])
    report.append("free_free_N,%d" % r5500["free_free_N"])
    report.append("free_free_N_in_tip_box,%d" % r5500["free_free_N_tip_box"])
    report.append("free_free_tip_box_frac,%.4f" % r5500["free_free_tip_box_frac"])
    report.append("free_free_max_in_tip_box,%.6e" % r5500["free_free_max_in_tip_box"])
    report.append("free_free_max_global,%.6e" % r5500["free_free_max"])
    report.append("")
    report.append("=== localization (Cutter->DEM) ===")
    report.append("cutter_dem_N,%d" % r5500["cutter_dem_N"])
    report.append("cutter_dem_N_near_tip_|x|<Rc,%d" % r5500["cutter_dem_N_near_tip"])
    report.append("cutter_dem_max_near_tip,%.6e" % r5500["cutter_dem_max_near_tip"])
    report.append("")
    report.append("=== interpretation hints ===")
    report.append("if_only_tip_large,local high compression under cutter")
    report.append("if_all_channels_large,globally soft contacts")
    report.append("PROXY_FEM_FAR_should_stay_near_0,placement/mask health")

    # tip-dominated flag for FREE-FREE at last step
    tip_dom = (
        r5500["free_free_N"] > 0
        and r5500["free_free_tip_box_frac"] >= 0.5
        and r5500["free_free_max_in_tip_box"] >= 0.9 * r5500["free_free_max"]
    )
    report.append("FREE_FREE_tip_dominated_at_end,%d" % (1 if tip_dom else 0))

    rep_path = os.path.join(OUT, "audit_report.txt")
    open(rep_path, "w", encoding="utf-8").write("\n".join(report) + "\n")
    print("wrote", csv_path)
    print("wrote", rep_path)
    print("frames", len(steps))
    print("last FREE-FREE max/R", "%.3f" % r5500["free_free_max_over_R"],
          "tip_frac", "%.2f" % r5500["free_free_tip_box_frac"],
          "tip_dominated", tip_dom)


if __name__ == "__main__":
    main()
