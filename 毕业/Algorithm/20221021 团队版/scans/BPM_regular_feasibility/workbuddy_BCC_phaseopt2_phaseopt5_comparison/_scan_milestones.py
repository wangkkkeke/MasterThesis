# Read-only milestone scan for phaseopt2 vs phaseopt5. No solver.
from pathlib import Path
import re, json, csv
import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "BPM_regular_feasibility" / "workbuddy_BCC_phaseopt2_phaseopt5_comparison"
OUT.mkdir(parents=True, exist_ok=True)

CASES = {
    "phaseopt2": dict(
        dir=ROOT / "out-TRIAL_B1_BCC_phaseopt2",
        dt=5e-8,
        damp=0.35,
        dpeak=5.128,
    ),
    "phaseopt5": dict(
        dir=ROOT / "out-TRIAL_B1_BCC_phaseopt5",
        dt=6e-8,
        damp=0.7,
        dpeak=4.042,
    ),
}


def drel_mm(step, dt, vrel=0.01):
    return step * dt * vrel * 1000.0


def list_bond_files(d):
    fs = []
    for p in d.glob("*-dem-bonds-*.vtk"):
        m = re.search(r"-dem-bonds-(\d+)\.vtk$", p.name)
        if m:
            fs.append((int(m.group(1)), p))
    fs.sort()
    return fs


def count_broken_fast(path):
    data = path.read_bytes()
    key = b"SCALARS broken"
    i = data.find(key)
    if i < 0:
        return None, None, 0, 0
    head = data[:8000].decode("ascii", "ignore").splitlines()
    step = None
    t = None
    for j, L in enumerate(head):
        if L.startswith("STEP") and j + 1 < len(head):
            try:
                step = int(head[j + 1].strip())
            except Exception:
                pass
        if L.startswith("TimeValue") and j + 1 < len(head):
            try:
                t = float(head[j + 1].strip())
            except Exception:
                pass
    j = data.find(b"\n", i)
    j = data.find(b"\n", j + 1) + 1
    tail = data[j:]
    for stop in (b"\nSCALARS ", b"\nVECTORS ", b"\nCELL_DATA", b"\nPOINT_DATA"):
        k = tail.find(stop)
        if k >= 0:
            tail = tail[:k]
    arr = np.fromstring(tail.decode("ascii", "ignore"), sep=" ", dtype=np.float64)
    nb = int(np.sum(arr == 1))
    return step, t, int(arr.size), nb


def classify_regions(mids, Rd=25.0):
    """mids: Nx3 midpoints in meters. Poles/center use same fractions as prior reports."""
    if len(mids) == 0:
        return dict(pole_u=0, pole_l=0, center=0, other=0)
    x = mids[:, 0] * 1000.0
    y = mids[:, 1] * 1000.0
    pole_u = int(np.sum(y > 0.6 * Rd))
    pole_l = int(np.sum(y < -0.6 * Rd))
    center = int(np.sum((np.abs(x) <= 0.25 * Rd) & (np.abs(y) <= 0.25 * Rd)))
    other = len(mids) - pole_u - pole_l  # not exclusive with center
    return dict(pole_u=pole_u, pole_l=pole_l, center=center, other=other)


def midpoints_broken(path):
    text = path.read_text(encoding="utf-8", errors="ignore").splitlines()
    npts = None
    pts = []
    i = 0
    while i < len(text):
        if text[i].startswith("POINTS"):
            npts = int(text[i].split()[1])
            i += 1
            while len(pts) < npts * 3:
                pts.extend(map(float, text[i].split()))
                i += 1
            break
        i += 1
    pts = np.asarray(pts, dtype=np.float64).reshape(-1, 3)
    while i < len(text) and not text[i].startswith("LINES"):
        i += 1
    nlines = int(text[i].split()[1])
    i += 1
    conn = []
    while len(conn) < nlines:
        nums = list(map(int, text[i].split()))
        i += 1
        conn.append((nums[1], nums[2]))
    while i < len(text) and not text[i].startswith("SCALARS broken"):
        i += 1
    i += 2
    broken = []
    while len(broken) < nlines and i < len(text):
        if text[i] and text[i][0].isalpha():
            break
        broken.extend(int(float(x)) for x in text[i].split())
        i += 1
    broken = np.asarray(broken[:nlines], dtype=np.int8)
    mid = []
    for k, (a, b) in enumerate(conn):
        if broken[k] == 1:
            mid.append(0.5 * (pts[a] + pts[b]))
    mid = np.asarray(mid) if mid else np.zeros((0, 3))
    return mid, int(broken.sum()), nlines


def nearest(files, step_target):
    return min(files, key=lambda x: abs(x[0] - step_target))


def main():
    summary = {}
    for name, meta in CASES.items():
        print("CASE", name, flush=True)
        files = list_bond_files(meta["dir"])
        steps = [s for s, _ in files]
        lo, hi = 0, len(files) - 1
        first_idx = None
        cache = {}

        def get(idx):
            if idx not in cache:
                s, p = files[idx]
                st, t, nk, nb = count_broken_fast(p)
                cache[idx] = (s, st, t, nk, nb, drel_mm(s, meta["dt"]))
                print(
                    f"  read {name} step={s} nb={nb} d={cache[idx][5]:.3f}",
                    flush=True,
                )
            return cache[idx]

        while lo <= hi:
            mid = (lo + hi) // 2
            s, st, t, nk, nb, dmm = get(mid)
            if nb == 0:
                lo = mid + 1
            else:
                first_idx = mid
                hi = mid - 1
        first = None
        last0 = None
        if first_idx is not None:
            first = get(first_idx)
            if first_idx > 0:
                last0 = get(first_idx - 1)
            # classify first-break region
            _, pfirst = files[first_idx]
            mids, nb, nk = midpoints_broken(pfirst)
            reg = classify_regions(mids)
            print(f"  first-break regions {reg}", flush=True)
        else:
            reg = None

        samples = []
        for td in [2.5, 3.0, 3.5, 4.0, 4.08, 4.14, 4.5, 5.0, 5.128, 5.375, 5.625]:
            want = td / (0.01 * 1000 * meta["dt"])
            s, p = nearest(files, want)
            dmm = drel_mm(s, meta["dt"])
            if abs(dmm - td) > 0.25:
                samples.append(
                    dict(kind="abs", target=td, note="far", step=s, d_rel=dmm)
                )
                continue
            st, t, nk, nb = count_broken_fast(p)
            samples.append(
                dict(
                    kind="abs",
                    target=td,
                    step=s,
                    d_rel=drel_mm(s, meta["dt"]),
                    n_bonds=nk,
                    n_broken=nb,
                )
            )
            print(f"  abs {td}: step={s} nb={nb}", flush=True)

        for dd in [-1.0, -0.5, 0.0, 0.25, 0.5]:
            td = meta["dpeak"] + dd
            want = td / (0.01 * 1000 * meta["dt"])
            s, p = nearest(files, want)
            st, t, nk, nb = count_broken_fast(p)
            samples.append(
                dict(
                    kind="delta",
                    delta=dd,
                    target=td,
                    step=s,
                    d_rel=drel_mm(s, meta["dt"]),
                    n_bonds=nk,
                    n_broken=nb,
                )
            )
            print(f"  dd {dd}: step={s} nb={nb}", flush=True)

        # spatial midpoints at peak and abs 4.5 for figure
        spatial = {}
        for tag, td in [("peak", meta["dpeak"]), ("abs_4p5", 4.5)]:
            want = td / (0.01 * 1000 * meta["dt"])
            s, p = nearest(files, want)
            mids, nb, nk = midpoints_broken(p)
            reg2 = classify_regions(mids)
            spatial[tag] = dict(
                step=s,
                d_rel=drel_mm(s, meta["dt"]),
                n_broken=nb,
                regions=reg2,
                path=str(p),
            )
            # save midpoints xy mm for plotting
            if len(mids):
                xy = np.column_stack([mids[:, 0] * 1000, mids[:, 1] * 1000])
                np.savetxt(
                    OUT / f"broken_mid_xy_{name}_{tag}.csv",
                    xy,
                    delimiter=",",
                    header="x_mm,y_mm",
                    comments="",
                )
            print(f"  spatial {tag}: nb={nb} {reg2}", flush=True)

        summary[name] = dict(
            damp=meta["damp"],
            dt=meta["dt"],
            dpeak=meta["dpeak"],
            n_dumps=len(files),
            step_min=steps[0],
            step_max=steps[-1],
            first_broken=(
                None
                if first is None
                else dict(
                    step=first[0],
                    d_rel=first[5],
                    n_broken=first[4],
                    n_bonds=first[3],
                    regions=reg,
                )
            ),
            last_zero=(
                None
                if last0 is None
                else dict(step=last0[0], d_rel=last0[5], n_broken=last0[4])
            ),
            samples=samples,
            spatial=spatial,
        )

    (OUT / "damage_milestones_raw.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )
    print("WROTE milestones json", flush=True)

    # Peak-phase align table (authoritative prior)
    prior = [
        (-1.0, "phaseopt2", 4.125, 0.610, 4891, 569, 3857, 0, 9, 0.30, 11.6, 0, 0, 0.0011, 1e-5),
        (-1.0, "phaseopt5", 3.030, 0.753, 38, 33, 5, 0, 0, 0.40, 2.6, 0, 0, 0.0011, 0),
        (-0.5, "phaseopt2", 4.625, 0.848, 9962, 4449, 4412, 0, 34, 0.30, 11.6, 0, 0, 0.0010, 1e-5),
        (-0.5, "phaseopt5", 3.540, 0.794, 199, 112, 87, 0, 0, 0.47, 3.5, 0, 0, 0.0015, 0),
        (0.0, "phaseopt2", 5.125, 0.985, 13326, 6141, 5489, 0, 45, 0.31, 11.6, 0, 0, 0.0011, 1e-5),
        (0.0, "phaseopt5", 4.050, 0.953, 2820, 1952, 868, 0, 7, 0.53, 6.3, 0, 0, 0.0017, 0),
        (0.25, "phaseopt2", 5.375, 0.0, 22226, 9216, 7878, 1586, 2985, 3.17, 12.9, 0, 0, 0.103, 0.244),
        (0.25, "phaseopt5", 4.290, 0.846, 9420, 4597, 3874, 0, 30, 0.44, 7.5, 0, 0, 0.0013, 7e-5),
        (0.5, "phaseopt2", 5.625, 0.0, 22230, 9220, 7878, 1586, 29401, 2.84, 13.6, 0, 0, 0.104, 0.151),
        (0.5, "phaseopt5", 4.530, 0.0, 14565, 7530, 4089, 1393, 3996, 1.33, 215.2, 21, 13, 0.289, 0.022),
    ]
    with (OUT / "TABLE_damage_evolution_delta_d.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        w = csv.writer(f)
        w.writerow(
            [
                "delta_d_mm",
                "case",
                "d_rel_mm",
                "Fstar",
                "n_broken_current_VTK",
                "pole_u",
                "pole_l",
                "center",
                "n_flyout_envelope",
                "speed_p95_mps",
                "speed_max_mps",
                "n_speed_gt50",
                "n_speed_gt100",
                "VTK_sum_half_mv2",
                "zmhis_Ek",
                "note",
            ]
        )
        for r in prior:
            w.writerow(
                list(r)
                + [
                    "from_REPORT_BCC_phaseopt2_vs5_peak_phase_align; broken=current effective in dump; flyout=r_xy>Rmax0+2r"
                ]
            )

    with (OUT / "TABLE_milestones_absolute_drel.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        w = csv.writer(f)
        w.writerow(
            [
                "d_rel_mm",
                "case",
                "event",
                "step",
                "n_broken",
                "pole_u",
                "pole_l",
                "center",
                "source",
            ]
        )
        p5_abs = [
            (2.64, "phaseopt5", "last_zero", 4400000, 0, "", "", ""),
            (2.67, "phaseopt5", "first_break_upper", 4450000, 3, 3, 0, 0),
            (3.0, "phaseopt5", "prepeak", 5000000, 35, 30, 5, 0),
            (3.5, "phaseopt5", "prepeak", 5850000, 191, 112, 79, 0),
            (4.0, "phaseopt5", "near_peak", 6650000, 2675, 1904, 771, 0),
            (4.08, "phaseopt5", "first_center", 6800000, None, "", "", 172),
            (4.14, "phaseopt5", "first_through", 6900000, 8930, 4615, 4315, 359),
            (4.5, "phaseopt5", "abs_4.5", 7500000, 14565, 8916, 5649, 1474),
        ]
        for r in p5_abs:
            w.writerow(list(r) + ["REPORT_BCC_phaseopt5_damp07_v001_crack_dynamics"])

        fb = summary["phaseopt2"]["first_broken"]
        lz = summary["phaseopt2"]["last_zero"]
        if lz:
            w.writerow(
                [
                    f"{lz['d_rel']:.3f}",
                    "phaseopt2",
                    "last_zero",
                    lz["step"],
                    0,
                    "",
                    "",
                    "",
                    "this_scan_binary_search",
                ]
            )
        if fb:
            reg = fb.get("regions") or {}
            w.writerow(
                [
                    f"{fb['d_rel']:.3f}",
                    "phaseopt2",
                    "first_break",
                    fb["step"],
                    fb["n_broken"],
                    reg.get("pole_u", ""),
                    reg.get("pole_l", ""),
                    reg.get("center", ""),
                    "this_scan_binary_search+midpoint_regions",
                ]
            )
        for s in summary["phaseopt2"]["samples"]:
            if s.get("kind") == "abs" and "n_broken" in s:
                w.writerow(
                    [
                        f"{s['d_rel']:.3f}",
                        "phaseopt2",
                        "abs_sample",
                        s["step"],
                        s["n_broken"],
                        "",
                        "",
                        "",
                        "this_scan",
                    ]
                )

    # pre/peak/post comparison table
    with (OUT / "TABLE_pre_peak_post_compare.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        w = csv.writer(f)
        w.writerow(["metric", "phaseopt2", "phaseopt5", "tag"])
        rows = [
            ("DampNode", "0.35", "0.7", "param"),
            ("dt_s", "5e-8", "6e-8", "param"),
            ("Fy_peak_N", "3057.0", "3044.7", "obs"),
            ("d_peak_mm", "5.128", "4.042", "obs"),
            ("peak_step", "10256400", "6736800", "obs"),
            ("first_break_drel_mm", "", "", "fill"),
            ("first_center_drel_mm", "unknown_this_pass", "4.08", "obs/unknown"),
            ("through_drel_mm", "unknown_strict", "4.14", "obs/unknown"),
            ("n_broken_at_peak", "13326", "2820", "obs_delta0"),
            ("prepeak_break_rate_per_mm_-1_to_0", "8435", "2727", "obs"),
            ("Fstar_at_+0.25", "~0", "0.846", "obs"),
            ("Fstar_at_+0.5", "~0", "~0", "obs"),
            ("n_flyout_+0.25", "2985", "30", "obs_envelope"),
            ("n_flyout_+0.5", "29401*", "3996", "obs;*mostly rigid body over threshold"),
            ("n_speed_gt50_at_+0.5", "0", "21", "obs"),
            ("vmax_at_+0.5_mps", "13.6", "215.2", "obs"),
            ("VTK_KE_at_+0.5", "0.104", "0.289", "obs"),
            ("zmhis_Ek_at_+0.5", "0.151", "0.022", "obs_separate"),
            ("mainbody_mode_+0.25_to_+0.5", "near-rigid COM migrate", "fragment+local flyers", "obs"),
        ]
        # fill first break from scan
        for name in ("phaseopt2", "phaseopt5"):
            fb = summary[name]["first_broken"]
            if fb:
                for i, r in enumerate(rows):
                    if r[0] == "first_break_drel_mm":
                        if name == "phaseopt2":
                            rows[i] = (
                                r[0],
                                f"{fb['d_rel']:.3f} (n={fb['n_broken']})",
                                r[2],
                                "obs_scan",
                            )
                        else:
                            rows[i] = (
                                r[0],
                                r[1],
                                f"{fb['d_rel']:.3f} (n={fb['n_broken']})",
                                "obs_scan_or_prior",
                            )
        for r in rows:
            w.writerow(r)

    # flyout energy table
    with (OUT / "TABLE_flyout_energy_compare.csv").open(
        "w", newline="", encoding="utf-8"
    ) as f:
        w = csv.writer(f)
        w.writerow(
            [
                "phase",
                "case",
                "d_rel_mm",
                "n_flyout_envelope",
                "flyout_meaning",
                "speed_p95",
                "speed_max",
                "n_gt50",
                "VTK_KE",
                "zmhis_Ek",
                "notes",
            ]
        )
        notes = {
            ("phaseopt2", 0.25): "2985 outside; ~83% still bonded to clusters; not free particles",
            ("phaseopt2", 0.5): "29401 outside mostly whole mainbody crossed fixed radius; +4 new breaks only",
            ("phaseopt5", 0.25): "30 outside; still high Fy~2.6kN",
            ("phaseopt5", 0.5): "3996 outside; 21 extreme flyers detach ~step 7.3e6; VTK KE spike",
        }
        for dd, case, drel, _, _, _, _, _, fly, p95, vmax, n50, n100, vke, zke in prior:
            if dd < 0:
                continue
            key = (case, dd)
            meaning = "r_xy>Rmax0+2r"
            w.writerow(
                [
                    f"delta={dd}",
                    case,
                    drel,
                    fly,
                    meaning,
                    p95,
                    vmax,
                    n50,
                    vke,
                    zke,
                    notes.get(key, ""),
                ]
            )

    print("CSV tables done", flush=True)
    print(
        json.dumps(
            {
                k: {
                    "first": summary[k]["first_broken"],
                    "last0": summary[k]["last_zero"],
                }
                for k in summary
            },
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
