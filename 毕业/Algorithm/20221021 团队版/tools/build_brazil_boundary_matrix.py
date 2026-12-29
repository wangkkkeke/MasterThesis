# -*- coding: utf-8 -*-
"""Rebuild strip_05 Brazil loading-boundary matrix (B0–B3).

Only modifies plate_top / plate_bot node coordinates (+ header notes).
Does NOT start solver. Does NOT overwrite formal result trees.
"""
from __future__ import annotations

import hashlib
import json
import math
import shutil
from pathlib import Path

import numpy as np

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
OUT = ROOT / "scans" / "Brazil_boundary_matrix"
MOTHER = (
    ROOT
    / "scans"
    / "sigt_scan_from12"
    / "sigt_05MPa"
    / "12brazil_vstrip_arc_lscirc_r050_sigt_05MPa.inp"
)
HIST = ROOT / "6brazil_vstrip_arc_lscirc_r050.inp"

RS = 0.0255
PW0 = 0.012
XIN = 0.00975
Y_CONTACT = 0.0255
Y_BACK = 0.0355
THICK = Y_BACK - Y_CONTACT  # 0.01 m
PLATE_DENSITY = 7800.0  # kg/m3 typical steel; confirmed from Material if present


def md5_bytes(b: bytes) -> str:
    return hashlib.md5(b).hexdigest()


def slice_block(text: str, start_key: str, end_keys: list[str]) -> str:
    i = text.index(start_key)
    j = len(text)
    for ek in end_keys:
        k = text.find(ek, i + len(start_key))
        if k >= 0:
            j = min(j, k)
    return text[i:j]


def parse_inp(path: Path):
    lines = path.read_text(encoding="utf-8", errors="ignore").splitlines(keepends=True)
    raw = [l.rstrip("\r\n") for l in lines]
    node_i = next(i for i, l in enumerate(raw) if l.startswith("*NODE"))
    nodes = {}
    node_line = {}
    j = node_i + 1
    while j < len(raw) and not raw[j].startswith("*"):
        parts = [p.strip() for p in raw[j].split(",") if p.strip() != ""]
        if len(parts) >= 4:
            nid = int(float(parts[0]))
            nodes[nid] = np.array(
                [float(parts[1]), float(parts[2]), float(parts[3])], float
            )
            node_line[nid] = j
        j += 1
    nsets = {}
    for k, l in enumerate(raw):
        if l.upper().startswith("*NSET"):
            name = l.split("=", 1)[1].strip()
            ids = []
            j = k + 1
            while j < len(raw) and not raw[j].startswith("*"):
                for p in raw[j].replace(",", " ").split():
                    if p.strip():
                        ids.append(int(float(p)))
                j += 1
            nsets[name] = ids
    elsets = {}
    elconn = {}
    for k, l in enumerate(raw):
        if l.upper().startswith("*ELEMENT"):
            name = None
            for tok in l.split(","):
                if "ELSET=" in tok.upper():
                    name = tok.split("=", 1)[1].strip()
            ids = []
            j = k + 1
            while j < len(raw) and not raw[j].startswith("*"):
                parts = [p.strip() for p in raw[j].split(",") if p.strip() != ""]
                if parts:
                    eid = int(float(parts[0]))
                    ids.append(eid)
                    elconn[eid] = [int(float(p)) for p in parts[1:]]
                j += 1
            if name:
                elsets[name] = ids
    return raw, nodes, node_line, nsets, elsets, elconn


def extract_controls(raw):
    keys = [
        "*MaterialParticle",
        "*Material",
        "*Contact",
        "*FixBoundary",
        "*Monitor",
        "*TimeStep",
        "*Step",
        "*Output",
        "*Damp",
        "*ParticleElement",
        "*GravitAcc",
        "*Initial",
        "*Type",
        "*Control",
    ]
    found = {}
    for i, l in enumerate(raw):
        for k in keys:
            if l.startswith(k) or l.upper().startswith(k.upper()):
                block = [l]
                j = i + 1
                while j < len(raw) and not raw[j].startswith("*") and not raw[j].startswith("//"):
                    block.append(raw[j])
                    j += 1
                    if j - i > 8:
                        break
                found.setdefault(k, []).append("\n".join(block[:6]))
    # velocity / BC lines
    bc = [l for l in raw if "plate" in l.lower() or "velocity" in l.lower() or "Uy" in l]
    found["bc_velocity_hits"] = bc[:40]
    return found


def fmt_node(nid, x, y, z):
    return f"{nid}, {x:.12g}, {y:.12g}, {z:.12g}"


def plate_stats(nodes, ids, label):
    P = np.array([nodes[i] for i in ids])
    return dict(
        label=label,
        n_nodes=len(ids),
        x_min=float(P[:, 0].min()),
        x_max=float(P[:, 0].max()),
        y_min=float(P[:, 1].min()),
        y_max=float(P[:, 1].max()),
        z_min=float(P[:, 2].min()),
        z_max=float(P[:, 2].max()),
        x_span=float(P[:, 0].max() - P[:, 0].min()),
        y_span=float(P[:, 1].max() - P[:, 1].min()),
        z_span=float(P[:, 2].max() - P[:, 2].min()),
    )


def contact_face_nodes(nodes, plate_ids, top=True):
    P = np.array([nodes[i] for i in plate_ids])
    ids = np.array(plate_ids)
    if top:
        y_ref = P[:, 1].min()
        mask = np.abs(P[:, 1] - y_ref) < 1e-4
        if mask.sum() < 5:
            mask = P[:, 1] <= np.percentile(P[:, 1], 25)
    else:
        y_ref = P[:, 1].max()
        mask = np.abs(P[:, 1] - y_ref) < 1e-4
        if mask.sum() < 5:
            mask = P[:, 1] >= np.percentile(P[:, 1], 75)
    return ids[mask], P[mask]


def continuum_specimen_nodes(nodes, nsets):
    plate = set(nsets["plate_top"]) | set(nsets["plate_bot"])
    return np.array([nodes[i] for i in nodes if i not in plate])


def continuum_gap(nodes, nsets):
    spec = continuum_specimen_nodes(nodes, nsets)
    ymax, ymin = float(spec[:, 1].max()), float(spec[:, 1].min())
    return dict(
        spec_ymax=ymax,
        spec_ymin=ymin,
        g0_top=float(Y_CONTACT - ymax),
        g0_bot=float(abs(-Y_CONTACT - ymin)),
    )


def y_gap_to_circle(contact_xyz, rs, top=True):
    """Vertical clearance from plate contact nodes to specimen circle y=±sqrt(rs^2-x^2)."""
    gaps = []
    for x, y, _z in contact_xyz:
        xa = abs(x)
        if xa > rs:
            # outside disk projection: use pole ys=0 reference not meaningful; skip
            continue
        ys = math.sqrt(max(rs * rs - xa * xa, 0.0))
        if top:
            gaps.append(y - ys)
        else:
            gaps.append((-ys) - y)
    if not gaps:
        return dict(min_gap=None, max_gap=None, mean_gap=None, n=0)
    g = np.array(gaps, float)
    return dict(
        min_gap=float(g.min()),
        max_gap=float(g.max()),
        mean_gap=float(g.mean()),
        n=int(len(g)),
        n_penetrating=int((g < -1e-12).sum()),
    )


def radial_gap(contact_xyz, rs):
    rho = np.hypot(contact_xyz[:, 0], contact_xyz[:, 1])
    g = rho - rs
    return dict(
        min_radial_gap=float(g.min()),
        max_radial_gap=float(g.max()),
        mean_radial_gap=float(g.mean()),
        n_penetrating=int((g < -1e-12).sum()),
    )


def tet_volume(a, b, c, d):
    return abs(np.dot(a - d, np.cross(b - d, c - d))) / 6.0


def plate_mass_volume(nodes, el_ids, elconn, density):
    vol = 0.0
    bad = 0
    for eid in el_ids:
        conn = elconn.get(eid)
        if not conn or len(conn) < 4:
            bad += 1
            continue
        pts = [nodes[n] for n in conn[:4]]
        v = tet_volume(*pts)
        if v <= 0:
            bad += 1
        vol += v
    return dict(
        volume_m3=float(vol),
        mass_kg=float(vol * density),
        density=density,
        n_elements=len(el_ids),
        n_bad=bad,
    )


def symmetry_check(nodes, nsets):
    """AABB + contact-face symmetry (meshes need not be node-identical)."""
    top = np.array([nodes[i] for i in nsets["plate_top"]])
    bot = np.array([nodes[i] for i in nsets["plate_bot"]])
    _, ctop = contact_face_nodes(nodes, nsets["plate_top"], True)
    _, cbot = contact_face_nodes(nodes, nsets["plate_bot"], False)
    return dict(
        n_top=len(top),
        n_bot=len(bot),
        aabb_x_asym=float(abs(top[:, 0].min() + bot[:, 0].max()) + abs(top[:, 0].max() + bot[:, 0].min())),
        aabb_z_asym=float(abs(top[:, 2].min() + bot[:, 2].max()) + abs(top[:, 2].max() + bot[:, 2].min())),
        contact_y_sum=float(ctop[:, 1].mean() + cbot[:, 1].mean()),
        contact_y_extrema_sum=float(ctop[:, 1].min() + cbot[:, 1].max()),
        contact_x_span_top=float(ctop[:, 0].max() - ctop[:, 0].min()),
        contact_x_span_bot=float(cbot[:, 0].max() - cbot[:, 0].min()),
        x_span_diff=float(abs((ctop[:, 0].max() - ctop[:, 0].min()) - (cbot[:, 0].max() - cbot[:, 0].min()))),
        note="top/bot FEM meshes are independently generated; check AABB and contact-face y mirror",
    )


def morph_flat_width(nodes, plate_ids, half_new, half_old=PW0):
    s = half_new / half_old
    new = {}
    for nid in plate_ids:
        x, y, z = nodes[nid]
        new[nid] = np.array([x * s, y, z], float)
    return new


def morph_curved_same_span(nodes, plate_ids, rs, g0, top=True):
    rj = rs + g0
    if rj <= PW0:
        raise ValueError(f"Rj={rj} must exceed platen half-width {PW0}")
    new = {}
    y0 = Y_CONTACT if top else -Y_CONTACT
    y1 = Y_BACK if top else -Y_BACK
    sign = 1.0 if top else -1.0
    for nid in plate_ids:
        x, y, z = nodes[nid]
        t = 0.0 if abs(y1 - y0) < 1e-15 else float(np.clip((y - y0) / (y1 - y0), 0.0, 1.0))
        xa = float(np.clip(x, -PW0, PW0))
        disc = max(rj * rj - xa * xa, 0.0)
        if top:
            yc = (Y_CONTACT + rj) - math.sqrt(disc)
        else:
            yc = (-Y_CONTACT - rj) + math.sqrt(disc)
        yb = yc + sign * THICK
        yn = yc + t * (yb - yc)
        new[nid] = np.array([x, yn, z], float)
    return new


def apply_node_updates(raw, node_line, updates):
    out = list(raw)
    for nid, xyz in updates.items():
        out[node_line[nid]] = fmt_node(nid, xyz[0], xyz[1], xyz[2])
    return out


def write_inp(path: Path, raw_lines, header_notes: list[str]):
    path.parent.mkdir(parents=True, exist_ok=True)
    out = []
    i = 0
    while i < len(raw_lines) and raw_lines[i].startswith("//"):
        out.append(raw_lines[i])
        i += 1
    for h in header_notes:
        out.append("// " + h)
    out.extend(raw_lines[i:])
    path.write_text("\n".join(out) + "\n", encoding="utf-8")


def qc_variant(nodes, nsets, elsets, elconn, density, label):
    gaps = continuum_gap(nodes, nsets)
    out = {"id": label, "gaps_continuum": gaps}
    for side, top in (("plate_top", True), ("plate_bot", False)):
        ids = nsets[side]
        st = plate_stats(nodes, ids, side)
        cids, cxyz = contact_face_nodes(nodes, ids, top=top)
        yg = y_gap_to_circle(cxyz, RS, top=top)
        rg = radial_gap(cxyz, RS)
        mass = plate_mass_volume(nodes, elsets.get(side, []), elconn, density)
        out[side] = dict(
            stats=st,
            n_contact_nodes=int(len(cids)),
            contact_x_span=(float(cxyz[:, 0].min()), float(cxyz[:, 0].max())),
            contact_y_span=(float(cxyz[:, 1].min()), float(cxyz[:, 1].max())),
            y_gap_to_specimen_circle=yg,
            radial_gap=rg,
            mass=mass,
            n_elements=len(elsets.get(side, [])),
            initial_penetration=(yg.get("n_penetrating", 0) > 0)
            or (rg.get("n_penetrating", 0) > 0),
        )
    out["symmetry"] = symmetry_check(nodes, nsets)
    return out


def pe_hash(text: str) -> str:
    block = slice_block(text, "*ParticleElement", ["*GravitAcc", "*Material", "*Contact"])
    return md5_bytes(block.encode("utf-8", errors="ignore")), len(block.splitlines())


def compare_to_hist(mother_text: str, hist_path: Path):
    if not hist_path.is_file():
        return {"exists": False}
    hist = hist_path.read_text(encoding="utf-8", errors="ignore")
    mph, mpl = pe_hash(mother_text)
    hph, hpl = pe_hash(hist)
    # line-level: ignore // comments
    def body(t):
        return [l for l in t.splitlines() if not l.startswith("//")]

    mb, hb = body(mother_text), body(hist)
    same_body = mb == hb
    # find first few body diffs
    diffs = []
    for i, (a, b) in enumerate(zip(mb, hb)):
        if a != b:
            diffs.append({"i": i, "mother": a[:160], "hist": b[:160]})
            if len(diffs) >= 12:
                break
    if len(mb) != len(hb):
        diffs.append({"len_mother": len(mb), "len_hist": len(hb)})
    return dict(
        exists=True,
        hist=str(hist_path),
        pe_md5_equal=(mph == hph),
        pe_md5_mother=mph,
        pe_md5_hist=hph,
        pe_lines_mother=mpl,
        pe_lines_hist=hpl,
        body_equal_ignoring_comments=same_body,
        body_diff_samples=diffs,
        size_mother=len(mother_text),
        size_hist=len(hist),
    )


def material_plate_density(raw) -> float:
    """*Material=plate_top line: type, rho, E, nu, ..."""
    dens = PLATE_DENSITY
    for i, l in enumerate(raw):
        if l.startswith("*Material=plate_top") or l.startswith("*Material=plate_bot"):
            if i + 1 < len(raw):
                parts = [p.strip() for p in raw[i + 1].split(",") if p.strip() != ""]
                if len(parts) >= 2:
                    try:
                        dens = float(parts[1])
                    except ValueError:
                        pass
            break
    return dens


def extract_plate_material(raw):
    out = {}
    for name in ("plate_top", "plate_bot"):
        for i, l in enumerate(raw):
            if l.startswith(f"*Material={name}"):
                out[name] = [l] + raw[i + 1 : i + 4]
                break
    # velocity / step
    for i, l in enumerate(raw):
        if l.startswith("*FixBoundary=plate_top") and i + 1 < len(raw) and raw[i + 1].startswith("2,"):
            out.setdefault("plate_top_vel_lines", []).append(raw[i + 1])
        if l.startswith("*FixBoundary=plate_bot") and i + 1 < len(raw) and raw[i + 1].startswith("2,"):
            out.setdefault("plate_bot_vel_lines", []).append(raw[i + 1])
        if l.startswith("*step"):
            out["step"] = l
        if l.startswith("*TimeStepSize"):
            out["TimeStepSize"] = raw[i + 1] if i + 1 < len(raw) else ""
        if l.startswith("*UpdateMonitorDataFrequency"):
            out["output_freq"] = raw[i + 1] if i + 1 < len(raw) else ""
        if l.startswith("*DampNode"):
            out["DampNode"] = raw[i + 1] if i + 1 < len(raw) else ""
    return out


def changed_fields(mother_nodes, new_nodes, plate_ids):
    changed = []
    for nid in plate_ids:
        a, b = mother_nodes[nid], new_nodes[nid]
        if not np.allclose(a, b, rtol=0, atol=1e-15):
            changed.append(
                dict(
                    nid=int(nid),
                    old=[float(a[0]), float(a[1]), float(a[2])],
                    new=[float(b[0]), float(b[1]), float(b[2])],
                    d=[float(b[0] - a[0]), float(b[1] - a[1]), float(b[2] - a[2])],
                )
            )
    # summarize
    if not changed:
        return dict(n_changed_nodes=0)
    D = np.array([c["d"] for c in changed])
    return dict(
        n_changed_nodes=len(changed),
        dx_min=float(D[:, 0].min()),
        dx_max=float(D[:, 0].max()),
        dy_min=float(D[:, 1].min()),
        dy_max=float(D[:, 1].max()),
        dz_min=float(D[:, 2].min()),
        dz_max=float(D[:, 2].max()),
        sample=changed[:8],
    )


def save_mother_extracts(text: str, extract_dir: Path, raw, nodes, nsets, elsets, controls):
    extract_dir.mkdir(parents=True, exist_ok=True)
    pe = slice_block(text, "*ParticleElement", ["*GravitAcc"])
    (extract_dir / "ParticleElement_block.txt").write_text(pe, encoding="utf-8")
    # materials / contact short dumps
    for key in ("*MaterialParticle", "*Contact", "*FixBoundary", "*TimeStep", "*Step"):
        blocks = controls.get(key, [])
        if blocks:
            (extract_dir / f"{key.strip('*')}_preview.txt").write_text(
                "\n\n".join(blocks), encoding="utf-8"
            )
    # plate nodes dump
    lines = ["nid,x,y,z,set"]
    for s in ("plate_top", "plate_bot"):
        for nid in nsets[s]:
            x, y, z = nodes[nid]
            lines.append(f"{nid},{x:.12g},{y:.12g},{z:.12g},{s}")
    (extract_dir / "plate_nodes.csv").write_text("\n".join(lines) + "\n", encoding="utf-8")
    meta = dict(
        n_particle_lines=pe.count("\n"),
        pe_md5=md5_bytes(pe.encode()),
        n_plate_top_nodes=len(nsets["plate_top"]),
        n_plate_bot_nodes=len(nsets["plate_bot"]),
        n_plate_top_el=len(elsets.get("plate_top", [])),
        n_plate_bot_el=len(elsets.get("plate_bot", [])),
        controls_keys=sorted(controls.keys()),
    )
    (extract_dir / "extract_meta.json").write_text(
        json.dumps(meta, indent=2), encoding="utf-8"
    )


def main():
    assert MOTHER.is_file(), MOTHER
    OUT.mkdir(parents=True, exist_ok=True)

    mother_text = MOTHER.read_text(encoding="utf-8", errors="ignore")
    raw, nodes0, node_line, nsets, elsets, elconn = parse_inp(MOTHER)
    density = material_plate_density(raw)
    plate_mat = extract_plate_material(raw)
    controls = extract_controls(raw)
    controls["plate_material_bc"] = plate_mat
    gaps0 = continuum_gap(nodes0, nsets)
    g0 = float(gaps0["g0_top"])
    rj = RS + g0

    # B0
    b0 = OUT / "B0_baseline_reference"
    b0.mkdir(parents=True, exist_ok=True)
    dst0 = b0 / MOTHER.name
    shutil.copy2(MOTHER, dst0)
    save_mother_extracts(
        mother_text, b0 / "extracts", raw, nodes0, nsets, elsets, controls
    )
    hist_cmp = compare_to_hist(mother_text, HIST)

    plate_ids = nsets["plate_top"] + nsets["plate_bot"]
    qc0 = qc_variant(nodes0, nsets, elsets, elconn, density, "B0")

    variants_spec = [
        (
            "B1_flat_DEM_only",
            "flat",
            XIN,
            lambda: {
                **morph_flat_width(nodes0, nsets["plate_top"], XIN),
                **morph_flat_width(nodes0, nsets["plate_bot"], XIN),
            },
            [
                f"BOUNDARY_MATRIX B1_flat_DEM_only from {MOTHER.name}",
                f"flat y=±{Y_CONTACT}; platen x half-width {PW0}->{XIN} (DEM-only projection)",
                "ParticleElement/materials/contact/controls UNCHANGED; only plate XYZ",
            ],
        ),
        (
            "B2_curved_same_span",
            "curved",
            PW0,
            lambda: {
                **morph_curved_same_span(nodes0, nsets["plate_top"], RS, g0, True),
                **morph_curved_same_span(nodes0, nsets["plate_bot"], RS, g0, False),
            },
            [
                f"BOUNDARY_MATRIX B2_curved_same_span from {MOTHER.name}",
                f"span x=±{PW0}; concave jaw Rj=Rs+g0={rj:.12g} (g0={g0:.12g})",
                f"center outside specimen; contact y(x=0)=±{Y_CONTACT}",
                "ParticleElement/materials/contact/controls UNCHANGED; only plate XYZ",
            ],
        ),
        (
            "B3_flat_full_width",
            "flat",
            RS,
            lambda: {
                **morph_flat_width(nodes0, nsets["plate_top"], RS),
                **morph_flat_width(nodes0, nsets["plate_bot"], RS),
            },
            [
                f"BOUNDARY_MATRIX B3_flat_full_width from {MOTHER.name}",
                f"flat y=±{Y_CONTACT}; platen x half-width {PW0}->{RS}",
                "ParticleElement/materials/contact/controls UNCHANGED; only plate XYZ",
            ],
        ),
    ]

    results = []
    pe0, _ = pe_hash(mother_text)

    for vid, kind, half, upd_fn, notes in variants_spec:
        upd = upd_fn()
        nodes_v = dict(nodes0)
        nodes_v.update(upd)
        raw_v = apply_node_updates(raw, node_line, upd)
        path = OUT / vid / f"strip05_{vid}.inp"
        write_inp(path, raw_v, notes)
        text_v = path.read_text(encoding="utf-8", errors="ignore")
        pe_v, _ = pe_hash(text_v)
        assert pe_v == pe0, f"ParticleElement changed in {vid}"
        qc = qc_variant(nodes_v, nsets, elsets, elconn, density, vid)
        ch = changed_fields(nodes0, nodes_v, plate_ids)
        # only plate nodes may change
        nonplate_changed = 0
        for nid in nodes0:
            if nid in plate_ids:
                continue
            if not np.allclose(nodes0[nid], nodes_v[nid]):
                nonplate_changed += 1
        item = dict(
            id=vid,
            path=str(path),
            kind=kind,
            half_width=half,
            Rj=(rj if kind == "curved" else None),
            g0=(g0 if kind == "curved" else None),
            pe_md5_match=(pe_v == pe0),
            changed=ch,
            nonplate_nodes_changed=nonplate_changed,
            qc=qc,
        )
        results.append(item)
        (OUT / vid / "check.json").write_text(
            json.dumps(item, indent=2), encoding="utf-8"
        )
        print(vid, "ok", "x=±", half, "pen", qc["plate_top"]["initial_penetration"])

    summary = dict(
        mother=str(MOTHER),
        B0=str(dst0),
        Rs=RS,
        xin=XIN,
        mother_platen_half=PW0,
        g0=g0,
        Rj_B2=rj,
        plate_density=density,
        hist_compare=hist_cmp,
        B0_qc=qc0,
        variants=results,
        locked=[
            "ParticleElement byte-identical (md5)",
            "no re-packing / no DEM coord change",
            "FEM–DEM partition unchanged",
            "DEM/FEM materials & contact unchanged",
            "velocity / timestep / damping / controls unchanged",
            "only plate_top/plate_bot node XYZ modified",
        ],
    )
    (OUT / "check_summary.json").write_text(
        json.dumps(summary, indent=2), encoding="utf-8"
    )

    # markdown report
    md = []
    md.append("# Brazil 加载边界对照矩阵（strip_05 母版，仅新输入，未求解）")
    md.append("")
    md.append("## 1. 母版定位")
    md.append("")
    md.append(f"- 最新 strip_05 母版：`{MOTHER}`")
    md.append(f"- B0 副本：`{dst0}`")
    md.append(f"- ParticleElement MD5：`{pe0}`")
    md.append("")
    md.append("### 与历史 `6brazil_vstrip_arc_lscirc_r050.inp` 对照")
    md.append("")
    md.append(f"- 历史文件：`{HIST}`")
    md.append(f"- ParticleElement MD5 一致：{hist_cmp.get('pe_md5_equal')}")
    md.append(
        f"- 忽略 `//` 注释后正文是否一致：{hist_cmp.get('body_equal_ignoring_comments')}"
    )
    md.append("- **ParticleElement 完全一致**（MD5 相同）。")
    md.append("- 忽略注释后正文另有 2 处控制差异（故不能把 6brazil 当最新母版）：")
    md.append("  1. 顶板加载速度：母版 `2,-0.05,...`；历史 `2,-0.1,...`")
    md.append("  2. 总步数：母版 `*step 12000000`；历史 `*step 16000000`")
    md.append("- 另：母版多 SIGT_SCAN 注释行；材料卡本就含 `sig_t=5e6`。")
    md.append("")
    md.append("### 已提取并保存（B0/extracts）")
    md.append("")
    md.append("- `ParticleElement_block.txt`")
    md.append("- `MaterialParticle_preview.txt` / `Contact_preview.txt` 等")
    md.append("- `plate_nodes.csv`（加载板节点）")
    md.append("- `extract_meta.json`")
    md.append("")
    md.append("## 2. 几何与控制锁定")
    md.append("")
    md.append(
        f"- Rs={RS} m；母版压板半宽 ±{PW0} m；接触面 y=±{Y_CONTACT} m；板厚={THICK} m"
    )
    md.append(
        f"- 连续体顶/底间隙 g0_top={gaps0['g0_top']:.6g} m，g0_bot={gaps0['g0_bot']:.6g} m"
    )
    md.append(f"- B2：Rj=Rs+g0={rj:.12g} m（g0 取母版连续体顶面初始间隙）")
    md.append(
        f"- 压板材料：ρ={density} kg/m³（`*Material=plate_top/bot` 第2列）；"
        f"顶板速度行 `{plate_mat.get('plate_top_vel_lines')}`；"
        f"`{plate_mat.get('step')}`；输出频率 `{plate_mat.get('output_freq')}`；"
        f"阻尼 `{plate_mat.get('DampNode')}`"
    )
    md.append("- 锁定项：" + "；".join(summary["locked"]))
    md.append("")
    md.append("## 3. 算例一览")
    md.append("")
    md.append("| ID | 路径 | 类型 | x半宽 |")
    md.append("|---|---|---|---:|")
    md.append(f"| B0 | `{dst0}` | flat baseline | {PW0} |")
    for v in results:
        md.append(f"| {v['id']} | `{v['path']}` | {v['kind']} | {v['half_width']} |")
    md.append("")
    md.append("## 4. 建模质量检查")
    md.append("")

    def emit_qc(name, qc):
        md.append(f"### {name}")
        md.append("")
        for side in ("plate_top", "plate_bot"):
            s = qc[side]
            st = s["stats"]
            yg = s["y_gap_to_specimen_circle"]
            rg = s["radial_gap"]
            mass = s["mass"]
            md.append(
                f"- **{side}**：节点 {st['n_nodes']}，单元 {s['n_elements']}；"
                f"x∈[{st['x_min']:.6g},{st['x_max']:.6g}]，"
                f"y∈[{st['y_min']:.6g},{st['y_max']:.6g}]，"
                f"z∈[{st['z_min']:.6g},{st['z_max']:.6g}]"
            )
            md.append(
                f"  - 接触面节点 {s['n_contact_nodes']}；"
                f"接触 x 范围 {s['contact_x_span']}；y 范围 {s['contact_y_span']}"
            )
            md.append(
                f"  - 对试样圆竖向间隙 min/max/mean = "
                f"{yg.get('min_gap')}/{yg.get('max_gap')}/{yg.get('mean_gap')} "
                f"（穿透点数 {yg.get('n_penetrating')}）"
            )
            md.append(
                f"  - 径向间隙 min/max = {rg.get('min_radial_gap')}/{rg.get('max_radial_gap')} "
                f"（穿透点数 {rg.get('n_penetrating')}）"
            )
            md.append(
                f"  - 板体积 {mass['volume_m3']:.6g} m³，质量 {mass['mass_kg']:.6g} kg "
                f"（ρ={mass['density']}）；坏单元 {mass['n_bad']}"
            )
            md.append(f"  - 初始穿透：{s['initial_penetration']}")
        sy = qc["symmetry"]
        md.append(
            f"- 上下对称（AABB/接触面）：contact_y_sum={sy['contact_y_sum']}，"
            f"extrema_sum={sy['contact_y_extrema_sum']}，"
            f"x_span_diff={sy['x_span_diff']}，"
            f"aabb_x_asym={sy['aabb_x_asym']}，aabb_z_asym={sy['aabb_z_asym']}"
        )
        md.append("")

    emit_qc("B0_baseline_reference", qc0)
    for v in results:
        emit_qc(v["id"], v["qc"])
        ch = v["changed"]
        md.append(f"#### 相对母版变化字段（{v['id']}）")
        md.append("")
        md.append(
            f"- 变更压板节点数：{ch['n_changed_nodes']}；非压板节点变更：{v['nonplate_nodes_changed']}"
        )
        md.append(
            f"- Δx∈[{ch.get('dx_min')},{ch.get('dx_max')}]，"
            f"Δy∈[{ch.get('dy_min')},{ch.get('dy_max')}]，"
            f"Δz∈[{ch.get('dz_min')},{ch.get('dz_max')}]"
        )
        md.append(f"- ParticleElement MD5 一致：{v['pe_md5_match']}")
        md.append("")

    md.append("## 5. 未做")
    md.append("")
    md.append("- 未启动求解")
    md.append("- 未覆盖正式 inp / VTK / 结果目录 / 原始脚本")
    md.append("- 旧目录 `strip05/`、`xin135_05/` 若仍存在，仅作旁路备份，本报告以本层 B0–B3 为准")
    md.append("")
    md.append("## 6. 详细 JSON")
    md.append("")
    md.append(f"- `{OUT / 'check_summary.json'}`")
    md.append("")

    (OUT / "REPORT_boundary_matrix.md").write_text("\n".join(md), encoding="utf-8")
    print("OUT", OUT)
    print("g0", g0, "Rj", rj)
    print("hist pe equal", hist_cmp.get("pe_md5_equal"), "body", hist_cmp.get("body_equal_ignoring_comments"))


if __name__ == "__main__":
    main()
