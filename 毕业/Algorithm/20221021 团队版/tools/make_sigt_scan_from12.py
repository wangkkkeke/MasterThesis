# -*- coding: utf-8 -*-
"""Generate DEM sig_t scan cases from verified case 12. Does NOT run FemDem.

Evidence for field index:
  FemDem_关键词输入格式.md §2.1 MaterialParticle DEM symbol row:
    col11 = sig_t (粘结抗拉强度 Pa)
    col12 = cfl
    col13 = tau_s (粘结抗剪 Pa; keep unchanged)
"""
from __future__ import annotations

import hashlib
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BASE_INP = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "12brazil_vstrip_arc_lscirc_r050.inp"
OUT_ROOT = ROOT / "scans" / "sigt_scan_from12"
DOC = ROOT / "FemDem_关键词输入格式.md"

# MPa -> Pa string written into MaterialParticle
SIGT_MPA = [5, 10, 15, 20, 25]
SIGT_COL = 11  # 0-based
TAUS_COL = 13


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    h.update(p.read_bytes())
    return h.hexdigest()[:16]


def parse_mp_line(line: str) -> list[str]:
    raw = line.rstrip("\n")
    trail_comma = raw.endswith(",")
    body = raw[:-1] if trail_comma else raw
    cols = body.split(",")
    if len(cols) != 40:
        raise SystemExit(f"MaterialParticle expected 40 cols, got {len(cols)}")
    return cols, trail_comma


def set_sigt(cols: list[str], sigt_pa: float) -> list[str]:
    out = list(cols)
    # FemDem-style literals; keep tau_s formatting untouched elsewhere
    table = {
        5e6: "5e6",
        10e6: "1e7",
        15e6: "1.5e7",
        20e6: "2e7",
        25e6: "2.5e7",
    }
    key = float(sigt_pa)
    if key not in table:
        raise SystemExit(f"unsupported sig_t {sigt_pa}")
    out[SIGT_COL] = table[key]
    return out


def verify_baseline(text: str) -> None:
    lines = text.splitlines()
    # vy
    ok_vy = False
    for i, L in enumerate(lines):
        if L.startswith("*FixBoundary=plate_top") and i + 1 < len(lines):
            if lines[i + 1].startswith("2,-0.05,"):
                ok_vy = True
    if not ok_vy:
        raise SystemExit("baseline vy is not 2,-0.05,... — abort")
    # dt contains 1.20e-08
    dt_ok = False
    for i, L in enumerate(lines):
        if L.startswith("*TimeStepSize") and i + 1 < len(lines):
            if "1.20e-08" in lines[i + 1] or "1.2e-08" in lines[i + 1]:
                dt_ok = True
    if not dt_ok:
        raise SystemExit("baseline TimeStepSize missing 1.20e-08 — abort")
    # MaterialParticle
    for i, L in enumerate(lines):
        if L.startswith("*MaterialParticle"):
            cols, _ = parse_mp_line(lines[i + 1])
            if cols[SIGT_COL] not in ("5e6", "5.0e6", "5000000"):
                raise SystemExit(f"unexpected baseline sig_t={cols[SIGT_COL]}")
            if cols[TAUS_COL] not in ("5e6", "5.0e6", "5000000"):
                raise SystemExit(f"unexpected baseline tau_s={cols[TAUS_COL]}")
            return
    raise SystemExit("no *MaterialParticle")


def patch_inp(text: str, sigt_mpa: int, case_tag: str) -> str:
    lines = text.splitlines()
    # header comments: add scan note after first comment block lines
    insert_at = 0
    for i, L in enumerate(lines[:20]):
        if L.startswith("//"):
            insert_at = i + 1
        else:
            break
    note = (
        f"// SIGT_SCAN from 12brazil: only MaterialParticle col[{SIGT_COL}] "
        f"sig_t={sigt_mpa}e6 Pa; tau_s UNCHANGED; tag={case_tag}"
    )
    lines.insert(insert_at, note)

    for i, L in enumerate(lines):
        if L.startswith("*MaterialParticle"):
            cols, trail = parse_mp_line(lines[i + 1])
            taus_before = cols[TAUS_COL]
            cols = set_sigt(cols, float(sigt_mpa) * 1e6)
            if cols[TAUS_COL] != taus_before:
                raise SystemExit("tau_s mutated — abort")
            # verify only sig_t changed vs original parse of same line structure
            new = ",".join(cols) + ("," if trail else "")
            lines[i + 1] = new
            break
    else:
        raise SystemExit("MaterialParticle not found")
    return "\n".join(lines) + "\n"


def count_particles(text: str) -> int:
    n = 0
    in_pe = False
    for L in text.splitlines():
        if L.startswith("*ParticleElement"):
            in_pe = True
            continue
        if in_pe:
            if L.startswith("*"):
                break
            if L.strip() and not L.strip().startswith("//"):
                n += 1
    return n


def material_blocks(text: str) -> list[str]:
    names = []
    for L in text.splitlines():
        if L.startswith("*Material="):
            names.append(L)
        if L.startswith("*MaterialParticle"):
            names.append(L)
    return names


def bc_fingerprint(text: str) -> dict:
    lines = text.splitlines()
    out = {}
    for i, L in enumerate(lines):
        if L.startswith("*FixBoundary=plate_top") and lines[i + 1].startswith("2,"):
            out["vy"] = lines[i + 1]
        if L.startswith("*TimeStepSize"):
            out["dt"] = lines[i + 1]
        if L.startswith("*step"):
            out["step"] = L
        if L.startswith("*CalulationType"):
            out["ctype"] = lines[i + 1]
        if L.startswith("*MaxCellNum"):
            out["MaxCell"] = lines[i + 1]
    return out


def mp_cols(text: str) -> list[str]:
    lines = text.splitlines()
    for i, L in enumerate(lines):
        if L.startswith("*MaterialParticle"):
            cols, _ = parse_mp_line(lines[i + 1])
            return cols
    raise SystemExit("no MP")


def main():
    if not BASE_INP.is_file():
        raise SystemExit(f"missing baseline {BASE_INP}")
    if not DOC.is_file():
        raise SystemExit(f"missing field evidence doc {DOC}")

    base_text = BASE_INP.read_text(encoding="utf-8")
    verify_baseline(base_text)
    base_hash = sha256(BASE_INP)

    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    # version record
    ver = OUT_ROOT / "VERSION.txt"
    ver.write_text(
        "\n".join(
            [
                "sig_t scan prepared from case 12",
                f"baseline: {BASE_INP}",
                f"baseline_sha256_16: {base_hash}",
                f"field_evidence: {DOC.name} §2.1 MaterialParticle",
                f"sig_t column (0-based): {SIGT_COL}",
                f"tau_s column (0-based): {TAUS_COL}  (NOT modified)",
                "units: Pa (5 MPa -> 5e6)",
                "BC: vy=-0.05, dt includes 1.20e-08 (from baseline 12)",
                "status: files generated; FemDem NOT started",
                "",
            ]
        ),
        encoding="utf-8",
    )

    # keep untouched copy of baseline
    ref_dir = OUT_ROOT / "00_baseline_12_readonly"
    ref_dir.mkdir(exist_ok=True)
    ref_inp = ref_dir / BASE_INP.name
    if not ref_inp.exists():
        ref_inp.write_bytes(BASE_INP.read_bytes())

    base_cols = mp_cols(base_text)
    base_npart = count_particles(base_text)
    base_mats = material_blocks(base_text)
    base_bc = bc_fingerprint(base_text)

    report_lines = []
    report_lines.append("## Field evidence")
    report_lines.append(
        f"- Doc: `{DOC.name}` §2.1: col11=sig_t(Pa), col12=cfl, col13=tau_s(Pa)"
    )
    report_lines.append(
        f"- Baseline MP col11={base_cols[SIGT_COL]} col13={base_cols[TAUS_COL]}"
    )
    report_lines.append(
        f"- Baseline BC: vy={base_bc.get('vy')} step={base_bc.get('step')}"
    )
    report_lines.append(f"- Baseline dt contains 1.20e-08: yes")
    report_lines.append(f"- Particles={base_npart} Material headers={len(base_mats)}")
    report_lines.append("")
    report_lines.append("## Parameter table")
    report_lines.append(
        "case | dir | sig_t_Pa | tau_s_Pa | kn | vy | dt_has_1.2e-8 | n_particle | sha16"
    )
    report_lines.append("---|---|---|---|---|---|---|---|---")

    audit_ok = True
    paths = []
    for mpa in SIGT_MPA:
        tag = f"sigt_{mpa:02d}MPa"
        d = OUT_ROOT / tag
        d.mkdir(exist_ok=True)
        name = f"12brazil_vstrip_arc_lscirc_r050_{tag}.inp"
        outp = d / name
        new_text = patch_inp(base_text, mpa, tag)
        outp.write_text(new_text, encoding="utf-8", newline="\n")
        paths.append(outp)

        cols = mp_cols(new_text)
        npart = count_particles(new_text)
        mats = material_blocks(new_text)
        bc = bc_fingerprint(new_text)
        # diffs vs baseline columns
        changed = [i for i, (a, b) in enumerate(zip(base_cols, cols)) if a != b]
        # allowed: only SIGT_COL (or none when mpa==5 keeps baseline 5e6)
        if changed not in ([], [SIGT_COL]):
            audit_ok = False
            report_lines.append(f"AUDIT_FAIL {tag}: MP cols changed {changed}")
        if mpa != 5 and changed != [SIGT_COL]:
            audit_ok = False
            report_lines.append(f"AUDIT_FAIL {tag}: expected only col{SIGT_COL} change, got {changed}")
        if mpa == 5 and cols[SIGT_COL] != base_cols[SIGT_COL]:
            audit_ok = False
            report_lines.append(f"AUDIT_FAIL {tag}: 5MPa must keep baseline sig_t")
        if cols[TAUS_COL] != base_cols[TAUS_COL]:
            audit_ok = False
            report_lines.append(f"AUDIT_FAIL {tag}: tau_s changed")
        if npart != base_npart or mats != base_mats:
            audit_ok = False
            report_lines.append(f"AUDIT_FAIL {tag}: particles/materials mismatch")
        for k in ("vy", "dt", "step", "ctype", "MaxCell"):
            if bc.get(k) != base_bc.get(k):
                audit_ok = False
                report_lines.append(f"AUDIT_FAIL {tag}: {k} mismatch")
        # full text diff ignoring scan comment line and MP sig_t
        base_lines = base_text.splitlines()
        new_lines = new_text.splitlines()
        # strip the inserted scan comment for comparison
        new_lines_cmp = [L for L in new_lines if not L.startswith("// SIGT_SCAN")]
        # normalize MP line sig_t back for structural compare
        def norm_mp(lines):
            out = list(lines)
            for i, L in enumerate(out):
                if L.startswith("*MaterialParticle"):
                    c, trail = parse_mp_line(out[i + 1])
                    c[SIGT_COL] = "SIGT"
                    out[i + 1] = ",".join(c) + ("," if trail else "")
            return out

        if norm_mp(base_lines) != norm_mp(new_lines_cmp):
            # find first diff
            nb, nn = norm_mp(base_lines), norm_mp(new_lines_cmp)
            for i, (a, b) in enumerate(zip(nb, nn)):
                if a != b:
                    audit_ok = False
                    report_lines.append(f"AUDIT_FAIL {tag}: extra diff at line {i+1}")
                    report_lines.append(f"  base: {a[:120]}")
                    report_lines.append(f"  new : {b[:120]}")
                    break
            if len(nb) != len(nn):
                audit_ok = False
                report_lines.append(
                    f"AUDIT_FAIL {tag}: line count {len(nb)} vs {len(nn)}"
                )

        dt_ok = "1.20e-08" in bc.get("dt", "") or "1.2e-08" in bc.get("dt", "")
        report_lines.append(
            f"{tag} | {d.name} | {cols[SIGT_COL]} | {cols[TAUS_COL]} | {cols[5]} | "
            f"{bc.get('vy')} | {dt_ok} | {npart} | {sha256(outp)}"
        )

        # write tiny per-case note
        (d / "CASE.txt").write_text(
            f"tag={tag}\nsig_t={mpa} MPa = {cols[SIGT_COL]} Pa\n"
            f"tau_s={cols[TAUS_COL]} (unchanged)\n"
            f"inp={name}\nbaseline={BASE_INP.name} sha16={base_hash}\n"
            f"FemDem_NOT_started\n",
            encoding="utf-8",
        )

    report_lines.append("")
    report_lines.append("## Diff summary (unified)")
    report_lines.append(
        "Relative to baseline 12, each case differs only by: "
        "(1) one // SIGT_SCAN comment line; "
        f"(2) MaterialParticle column[{SIGT_COL}] sig_t value; "
        "(3) output filename."
    )
    report_lines.append(f"AUDIT_PASS={audit_ok}")
    report_lines.append("FemDem batch: NOT started (await review).")

    report_path = OUT_ROOT / "AUDIT_REPORT.txt"
    report_path.write_text("\n".join(report_lines) + "\n", encoding="utf-8")
    print("\n".join(report_lines))
    print(f"\nwritten {OUT_ROOT}")
    if not audit_ok:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
