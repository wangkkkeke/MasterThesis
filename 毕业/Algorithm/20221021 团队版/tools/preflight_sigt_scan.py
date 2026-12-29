# -*- coding: utf-8 -*-
"""Preflight for sig_t scan: audit run-dir inps + optional 1-step bond topology.

Bond topology: FemDem builds bonds at init from particle geometry/contact.
sig_t does not enter neighbor search. To prove ID-level consistency we must
run 1-step inits and hash bond endpoint pairs from VTK (or BD file).
"""
from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
SCAN = ROOT / "scans" / "sigt_scan_from12"
SIGT_COL = 11
TAUS_COL = 13
EXPECTED = {
    5: "5e6",
    10: "1e7",
    15: "1.5e7",
    20: "2e7",
    25: "2.5e7",
}


def mp_cols(text: str) -> list[str]:
    lines = text.splitlines()
    for i, L in enumerate(lines):
        if L.startswith("*MaterialParticle"):
            raw = lines[i + 1].rstrip(",")
            cols = raw.split(",")
            if len(cols) != 40:
                raise SystemExit(f"bad MP ncols {len(cols)}")
            return cols
    raise SystemExit("no MaterialParticle")


def audit_inp(p: Path, mpa: int) -> list[str]:
    errs = []
    text = p.read_text(encoding="utf-8")
    lines = text.splitlines()
    # step
    steps = [L for L in lines if L.startswith("*step")]
    if not steps or steps[-1].strip() != "*step 12000000":
        errs.append(f"step want '*step 12000000' got {steps[-1] if steps else None}")
    # vy
    vy_ok = False
    for i, L in enumerate(lines):
        if L.startswith("*FixBoundary=plate_top") and i + 1 < len(lines):
            if lines[i + 1].startswith("2,-0.05,"):
                vy_ok = True
    if not vy_ok:
        errs.append("vy not 2,-0.05")
    # dt
    dt_ok = False
    for i, L in enumerate(lines):
        if L.startswith("*TimeStepSize") and i + 1 < len(lines):
            if "1.20e-08" in lines[i + 1] or "1.2e-08" in lines[i + 1]:
                dt_ok = True
    if not dt_ok:
        errs.append("dt missing 1.20e-08")
    cols = mp_cols(text)
    want = EXPECTED[mpa]
    if cols[SIGT_COL] != want:
        errs.append(f"sig_t want {want} got {cols[SIGT_COL]}")
    if cols[TAUS_COL] != "5e6":
        errs.append(f"tau_s want 5e6 got {cols[TAUS_COL]}")
    # forbid wrong names
    if "10M" in p.name and mpa != 10:
        errs.append("suspicious filename vs mpa")
    return errs


def particle_coord_hash(text: str) -> str:
    lines = text.splitlines()
    buf = []
    in_pe = False
    for L in lines:
        if L.startswith("*ParticleElement"):
            in_pe = True
            continue
        if in_pe:
            if L.startswith("*"):
                break
            # x,y,z,r,matid only — strip trailing placeholders
            parts = L.rstrip(",").split(",")
            if len(parts) >= 5:
                buf.append(",".join(parts[:5]))
    h = hashlib.sha256("\n".join(buf).encode("utf-8")).hexdigest()
    return f"{len(buf)}:{h[:24]}"


def main():
    print("=" * 64)
    print("PREFLIGHT-2: run-directory inp audit")
    print("=" * 64)
    ok = True
    hashes = {}
    for mpa in [5, 10, 15, 20, 25]:
        d = SCAN / f"sigt_{mpa:02d}MPa"
        inps = list(d.glob("*.inp"))
        if len(inps) != 1:
            print(f"FAIL {d.name}: expected 1 inp, got {inps}")
            ok = False
            continue
        p = inps[0]
        errs = audit_inp(p, mpa)
        text = p.read_text(encoding="utf-8")
        ph = particle_coord_hash(text)
        hashes[mpa] = ph
        cols = mp_cols(text)
        status = "PASS" if not errs else "FAIL"
        if errs:
            ok = False
        print(
            f"[{status}] {p.relative_to(SCAN)}  sig_t={cols[SIGT_COL]} tau_s={cols[TAUS_COL]}  "
            f"particles={ph.split(':')[0]}"
        )
        for e in errs:
            print(f"         ERR: {e}")

    print("\nParticle coordinate hashes (must be identical):")
    uniq = set(hashes.values())
    for mpa, h in hashes.items():
        print(f"  {mpa:02d}MPa  {h}")
    if len(uniq) != 1:
        print("FAIL: particle coordinates differ across cases")
        ok = False
    else:
        print("PASS: all 5 cases share identical particle x,y,z,r,matid list")

    print("\n" + "=" * 64)
    print("PREFLIGHT-1: bond topology consistency")
    print("=" * 64)
    print(
        "LIMIT (static): inp has no explicit bond table; bonds are created at DEM init\n"
        "from particle positions/contacts. sig_t is strength only and is not an input\n"
        "to neighbor/bond formation. Static proof below = identical ParticleElement\n"
        "geometry (+ identical mesh/BC). ID-level bond-pair hash requires 1-step runs."
    )
    print(f"Static geometry identity: {'PASS' if len(uniq)==1 else 'FAIL'}")

    out = SCAN / "PREFLIGHT_REPORT.txt"
    lines = [
        f"audit_inp_pass={ok}",
        f"particle_hash_unique={len(uniq)==1}",
        f"particle_hash={next(iter(uniq)) if uniq else None}",
        "bond_topology_static=geometry_identical_implies_same_init_neighbors",
        "bond_topology_id_hash=PENDING_1STEP",
        "",
    ]
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"\nwrote {out}")
    if not ok:
        print("\nSTOP: inp audit failed — do not start batch.")
        sys.exit(2)
    print("\nINP AUDIT PASS")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
