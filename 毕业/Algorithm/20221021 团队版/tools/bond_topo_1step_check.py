# -*- coding: utf-8 -*-
"""1-step type1 smoke to hash DEM bond endpoint pairs. Does not alter production inps."""
from __future__ import annotations

import hashlib
import shutil
import subprocess
import time
from pathlib import Path

ROOT = Path(r"D:\WK\毕业\Algorithm\20221021 团队版")
SCAN = ROOT / "scans" / "sigt_scan_from12"
WORKDIR = SCAN / "_topo_1step_workdir"
EXE = ROOT / "2026-10-02-FemDem-三维FEM-DEM" / "FemDem.exe"
# only need two extremes + mid if time; user asked all 5 ideally
MPAS = [5, 10, 15, 20, 25]


def make_smoke(src: Path, dst: Path) -> None:
    lines = src.read_text(encoding="utf-8").splitlines()
    out = []
    i = 0
    while i < len(lines):
        L = lines[i]
        if L.startswith("*CalulationType"):
            out.append(L)
            out.append("1")
            i += 2
            continue
        if L.startswith("*step"):
            out.append("*step 1")
            i += 1
            continue
        # reduce I/O
        if L.startswith("*OutResultFileFrequency"):
            out.append(L)
            out.append("1")
            i += 2
            continue
        if L.startswith("*OutContinuumStresFileFrequency"):
            out.append(L)
            out.append("1")
            i += 2
            continue
        out.append(L)
        i += 1
    dst.write_text("\n".join(out) + "\n", encoding="utf-8", newline="\n")


def find_bond_vtk(out_dir: Path) -> Path | None:
    cands = sorted(out_dir.glob("*-dem-bonds-*.vtk"))
    return cands[-1] if cands else None


def bond_pair_hash(vtk: Path) -> tuple[int, str]:
    """Hash sorted undirected endpoint index pairs.

    VTK POINTS are bond endpoints (2 per bond) in order; particle IDs are not
    stored. We hash (p2i,p2i+1) geometric endpoint index pairs after sorting
    each pair, plus midpoint coords quantized — equivalent connectivity given
    identical particle order in ParticleElement.
    Better: match endpoints to particle list by coordinates.
    """
    text = vtk.read_text(encoding="utf-8", errors="ignore").splitlines()
    i = 0
    while not text[i].startswith("POINTS"):
        i += 1
    n = int(text[i].split()[1])
    i += 1
    pts = []
    for k in range(n):
        a = text[i].split()
        pts.append((float(a[0]), float(a[1]), float(a[2]) if len(a) > 2 else 0.0))
        i += 1
    nb = n // 2
    # undirected geometric pairs with quantized coords
    pairs = []
    for b in range(nb):
        a = pts[2 * b]
        c = pts[2 * b + 1]
        qa = tuple(round(x, 9) for x in a)
        qc = tuple(round(x, 9) for x in c)
        pairs.append(tuple(sorted([qa, qc])))
    pairs.sort()
    h = hashlib.sha256(repr(pairs).encode("ascii")).hexdigest()[:24]
    return nb, h


def run_one(mpa: int) -> dict:
    src = next((SCAN / f"sigt_{mpa:02d}MPa").glob("*.inp"))
    tag = f"topo_sigt_{mpa:02d}"
    smoke = WORKDIR / f"{tag}.inp"
    make_smoke(src, smoke)
    log = WORKDIR / f"{tag}.log"
    err = WORKDIR / f"{tag}.err"
    # FemDem writes out-<stem>
    t0 = time.time()
    proc = subprocess.run(
        [str(EXE), smoke.name],
        cwd=str(WORKDIR),
        stdout=open(log, "w", encoding="utf-8", errors="ignore"),
        stderr=open(err, "w", encoding="utf-8", errors="ignore"),
        timeout=3600,
    )
    dt = time.time() - t0
    out_dir = WORKDIR / f"out-{tag}"
    # also sometimes out without rename
    if not out_dir.is_dir():
        # search
        cands = list(WORKDIR.glob(f"out-*{tag}*")) + list(WORKDIR.glob("out-*"))
        out_dir = cands[0] if cands else out_dir
    vtk = find_bond_vtk(out_dir) if out_dir.is_dir() else None
    # parse console for bond count
    n_bonds_log = None
    for path in [log, err]:
        if path.is_file():
            t = path.read_text(encoding="utf-8", errors="ignore")
            m = re_search_bonds(t)
            if m is not None:
                n_bonds_log = m
    result = {
        "mpa": mpa,
        "rc": proc.returncode,
        "dt": dt,
        "out_dir": str(out_dir) if out_dir.is_dir() else None,
        "vtk": str(vtk) if vtk else None,
        "n_bonds_log": n_bonds_log,
    }
    if vtk:
        nb, h = bond_pair_hash(vtk)
        result["n_bonds_vtk"] = nb
        result["pair_hash"] = h
    return result


def re_search_bonds(t: str):
    import re

    # Chinese or english patterns
    for pat in [
        r"粘结\s*(\d+)",
        r"bonds?\s*[:=]\s*(\d+)",
        r"n_bonds\s*[:=]\s*(\d+)",
        r"粘结\s*[:=]?\s*(\d+)",
    ]:
        m = re.search(pat, t, re.I)
        if m:
            return int(m.group(1))
    # gpu_dem3 line
    m = re.search(r"粘结\s+(\d+)", t)
    if m:
        return int(m.group(1))
    m = re.search(r"显式颗粒\s+(\d+).*?粘结\s+(\d+)", t)
    if m:
        return int(m.group(2))
    return None


def main():
    if WORKDIR.exists():
        shutil.rmtree(WORKDIR, ignore_errors=True)
    WORKDIR.mkdir(parents=True)
    # copy dlls? FemDem usually needs cwd with dlls
    # run from EXE directory instead, with inp path absolute
    global_results = []
    exe_dir = EXE.parent
    for mpa in MPAS:
        src = next((SCAN / f"sigt_{mpa:02d}MPa").glob("*.inp"))
        tag = f"topo_sigt_{mpa:02d}"
        smoke = WORKDIR / f"{tag}.inp"
        make_smoke(src, smoke)
        # place smoke into exe_dir under unique name to get local dlls
        run_inp = exe_dir / f"_scan_{tag}.inp"
        shutil.copy2(smoke, run_inp)
        log = WORKDIR / f"{tag}.log"
        err = WORKDIR / f"{tag}.err"
        print(f"running 1-step type1 {tag} ...", flush=True)
        t0 = time.time()
        with open(log, "w", encoding="utf-8", errors="ignore") as fo, open(
            err, "w", encoding="utf-8", errors="ignore"
        ) as fe:
            proc = subprocess.run(
                [str(EXE), run_inp.name],
                cwd=str(exe_dir),
                stdout=fo,
                stderr=fe,
                timeout=7200,
            )
        dt = time.time() - t0
        out_dir = exe_dir / f"out-{run_inp.stem}"
        vtk = find_bond_vtk(out_dir) if out_dir.is_dir() else None
        log_txt = log.read_text(encoding="utf-8", errors="ignore")
        if err.is_file():
            log_txt += "\n" + err.read_text(encoding="utf-8", errors="ignore")
        # also console in out
        cons = list(out_dir.glob("zConsolePrint*")) if out_dir.is_dir() else []
        for c in cons:
            log_txt += "\n" + c.read_text(encoding="utf-8", errors="ignore")
        n_log = re_search_bonds(log_txt)
        rec = {"mpa": mpa, "rc": proc.returncode, "dt": dt, "n_bonds_log": n_log}
        if vtk:
            nb, h = bond_pair_hash(vtk)
            rec["n_bonds_vtk"] = nb
            rec["pair_hash"] = h
            rec["vtk"] = str(vtk)
        else:
            rec["vtk"] = None
            # list out dir
            rec["out_listing"] = (
                [p.name for p in out_dir.iterdir()][:20] if out_dir.is_dir() else []
            )
        global_results.append(rec)
        print(rec, flush=True)
        # cleanup run inp; keep out for hash
        try:
            run_inp.unlink()
        except OSError:
            pass

    print("\n==== TOPOLOGY SUMMARY ====")
    hashes = [r.get("pair_hash") for r in global_results]
    counts = [r.get("n_bonds_vtk") or r.get("n_bonds_log") for r in global_results]
    print("n_bonds:", counts)
    print("pair_hash:", hashes)
    same_h = len(set(h for h in hashes if h)) == 1 and all(hashes)
    same_n = len(set(counts)) == 1 and all(c is not None for c in counts)
    print(f"identical_bond_count={same_n} identical_pair_hash={same_h}")
    rep = SCAN / "BOND_TOPOLOGY_1STEP_REPORT.txt"
    lines = ["mpa,rc,dt_s,n_bonds_log,n_bonds_vtk,pair_hash"]
    for r in global_results:
        lines.append(
            f"{r['mpa']},{r['rc']},{r['dt']:.1f},{r.get('n_bonds_log')},"
            f"{r.get('n_bonds_vtk')},{r.get('pair_hash')}"
        )
    lines.append(f"identical_bond_count={same_n}")
    lines.append(f"identical_pair_hash={same_h}")
    lines.append(
        "note: 1-step used CalulationType=1 smoke copies only; production inps untouched"
    )
    rep.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("wrote", rep)
    if not (same_n and same_h):
        raise SystemExit(2)


if __name__ == "__main__":
    main()
