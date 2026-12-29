# -*- coding: utf-8 -*-
"""
第三阶段补充：全盘 FemDem 各版本 DLL 版本矩阵（只读）。

目的：
  P0 - 用 PE TimeDateStamp / CodeView GUID+Age / SHA256 建立可验证的版本对应关系。
  P2 - 检查是否存在 Debug 或诊断构建：比较各版本 VTK 写场格式串、
       是否含 angular/omega/rotat/torque/shear/tangential 等诊断字段名。

严格只读，不修改任何既有文件，不启动求解器。
"""
from __future__ import annotations

import hashlib
import json
import pathlib
import re
import struct
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
TEAM = HERE.parents[3]
MTH = pathlib.Path("D:/WK/毕业/MasterThesis/02_MultiFracS")

VERSION_DIRS = [
    TEAM,
    TEAM / "2026-09-18" if (TEAM / "2026-09-18").exists() else TEAM / "团队版-2026-09-18/团队版-2026-09-18",
    TEAM / "2026-10-02-FemDem-三维FEM-DEM",
    TEAM / "团队版-2026-10-13",
    TEAM / "团队版-2026-10-22",
    TEAM / "2026-10-30-FemDem-三维FEM-DEM",
    TEAM / "2026-11-02-FemDem-团队版",
    MTH / "User_solver/bin/Release",
    MTH / "备份dll",
]
ASCII = re.compile(rb"[ -~]{5,}")
DIAG_KEYS = ("angular", "omega", "rotat", "inertia", "torque", "spin", "rolling",
             "shear_force", "tangential_force", "tangential_displacement",
             "bond_force", "rotational_energy", "gyro")
VTK_KEYS = ("SCALARS", "VECTORS", "LOOKUP_TABLE")


def _u16(b, o): return struct.unpack_from("<H", b, o)[0]
def _u32(b, o): return struct.unpack_from("<I", b, o)[0]


def pe_fingerprint(p: pathlib.Path) -> dict:
    d = {"path": str(p), "size": p.stat().st_size,
         "sha256": hashlib.sha256(p.read_bytes()).hexdigest(),
         "mtime_local": datetime.fromtimestamp(p.stat().st_mtime).isoformat(timespec="seconds")}
    b = p.read_bytes()
    try:
        e = _u32(b, 0x3C)
        d["TimeDateStamp_utc"] = datetime.fromtimestamp(_u32(b, e + 8), timezone.utc).isoformat()
        opt = e + 24
        magic = _u16(b, opt)
        dd = opt + (96 if magic == 0x10B else 112)
        nsec = _u16(b, e + 6)
        sec_base = opt + _u16(b, e + 20)
        secs = []
        for i in range(nsec):
            o = sec_base + 40 * i
            secs.append((_u32(b, o + 12), _u32(b, o + 16), _u32(b, o + 20)))
        def rva2off(rva):
            for va, rs, ptr in secs:
                if va <= rva < va + max(rs, 0):
                    return ptr + (rva - va)
            return None
        drva, dsize = _u32(b, dd + 48), _u32(b, dd + 52)
        doff = rva2off(drva) if drva else None
        if doff is not None:
            for i in range(dsize // 28):
                o = doff + 28 * i
                if _u32(b, o + 12) == 2:
                    ptr = _u32(b, o + 24)
                    if b[ptr:ptr + 4] == b"RSDS":
                        g = b[ptr + 4:ptr + 20]
                        d["GUID"] = "%08X-%04X-%04X-%s-%s" % (
                            *struct.unpack_from("<IHH", g), g[8:10].hex().upper(), g[10:16].hex().upper())
                        d["Age"] = _u32(b, ptr + 20)
                        d["PDB_path"] = b[ptr + 24:ptr + _u32(b, o + 16)].split(b"\0")[0].decode("utf-8", "replace")
    except Exception as ex:
        d["pe_error"] = f"{type(ex).__name__}: {ex}"
    ss = [m.decode("ascii", "ignore") for m in ASCII.findall(b)]
    d["n_strings"] = len(ss)
    d["vtk_writes"] = sorted({s for s in ss if s.startswith(VTK_KEYS)})
    d["pdb_paths"] = sorted({s for s in ss if ".pdb" in s.lower()})
    d["diag_strings"] = sorted({s for s in ss
                                if any(k in s.lower() for k in DIAG_KEYS) and len(s) < 120})
    d["is_debug_build"] = any(k in " ".join(ss).lower() for k in
                              ("debug build", "/debug", "debug\\", "msvcrtd", "_d.dll"))
    return d


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "note": "只读；CodeView GUID+Age 是 PE/PDB 配对的可验证依据",
           "versions": []}
    for d in VERSION_DIRS:
        if not d.is_dir():
            out["versions"].append({"dir": str(d), "exists": False})
            continue
        rec = {"dir": str(d), "exists": True, "dlls": []}
        for f in sorted(d.glob("*.dll")):
            if f.name.lower() in ("msvcp140.dll", "vcruntime140.dll", "vcruntime140_1.dll",
                                  "cudart64_12.dll", "libomp140.x86_64.dll"):
                continue
            rec["dlls"].append(pe_fingerprint(f))
        # 目录内其它构建痕迹
        rec["build_files"] = [str(x.relative_to(d)) for x in d.rglob("*")
                              if x.is_file() and x.suffix.lower() in
                              (".pdb", ".sln", ".vcxproj", ".ilk", ".exp", ".lib", ".obj", ".tlog")]
        rec["n_build_files"] = len(rec["build_files"])
        out["versions"].append(rec)

    # 按 User_solver.dll 指纹分组
    us = []
    for v in out["versions"]:
        for x in v.get("dlls", []):
            if pathlib.Path(x["path"]).name.lower() == "user_solver.dll":
                us.append({"dir": v["dir"], **{k: x.get(k) for k in
                          ("size", "sha256", "TimeDateStamp_utc", "GUID", "Age", "PDB_path",
                           "n_strings", "vtk_writes", "diag_strings", "mtime_local")}})
    out["user_solver_matrix"] = us
    out["n_distinct_user_solver_builds"] = len({x["sha256"] for x in us})
    out["any_diagnostic_writes"] = any(x["diag_strings"] for x in us)
    out["vtk_field_union"] = sorted({f for x in us for f in (x["vtk_writes"] or [])})

    (HERE / "dll_version_matrix.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== User_solver.dll 版本矩阵 ===")
    for x in us:
        print("\n  DIR :", x["dir"])
        print("  size=%d sha=%s ts=%s mtime=%s" %
              (x["size"], (x["sha256"] or "")[:16], x["TimeDateStamp_utc"], x["mtime_local"]))
        print("  GUID=%s Age=%s PDB=%s" % (x["GUID"], x["Age"], x["PDB_path"]))
        print("  VTK writes (%d):" % len(x["vtk_writes"] or []))
        for f in (x["vtk_writes"] or []): print("     ", f)
        print("  diag strings:", (x["diag_strings"] or [])[:5])
    print("\nn_distinct_user_solver_builds =", out["n_distinct_user_solver_builds"])
    print("any_diagnostic_writes =", out["any_diagnostic_writes"])
    print("VTK field union (%d):" % len(out["vtk_field_union"]))
    for f in out["vtk_field_union"]: print("   ", f)
    print("\nwrote dll_version_matrix.json")


if __name__ == "__main__":
    main()
