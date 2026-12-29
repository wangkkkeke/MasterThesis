# -*- coding: utf-8 -*-
"""
第三阶段补充：PDB 配对核验 + Debug/诊断构建全盘排查（只读）。

1) 当前 User_solver.dll 的 CodeView GUID(DBAA9618-...)/Age=16 是否在
   全盘任何 .pdb 实体中出现（字节级匹配）→ 决定能否做符号级定位。
2) 全盘 DLL 副本中是否存在 Debug 构建或带诊断写场的构建。
3) 可读的 InterfaceBond 源码中转动/切向/VTK 相关逻辑的静态检索（旁证，
   明确标注为不同版本，不得作为当前 DLL 的直接证据）。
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
CUR = TEAM / "2026-11-02-FemDem-团队版/User_solver.dll"
IBOND = pathlib.Path("D:/WK/毕业/MasterThesis/02_MultiFracS/User_solver")

ASCII = re.compile(rb"[ -~]{5,}")


def guid_bytes(guid: str) -> bytes:
    h = guid.replace("-", "")
    # GUID struct: Data1(LE u32), Data2(LE u16), Data3(LE u16), Data4(8 raw)
    return (bytes.fromhex(h[0:8])[::-1] + bytes.fromhex(h[8:12])[::-1] +
            bytes.fromhex(h[12:16])[::-1] + bytes.fromhex(h[16:32]))


def pe_codeview(path: pathlib.Path):
    b = path.read_bytes()
    e = struct.unpack_from("<I", b, 0x3C)[0]
    opt = e + 24
    magic = struct.unpack_from("<H", b, opt)[0]
    dd = opt + (96 if magic == 0x10B else 112)
    nsec = struct.unpack_from("<H", b, e + 6)[0]
    base = opt + struct.unpack_from("<H", b, e + 20)[0]
    secs = []
    for i in range(nsec):
        o = base + 40 * i
        secs.append((struct.unpack_from("<I", b, o + 12)[0],
                     struct.unpack_from("<I", b, o + 16)[0],
                     struct.unpack_from("<I", b, o + 20)[0]))
    def r2o(r):
        for va, rs, ptr in secs:
            if va <= r < va + rs: return ptr + r - va
        return None
    drva = struct.unpack_from("<I", b, dd + 48)[0]
    dsz = struct.unpack_from("<I", b, dd + 52)[0]
    do = r2o(drva) if drva else None
    if do is None: return None
    for i in range(dsz // 28):
        o = do + 28 * i
        if struct.unpack_from("<I", b, o + 12)[0] != 2: continue
        ptr = struct.unpack_from("<I", b, o + 24)[0]
        if b[ptr:ptr + 4] != b"RSDS": continue
        g = b[ptr + 4:ptr + 20]
        return {"raw_guid16": g.hex().upper(),
                "GUID": "%08X-%04X-%04X-%s-%s" % (
                    *struct.unpack_from("<IHH", g), g[8:10].hex().upper(), g[10:16].hex().upper()),
                "Age": struct.unpack_from("<I", b, ptr + 20)[0],
                "PDB": b[ptr + 24:ptr + struct.unpack_from("<I", b, o + 16)[0]].split(b"\0")[0].decode("utf-8", "replace")}
    return None


def all_pdbs():
    roots = [pathlib.Path("D:/"), pathlib.Path("C:/Users/multifracs")]
    skip = {"$RECYCLE.BIN", "System Volume Information", "Program Files",
            "Program Files (x86)", "ProgramData", "Windows Kits", "AppData", "node_modules"}
    out = []
    for root in roots:
        if not root.is_dir(): continue
        for dp, dn, fns in os_walk(root, skip):
            for fn in fns:
                if fn.lower().endswith(".pdb"):
                    out.append(pathlib.Path(dp) / fn)
    return out


def os_walk(root, skip, maxdepth=8):
    import os
    for dp, dn, fns in os.walk(root):
        rel = pathlib.Path(dp).relative_to(root)
        if len(rel.parts) > maxdepth:
            dn[:] = []
            continue
        dn[:] = [d for d in dn if d not in skip]
        yield dp, dn, fns


def main():
    cv = pe_codeview(CUR)
    gbytes = bytes.fromhex(cv["raw_guid16"])
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "current_dll": str(CUR),
        "current_codeview": cv,
        "guid_search_bytes": gbytes.hex().upper(),
        "pdbs_checked": [], "guid_matched_pdbs": [],
        "note": "PDB 为 MSF7 格式；GUID 在 PDB Stream(#1) 中以 16 字节原始形式存储，"
                "此处做字节级精确匹配。Age 需另行比对。",
    }
    for p in all_pdbs():
        try:
            data = p.read_bytes()
        except OSError:
            continue
        rec = {"path": str(p), "size": len(data),
               "header": data[:32].split(b"\0")[0].decode("ascii", "replace"),
               "contains_current_guid": gbytes in data,
               "sha256": hashlib.sha256(data).hexdigest()[:16]}
        # PDB 中的源码/路径字符串线索
        ss = [m.decode("ascii", "ignore") for m in ASCII.findall(data)]
        rec["pdb_path_strings"] = sorted({s for s in ss if ".pdb" in s.lower()})[:5]
        rec["cpp_source_paths"] = sorted({s for s in ss if re.search(r"\.(c|cpp|cu|h|hpp)$", s, re.I)})[:8]
        rec["fem_dem_only_refs"] = sorted({s for s in ss if "fem_dem_only" in s.lower()})[:5]
        out["pdbs_checked"].append(rec)
        if rec["contains_current_guid"]:
            out["guid_matched_pdbs"].append(rec["path"])

    out["n_pdbs_checked"] = len(out["pdbs_checked"])
    out["n_guid_matched"] = len(out["guid_matched_pdbs"])
    out["conclusion"] = (
        "当前 DLL 无配对 PDB 实体" if not out["n_guid_matched"]
        else "找到 GUID 匹配的 PDB（仍需比对 Age）")

    # 可读 InterfaceBond 源码静态检索（旁证，非当前 DLL 证据）
    if IBOND.is_dir():
        keys = ("angular", "omega", "rotat", "inertia", "torque", "spin", "rolling",
                "shear", "tangential", "ifix", "tau_s", "sig_t", "kn", "kt",
                "SCALARS", "VECTORS", "bond_force_log", "broken")
        hits = {}
        srcs = [f for f in IBOND.rglob("*") if f.is_file() and
                f.suffix.lower() in (".c", ".h", ".cpp", ".hpp", ".txt", ".md", ".vcxproj")]
        for f in srcs:
            try:
                lines = f.read_text(encoding="utf-8", errors="replace").splitlines()
            except OSError:
                continue
            for i, ln in enumerate(lines, 1):
                for k in keys:
                    if k.lower() in ln.lower():
                        hits.setdefault(k, []).append(
                            {"file": str(f.relative_to(IBOND)), "line": i, "text": ln.strip()[:180]})
        out["ibond_source_scan"] = {
            "root": str(IBOND), "n_source_files": len(srcs),
            "files": [str(f.relative_to(IBOND)) for f in srcs][:40],
            "hits": {k: {"n": len(v), "sample": v[:6]} for k, v in hits.items()},
            "CAVEAT": "此为 InterfaceBond 项目（另一构建，GUID 6E1B5F4D-...），"
                      "与当前 S8 运行的 FemDem/User_solver.dll 不同源；"
                      "此处仅作为『团队具备新增 VTK 写场与 bond 力日志能力』的旁证，"
                      "不得用于推断当前 DLL 的执行流程。",
        }

    (HERE / "pdb_pairing_check.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== 当前 DLL CodeView ===", cv)
    print("=== PDB 配对核验 ===")
    print("  扫描 PDB 实体数:", out["n_pdbs_checked"])
    print("  GUID 字节匹配数:", out["n_guid_matched"])
    print("  结论:", out["conclusion"])
    for r in out["pdbs_checked"][:12]:
        print("   %-100s %9d B  guid_match=%s" % (r["path"][:100], r["size"], r["contains_current_guid"]))
    print("\n=== 含 fem_dem_only 引用的 PDB ===")
    for r in out["pdbs_checked"]:
        if r["fem_dem_only_refs"]:
            print("  ", r["path"], r["fem_dem_only_refs"][:2])
    if "ibond_source_scan" in out:
        print("\n=== InterfaceBond 源码命中（旁证）===")
        for k, v in out["ibond_source_scan"]["hits"].items():
            print("  %-12s n=%d" % (k, v["n"]))
    print("\nwrote pdb_pairing_check.json")


if __name__ == "__main__":
    main()
