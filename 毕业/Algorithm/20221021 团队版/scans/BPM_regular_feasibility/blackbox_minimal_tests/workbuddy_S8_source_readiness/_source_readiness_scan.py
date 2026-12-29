# -*- coding: utf-8 -*-
"""
S8 转动机制证据补齐 —— 第三阶段：源码/构建产物就绪度【只读】盘点。

严格只读：不写、不改、不删任何既有文件；不启动求解器；不运行算例。
唯一输出为本脚本所在目录（workbuddy_S8_source_readiness/）内的 JSON。

功能：
  [1] PE/COFF 解析：TimeDateStamp、Section 表、Debug Directory、
      CodeView RSDS(GUID+Age+PDB 路径)、Rich/编译器线索、导出函数名。
  [2] 全盘（D:/，限深度、跳过系统目录）构建产物/.git/DLL 副本盘点。
  [3] 团队版目录归档（zip）内容分类统计。
  [4] 候选源码树特征字符串交叉检索（判断是否为同一版本）。
"""
from __future__ import annotations

import hashlib
import json
import os
import pathlib
import re
import struct
import time
import zipfile
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
TEAM = HERE.parents[3]                       # .../20221021 团队版
BLACKBOX = HERE.parent                       # .../blackbox_minimal_tests
TEAMDLL = TEAM / "2026-11-02-FemDem-团队版"  # 当前运行 DLL 所在目录

# --------------------------------------------------------------------------- #
# [1] PE / COFF
# --------------------------------------------------------------------------- #
def _u16(b, o): return struct.unpack_from("<H", b, o)[0]
def _u32(b, o): return struct.unpack_from("<I", b, o)[0]


def pe_info(path: pathlib.Path) -> dict:
    """只读解析 PE 头、调试目录与 CodeView RSDS 记录。"""
    out: dict = {"path": str(path)}
    if not path.is_file():
        out["error"] = "文件不存在"
        return out
    b = path.read_bytes()
    st = path.stat()
    out["size_bytes"] = len(b)
    out["mtime_local"] = datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")
    out["sha256"] = hashlib.sha256(b).hexdigest()
    try:
        if b[:2] != b"MZ":
            out["error"] = "非 PE (无 MZ)"; return out
        e_lfanew = _u32(b, 0x3C)
        if b[e_lfanew:e_lfanew + 4] != b"PE\0\0":
            out["error"] = "非 PE (无 PE\\0\\0)"; return out
        coff = e_lfanew + 4
        machine = _u16(b, coff)
        nsec = _u16(b, coff + 2)
        timestamp = _u32(b, coff + 4)
        opt_size = _u16(b, coff + 16)
        opt = coff + 20
        magic = _u16(b, opt)
        out["machine"] = {0x14C: "x86 (I386)", 0x8664: "x86-64 (AMD64)",
                          0x1C4: "ARMNT"}.get(machine, hex(machine))
        out["pe_magic"] = {0x10B: "PE32", 0x20B: "PE32+"}.get(magic, hex(magic))
        out["TimeDateStamp_raw"] = timestamp
        out["TimeDateStamp_utc"] = datetime.fromtimestamp(timestamp, timezone.utc).isoformat()
        out["sections"] = nsec
        # DataDirectory 起始偏移
        dd = opt + (96 if magic == 0x10B else 112)
        nrva = _u32(b, opt + (92 if magic == 0x10B else 108))
        out["NumberOfRvaAndSizes"] = nrva
        sec_base = opt + opt_size
        sections = []
        for i in range(nsec):
            o = sec_base + 40 * i
            name = b[o:o + 8].split(b"\0")[0].decode("ascii", "replace")
            vsize, vaddr, rawsize, rawptr = _u32(b, o + 8), _u32(b, o + 12), _u32(b, o + 16), _u32(b, o + 20)
            sections.append({"name": name, "VirtualSize": vsize, "VirtualAddress": vaddr,
                             "SizeOfRawData": rawsize, "PointerToRawData": rawptr})
        out["section_table"] = sections

        def rva2off(rva):
            for s in sections:
                if s["VirtualAddress"] <= rva < s["VirtualAddress"] + max(s["VirtualSize"], s["SizeOfRawData"]):
                    return s["PointerToRawData"] + (rva - s["VirtualAddress"])
            return None

        # Debug Directory = DataDirectory[6]
        dbg_rva = _u32(b, dd + 6 * 8)
        dbg_size = _u32(b, dd + 6 * 8 + 4)
        out["debug_dir_rva"] = dbg_rva
        out["debug_dir_size"] = dbg_size
        entries = []
        if dbg_rva and dbg_size:
            off = rva2off(dbg_rva)
            if off is not None:
                for i in range(dbg_size // 28):
                    o = off + 28 * i
                    dtype = _u32(b, o + 12)
                    dsize = _u32(b, o + 16)
                    dptr = _u32(b, o + 24)
                    e = {"Characteristics": _u32(b, o), "TimeDateStamp": _u32(b, o + 4),
                         "Type": dtype, "SizeOfData": dsize, "PointerToRawData": dptr}
                    if dtype == 2 and dptr and dsize >= 24 and b[dptr:dptr + 4] == b"RSDS":
                        guid_raw = b[dptr + 4:dptr + 20]
                        d1, d2, d3 = struct.unpack_from("<IHH", guid_raw, 0)
                        d4 = guid_raw[8:16]
                        guid = ("%08X-%04X-%04X-%s-%s" %
                                (d1, d2, d3, d4[:2].hex().upper(), d4[2:].hex().upper()))
                        age = _u32(b, dptr + 20)
                        pdbpath = b[dptr + 24:dptr + dsize].split(b"\0")[0].decode("utf-8", "replace")
                        e["CodeView"] = {"signature": "RSDS", "GUID": guid, "Age": age,
                                         "PDB_path": pdbpath}
                    entries.append(e)
        out["debug_entries"] = entries

        # Export Directory = DataDirectory[0] -> DLL 名 + 导出函数名
        exp_rva = _u32(b, dd)
        exp_size = _u32(b, dd + 4)
        exports = []
        if exp_rva and exp_size:
            eo = rva2off(exp_rva)
            if eo is not None:
                nfun = _u32(b, eo + 20)
                nname = _u32(b, eo + 24)
                afun = rva2off(_u32(b, eo + 28))
                aname = rva2off(_u32(b, eo + 32))
                if afun is not None and aname is not None:
                    for i in range(min(nname, 400)):
                        nr = _u32(b, aname + 4 * i)
                        no = rva2off(nr)
                        if no is None: continue
                        nm = b[no:b.find(b"\0", no)].decode("ascii", "replace")
                        exports.append(nm)
        out["exports_count"] = len(exports)
        out["exports"] = exports[:120]
    except Exception as ex:
        out["parse_error"] = f"{type(ex).__name__}: {ex}"
    return out


ASCII = re.compile(rb"[ -~]{5,}")


def strings(path: pathlib.Path, minlen=5):
    if not path.is_file(): return []
    return [m.decode("ascii", "ignore") for m in ASCII.findall(path.read_bytes()) if len(m) >= minlen]


# --------------------------------------------------------------------------- #
# [2] 全盘只读盘点
# --------------------------------------------------------------------------- #
SKIP_DIRS = {
    "$RECYCLE.BIN", "System Volume Information", "Program Files", "Program Files (x86)",
    "ProgramData", "Windows Kits", "AppData", "Recovery", "node_modules", "__pycache__",
    "BaiduNetdiskDownload", "Users", "WK杂", "典型案例",
}
BUILD_EXT = {".pdb", ".sln", ".vcxproj", ".ilk", ".exp", ".idb", ".tlog", ".obj", ".pch"}
DLL_NAMES = {"user_solver.dll", "gpu_user_solver.dll", "mech.dll", "cd3d.dll",
             "sboundary.dll", "femdem.exe", "user_solver.pdb"}


def scan_disk(maxdepth=7, max_files=400000):
    res = {"git": [], "build": [], "cmake": [], "buildlog": [], "binaries": [],
           "truncated": False, "files_visited": 0}
    for dirpath, dirnames, filenames in os.walk("D:/"):
        p = pathlib.Path(dirpath)
        rel = p.relative_to("D:/")
        if len(rel.parts) > maxdepth:
            dirnames[:] = []
            continue
        # 保留 .git 以便记录
        git_here = ".git" in dirnames
        dirnames[:] = [d for d in dirnames if d not in SKIP_DIRS and not d.startswith("$")]
        if git_here:
            res["git"].append(str(p / ".git"))
        for fn in filenames:
            res["files_visited"] += 1
            if res["files_visited"] > max_files:
                res["truncated"] = True
                return res
            low = fn.lower()
            ext = pathlib.Path(fn).suffix.lower()
            fp = p / fn
            if low == "cmakelists.txt":
                res["cmake"].append(str(fp))
            if ext in BUILD_EXT:
                res["build"].append(str(fp))
            if ext == ".log" and any(k in low for k in ("build", "compile", "cmake", "msbuild", "link")):
                res["buildlog"].append(str(fp))
            if low in DLL_NAMES:
                try:
                    st = fp.stat()
                    res["binaries"].append({"path": str(fp), "size": st.st_size,
                                            "mtime": datetime.fromtimestamp(st.st_mtime).isoformat(timespec="seconds")})
                except OSError:
                    res["binaries"].append({"path": str(fp)})
    return res


# --------------------------------------------------------------------------- #
# [3] 归档内容分类
# --------------------------------------------------------------------------- #
CODE_EXT = (".c", ".h", ".cpp", ".hpp", ".cu", ".cuh", ".cc", ".f90", ".f", ".for")
BUILD_ARCH_EXT = (".pdb", ".sln", ".vcxproj", ".ilk", ".exp", ".idb", ".tlog", ".obj", ".lib")


def scan_archives():
    out = []
    for z in sorted(TEAM.rglob("*.zip")):
        rec = {"path": str(z.relative_to(TEAM)), "size_bytes": z.stat().st_size,
               "mtime_local": datetime.fromtimestamp(z.stat().st_mtime).isoformat(timespec="seconds")}
        try:
            with zipfile.ZipFile(z) as f:
                names = f.namelist()
            rec["entries"] = len(names)
            rec["code_files"] = [n for n in names if n.lower().endswith(CODE_EXT)][:10]
            rec["build_files"] = [n for n in names if n.lower().endswith(BUILD_ARCH_EXT)
                                  or "cmakelists" in n.lower()][:10]
            rec["pdb_files"] = [n for n in names if n.lower().endswith(".pdb")][:10]
            rec["dll_files"] = [n for n in names if n.lower().endswith((".dll", ".exe"))][:10]
            rec["n_code"] = len([n for n in names if n.lower().endswith(CODE_EXT)])
            rec["n_build"] = len([n for n in names if n.lower().endswith(BUILD_ARCH_EXT)
                                  or "cmakelists" in n.lower()])
        except Exception as ex:
            rec["error"] = f"{type(ex).__name__}: {ex}"
        out.append(rec)
    return out


# --------------------------------------------------------------------------- #
# [4] 候选源码树特征串交叉检索
# --------------------------------------------------------------------------- #
# 取自当前 User_solver.dll 的硬编码字符串（上一轮已核实）
FINGERPRINTS = [
    "kn=%.3g", "kt=%.3g", "mu=%.3g", "zeta=%.3g", "cfl=%.3g",
    "mat0 bonded", "SCALARS radius", "SCALARS normal_force", "SCALARS broken",
    "VECTORS velocity", "VECTORS displacement", "DemGpuParticles3D",
    "DemGpuBonds3D", "fem_dem_only", "MultiFracS-cursor",
]
ROTATION_KEYS = ["angular", "omega", "rotat", "inertia", "torque", "spin",
                 "rolling", "ifix", "tau_s", "sig_t"]


def scan_source_roots():
    roots = [
        pathlib.Path("D:/MultiFracS-User Developement"),
        pathlib.Path("D:/MultiFracS-User Developement-cpu"),
        pathlib.Path("D:/User_solver"),
        pathlib.Path("D:/gpucontact"),
        pathlib.Path("D:/code"),
        BLACKBOX,
    ]
    out = []
    for root in roots:
        rec = {"root": str(root), "exists": root.is_dir()}
        if not root.is_dir():
            out.append(rec); continue
        files = [f for f in root.rglob("*") if f.is_file()]
        rec["n_files"] = len(files)
        rec["n_code"] = sum(1 for f in files if f.suffix.lower() in (".c", ".h", ".cpp", ".hpp", ".cu", ".cuh", ".cc"))
        rec["mtime_newest_local"] = (
            datetime.fromtimestamp(max(f.stat().st_mtime for f in files)).isoformat(timespec="seconds")
            if files else None)
        hits = {}
        rot = {}
        for f in files:
            if f.suffix.lower() not in (".c", ".h", ".cpp", ".hpp", ".cu", ".cuh", ".cc", ".txt", ".md", ".in"):
                continue
            try:
                txt = f.read_text(encoding="utf-8", errors="replace")
            except OSError:
                continue
            for k in FINGERPRINTS:
                if k in txt:
                    hits.setdefault(k, []).append(str(f.relative_to(root)))
            for k in ROTATION_KEYS:
                if k.lower() in txt.lower():
                    rot.setdefault(k, []).append(str(f.relative_to(root)))
        rec["fingerprint_hits"] = {k: v[:5] for k, v in hits.items()}
        rec["n_fingerprint_hits"] = sum(len(v) for v in hits.values())
        rec["rotation_keyword_hits"] = {k: {"n_files": len(v), "sample": v[:4]} for k, v in rot.items()}
        out.append(rec)
    return out


def main():
    inv = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "scope": "只读盘点；不修改任何既有文件；未启动求解器；未运行算例",
        "team_dir": str(TEAM),
        "runtime_dll_dir": str(TEAMDLL),
    }

    # --- 当前运行二进制清单与 PE 指纹 ---
    binaries = []
    for f in sorted(TEAMDLL.iterdir()):
        if f.is_file() and f.suffix.lower() in (".dll", ".exe"):
            binaries.append(pe_info(f))
    inv["runtime_binaries"] = binaries

    # --- 当前 User_solver.dll 的字符串指纹 ---
    us = TEAMDLL / "User_solver.dll"
    ss = strings(us)
    inv["User_solver_dll_strings"] = {
        "n_strings": len(ss),
        "pdb_paths": sorted({s for s in ss if ".pdb" in s.lower()}),
        "vtk_write_format_strings": sorted({s for s in ss if "SCALARS" in s or "VECTORS" in s}),
        "material_log_format_strings": sorted({s for s in ss if "kn=" in s}),
        "rotation_field_strings": sorted({s for s in ss if any(
            k in s.lower() for k in ("angular", "omega", "rotat", "inertia", "torque", "spin", "rolling"))})[:40],
        "source_path_like": sorted({s for s in ss if ("\\" in s and (".c" in s.lower() or "fem_dem" in s.lower()))})[:40],
    }
    # 其它 DLL/EXE 是否有诊断字段
    diag = {}
    for f in sorted(TEAMDLL.iterdir()):
        if f.is_file() and f.suffix.lower() in (".dll", ".exe"):
            s2 = strings(f)
            keys = ("angular", "omega", "rotat", "inertia", "torque", "shear_force",
                    "tangential_force", "bond_force", "rotational_energy", "rolling", "spin")
            diag[f.name] = {
                "n_strings": len(s2),
                "pdb_paths": sorted({x for x in s2 if ".pdb" in x.lower()})[:5],
                "diagnostic_hits": sorted({x for x in s2 if any(k in x.lower() for k in keys) and len(x) < 120})[:25],
            }
    inv["all_binaries_diagnostic_strings"] = diag

    inv["disk_scan"] = scan_disk()
    inv["archives"] = scan_archives()
    inv["source_root_crosscheck"] = scan_source_roots()

    # 汇总统计
    ds = inv["disk_scan"]
    inv["summary"] = {
        "n_git_repos": len(ds["git"]),
        "n_build_artifacts": len(ds["build"]),
        "n_cmakelists": len(ds["cmake"]),
        "n_buildlogs": len(ds["buildlog"]),
        "n_binary_copies": len(ds["binaries"]),
        "n_archives": len(inv["archives"]),
        "n_archives_with_code": sum(1 for a in inv["archives"] if a.get("n_code", 0)),
        "n_archives_with_pdb": sum(1 for a in inv["archives"] if a.get("pdb_files")),
        "n_source_roots_with_fingerprint": sum(
            1 for r in inv["source_root_crosscheck"] if r.get("n_fingerprint_hits", 0)),
    }

    (HERE / "source_readiness_inventory.json").write_text(
        json.dumps(inv, indent=2, ensure_ascii=False, default=str), encoding="utf-8")

    # 控制台摘要
    print("=== 当前运行 DLL 目录 ===", TEAMDLL)
    for b in binaries:
        cv = []
        for e in b.get("debug_entries", []):
            if "CodeView" in e: cv.append(e["CodeView"])
        print("  %-26s %9d B  %s  PDB=%s" % (
            pathlib.Path(b["path"]).name, b.get("size_bytes", 0),
            b.get("TimeDateStamp_utc", "?"),
            cv[0]["PDB_path"] if cv else "(无 CodeView)"))
        if cv:
            print("       GUID=%s Age=%d  sha256=%s" % (cv[0]["GUID"], cv[0]["Age"], b["sha256"][:16]))
    print("\n=== 全盘盘点 ===", json.dumps(inv["summary"], ensure_ascii=False))
    print("\n=== DLL 字符串指纹 ===")
    print("  PDB paths:", inv["User_solver_dll_strings"]["pdb_paths"])
    print("  VTK 格式串:", inv["User_solver_dll_strings"]["vtk_write_format_strings"][:12])
    print("  材料日志串:", inv["User_solver_dll_strings"]["material_log_format_strings"])
    print("\n=== 源码根特征串命中 ===")
    for r in inv["source_root_crosscheck"]:
        print("  %-55s code=%-4d fingerprint_hits=%d" %
              (r["root"], r.get("n_code", 0), r.get("n_fingerprint_hits", 0)))
    print("\nwrote source_readiness_inventory.json")


if __name__ == "__main__":
    main()
