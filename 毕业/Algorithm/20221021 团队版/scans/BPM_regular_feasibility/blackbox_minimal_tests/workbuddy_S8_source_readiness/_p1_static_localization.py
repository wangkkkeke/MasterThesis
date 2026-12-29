# -*- coding: utf-8 -*-
"""
第三阶段 P1：可读源码的静态逻辑定位（只读）。

【重要边界】
当前 S8 运行的是 2026-11-02 FemDem/User_solver.dll（GUID DBAA9618-... / Age=16，
PDB 指向 D:\\MultiFracS-cursor\\fem_dem_only\\...，该源码树本机不存在）。
以下检索到的 .c/.h/.cu 均属于【其它版本 / 其它项目】，
只能作为"该版本源码的直接证据"，绝不可作为当前运行 DLL 的实现证据。
不根据 DLL 符号字符串推断执行流程。

输出：p1_static_localization.json
"""
from __future__ import annotations

import json
import pathlib
import re
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent

ROOTS = [
    pathlib.Path("D:/MultiFracS-User Developement"),
    pathlib.Path("D:/MultiFracS-User Developement-cpu"),
    pathlib.Path("D:/User_solver"),
    pathlib.Path("D:/gpucontact"),
    pathlib.Path("D:/WK/毕业/MasterThesis/02_MultiFracS/User_solver"),
    pathlib.Path("D:/WK/毕业/MasterThesis/02_MultiFracS/Source/MultiFracS-User Developement-cpu"),
    pathlib.Path("D:/WK/毕业/Algorithm/Prototype"),
]
CODE_SUFFIX = (".c", ".h", ".cpp", ".hpp", ".cu", ".cuh", ".cc")

# P1 要求定位的 7 类逻辑；每类给出正则（不要求精确语义，仅用于定位候选行）
TOPICS = {
    "1_DEM_particle_angular_velocity_update": re.compile(
        r"(omega|angular|w_[xyz]|spin|rotvel|角速度)\s*[+\-*/]?=|\b(w[xyz]?|omega)\s*\+=", re.I),
    "2_rotational_inertia": re.compile(
        r"(inertia|\bIz\b|0\.4\s*\*\s*m|2\.0?/5\.0?\s*\*\s*m|2/5\s*\*\s*m|转动惯量)", re.I),
    "3_contact_or_bond_tangential_force": re.compile(
        r"(shear_force|tangential_force|ft\s*[+\-*/]?=|f_t\s*[+\-*/]?=|tau_s|shear\s*stiff|kt\s*\*|切向力)", re.I),
    "4_torque_and_angular_acceleration": re.compile(
        r"(torque|moment\s*[+\-*/]?=|angular_acc|alpha\s*[+\-*/]?=|M\s*/\s*I|力矩|转矩)", re.I),
    "5_ifix_branch": re.compile(r"ifix\s*(==|!=|>=|<=|[><])|switch\s*\(\s*ifix|\*ifix", re.I),
    "6_bond_break_criterion": re.compile(
        r"(broken\s*[=\]]|sig_t|sigma_t|fail|fracture|break.*criteri|断裂)", re.I),
    "7_VTK_field_generation": re.compile(r"(SCALARS |VECTORS |LOOKUP_TABLE|DATASET UNSTRUCTURED_GRID)", re.I),
}
# 与当前 DLL 特征串（用于判定版本对应）
FINGERPRINT = re.compile(
    r"kn=%\.3g|mat0 bonded|SCALARS normal_force|DemGpuParticles3D|fem_dem_only|"
    r"VECTORS velocity double|SCALARS broken int|\%s/\%s-dem-bonds-\%lld\.vtk", re.I)

# 提取 C 函数名（粗略：行首 返回类型 名称( ）
FUNC = re.compile(r"^\s*(?:USERDLL\s+)?(?:static\s+)?(?:void|int|double|float|Real|char|bool)\s+"
                  r"([A-Za-z_]\w*)\s*\(", re.I)


def enclosing_function(lines, idx):
    for j in range(idx, -1, -1):
        m = FUNC.match(lines[j])
        if m: return m.group(1)
    return None


def scan():
    results = []
    seen = set()
    for root in ROOTS:
        if not root.is_dir():
            results.append({"root": str(root), "exists": False})
            continue
        files = [f for f in root.rglob("*") if f.is_file() and f.suffix.lower() in CODE_SUFFIX]
        rec = {"root": str(root), "exists": True, "n_source_files": len(files), "topics": {},
               "fingerprint_hits": [], "file_mtime_range": None}
        mt = [f.stat().st_mtime for f in files]
        if mt:
            rec["file_mtime_range"] = [
                datetime.fromtimestamp(min(mt)).isoformat(timespec="seconds"),
                datetime.fromtimestamp(max(mt)).isoformat(timespec="seconds")]
        hits = {k: [] for k in TOPICS}
        for f in files:
            key = str(f.resolve())
            if key in seen: continue
            seen.add(key)
            try:
                lines = f.read_text(encoding="utf-8", errors="replace").splitlines()
            except OSError:
                continue
            for i, ln in enumerate(lines, 1):
                blob = "\n".join(lines)
                for topic, pat in TOPICS.items():
                    if pat.search(ln):
                        hits[topic].append({"file": str(f.relative_to(root)), "line": i,
                                            "function": enclosing_function(lines, i - 1),
                                            "text": ln.strip()[:170]})
            for i, ln in enumerate(lines, 1):
                if FINGERPRINT.search(ln):
                    rec["fingerprint_hits"].append(
                        {"file": str(f.relative_to(root)), "line": i, "text": ln.strip()[:170]})
        for topic, v in hits.items():
            rec["topics"][topic] = {"n_hits": len(v), "sample": v[:8]}
        results.append(rec)
    return results


def main():
    out = {
        "generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "TASK": "P1 静态定位：仅在可读源码中定位七类逻辑；当前 DLL 对应源码不可得",
        "CRITICAL_CAVEAT": (
            "本 JSON 中所有文件路径/函数名/行号均属于【其它版本或其它项目】的可读源码，"
            "不是 2026-11-02 FemDem/User_solver.dll 的实现。"
            "当前运行 DLL 的源码树 D:\\MultiFracS-cursor\\fem_dem_only\\ 本机不存在，"
            "且全盘 123 个 PDB 中无与该 DLL CodeView GUID 匹配的实体。"
            "因此 P1 对『当前 DLL』的七类逻辑定位无法完成，"
            "严禁把这些行号写成当前程序实际定义，也严禁据 DLL 符号串推断执行流程。"),
        "roots": scan(),
    }
    n_fp = sum(len(r.get("fingerprint_hits", [])) for r in out["roots"] if r.get("exists"))
    out["n_fingerprint_hits_all_roots"] = n_fp
    out["version_correspondence"] = (
        "无任何可读源码含当前 DLL 的硬编码特征串" if n_fp == 0
        else "存在特征串命中，需进一步核对")
    (HERE / "p1_static_localization.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print("=== P1 静态定位（其它版本源码，非当前 DLL）===")
    for r in out["roots"]:
        if not r.get("exists"):
            print(" ", r["root"], "(不存在)"); continue
        print("\n  ROOT:", r["root"], " n_src=", r["n_source_files"],
              " mtime=", r["file_mtime_range"])
        print("  当前DLL特征串命中:", len(r["fingerprint_hits"]))
        for k, v in r["topics"].items():
            print("    %-46s n=%d" % (k, v["n_hits"]))
    print("\n总特征串命中:", n_fp, "->", out["version_correspondence"])
    print("\nwrote p1_static_localization.json")


if __name__ == "__main__":
    main()
