# -*- coding: utf-8 -*-
"""
第三阶段补充：非 zip 归档与全盘源码根补充核查（只读）。

- RAR5 归档只读扫描文件名字符串（不解压、不写盘、不安装工具）。
- 全盘 .c/.h/.cpp/.cu 源码文件名清单（限深、跳过系统目录），
  检查是否存在 fem_dem_only / DEM3D 相关源码。
"""
from __future__ import annotations

import json
import os
import pathlib
import re
from datetime import datetime, timezone

HERE = pathlib.Path(__file__).resolve().parent
RAR = pathlib.Path("D:/离散元软件myDEM代码和教学视频(1).rar")
CODE_EXT = (".c", ".h", ".cpp", ".hpp", ".cu", ".cuh", ".cc", ".f90", ".f", ".for")
SKIP = {"$RECYCLE.BIN", "System Volume Information", "Program Files", "Program Files (x86)",
        "ProgramData", "Windows Kits", "AppData", "node_modules", "__pycache__"}

# 可打印 UTF-8 / ASCII 序列（用于从 RAR5 头部提取文件名）
PAT = re.compile(rb"[\x20-\x7e\xc0-\xff][\x20-\x7e\x80-\xff]{3,180}")


def rar_names(path: pathlib.Path, limit=4000):
    if not path.is_file():
        return {"exists": False}
    data = path.read_bytes()          # 只读；96 MB 在内存中，不写盘
    out = {"exists": True, "size_bytes": len(data),
           "magic": data[:8].hex(), "format": "RAR5" if data[:8].hex().startswith("526172211a070100") else "RAR4/other"}
    names = []
    seen = set()
    for m in PAT.finditer(data):
        try:
            s = m.group().decode("utf-8", "ignore")
        except Exception:
            continue
        # 只保留看起来像路径/文件名的片段
        if not re.search(r"\.[A-Za-z0-9]{1,8}(?:$|[\s\"'])", s):
            continue
        if any(c in s for c in ("\x00",)):
            continue
        if s in seen: continue
        seen.add(s); names.append(s[:180])
        if len(names) >= limit: break
    out["n_name_fragments"] = len(names)
    out["code_like"] = sorted({n for n in names if re.search(
        r"\.(c|h|cpp|hpp|cu|cuh|cc|f90|f|for)\b", n, re.I)})[:60]
    out["fem_dem_or_dem3"] = sorted({n for n in names if re.search(
        r"fem_dem|dem3|MultiFracS-cursor|User_solver", n, re.I)})[:40]
    out["sample_names"] = names[:25]
    out["RELIABILITY"] = (
        "RAR5 文件名区经过压缩/编码，仅靠可打印字节串扫描得到的是压缩数据噪声，"
        "不是可靠的文件名清单；本机无 7z/unrar/bsdtar，未解压、未写盘。"
        "该归档内容判为 [未知]，不得据 code_like/fem_dem_or_dem3 的负结果推断『无源码』。")
    return out


def all_code_files(maxdepth=8, cap=800000):
    res = []
    n = 0
    for dp, dn, fns in os.walk("D:/"):
        rel = pathlib.Path(dp).relative_to("D:/")
        if len(rel.parts) > maxdepth:
            dn[:] = []; continue
        dn[:] = [d for d in dn if d not in SKIP]
        for fn in fns:
            n += 1
            if n > cap: return res, n, True
            if fn.lower().endswith(CODE_EXT):
                res.append(str(pathlib.Path(dp) / fn))
                continue
    return res, n, False


def main():
    out = {"generated_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
           "note": "只读；RAR 仅扫描字节串提取文件名，未解压/未写入任何文件"}
    out["rar_archive"] = rar_names(RAR)
    code, visited, trunc = all_code_files()
    out["disk_code_scan"] = {
        "files_visited": visited, "truncated": trunc, "n_code_files": len(code),
        "fem_dem_or_dem3_paths": [x for x in code if re.search(
            r"fem_dem|dem3|MultiFracS-cursor", x, re.I)][:40],
        "n_fem_dem_or_dem3": sum(1 for x in code if re.search(
            r"fem_dem|dem3|MultiFracS-cursor", x, re.I)),
        "top_dirs": {},
    }
    import collections
    c = collections.Counter(str(pathlib.Path(x).parent) for x in code)
    out["disk_code_scan"]["top_dirs"] = {k: v for k, v in c.most_common(20)}

    (HERE / "archive_and_source_roots.json").write_text(
        json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")

    print("=== RAR 归档 ===", out["rar_archive"]["format"], out["rar_archive"]["size_bytes"], "bytes")
    print("  文件名片段数:", out["rar_archive"]["n_name_fragments"])
    print("  代码类名:", out["rar_archive"]["code_like"][:20])
    print("  fem_dem/dem3 命中:", out["rar_archive"]["fem_dem_or_dem3"][:10])
    print("\n=== 全盘源码文件 ===", out["disk_code_scan"]["n_code_files"],
          " (visited", visited, "trunc", trunc, ")")
    print("  fem_dem/dem3 路径数:", out["disk_code_scan"]["n_fem_dem_or_dem3"])
    for x in out["disk_code_scan"]["fem_dem_or_dem3_paths"][:10]: print("     ", x)
    print("\nwrote archive_and_source_roots.json")


if __name__ == "__main__":
    main()
