# BR1.5 Phase 3 Report — BR1-class under Plate Contact

**Status:** Phase 3 **PASS**  
**Date:** 2026-07-23  
**Mesh:** `gmsh/brazilian/disk_br15.msh`  
**Mode:** LAG（单变量：Wall → Plate）  
**Outputs:** `phase3_br1_check.txt`, `curve/phase3_history.csv`, `vtk/series_p3/`

## Hypothesis

BR1-Wall Global/Strip 共同 FAIL（balance / jump / conv）主要来自解析 Wall 加载路径。  
在 Freeze v0.2 上仅替换加载为 Rigid Plate Contact，应改善准静态门禁。

## Result vs BR1-Wall Global

| Check | BR1-Wall Global | BR1.5 Phase3 Plate |
|-------|-----------------|--------------------|
| Converged | FAIL | **PASS** |
| Balance (legacy 10%) | FAIL（R_top≪R_bot） | **PASS**（R≈0.0068%） |
| Balance Phase3 formal (<2%) | — | **PASS** |
| Interface continuity | FAIL（jump/u≈2.87） | **PASS**（gap_u/u_span≈0） |
| Reaction nonzero | PASS | PASS |
| Energy / no birth | PASS | PASS |
| **VERDICT** | **FAIL** | **PASS** |

关键量：

- `R_top ≈ R_bot ≈ 2.698e8`，`residual ≈ 6.8e-5`
- `gap_u max ≈ 2.2e-9`，`u_span = 1.1e-4`，`gap/u_span ≈ 0`
- lobe `jump_max ≈ 9.9e-12`
- `PF≈1.01`，`FF≈5.46e3`（传力链仍在）

## FEM map 口径复查（永久规范）

| Statistic | Value |
|-----------|-------|
| sum\|fx\| | ≈ 1.007 |
| sum\|fy\| | ≈ 2.1e-7 |
| sum\|fz\| | ≈ 1.4e-7 |
| sum\|F\| | ≈ 1.007 |
| peak\|fy\| | ≈ 2.3e-8 |

结论：必须同时报告 `Fx/Fy/Fz/|F|`。巴西盘 PF→Proxy 以 **Fx** 为主（水平张力）；仅用 `|fy|` 会误判 Mapping 失败。

## Baseline naming

- **BR1-Wall** = Legacy / Reference Baseline（历史 FAIL，不作正确性标准）
- **BR1.5 Contact** = Validation Baseline（默认验证加载）

## Conclusion

> Under an identical computational framework, replacing the analytical wall loading with rigid-body contact loading eliminates the major quasi-static verification failures observed in the Brazilian benchmark.

ADR014：**Accepted (Frozen)**。

## Next (recommended, not started)

1. Plate Contact 作为后续基准默认加载  
2. 最小 `dt`/`h` 收敛扫描  
3. 迁移到 BR2 等算例