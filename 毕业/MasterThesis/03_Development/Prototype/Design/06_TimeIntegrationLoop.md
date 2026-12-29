# 06 Time Integration Loop — 主循环

> **摘要文档（非第二套实现）SUMMARY_ONLY_NOT_SECOND_IMPL**  
> Canonical: Spec flow; code: fem_solver, dem_solver, drivers  
> 对齐：`00_Project/Canonical_Alignment.md` | Proxy ≡ CONSTRAINED  


> 论文方法章核心流程；由 Simulation 编排

```text
while (t < t_end):

  1. FEM update（仅 active Tet）
        内力 → 节点力（含上步回传）→ 中心差分更新节点

  2. Constrained particle update
        x_p = Σ N_i x_i
        v_p = Σ N_i v_i

  3. Neighbor（Cell Linked List）
  4. Bond / Contact forces → 累加到各球

  5. FREE particle integration
        用球上合力更新自由球

  6. Force feedback
        F_i += N_i F_p   （CONSTRAINED）

  7. Fracture check（键断裂标记）

  8. Output（按需）
```

## 铁律

- 节点运动学：仅 FEM 写  
- FREE 运动学：仅 DEM 写  
- CONSTRAINED 运动学：仅 Constraint 插值写  
- 键/接触：仅 DEM  

细节顺序可与 Freeze Part 4 微调，但不得违反铁律。  
