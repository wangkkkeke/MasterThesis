# Prototype Solver（设计摘要）

> **源码 Canonical：** `毕业/Algorithm/Prototype/`  
> **本目录：** 仅论文/架构摘要，**不是**第二套实现。  
> 对齐：`00_Project/Canonical_Alignment.md`

自研显式 FEM–DEM 共生耦合原型。不依赖 MultiFracS。依据 D010 + Algorithm Spec v1.0。

## 目录约定

```
MasterThesis/.../Prototype/Design/01–06.md   ← 摘要，链到 Algorithm
毕业/Algorithm/Prototype/                   ← 真正的 C 源码与验证
```

## 编码顺序（在 Algorithm 仓库执行）

1. Pure FEM（悬臂梁）— 已在进行（WBS-4.1）  
2. Packing + Classification — Case03 已覆盖拓扑自动化  
3. Constraint Mapping — Case01–02 已验证力映射  
4. BPM Bond — v0.1 有键；断裂待后续  
5. 耦合算例  
