# ADR007 — Particle Generation / Inactive Tet / Transition（论文侧镜像）

**Canonical：** `毕业/Algorithm/ADR007_ParticleGeneration_InactiveTet_Transition.md`

| 项 | 状态 |
|----|------|
| Inactive Tet | **Decision 暂定 I1**（保留 Geometry/Region/Material/Host Query；Solver skip） |
| Particle Generation | **开放** G1（Region 内整体生成）/ G2（按子胞/tet 局部生成） |
| Transition Layer | **非架构默认**；仅波反射或 Ghost Force 验证失败后再议 |
| \(\alpha,\lambda,\kappa\) 等 | **禁止**写入架构 Decision（Calibration） |
