# Brazilian Contact Design (压板-试样接触设计)

冻结日期：见 docs/RegressionNotes.md 对应条目。
接触算法本身见 `WALL_CONTACT_DESIGN.md`（Rigid Analytical Wall Contact,
Penalty Method）——本文件只写 Brazilian 如何配置它。

## 背景

BR1 v1~v3 都把加载压板做成了"另一块FEM区域"，压板与试样之间靠
InterfaceBond（v1/v2）或共享节点+InterfaceBond混合（v3）连接，运行发现反力
随时间衰减到接近0。根因：压板与试样之间不该用Bond/共享节点表达——那表示
"同一种材料的连续性"，而压板是外部加载工具，与试样是两个不同的物体，现实中
是接触（可分离、只压不拉），不是材料内部连续性。

设计原则（总原则，见 WALL_CONTACT_DESIGN.md）：

> Contact 属于边界相互作用（Boundary Interaction），InterfaceBond 属于材料
> 内部相互作用（Internal Material Interaction），两者在实现和数据结构上必须
> 保持完全独立，不允许混用。

## Brazilian 的具体决定

1. **压板 = Rigid Analytical Wall，不是共生域**
   - 压板不分配Tet/Sphere/Proxy/Bond；`disk_br1.geo` 移除 TopPlaten/
     BottomPlaten 物理体，几何回到3个体（LeftFEM/DEMStrip/RightFEM），与
     BR0 一致。
   - 上压板：`WallContact{normal_sign=-1, disp_max=-1e-5, t_ramp=4e-3}`
     （向下压）；下压板：`WallContact{normal_sign=+1, disp_max=0}`
     （固定不动，只挡不动）。
   - 两墙的参考轮廓 `profile(x,z) = sqrt(Rd^2 - x^2)`（圆盘自身边界弧的解析
     式），`x_lo/x_hi` 用接触半角 `theta_c=25°` 换算出的 `+-Rd*sin(theta_c)`
     做宽度过滤——这样压板天然同时覆盖 LeftFEM/RightFEM 的表面节点和
     DEMStrip 的顶/底部 Free 球，不需要额外几何体。

2. **试样保持现有共生耦合结构，不变**
   - 圆盘本体（LeftFEM / DEMStrip / RightFEM）保持 BR0 冻结的结构，
     Lobe<->Strip 的 InterfaceBond（Proxy-Free, `BOND_POLICY_CONTACT`）不变、
     不参与加载边界。
   - Sphere Generator 撤销 BR1 v3 为了让球嵌入压板而加的竖直缓冲
     （`vert_buffer`）——压板不再需要球嵌入，回到 BR0 冻结的纯 `(Rd-R)`
     裁剪。

3. **Reaction 的定义**
   - `R_top = top.reaction_fem + top.reaction_dem`（`WallContact` 内部诊断量，
     由 `wall_contact_apply_to_fem/_to_dem` 写入，不用返回值求和），`R_bot`
     同理。
   - 不再从"压板的 `node_fy`"读反力（压板已经不是FEM节点集合）。

## 校验项（与BR1原定目标一致，只是Reaction来源变了）

- Check 0 Load Path：改为验证两墙的接触点数 `contacts_fem>0` 且
  `contacts_dem>0`（对应之前"load enters both lobes and strip"的诉求，现在
  用接触点分布代替共享节点/PF Bond 计数）。报告直接打印：
  ```
  Wall[Top]    FEM=.. DEM=.. Total=..
  Wall[Bottom] FEM=.. DEM=.. Total=..
  ```
- Check 1 Reaction != 0 且不衰减（同前，来源变成 Contact Force）。
- Check 2 Momentum balance `R_top ~= -R_bot`（同前）。
- Check 3 Lobe<->Strip 位移连续性（同前，不变）。

## 实现范围（下一步）

1. 新增 `contact/contact_wall.c` + `include/contact_wall.h`（见
   WALL_CONTACT_DESIGN.md 的接口定义）。
2. `disk_br1.geo`：移除 TopPlaten/BottomPlaten，回到3体几何。
3. 新驱动（复用 `driver_br1_static_elastic.c` 骨架）：撤销压板FEM/glue/PF逻辑，
   改为两个 `WallContact` + 每步 `advance/apply_to_fem_nodes/apply_to_spheres`。

以上确认后开始实现。
