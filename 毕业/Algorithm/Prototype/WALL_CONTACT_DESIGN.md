# Wall Contact Design (Rigid Analytical Wall Contact, Penalty Method)

冻结日期：见 docs/RegressionNotes.md 对应条目。

## 定位：这是 Infrastructure 层的公共能力，不是 Brazilian 专属代码

Prototype 现在的分层：

```
Engineering Benchmark        Brazilian / Rock Cutter / Compression / ...
        |
        v  (只负责"配置"，不发明新物理机制)
Boundary Interaction          Wall Contact / Knife Contact / Roller / ...
        |
        v
Symbiotic Material            FEM / DEM / InterfaceBond
        |
        v
Foundation                     Explicit FEM / Contact Bond / Proxy / Mapping
```

- **Foundation**（F0–F3）、**Symbiotic Material**（P1–P4）已冻结，本次不改。
- **Boundary Interaction** 是新增的一层：管理"试样以外的加载/工具"如何与试样
  发生力学作用。本设计冻结的是这一层里的第一个能力：**Rigid Analytical Wall
  Contact**。
- **Engineering Benchmark**（Brazilian等）只负责组合/配置已验证的能力，不再
  自己发明接触算法。

## 设计原则（写入总原则，后续所有 Benchmark 遵守）

> Contact 属于边界相互作用（Boundary Interaction），InterfaceBond 属于材料
> 内部相互作用（Internal Material Interaction）。两者在实现和数据结构上必须
> 保持完全独立，不允许混用。

具体含义：
- InterfaceBond 只能出现在"同一块材料的两种离散表达（FEM Tet vs DEM
  Sphere）之间"，即 Lobe<->Strip 这种情况。
- Contact 只能出现在"两个不同物体之间"，即 试样 <-> 压板/刀具/滚子 这种情况。
- 求解器不允许把二者的数据结构或代码路径混在一起（例如不允许"Proxy球嵌入
  压板Tet"，因为压板根本不产生Tet/Sphere）。

## 能力范围（本次冻结：Rigid Analytical Wall）

- 墙是**解析刚体**：不划分网格、不生成Tet、不生成Sphere、不参与Bond。
- 墙的几何用一个**参考轮廓函数** `y0 = profile(x, z)` 描述（平面时 `profile`
  为常数/NULL），当前只支持法向沿 y 轴的墙（后续 Rock Cutter 若需要任意法向
  再扩展，本次不做，避免过度设计）。
- 墙的运动是**运动学驱动**（ramp-then-hold 的位移，或固定不动），不参与力的
  积分——墙的"反力"是诊断量：对试样施加的接触力之和取负号。
- 接触对象：FEM 节点（`node_x/y/z`, `node_fx/fy/fz`）和 DEM Free 球
  （`sphere_x/y/z`, `sphere_radius`, `sphere_fx/fy/fz`），按需可用 x 范围过滤
  （对应 Brazilian 的接触弧宽度）。
- 接触力模型：单边罚函数弹簧，只压不拉：
  `pen = normal_sign * (wall_y(x,z) - point_y)`（`pen>0` 才有接触）；
  `F = kn * pen`，方向沿墙法向，加到该点自身的 `f*` 分量上。

## 数据结构与函数（新增模块 `contact/contact_wall.[ch]`）

```c
typedef double (*WallProfileFn)(double x, double z, void *ctx);

typedef struct {
    const char *id;         /* "Top" / "Bottom" / ... -- for printf/report only */
    int    normal_sign;     /* +1: 墙在下方挡住"点的y不能低于wall_y" (下压板)
                                -1: 墙在上方挡住"点的y不能高于wall_y" (上压板) */
    WallProfileFn profile;  /* 参考轮廓 y0(x,z)；NULL 时用 y_ref (平面墙) */
    void  *profile_ctx;
    double y_ref;           /* 平面墙的参考高度，或作为 profile 的附加偏移 */
    double kn;              /* 罚函数法向刚度 */
    double disp_max;        /* 沿法向的目标位移（带符号），ramp-then-hold */
    double t_ramp;
    double x_lo, x_hi;      /* 接触弧/宽度过滤范围，取 -HUGE/+HUGE 表示不过滤 */
    double cur_offset;      /* 当前墙位移（由 wall_contact_advance 维护） */

    /* ---- diagnostics, written by wall_contact_apply_*, read-only for
     * callers -- Reaction不再靠返回值，Contact Count是一级诊断量 ---- */
    double reaction_fem;    /* sum |F| applied to FEM nodes this call */
    double reaction_dem;    /* sum |F| applied to DEM spheres this call */
    int    contacts_fem;    /* number of FEM nodes currently penetrating */
    int    contacts_dem;    /* number of DEM spheres currently penetrating */
} WallContact;

void wall_contact_reset(WallContact *w);          /* cur_offset=0, 诊断量清零 */
void wall_contact_advance(WallContact *w, double t); /* 更新 cur_offset (ramp-then-hold) */
void wall_contact_apply_to_fem(WallContact *w);    /* 检测+施力+写diagnostics，不返回值 */
void wall_contact_apply_to_dem(WallContact *w);    /* 同上，DEM Free球 */
```

- `wall_contact_reset`：把 `cur_offset`/诊断量清零（对应"begin"）。
- `wall_contact_advance(t)`：根据 `disp_max`/`t_ramp` 计算当前 `cur_offset`
  （对应"检测前先更新墙的运动学状态"）。
- `wall_contact_apply_to_fem` / `_to_dem`：检测穿透 + 施加罚函数力合并成一次
  遍历，结果写进 `w->reaction_*`/`w->contacts_*`（不用返回值，也不需要调用者
  自己求和）——满足"Wall不直接暴露给Benchmark碰`node_fx[]`/`sphere_fx[]`，
  Benchmark只读`wall->reaction`/`wall->contacts_*`"。调用两次后
  `w->reaction_fem + w->reaction_dem` 即为该墙的总Reaction。
  （"detect"和"apply"合并成一次循环，不额外维护"接触对列表"中间数据结构；
  如果以后 Rock Cutter 的刀具几何更复杂，可以在这两个函数内部再拆分
  detect/apply，接口不用变。）
- 调用位置：`fem_step()`之后调用`apply_to_fem`、`dem_step()`之后调用
  `apply_to_dem`，与 InterfaceBond 的调用点（`bond_compute_force()`）完全
  独立，不共用任何数据结构。
- `profile` 用函数指针已经把"轮廓几何"和"接触算法"解耦——本次不新增独立的
  `Geometry/` 目录（Plane/Circle/Arc/Knife），Brazilian 直接传一个内联函数
  `disc_profile()`；等 Rock Cutter 需要更复杂轮廓时再把常用 profile 抽成公共
  几何库，不是本次范围。

## Brazilian（BR1）的具体配置

见 `BRAZILIAN_CONTACT_DESIGN.md`：BR1 只需要创建两个 `WallContact`
（`id="Top"`, `normal_sign=-1`, `profile=disc_profile`, `disp_max<0`；
`id="Bottom"`, `normal_sign=+1`, 镜像, `disp_max=0`固定），调用顺序
`reset -> [每步: advance -> apply_to_fem -> apply_to_dem]`，
Reaction 直接读 `wall->reaction_fem + wall->reaction_dem`，接触点分布直接读
`wall->contacts_fem` / `wall->contacts_dem`（报告可以直接打印
`Wall[Top] FEM=42 DEM=17 Total=59`）。

## 适用范围声明

- 本次只做**平面/解析轮廓 + 沿y轴法向**的刚体墙，够用于 Brazilian 的上下
  压板加载。
- Rock Cutter 的刀具（任意法向、可能需要摩擦/切向力）留作 Wall Contact 的
  后续扩展，不在本次范围内，届时复用同一模块思路（`contact_wall.[ch]` 或新增
  `contact_knife.[ch]`），不重新发明。

以上确认后开始：① 新增 `contact/contact_wall.[ch]`；② `disk_br1.geo` 去掉
压板物理体；③ BR1 驱动改为调用 Wall Contact API。
