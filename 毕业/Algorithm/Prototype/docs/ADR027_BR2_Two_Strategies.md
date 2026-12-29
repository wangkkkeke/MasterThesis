# ADR027 — BR2 两策略分层说明

**状态：** Frozen — 论文方法并列，不做重要性排序（2026-08-18）  
**路径：** `Prototype/docs/ADR027_BR2_Two_Strategies.md`  
**性质：** 论文表述 / 架构边界 / 结果解释；不改代码、不改产品默认  
**红线：** 不以策略 A 修复策略 B，也不以策略 B 修复策略 A

---

## 1. 文档定位

本文用于统一 BR2 中两种 FEM–DEM 建模策略的论文表述、架构边界与结果解释。

核心原则：策略 A 与策略 B 在论文中是两条并列的方法路线，不做重要性排序，也不以其中一条去“修复”另一条的局限。

- 策略 A：全盘布球 + FEM 区 Proxy
- 策略 B：局部预分区 FEM–DEM + Projection

二者都应分别建立完整叙事链：

加载 → FEM/DEM 接口 → 颗粒相互作用 → Bond/Contact → 断裂与后处理。

产品交付与论文方法地位分开处理：ADR025 / D3 的默认交付形态可以保持策略 B 的局部 DEM 条带，但这不构成论文中 A 与 B 的价值排序。

---

## 2. 策略 A：全盘布球 + FEM 区 Proxy

### 2.1 基本构型

整个圆盘区域进行颗粒离散，FEM 与 DEM 在空间上共存：

```text
                Loading Plate
                     ↓
        ○ ○ ○ ○ ○ ○ ○ ○ ○
      ○ ○ ○ ○ ○ ○ ○ ○ ○ ○
    ○ ○ ○   FEM region   ○ ○ ○
    ○ ○ ○  + Proxy balls ○ ○ ○
    ○ ○ ○   DEM region   ○ ○ ○
      ○ ○ ○ ○ ○ ○ ○ ○ ○ ○
        ○ ○ ○ ○ ○ ○ ○ ○ ○
                     ↑
                Loading Plate
```

球覆盖整个试样，而不是只覆盖局部 DEM 条带。

FEM 区中的球不是独立自由 DEM，而是 Proxy particle：其运动受到 FEM 区域的约束/映射，用来承接统一的颗粒拓扑表示；局部破坏区则由 Free DEM 粒子承担离散破坏行为。

### 2.2 颗粒类型

```text
全盘粒子
├── FEM 区：Proxy
└── DEM 区：Free
```

因此，策略 A 的关键不是“整个圆盘都变成 DEM”，而是：

整个圆盘共享统一的颗粒几何覆盖，同时通过 Proxy 与 FEM 场保持联系。

### 2.3 FEM–粒子关系

FEM 区中的 Proxy 粒子与 FEM 网格建立约束/映射关系；Free DEM 粒子在 DEM 子域中参与颗粒相互作用和断裂。

### 2.4 颗粒–颗粒相互作用

颗粒对可以具有两类不同语义的相互作用：

**Contact**

表示几何接触后的普通颗粒相互作用，可包括法向接触、切向/摩擦等。它描述：

“两个颗粒发生接触时如何受力。”

**Bond**

表示颗粒之间的胶结/固体连接，可承担拉伸、剪切等，并依据断裂准则失效。它描述：

“两个颗粒之间是否存在固体连续性，以及何时断裂。”

因此 Bond 与 Contact 不是简单的二选一。在具体实现中，两者可以承担不同的物理职责；有 Bond 的颗粒对是否同时保留接触作用，应以具体 law / implementation contract 为准。

### 2.5 策略 A 的方法意义

策略 A 提供一种全域颗粒覆盖的 FEM–DEM 共存表达。其主要特征是：

- 整个圆盘都有颗粒几何覆盖；
- FEM 区以 Proxy 表示，不等同于自由 DEM；
- 局部破坏区可以由 Free DEM 承担离散裂纹演化；
- 加载边界天然面对完整的颗粒覆盖，几何处理相对直接。

论文中应把它作为一条独立方法路线完整讨论，而不是仅作为策略 B 的辅助基线。

---

## 3. 策略 B：局部预分区 FEM–DEM + Projection

### 3.1 基本构型

策略 B 采用预分区思想：远场保持纯 FEM，只在局部破坏/耦合区域布置 DEM 粒子。

```text
             Pure FEM         Local DEM        Pure FEM
        ┌────────────────┐ ┌──────────────┐ ┌────────────────┐
        │                │ │ ○ ○ ○ ○ ○ ○ │ │                │
        │                │ │ ○ ○ ○ ○ ○ ○ │ │                │
        │                │ │ ○ ○ ○ ○ ○ ○ │ │                │
        │                │ │ ○ ○ ○ ○ ○ ○ │ │                │
        └────────────────┘ └──────────────┘ └────────────────┘
                 ↑                 ↑
            FEM mesh        DEM particles
```

FEM 区没有粒子。这与策略 A 的全盘颗粒覆盖是根本区别。

### 3.2 Boundary DEM / ATTACH

策略 B 中，靠近 FEM 边界的 DEM 球可以通过投影建立 FEM–DEM 耦合。

ATTACH 具有三个叠加标签/语义：

1. 几何语义：球心向 FEM 边界三角面投影，并满足相应的几何条件后，获得耦合资格；
2. 耦合语义：该球参与独立于 DEM Bond 的 FEM–DEM 弹簧 / C2 耦合；
3. 图拓扑语义：这些球作为 DEM Bond 图的 hop=0 种子。

因此，ATTACH 不是一种第三类颗粒，也不是第二种 DEM；它是同一批边界颗粒上的耦合/拓扑标签集合。

### 3.3 Projection 关系

其基本关系为：

```text
FEM boundary face
        ↕
 Projection / ATTACH
        ↕
 Boundary DEM sphere
        ↕
 DEM internal Bond / Contact network
```

这条路径承担 FEM → DEM 与 DEM → FEM 的运动、力传递。

### 3.4 颗粒–颗粒相互作用

策略 B 同样具有两层颗粒相互作用：

```text
Particle pair
├── Contact：几何接触、法向/切向/摩擦
└── Bond：胶结、拉伸/剪切及断裂
```

其中 Contact 与 Bond 必须在论文中分开定义，不能把“接触”和“粘接”写成同一物理概念。

### 3.5 接口与材料断裂的边界

Projection / ATTACH 的主要职责是耦合传递，不应天然等价为材料裂纹面。

在当前研究架构中，连接到 hop=0 的耦合层采用 NEVER / 不参与材料断裂 的接口语义，以避免 FEM–DEM 传递界面先于 DEM 破坏域发生断裂。

因此应区分：

- FEM–DEM Interface → 主要负责耦合传递
- DEM internal Bond → 负责局部材料破坏与裂纹演化

### 3.6 策略 B 的方法意义

策略 B 的核心方法学价值是：

- 远场维持纯 FEM；
- 局部破坏区域由 DEM 表达；
- FEM 区无颗粒，避免全盘颗粒化；
- 无需在线 element→particle conversion；
- FEM–DEM 运动、力通过预定义 Projection/Interface 传递。

因此策略 B 是一种局部预分区的 FEM–DEM 共生耦合方法，与策略 A 属于不同的建模范式。

---

## 4. A 与 B 的本质区别

| 维度 | 策略 A：全盘 Proxy | 策略 B：局部 Projection |
|------|--------------------|-------------------------|
| 颗粒覆盖 | 整个圆盘 | 仅局部 DEM 区 |
| FEM 区是否有球 | 有，为 Proxy | 无 |
| DEM 自由粒子 | 局部破坏区 | 局部预分区区 |
| FEM–粒子关系 | Proxy / mapping | Projection / ATTACH |
| DEM 边界耦合 | Proxy–Free 等关系 | Boundary DEM → FEM surface |
| 加载几何 | 全盘粒子天然覆盖 | 加载端需设计 DEM–FEM 耦合入口 |
| 颗粒间相互作用 | Contact + Bond | Contact + Bond |
| 接口断裂语义 | 由具体 Proxy/Free 架构定义 | Coupling interface 与 DEM 内部破坏分离 |
| 方法学特点 | 全域颗粒覆盖的共存表达 | 局部预分区的共生耦合 |
| 论文地位 | 与 B 并列 | 与 A 并列 |
| 产品默认 | 不作排序判断 | ADR025/D3 当前默认条带形态 |

---

## 5. “Contact”和“Bond”的统一术语

论文中建议固定使用以下语言：

**Contact**

颗粒发生几何接触后产生的普通接触相互作用，用于法向/切向接触和摩擦等行为。

**Bond**

颗粒间预定义的胶结连接，用于表达固体连续性，并承担相应的拉伸/剪切承载及断裂。

**Bonded particle pair**

一个颗粒对可以同时具有 Contact 与 Bond 两类作用语义；两者是否在数值实现中同时保留，应由具体 interaction-law contract 决定。

因此不建议把颗粒相互作用简单写成：

“有接触颗粒”和“有粘接颗粒”两类颗粒。

更准确的说法是：

颗粒对可以同时具有接触作用与胶结作用，它们分别对应不同的力学语义。

当前实现合同（不改变论文术语）：策略 B 的 Projection 研究线默认 `PP_LAW_BOND_LED` + `PP_STATE_CONTACT_NEVER`；`Contact+Bond` 是已有能力开关，不是该线现行默认力学。

---

## 6. 两条策略的共同物理主线

尽管 A 与 B 的空间离散方式不同，两者都应遵循同一物理闭环：

```text
Loading
   ↓
FEM / DEM load transfer
   ↓
Particle interaction
   ├── Contact
   └── Bond
   ↓
Damage / Bond breaking
   ↓
Crack evolution
   ↓
Global response
```

区别只在于：

载荷如何进入局部颗粒域，以及 FEM 与颗粒如何在空间上共存/耦合。

因此后续比较 A/B 时，应优先比较：

- 弹性响应；
- 载荷传递；
- 断裂起始与演化；
- 计算规模与局部化能力；
- FEM–DEM 接口误差。

而不应把“全盘颗粒”本身当成优于“局部颗粒”，或反过来预设结论。

---

## 7. 论文与产品交付的边界

### 论文层面

A 与 B 是两条并列方法路线：

- 策略 A：全盘布球 + FEM Proxy
- 策略 B：局部预分区 FEM–DEM + Projection

论文可以分别介绍其理论、实现、验证和适用场景，并进行实验或算例对比。

### 产品 / ADR 层面

ADR025 / D3 当前默认交付形态仍然是：

远场纯 FEM + 局部 DEM 条带 + Projection/Interface

这只是工程交付与架构冻结的选择，不意味着论文中策略 B 的学术地位高于策略 A。

---

## 8. 当前研究状态

两条策略均应保留独立证据链：

```text
Strategy A
全盘布球
  ↓
Proxy / Free
  ↓
Contact + Bond
  ↓
加载 / 断裂 / 验证

Strategy B
局部布球
  ↓
Projection / ATTACH
  ↓
Contact + Bond
  ↓
加载 / 断裂 / 验证
```

二者互不拿来修复对方的架构问题。

当前 Projection 研究线中，加载传递的未收口问题仍属于 P5；这不改变策略 A 与策略 B 作为论文并列方法路线的定位。
