# -*- coding: utf-8 -*-
"""Generate Prototype/docs/阶段性汇报.html with embedded chart data."""
import json
import os

docs = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(docs, "report_chart_data.json"), encoding="utf-8") as f:
    data = json.load(f)
data_js = json.dumps(data, ensure_ascii=False, separators=(",", ":"))

# Split: HTML shell + inject DATA
head = r'''<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8" />
<meta name="viewport" content="width=device-width, initial-scale=1" />
<title>FEM–DEM 共生耦合 · 阶段性汇报</title>
<style>
:root {
  --bg: #f4f6f8;
  --paper: #ffffff;
  --ink: #1a2332;
  --muted: #5a6a7a;
  --line: #d0d7de;
  --accent: #0d6e6e;
  --accent-soft: #e6f3f3;
  --warm: #b35c1e;
  --ok: #1b7a4a;
  --fem: #2c5aa0;
  --dem: #c45c26;
  --shadow: 0 1px 3px rgba(26,35,50,.08);
  --radius: 10px;
  --max: 960px;
  --font: "Source Han Sans SC", "Noto Sans SC", "PingFang SC", "Microsoft YaHei", sans-serif;
  --mono: "Cascadia Code", "Consolas", monospace;
}
* { box-sizing: border-box; }
html { scroll-behavior: smooth; }
body {
  margin: 0;
  font-family: var(--font);
  color: var(--ink);
  background:
    radial-gradient(1200px 600px at 10% -10%, #dfe9ef 0%, transparent 55%),
    radial-gradient(900px 500px at 100% 0%, #e8efe8 0%, transparent 50%),
    var(--bg);
  line-height: 1.65;
  font-size: 16px;
}
a { color: var(--accent); }
header.hero {
  background: linear-gradient(145deg, #16324a 0%, #0d6e6e 70%, #1a8a6e 100%);
  color: #f2f7f7;
  padding: 3.2rem 1.25rem 2.6rem;
}
header.hero .wrap { max-width: var(--max); margin: 0 auto; }
header.hero .eyebrow {
  font-size: .85rem; letter-spacing: .08em; text-transform: uppercase;
  opacity: .85; margin-bottom: .6rem;
}
header.hero h1 {
  margin: 0 0 .75rem; font-size: clamp(1.6rem, 3.5vw, 2.25rem);
  font-weight: 700; line-height: 1.25;
}
header.hero p.lead {
  margin: 0; max-width: 42rem; font-size: 1.05rem; opacity: .92;
}
header.hero .meta {
  margin-top: 1.4rem; display: flex; flex-wrap: wrap; gap: .5rem .75rem;
  font-size: .85rem; opacity: .9;
}
header.hero .chip {
  background: rgba(255,255,255,.12); border: 1px solid rgba(255,255,255,.2);
  padding: .25rem .65rem; border-radius: 999px;
}
nav.toc {
  max-width: var(--max); margin: -1.1rem auto 0; padding: 0 1.25rem;
  position: relative; z-index: 2;
}
nav.toc ul {
  list-style: none; margin: 0; padding: .85rem 1rem;
  background: var(--paper); border-radius: var(--radius);
  box-shadow: var(--shadow); border: 1px solid var(--line);
  display: flex; flex-wrap: wrap; gap: .35rem .9rem;
  font-size: .9rem;
}
nav.toc a { text-decoration: none; color: var(--ink); }
nav.toc a:hover { color: var(--accent); }
main { max-width: var(--max); margin: 0 auto; padding: 1.75rem 1.25rem 4rem; }
section {
  background: var(--paper); border: 1px solid var(--line);
  border-radius: var(--radius); box-shadow: var(--shadow);
  padding: 1.5rem 1.4rem 1.6rem; margin-bottom: 1.35rem;
}
section h2 {
  margin: 0 0 1rem; font-size: 1.35rem;
  border-bottom: 2px solid var(--accent-soft); padding-bottom: .45rem;
}
section h3 { margin: 1.35rem 0 .55rem; font-size: 1.08rem; color: var(--accent); }
p { margin: .55rem 0; }
.muted { color: var(--muted); }
.triad {
  display: grid; gap: .85rem;
  grid-template-columns: repeat(3, 1fr);
  margin: 1rem 0 1.2rem;
}
@media (max-width: 780px) { .triad { grid-template-columns: 1fr; } }
.card {
  border: 1px solid var(--line); border-radius: 8px;
  padding: .85rem .95rem; background: #fafbfc;
}
.card .label {
  font-size: .72rem; font-weight: 700; letter-spacing: .06em;
  text-transform: uppercase; margin-bottom: .35rem;
}
.card.idea .label { color: var(--warm); }
.card.how .label { color: var(--fem); }
.card.out .label { color: var(--ok); }
.card p { margin: 0; font-size: .92rem; }
.diagram {
  margin: 1rem 0; padding: 1rem; background: #f7fafb;
  border: 1px dashed #b8c9d0; border-radius: 8px;
  font-family: var(--mono); font-size: .82rem; overflow-x: auto;
  white-space: pre; line-height: 1.45; color: #243447;
}
.schematic {
  display: flex; align-items: stretch; gap: 0; margin: 1rem 0;
  border-radius: 8px; overflow: hidden; border: 1px solid var(--line);
  min-height: 88px;
}
.schematic .blk {
  flex: 1; display: flex; flex-direction: column;
  align-items: center; justify-content: center; padding: .7rem .4rem;
  color: #fff; text-align: center; font-size: .88rem;
}
.schematic .blk strong { font-size: 1rem; }
.schematic .blk small { opacity: .9; font-size: .75rem; margin-top: .2rem; }
.schematic .fem { background: var(--fem); }
.schematic .dem { background: var(--dem); }
.schematic .arrow {
  width: 28px; background: #eef2f5; color: var(--muted);
  display: flex; align-items: center; justify-content: center;
  font-size: .75rem; writing-mode: vertical-rl;
}
.idea-list { margin: .5rem 0 0; padding: 0; list-style: none; }
.idea-list li {
  border-left: 3px solid var(--accent);
  padding: .65rem .85rem; margin: .55rem 0;
  background: var(--accent-soft); border-radius: 0 6px 6px 0;
}
.idea-list li strong { display: block; margin-bottom: .2rem; }
.idea-list li span { font-size: .92rem; color: #2a3848; }
.route {
  margin: .8rem 0 0; padding: 0; list-style: none;
  counter-reset: step;
}
.route li {
  position: relative; padding: .55rem .7rem .55rem 2.6rem;
  border-bottom: 1px solid var(--line); font-size: .93rem;
}
.route li:last-child { border-bottom: 0; }
.route li::before {
  counter-increment: step; content: counter(step);
  position: absolute; left: .4rem; top: .55rem;
  width: 1.55rem; height: 1.55rem; border-radius: 50%;
  background: var(--accent); color: #fff;
  font-size: .75rem; font-weight: 700;
  display: flex; align-items: center; justify-content: center;
}
.route li .tag {
  display: inline-block; font-size: .7rem; font-weight: 700;
  padding: .1rem .4rem; border-radius: 4px; margin-right: .35rem;
}
.tag.done { background: #d8f0e4; color: var(--ok); }
.tag.next { background: #fff0df; color: var(--warm); }
.tag.pend { background: #e8ecf0; color: var(--muted); }
.fig-grid {
  display: grid; gap: 1rem;
  grid-template-columns: repeat(2, 1fr);
  margin: 1rem 0;
}
@media (max-width: 700px) { .fig-grid { grid-template-columns: 1fr; } }
figure {
  margin: 0; background: #fafbfc; border: 1px solid var(--line);
  border-radius: 8px; overflow: hidden;
}
figure img { display: block; width: 100%; height: auto; background: #fff; }
figcaption {
  padding: .55rem .75rem .7rem; font-size: .82rem; color: var(--muted);
  border-top: 1px solid var(--line);
}
.chart-box {
  margin: 1rem 0; border: 1px solid var(--line); border-radius: 8px;
  padding: .75rem .85rem 1rem; background: #fff;
}
.chart-box h4 { margin: 0 0 .5rem; font-size: .95rem; font-weight: 600; }
.chart-box .note { font-size: .8rem; color: var(--muted); margin: .35rem 0 0; }
canvas { width: 100% !important; max-height: 280px; display: block; }
.metrics {
  display: grid; grid-template-columns: repeat(auto-fit, minmax(140px, 1fr));
  gap: .65rem; margin: 1rem 0;
}
.metric {
  background: var(--accent-soft); border-radius: 8px; padding: .7rem .8rem;
  text-align: center;
}
.metric .v {
  font-size: 1.25rem; font-weight: 700; color: var(--accent); font-family: var(--mono);
}
.metric .k { font-size: .75rem; color: var(--muted); margin-top: .15rem; }
.callout {
  background: #fff8ef; border: 1px solid #f0d9b8; border-radius: 8px;
  padding: .85rem 1rem; margin: 1rem 0; font-size: .93rem;
}
.callout strong { color: var(--warm); }
footer {
  max-width: var(--max); margin: 0 auto; padding: 0 1.25rem 2.5rem;
  font-size: .8rem; color: var(--muted);
}
.eq {
  font-family: var(--mono); background: #f0f4f7; padding: .15rem .4rem;
  border-radius: 4px; font-size: .88rem;
}
</style>
</head>
<body>

<header class="hero">
  <div class="wrap">
    <div class="eyebrow">Prototype 阶段性汇报 · ANSI C 显式动力学</div>
    <h1>FEM–DEM 共生耦合算法：从想法到可验证成果</h1>
    <p class="lead">
      把一根连续梁在数值上分成「有限元区 + 离散元区 + 有限元区」，
      用球（Sphere）和键（Bond）在两种方法之间传力，做到不依赖传统界面单元的显式耦合。
      本页按「想法 → 实现思路 → 落实成果」叙述，面向完全不懂本方向的读者。
    </p>
    <div class="meta">
      <span class="chip">Phase-1～3 算法核已冻结</span>
      <span class="chip">Benchmark 至 B3 PASS</span>
      <span class="chip">参数 kn = E × spacing 已冻结</span>
    </div>
  </div>
</header>

<nav class="toc">
  <ul>
    <li><a href="#s1">1. 一句话看懂研究</a></li>
    <li><a href="#s2">2. 球如何传力</a></li>
    <li><a href="#s3">3. 开发路线</a></li>
    <li><a href="#s4">4. 生成与堆积成果</a></li>
    <li><a href="#s5">5. 物理验证成果</a></li>
    <li><a href="#s6">6. 小结与下一步</a></li>
  </ul>
</nav>

<main>

<section id="s1">
  <h2>1. 一句话看懂这项研究</h2>
  <div class="triad">
    <div class="card idea">
      <div class="label">想法</div>
      <p>连续材料在计算机里可以同时用「网格单元」和「小球」描述；两者靠统一的弹簧键说话，而不是另造一层复杂界面。</p>
    </div>
    <div class="card how">
      <div class="label">实现思路</div>
      <p>FEM 区的球叫 Proxy（被网格带着走）；DEM 区的球叫 Free（自己按牛顿定律飞）。键算出力后：Free 用来积分，Proxy 上的力再映回网格节点。</p>
    </div>
    <div class="card out">
      <div class="label">落实成果</div>
      <p>已跑通映射、建键、共生循环；并用单轴拉伸、悬臂连续性、应力波穿越界面等算例通过验收。</p>
    </div>
  </div>

  <h3>几何图像：一根梁，三段分工</h3>
  <div class="schematic" aria-label="FEM-DEM-FEM 示意">
    <div class="blk fem"><strong>FEM</strong><small>四面体网格 + Proxy 球</small></div>
    <div class="arrow">界面键</div>
    <div class="blk dem"><strong>DEM</strong><small>Free 球 + 内部键</small></div>
    <div class="arrow">界面键</div>
    <div class="blk fem"><strong>FEM</strong><small>四面体网格 + Proxy 球</small></div>
  </div>
  <p class="muted">白话：左右像「固体有限元」，中间像「颗粒离散元」；中间与两边用键连着，力可以来回传。</p>

  <h3>每一步时间循环在干什么</h3>
  <div class="diagram">fem_step（更新网格）
  → proxy_update（Proxy 位置 = 形函数插值）
  → bond_compute_force（所有 ACTIVE 键算弹簧力）
  → dem_step（只积分 Free 球）
  → force_mapping（Proxy 反力 → 网格节点）</div>
</section>

<section id="s2">
  <h2>2. 球与球如何实现相互作用</h2>
  <p>本版<strong>不用碰撞接触</strong>传力。两球要有相互作用，必须先有一条键（Bond）。</p>
  <ul class="idea-list">
    <li>
      <strong>Idea 1 · 统一键通道</strong>
      <span>想法：一切球–球作用都走 Bond。实现：不写接触检测。成果：架构简单，第一版可冻结验证。</span>
    </li>
    <li>
      <strong>Idea 2 · 先邻居、后成键</strong>
      <span>想法：只给够近的球配对。实现：距离小于截断半径则候选；建键时记下原长 L0。成果：自动得到 DEM 内部键与界面键。</span>
    </li>
    <li>
      <strong>Idea 3 · ACTIVE 开关，运行时不看 Proxy/Free</strong>
      <span>想法：算力模块应「只认键、不认身份」。实现：Proxy–Proxy 标 INACTIVE；其余 ACTIVE。成果：同一套 <span class="eq">bond_compute_force</span> 服务全域。</span>
    </li>
    <li>
      <strong>Idea 4 · 法向线性弹簧</strong>
      <span>想法：键像弹簧。实现：<span class="eq">Fn = kn × (L − L0)</span>；拉为正、压为负。切向暂为 0。成果：B2 标定 <span class="eq">kn = E × spacing = 3×10⁸</span> 并冻结。</span>
    </li>
    <li>
      <strong>Idea 5 · 作用力–反作用力</strong>
      <span>想法：牛顿第三定律。实现：一端 +F、一端 −F，多键在球上累加。成果：L3/L4 映射与多键累加已通过单元验证。</span>
    </li>
    <li>
      <strong>Idea 6 · Free 积分 / Proxy 回传</strong>
      <span>想法：同一键力，角色不同用法不同。实现：DEM 只更新 Free；Proxy 力经形函数分到 Tet 节点。成果：S5 共生多步循环冻结。</span>
    </li>
    <li>
      <strong>Idea 7 · 可选断键</strong>
      <span>想法：拉力过大则键断。实现：Fn &gt; Ft → BROKEN，之后不再传力。成果：G6-5 断键流程已通；Benchmark 主线暂以不断裂连续性为主。</span>
    </li>
  </ul>
</section>

<section id="s3">
  <h2>3. 开发路线（做到哪一步）</h2>
  <p class="muted">总路线：先证明显式 FEM 核 → 再搭 Prototype（映射 / 生成 / DEM / 共生）→ 最后做物理 Benchmark。</p>

  <h3>Phase-0 基础：显式 FEM</h3>
  <ol class="route">
    <li><span class="tag done">F0</span>用最小网格跑通集中质量 + 中心差分，证明显式动力学核能转。</li>
    <li><span class="tag pend">F1–F4</span>单 Tet 弹性、纯 FEM 悬臂 / 应力波、本构扩展（进行中或规划）。</li>
  </ol>

  <h3>Phase-1：求解器核（映射与键力）— 已冻结</h3>
  <ol class="route">
    <li><span class="tag done">L1</span>一个 Tet 约束一个 Proxy。</li>
    <li><span class="tag done">L2</span>多 Tet 驱动一片 Constrained 场。</li>
    <li><span class="tag done">L3</span>Proxy–Free 键能算力并回传。</li>
    <li><span class="tag done">L4</span>一个 Proxy 上多根键的力正确累加。</li>
  </ol>

  <h3>Phase-2：生成器 + DEM — 已冻结</h3>
  <ol class="route">
    <li><span class="tag done">G1–G3</span>结构化生成、邻域建键、接到 DEM 求解器。</li>
    <li><span class="tag done">G4</span>随机堆积（采样 / RSA 防重叠 / 区域 API / 统计）。</li>
    <li><span class="tag done">G5</span>在 Tet 区域内自动填充 DEM 球。</li>
    <li><span class="tag done">G6</span>边界、波动、断键等 DEM 能力（碎片运动项已取消）。</li>
  </ol>

  <h3>Phase-3：共生耦合 — 已冻结</h3>
  <ol class="route">
    <li><span class="tag done">S1–S4</span>数据管道、批量 Proxy 更新、界面自动建键、自动力回传。</li>
    <li><span class="tag done">S5</span>单步 → 多步耦合循环，Phase-3 整体冻结。</li>
  </ol>

  <h3>Phase-4：物理 Benchmark</h3>
  <ol class="route">
    <li><span class="tag done">B2</span>单轴拉伸标定 kn，表观模量贴近连续体 E。</li>
    <li><span class="tag done">B2+</span>位移 / 应变 / 应力剖面对照杆理论。</li>
    <li><span class="tag done">B1R</span>悬臂重跑，主验证界面连续性（非 EB 精度）。</li>
    <li><span class="tag done">B3</span>应力波按 A→B→C 穿过 FEM–DEM–FEM。</li>
    <li><span class="tag next">B3+/B4/B5</span>波速定量、巴西劈裂、I 型裂纹（下一步）。</li>
  </ol>
</section>

<section id="s4">
  <h2>4. 落实成果 · 颗粒生成与区域填充</h2>
  <div class="triad">
    <div class="card idea">
      <div class="label">想法</div>
      <p>DEM 区不能手摆几百个球；要能在指定区域里自动、均匀、不重叠地生成。</p>
    </div>
    <div class="card how">
      <div class="label">实现思路</div>
      <p>均匀采样 → RSA 拒绝重叠 → 通用区域回调 → 统计邻居；再把填充接到 Tet 区域。</p>
    </div>
    <div class="card out">
      <div class="label">落实成果</div>
      <p>G4 / G5 图件已冻结；下方为仓库内原始 fig。</p>
    </div>
  </div>

  <div class="fig-grid">
    <figure>
      <img src="../Result/G4-1/fig/fig_g4_1_uniform_sampling.svg" alt="G4-1 均匀采样" />
      <figcaption>G4-1 均匀随机采样：先把球撒进区域。</figcaption>
    </figure>
    <figure>
      <img src="../Result/G4-2/fig/fig_g4_2_rsa.svg" alt="G4-2 RSA" />
      <figcaption>G4-2 RSA：拒绝重叠，得到可接受堆积。</figcaption>
    </figure>
    <figure>
      <img src="../Result/G4-3/fig/fig_g4_3_region_api.svg" alt="G4-3 区域 API" />
      <figcaption>G4-3 区域 API：同一套生成器可换不同形状区域。</figcaption>
    </figure>
    <figure>
      <img src="../Result/G4-4/fig/fig_g4_4_packing_stats.svg" alt="G4-4 统计" />
      <figcaption>G4-4 堆积统计：用邻居分布等检查生成质量。</figcaption>
    </figure>
  </div>
  <figure style="margin-top:1rem;">
    <img src="../Result/G5-4/fig/fig_g5_4_dem_fill.svg" alt="G5-4 DEM 填充" />
    <figcaption>G5-4：在 Tet 标记的 DEM 区域内自动填球——共生几何的前置成果。</figcaption>
  </figure>
</section>

<section id="s5">
  <h2>5. 落实成果 · 物理 Benchmark（CSV 曲线）</h2>
  <div class="callout">
    <strong>读图提示：</strong>
    曲线由 Result/*/curve/*.csv 抽样嵌入本页，离线可打开。
    关键参数已冻结：E = 60 GPa，ν = 0.20，ρ = 2000，spacing = 0.005 m，<strong>kn = 3×10⁸</strong>。
  </div>

  <h3>B2 单轴拉伸标定（想法：让 DEM 格子「看起来像」连续体模量）</h3>
  <div class="triad">
    <div class="card idea"><div class="label">想法</div><p>弹簧刚度 kn 选对了，整根杆的表观杨氏模量才接近材料 E。</p></div>
    <div class="card how"><div class="label">实现</div><p>取 kn = E × spacing，端部加载，读尖端位移与 E_app。</p></div>
    <div class="card out"><div class="label">成果</div><p>ux 误差 0.81%，E_app 误差约 0.82%，PASS 并冻结 kn。</p></div>
  </div>
  <div class="metrics">
    <div class="metric"><div class="v">0.81%</div><div class="k">尖端 ux 相对误差</div></div>
    <div class="metric"><div class="v">0.82%</div><div class="k">E_app 相对误差</div></div>
    <div class="metric"><div class="v">3e8</div><div class="k">冻结 kn (N/m)</div></div>
  </div>
  <div class="chart-box">
    <h4>B2 / B2+ · 尖端位移加载历程</h4>
    <canvas id="chart_b2_tip" height="240"></canvas>
    <p class="note">数据：Result/B2plus/curve/tip_history.csv（抽样）。虚线为解析参考 ux_ref = FL/(EA)。</p>
  </div>

  <h3>B2+ 剖面验证（想法：不止看尖端，整根杆的 u/ε/σ 都要对）</h3>
  <div class="triad">
    <div class="card idea"><div class="label">想法</div><p>若耦合正确，沿杆长的位移应接近直线，应变、应力应接近常值。</p></div>
    <div class="card how"><div class="label">实现</div><p>平面插值取 u(x)；ε≈du/dx；σ=Eε；与一维杆理论比。</p></div>
    <div class="card out"><div class="label">成果</div><p>u rms 2.51%，ε/σ rms 4.78%，尖端 0.81%。</p></div>
  </div>
  <div class="metrics">
    <div class="metric"><div class="v">2.51%</div><div class="k">u(x) RMS</div></div>
    <div class="metric"><div class="v">4.78%</div><div class="k">ε / σ RMS</div></div>
    <div class="metric"><div class="v">PASS</div><div class="k">B2+ 验收</div></div>
  </div>
  <div class="chart-box">
    <h4>B2+ · 轴向位移剖面 u(x)</h4>
    <canvas id="chart_ux" height="240"></canvas>
    <p class="note">实线：解析 u=Fx/(EA)；圆点：共生结果。区间含 FEM | DEM | FEM。</p>
  </div>
  <div class="chart-box">
    <h4>B2+ · 应变与应力剖面</h4>
    <canvas id="chart_eps_sig" height="240"></canvas>
    <p class="note">数据：eps_profile.csv / sig_profile.csv。应力按 σ/1e9 与应变同图对照。</p>
  </div>

  <h3>B1R 悬臂连续性（想法：界面不该「撕开」）</h3>
  <div class="triad">
    <div class="card idea"><div class="label">想法</div><p>论文主诉求是界面位移连续，而不是死盯欧拉梁尖端精度。</p></div>
    <div class="card how"><div class="label">实现</div><p>用 B2 冻结的 kn 重跑悬臂；检查跨界面跳变 jump。</p></div>
    <div class="card out"><div class="label">成果</div><p>jump_max/|tip| ≈ 2.5%（容差 25%），连续性 PASS。</p></div>
  </div>
  <div class="chart-box">
    <h4>B1R · 尖端挠度历程（相对 EB 参考）</h4>
    <canvas id="chart_b1r" height="240"></canvas>
    <p class="note">主结论看连续性；与 EB 的偏差作 soft 报告（网格锁定 + DEM 格子效应）。</p>
  </div>

  <h3>B3 应力波穿越界面（想法：波动应能「穿过」中间 DEM 段）</h3>
  <div class="triad">
    <div class="card idea"><div class="label">想法</div><p>若共生界面数值上是断的，波到 DEM 就会停或乱跳。</p></div>
    <div class="card how"><div class="label">实现</div><p>左端半正弦脉冲；在 A（左 FEM）、B（DEM）、C（右 FEM）放探针。</p></div>
    <div class="card out"><div class="label">成果</div><p>到达步 63→198→308（A→B→C）；界面键保持 ACTIVE；PASS。</p></div>
  </div>
  <div class="metrics">
    <div class="metric"><div class="v">63 / 198 / 308</div><div class="k">探针到达步 A/B/C</div></div>
    <div class="metric"><div class="v">ACTIVE</div><div class="k">界面键状态</div></div>
    <div class="metric"><div class="v">PASS</div><div class="k">B3 主声明</div></div>
  </div>
  <div class="chart-box">
    <h4>B3 · 三探针位移时程（波从左到右）</h4>
    <canvas id="chart_b3" height="260"></canvas>
    <p class="note">数据：probe_left / mid / right.csv（抽样）。竖线示意到达时刻。窗比 T/R 仅作辅助诊断。</p>
  </div>
</section>

<section id="s6">
  <h2>6. 小结与下一步</h2>
  <div class="triad">
    <div class="card idea">
      <div class="label">想法已落地</div>
      <p>用统一 Bond 连接 Proxy / Free，实现无传统界面单元的显式 FEM–DEM 共生。</p>
    </div>
    <div class="card how">
      <div class="label">实现已冻结</div>
      <p>Solver Core（L1–L4）、Generator（G1–G5）、DEM（G6）、Symbiotic（S1–S5）形成可回归的证据链。</p>
    </div>
    <div class="card out">
      <div class="label">验证已过关</div>
      <p>B2 / B2+ / B1R / B3 在冻结 kn 下 PASS；可视化与 CSV 证据齐备。</p>
    </div>
  </div>
  <p><strong>下一步（建议顺序）：</strong> B3+ 定量波速 → B4 巴西劈裂 → B5 I 型裂纹；同时补强 Phase-0 的 F1–F3 作为 FEM 自身正确性旁证。</p>
</section>

</main>

<footer>
  数据源：Prototype/Result/{G4-*,G5-4,B2,B2plus,B1R,B3}。
  本页为阶段性汇报材料，图表为抽样展示；完整曲线见各算例 curve/ 与 log/report.txt。
  文件：Prototype/docs/阶段性汇报.html
</footer>

<script>
const DATA = '''

tail = r''';

function niceRange(min, max, pad) {
  if (min === max) { min -= 1; max += 1; }
  const d = max - min;
  return [min - d * pad, max + d * pad];
}

function drawChart(canvasId, series, opts) {
  const canvas = document.getElementById(canvasId);
  if (!canvas) return;
  const dpr = window.devicePixelRatio || 1;
  const cssW = canvas.clientWidth || 800;
  const cssH = opts.height || 240;
  canvas.width = Math.floor(cssW * dpr);
  canvas.height = Math.floor(cssH * dpr);
  const ctx = canvas.getContext('2d');
  ctx.setTransform(dpr, 0, 0, dpr, 0, 0);

  const pad = { l: 58, r: 16, t: 16, b: 36 };
  const W = cssW, H = cssH;
  const plotW = W - pad.l - pad.r;
  const plotH = H - pad.t - pad.b;

  let xmin = Infinity, xmax = -Infinity, ymin = Infinity, ymax = -Infinity;
  series.forEach(s => {
    s.x.forEach((x, i) => {
      const y = s.y[i];
      if (!isFinite(x) || !isFinite(y)) return;
      if (x < xmin) xmin = x; if (x > xmax) xmax = x;
      if (y < ymin) ymin = y; if (y > ymax) ymax = y;
    });
  });
  [xmin, xmax] = niceRange(xmin, xmax, 0.02);
  [ymin, ymax] = niceRange(ymin, ymax, 0.08);

  const xmap = x => pad.l + (x - xmin) / (xmax - xmin) * plotW;
  const ymap = y => pad.t + (1 - (y - ymin) / (ymax - ymin)) * plotH;

  ctx.fillStyle = '#fff';
  ctx.fillRect(0, 0, W, H);
  ctx.strokeStyle = '#e6ebf0';
  ctx.lineWidth = 1;
  for (let i = 0; i <= 4; i++) {
    const yy = pad.t + plotH * i / 4;
    ctx.beginPath(); ctx.moveTo(pad.l, yy); ctx.lineTo(W - pad.r, yy); ctx.stroke();
  }

  ctx.strokeStyle = '#9aa7b5';
  ctx.beginPath();
  ctx.moveTo(pad.l, pad.t);
  ctx.lineTo(pad.l, H - pad.b);
  ctx.lineTo(W - pad.r, H - pad.b);
  ctx.stroke();

  ctx.fillStyle = '#5a6a7a';
  ctx.font = '11px sans-serif';
  ctx.textAlign = 'center';
  ctx.fillText(opts.xlabel || '', W / 2, H - 8);
  ctx.save();
  ctx.translate(14, H / 2);
  ctx.rotate(-Math.PI / 2);
  ctx.fillText(opts.ylabel || '', 0, 0);
  ctx.restore();

  ctx.textAlign = 'right';
  ctx.textBaseline = 'middle';
  for (let i = 0; i <= 4; i++) {
    const y = ymin + (ymax - ymin) * (1 - i / 4);
    const yy = pad.t + plotH * i / 4;
    let label = y.toExponential(1);
    if (Math.abs(y) >= 0.001 && Math.abs(y) < 1000) label = y.toPrecision(3);
    ctx.fillText(label, pad.l - 6, yy);
  }
  ctx.textAlign = 'center';
  ctx.textBaseline = 'top';
  for (let i = 0; i <= 4; i++) {
    const x = xmin + (xmax - xmin) * i / 4;
    const xx = pad.l + plotW * i / 4;
    let label = x.toExponential(1);
    if (Math.abs(x) >= 0.001 && Math.abs(x) < 1000) label = x.toPrecision(3);
    ctx.fillText(label, xx, H - pad.b + 6);
  }

  if (opts.vlines) {
    opts.vlines.forEach(v => {
      const xx = xmap(v.x);
      ctx.strokeStyle = v.color || '#bbb';
      ctx.setLineDash([4, 3]);
      ctx.beginPath(); ctx.moveTo(xx, pad.t); ctx.lineTo(xx, H - pad.b); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = v.color || '#888';
      ctx.textAlign = 'center';
      ctx.fillText(v.label || '', xx, pad.t + 10);
    });
  }

  series.forEach(s => {
    ctx.strokeStyle = s.color || '#0d6e6e';
    ctx.lineWidth = s.width || 2;
    ctx.setLineDash(s.dash || []);
    ctx.beginPath();
    let started = false;
    for (let i = 0; i < s.x.length; i++) {
      const X = xmap(s.x[i]), Y = ymap(s.y[i]);
      if (!started) { ctx.moveTo(X, Y); started = true; }
      else ctx.lineTo(X, Y);
    }
    ctx.stroke();
    ctx.setLineDash([]);
    if (s.dots) {
      ctx.fillStyle = s.color || '#0d6e6e';
      for (let i = 0; i < s.x.length; i++) {
        ctx.beginPath();
        ctx.arc(xmap(s.x[i]), ymap(s.y[i]), 2.5, 0, Math.PI * 2);
        ctx.fill();
      }
    }
  });

  if (opts.legend) {
    let lx = pad.l + 8, ly = pad.t + 8;
    ctx.font = '12px sans-serif';
    opts.legend.forEach((name, i) => {
      const s = series[i];
      if (!s) return;
      ctx.strokeStyle = s.color;
      ctx.lineWidth = 2;
      ctx.setLineDash(s.dash || []);
      ctx.beginPath(); ctx.moveTo(lx, ly + 5); ctx.lineTo(lx + 18, ly + 5); ctx.stroke();
      ctx.setLineDash([]);
      ctx.fillStyle = '#1a2332';
      ctx.textAlign = 'left';
      ctx.textBaseline = 'middle';
      ctx.fillText(name, lx + 24, ly + 5);
      lx += ctx.measureText(name).width + 48;
    });
  }
}

function renderAll() {
  const tip = DATA.b2plus_tip;
  drawChart('chart_b2_tip', [
    { x: tip.t, y: tip.ux, color: '#0d6e6e', width: 2 },
    { x: tip.t, y: tip.ux_ref, color: '#888', width: 1.5, dash: [6, 4] }
  ], { xlabel: 'time (s)', ylabel: 'ux (m)', legend: ['共生尖端 ux', '解析 ux_ref'], height: 240 });

  const ux = DATA.ux_profile;
  drawChart('chart_ux', [
    { x: ux.x, y: ux.analytic, color: '#5a6a7a', width: 2, dash: [5, 4] },
    { x: ux.x, y: ux.symbiotic, color: '#0d6e6e', width: 2, dots: true }
  ], { xlabel: 'x (m)', ylabel: 'u (m)', legend: ['解析', '共生'], height: 240 });

  const eps = DATA.eps_profile, sig = DATA.sig_profile;
  const sigScale = 1e-9;
  drawChart('chart_eps_sig', [
    { x: eps.x, y: eps.analytic, color: '#2c5aa0', width: 2, dash: [5, 4] },
    { x: eps.x, y: eps.symbiotic, color: '#2c5aa0', width: 2, dots: true },
    { x: sig.x, y: sig.analytic.map(v => v * sigScale), color: '#c45c26', width: 2, dash: [5, 4] },
    { x: sig.x, y: sig.symbiotic.map(v => v * sigScale), color: '#c45c26', width: 2, dots: true }
  ], {
    xlabel: 'x (m)',
    ylabel: 'ε  |  σ/1e9',
    legend: ['ε 解析', 'ε 共生', 'σ/1e9 解析', 'σ/1e9 共生'],
    height: 240
  });

  const b1 = DATA.b1r_tip;
  drawChart('chart_b1r', [
    { x: b1.t, y: b1.uz, color: '#0d6e6e', width: 2 },
    { x: b1.t, y: b1.uz_EB, color: '#888', width: 1.5, dash: [6, 4] }
  ], { xlabel: 'time (s)', ylabel: 'uz (m)', legend: ['共生 uz_tip', 'EB 参考'], height: 240 });

  const A = DATA.b3_probes.A, B = DATA.b3_probes.B, C = DATA.b3_probes.C;
  const arr = DATA.b3_probes.arrival;
  drawChart('chart_b3', [
    { x: A.t, y: A.ux, color: '#2c5aa0', width: 1.8 },
    { x: B.t, y: B.ux, color: '#c45c26', width: 1.8 },
    { x: C.t, y: C.ux, color: '#0d6e6e', width: 1.8 }
  ], {
    xlabel: 'time (s)',
    ylabel: 'ux (m)',
    legend: ['探针 A (左FEM)', '探针 B (DEM)', '探针 C (右FEM)'],
    height: 260,
    vlines: [
      { x: arr.tA, label: 'A', color: '#2c5aa0' },
      { x: arr.tB, label: 'B', color: '#c45c26' },
      { x: arr.tC, label: 'C', color: '#0d6e6e' }
    ]
  });
}

window.addEventListener('load', renderAll);
window.addEventListener('resize', function () {
  clearTimeout(window.__r);
  window.__r = setTimeout(renderAll, 150);
});
</script>
</body>
</html>
'''

out_path = os.path.join(docs, "阶段性汇报.html")
with open(out_path, "w", encoding="utf-8") as f:
    f.write(head)
    f.write(data_js)
    f.write(tail)

print("Wrote", out_path)
print("size", os.path.getsize(out_path))
