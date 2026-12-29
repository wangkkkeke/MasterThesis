# -*- coding: utf-8 -*-
"""Publication figures for thesis §4.2 cantilever (Fig 4-2/4-3/4-4)."""
from __future__ import print_function
import csv
import os
import sys
import numpy as np

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
from mpl_toolkits.axes_grid1.inset_locator import inset_axes

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
FIG_DIR = os.path.join(ROOT, 'Result', 'F2', 'figure')
DATA = os.path.join(FIG_DIR, 'fig4_3_load_disp.csv')
SETTLED_CSV = os.path.join(FIG_DIR, 'fig4_3_settled_point.csv')
TIME_CSV = os.path.join(FIG_DIR, 'fig4_4_uz_time_aligned.csv')
ABQ_CSV = os.path.join(ROOT, 'Result', 'F2', 'abaqus_ref', 'tip_history.csv')
VTK0 = os.path.join(ROOT, 'output', 'cantilever_wbs41_00000.vtk')
VTKF = os.path.join(ROOT, 'output', 'cantilever_wbs41_final.vtk')

# Fallback if settled CSV missing (compare_abaqus.txt)
PROTO_SETTLED_MM_FB = -6.745817
ABQ_PEAK_MM_FB = -6.833047
ABQ_FINAL_MM_FB = -6.816046
EB_MM = -533.333333

DEFORM_SCALE = 150.0  # display-only exaggeration for Fig 4-2(b)
ACCEPT_ERR_PCT = 10.0

rcParams.update({
    'font.sans-serif': ['SimSun', 'Microsoft YaHei', 'Arial Unicode MS', 'DejaVu Sans'],
    'axes.unicode_minus': False,
    'font.size': 10,
    'axes.labelsize': 11,
    'axes.titlesize': 11,
    'legend.fontsize': 8.5,
    'xtick.labelsize': 9,
    'ytick.labelsize': 9,
    'lines.linewidth': 1.6,
    'axes.linewidth': 0.8,
    'grid.linewidth': 0.5,
    'grid.alpha': 0.35,
    'figure.facecolor': 'white',
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})

COL_PROTO = '#1f4e79'
COL_ABQ = '#c0392b'
COL_EB = '#7f8c8d'
COL_GHOST = '#95a5a6'


def read_vtk_unstructured(path):
    pts, cells = [], []
    with open(path, 'r') as fp:
        lines = [ln.strip() for ln in fp if ln.strip()]
    i = 0
    while i < len(lines):
        if lines[i].startswith('POINTS'):
            n = int(lines[i].split()[1])
            i += 1
            for _ in range(n):
                pts.append([float(x) for x in lines[i].split()])
                i += 1
            continue
        if lines[i].startswith('CELLS'):
            nc = int(lines[i].split()[1])
            i += 1
            for _ in range(nc):
                tok = [int(x) for x in lines[i].split()]
                cells.append(tok[1:1 + tok[0]])
                i += 1
            continue
        i += 1
    return np.array(pts, dtype=float), cells


def boundary_edges(cells):
    edge_count = {}
    for cell in cells:
        if len(cell) != 4:
            continue
        a, b, c, d = cell
        for e in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)):
            key = tuple(sorted(e))
            edge_count[key] = edge_count.get(key, 0) + 1
    return [e for e, cnt in edge_count.items() if cnt == 1]


def exaggerate_deform(p0, pf, scale):
    disp = pf - p0
    out = p0.copy()
    out[:, 0] = p0[:, 0] + scale * disp[:, 0]
    out[:, 2] = p0[:, 2] + scale * disp[:, 2]
    return out


def plot_xz_wireframe(ax, points, cells, color, lw=0.45, alpha=1.0):
    edges = boundary_edges(cells)
    for i, j in edges:
        xs = [points[i, 0], points[j, 0]]
        zs = [points[i, 2], points[j, 2]]
        ax.plot(xs, zs, color=color, lw=lw, alpha=alpha, solid_capstyle='round')
    x = points[:, 0]
    z = points[:, 2]
    pad_x = 0.02 * np.ptp(x)
    pad_z = max(0.002, 0.15 * np.ptp(z))
    ax.set_xlim(x.min() - pad_x, x.max() + pad_x)
    ax.set_ylim(z.min() - pad_z, z.max() + pad_z)
    ax.set_aspect('equal', adjustable='box')
    ax.set_xlabel('x / m')
    ax.set_ylabel('z / m')


def fig4_2():
    p0, c0 = read_vtk_unstructured(VTK0)
    pf, cf = read_vtk_unstructured(VTKF)
    p_exag = exaggerate_deform(p0, pf, DEFORM_SCALE)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 3.8))

    plot_xz_wireframe(ax1, p0, c0, color='#2c3e50', lw=0.5)
    ax1.set_title('(a) 初始网格（Prototype，XZ 侧视）', pad=8)

    plot_xz_wireframe(ax2, p0, c0, color=COL_GHOST, lw=0.35, alpha=0.55)
    plot_xz_wireframe(ax2, p_exag, cf, color=COL_PROTO, lw=0.55)
    ax2.set_title('(b) 变形网格 t=0.5 s（位移放大 %g×，仅示意）' % DEFORM_SCALE,
                  pad=8)
    ax2.plot([], [], color=COL_GHOST, lw=1.0, label='初始形线')
    ax2.plot([], [], color=COL_PROTO, lw=1.0, label='变形后')
    ax2.legend(loc='lower right', frameon=True, framealpha=0.92)

    fig.suptitle('图4-2  悬臂梁 C3D4 有限元模型（117 节点，240 单元；Abaqus 同拓扑）',
                 fontsize=12, y=1.02)
    out = os.path.join(FIG_DIR, 'fig4_2_mesh')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def load_settled():
    proto_mm = PROTO_SETTLED_MM_FB
    abq_peak_mm = ABQ_PEAK_MM_FB
    abq_final_mm = ABQ_FINAL_MM_FB
    if not os.path.isfile(SETTLED_CSV):
        return proto_mm, abq_peak_mm, abq_final_mm
    rows = {}
    with open(SETTLED_CSV, 'r') as fp:
        for row in csv.DictReader(fp):
            rows[row['source']] = row
    if 'prototype' in rows:
        proto_mm = float(rows['prototype']['tip_Uz_m']) * 1000.0
    if 'abaqus' in rows:
        abq_peak_mm = float(rows['abaqus']['tip_Uz_m']) * 1000.0
    abq_t, abq_u = load_abq_native()
    if abq_u:
        abq_final_mm = abq_u[-1]
    return proto_mm, abq_peak_mm, abq_final_mm


def load_ld():
    proto_f, proto_u, abq_f, abq_u = [], [], [], []
    with open(DATA, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            f = float(row['Fz_N'])
            u = float(row['tip_Uz_m']) * 1000.0
            if row['source'] == 'prototype':
                proto_f.append(f)
                proto_u.append(u)
            else:
                abq_f.append(f)
                abq_u.append(u)
    return proto_f, proto_u, abq_f, abq_u


def load_abq_native():
    t_ms, uz_mm = [], []
    with open(ABQ_CSV, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            t_ms.append(float(row['time']) * 1000.0)
            uz_mm.append(float(row['tip_Uz']) * 1000.0)
    return t_ms, uz_mm


def fig4_3():
    pf, pu, af, au = load_ld()
    proto_mm, abq_peak_mm, _ = load_settled()
    fig, ax = plt.subplots(figsize=(5.4, 4.2))
    ax.plot(pf, pu, '-', color=COL_PROTO, alpha=0.55, lw=1.0,
            label='Prototype（时程采样）', zorder=2)
    ax.plot(af, au, 'o-', color=COL_ABQ, markersize=3.5, markevery=1,
            label='Abaqus Explicit', zorder=3)
    ax.plot(-80.0, proto_mm, '*', color=COL_PROTO, markersize=12,
            markeredgecolor='white', markeredgewidth=0.6, zorder=4,
            label='Prototype 峰值（0.5 s）')
    ax.axhline(EB_MM, color=COL_EB, ls='--', lw=1.2,
               label='Euler-Bernoulli（线弹性参考）', zorder=1)
    ax.set_xlabel('端部荷载 $F_z$ / N')
    ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
    ax.set_title('图4-3  梁端荷载-位移曲线对比')
    ax.legend(loc='lower left', frameon=True, framealpha=0.92, fontsize=7.5)
    ax.grid(True)
    ax.set_xlim(-82, 2)
    ax.set_ylim(-580, 20)

    axins = inset_axes(ax, width='36%', height='36%', loc='upper right',
                       bbox_to_anchor=(0, 0, 1, 1), bbox_transform=ax.transAxes,
                       borderpad=2.0)
    axins.plot(af, au, 'o-', color=COL_ABQ, markersize=2.5, lw=1.2)
    axins.plot(-80.0, proto_mm, '*', color=COL_PROTO, markersize=9)
    axins.set_xlim(-82, -70)
    axins.set_ylim(-7.2, -6.4)
    axins.set_xticks([-80, -75])
    axins.set_yticks([-6.4, -6.8, -7.2])
    axins.tick_params(labelsize=7)
    axins.grid(True, alpha=0.4)
    axins.set_title('稳态峰值区', fontsize=8, pad=3)

    out = os.path.join(FIG_DIR, 'fig4_3_load_disp')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def load_time_series():
    t, up, ua = [], [], []
    with open(TIME_CSV, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            t.append(float(row['time_s']) * 1000.0)
            up.append(float(row['Uz_prototype_m']) * 1000.0)
            ua.append(float(row['Uz_abaqus_interp_m']) * 1000.0)
    return t, up, ua


def fig4_4():
    t, up, ua_interp = load_time_series()
    abq_t, abq_u = load_abq_native()
    proto_mm, abq_peak_mm, abq_final_mm = load_settled()
    t_end = max(t) if t else 0.0
    full_run = t_end >= 400.0

    if full_run:
        fig, ax = plt.subplots(figsize=(5.8, 4.0))
        ax.plot(t, up, '-', color=COL_PROTO, lw=1.2,
                label='Prototype（0.5 s）', zorder=2)
        ax.plot(abq_t, abq_u, 'o--', color=COL_ABQ, markersize=4.0, lw=1.1,
                label='Abaqus（22 帧）', zorder=3)
        ax.axhline(EB_MM, color=COL_EB, ls=':', lw=1.0, label='EB 理论')
        ax.set_xlabel('时间 $t$ / ms')
        ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
        ax.set_title('图4-4  梁端位移时程（Prototype vs Abaqus）')
        ax.legend(loc='lower right', frameon=True, framealpha=0.92)
        ax.grid(True)
        ax.set_xlim(0, 500)
    else:
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10.5, 3.8))
        ax1.plot(t, up, '-', color=COL_PROTO, lw=1.4)
        ax1.set_xlabel('时间 $t$ / ms')
        ax1.set_ylabel('梁端竖向位移 $u_z$ / mm')
        ax1.set_title('(a) Prototype（短输出）')
        ax1.grid(True)
        ax1.set_xlim(0, max(t))
        ax2.plot(abq_t, abq_u, 'o-', color=COL_ABQ, markersize=4.0, lw=1.2)
        ax2.set_xlabel('时间 $t$ / ms')
        ax2.set_ylabel('梁端竖向位移 $u_z$ / mm')
        ax2.set_title('(b) Abaqus 0.5 s')
        ax2.grid(True)
        ax2.set_xlim(0, 500)
        fig.suptitle('图4-4  梁端位移时程', fontsize=12, y=1.02)

    out = os.path.join(FIG_DIR, 'fig4_4_uz_time')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)

    # Peak-region zoom OR settled bars
    if full_run:
        fig, ax = plt.subplots(figsize=(5.8, 4.0))
        t_min, t_max = 80.0, 170.0
        mask = [(t_min <= ti <= t_max) for ti in t]
        ax.plot([ti for ti, m in zip(t, mask) if m],
                [v for v, m in zip(up, mask) if m],
                '-', color=COL_PROTO, label='Prototype')
        abq_mask = [(t_min <= ti <= t_max) for ti in abq_t]
        ax.plot([ti for ti, m in zip(abq_t, abq_mask) if m],
                [v for v, m in zip(abq_u, abq_mask) if m],
                'o--', color=COL_ABQ, markersize=5.0, label='Abaqus')
        ax.set_xlabel('时间 $t$ / ms')
        ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
        ax.set_title('图4-4（局部）  峰值段 80–170 ms')
        ax.legend(loc='lower right')
        ax.grid(True)
        ax.set_ylim(-7.2, -6.4)
    else:
        labels = ['Prototype\n峰值', 'Abaqus\n峰值', 'Abaqus\n终值']
        vals = [proto_mm, abq_peak_mm, abq_final_mm]
        colors = [COL_PROTO, COL_ABQ, '#e67e73']
        fig, ax = plt.subplots(figsize=(5.8, 4.0))
        xpos = np.arange(3)
        ax.bar(xpos, vals, color=colors, width=0.55)
        ax.set_xticks(xpos)
        ax.set_xticklabels(labels)
        ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
        ax.set_title('图4-4（局部）  稳态位移对比')
        ax.set_ylim(-7.2, -6.4)
        ax.grid(True, axis='y')
        peak_err = 100.0 * (proto_mm - abq_peak_mm) / abs(abq_peak_mm)
        ax.text(0.98, 0.95, '峰值相对误差 %.2f%%' % abs(peak_err),
                transform=ax.transAxes, ha='right', va='top', fontsize=9,
                bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#cccccc', alpha=0.9))

    outz = os.path.join(FIG_DIR, 'fig4_4_uz_time_zoom')
    fig.savefig(outz + '.png')
    fig.savefig(outz + '.pdf')
    plt.close(fig)


def fig4_4_rel_err():
    proto_mm, abq_peak_mm, abq_final_mm = load_settled()
    peak_err = 100.0 * (proto_mm - abq_peak_mm) / abs(abq_peak_mm)
    final_err = 100.0 * (proto_mm - abq_final_mm) / abs(abq_final_mm)

    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.6))

    ax = axes[0]
    labels = ['vs Abaqus 峰值', 'vs Abaqus 终值']
    errs = [peak_err, final_err]
    bars = ax.bar(labels, errs, color=[COL_PROTO, '#5d8aa8'], width=0.45, zorder=3)
    ax.axhline(ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.2,
               label='阈值 %g%%' % ACCEPT_ERR_PCT)
    ax.axhline(-ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.2)
    ax.set_ylabel('相对误差 / %')
    ax.set_title('(a) 稳态标量误差')
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, axis='y')
    for b, e in zip(bars, errs):
        ax.text(b.get_x() + b.get_width() / 2, e + 0.12, '%.2f%%' % e,
                ha='center', va='bottom', fontsize=9)

    ax2 = axes[1]
    t, up, ua = load_time_series()
    err_t, err_pct = [], []
    for ti, u_p, u_a in zip(t, up, ua):
        if ti < 25.0 or abs(u_a) < 1e-9:
            continue
        err_t.append(ti)
        err_pct.append(100.0 * (u_p - u_a) / abs(u_a))
    if err_t:
        ax2.plot(err_t, err_pct, '-', color=COL_PROTO, lw=1.2)
        ax2.axhline(ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.0)
        ax2.axhline(-ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.0)
        ax2.set_xlabel('时间 $t$ / ms')
        ax2.set_ylabel('相对误差 / %')
        ax2.set_title('(b) 时程误差（$t \\geq 25$ ms）')
        ax2.grid(True)
    else:
        ax2.text(0.5, 0.5, '无重叠时程数据', ha='center', va='center',
                 transform=ax2.transAxes)

    fig.suptitle('图4-4b  Prototype 相对 Abaqus 误差（Acceptance A）', y=1.02)
    out = os.path.join(FIG_DIR, 'fig4_4_rel_err')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    fig4_2()
    fig4_3()
    fig4_4()
    fig4_4_rel_err()
    print('[plot_fig42] saved PNG+PDF to', FIG_DIR)
    for name in ('fig4_2_mesh', 'fig4_3_load_disp', 'fig4_4_uz_time',
                 'fig4_4_uz_time_zoom', 'fig4_4_rel_err'):
        print(' ', name + '.png / .pdf')
    return 0


if __name__ == '__main__':
    sys.exit(main())
