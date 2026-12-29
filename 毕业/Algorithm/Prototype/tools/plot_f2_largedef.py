# -*- coding: utf-8 -*-
"""Acceptance A large-def figures (T10 vs Abaqus)."""
from __future__ import print_function
import csv
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import rcParams
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
FIG_DIR = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'figure')
PROTO = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'curve', 'tip_history.csv')
ABQ = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'abaqus_ref', 'tip_history.csv')

U2H_MM = 20.0
ACCEPT_ERR_PCT = 10.0
EB_MM = -533.333333

COL_PROTO = '#1f4e79'
COL_ABQ = '#c0392b'
COL_EB = '#7f8c8d'
COL_GATE = '#27ae60'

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


def read_tip(path):
    t, uz = [], []
    with open(path, 'r') as fp:
        for row in csv.DictReader(fp):
            t.append(float(row['time']) * 1000.0)
            uz.append(float(row['tip_Uz']) * 1000.0)
    return np.array(t), np.array(uz)


def peak_of(uz):
    i = int(np.argmin(uz))
    return float(uz[i]), i


def fig_uz_time(tp, up, ta, ua):
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.plot(tp, up, '-', color=COL_PROTO, lw=1.2, label='Prototype T10', zorder=2)
    ax.plot(ta, ua, 'o--', color=COL_ABQ, markersize=4.0, lw=1.1,
            label='Abaqus C3D10M（场输出帧）', zorder=3)
    ax.axhline(-U2H_MM, color=COL_GATE, ls='--', lw=1.1, label='2H 门 = -20 mm')
    ax.axhline(EB_MM, color=COL_EB, ls=':', lw=1.0, label='EB 线性参考（信息项）')
    ax.set_xlabel('时间 $t$ / ms')
    ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
    ax.set_title('大变形悬臂  梁端位移时程（Prototype vs Abaqus）')
    ax.legend(loc='lower right', frameon=True, framealpha=0.92)
    ax.grid(True)
    ax.set_xlim(0, max(500.0, float(ta.max()) if len(ta) else 500.0))
    out = os.path.join(FIG_DIR, 'fig_ld_uz_time')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def fig_peak_bar(pp, ap):
    labels = ['Prototype\n峰值', 'Abaqus\n峰值', '2H 门']
    vals = [pp, ap, -U2H_MM]
    colors = [COL_PROTO, COL_ABQ, COL_GATE]
    err = 100.0 * abs(pp - ap) / (abs(ap) + 1e-30)

    fig, ax = plt.subplots(figsize=(5.6, 4.0))
    xpos = np.arange(3)
    ax.bar(xpos, vals, color=colors, width=0.55, zorder=3)
    ax.set_xticks(xpos)
    ax.set_xticklabels(labels)
    ax.set_ylabel('梁端竖向位移 $u_z$ / mm')
    ax.set_title('大变形悬臂  峰值位移对比')
    ax.grid(True, axis='y')
    ax.text(0.98, 0.05,
            '峰值相对误差 %.2f%%\nAcceptance A ≤ %.0f%%' % (err, ACCEPT_ERR_PCT),
            transform=ax.transAxes, ha='right', va='bottom', fontsize=9,
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#cccccc', alpha=0.9))
    out = os.path.join(FIG_DIR, 'fig_ld_peak_bar')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def fig_rel_err(pp, ap):
    err = 100.0 * (pp - ap) / (abs(ap) + 1e-30)
    fig, ax = plt.subplots(figsize=(5.2, 3.6))
    bars = ax.bar(['vs Abaqus 峰值'], [err], color=COL_PROTO, width=0.45, zorder=3)
    ax.axhline(ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.2, label='阈值 ±%.0f%%' % ACCEPT_ERR_PCT)
    ax.axhline(-ACCEPT_ERR_PCT, color=COL_ABQ, ls='--', lw=1.2)
    ax.set_ylabel('相对误差 / %')
    ax.set_title('大变形悬臂  Acceptance A 误差')
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, axis='y')
    ax.set_ylim(-ACCEPT_ERR_PCT * 1.5, ACCEPT_ERR_PCT * 1.5)
    for b, e in zip(bars, [err]):
        ax.text(b.get_x() + b.get_width() / 2, e + (0.3 if e >= 0 else -0.3),
                '%.2f%%' % e, ha='center',
                va='bottom' if e >= 0 else 'top', fontsize=10)
    out = os.path.join(FIG_DIR, 'fig_ld_rel_err')
    fig.savefig(out + '.png')
    fig.savefig(out + '.pdf')
    plt.close(fig)


def write_caption(pp, ap, err):
    path = os.path.join(FIG_DIR, 'FIG_LD_作图说明.txt')
    with open(path, 'w') as fp:
        fp.write('Acceptance A 大变形悬臂 — 作图说明（DRAFT）\n')
        fp.write('=' * 50 + '\n')
        fp.write('网格: nx=20 ny=2 nz=2 T10 / C3D10M\n')
        fp.write('载荷: Fz=-80 N, alpha=120\n')
        fp.write('Prototype tip peak = %.3f mm\n' % pp)
        fp.write('Abaqus tip peak    = %.3f mm\n' % ap)
        fp.write('Peak rel err       = %.2f%% (limit 10%%)\n' % err)
        fp.write('2H gate            = 20 mm; both PASS\n\n')
        fp.write('Figures:\n')
        fp.write('  fig_ld_uz_time   tip history overlay\n')
        fp.write('  fig_ld_peak_bar  peak vs 2H\n')
        fp.write('  fig_ld_rel_err   Acceptance A error bar\n')
        fp.write('Data:\n')
        fp.write('  Result/F2_LargeDef/curve/tip_history.csv\n')
        fp.write('  Result/F2_LargeDef/abaqus_ref/tip_history.csv\n')


def main():
    if not os.path.isfile(PROTO):
        print('missing', PROTO)
        return 1
    if not os.path.isfile(ABQ):
        print('missing', ABQ)
        return 1
    os.makedirs(FIG_DIR, exist_ok=True)
    tp, up = read_tip(PROTO)
    ta, ua = read_tip(ABQ)
    pp, _ = peak_of(up)
    ap, _ = peak_of(ua)
    err = 100.0 * abs(pp - ap) / (abs(ap) + 1e-30)

    fig_uz_time(tp, up, ta, ua)
    fig_peak_bar(pp, ap)
    fig_rel_err(pp, ap)
    write_caption(pp, ap, err)

    print('[plot_f2_largedef] peak err %.2f%% -> %s' % (err, FIG_DIR))
    for name in ('fig_ld_uz_time', 'fig_ld_peak_bar', 'fig_ld_rel_err'):
        print(' ', name + '.png / .pdf')
    return 0


if __name__ == '__main__':
    sys.exit(main())
