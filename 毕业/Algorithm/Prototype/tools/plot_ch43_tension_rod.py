# -*- coding: utf-8 -*-
"""Thesis Ch4.3 packaging figures from frozen B2 / B2+ / B3."""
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
OUT = os.path.join(ROOT, 'Result', 'Ch43_TensionRod', 'figure')
B2_TIP = os.path.join(ROOT, 'Result', 'B2', 'curve', 'tip_history.csv')
B2_SS = os.path.join(ROOT, 'Result', 'B2', 'curve', 'stress_strain.csv')
B2P_UX = os.path.join(ROOT, 'Result', 'B2plus', 'curve', 'ux_profile.csv')
B2P_SIG = os.path.join(ROOT, 'Result', 'B2plus', 'curve', 'sig_profile.csv')
B3_L = os.path.join(ROOT, 'Result', 'B3', 'curve', 'probe_left.csv')
B3_M = os.path.join(ROOT, 'Result', 'B3', 'curve', 'probe_mid.csv')
B3_R = os.path.join(ROOT, 'Result', 'B3', 'curve', 'probe_right.csv')
B3_E = os.path.join(ROOT, 'Result', 'B3', 'curve', 'energy.csv')

COL_S = '#1f4e79'
COL_A = '#c0392b'
COL_M = '#27ae60'
COL_R = '#8e44ad'
COL_G = '#7f8c8d'

rcParams.update({
    'font.sans-serif': ['SimSun', 'Microsoft YaHei', 'DejaVu Sans'],
    'axes.unicode_minus': False,
    'font.size': 10,
    'savefig.dpi': 300,
    'savefig.bbox': 'tight',
    'pdf.fonttype': 42,
})


def read_csv(path):
    with open(path, 'r') as fp:
        rows = list(csv.DictReader(fp))
    return rows


def fig_tip_vs_analytic():
    rows = read_csv(B2_TIP)
    t = np.array([float(r['time']) * 1000.0 for r in rows])
    ux = np.array([float(r['ux']) * 1e6 for r in rows])  # um
    uref = float(rows[-1]['ux_ref']) * 1e6
    fig, ax = plt.subplots(figsize=(5.8, 3.8))
    ax.plot(t, ux, '-', color=COL_S, lw=1.3, label='共生 FEM|DEM|FEM')
    ax.axhline(uref, color=COL_A, ls='--', lw=1.2, label='解析 $FL/(EA)$')
    ax.set_xlabel('时间 $t$ / ms')
    ax.set_ylabel('自由端轴向位移 $u_x$ / $\\mu$m')
    ax.set_title('单轴拉伸杆  端部位移 vs 解析解（B2）')
    ax.legend(loc='lower right')
    ax.grid(True, alpha=0.35)
    err = abs(float(rows[-1]['ux']) - float(rows[-1]['ux_ref'])) / float(rows[-1]['ux_ref']) * 100.0
    ax.text(0.02, 0.95, '终值相对误差 %.2f%%' % err,
            transform=ax.transAxes, va='top', fontsize=9,
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#ccc'))
    out = os.path.join(OUT, 'fig43_tip_ux')
    fig.savefig(out + '.png'); fig.savefig(out + '.pdf'); plt.close(fig)


def fig_stress_strain():
    rows = read_csv(B2_SS)
    eps = np.array([float(r['strain']) * 1e6 for r in rows])  # microstrain
    sig = np.array([float(r['stress']) / 1e6 for r in rows])  # MPa
    eps_line = np.linspace(0.0, max(float(eps.max()), 1.0), 50)
    # E=60 GPa: sigma_MPa = 0.06 * eps_ue
    sig_line = 0.06 * eps_line
    fig, ax = plt.subplots(figsize=(5.8, 3.8))
    ax.plot(eps, sig, '-', color=COL_S, lw=1.3, label='共生（表观）')
    ax.plot(eps_line, sig_line, '--', color=COL_A, lw=1.2, label='线弹性 $E=60$ GPa')
    ax.set_xlabel('轴向应变 $\\varepsilon$ / $\\mu\\varepsilon$')
    ax.set_ylabel('名义应力 $\\sigma$ / MPa')
    ax.set_title('单轴拉伸杆  应力–应变（B2）')
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.35)
    out = os.path.join(OUT, 'fig43_stress_strain')
    fig.savefig(out + '.png'); fig.savefig(out + '.pdf'); plt.close(fig)


def fig_ux_profile():
    rows = read_csv(B2P_UX)
    x = np.array([float(r['x']) * 1000.0 for r in rows])
    ua = np.array([float(r['ux_analytic']) * 1e6 for r in rows])
    us = np.array([float(r['ux_symbiotic']) * 1e6 for r in rows])
    fig, ax = plt.subplots(figsize=(5.8, 3.8))
    ax.plot(x, ua, '--', color=COL_A, lw=1.4, label='一维解析 $Fx/(EA)$')
    ax.plot(x, us, 'o-', color=COL_S, markersize=4, lw=1.2, label='共生剖面')
    ax.axvspan(60, 120, color='#eeeeee', zorder=0, label='DEM 区')
    ax.set_xlabel('轴向坐标 $x$ / mm')
    ax.set_ylabel('轴向位移 $u_x$ / $\\mu$m')
    ax.set_title('单轴拉伸杆  位移剖面 vs 解析（B2+）')
    ax.legend(loc='upper left')
    ax.grid(True, alpha=0.35)
    out = os.path.join(OUT, 'fig43_ux_profile')
    fig.savefig(out + '.png'); fig.savefig(out + '.pdf'); plt.close(fig)


def fig_wave_probes():
    def load(path, ux_key='ux'):
        rows = read_csv(path)
        t = np.array([float(r['time']) * 1e6 for r in rows])  # us
        u = np.array([float(r[ux_key]) * 1e6 for r in rows])
        return t, u
    tl, ul = load(B3_L)
    tm, um = load(B3_M)
    tr, ur = load(B3_R)
    # early window for wave front visibility
    t_max = 50.0  # us
    fig, ax = plt.subplots(figsize=(6.2, 3.8))
    m = tl <= t_max
    ax.plot(tl[m], ul[m], '-', color=COL_S, lw=1.2, label='探针 A（左 FEM）')
    m = tm <= t_max
    ax.plot(tm[m], um[m], '-', color=COL_M, lw=1.2, label='探针 B（DEM）')
    m = tr <= t_max
    ax.plot(tr[m], ur[m], '-', color=COL_R, lw=1.2, label='探针 C（右 FEM）')
    # arrival markers from report
    for t_arr, lab, col in [(6.3, 'A', COL_S), (19.8, 'B', COL_M), (30.8, 'C', COL_R)]:
        ax.axvline(t_arr, color=col, ls=':', lw=1.0, alpha=0.8)
    ax.set_xlabel('时间 $t$ / $\\mu$s')
    ax.set_ylabel('轴向位移 $u_x$ / $\\mu$m')
    ax.set_title('界面传波  探针时程（B3，A→B→C）')
    ax.legend(loc='upper right', fontsize=8)
    ax.grid(True, alpha=0.35)
    ax.text(0.02, 0.95, '到达顺序 A→B→C；界面键保持 ACTIVE',
            transform=ax.transAxes, va='top', fontsize=8.5,
            bbox=dict(boxstyle='round,pad=0.3', fc='white', ec='#ccc'))
    out = os.path.join(OUT, 'fig43_wave_probes')
    fig.savefig(out + '.png'); fig.savefig(out + '.pdf'); plt.close(fig)


def fig_energy():
    if not os.path.isfile(B3_E):
        return
    rows = read_csv(B3_E)
    # discover columns
    keys = rows[0].keys() if rows else []
    tkey = 'time' if 'time' in keys else list(keys)[0]
    t = np.array([float(r[tkey]) * 1e6 for r in rows])
    fig, ax = plt.subplots(figsize=(5.8, 3.6))
    plotted = False
    for name, col, lab in (
        ('ke', COL_S, '动能'),
        ('se', COL_M, '应变能'),
        ('pe', COL_R, '势能'),
        ('KE', COL_S, '动能'),
        ('SE', COL_M, '应变能'),
    ):
        if name in keys:
            y = np.array([float(r[name]) for r in rows])
            ax.plot(t, y, '-', color=col, lw=1.1, label=lab)
            plotted = True
    if not plotted:
        plt.close(fig)
        return
    ax.set_xlabel('时间 $t$ / $\\mu$s')
    ax.set_ylabel('能量 / J')
    ax.set_title('界面传波  能量演化（B3）')
    ax.legend(loc='best', fontsize=8)
    ax.grid(True, alpha=0.35)
    out = os.path.join(OUT, 'fig43_energy')
    fig.savefig(out + '.png'); fig.savefig(out + '.pdf'); plt.close(fig)


def main():
    for p in (B2_TIP, B2P_UX, B3_L, B3_M, B3_R):
        if not os.path.isfile(p):
            print('missing', p)
            return 1
    os.makedirs(OUT, exist_ok=True)
    fig_tip_vs_analytic()
    fig_stress_strain()
    fig_ux_profile()
    fig_wave_probes()
    fig_energy()
    print('[plot_ch43] wrote', OUT)
    for name in sorted(os.listdir(OUT)):
        if name.endswith('.png'):
            print(' ', name)
    return 0


if __name__ == '__main__':
    sys.exit(main())
