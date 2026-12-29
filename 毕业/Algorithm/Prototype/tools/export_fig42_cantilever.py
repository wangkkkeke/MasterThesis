# -*- coding: utf-8 -*-
"""Export §4.2 figure/table data: Fig 4-2 paths, Fig 4-3 load-disp, Fig 4-4 Uz-time."""
from __future__ import print_function
import csv
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
OUT = os.path.join(ROOT, 'Result', 'F2', 'figure')
PROTO_CSV = os.path.join(ROOT, 'output', 'cantilever_wbs41.csv')
ABQ_CSV = os.path.join(ROOT, 'Result', 'F2', 'abaqus_ref', 'tip_history.csv')
FZ = -80.0
T_RAMP = 0.001
UZ_EB = -80.0 * 1.0 ** 3 / (3.0 * 6.0e10 * (0.01 ** 4 / 12.0))


def read_proto(path):
    rows = []
    with open(path, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            rows.append({
                't': float(row['time']),
                'F': float(row['Ftip']),
                'Uz': float(row['tip_Uz']),
                'Uz_EB': float(row['uz_analytic']),
            })
    return rows


def read_abq(path):
    rows = []
    with open(path, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            t = float(row['time'])
            amp = min(t / T_RAMP, 1.0) if T_RAMP > 0.0 else 1.0
            rows.append({
                't': t,
                'F': amp * FZ,
                'Uz': float(row['tip_Uz']),
            })
    return rows


def write_csv(path, header, data):
    with open(path, 'w', newline='') as fp:
        w = csv.writer(fp)
        w.writerow(header)
        for row in data:
            w.writerow(row)


def main():
    os.makedirs(OUT, exist_ok=True)

    proto = read_proto(PROTO_CSV)
    abq = read_abq(ABQ_CSV)

    # Fig 4-2: mesh / model asset paths for ParaView & Abaqus Viewer
    fig2 = os.path.join(OUT, 'fig4_2_mesh_paths.txt')
    with open(fig2, 'w') as fp:
        fp.write('# Fig 4-2 cantilever mesh (Prototype left | Abaqus right)\n')
        fp.write('prototype_vtk_undeformed=%s\n' %
                 os.path.join(ROOT, 'output', 'cantilever_wbs41_00000.vtk'))
        fp.write('prototype_vtk_deformed=%s\n' %
                 os.path.join(ROOT, 'output', 'cantilever_wbs41_final.vtk'))
        fp.write('abaqus_odb=%s\n' %
                 os.path.join(ROOT, 'cantilever_wbs41.odb'))
        fp.write('abaqus_cae=%s\n' %
                 os.path.join(ROOT, 'cantilever_wbs41.cae'))
        fp.write('note=If ODB not in repo, use E:\\cantilever_wbs41.odb from Abaqus PC\n')
        fp.write('mesh_nodes=117\n')
        fp.write('mesh_elements=240\n')
        fp.write('element_type=C3D4\n')

    # Fig 4-3: load-displacement (Fz vs tip Uz)
    ld = []
    for p in proto:
        ld.append([p['F'], p['Uz'], 'prototype'])
    for a in abq:
        ld.append([a['F'], a['Uz'], 'abaqus'])
    write_csv(os.path.join(OUT, 'fig4_3_load_disp.csv'),
              ['Fz_N', 'tip_Uz_m', 'source'], ld)

    # Fig 4-3 settled point (peak after ramp; proto full 0.5 s run)
    p_peak = min(proto, key=lambda r: r['Uz']) if proto else {'F': FZ, 'Uz': 0.0}
    for p in proto:
        if p['t'] >= 0.1 and p['Uz'] < p_peak['Uz']:
            p_peak = p
    a_peak = min(abq, key=lambda r: r['Uz']) if abq else {'F': FZ, 'Uz': 0.0}
    write_csv(os.path.join(OUT, 'fig4_3_settled_point.csv'),
              ['source', 'Fz_N', 'tip_Uz_m', 'time_s', 'note'],
              [['prototype', p_peak['F'], p_peak['Uz'], p_peak['t'], 'peak after ramp'],
               ['abaqus', a_peak['F'], a_peak['Uz'], a_peak['t'], 'peak'],
               ['EB_linear', FZ, UZ_EB, '', 'analytic']])

    # Fig 4-4: time history (nonlinear proto + abaqus + EB reference)
    th = []
    for p in proto:
        th.append([p['t'], p['Uz'], '', p['Uz_EB'], 'prototype'])
    for a in abq:
        th.append([a['t'], '', a['Uz'], UZ_EB, 'abaqus'])
    write_csv(os.path.join(OUT, 'fig4_4_uz_time.csv'),
              ['time_s', 'Uz_prototype_m', 'Uz_abaqus_m', 'Uz_EB_m', 'source_tag'],
              th)

    # Fig 4-4 wide format (one row per time, abaqus linear interp on proto times)
    abq_t = [a['t'] for a in abq]
    abq_u = [a['Uz'] for a in abq]

    def interp_abq(t):
        if t <= abq_t[0]:
            return abq_u[0]
        if t >= abq_t[-1]:
            return abq_u[-1]
        for i in range(len(abq_t) - 1):
            if abq_t[i] <= t <= abq_t[i + 1]:
                u0, u1 = abq_u[i], abq_u[i + 1]
                t0, t1 = abq_t[i], abq_t[i + 1]
                w = (t - t0) / (t1 - t0) if t1 > t0 else 0.0
                return u0 + w * (u1 - u0)
        return abq_u[-1]

    wide = []
    for p in proto:
        wide.append([p['t'], p['Uz'], interp_abq(p['t']), p['Uz_EB'],
                     min(p['t'] / T_RAMP, 1.0) * FZ])
    write_csv(os.path.join(OUT, 'fig4_4_uz_time_aligned.csv'),
              ['time_s', 'Uz_prototype_m', 'Uz_abaqus_interp_m', 'Uz_EB_m', 'Fz_N'],
              wide)

    # Table 4-1 CSV
    write_csv(os.path.join(OUT, 'table4_1_cantilever.csv'),
              ['parameter', 'symbol', 'value', 'unit', 'note'],
              [
                  ['Elastic modulus', 'E', '60', 'GPa', 'isotropic'],
                  ['Poisson ratio', 'nu', '0.20', '-', ''],
                  ['Density', 'rho', '2000', 'kg/m3', ''],
                  ['Length', 'L', '1.0', 'm', 'x-axis'],
                  ['Width', 'W', '0.01', 'm', 'y-axis'],
                  ['Height', 'H', '0.01', 'm', 'z-axis'],
                  ['Element type', '-', 'C3D4', '-', '4-node tet'],
                  ['Elements', 'Ne', '240', '-', '12x2x2x5 tets'],
                  ['Nodes', 'Nn', '117', '-', '13x3x3'],
                  ['BC', '-', 'encastre x=0', '-', ''],
                  ['Tip load', 'Fz', '-80', 'N', 'total -z'],
                  ['Ramp time', 't_ramp', '0.001', 's', 'linear'],
                  ['Time step', 'dt', '1e-7', 's', 'explicit'],
                  ['Analysis time', 'T', '0.5', 's', 'Abaqus + proto_wbs41_export'],
                  ['Damping', 'alpha', '60', '-', 'mass-proportional'],
                  ['Reference', '-', 'Abaqus Explicit', '-', 'Acceptance A PASS 1.29%'],
              ])

    print('[export_fig42] wrote to', OUT)
    print('  fig4_2_mesh_paths.txt')
    print('  fig4_3_load_disp.csv (%d rows)' % len(ld))
    print('  fig4_3_settled_point.csv')
    print('  fig4_4_uz_time.csv')
    print('  fig4_4_uz_time_aligned.csv (%d rows)' % len(wide))
    print('  table4_1_cantilever.csv')
    return 0


if __name__ == '__main__':
    sys.exit(main())
