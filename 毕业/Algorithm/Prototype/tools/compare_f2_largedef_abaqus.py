# -*- coding: utf-8 -*-
"""Compare Prototype T10 large-def vs Abaqus Explicit."""
from __future__ import print_function
import csv
import os
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
PROTO = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'curve', 'tip_history.csv')
ABQ = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'abaqus_ref', 'tip_history.csv')
OUT = os.path.join(ROOT, 'Result', 'F2_LargeDef', 'report', 'compare_abaqus.txt')
ACCEPT = 0.10
U2H = 0.02


def read_peak(path):
    rows = []
    with open(path, 'r') as fp:
        r = csv.DictReader(fp)
        for row in r:
            rows.append({
                't': float(row['time']),
                'uz': float(row['tip_Uz']),
            })
    if not rows:
        return None
    peak = min(rows, key=lambda x: x['uz'])
    final = rows[-1]
    return peak, final


def main():
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    if not os.path.isfile(PROTO):
        print('missing', PROTO)
        return 1
    if not os.path.isfile(ABQ):
        print('missing', ABQ)
        print('Run Abaqus: abaqus cae noGUI=abaqus/build_cantilever_largedef_t10.py')
        print('Copy abaqus_largedef_t10_tip.csv ->', ABQ)
        return 1

    pp, pf = read_peak(PROTO)
    ap, af = read_peak(ABQ)
    err = abs(pp['uz'] - ap['uz']) / (abs(ap['uz']) + 1e-30)
    pass_abq = err <= ACCEPT
    pass_2h = abs(pp['uz']) > U2H and abs(ap['uz']) > U2H

    with open(OUT, 'w') as fp:
        fp.write('Acceptance A Large Deflection - T10 vs Abaqus\n')
        fp.write('=' * 60 + '\n')
        fp.write('Mesh: nx=20 ny=2 nz=2 T10/C3D10M, Fz=-80 N, alpha=120\n')
        fp.write('Prototype: %s\n' % PROTO)
        fp.write('Abaqus:    %s\n\n' % ABQ)
        fp.write('Prototype peak tip_Uz = %.6e  (t=%.4f)\n' % (pp['uz'], pp['t']))
        fp.write('Abaqus peak tip_Uz    = %.6e  (t=%.4f)\n' % (ap['uz'], ap['t']))
        fp.write('Prototype final tip_Uz  = %.6e\n' % pf['uz'])
        fp.write('Abaqus final tip_Uz   = %.6e\n' % af['uz'])
        fp.write('Peak relative error   = %.2f%%\n' % (err * 100.0))
        fp.write('Acceptance A target   = <= %.0f%%\n' % (ACCEPT * 100.0))
        fp.write('Gate |u|>2H           = %s (2H=%.3f m)\n' % (
            'PASS' if pass_2h else 'FAIL', U2H))
        fp.write('Status Abaqus compare = %s\n' % (
            'PASS' if pass_abq else 'FAIL'))

    print('[compare_largedef] peak err %.2f%% 2H=%s Abaqus=%s' % (
        err * 100.0, 'PASS' if pass_2h else 'FAIL',
        'PASS' if pass_abq else 'FAIL'))
    print('  wrote', OUT)
    return 0 if (pass_abq and pass_2h) else 2


if __name__ == '__main__':
    sys.exit(main())
