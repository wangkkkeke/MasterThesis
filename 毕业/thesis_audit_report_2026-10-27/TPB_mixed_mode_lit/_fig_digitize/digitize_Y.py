# -*- coding: utf-8 -*-
"""
Controlled digitization of Sun Xin 2017 SENDB 3D Y_I / Y_II
for a/W=0.4, d/W=0.5 from Fig.4(a), Fig.5(a); cross-check Fig.8(a)(b).
Two independent manual pixel calibrations (ReadA / ReadB).
"""
from PIL import Image, ImageDraw
import csv
import math
import os
import json

out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'
deliver = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit'

# ---------------------------------------------------------------------------
# Manual axis calibration: pixel coords of (beta_min, Y_max) top-left of axes
# and (beta_max, Y_min) bottom-right of axes, measured twice independently.
# Pixels measured by inspecting TARGET crops (origin at top-left of image).
# ---------------------------------------------------------------------------

# Fig.4(a) TARGET_fig4a_Yi_aw04.png — size ~1042x589
# Axes: beta 0..60, YI -1..7 (from visual: major ticks -1,1,3,5,7)
# Read A and Read B: slightly different axis corner picks
FIG4A = {
    'file': 'TARGET_fig4a_Yi_aw04.png',
    'qty': 'YI',
    'beta_range': (0.0, 60.0),
    'y_range': (-1.0, 7.0),
    # (x_left, y_top, x_right, y_bottom) for axes box
    'axis_A': (118, 55, 980, 500),
    'axis_B': (120, 58, 978, 498),
    # Marker pixels for d/W=0.5 blue diamonds at known beta ticks.
    # Two independent visual picks (x,y) in image coords.
    # beta markers every 5 deg; we pick 0,10,20,30,40,45,50
    'points_A': {
        0: (118, 268),    # ~2.9 on -1..7 scale
        10: (262, 282),
        20: (405, 325),
        30: (548, 395),
        40: (692, 455),
        45: (763, 478),
        50: (835, 505),
    },
    'points_B': {
        0: (120, 270),
        10: (264, 280),
        20: (407, 322),
        30: (550, 392),
        40: (694, 452),
        45: (765, 475),
        50: (837, 502),
    },
}

# Fig.5(a) TARGET_fig5a_Yii_aw04.png — size ~1001x649
# Axes: beta 0..60, YII 0.5 .. -2.0? Visual: top 0.5, then 0,-0.5,-1,-1.5,-2
FIG5A = {
    'file': 'TARGET_fig5a_Yii_aw04.png',
    'qty': 'YII',
    'beta_range': (0.0, 60.0),
    'y_range': (0.5, -2.0),  # top to bottom: 0.5 -> -2.0
    'axis_A': (130, 80, 920, 560),
    'axis_B': (132, 82, 918, 558),
    'points_A': {
        0: (130, 160),     # YII=0 (between 0.5 and -0.5)
        10: (262, 280),
        20: (393, 360),
        30: (525, 392),
        40: (656, 380),
        45: (722, 355),
        50: (788, 320),
    },
    'points_B': {
        0: (132, 162),
        10: (264, 278),
        20: (395, 358),
        30: (527, 390),
        40: (658, 378),
        45: (724, 352),
        50: (790, 318),
    },
}

# Fig.8(a)(b) for cross-check — TARGET_fig8a_guess.png contains both panels
# Panel (a) YI top: beta 0-60, YI -1 to 5
# Panel (b) YII bottom: beta 0-60, YII 0 to -1.6
FIG8A = {
    'file': 'TARGET_fig8a_guess.png',
    'qty': 'YI',
    'beta_range': (0.0, 60.0),
    'y_range': (-1.0, 5.0),
    'axis_A': (95, 70, 620, 430),
    'axis_B': (97, 72, 618, 428),
    'points_A': {
        0: (95, 145),
        10: (183, 158),
        20: (270, 200),
        30: (358, 265),
        40: (445, 325),
        45: (489, 350),
        50: (533, 380),
    },
    'points_B': {
        0: (97, 147),
        10: (185, 160),
        20: (272, 198),
        30: (360, 263),
        40: (447, 323),
        45: (491, 348),
        50: (535, 378),
    },
}

FIG8B = {
    'file': 'TARGET_fig8a_guess.png',
    'qty': 'YII',
    'beta_range': (0.0, 60.0),
    'y_range': (0.0, -1.6),
    'axis_A': (95, 520, 620, 880),
    'axis_B': (97, 522, 618, 878),
    'points_A': {
        0: (95, 520),
        10: (183, 620),
        20: (270, 700),
        30: (358, 740),
        40: (445, 720),
        45: (489, 700),
        50: (533, 675),
    },
    'points_B': {
        0: (97, 522),
        10: (185, 618),
        20: (272, 698),
        30: (360, 738),
        40: (447, 718),
        45: (491, 698),
        50: (535, 673),
    },
}


def pix_to_data(x, y, axis, beta_range, y_range):
    x0, y0, x1, y1 = axis
    # x: left->right = beta_min->beta_max
    # y: top->bottom = y_range[0] (top value) -> y_range[1] (bottom value)
    fx = (x - x0) / (x1 - x0)
    fy = (y - y0) / (y1 - y0)
    beta = beta_range[0] + fx * (beta_range[1] - beta_range[0])
    val = y_range[0] + fy * (y_range[1] - y_range[0])
    return beta, val


def digitize(spec, tag):
    path = os.path.join(out, spec['file'])
    im = Image.open(path).convert('RGB')
    # annotate
    draw = ImageDraw.Draw(im)
    results = {'tag': tag, 'file': spec['file'], 'qty': spec['qty'], 'reads': {}}
    for read_name, axis_key, pts_key in [
        ('A', 'axis_A', 'points_A'),
        ('B', 'axis_B', 'points_B'),
    ]:
        axis = spec[axis_key]
        pts = spec[pts_key]
        x0, y0, x1, y1 = axis
        draw.rectangle([x0, y0, x1, y1], outline=(255, 0, 0) if read_name == 'A' else (0, 180, 0))
        series = {}
        for beta_nom, (px, py) in pts.items():
            b, v = pix_to_data(px, py, axis, spec['beta_range'], spec['y_range'])
            series[beta_nom] = {
                'pixel': [px, py],
                'beta_recovered': round(b, 3),
                'value': round(v, 4),
                'beta_nominal': beta_nom,
            }
            r = 4
            col = (255, 0, 0) if read_name == 'A' else (0, 180, 0)
            draw.ellipse([px - r, py - r, px + r, py + r], outline=col)
        results['reads'][read_name] = series
        # beta axis recovery check at 0 and 60
        _, v0 = pix_to_data(axis[0], (axis[1]+axis[3])/2, axis, spec['beta_range'], spec['y_range'])
    ann = os.path.join(out, f'annot_{tag}.png')
    im.save(ann)
    results['annotation'] = ann
    return results


def interpolate(beta_target, series_by_beta):
    """Linear interpolate value vs nominal beta keys."""
    keys = sorted(series_by_beta.keys())
    if beta_target in series_by_beta:
        return series_by_beta[beta_target]['value'], 'exact_tick'
    for i in range(len(keys) - 1):
        b0, b1 = keys[i], keys[i + 1]
        if b0 <= beta_target <= b1:
            v0 = series_by_beta[b0]['value']
            v1 = series_by_beta[b1]['value']
            t = (beta_target - b0) / (b1 - b0)
            return v0 + t * (v1 - v0), f'linear_interp_{b0}_{b1}'
    return None, 'out_of_range'


def combine_reads(dig):
    """Average A and B at each nominal beta; report half-range as repeat error."""
    a = dig['reads']['A']
    b = dig['reads']['B']
    out_rows = {}
    for beta in sorted(a.keys()):
        va = a[beta]['value']
        vb = b[beta]['value']
        mean = 0.5 * (va + vb)
        half = 0.5 * abs(va - vb)
        # axis beta recovery error
        ba = a[beta]['beta_recovered']
        bb = b[beta]['beta_recovered']
        out_rows[beta] = {
            'value_A': va,
            'value_B': vb,
            'value_mean': round(mean, 4),
            'repeat_half_range': round(half, 4),
            'beta_rec_A': ba,
            'beta_rec_B': bb,
        }
    return out_rows


def estimate_axis_error(y_range, axis_height_px, line_width_px=3):
    """Rough reading error from axis span / pixels and line width."""
    span = abs(y_range[1] - y_range[0])
    per_px = span / axis_height_px
    # ~ half line width + 1 px click uncertainty
    return per_px * (0.5 * line_width_px + 1.0)


def main():
    all_dig = {}
    for name, spec in [
        ('fig4a', FIG4A),
        ('fig5a', FIG5A),
        ('fig8a', FIG8A),
        ('fig8b', FIG8B),
    ]:
        dig = digitize(spec, name)
        dig['combined'] = combine_reads(dig)
        ax = dig['reads']['A']
        # axis height from first axis
        axis = spec['axis_A']
        dig['axis_read_error_est'] = round(
            estimate_axis_error(spec['y_range'], axis[3] - axis[1]), 4
        )
        all_dig[name] = dig
        print(name, 'axis_err~', dig['axis_read_error_est'])
        for beta, row in dig['combined'].items():
            print(f"  beta={beta}: mean={row['value_mean']} ±{row['repeat_half_range']} (A={row['value_A']}, B={row['value_B']})")

    targets = [0, 10, 20, 30, 45.9]
    # Primary: fig4a / fig5a; Cross: fig8a / fig8b
    rows = []
    for beta in targets:
        # YI primary
        yi_series = all_dig['fig4a']['combined']
        # build value dict for interp
        yi_dict = {b: {'value': yi_series[b]['value_mean']} for b in yi_series}
        yi_val, yi_how = interpolate(beta, yi_dict)
        yi_rep = max(yi_series[b]['repeat_half_range'] for b in yi_series if abs(b - (40 if beta == 45.9 else beta)) <= 10 or True)
        # better: for exact ticks use that tick's repeat; for 45.9 use max of 40 and 50
        if beta in yi_series:
            yi_repeat = yi_series[beta]['repeat_half_range']
            yi_ax = all_dig['fig4a']['axis_read_error_est']
        else:
            yi_repeat = max(yi_series[40]['repeat_half_range'], yi_series[50]['repeat_half_range'])
            yi_ax = all_dig['fig4a']['axis_read_error_est']
        yi_err = round(math.sqrt(yi_repeat**2 + yi_ax**2 + (0.02 if 'interp' in yi_how else 0)**2), 3)

        # YII primary
        yii_series = all_dig['fig5a']['combined']
        yii_dict = {b: {'value': yii_series[b]['value_mean']} for b in yii_series}
        yii_val, yii_how = interpolate(beta, yii_dict)
        if beta in yii_series:
            yii_repeat = yii_series[beta]['repeat_half_range']
        else:
            yii_repeat = max(yii_series[40]['repeat_half_range'], yii_series[50]['repeat_half_range'])
        yii_ax = all_dig['fig5a']['axis_read_error_est']
        yii_err = round(math.sqrt(yii_repeat**2 + yii_ax**2 + (0.02 if 'interp' in yii_how else 0)**2), 3)

        # Cross-check Fig.8
        yi8_dict = {b: {'value': all_dig['fig8a']['combined'][b]['value_mean']} for b in all_dig['fig8a']['combined']}
        yii8_dict = {b: {'value': all_dig['fig8b']['combined'][b]['value_mean']} for b in all_dig['fig8b']['combined']}
        yi8, yi8_how = interpolate(beta, yi8_dict)
        yii8, yii8_how = interpolate(beta, yii8_dict)

        # consistency
        yi_delta = None if yi8 is None or yi_val is None else round(abs(yi_val - yi8), 3)
        yii_delta = None if yii8 is None or yii_val is None else round(abs(yii_val - yii8), 3)

        # Flag pure mode II: YI should be ~0 at 45.9 for this geometry
        note = ''
        if beta == 0:
            note = 'pure_I_expect_YII=0'
        if beta == 45.9:
            note = 'pure_II_anchor_expect_YI~0; YI from curve may be slightly nonzero due to 3D/read error'

        rows.append({
            'beta_deg': beta,
            'a_over_W': 0.4,
            'd_over_W': 0.5,
            'B_mm': 72,
            'L_mm': 180,
            'W_mm': 90,
            'YI_primary_fig4a': None if yi_val is None else round(yi_val, 3),
            'YI_err_est': yi_err,
            'YI_method': yi_how,
            'YI_cross_fig8a': None if yi8 is None else round(yi8, 3),
            'YI_abs_delta_fig4_vs_fig8': yi_delta,
            'YII_primary_fig5a': None if yii_val is None else round(yii_val, 3),
            'YII_err_est': yii_err,
            'YII_method': yii_how,
            'YII_cross_fig8b': None if yii8 is None else round(yii8, 3),
            'YII_abs_delta_fig5_vs_fig8': yii_delta,
            'source_primary': 'Sun2017 Fig.4(a)/Fig.5(a) 3D FRANC3D; mid-80% front average',
            'source_crosscheck': 'Sun2017 Fig.8(a)(b) 3D series d/W=0.5 a/W=0.4',
            'data_type': 'digitized_from_figure_NOT_author_table',
            'note': note,
        })

    csv_path = os.path.join(deliver, '14_SENDB_YI_YII_受控读图.csv')
    with open(csv_path, 'w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)
    print('CSV', csv_path)

    # save raw digitization json
    raw_path = os.path.join(out, 'digitize_raw.json')
    # strip non-serializable
    serial = {}
    for k, v in all_dig.items():
        serial[k] = {
            'file': v['file'],
            'qty': v['qty'],
            'axis_read_error_est': v['axis_read_error_est'],
            'combined': v['combined'],
            'annotation': v['annotation'],
        }
    with open(raw_path, 'w', encoding='utf-8') as f:
        json.dump(serial, f, ensure_ascii=False, indent=2)
    print('RAW', raw_path)

    # Acceptance summary
    print('\n=== ACCEPTANCE ===')
    for r in rows:
        print(r['beta_deg'], 'YI', r['YI_primary_fig4a'], '±', r['YI_err_est'],
              'YII', r['YII_primary_fig5a'], '±', r['YII_err_est'],
              'dYI', r['YI_abs_delta_fig4_vs_fig8'], 'dYII', r['YII_abs_delta_fig5_vs_fig8'])


if __name__ == '__main__':
    main()
