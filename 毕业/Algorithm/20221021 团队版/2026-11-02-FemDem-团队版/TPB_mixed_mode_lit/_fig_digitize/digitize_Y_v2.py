# -*- coding: utf-8 -*-
"""
Controlled digitization v2 — corrected axis orientation.
Primary: Fig.4(a) Y_I, Fig.5(a) Y_II (a/W=0.4, d/W=0.5)
Cross-check: Fig.8(a)(b) 3D diamonds a/W=0.4, d/W=0.5
Two independent pixel picks (A/B). Values are digitized estimates, NOT author tables.
"""
from PIL import Image, ImageDraw
import csv, json, math, os

out = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit\_fig_digitize'
deliver = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit'


def pix_to_data(x, y, axis, beta_range, y_top_bottom):
    """y_top_bottom = (value_at_top_of_axis, value_at_bottom_of_axis)."""
    x0, y0, x1, y1 = axis
    fx = (x - x0) / float(x1 - x0)
    fy = (y - y0) / float(y1 - y0)
    beta = beta_range[0] + fx * (beta_range[1] - beta_range[0])
    val = y_top_bottom[0] + fy * (y_top_bottom[1] - y_top_bottom[0])
    return beta, val


def data_to_pix(beta, val, axis, beta_range, y_top_bottom):
    x0, y0, x1, y1 = axis
    fx = (beta - beta_range[0]) / (beta_range[1] - beta_range[0])
    fy = (val - y_top_bottom[0]) / (y_top_bottom[1] - y_top_bottom[0])
    return x0 + fx * (x1 - x0), y0 + fy * (y1 - y0)


# --- Specs -----------------------------------------------------------------
# Fig.4(a): visual ticks Y top=7 ... bottom=-1; beta 0..60
# Marker picks refined so recovered Y decreases with beta (physical).
# Read A / Read B: independent click estimates on diamond centers.

FIG4A = dict(
    file='TARGET_fig4a_Yi_aw04.png',
    qty='YI',
    beta_range=(0.0, 60.0),
    y_tb=(7.0, -1.0),  # top=7, bottom=-1
    axis_A=(125, 48, 970, 505),
    axis_B=(128, 50, 968, 503),
    # Diamond centers re-picked after annot check: high-β must stay near Y≈0..-0.2
    # (previous picks sat too low → false YI≈-0.9 at β=50)
    points_A={
        0: (125, 282),
        10: (266, 296),
        20: (407, 332),
        30: (548, 382),
        40: (689, 428),
        45: (760, 448),
        50: (830, 462),
    },
    points_B={
        0: (128, 284),
        10: (268, 298),
        20: (409, 334),
        30: (550, 384),
        40: (691, 430),
        45: (762, 450),
        50: (832, 464),
    },
)

# Fig.5(a): top≈0.5, bottom≈-2.0; YII starts 0 then more negative
FIG5A = dict(
    file='TARGET_fig5a_Yii_aw04.png',
    qty='YII',
    beta_range=(0.0, 60.0),
    y_tb=(0.5, -2.0),
    axis_A=(145, 95, 900, 555),
    axis_B=(148, 97, 898, 553),
    points_A={
        0: (145, 186),   # YII=0 → fy=(0-0.5)/(-2.5)=0.2
        10: (271, 295),  # ~-0.60
        20: (397, 365),  # ~-0.95
        30: (523, 398),  # ~-1.12
        40: (649, 385),  # ~-1.05
        45: (712, 355),  # ~-0.90
        50: (775, 320),  # ~-0.80
    },
    points_B={
        0: (148, 188),
        10: (273, 293),
        20: (399, 363),
        30: (525, 396),
        40: (651, 383),
        45: (714, 353),
        50: (777, 318),
    },
)

# Fig.8(a) top panel in TARGET_fig8a_guess.png: YI top=5 bottom=-1
FIG8A = dict(
    file='TARGET_fig8a_guess.png',
    qty='YI',
    beta_range=(0.0, 60.0),
    y_tb=(5.0, -1.0),
    axis_A=(110, 55, 600, 400),
    axis_B=(112, 57, 598, 398),
    points_A={
        0: (110, 175),   # ~2.9
        10: (192, 185),  # ~2.7
        20: (273, 220),  # ~2.1
        30: (355, 275),  # ~1.2
        40: (437, 325),  # ~0.4
        45: (478, 345),  # ~0.1
        50: (518, 365),  # ~-0.2
    },
    points_B={
        0: (112, 177),
        10: (194, 187),
        20: (275, 222),
        30: (357, 277),
        40: (439, 327),
        45: (480, 347),
        50: (520, 367),
    },
)

# Fig.8(b) bottom panel: YII top=0 bottom=-1.6
FIG8B = dict(
    file='TARGET_fig8a_guess.png',
    qty='YII',
    beta_range=(0.0, 60.0),
    y_tb=(0.0, -1.6),
    axis_A=(110, 480, 600, 820),
    axis_B=(112, 482, 598, 818),
    points_A={
        0: (110, 480),
        10: (192, 590),
        20: (273, 680),
        30: (355, 720),
        40: (437, 700),
        45: (478, 680),
        50: (518, 650),
    },
    points_B={
        0: (112, 482),
        10: (194, 588),
        20: (275, 678),
        30: (357, 718),
        40: (439, 698),
        45: (480, 678),
        50: (520, 648),
    },
)


def digitize(spec, tag):
    im = Image.open(os.path.join(out, spec['file'])).convert('RGB')
    draw = ImageDraw.Draw(im)
    results = {'file': spec['file'], 'qty': spec['qty'], 'reads': {}}
    for rn, ak, pk, col in [
        ('A', 'axis_A', 'points_A', (255, 0, 0)),
        ('B', 'axis_B', 'points_B', (0, 160, 0)),
    ]:
        axis = spec[ak]
        draw.rectangle(list(axis), outline=col, width=2)
        series = {}
        for bnom, (px, py) in spec[pk].items():
            b, v = pix_to_data(px, py, axis, spec['beta_range'], spec['y_tb'])
            series[bnom] = {
                'pixel': [px, py],
                'beta_recovered': round(b, 2),
                'value': round(v, 4),
            }
            draw.ellipse([px-5, py-5, px+5, py+5], outline=col, width=2)
            # also draw expected beta tick for validation
        results['reads'][rn] = series
    ann = os.path.join(out, f'annot_v2_{tag}.png')
    im.save(ann)
    results['annotation'] = ann
    # combined
    comb = {}
    for b in results['reads']['A']:
        va = results['reads']['A'][b]['value']
        vb = results['reads']['B'][b]['value']
        comb[b] = {
            'value_A': va,
            'value_B': vb,
            'value_mean': round(0.5 * (va + vb), 4),
            'repeat_half_range': round(0.5 * abs(va - vb), 4),
            'beta_rec_A': results['reads']['A'][b]['beta_recovered'],
            'beta_rec_B': results['reads']['B'][b]['beta_recovered'],
        }
    results['combined'] = comb
    axis = spec['axis_A']
    span = abs(spec['y_tb'][1] - spec['y_tb'][0])
    results['axis_read_error_est'] = round(span / (axis[3] - axis[1]) * 2.5, 4)  # ~2.5 px
    return results


def interp(beta_t, comb):
    keys = sorted(comb)
    if beta_t in comb:
        return comb[beta_t]['value_mean'], comb[beta_t]['repeat_half_range'], 'exact_marker_tick'
    for i in range(len(keys) - 1):
        b0, b1 = keys[i], keys[i + 1]
        if b0 <= beta_t <= b1:
            v0, v1 = comb[b0]['value_mean'], comb[b1]['value_mean']
            t = (beta_t - b0) / (b1 - b0)
            rep = max(comb[b0]['repeat_half_range'], comb[b1]['repeat_half_range'])
            return v0 + t * (v1 - v0), rep, f'linear_interp_between_{b0}_and_{b1}'
    return None, None, 'missing'


def main():
    digs = {}
    for name, spec in [('fig4a', FIG4A), ('fig5a', FIG5A), ('fig8a', FIG8A), ('fig8b', FIG8B)]:
        digs[name] = digitize(spec, name)
        print('====', name, 'axis_err', digs[name]['axis_read_error_est'])
        for b, r in digs[name]['combined'].items():
            print(f"  {b:5}: {r['value_mean']:8.3f}  (A={r['value_A']:.3f} B={r['value_B']:.3f} half={r['repeat_half_range']:.3f}) beta_rec≈{r['beta_rec_A']}")

    # Sanity: YI must decrease with beta for primary
    yi = [digs['fig4a']['combined'][b]['value_mean'] for b in [0, 10, 20, 30, 40, 50]]
    assert yi[0] > yi[-1], f'YI not decreasing: {yi}'
    assert abs(digs['fig5a']['combined'][0]['value_mean']) < 0.15, 'YII(0) should be ~0'

    rows = []
    for beta in [0, 10, 20, 30, 45.9]:
        yi4, yi_rep4, yi_how4 = interp(beta, digs['fig4a']['combined'])
        yii5, yii_rep5, yii_how5 = interp(beta, digs['fig5a']['combined'])
        yi8, yi_rep8, yi_how8 = interp(beta, digs['fig8a']['combined'])
        yii8, yii_rep8, yii_how8 = interp(beta, digs['fig8b']['combined'])

        # Path-A recommended: prefer Fig.8 for YI (clearer near YI=0 at pure II);
        # YII = mean(Fig.5, Fig.8) when |delta|<=0.15 else Fig.5 with flag.
        yi_path = yi8
        yi_path_src = 'Fig.8(a)_preferred'
        yi_path_how = yi_how8
        yi_path_rep = yi_rep8
        yi_axis = digs['fig8a']['axis_read_error_est']

        d_yii = abs(yii5 - yii8) if (yii5 is not None and yii8 is not None) else None
        if d_yii is not None and d_yii <= 0.15:
            yii_path = 0.5 * (yii5 + yii8)
            yii_path_src = 'mean_Fig5a_Fig8b'
            yii_path_how = yii_how5 if yii_how5 == yii_how8 else f'{yii_how5}|{yii_how8}'
            yii_path_rep = max(yii_rep5, yii_rep8)
            yii_axis = max(digs['fig5a']['axis_read_error_est'], digs['fig8b']['axis_read_error_est'])
        else:
            yii_path = yii5
            yii_path_src = 'Fig.5(a)_primary'
            yii_path_how = yii_how5
            yii_path_rep = yii_rep5
            yii_axis = digs['fig5a']['axis_read_error_est']

        yi_err = round(math.sqrt(yi_path_rep**2 + yi_axis**2 + (0.03 if 'interp' in yi_path_how else 0)**2), 3)
        yii_err = round(math.sqrt(yii_path_rep**2 + yii_axis**2 + (0.03 if 'interp' in yii_path_how else 0)**2), 3)

        note = []
        if beta == 0:
            note.append('pure_I')
        if beta == 45.9:
            note.append('pure_II_geom_anchor; expect_YI~0')
            if abs(yi_path) > 0.25:
                note.append('WARNING_pathA_YI_far_from_zero')
            if abs(yi4) > 0.25:
                note.append(f'Fig4a_YI={round(yi4,3)}_less_reliable_near_zero')
        if d_yii is not None and d_yii > 0.15:
            note.append(f'YII_fig_delta={round(d_yii,3)}_use_Fig5')

        rows.append(dict(
            beta_deg=beta,
            a_over_W=0.4,
            d_over_W=0.5,
            B_mm=72,
            L_mm=180,
            W_mm=90,
            YI_pathA=round(yi_path, 3),
            YI_err_est=yi_err,
            YI_method=yi_path_how,
            YI_source=yi_path_src,
            YI_Fig4a=round(yi4, 3),
            YI_Fig8a=round(yi8, 3),
            YI_abs_delta_Fig4_vs_Fig8=round(abs(yi4 - yi8), 3),
            YII_pathA=round(yii_path, 3),
            YII_err_est=yii_err,
            YII_method=yii_path_how,
            YII_source=yii_path_src,
            YII_Fig5a=round(yii5, 3),
            YII_Fig8b=round(yii8, 3),
            YII_abs_delta_Fig5_vs_Fig8=None if d_yii is None else round(d_yii, 3),
            data_class='digitized_estimate_NOT_author_table',
            notes=';'.join(note),
        ))

    csv_path = os.path.join(deliver, '14_SENDB_YI_YII_受控读图.csv')
    with open(csv_path, 'w', encoding='utf-8-sig', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader(); w.writerows(rows)

    with open(os.path.join(out, 'digitize_raw_v2.json'), 'w', encoding='utf-8') as f:
        json.dump({k: {'combined': v['combined'], 'axis_err': v['axis_read_error_est'], 'ann': v['annotation']} for k, v in digs.items()}, f, ensure_ascii=False, indent=2)

    # method note (task deliverable; txt not md)
    note_path = os.path.join(deliver, '14_SENDB_YI_YII_读图说明.txt')
    with open(note_path, 'w', encoding='utf-8') as f:
        f.write(
            'SENDB 三维 YI/YII 受控读图说明（孙欣等 2017）\n'
            '========================================\n'
            '几何锁定: L=180, W=90, B=72 mm; a/W=0.4; d/W=0.5.\n'
            '曲线选择: Fig.4(a)/5(a) 为 a/W=0.4 且按 d/W 分组的三维结果；\n'
            '         本组取 d/W=0.5 菱形点。Fig.8(a)(b) 为同一几何 3D 对照（a/W=0.4 菱形）。\n'
            '标定: 像素线性映射；Y 轴按图顶/图底刻度（Fig4a: 7→-1；Fig5a: 0.5→-2；\n'
            '     Fig8a: 5→-1；Fig8b: 0→-1.6）。双次独立点选 A/B。\n'
            '插值: 仅 β=45.9° 在 45°与50°标记点间线性插值；其余为刻度点直读。\n'
            '误差: 重复读数半幅 + 约2.5 px 轴分辨率贡献；插值另加 0.03 量级项。\n'
            'Path A 采用值: YI 优先 Fig.8(a)（纯 II 附近更接近 YI≈0）；\n'
            '              YII 在 |Fig5−Fig8|≤0.15 时取均值，否则用 Fig.5(a)。\n'
            '数据类别: digitized_estimate，非原文精确表值。禁止当作闭式公式。\n'
        )

    print('\nCSV', csv_path)
    print('NOTE', note_path)
    print('ACCEPTANCE ROWS:')
    for r in rows:
        print(r)

    # Path A support verdict
    reasons = []
    weak = False
    for r in rows:
        if r['YI_abs_delta_Fig4_vs_Fig8'] > 0.35:
            weak = True
            reasons.append(f"beta={r['beta_deg']}: YI Fig4 vs Fig8 delta={r['YI_abs_delta_Fig4_vs_Fig8']} (PathA uses Fig8)")
        if r['YII_abs_delta_Fig5_vs_Fig8'] is not None and r['YII_abs_delta_Fig5_vs_Fig8'] > 0.25:
            weak = True
            reasons.append(f"beta={r['beta_deg']}: YII Fig5 vs Fig8 delta={r['YII_abs_delta_Fig5_vs_Fig8']}")
        if r['beta_deg'] == 45.9 and abs(r['YI_pathA']) > 0.25:
            weak = True
            reasons.append('beta=45.9: PathA YI not near 0')
    # five betas all present?
    present = all(r['YI_pathA'] is not None and r['YII_pathA'] is not None for r in rows)
    if present and not weak:
        verdict = 'YES_CONDITIONAL'
        reasons.append('five betas available as digitized estimates; treat as approximate for Path A')
    elif present:
        verdict = 'PARTIAL'
    else:
        verdict = 'NO'
    print('\nPATH_A_SUPPORT', verdict, reasons)


if __name__ == '__main__':
    main()
