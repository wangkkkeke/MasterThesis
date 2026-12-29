# -*- coding: utf-8 -*-
"""Rebuild 14-series deliverables: P0 error layers, P1 KIII note, P2 Table1."""
import csv, json, math, os

base = r'D:\WK\毕业\thesis_audit_report_2026-10-27\TPB_mixed_mode_lit'
dig_dir = os.path.join(base, '_fig_digitize')

with open(os.path.join(dig_dir, 'digitize_raw_v2.json'), encoding='utf-8') as f:
    raw = json.load(f)


def interp_pair(beta_t, comb):
    keys = sorted(int(k) for k in comb)
    # keys stored as str in json
    comb = {int(k): v for k, v in comb.items()}
    keys = sorted(comb)
    if beta_t in comb:
        return comb[beta_t]['value_mean'], comb[beta_t]['repeat_half_range'], 'exact_marker_tick', None
    for i in range(len(keys) - 1):
        b0, b1 = keys[i], keys[i + 1]
        if b0 <= beta_t <= b1:
            v0, v1 = comb[b0]['value_mean'], comb[b1]['value_mean']
            t = (beta_t - b0) / (b1 - b0)
            v = v0 + t * (v1 - v0)
            rep = max(comb[b0]['repeat_half_range'], comb[b1]['repeat_half_range'])
            # verifiable local shift from nearest lower tick under linear assumption
            sens = abs(v - v0)
            return v, rep, f'linear_interp_between_{b0}_and_{b1}', sens
    return None, None, 'missing', None


def pixel_err(rep, axis_err):
    return round(math.sqrt(rep ** 2 + axis_err ** 2), 4)


betas = [0, 10, 20, 30, 45.9]
rows = []
for beta in betas:
    yi4, r4, how4, s4 = interp_pair(beta, raw['fig4a']['combined'])
    yi8, r8, how8, s8 = interp_pair(beta, raw['fig8a']['combined'])
    yii5, r5, how5, s5 = interp_pair(beta, raw['fig5a']['combined'])
    yii8, r8b, how8b, s8b = interp_pair(beta, raw['fig8b']['combined'])

    pe4 = pixel_err(r4, raw['fig4a']['axis_err'])
    pe8 = pixel_err(r8, raw['fig8a']['axis_err'])
    pe5 = pixel_err(r5, raw['fig5a']['axis_err'])
    pe8b = pixel_err(r8b, raw['fig8b']['axis_err'])

    d_yi = abs(yi4 - yi8)
    d_yii = abs(yii5 - yii8)

    # Path A adopted values (unchanged policy)
    yi_adopt = yi8
    yi_src = 'Fig.8(a)_preferred'
    if d_yii <= 0.15:
        yii_adopt = 0.5 * (yii5 + yii8)
        yii_src = 'mean_Fig5a_Fig8b'
    else:
        yii_adopt = yii5
        yii_src = 'Fig.5(a)_primary'

    # interpolation sensitivity: only when interpolated; else NA
    yi_interp_sens = s8 if how8.startswith('linear') else 'NA'
    yii_interp_sens = None
    if how5.startswith('linear') or how8b.startswith('linear'):
        vals = [x for x in (s5, s8b) if x is not None]
        yii_interp_sens = round(max(vals), 4) if vals else 'NA'
    else:
        yii_interp_sens = 'NA'

    note = []
    if beta == 0:
        note.append('pure_I')
    if beta == 45.9:
        note.append('pure_II_geom_anchor')
        note.append('retain_YI=-0.136_NOT_forced_to_zero')
        note.append(f'|YI_pathA|={abs(yi_adopt):.3f}')
        note.append(f'cross_fig_diff_YI_at_45.9={d_yi:.3f}')
        note.append(
            'residual_vs_cross_diff: magnitudes_comparable_but_cross_diff_is_NOT_statistical_coverage'
        )
        note.append(f'|KI/KII|~|YI/YII|={abs(yi_adopt/yii_adopt):.3f}')

    rows.append({
        'beta_deg': beta,
        'a_over_W': 0.4,
        'd_over_W': 0.5,
        'B_mm': 72,
        'L_mm': 180,
        'W_mm': 90,
        # raw per figure
        'YI_Fig4a': round(yi4, 3),
        'YI_Fig8a': round(yi8, 3),
        'YII_Fig5a': round(yii5, 3),
        'YII_Fig8b': round(yii8, 3),
        # adopted
        'YI_pathA': round(yi_adopt, 3),
        'YI_pathA_source': yi_src,
        'YII_pathA': round(yii_adopt, 3),
        'YII_pathA_source': yii_src,
        # layer 1: pixel reading error per figure (NOT combined with cross-fig)
        'pixel_reading_error_YI_Fig4a': pe4,
        'pixel_reading_error_YI_Fig8a': pe8,
        'pixel_reading_error_YII_Fig5a': pe5,
        'pixel_reading_error_YII_Fig8b': pe8b,
        # layer 2: consistency metric, NOT called statistical error
        'cross_figure_difference_YI': round(d_yi, 3),
        'cross_figure_difference_YII': round(d_yii, 3),
        # layer 3
        'interpolation_sensitivity_YI': yi_interp_sens if yi_interp_sens == 'NA' else round(yi_interp_sens, 4),
        'interpolation_sensitivity_YII': yii_interp_sens if yii_interp_sens == 'NA' else round(yii_interp_sens, 4),
        'YI_method': how8,
        'YII_method': how5 if how5 == how8b else f'{how5}|{how8b}',
        'same_geometry_confirmed': 'yes_aW0.4_dW0.5_B72_3D_Y_def_eq1_2',
        'data_class': 'digitized_estimate_NOT_author_table',
        'notes': ';'.join(note),
    })

csv_y = os.path.join(base, '14_SENDB_YI_YII_受控读图.csv')
with open(csv_y, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

# --- P2 Table 1 ---
# specimen-level Pcr from Sun 2017 Table 1 (already verified in doc 13)
specimens = [
    ('0-1', 0.0, 5.360),
    ('0-2', 0.0, 5.845),
    ('0-3', 0.0, 5.366),
    ('0-4', 0.0, 5.607),
    ('0-5', 0.0, 5.345),
    ('10-1', 10.0, 5.926),
    ('10-2', 10.0, 5.688),
    ('10-3', 10.0, 5.990),
    ('20-1', 20.0, 6.107),
    ('20-2', 20.0, 6.626),
    ('20-3', 20.0, 6.675),
    ('30-1', 30.0, None),  # damaged
    ('30-2', 30.0, 7.616),
    ('30-3', 30.0, 6.605),
    ('45.9-1', 45.9, 11.304),
    ('45.9-2', 45.9, 10.787),
    ('45.9-3', 45.9, 10.563),
    ('45.9-4', 45.9, 10.234),
    ('45.9-5', 45.9, 10.172),
]

y_map = {r['beta_deg']: r for r in rows}
W_m, B_m, a_m = 0.090, 0.072, 0.036  # a/W=0.4

def knom(P_kN, Y):
    if P_kN is None or Y is None:
        return None
    P = P_kN * 1000.0  # N
    return P * math.sqrt(math.pi * a_m) / (2.0 * W_m * B_m) * Y  # Pa*sqrt(m) = N/m^{1.5}

p2_rows = []
for sid, beta, pcr in specimens:
    yr = y_map[beta]
    yi, yii = yr['YI_pathA'], yr['YII_pathA']
    ki = knom(pcr, yi)
    kii = knom(pcr, yii)
    if pcr is None:
        status_p = 'missing_damaged_preload'
        status_k = 'missing_no_Pcr'
    else:
        status_p = 'original_Table1'
        status_k = 'computed_pathA_nominal_NOT_author_reported'
    p2_rows.append({
        'specimen_id': sid,
        'beta_deg': beta,
        'a_over_W': 0.4,
        'd_over_W': 0.5,
        'B_mm': 72,
        'L_mm': 180,
        'W_mm': 90,
        'Pcr_kN': '' if pcr is None else pcr,
        'Pcr_unit': 'kN',
        'Pcr_status': status_p,
        'Pcr_source': 'Sun2017 Table1 p.2891',
        'author_reported_KI_MPam05': 'missing',
        'author_reported_KII_MPam05': 'missing',
        'author_fracture_param_note': 'Table1_only_lists_beta_and_Pcr;_no_KI_KII_columns',
        'YI_pathA': yi,
        'YII_pathA': yii,
        'Y_source': '14_SENDB_YI_YII_受控读图.csv digitized_estimate',
        'Y_status': 'digitized_estimate',
        'KI_nom_MPam05': '' if ki is None else round(ki / 1e6, 4),
        'KII_nom_MPam05': '' if kii is None else round(kii / 1e6, 4),
        'K_formula': 'K=P*sqrt(pi*a)/(2*W*B)*Y ; P from Pcr; Y digitized',
        'K_status': status_k,
        'notes': 'do_not_treat_Knom_as_independent_of_Pcr_validation',
    })

# group means (valid Pcr only)
p2_mean = []
from collections import defaultdict
g = defaultdict(list)
for r in p2_rows:
    if r['Pcr_kN'] != '':
        g[r['beta_deg']].append(r)
for beta in betas:
    items = g[beta]
    ps = [float(x['Pcr_kN']) for x in items]
    mean_p = sum(ps) / len(ps)
    yr = y_map[beta]
    ki = knom(mean_p, yr['YI_pathA'])
    kii = knom(mean_p, yr['YII_pathA'])
    p2_mean.append({
        'beta_deg': beta,
        'n_valid': len(ps),
        'Pcr_mean_kN': round(mean_p, 3),
        'Pcr_min_kN': round(min(ps), 3),
        'Pcr_max_kN': round(max(ps), 3),
        'YI_pathA': yr['YI_pathA'],
        'YII_pathA': yr['YII_pathA'],
        'KI_nom_from_meanP_MPam05': round(ki / 1e6, 4),
        'KII_nom_from_meanP_MPam05': round(kii / 1e6, 4),
        'author_reported_KI_KII': 'missing',
        'data_note': 'meanP_and_Knom_are_derived;_not_Table1_columns',
    })

csv_p2 = os.path.join(base, '14_SENDB_Table1_实验对照_P2.csv')
with open(csv_p2, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(p2_rows[0].keys()))
    w.writeheader()
    w.writerows(p2_rows)

csv_p2m = os.path.join(base, '14_SENDB_Table1_按β汇总_P2.csv')
with open(csv_p2m, 'w', encoding='utf-8-sig', newline='') as f:
    w = csv.DictWriter(f, fieldnames=list(p2_mean[0].keys()))
    w.writeheader()
    w.writerows(p2_mean)

# --- note file ---
yi459 = [r for r in rows if r['beta_deg'] == 45.9][0]
note_path = os.path.join(base, '14_SENDB_YI_YII_读图说明.txt')
with open(note_path, 'w', encoding='utf-8') as f:
    f.write(
        'SENDB 三维 YI/YII 受控读图说明（孙欣等 2017）— P0/P1/P2 修订版\n'
        '================================================================\n'
        '\n'
        '【验收结论（锁定）】\n'
        '路径 A 的文献几何系数输入已初步具备，允许开展近似换算和方案评估；\n'
        '尚不具备将读图误差视为完整不确定度、或据此宣称完成定量验证的条件。\n'
        '\n'
        '【几何与曲线选择】\n'
        'L=180, W=90, B=72 mm; a/W=0.4; d/W=0.5。\n'
        'Fig.4(a)/5(a)：a/W=0.4 按 d/W 分组的三维标定；本组取 d/W=0.5 菱形点。\n'
        'Fig.8(a)(b)：同一几何 3D 对照（a/W=0.4 菱形，d/W=0.5）。\n'
        '系数定义与式(1)(2)一致；不混入其他 a/W、d/W 或厚度组合。\n'
        '\n'
        '【标定与数字化】\n'
        '像素线性映射；Y 轴顶→底：Fig4a 7→-1；Fig5a 0.5→-2；Fig8a 5→-1；Fig8b 0→-1.6。\n'
        '双次独立点选 A/B。β=0/10/20/30 为刻度点直读；β=45.9 在 45°与50°间线性插值。\n'
        'Y_II 保留符号，不取绝对值。β=45.9 的 Y_I=-0.136 不人为改零。\n'
        '\n'
        '【P0 误差分层——差异 ≠ 误差】\n'
        '字段含义：\n'
        '1) pixel_reading_error_* : 单图内部坐标标定/线宽/点选造成的读取误差\n'
        '   （重复读数半幅与约2.5 px 轴分辨率贡献的合成，仅限该图）。\n'
        '2) cross_figure_difference_* : 同几何不同图件结果的绝对差异；一致性指标，\n'
        '   不称为统计误差，不与 pixel_reading_error 相加或平方和合成总误差。\n'
        '3) interpolation_sensitivity_* : 仅插值点填写；取线性插值相对下侧刻度点的\n'
        '   位移 |Y(45.9)-Y(45)| 作为可核查的局部插值敏感量；非插值点填 NA。\n'
        '\n'
        'β=45.9° Y_I 残差说明：\n'
        f"  Fig.4a Y_I = {yi459['YI_Fig4a']}\n"
        f"  Fig.8a Y_I = {yi459['YI_Fig8a']}\n"
        f"  采用值 YI_pathA = {yi459['YI_pathA']}（Fig.8 优先）\n"
        f"  该点 cross_figure_difference_YI = {yi459['cross_figure_difference_YI']}\n"
        f"  |残差|={abs(yi459['YI_pathA']):.3f} 与该点跨图差 {yi459['cross_figure_difference_YI']} "
        '数值接近，\n'
        '  但跨图差不可解释为统计意义上的误差覆盖；故保留负值与插值标记，\n'
        '  继续标注为图件精度限制，不做归零。\n'
        f"  当前 |YI/YII|≈{abs(yi459['YI_pathA']/yi459['YII_pathA']):.3f}，Mode II 主导但未证明 KI=0。\n"
        '\n'
        '【P1 K_III 原文证据状态】\n'
        '分类：原文提及可计算 K_III，但没有公开数值。\n'
        '证据：§2.2 M 积分构造状态(2c)给出 K_III 求法（式16）；正文/图件公开结果为\n'
        'Y_I、Y_II、T* 及前沿分布（Fig.3/4/5/8/9/10），未见 K_III 或 Y_III 数值曲线/表。\n'
        '中间 80%：原文对已报告的 I/II（及 T*）取裂纹前沿中间 80% 平均；\n'
        '不能据此推断 K_III 在中间 80% 可忽略。\n'
        '路径 A 适用范围（锁定）：\n'
        '使用文献三维 Y_I、Y_II 进行 I/II 混合型断裂参数的名义换算，\n'
        '不扩展为三模态断裂参数验证。\n'
        '\n'
        '【P2 Table 1】\n'
        '见 14_SENDB_Table1_实验对照_P2.csv（试件级）与\n'
        '14_SENDB_Table1_按β汇总_P2.csv（按β均值）。\n'
        '原文 Table1 仅 β 与 Pcr(kN)；作者报告的 KI/KII 标为 missing。\n'
        'KI_nom/KII_nom 为路径 A 二次换算结果，状态 computed_pathA_nominal，\n'
        '不得伪装为原文实验结果。相同 Y 下 K∝P，峰载对比与 K 对比非独立证据。\n'
        '\n'
        '数据类别: digitized_estimate / original_Table1 / computed_pathA_nominal。\n'
        '禁止当作闭式公式；禁止把读图估值写成原文精确表值。\n'
    )

print('Wrote', csv_y)
print('Wrote', csv_p2)
print('Wrote', csv_p2m)
print('Wrote', note_path)
print('--- Y rows ---')
for r in rows:
    print(r['beta_deg'], 'YI', r['YI_Fig4a'], r['YI_Fig8a'], 'd', r['cross_figure_difference_YI'],
          'YII', r['YII_Fig5a'], r['YII_Fig8b'], 'd', r['cross_figure_difference_YII'],
          'adopt', r['YI_pathA'], r['YII_pathA'])
print('--- P2 means ---')
for r in p2_mean:
    print(r)
