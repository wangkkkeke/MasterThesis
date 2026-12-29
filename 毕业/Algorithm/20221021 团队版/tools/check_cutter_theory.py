# 滚刀破岩理论校核：用标定得到的 sigma_c / sigma_t / E，对实测 Fn=46.0 kN、CC=0.0094 做量级与判据检查。
# 用法: python tools/check_cutter_theory.py <sigma_c MPa> <sigma_t MPa> <E GPa>
from __future__ import annotations

import math
import sys

# ---- 实测滚刀工况（out-disc_cutter_roll_dem_cut_vp0025，冻结不改）----
FN_MEAS = 46.0e3        # N，统计区间 x=0.060~0.175 m 的均值
FR_MEAS = 0.43e3        # N
P_NOM = 0.004           # m，名义贯入（相对 FEM 名义自由面 0.075）
P_EFF = 0.00574         # m，相对颗粒顶面 0.07674 的实际压深
R_CUT = 0.216           # m，刀圈半径（17 英寸，网格确认外缘 216.6 mm）
THETA = 38.0            # deg，刃角（由刀圈网格外缘斜率反求，dr/d|z|=-2.94 -> 待复核）
# ---- 文献 ----
LABRA = dict(sig_c=147.3e6, sig_t=10.2e6, E=40e9, Fn=191e3, Fr=19.6e3, p=0.0039, R=0.2413)
LEE = dict(sig_c_lab=115e6, sig_t_lab=25.2e6, E_lab=43.9e9, sig_c_mod=111e6, sig_t_mod=29.9e6,
           Fn=11e3, Fn_max=16.3e3, Fr=1.18e3, Fr_max=1.64e3)


def csm_phi(p, R):
    return math.degrees(math.acos(max(-1.0, 1 - p / R)))


def roxborough(sig_c, p, D, theta):
    return 4 * sig_c * p * math.tan(math.radians(theta) / 2) * math.sqrt(max(D * p - p * p, 0.0))


def main():
    sc = float(sys.argv[1]) * 1e6
    st = float(sys.argv[2]) * 1e6
    E = float(sys.argv[3]) * 1e9
    print(f"input: sigma_c {sc/1e6:.3f} MPa, sigma_t {st/1e6:.3f} MPa, E {E/1e9:.3f} GPa")
    print(f"ratio sigma_c/sigma_t = {sc/st:.2f}   (Labra 岩石 {LABRA['sig_c']/LABRA['sig_t']:.1f}; "
          f"Lee&Choi 室内 {LEE['sig_c_lab']/LEE['sig_t_lab']:.1f}, 模型 {LEE['sig_c_mod']/LEE['sig_t_mod']:.1f})")

    print("\n--- CSM 几何判据 CC = tan(beta), beta = phi/2 ---")
    for lab, p in (("名义 p=4.00 mm", P_NOM), ("实际压深 p=5.74 mm", P_EFF)):
        phi = csm_phi(p, R_CUT)
        print(f"  {lab}: phi {phi:.2f} deg -> CC_CSM tan(phi/2) = {math.tan(math.radians(phi/2)):.4f}")
    cc_meas = FR_MEAS / FN_MEAS
    print(f"  实测 CC = {cc_meas:.4f}; 目标区间（Labra 0.102, Lee&Choi 0.097~0.109）0.09~0.11")
    print(f"  差距倍数（相对 p=5.74 mm 的 CSM）: {math.tan(math.radians(csm_phi(P_EFF, R_CUT)/2))/cc_meas:.1f}x")

    print("\n--- Roxborough-Phillips 单刀法向力 Fn = 4 sigma_c p tan(theta/2) sqrt(D p - p^2) ---")
    D = 2 * R_CUT
    for lab, p in (("p=4.00 mm", P_NOM), ("p=5.74 mm", P_EFF)):
        fn = roxborough(sc, p, D, THETA)
        print(f"  {lab}, theta={THETA:.0f} deg: Fn_RP = {fn/1e3:.2f} kN  (实测 {FN_MEAS/1e3:.1f} kN, "
              f"比值 {FN_MEAS/fn:.2f})")
    for th in (30.0, 45.0, 60.0):
        print(f"    [theta 敏感性 {th:.0f} deg, p=5.74 mm] Fn_RP = {roxborough(sc, P_EFF, D, th)/1e3:.2f} kN")

    print("\n--- 按岩石强度线性换算的文献值 ---")
    k = sc / LABRA["sig_c"]
    print(f"  Labra: Fn {LABRA['Fn']/1e3:.1f} kN * (sigma_c/{LABRA['sig_c']/1e6:.1f}) = {LABRA['Fn']*k/1e3:.2f} kN; "
          f"Fr 换算 {LABRA['Fr']*k/1e3:.2f} kN (实测 Fr {FR_MEAS/1e3:.2f} kN)")
    k2 = sc / LEE["sig_c_mod"]
    print(f"  Lee&Choi 模型: Fn {LEE['Fn']/1e3:.1f}-{LEE['Fn_max']/1e3:.1f} kN * (sigma_c/{LEE['sig_c_mod']/1e6:.0f}) = "
          f"{LEE['Fn']*k2/1e3:.2f}-{LEE['Fn_max']*k2/1e3:.2f} kN")
    print(f"  Lee&Choi Fr 换算 {(LEE['Fr']*k2)/1e3:.3f}-{(LEE['Fr_max']*k2)/1e3:.3f} kN")

    print("\n--- 刚度对比 ---")
    print(f"  本模型 E {E/1e9:.3f} GPa vs Labra {LABRA['E']/1e9:.0f} GPa, Lee&Choi {LEE['E_lab']/1e9:.1f} GPa "
          f"-> 分别为其 {E/LABRA['E']*100:.2f}% 和 {E/LEE['E_lab']*100:.2f}%")
    print(f"  若按线弹性，贯入 5.74 mm 的法向力尺度 E*A 粗估不作为判据，仅提示：E 偏低会导致弹性回弹占比过高。")


if __name__ == "__main__":
    if len(sys.argv) != 4:
        raise SystemExit("usage: check_cutter_theory.py <sigma_c MPa> <sigma_t MPa> <E GPa>")
    main()
