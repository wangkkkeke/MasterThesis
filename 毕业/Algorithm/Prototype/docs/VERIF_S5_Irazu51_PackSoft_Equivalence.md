# Verification Note — S5 Irazu51 Packing + Soft Equivalence

**Document type:** Verification (not Architecture)  
**Related:** `docs/VERIF_S5_Comparison_Metric.md` (ACCEPTED) — **metric unchanged**  
**Scope:** Irazu51 Strip L symbiotic vs full-disk Pure DEM  
**Status:** ACCEPTED (promoted 2026-09-09)  
**Frozen OUT:** `Result/S5_IRAZU51_L/`  
**Does not overwrite:** Strip L fracture/through/soft formal results (`BR2_D3_STRIP_FRAC_IRAZU51_L`)

---

## 1. Purpose

`VERIF_S5` 主门仍是：

\[
\frac{\lvert P_{\mathrm{dem}}^{\mathrm{pure}}-P_{\mathrm{dem}}^{\mathrm{strip}}\rvert}{P_{\mathrm{dem}}^{\mathrm{strip}}}\le 20\%
\]

诊断链表明：名义规格同代时，若 Pure 与 Strip 的 **packing 状态** 与 **软化通道** 不对等，则各自 \(P_{\mathrm{dem}}\) 峰不可比。本 Note 冻结 **Irazu51 对照的对等条件**（实现层），不修改 ADR025，也不改 \(P_{\mathrm{dem}}\) 定义。

---

## 2. Frozen comparison recipe (Irazu51)

### 2.1 Common (unchanged mechanics knobs)

| Item | Value |
|------|--------|
| Geometry | \(R_d=0.0255\,\mathrm{m}\), \(t=0.026\,\mathrm{m}\) |
| Material | MAT_IRAZU (\(E=15\,\mathrm{GPa}\), \(\nu=0.24\), \(f_t=1.5\,\mathrm{MPa}\)) |
| Load | \(U=2.5\times10^{-4}\,\mathrm{m}\), same ramp/dt |
| Bond track | SPRING_CENTER + A6 polar Ft (20×/3×) |
| Plate kn formula | \(E\cdot(2R_{\mathrm{nom}})\), \(R_{\mathrm{nom}}=0.00075\,\mathrm{m}\) |
| S5 metric | \(P_{\mathrm{dem}}=0.5(|R_{\mathrm{top}}^{\mathrm{dem}}|+|R_{\mathrm{bot}}^{\mathrm{dem}}|)\) |

**Explicitly not scanned for this gate:** `kn/ks/Ft` calibration sweeps.

### 2.2 Strip (reference)

| Item | Value |
|------|--------|
| Driver | `driver_br2_d3_strip_fracture.c` track L |
| OUT | `Result/BR2_D3_STRIP_FRAC_IRAZU51_L/` |
| DEM domain | strip band `band_half=0.25 R_d` |
| Soft | A8 surrogate: `crack_damage` → FEM `E`, plate `kn`, FF stiffness/capacity |
| Reference peak (this campaign) | \(P_{\mathrm{dem}}^{\mathrm{strip}}=1.71811749\times10^{3}\) |

### 2.3 Pure DEM (equivalence requirements)

| Item | Required |
|------|----------|
| Driver | `driver_br2_irazu_puredem.c` |
| Morphology | full-disk (protocol) |
| Pack seed | `BR2_IRAZU_PACK_SEED` (same as Strip) |
| Pack cleanup | `hard_shrink_zero=1` → residual PP overlap **0** |
| Place radius | Strip `R_used` ref \(6.81867\times10^{-4}\,\mathrm{m}\) |
| Place density | `BR2_PHI_PLACE=0.44` (target); report achieved `phi_3d` |
| Soft | A8-equivalent on Pure: same `DAMAGE_ALPHA=0.98` and floors; apply to **plate kn + FF kn/ks + Ft capacity**; **no FEM** (none present) |
| Env (probe) | `BR2_DIAG_A8P=1`, `BR2_PHI_PLACE=0.44` |

### 2.4 INFO only (not S5 gate)

- Post-peak soft ratio, through-crack, crack field  
- Same-U diagnostic ratios  
- Band-window plate force (`BR2_DIAG_BAND`)

---

## 3. Sign-off result (promoted 2026-09-09)

| Side | \(P_{\mathrm{dem}}^{\mathrm{peak}}\) | Notes |
|------|--------------------------------------:|-------|
| Strip L | \(1.718\times10^{3}\) | frozen campaign ref |
| Pure A8P `phi_place=0.44` | \(1.805\times10^{3}\) | soft after FB; `d_end≈0.31` |
| Relative error | **5.06%** | ≤20% → **PASS** |

Frozen evidence: `Result/S5_IRAZU51_L/report/s5_compare.csv`  
Provenance: `Result/S5_IRAZU51_L/report/promote_record.csv`

Reproduce:

```text
set BR2_DIAG_A8P=1
set BR2_PHI_PLACE=0.44
proto_br2_irazu_puredem.exe
```

---

## 4. Promote rule

- **PROMOTED 2026-09-09** into `Result/S5_IRAZU51_L/report/`.  
- Strip L morphology/through/post-peak formal OUT remains authoritative and was not modified for this gate.  
- Pure soft here is **peak-equivalence only**; it does not redefine S5 to require through-crack on Pure.

---

## 5. Relation to prior diagnostics

```text
measurement OK → contact count not main → early ~2× from packing
→ clear PP overlap shrinks gap → match R/phi needed
→ strip global phi≠full-disk target → mid phi~0.44–0.47
→ residual peak FAIL from missing Pure soft (=Strip A8)
→ A8-equiv soft + phi=0.44 → S5 PASS (~5%, promoted)
```
