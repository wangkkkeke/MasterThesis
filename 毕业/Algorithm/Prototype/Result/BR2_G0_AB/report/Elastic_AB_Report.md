# Elastic A/B — BR2_G0 vs BR2_F

**Purpose:** ADR024 review — G0 no-BC path not elastically dead/anomalous.
**Not required:** P–u identity (packing / BC / onset differ).

| | BR2_F | BR2_G0_AB |
|--|--:|--:|
| geometry | SC + BC | SC + Clip, no BC |
| peak load | 1.6982e+03 | 7.3351e+04 |
| peak disp | 3.2500e-04 | 2.3000e-03 |
| load onset disp | 2.0500e-04 | 1.6000e-03 |
| max PF_active | 38 | 36 |
| max PF_force | 3.487e+01 | 9.287e+04 |

## Gates

- `F_elastic_window_has_load`: **PASS**
- `G0_window_has_load`: **PASS**
- `G0_rising_after_onset`: **PASS**
- `F_rising_after_onset`: **PASS**
- `F_PF_active_pos`: **PASS**
- `G0_PF_active_pos`: **PASS**
- `G0_energy_nonneg`: **PASS**
- `F_energy_nonneg`: **PASS**
- `onset_order_consistent_with_no_BC`: **PASS**

## Verdict: **PASS_NO_ANOMALY**

## Notes

1. BR2_F engages earlier (BC rims). G0 onset tracks plate travel over mesh/Rd gap.
2. Absolute peak load is not an identity gate.
3. Default driver switch still needs G0 fracture acceptance.
