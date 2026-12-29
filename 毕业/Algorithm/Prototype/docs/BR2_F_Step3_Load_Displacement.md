# BR2_F Step 3 — Load–Displacement Observation

**Source:** frozen `Result/BR2_F/curve/history.csv`  
**Figure:** `Result/BR2_F/curve/load_displacement.png`  
**Summary CSV:** `Result/BR2_F/curve/load_displacement_annotated.csv`  
**Date:** 2026-07-30  
**Prerequisite:** Step 1 VTK review — no major anomaly (user)

---

## Observation

| Item | Value |
|------|------:|
| Peak step | 134000 |
| Peak load | 1.812×10³ N |
| Peak displacement | 3.350×10⁻⁴ m |
| First break step | 135015 |
| Sample near first break | step 136000, load ≈ 1.719×10³ N |

Narrative:

```text
Rising branch
    ↓
Peak load @ step 134000
    ↓
First bond break @ step 135015
    ↓
Load collapse / post-peak (sampled history)
```

---

## Conclusion

| Check | Result |
|-------|--------|
| Clear rising branch | YES |
| Identifiable peak | YES |
| Softening / drop after peak | YES (history after peak) |
| Peak vs first-break ordering | Physically consistent (peak then break) |

**Step 3 status:** PASS (qualitative P–u shape for observation case)

**Note:** `U_MAX` / `Ft` remain temporary verification parameters — this is **not** calibrated strength validation (<5% analytical). That belongs to Step 4.

**Next:** Step 2 stress field check (σxx / σyy / principal) vs Brazilian expectation; then Step 4 verification matrix.
