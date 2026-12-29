# BR2 RSA Packing — New Case Line (not BR2_F freeze)

**Date:** 2026-07-30  
**Driver:** `driver/driver_br2_rsa_packing.c`  
**Output:** `Result/BR2_RSA_Packing/`  
**Frozen untouched:** `Result/BR2_F/` (SC lattice)

---

## Purpose

Keep SC lattice as **regression / G-MIG baseline**.  
Add a parallel **disk RSA** packing line for random (non-lattice) DEM generation.

```text
BR2_F (SC)     — frozen evidence / Legacy==Emit
BR2_RSA        — random sequential addition in disk (this probe)
BR2_Dense*     — future: RSA + compaction (not started)
```

---

## Method

- API: `packing_generate_rsa_region` (G4-3)
- Region: disk centers with `r <= RD - R`
- Seed: `PACKING_SEED_THESIS` (reproducible)
- Same geometric scale as BR2: `RD=0.05`, `R=0.0025`

---

## Run

```bash
# MSYS2 UCRT64
make br2_rsa_pack
./proto_br2_rsa_pack.exe
```

---

## First run result (2026-07-30)

| Metric | Value |
|--------|------:|
| n_accepted | 200 / 200 |
| SC lattice ref (same R) | ≈293 |
| area fraction φ | ≈0.50 |
| min_dist / 2R | ≈1.001 |
| overlap pairs | 0 |
| Proxy / Free | 135 / 65 |
| bonds (DISTANCE rcut=2.6R) | 271 |
| pack_rc | 0 |

VTK: `Result/BR2_RSA_Packing/vtk/Particle_rsa.vtk`, `Bond_rsa.vtk`

---

## Limits (explicit)

| Item | Status |
|------|--------|
| No overlap (dist > 2R) | Required |
| Random positions | YES (RSA) |
| Dense as SC/hex | **NO** — RSA usually lower φ |
| Gravity / compaction densification | **Option A done** → `Result/BR2_DenseRandom/` |
| Replace BR2_F packing | **Forbidden** |

---

## Next (if denser random needed)

1. **Option A (done path):** `make br2_dense` → `Result/BR2_DenseRandom/`
   RSA → soft densify → CONTACT bonds (still 2D)
2. **Option B (not started):** true 3D cylinder/disk-thickness RSA (+ densify)

---

## Option A driver

```bash
make br2_dense
./proto_br2_dense.exe
```
