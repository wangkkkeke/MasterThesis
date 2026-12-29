# Progress Tracker

## M6 — ADR015-based Benchmark Validation

```text
M6 — ADR015-based Benchmark Validation

✓ ADR015 Framework Migration PASS
✓ BR2 Elastic Definition Frozen
✓ BR2 Elastic Physical Consistency PASS
✓ BR2 CasePackage Frozen + Postprocess re-run
✓ BR2-A1 Pure FEM vs Hondros (err_t≈4%, err_ratio≈3.7%)
✓ BR2 ObservationSpec + force_displacement / bond_history
✓ ADR016 Loading Architecture v1.0 Frozen
  (Motion / Contact / Reaction / Plate VTK)
```

## M7 — Mode I Documentation Baseline + Driver Phase-1

```text
M7 — Mode I baseline → algorithm verification

✓ ModeI_Fracture_Definition Accepted Frozen
✓ ModeI_ValidationPlan Accepted Frozen
✓ Prototype_Postprocess_Standard v1.0 Accepted Frozen
✓ ModeI_CaseConfiguration Draft (Phase-1 Evidence)
✓ Mode I Phase-1 Observables — EVIDENCE_COMPLETE

Parked (not current focus):
Mode I Phase-2 Fracture Initiation
```

## M8 — BR2 Observation（post loading freeze）

```text
M8 — Observation capability (loading frozen)

[x] P1 Line Probe
[x] P2 Stress contour VTK
```

## M9 — BR2 Fracture

```text
M9 — BR2 Fracture

✓ Phase 1  Definition                         PASS (Frozen)
✓ Phase 2  Observation Pipeline               PASS (Frozen)
✓ Phase 3  Physical Observation & Visualization
         → Layer3 Observation Complete

Do not reopen Phase-2 gates / CSV contracts.
Do not reopen ADR016 loading stack.
```

```text
Definition
    ↓
Observation Pipeline   ← Phase 2 Frozen
    ↓
Physical Observation   ← Phase 3 (Layer3 Complete; not Fracture Validation PASS)
```

## M10 — BR2 Physical Validation（post development）

```text
M10 — BR2 Physical Validation

Plan Frozen: docs/BR2_PhysicalValidation.md
ADR016: Frozen (no Motion/Contact/Reaction changes)

Roadmap:
[x] A1 Hondros Line Load (center) — Done (BR2_A1)
[x] A2 Uniform/Line probe + A2.1 FEM diameter x=0 (A1) — Complete
[ ] A3 Parabolic Arc (deferred until A2 figure used)
[ ] A4 Measured p(θ) → fit → Selected Reference Model (identify, not prove)

Tracks: Analytical | Numerical Contact p(θ) | Literature trends
Friction analytics: Discussion only (not primary Validation)
```

## M12 — ADR024 / Baseline-G0（default geometry promoted）

```text
M12 Complete (2026-08-04)

Pipeline (default geometry):
  Geometry Extractor → SC + Clip → No BC → Loading → Elastic → Fracture

Acceptance (all recorded; Result/BR2_F never overwritten):
  (1) Loading Acceptance     Result/BR2_G0      PASS
  (2) Elastic A/B            Result/BR2_G0_AB   PASS_NO_ANOMALY
  (3) Fracture Observation   Result/BR2_G0_F    Phase2 PASS / Layer3 COMPLETE

Dual baseline (governance):
  Baseline-G0  daily entry:  make br2  →  br2_g0_f  →  Result/BR2_G0_F
  Baseline-F   legacy only:  make br2_f             →  Result/BR2_F  (frozen)
  Numbers G0↔F not identity; capability gates inherit; BC default OFF

Suite:
  make br2_g0 | br2_g0_ab | br2_g0_f   (reproduction)
  docs: ADR024_Initial_Geometry_Construction.md §2.6 / §6
```

## Phase 2 — Accepted (Architecture Refactor PASS, Physics Semantics Frozen)

**Status:** **Accepted**（2026-08-08）  
**Verdict:** Architecture Refactor **PASS** · Physics Semantics **Frozen**  
**Record:** `docs/ADR027_Phase2_Neighbor_Builder.md`

```text
Before: bond_search = find + decide + write bond (+ policy)
After:  Neighbor → CandidateList → Default Bond Builder (legacy 1:1 adapter)
          → Bond table → bond_create → bond_force
```

DoD met: id_a < id_b canonical pairs; INTERFACE role order preserved;
setup hard gates PASS; BR2_Strip bonds 199≡199. No PP-C / Soft Contact / PC-J.

**Next (not yet ordered):** Phase **2.5** Generator independence verification
(same mesh/material/driver; only SC→Random/Dense) — prove “arrangement-agnostic
auto bond” before Phase 3 PP Law. Do **not** rush Soft Contact.

## M14 — ADR027 Capability Framework（Frozen route, 2026-08-06）

```text
M14 — Capability Framework (ADR027)

Status: Accepted — Frozen route (md complete)
Doc:    docs/ADR027_Capability_Framework.md

Core:
  Capabilities parallel (not serial replacement)
  Generator ⊥ Neighbor ⊥ Builder ⊥ Law
  PP (Contact | Bond | C+B by Law) ⊥ PC (Proxy | Projection | …)
  Default backend = legacy-equivalent until Phase gates

Phases (execution only after explicit order):
  P0 lock → P1 audit [DONE 2026-08-08: docs/ADR027_Phase1_CAP_Audit.md]
  → P2 N/Bld split [ACCEPTED 2026-08-08: Architecture Refactor PASS,
                     Physics Semantics Frozen —
                     docs/ADR027_Phase2_Neighbor_Builder.md]
  → P2.5 Generator independence [PASS 2026-08-08:
                     docs/ADR027_Phase2.5_Generator_Independence_Result.md
                     Result/ADR027_Phase2.5/ — SC vs RSA, mid provenance equal]
  → P3 PP Law [ACCEPTED 2026-08-08:
                     PP Interaction Law Capability PASS, Legacy Physics Preserved
                     docs/ADR027_Phase3_PP_Interaction_Law.md]
  → P4.0 PC Projection Data Contract [ACCEPTED 2026-08-10 — CLOSED as contract only:
                     docs/ADR027_Phase4.0_PC_Projection_Data_Contract.md
                     include/pc_projection_attach.h — types only; no force kernel;
                     MUST NOT claim Projection implemented/validated]
  → P4.1 Single Particle–Face Evidence [PASS 2026-08-10:
                     docs/ADR027_Phase4.1_PC_Projection_Evidence.md
                     Result/ADR027_Phase4.1/ — gates+VTK;
                     NOT BR2; NOT product coupling default]
  → P4.2 Strip far-FEM + multi-attach smoke [PASS 2026-08-10:
                     docs/ADR027_Phase4.2_Multi_Attach_Smoke.md
                     Result/ADR027_Phase4.2/ — 6 attach, NOT BR2]
  → P4.3 NEVER vs PP-break contrast [PASS 2026-08-10:
                     docs/ADR027_Phase4.3_NEVER_vs_PP_Break.md
                     Result/ADR027_Phase4.3/]
  → P4 problem def: docs/ADR027_Phase4_PC_Projection_Interface.md

Roadmap node (frozen 2026-08-10):
  P2    Neighbor → Candidate → Builder        Accepted
  P2.5  Generator Independence                Accepted
  P2.5/P3 defaults: Bond-led / Proxy untouched by P4.*
  P3    PP Interaction Law                    Accepted
  P4.0  PC Projection Data Contract           Accepted (contract closed)
  P4.1  Single Particle–Face Evidence         PASS
  P4.2  Strip far-FEM + multi-attach smoke    PASS
  P4.3  NEVER vs PP-break contrast            PASS
  P4 evidence chain 4.0–4.3                   CLOSED (concept evidence)
  P5.0 Coupling pre-integration contract audit [PASS 2026-08-10]
  P5.1 product coupling PC gate [PASS 2026-08-10]
  P5.2 Projection-only (no Proxy) smoke [PASS CLOSED 2026-08-10:
        docs/ADR027_Phase5.2_Projection_Only_Smoke.md —
        n_proxy=0 independent PC coupling; Smoke layer STOP]
  Capability closed claim (frozen):
        contract → coupling gate → Projection-only run = min capability loop
        NOT = BR2 physical acceptance
  Next (Plan Frozen, NOT ordered):
        docs/ADR027_BR2_Projection_Integration_Plan.md
        BR2 Projection Integration / Physical Acceptance
        (DEM-internal fracture narrative; NOT “swap Projection into BR2”)
  BR2 Projection Integration / Physical Acceptance [ACCEPTED PASS 2026-08-10:
        docs/ADR027_BR2_Projection_Integration_PA.md
        Result/BR2_Projection_PA/ — DEM first_break; iface=0;
        experimental path ONLY; product BR2_Strip Proxy unchanged]
  Next (Plan Frozen, NOT ordered):
        docs/ADR027_BR2_Projection_vs_Proxy_Compare_Plan.md
        Projection vs Proxy physical consistency compare
        (NOT delete Proxy; NOT new default)
  BR2 Projection vs Proxy Compare [PASS CLOSED 2026-08-10:
        Conditional Agreement / Mechanism Non-equivalence
        docs/ADR027_BR2_Projection_vs_Proxy_Compare.md
        peak_dem≈same; peak_load~+25%; Proxy=all PF, Proj=all DEM;
        Projection ≠ replacement; default Proxy; STOP (no kn retune)]
  Peak-load delta attribution [
        Attribution Closed / STOP — no parameter tuning, no default switch.
        2026-08-10; docs/ADR027_Peak_Load_Delta_Attribution.md
        A→A′ +5.3% (~21% Δ, PF fracture); A′→B +19.2% (~79% Δ, Interface law);
        A→B +25.4%; peak_dem≈same; early +2.6%; gap in peak_fem;
        Projection ≠ Proxy replacement; default Proxy]
  Optional next (NOT ordered / NOT entered):
        Interface load-transfer / peak_fem attribution
  Projection BR2 Baseline Physical Acceptance Phase A [COMPLETE 2026-08-12:
        docs/ADR027_BR2_Projection_Baseline_Physical_Acceptance.md
        Result/BR2_Projection_Baseline_A/
        M1 PASS (DEM interior, iface=0); M2 FAIL (first_break r/Rd~0.71 not center);
        M3 INCOMPLETE (P-d + sigma_t_eq only); Phase B NOT ordered]
  Phase B First-break sensitivity [COMPLETE 2026-08-12 Partial Support:
        docs/ADR027_BR2_Projection_PhaseB_FirstBreak_Sensitivity.md
        reinterpret: docs/ADR027_PhaseB_Interpretation_Teacher_Questions.md
        NOT solved: penetration(t); packing; M2 not promoted as main line]
  Phase B-prime penetration(t) [COMPLETE 2026-08-12:
        docs/ADR027_PhaseB_Prime_Penetration_Evidence.md
        Result/BR2_Projection_PhaseB_Prime/penetration_summary.csv
        B2 fast: max_delta_ss ~4.5x baseline; slow ~0 until late load
        B1: pen_plate vs delta_ss decouple; embed!=first_break causal]
  Phase C packing [COMPLETE 2026-08-12:
        docs/ADR027_PhaseC_Packing_Penetration_Result.md
        Result/BR2_Projection_PhaseC/summary.csv — SC best init+δ; RSA/DENSE init overlap]
  Phase C-prime region-aware [COMPLETE 2026-08-12:
        docs/ADR027_PhaseC_RA_RegionAware_Packing_Result.md
        GEOM_GATE all PASS; RSA-RA bond=0 sparse]
  Phase C-double-prime density [COMPLETE obs 2026-08-12:
        docs/ADR027_PhaseC_Density_Connectivity_Result.md
        GEOM all PASS; RSA_TOUCH* bond=0 — gap_tol vs packing gap mismatch]
  PP Neighbor gap diag [COMPLETE 2026-08-12:
        docs/ADR027_PP_Neighbor_Gap_Diag_Result.md
        Result/BR2_PP_Neighbor_Gap_Diag/summary_all.csv]
  CAP-N′ / Contact+Bond Builder
        [Contract Scaffold Implemented, Smoke PASS 2026-08-12:
        docs/ADR027_CAP-N_Prime_Contact_Bond_Builder_Contract.md
        Result/ADR027_CAP-Nprime_Contract_Smoke/
        NOT product capability]
  CAP-N′ Builder Capability
        [Topology Builder Capability PASS (非产品能力) 2026-08-12:
        docs/ADR027_CAP-N_Prime_Builder_Capability_Result.md
        Result/ADR027_CAP-Nprime_Builder_Capability/
        CAP-N′/C-Bld/B-Bld/fork = Capability PASS;
        Contact force consume / State / coupling / BR2 = 未做]
  Interaction Consumption
        [Interaction Consumption Capability PASS (非产品能力) 2026-08-13:
        docs/ADR027_Interaction_Consumption_Capability_Result.md
        Result/ADR027_Interaction_Consumption/
        table→Law C/B/C+B PASS; consume_table default OFF]
  PP State / Break→Contact
        [PP State Capability PASS (非产品能力) 2026-08-13:
        docs/ADR027_PP_State_Break_Contact_Capability_Result.md
        Result/ADR027_PP_State_Break_Contact/
        NEVER/ENABLE/CREATE gates PASS; default NEVER;
        Neighbor→Builder→Table→Law→State closed at capability layer]
  ★ DOCK (2026-08-13):
        ADR027 Capability Chain Closed — Product Integration Pending
        docs/ADR027_Capability_Chain_Closed_Product_Integration_Pending.md
        Capability PASS ≠ Product Physics PASS.
  Product Integration Smoke
        [PASS 2026-08-13:
        docs/ADR027_Product_Integration_Smoke_Result.md
        Result/ADR027_Product_Integration_Smoke/
        CAP-N′…State under coupling_step; NO BR2 default / NO Proxy cut]
  BR2 Projection Product Trial
        [PASS 2026-08-13:
        docs/ADR027_BR2_Projection_Product_Trial_Result.md
        Result/BR2_Projection_Product_Trial/
        CAP-N′ chain on Projection; DEM first_break; M2/M3 NOT_JUDGED;
        NO param tune; NO Proxy default change]
  BR2 Projection M2 First-Break Attribution
        [COMPLETE 2026-08-13:
        docs/ADR027_BR2_Projection_M2_FirstBreak_Attribution_Result.md
        Result/BR2_Projection_M2_Attribution/
        r/Rd≈0.71 = end-neighborhood FF nucleation + weaker end Z;
        REJECT PF/iface/embedding-sole/speed-alone; NO param tune; M2 NOT PASS]
  BR2 Projection DEM-Network Weak-Zone Attribution
        [COMPLETE 2026-08-13:
        docs/ADR027_BR2_Projection_DEM_WeakZone_Attribution_Result.md
        Result/BR2_Projection_DEM_WeakZone/
        weak zone = DEM strip clip + load-end free surface;
        packing-randomness REJECTED (SC, interior_void=0);
        NO code/param/default change]
  ★ DOCK (2026-08-13):
        M2 Weak-Zone Attribution — Boundary-Cropping Cause Supported.
        Evidence chain: Product Trial → r/Rd≈0.71 → M2 Attr → end Z↓ + util↑
          → Weak-Zone → NOT random void → strip/load clip → missing neighbors
          → local Z↓ → FF weakest path → end nucleation.
        WITHDRAWN: “packing randomness causes first-break outer drift”.
        SC baseline already carries this structural weak zone.
        NOT yet ordered: RSA/DENSE packing; strip geometry edit; kn/gap retune.
  BR2 Projection DEM-Strip Boundary Audit
        [COMPLETE 2026-08-13:
        docs/ADR027_BR2_Projection_DEM_Strip_Boundary_Audit_Result.md
        Result/BR2_Projection_DEM_Strip_Boundary_Audit/
        artificial_mechanical_weak_zone = YES;
        first_break = boundary_weak_pair; strip_clip dominant missing slots;
        widen-strip counterfactual = upper bound only; NO code/param change]
  ★ DOCK (2026-08-13):
        DEM-Strip Boundary Audit — Root Cause Supported.
        Causal: strip clip → missing neighbors → end Z↓ → weak FF path
          → bond 178 first break → r/Rd≈0.71.
        packing-randomness NOT primary. Audit YES authorizes Phase D only.
  BR2 Projection Phase D (D0 vs D1 widen strip)
        [COMPLETE 2026-08-13 — PASS / Necessary Not Sufficient:
        docs/ADR027_BR2_Projection_PhaseD_Result.md
        Result/BR2_Projection_PhaseD_D0|D1/ + Result/BR2_Projection_PhaseD/
        D0 BAND=0.0125 r/Rd=0.710 weak_pair=1 Zedge≈2.89
        D1 BAND=0.0225 r/Rd=0.841 weak_pair=0 Zedge≈3.37
        strip-edge weak zone EXISTS and was a necessary confounder on D0,
        but NOT the sole/sufficient cause of end-biased first break
        (removing it → first_break still end-biased, even more outer).
        M1 PASS both. ONLY strip changed.]
  ★ DOCK (2026-08-13):
        Phase D — PASS / Necessary Not Sufficient.
        strip-edge weak zone EXCLUDED as unique root cause.
  BR2 Projection Phase E (Loading-end / Free-surface Load-transfer)
        [COMPLETE 2026-08-13 — PASS / Root Cause Supported:
        docs/ADR027_BR2_Projection_PhaseE_Result.md
        Result/BR2_Projection_PhaseE/
        free-surface Z deficit + plate–DEM contact/reaction asymmetry
          → end load concentration → end-biased first break.
        D1 (no strip-edge) still: Z_rim≈2.33<Z_cen≈3.8;
          cd_top=0/cd_bot=4; R_bot/R_top ≈6–7×; |f|_end≫|f|_cen.
        STOP guessing packing / strip width / kn.]
  ★ DOCK (2026-08-13):
        Phase E — PASS / Root Cause Supported.
        Research question was: why Brazilian loading yields top/bottom asymmetry.
  BR2 Projection Phase F (Contact / Load Symmetry Diagnosis)
        [COMPLETE 2026-08-13:
        docs/ADR027_BR2_Projection_PhaseF_Result.md
        Result/BR2_Projection_PhaseF/
        plate faces + contact kernel = SYMMETRIC by construction;
        packing y NOT symmetric: y∈[-0.04591,+0.04409];
        gap_top0=0.00341 > gap_bot0=0.00159 → bot contacts first;
        elastic cd_top=0/cd_bot=4; R_bot/R_top≈6.5–7×.
        ROOT LOCK: PACKING_Y_ASYMMETRY → gap → contact → reaction.
        NOT different Top/Bot contact code paths.]
        NEXT (另令): packing y-centering / initial plate-gap equalization —
          NOT kn · NOT gap_tol · NOT strip · NOT RSA-as-cure-all · NOT M3.
  ★ DOCK (2026-08-13):
        Phase F — PASS / Implementation asymmetry source locked to packing-Y
        (not plate-contact kernel). Red lines unchanged.
  BR2 Projection Phase G (Y-centering / equalize plate gaps)
        [COMPLETE 2026-08-13 — PASS_SYMMETRY_PARTIAL_MIGRATION:
        docs/ADR027_BR2_Projection_PhaseG_Result.md
        Result/BR2_Projection_PhaseG_G0|G1/ + Result/BR2_Projection_PhaseG/
        ONLY change: G1 sphere dy=-(ymin+ymax)/2 after SC+clip.
        G1: gap_top=gap_bot=0.0025; cd=2/2; R_bot/R_top 6.53→0.79.
        Phase F chain VERIFIED (y-center → gap sym → dual contact → R sym).
        first_break r/Rd 0.710→0.728 NOT inward — contact asymmetry
          NOT sufficient root of end-biased nucleation.
        M1 PASS both.]
  ★ DOCK (2026-08-13):
        Phase G — PASS_SYMMETRY_PARTIAL_MIGRATION.
        Downgrade: plate–DEM contact/reaction asymmetry = important bias
          (Phase E), NOT sole/sufficient cause of end first-break.
        Remaining question was free-surface / finite-domain on G1.
  BR2 Projection Phase H (Free-surface / DEM finite-domain)
        [COMPLETE 2026-08-13 — SUPPORT:
        docs/ADR027_BR2_Projection_PhaseH_Result.md
        Result/BR2_Projection_PhaseH/
        Frozen G1: outer util≈Ft, core≈0; cascade from r/Rd≈0.73.
        Primary: DEM free-surface / finite-domain effect.]
  BR2 Projection Phase I (Outer-shell immortal mitigation)
        [COMPLETE 2026-08-13 — PASS / Causal Attribution, Partial Mitigation:
        docs/ADR027_BR2_Projection_PhaseI_Result.md
        Result/BR2_Projection_PhaseI_I0|I1/ + Result/BR2_Projection_PhaseI/
        I0=G1 r/Rd=0.728 → I1 outer immortal r/Rd>=0.55 → r/Rd=0.538.
        Free-surface effect SUPPORTED (causal, not mere correlation).
        Free-surface as SOLE root cause: NOT proven.
        M2 center band (r/Rd≤0.40): NO. M2 FAIL / not passed.
        I1 immortal = DIAGNOSTIC ONLY — NOT product path.]
  ★ DOCK (2026-08-13):
        Phase I — PASS / Causal Attribution, Partial Mitigation.
        Evidence closed F→G→H→I:
          y-asym → y-center (load sym, still outer) → free-surface util/Z
          → outer immortal moves 0.728→0.538 (causal contribution).
        STOP: immortal sweep · more Ft shells · kn · strip · RSA · claim M2.
  BR2 Projection Phase J (I1 residual first-break competition)
        [COMPLETE 2026-08-13 — SUPPORT (read-only):
        docs/ADR027_BR2_Projection_PhaseJ_Result.md
        Result/BR2_Projection_PhaseJ/
        I1: mid util≈0.995 vs outer-core≈0.83 (narrow race);
        r/Rd<0.20 util≈0 (inner center unloaded);
        mid Z not deficit vs core; cascade early12 0.633→0.406.
        Hondros center-peak location: NOT matched.
        No re-run / no immortal / no param change.]
  ★ DOCK (2026-08-13):
        Phase J — SUPPORT / Residual Competition Locked.
        Answer: after outer immortal, mid beats outer-core narrowly;
          absolute center still unloaded — not mid Z collapse.
        STOP: immortal sweep · kn · claim M2 · claim Hondros match.
        J-A domain change: NOT authorized (center is unloaded, not edge-weak alone).
  BR2 Projection Phase K (DEM center load-bearing, read-only)
        [COMPLETE 2026-08-13 — K-A / SUPPORT:
        docs/ADR027_BR2_Projection_PhaseK_Result.md
        Result/BR2_Projection_PhaseK/
        r<0.20: 25 bonds, 13 horizontal — topology OK;
        tensile util~0; ALL horizontal bonds in COMPRESSION;
        mid util~0.995. Hondros expects center tension → SIGN MISMATCH.
        G1 also inner-empty. Not I1 immortal artifact.
        K-B/K-C/K-D rejected. No re-run / no param change.]
  ★ DOCK (2026-08-13):
        Phase K — K-A / SUPPORT.
        Continuum center tension NOT entering DEM as tensile bond load.
        STOP: J-A · immortal · kn · claim M2/Hondros PASS.
        OPEN (另令): Projection→DEM center tensile path diagnosis.
  BR2 Projection Phase L (Projection→DEM center tensile path, read-only)
        [COMPLETE 2026-08-13 — L-A / SUPPORT:
        docs/ADR027_BR2_Projection_PhaseL_Result.md
        Result/BR2_Projection_PhaseL/
        Chain consistent: particle approach → dL<0 → fn<0 on all 13 inner horiz.
        mid: separate → tension → fn_max≈Ft. FREE=112 PROXY=0; hostTet mostly -1.
        Break = missing center horizontal tensile kinematics (not bond sign bug).
        Projection attach interface-only; no PROXY map on strip interior.]
  ★ DOCK (2026-08-13):
        Phase L — L-A / SUPPORT.
        K→L: center compression is kinematic, chain-consistent.
        STOP: kn · immortal · JA · claim constitutive bug · claim M2.
  BR2 Projection Phase M (FEM→Attach→DEM kinematic sign flip, read-only)
        [COMPLETE 2026-08-13 — M-FLIP@FEM→DEM / SUPPORT:
        docs/ADR027_BR2_Projection_PhaseM_Result.md
        Result/BR2_Projection_PhaseM/
        G1: n_attach=36 edge-only, n_proxy=0, deep=76 unattached.
        I1 confirm: attach-touch FEM du>0 vs DEM du<0;
        center DEM 0 sep/13 app; 8/13 FEM↔DEM FLIP;
        DEM radial flip compress→tension at rbin 0.15-0.25.
        Bond chain OK (Phase L); flip is FEM→DEM path / architecture.]
  ★ DOCK (2026-08-13):
        Phase M — M-FLIP@FEM→DEM / SUPPORT.
        Sign flip located between FEM field and DEM particle kinematics
          (Projection edge attach does not create center horiz extension).
        STOP: kn · packing · strip widen-as-cure · immortal · peak fit · M2 claim.
        Do NOT accept “no center tension” as final explanation.
  BR2 Projection Phase N (DEM internal kinematic transmission architecture)
        [COMPLETE 2026-08-13 — N-FLIP@IFACE→DEEP / SUPPORT:
        docs/ADR027_BR2_Projection_PhaseN_Result.md
        Result/BR2_Projection_PhaseN/
        N1 confirmed: 36 attach / 76 deep FREE / proxy=0; no interior u-map.
        within_ATTACH horiz n=0; only path ATTACH→hop1 (n=35):
          FEM du=+7.39e-7 (35/0 sep) vs DEM du=-7.10e-8; FLIP=12/35.
        Candidates C1–C4 keep DEM independent; X_all_sphere_FEM_map REJECTED.
        No implementation this phase.]
  ★ DOCK (2026-08-13):
        Phase N — N-FLIP@IFACE→DEEP / SUPPORT.
        Fix FEM→Interface→DEM internal path before M2/Hondros/crack.
        STOP: Proxy rewrite · kn · packing · immortal · peak fit · M2 claim.
  BR2 Projection Phase N2 (C1–C4 architecture design & selection, read-only)
        [COMPLETE 2026-08-13 — SELECT_C2_FOR_O:
        docs/ADR027_BR2_Projection_PhaseN2_Result.md
        Result/BR2_Projection_PhaseN2/
        Proxy redline frozen: deep FREE FEM u/v constraint = REJECT.
        C2 interface force/momentum channel = Phase O primary;
        C4 = long-term FEM–DEM–FEM frame; C1 = diagnostic probe only;
        C3 defer; X all-sphere map permanent reject. No implementation.]
  ★ DOCK (2026-08-13):
        Phase N2 — SELECT C2 (under C4 frame).
        Do not implement until Phase O order.
        STOP: pick C1 as product · C3 now · Proxy · kn/immortal/M2.
        OPEN (另令): Phase O — C2 minimal prototype (force channel, not u-map).
  BR2 Projection Phase O (C2 force/momentum channel minimal prototype)
        [COMPLETE 2026-08-13 — PASS_PARTIAL:
        docs/ADR027_BR2_Projection_PhaseO_Result.md
        Result/BR2_Projection_PhaseO_O0|O1/ + Result/BR2_Projection_PhaseO/
        O0=G1 channel OFF; O1=G1+C2 ON (k_ch=k_pc, attach-only F=k*u_B_x).
        Proxy gate=0; n_proxy=0; deep FREE no u/v map.
        ATTACH→hop1 FLIP 20→9; center fn_mean −3.14e-4→+1.46e-5
          (sep/app still 0/0; no full center tension restore).
        M2/M3 NOT_JUDGED. No kn/packing/strip retune.]
  ★ DOCK (2026-08-13):
        Phase O — PASS_PARTIAL / C2 force channel Proxy-clean.
        Interface force path reduces ATTACH→hop1 FLIP; center not restored.
        STOP: Proxy · kn · packing · immortal · peak fit · M2 claim.
        OPEN (另令): next step under C4 frame (scale/form of channel, not u-map).
  BR2 Projection Phase P (C2 force-channel physical closure diagnosis)
        [COMPLETE 2026-08-13 — BREAKPOINT_S3_CENTER_DISP:
        docs/ADR027_BR2_Projection_PhaseP_Result.md
        Result/BR2_Projection_PhaseP/
        Fixed O1; no k_ch/kn/ks retune; Proxy=0.
        Chain at first_break: S0–S2 PASS (C2 F + attach a/ux);
          S3 FAIL — center outward ux ~3.8e-14 (noise) while attach_ux~1e-9.
        Later samples may show sep/fn; not M2. No default change.]
  ★ DOCK (2026-08-13):
        Phase P — breakpoint = S3 center disp (transmission die-out).
        Force→attach motion exists; center kinematics not yet separated at fb.
        STOP: Proxy · kn/k_ch retune · peak fit · M2 claim.
  BR2 Projection Phase Q (Attach→Center DEM hop propagation diagnosis)
        [COMPLETE 2026-08-13 — FIRST_CANCEL_AT_HOP1:
        docs/ADR027_BR2_Projection_PhaseQ_Result.md
        Result/BR2_Projection_PhaseQ/
        Fixed O1; hop BFS max_hop=3; no coupling/param change.
        first_break: ATTACH→hop1 cross horiz bonds sep/app=17/17 (CANCEL);
          abs_ux decays hop0→1→2; hop3 ux dies (secondary).
        Explains Phase P S3: network cancel at first deep hop, not missing C2.]
  ★ DOCK (2026-08-13):
        Phase Q — first event CANCEL @ hop1 (ATTACH→hop1).
        S3 root localized to DEM internal oppose/cancel at iface→deep.
        STOP: Proxy · retune kn/k_ch · M2 claim · coupling rewrite.
  BR2 Projection Phase R (ATTACH→hop1 force-cancel topology diagnosis)
        [COMPLETE 2026-08-13 — R6=YES explains S3:
        docs/ADR027_BR2_Projection_PhaseR_Result.md
        Result/BR2_Projection_PhaseR/
        R1 PASS (ATTACH ux outward); R2 FAIL (hop1 net outward F cancelled);
        R3 FAIL (cross_0_1 sep/app=17/17, all horiz); R4 YES;
        R5 拓扑+力平衡; bond Fx_out ATTACH=+2.71 vs hop1=-2.88.
        Next: DEM internal transmission — NOT packing/kn/strip/load.]
  ★ DOCK (2026-08-13):
        Phase R — FIRST_CANCEL pinned: force+topology cancel at ATTACH→hop1.
        STOP: kn/packing/strip/load retune · Proxy · M2.
        OPEN (另令): DEM内部传力机制（非条带耦合优先）.
  BR2 Projection Phase S (DEM internal force-topology diagnosis)
        [COMPLETE 2026-08-13 — BOUNDARY_LOAD_FORM:
        docs/ADR027_BR2_Projection_PhaseS_Result.md
        Result/BR2_Projection_PhaseS_BR2|SMOKE/ + PhaseS/
        SMOKE: ATTACH pulse transmits hop0→1→2 (abs_ux 8.3e-7→5.0e-7→1.6e-7).
        BR2 fb: cross_0_1 Fx_out +119/−217/net−97.5 (inward on hop1).
        within_1 all vertical (34); not lateral-loop lock.
        DEM network CAN carry outward; BR2/C2 boundary load form causes cancel.
        Next: Projection→DEM 施力方式 — NOT kn/packing/strip.]
  ★ DOCK (2026-08-13):
        Phase S — BOUNDARY_LOAD_FORM.
        STOP: packing/kn/strip/load · M3 · mitigation knobs before load-form fix.
        OPEN (另令): redesign Projection/C2→ATTACH force delivery (keep DEM topology).
  BR2 Projection Phase T (Projection→DEM Boundary Load Form)
        [COMPLETE 2026-08-13 — ALL_FORMS_FAIL:
        docs/ADR027_BR2_Projection_PhaseT_Result.md
        Result/BR2_Projection_PhaseT_T0|T1|T2/ + PhaseT/
        T0: c01_net=-97.5 (reproduced). T1=-279. T2=-1118.
        G2 net>=0 FAIL all; hop path not recovered. Proxy=0.
        Simple C2 redistribute/radial form insufficient.
        Next: ATTACH boundary topology / force balance (not kn/packing).]
  ★ DOCK (2026-08-13):
        Phase T — ALL_FORMS_FAIL.
        STOP: kn/packing/strip/load retune · M2 · k_ch sweep as cure.
        OPEN (另令): ATTACH 边界拓扑/力平衡（更深一层）.
  BR2 Projection Phase U (ATTACH boundary topology / force-balance attribution)
        [COMPLETE 2026-08-13 — C1 primary:
        docs/ADR027_BR2_Projection_PhaseU_Result.md
        Result/BR2_Projection_PhaseU/
        34/34 cross_0_1 = inward horizontal spokes (hop1 inside ATTACH).
        17/17 tension/compression count; compression magnitude dominates
          → hop1 fout net=-97.5. 2 ATTACH have 0 hop1 bonds.
        iface_fout already inward at fb (C2=-8.6, spring=-20.1) — secondary.
        Next family: C1 attach topology; C2 form already failed in T.]
  ★ DOCK (2026-08-13):
        Phase U — net cancel = inward horizontal spokes + mag-asymmetric compression.
        STOP: kn/packing/strip/load · M2 · C3/C4 guess.
        OPEN (另令): C1 attach topology (not a param sweep).
  BR2 Projection Phase V (C1 attach topology causal)
        [COMPLETE 2026-08-13 — FAIL_NO_PATH:
        docs/ADR027_BR2_Projection_PhaseV_Result.md
        Result/BR2_Projection_PhaseV_V0/ V1/
        V0: c01_net=-97.5 (same as U); hop1=36 unreach=0.
        V1: cut=36 remain=163; hop1=0 unreach=76 max_hop=0;
          no first_break. All ATTACH–interior bonds were inward spokes.
        Proxy=0. Peak/M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase V — C1 inward spokes = the only ATTACH→interior edges.
        Removing them disconnects the path (FAIL_NO_PATH).
        STOP: packing/kn/strip/load retune · M2 · Proxy · C3/C4.
        OPEN (另令): next family after C1 path-cut (not a packing cure).
  BR2 Projection Phase W (ATTACH topology replacement)
        [COMPLETE 2026-08-13 — CONNECTED but NET_IN:
        docs/ADR027_BR2_Projection_PhaseW_Result.md
        Result/BR2_Projection_PhaseW_V0/ W1/
        W1: keep S=2 (L bond17 / R bond164), drop S=34, L=163;
          hop1=2 max_hop=11 unreach=0. W1–W4 PASS.
        W5: remaining spokes still compression/NET_IN (prebreak).
        W6: center sep noise (du~2e-8). Proxy=0. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase W — multiplicity cut keeps path; does not flip net outward.
        C1 multiplicity alone ≠ cure. STOP: packing/kn/M2/Proxy.
        OPEN (另令): further C1 split (path geometry / attach placement), not retune.
  BR2 Projection Phase X (ATTACH-hop1 min rearrange)
        [COMPLETE 2026-08-13 — FAIL_NO_ALT:
        docs/ADR027_BR2_Projection_PhaseX_Result.md
        Result/BR2_Projection_PhaseX_X0/ X1/
        Among 199 candidates: RADIAL ATTACH-nonATTACH=36, ALT vert/obl=0.
        Cannot replace radial with circ/oblique without new pairs.
        Load skipped. Proxy=0. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase X — no alternate ATTACH→hop1 edge exists in frozen 199.
        Rearrange impossible under current packing/Bond neighborhood.
        STOP: invent pairs · packing/kn retune · M2.
        OPEN (另令): next after C1-with-frozen-cand (attach set / neighborhood
        definition), not a param cure.
  BR2 Projection Phase Y (CAP-N′ wide candidate)
        [COMPLETE 2026-08-13 — TOPO_OK_FORCE_IN:
        docs/ADR027_BR2_Projection_PhaseY_Result.md
        Result/BR2_Projection_PhaseY_Y0..Y3/
        Y0: TOUCH=199 = λ1.005; λ1.42=377.
        Y1: ATTACH→hop1 rad/alt=36/70 (ALT exists).
        Y2: drop 36 radial; keep 70 oblique; n_bond=341; connected.
        Y3: c01_net=-214.5 still NET_IN. Proxy=0. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase Y — CAP-N′ opens non-radial ATTACH→hop1 space;
        minimal Builder subset does not flip net outward.
        STOP: dump all λ→Bond · packing/gap_tol/kn · M2 · BR2 claim.
        OPEN (另令): next after topo-ok/force-in (subset policy / attach
        force path), still without packing retune unless new evidence.
  BR2 Projection Phase Z (local bond force-balance)
        [COMPLETE 2026-08-13 — FORCE_IN_BY_COMPRESSION:
        docs/ADR027_BR2_Projection_PhaseZ_Result.md
        Result/BR2_Projection_PhaseZ_Z0/ Z1/ Z2/
        Z0 c01_net=-97.5 (17/17 comp/ten); Z1=-214.5 (50/18).
        Z1 all 70 cross_0_1 oblique 45deg; compression fout=-296.
        Two bonds (322,51) ≈ -192 of net. Proxy=0. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase Z — oblique compression maps to hop1 inward;
        not a missing-edge problem. Topo OK, force still IN.
        STOP: packing/gap_tol/kn · M2 · BR2 claim · new topology search.
        OPEN (另令): Z1 mechanism → AA minimal correction
        (which bonds / which L0-eng / which attach path), then AB first-break.
  BR2 Projection Phase AA (C2→ATTACH→Bond→hop1 diagnosis)
        [COMPLETE 2026-08-13 — MIXED_BOUNDARY_AND_NETWORK:
        docs/ADR027_BR2_Projection_PhaseAA_Result.md
        Result/BR2_Projection_PhaseAA_AA1/ AA2/ AA3/
        AA1: 5/5 bond_compute_force contract PASS.
        AA2: F_iface=+22.7 outward; F_hop1=-214.5; read-only Z1.
        AA3: share_boundary=0.71 share_network=0.29; top2=51,322.
        No product/packing/kn/Proxy change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AA — diagnosis only. Bond contract OK. Global iface outward.
        Compression MIXED: load-end ATTACH inward C2+spring dominate
        magnitude; 45deg geometry still compresses outward-iface ATTACH.
        STOP: packing/gap_tol/kn · Proxy · topology sweep · M2 · treatment.
        OPEN (另令): after this diagnosis, a separate treatment order.
  BR2 Projection Phase AB (boundary load-state correction)
        [COMPLETE 2026-08-13 — AB_PARTIAL_KINEMATIC_HINT:
        docs/ADR027_BR2_Projection_PhaseAB_Result.md
        Result/BR2_Projection_PhaseAB_AB0/ AB1/ AB2/ Compare/
        AB0 c01=-214.5; AB1 clamp iface=+104 c01=-205 still NET_IN;
        AB2 T1 count flips ten-majority center sep 14/5 but c01=-229.
        C2-form-only insufficient. No packing/kn/Proxy. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AB — C2 clamp/redistribute alone cannot clear +22.7→-214.
        STOP: packing/gap_tol/kn · Proxy · topology sweep · M2 · BR2 claim.
        OPEN (另令): next after C2-only FAIL — include ATTACH spring in
        boundary-state contract, or other minimal non-product-default trial.
  BR2 Projection Phase AC (ATTACH C2+spring+Bond closure)
        [COMPLETE 2026-08-13 — AC_PRIMARY_SPRING_C2_JOINT:
        docs/ADR027_BR2_Projection_PhaseAC_Result.md
        Result/BR2_Projection_PhaseAC/report/
        AC1 closure 36/36. Inward parts C2/spring ≈ -191/-185 (share 0.49).
        Dominant ATTACH 17/111: C2≈spring≈-181 → fout_h1=-192.
        Outward-ATTACH residual hop1 only -18.5. Gates AC1–AC5 PASS.
        No packing/kn/Proxy change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AC — BOUNDARY_STATE primary = ATTACH spring + C2 jointly
        (load-end amplify), not C2 alone, not Bond constitutive.
        STOP: packing/kn · topology sweep · Proxy · M2 · C2-only retry.
        OPEN (另令): design minimal ATTACH spring+C2 boundary-state fix.
  BR2 Projection Phase AD (joint C2+spring BOUNDARY_STATE)
        [COMPLETE 2026-08-13 — AD_PARTIAL_IMPROVE_STILL_NET_IN:
        docs/ADR027_BR2_Projection_PhaseAD_Result.md
        Result/BR2_Projection_PhaseAD_AD0/ AD1/ AD2/ Compare/
        AD0 c01=-214.5; AD1 iface=+336 c01=-187; AD2 iface=+689 c01=-150
        ten-majority 58/10 sep 14/5 but c01 still NET_IN. AD_pass=0.
        No packing/kn/Proxy. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AD — BOUNDARY_STATE branch CLOSED.
        Joint C2+spring can make F_interface +689; c01 still NET_IN.
        STOP: clamp / redistribute / C2-form / spring+C2-only · M2.
        OPEN: Phase AE reference-geometry of ATTACH→hop1.
  BR2 Projection Phase AE (ATTACH→hop1 reference geometry)
        [COMPLETE 2026-08-13 — AE_PASS_REF_GEOM_OK:
        docs/ADR027_BR2_Projection_PhaseAE_Result.md
        Result/BR2_Projection_PhaseAE/report/
        AE1: 70/70 dL>0 under outward ATTACH delta.
        AE2: 70/70 fn>0 and fout_hop1>0 via bond_compute_force.
        Not an inverted L0/geometry bug. No packing/kn/Proxy. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AE — single-bond ref geom consistent with outward ATTACH.
        STOP: Boundary-state retries · L0-invert hypothesis · M2.
        OPEN (另令): multi-bond balance / BR vertical kinematics
        competing compression on ATTACH→hop1 (still no packing/kn/Proxy).
  BR2 Projection Phase AF (Boundary–Bond closure + bond decomp)
        [COMPLETE 2026-08-13 — AF_DOWN_OBLIQUE_COMPRESS_DOMINANT:
        docs/ADR027_BR2_Projection_PhaseAF_Result.md
        Result/BR2_Projection_PhaseAF/report/
        Closure 36/36. oblique_down comp fout=-246; up ten=+74/comp=-50.
        Top bonds 322/51 both down-oblique compression. Read-only.
        No code/param/topology/packing change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AF — NET_IN dominated by oblique_down compression under
        frozen AD0/AE config; not boundary total, not L0 invert.
        STOP: Boundary clamp · packing/kn · Proxy · M2.
        OPEN (另令): address down-oblique compress competition
        (geometry/kinematics), still without packing retune.
  BR2 Projection Phase AG (up/down oblique kinematics source)
        [COMPLETE 2026-08-13 — AG_BR_KINEMATIC_SELECTIVITY:
        docs/ADR027_BR2_Projection_PhaseAG_Result.md
        Result/BR2_Projection_PhaseAG/report/
        down_comp dL=-4.9e-8; up_ten dL=+4.4e-8; DEM–FEM uy mismatch=0.
        attach_shorten dominates down compression. Read-only.
        No code/param/topology change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AG — down-oblique compress is Brazilian vertical selectivity
        on oblique bonds; DEM uy agrees with FEM (not FREE sign error).
        STOP: delete down bonds · Boundary clamp · kn/packing · Proxy · M2.
        OPEN (另令): strip-internal FEM–DEM continuous motion/force path
        (Phase N unfinished), not Bond patching.
  BR2 Projection Phase AH (multi-hop kinematics FEM→CENTER)
        [COMPLETE 2026-08-13 — AH_FIRST_DISTORT_HOP0_TO_HOP1:
        docs/ADR027_BR2_Projection_PhaseAH_Result.md
        Result/BR2_Projection_PhaseAH/report/
        hop0 ux_out>0 → hop1 ux_out<0; cross_0_1 fn_sum=-303;
        center horiz 7/9 still tension (2 compress @ cross_1_2 only).
        Read-only. No code/param/topology change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AH — first continuous-kinematics distortion = ATTACH→hop1.
        Center compress is downstream; not first layer.
        STOP: packing/kn · Boundary clamp · center-bond patch · M2.
        OPEN (另令): strip-internal FEM–DEM path at hop0→hop1
        (Phase N unfinished), still without packing/Bond retune.
  BR2 Projection Phase AI (ATTACH→hop1 force–disp closure)
        [COMPLETE 2026-08-13 — AI_HOP1_UX_NEG_BY_C01_DOWN_COMPRESS:
        docs/ADR027_BR2_Projection_PhaseAI_Result.md
        Result/BR2_Projection_PhaseAI/report/
        hop1 Newton 38/38; F→a→v→u inward;
        driver=cross_0_1 oblique_down×compression Fout=-246;
        C2/spring/within_1/cross_1_2 do not flip hop1 ux_out.
        Read-only. No solver/param/topology change. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AI — hop1 ux_out<0 source = down-oblique compression bonds.
        ATTACH C2+spring still outward; hop1 other bonds outward/cancel.
        STOP: packing/kn · C2/spring retune · delete-down · M2.
        OPEN (另令): hop0→hop1 continuous path (AH/AG/N), no cure trial.
  BR2 Projection Phase AJ (minimal C01 force-transmission counterfactual)
        [COMPLETE 2026-08-13 — AJ_HOP1_UX_FLIP_BY_ZERO_DOWN_COMP_TRANSMIT:
        docs/ADR027_BR2_Projection_PhaseAJ_Result.md
        Result/BR2_Projection_PhaseAJ/report/
        AJ0 ledger c01 −214→+32; AJ1 keep 341 edges, skip down-comp apply;
        hop1 ux_out −2.34e-9 → +9.24e-10; hop2 also +. Not product cure.
        M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AJ — zeroing down-oblique C01 compression transmit flips hop1 ux.
        Confirms AI source. Topology kept. skip-force ≠ product path.
        STOP: promote AJ1 flag · delete-down · packing/kn/C2 · M2.
        OPEN (另令): keep real Bond force, change hop0→hop1 continuous path.
  BR2 Projection Phase AK (internal kinematic path gate)
        [COMPLETE 2026-08-13 — AK_NETWORK_CARRIES_BR_TENSION:
        docs/ADR027_BR2_Projection_PhaseAK_Result.md
        Result/BR2_Projection_PhaseAK/report/
        hop1 FEM-consistent ux drive (diag only);
        hop2 ux_out flips +; center horiz 9/9 sep, fn=+2.09.
        Bond network OK. Problem = missing FEM→DEM interior path.
        M2 not judged. Not Proxy product.]
  ★ DOCK (2026-08-13):
        Phase AK — network can carry BR tension if hop1 kinematics are correct.
        STOP: AJ skip-comp · kn/packing · Bond retune · hop1-as-Proxy product.
        OPEN (另令): C4 two-way strip force/strain path (N leftover), not C2 scan.
  BR2 Projection Phase AL (C4 internal force-path spec + AL1)
        [COMPLETE 2026-08-13 — direction OK, amplitude < AK1:
        docs/ADR027_BR2_Projection_PhaseAL_C4_Spec.md
        docs/ADR027_BR2_Projection_PhaseAL_Result.md
        Result/BR2_Projection_PhaseAL_AL1/
        C4.0 Fx=k_ch*eps*x0 on hop1, reaction to FEM; FREE, no x/v.
        hop1/hop2 ux_out flip + vs AD0; center fn −0.26→+0.09;
        horiz still 7/2 (not AK1 9/9); first_break still r/Rd=0.873.
        Default C4 off. M2 not judged.]
  ★ DOCK (2026-08-13):
        Phase AL1 — C4 force path flips hop1/hop2 outward; Proxy=0.
        Amplitude ~1/13 of AK1 kinematics; center horiz not 9/9.
        STOP: hop1-as-Proxy · AJ skip · kn/packing · M2 · product default.
        OPEN (另令): stronger C4 form (force only), not Bond retune.


P4–P5 capability chain (frozen):
  P4.0 contract → P4.3 NEVER≠PP break → P5.0 insert audit
  → P5.1 gated coupling → P5.2 Projection-only CLOSED
  BR2 physical acceptance = separate stage (另令)

P4 closed claim (accurate, frozen 2026-08-10):
  PC Projection/Attachment data contract + mapping/attach mechanics
  + NEVER vs PP-break semantic independence = minimal evidence closed.
  NOT: full coupling verified; BR2→Projection; complex mesh OK;
       params calibrated; Proxy deletable.
  Discipline: Interface Attachment is NOT a special case of PP Bond.
  Do not add more work into P4.

P4.0 boundary (do not blur):
  w[3] = triangle parametric data only
  fail_mode=NEVER = Interface Attachment Policy (not bond_ft)
  no reuse/refactor of bond_* for P4 storage
  no change to Bond-led / Proxy default path
  P4.0 itself has no force kernel
  P4.1 mini-case PASS ≠ product Projection / ≠ BR2 default

Phase3 one-liner (frozen):
  PP Law matrix: Bond-led default | Contact-only | Contact+Bond;
  not “embedding fixed”. Projection dynamics = Phase 4.1+.

Phase2.5 one-liner:
  SC(276,s=1014 bonds) vs RSA(120,s=95 bonds); same candidate_search+legacy_default;
  Geometry-independent construction PASS. No Soft Contact / Law change.

Audit one-liner:
  Production path = SC pack → bond_search(write bonds) → bond_create → bond_force only;
  no runtime sphere–sphere contact; Proxy+PF share bond SoA; CAP-PC-J missing.

Phase2 one-liner:
  bond_search = Neighbor→Candidate→legacy 1:1 Builder; bond_create/force unchanged;
  BR2_Strip bonds total 199 matched baseline. ACCEPTED.

Do not write “Projection supersedes Proxy” as framework policy.
```

## M13 — ADR025 D3 Symbiotic（roadmap frozen; code pending）

```text
M13 Locked (2026-08-04) — master WBS for D3 + thesis + Prototype

ID taxonomy: F | S | R | A  (see ADR025)
  F1 cantilever first after semantics
  S0 Geometry Mask → (1.5) far-field no sphere
  S1 Proxy Layer (min impl; not “single layer” forever)
  S2.5 Mapping (node↔proxy↔DEM)
  S2 InterfaceBond
  S3 Local DEM subdomain (Brazilian default = strip instance only)
  S4–S6 Brazilian + vs pure DEM ≤20%
  R1 CPU + Contact + Bond count + Memory
  A0 adaptive = not D3 default path

Chain: FEM → Mapping → InterfaceBond → DEM subdomain → Brazilian

Targets (naming freeze):
  br2_g0 / br2     Baseline-G0 全盘对照
  br2_strip        D3 主线
  br2_dem          pure DEM 对照
  (forbid br2_g0_strip)

Doc: docs/ADR025_Symbiotic_Modeling_Strategy.md

Stage-1 F1 (executed 2026-08-04):
  make adr025_f1  → Result/ADR025_F1/
  F1.1 Foundation PASS → Stage-1 closed; S0 unblocked
  F1.2 large-def FAIL (locking); F1.3 PENDING (no Abaqus CSV)
  Project Accept A OPEN (parallel track)

Stage-2 S0 (executed 2026-08-04):
  make adr025_s0  → Result/ADR025_S0/
  Geometry Mask PASS (Brazilian strip; no sphere delete)
  API: include/geometry_mask.h geometry/geometry_mask.c

Stage-2.5 (executed 2026-08-04):
  make adr025_s25 → Result/ADR025_S25/
  Far-field no-sphere PASS (disk 282 → mask 112; FAR=0; overlap=0)

Stage-3 (executed 2026-08-04):
  make adr025_s3 → Result/ADR025_S3/
  Proxy Layer + Mapping PASS (proxy=36 free=76; map motion/force)

Stage-4 (executed 2026-08-04):
  make adr025_s4 → Result/ADR025_S4/
  InterfaceBond PASS (iface=106, breaks=34, IB1–IB5)

Next: Stage 5–6 strip loading / Brazilian symbiotic case (S4–S6)
```

---

## M11 — Prototype v1 Interaction Architecture（FINAL FREEZE）

```text
M11 — Interaction Architecture Validation

Status: COMPLETE (Frozen)
Date:   2026-07-30

Evidence Chain:
Phase 2A
→ C1
→ C2
→ C3
→ ADR022
→ ADR023 (G-MIG-1 Validated)

Migration Status:
G-MIG-1     VALIDATED (implemented, regression verified)
G-MIG-2+    NOT STARTED
Default Runtime:
proto_bond_emit_via_result = 0
(G-MIG-1 verified; production default remains legacy until explicit enable)

Kernel Engineering:
Status: NOT STARTED
Prerequisite: Interaction Architecture Validation COMPLETE
Scope: Implementation only — no architectural claims
```

```text
Architecture Validation     COMPLETE (M11 Frozen)
        │
        ▼
Kernel Engineering          NOT STARTED
```

Do not reopen Phase2A / C1 / C2 / C3 / ADR022 / ADR023 evidence.  
New work (G-MIG-2+ or Kernel) starts a new phase — do not extend this chain.  
Index: `docs/ADR_INDEX.md` § Prototype v1 Interaction Architecture

---

**M10 note:** Not Phase 4 development. Not “penalty ≈ parabolic” until A4 evidence.

---

## Version Boundary（FINAL）

**Standard citation (all docs / papers):**

```text
Prototype v1 Interaction Architecture
Status:
COMPLETE (Frozen)
Role:
Architecture Validation Baseline
Modification:
Closed
Successor:
Prototype v2 (Not Started)
```

```text
============================================================
Prototype v1 Interaction Architecture
Status: COMPLETE (Frozen)
Evidence:
Phase 2A
→ C1
→ C2
→ C3
→ ADR022
→ ADR023
→ M11
Reference only.
No further modification.
============================================================
Prototype v2
Status: NOT STARTED
Scope (reserved):
- G-MIG-2+
- Kernel Engineering
- Performance
- Adaptive Interaction
============================================================
```

