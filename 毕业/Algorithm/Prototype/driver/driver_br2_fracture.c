/*
 * BR2 Fracture — Phase 2 Observation Pipeline
 * Definition: docs/BR2_Fracture_Definition.md (Accepted Frozen)
 *
 * Minimum delta vs BR2 Elastic:
 *   Bond Break = ON  (+ Result/BR2_F/)
 * ADR016 Motion / Contact / Reaction untouched.
 *
 * Phase-2 goal: Bond Break → bond_history → bond_break events → Result/BR2_F/
 * Not: crack path / peak load / strength calibration (Non-goal).
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef _WIN32
#include <direct.h>
#else
#include <sys/stat.h>
#include <sys/types.h>
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "rigid_display.h"
#include "br2_fracture_simulate.h"
#include "pp_state_policy.h"
#include "interaction_pp_law.h"
#include "bond_pb.h"
#ifdef CAL_USE_MC_BOND
#include "bond_mc.h"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3A)
#error "BR2_BPM_N0 and BR2_BPM_L3A are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3ARC)
#error "BR2_BPM_N0 and BR2_BPM_L3ARC are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3ARC_D)
#error "BR2_BPM_N0 and BR2_BPM_L3ARC_D are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3ARC)
#error "BR2_BPM_L3A and BR2_BPM_L3ARC are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3ARC_D)
#error "BR2_BPM_L3A and BR2_BPM_L3ARC_D are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3ARC_D)
#error "BR2_BPM_L3ARC and BR2_BPM_L3ARC_D are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3FT)
#error "BR2_BPM_N0 and BR2_BPM_L3FT are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3FT)
#error "BR2_BPM_L3A and BR2_BPM_L3FT are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3FT)
#error "BR2_BPM_L3ARC and BR2_BPM_L3FT are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3FT)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3FT are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3FTS)
#error "BR2_BPM_N0 and BR2_BPM_L3FTS are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3FTS)
#error "BR2_BPM_L3A and BR2_BPM_L3FTS are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3FTS)
#error "BR2_BPM_L3ARC and BR2_BPM_L3FTS are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3FTS)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3FTS are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3FTS)
#error "BR2_BPM_L3FT and BR2_BPM_L3FTS are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_N0 and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_L3A and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_L3ARC and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_L3FT and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3SYM)
#error "BR2_BPM_L3FTS and BR2_BPM_L3SYM are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_N0 and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3A and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3FT and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PP)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3PP and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_N0 and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3A and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3FT and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PPD)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PPD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3PP and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3PPD and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_N0 and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3A and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3FT and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PPE)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PPE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3PP and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3PPD and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPE) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3PPE and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_N0 and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3A and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3FT and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PPM)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PPM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3PP and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3PPD and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPE) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3PPE and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPM) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3PPM and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_N0 and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3A and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3FT and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PFE)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PFE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3PP and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3PPD and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPE) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3PPE and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPM) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3PPM and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFE) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3PFE and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_N0 and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3A and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3FT and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PFD)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PFD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PP and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PPD and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPE) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PPE and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPM) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PPM and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFE) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PFE and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFD) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PFD and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_N0 and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3A and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3ARC and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3ARC_D and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3FT and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3FTS and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3SYM and BR2_BPM_L3PFB are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) || defined(BR2_BPM_L3PPD) || defined(BR2_BPM_L3PPE) || defined(BR2_BPM_L3PPM) || defined(BR2_BPM_L3PFE) || defined(BR2_BPM_L3PFD) || defined(BR2_BPM_L3PFB)
#define BR2_BPM_L3PP_PHYS 1
#endif
#if defined(BR2_BPM_L3PPD) || defined(BR2_BPM_L3PPE) || defined(BR2_BPM_L3PPM) || defined(BR2_BPM_L3PFE) || defined(BR2_BPM_L3PFD) || defined(BR2_BPM_L3PFB)
#define BR2_BPM_L3PP_LEDGER 1
#endif
#if defined(BR2_BPM_L3ARC_D) || defined(BR2_BPM_L3FT) || defined(BR2_BPM_L3FTS) || defined(BR2_BPM_L3SYM) || defined(BR2_BPM_L3PP_PHYS)
#define BR2_BPM_DEMARC 1
#endif
#if defined(BR2_BPM_L3A) || defined(BR2_BPM_L3ARC) || defined(BR2_BPM_DEMARC)
#define BR2_BPM_L3 1
#ifndef BR2_P2_ALPHA_DEG
#define BR2_P2_ALPHA_DEG 20
#endif
#endif
#if defined(BR2_BPM_N0) || defined(BR2_BPM_L3)
#define BR2_BPM_PACK 1
#endif
#if defined(BR2_PACK_ADR024_G0) || defined(BR2_BPM_PACK)
#include "geometry_extractor.h"
#include "puredem_patch.h"
#include "sphere_pack_clip.h"
#endif
#ifdef BR2_BPM_PACK
#include "candidate_pair.h"
#include "interaction_build.h"
#endif
#include "proto_types.h"

/* Phase1 NoBC对照：默认关 BC；M4f 编译可 -DENABLE_BOUNDARY_COMPLETION=1 对齐 BR2_F
 * ADR024 G0 (Baseline): -DBR2_PACK_ADR024_G0 → Result/BR2_G0_F
 * P1 Local DEM Contact:  + -DBR2_G0_PLATE_B → Result/BR2_G0_P1
 * P2 Classical Brazilian: + -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=10|20|25
 *   → Result/BR2_G0_P2_a{α}  几何边界 y=±Rd + 有限接触弧半角 α
 *   Goal: approach Hondros field characteristics (not recover continuum solution)
 * L2-B pure elastic window: + -DBR2_P2_L2B  (requires G0_P2)
 *   → Result/BR2_G0_P2_a{α}_elastic ; all bonds immortal; isolate crack pollution
 * P2 bottom fixed A/B: + -DBR2_P2_BOTFIXED (requires G0_P2; exclusive with L2B)
 *   → Result/BR2_G0_P2_a{α}_botfixed ; top -U_MAX, bottom u=0 (P1-style motion)
 * P1/P2 互不覆盖 Baseline / 互不交叉覆盖 */
#if defined(BR2_G0_TOPO_A1) && defined(BR2_G0_TOPO_A2)
#error "BR2_G0_TOPO_A1 and BR2_G0_TOPO_A2 are mutually exclusive"
#endif
#if defined(BR2_G0_LOAD_B1) && defined(BR2_G0_TOPO_A2)
#error "BR2_G0_LOAD_B1 uses A-1 packing; not TOPO_A2 hex"
#endif
#if defined(BR2_G0_LOAD_B1) && !defined(BR2_G0_TOPO_A1)
#error "BR2_G0_LOAD_B1 requires BR2_G0_TOPO_A1 (A-1 baseline)"
#endif
#if defined(BR2_G0_TOPO_A3) && defined(BR2_G0_TOPO_A2)
#error "BR2_G0_TOPO_A3 uses A-1 packing; not TOPO_A2 hex"
#endif
#if defined(BR2_G0_TOPO_A3) && defined(BR2_G0_LOAD_B1)
#error "BR2_G0_TOPO_A3 and BR2_G0_LOAD_B1 are mutually exclusive"
#endif
#if defined(BR2_G0_TOPO_A3) && !defined(BR2_G0_TOPO_A1)
#error "BR2_G0_TOPO_A3 requires BR2_G0_TOPO_A1 (A-1 baseline)"
#endif
#if defined(BR2_P2_L2B) && !defined(BR2_G0_P2)
#error "BR2_P2_L2B requires BR2_G0_P2"
#endif
#if defined(BR2_P2_BOTFIXED) && !defined(BR2_G0_P2)
#error "BR2_P2_BOTFIXED requires BR2_G0_P2"
#endif
#if defined(BR2_P2_BOTFIXED) && defined(BR2_P2_L2B)
#error "BR2_P2_BOTFIXED and BR2_P2_L2B are mutually exclusive"
#endif
#if defined(BR2_BPM_N0) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_N0 and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3A) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3A and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3ARC and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3ARC_D) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3ARC_D and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FT) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3FT and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3FTS) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3FTS and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3SYM) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3SYM and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PP) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PP and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPD) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PPD and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPE) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PPE and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PPM) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PPM and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFE) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PFE and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFD) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PFD and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PFB) && defined(BR2_PACK_ADR024_G0)
#error "BR2_BPM_L3PFB and BR2_PACK_ADR024_G0 are mutually exclusive"
#endif
#if defined(BR2_BPM_L3CSD) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3CSD requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3CSD) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3CSD and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3CSE) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3CSE requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3CSE) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3CSE and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3CSE) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3CSE and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PSM) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PSM requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3PSM) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3PSM and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PSM) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3PSM and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PSM) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3PSM and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3KST) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3KST requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3KST) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3KST and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3KST) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3KST and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3KST) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3KST and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3KST) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3KST and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCF) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PCF requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3PCF) && defined(BR2_BPM_L3KST)
#error "BR2_BPM_L3PCF and BR2_BPM_L3KST are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCF) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3PCF and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCF) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3PCF and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCF) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3PCF and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCF) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3PCF and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3PCG requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3PCF)
#error "BR2_BPM_L3PCG and BR2_BPM_L3PCF are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3KST)
#error "BR2_BPM_L3PCG and BR2_BPM_L3KST are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3PCG and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3PCG and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3PCG and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3PCG) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3PCG and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3MAP requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3PCG)
#error "BR2_BPM_L3MAP and BR2_BPM_L3PCG are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3PCF)
#error "BR2_BPM_L3MAP and BR2_BPM_L3PCF are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3KST)
#error "BR2_BPM_L3MAP and BR2_BPM_L3KST are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3MAP and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3MAP and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3MAP and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3MAP) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3MAP and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3XBH requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3MAP)
#error "BR2_BPM_L3XBH and BR2_BPM_L3MAP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3PCG)
#error "BR2_BPM_L3XBH and BR2_BPM_L3PCG are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3PCF)
#error "BR2_BPM_L3XBH and BR2_BPM_L3PCF are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3KST)
#error "BR2_BPM_L3XBH and BR2_BPM_L3KST are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3XBH and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3XBH and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3XBH and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBH) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3XBH and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && !defined(BR2_BPM_L3PFB)
#error "BR2_BPM_L3XBC requires BR2_BPM_L3PFB"
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && !defined(BR2_BPM_L3XBC)
#error "BR2_BPM_L3XBC_PUREDEM requires BR2_BPM_L3XBC"
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && (defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4) || defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2) || defined(BR2_BPM_L1NET_Q1) || defined(BR2_BPM_L1NET_Q2) || defined(BR2_BPM_L1NET_V))
#error "BR2_BPM_L3XBC_PUREDEM is mutually exclusive with L1NET knives"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3XBH)
#error "BR2_BPM_L3XBC and BR2_BPM_L3XBH are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3MAP)
#error "BR2_BPM_L3XBC and BR2_BPM_L3MAP are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3PCG)
#error "BR2_BPM_L3XBC and BR2_BPM_L3PCG are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3PCF)
#error "BR2_BPM_L3XBC and BR2_BPM_L3PCF are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3KST)
#error "BR2_BPM_L3XBC and BR2_BPM_L3KST are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3CSD)
#error "BR2_BPM_L3XBC and BR2_BPM_L3CSD are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3CSE)
#error "BR2_BPM_L3XBC and BR2_BPM_L3CSE are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3PSM)
#error "BR2_BPM_L3XBC and BR2_BPM_L3PSM are mutually exclusive"
#endif
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3PFB_VTK)
#error "BR2_BPM_L3XBC and BR2_BPM_L3PFB_VTK are mutually exclusive"
#endif
#if defined(BR2_BPM_L1NET_S1) && defined(BR2_BPM_L1NET_S2)
#error "BR2_BPM_L1NET_S1 and BR2_BPM_L1NET_S2 are mutually exclusive"
#endif
#if defined(BR2_BPM_L1NET_S3) && (defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S4))
#error "BR2_BPM_L1NET_S3 is mutually exclusive with other L1NET seeds"
#endif
#if defined(BR2_BPM_L1NET_S4) && (defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3))
#error "BR2_BPM_L1NET_S4 is mutually exclusive with other L1NET seeds"
#endif
#if defined(BR2_BPM_L1NET_C) && (defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4))
#error "BR2_BPM_L1NET_C is mutually exclusive with L1NET seed runs"
#endif
#if defined(BR2_BPM_L1NET_C2) && (defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4))
#error "BR2_BPM_L1NET_C2 is mutually exclusive with L1NET_C and seed runs"
#endif
#if defined(BR2_BPM_L1NET_Q1) && (defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2) || defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4) || defined(BR2_BPM_L1NET_V))
#error "BR2_BPM_L1NET_Q1 is mutually exclusive with L1NET_C/C2/S*/V"
#endif
#if defined(BR2_BPM_L1NET_Q2) && (defined(BR2_BPM_L1NET_Q1) || defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2) || defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4) || defined(BR2_BPM_L1NET_V))
#error "BR2_BPM_L1NET_Q2 is mutually exclusive with other L1NET knives"
#endif
#if defined(BR2_BPM_L1NET_V) && (defined(BR2_BPM_L1NET_Q1) || defined(BR2_BPM_L1NET_Q2) || defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2) || defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4))
#error "BR2_BPM_L1NET_V is mutually exclusive with other L1NET knives"
#endif
#if (defined(BR2_BPM_L1NET_S1) || defined(BR2_BPM_L1NET_S2) || defined(BR2_BPM_L1NET_S3) || defined(BR2_BPM_L1NET_S4) || defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2) || defined(BR2_BPM_L1NET_Q1) || defined(BR2_BPM_L1NET_Q2) || defined(BR2_BPM_L1NET_V)) && !defined(BR2_BPM_L3XBC)
#error "L1NET_S* requires BR2_BPM_L3XBC (frozen map)"
#endif
#if defined(BR2_BPM_L3CSD) || defined(BR2_BPM_L3CSE) || defined(BR2_BPM_L3PSM)
#define BR2_CONTACT_SYM_LEDGER 1
#endif
#ifndef ENABLE_BOUNDARY_COMPLETION
#define ENABLE_BOUNDARY_COMPLETION 0
#endif
#if defined(BR2_PACK_ADR024_G0) || defined(BR2_BPM_PACK)
#undef ENABLE_BOUNDARY_COMPLETION
#define ENABLE_BOUNDARY_COMPLETION 0
/* Packing seed / PUREDEM resolution tag (override via -D); needed early for OUT. */
#ifndef BPM_PACK_SEED
#define BPM_PACK_SEED    20260819u
#endif
#ifndef BR2_PUREDEM_RTAG
#define BR2_PUREDEM_RTAG Rbase
#endif
#define BR2_BPM_SEED_STR_1(x) #x
#define BR2_BPM_SEED_STR(x) BR2_BPM_SEED_STR_1(x)
#ifdef BR2_BPM_L1NET_V
#define OUT_DIR  "Result/BR2_BPM_L1NET_V"
#elif defined(BR2_BPM_L1NET_Q2)
#define OUT_DIR  "Result/BR2_BPM_L1NET_Q2"
#elif defined(BR2_BPM_L1NET_Q1)
#define OUT_DIR  "Result/BR2_BPM_L1NET_Q1B"
#elif defined(BR2_BPM_L1NET_C2)
#define OUT_DIR  "Result/BR2_BPM_L1NET_C2"
#elif defined(BR2_BPM_L1NET_C)
#define OUT_DIR  "Result/BR2_BPM_L1NET_C"
#elif defined(BR2_BPM_L1NET_S1)
#define OUT_DIR  "Result/BR2_BPM_L1NET_S1"
#elif defined(BR2_BPM_L1NET_S2)
#define OUT_DIR  "Result/BR2_BPM_L1NET_S2"
#elif defined(BR2_BPM_L1NET_S3)
#define OUT_DIR  "Result/BR2_BPM_L1NET_S3"
#elif defined(BR2_BPM_L1NET_S4)
#define OUT_DIR  "Result/BR2_BPM_L1NET_S4"
#elif defined(BR2_BPM_L3XBC_PUREDEM)
#define OUT_DIR  "Result/BR2_BPM_L3XBC_PUREDEM_" BR2_BPM_SEED_STR(BR2_PUREDEM_RTAG) "_s" BR2_BPM_SEED_STR(BPM_PACK_SEED)
#elif defined(BR2_BPM_L3XBC)
#define OUT_DIR  "Result/BR2_BPM_L3XBCR"
#elif defined(BR2_BPM_L3XBH)
#define OUT_DIR  "Result/BR2_BPM_L3XBH"
#elif defined(BR2_BPM_L3MAP)
#define OUT_DIR  "Result/BR2_BPM_L3MAP"
#elif defined(BR2_BPM_L3PCG)
#define OUT_DIR  "Result/BR2_BPM_L3PCG"
#elif defined(BR2_BPM_L3PCF)
#define OUT_DIR  "Result/BR2_BPM_L3PCF"
#elif defined(BR2_BPM_L3KST)
#define OUT_DIR  "Result/BR2_BPM_L3KST"
#elif defined(BR2_BPM_L3PSM)
#define OUT_DIR  "Result/BR2_BPM_L3PSM"
#elif defined(BR2_BPM_L3CSE)
#define OUT_DIR  "Result/BR2_BPM_L3CSE"
#elif defined(BR2_BPM_L3CSD)
#define OUT_DIR  "Result/BR2_BPM_L3CSD"
#elif defined(BR2_BPM_L3PFB_VTK)
#define OUT_DIR  "Result/BR2_BPM_L3PFB_VTK"
#elif defined(BR2_BPM_L3PFB)
#define OUT_DIR  "Result/BR2_BPM_L3PFB"
#elif defined(BR2_BPM_L3PFD)
#define OUT_DIR  "Result/BR2_BPM_L3PFD"
#elif defined(BR2_BPM_L3PFE)
#define OUT_DIR  "Result/BR2_BPM_L3PFE"
#elif defined(BR2_BPM_L3PPM)
#define OUT_DIR  "Result/BR2_BPM_L3PPM"
#elif defined(BR2_BPM_L3PPE)
#define OUT_DIR  "Result/BR2_BPM_L3PPE"
#elif defined(BR2_BPM_L3PPD)
#define OUT_DIR  "Result/BR2_BPM_L3PPD"
#elif defined(BR2_BPM_L3PP)
#define OUT_DIR  "Result/BR2_BPM_L3PP"
#elif defined(BR2_BPM_L3SYM)
#define OUT_DIR  "Result/BR2_BPM_L3SYM"
#elif defined(BR2_BPM_L3FTS)
#define OUT_DIR  "Result/BR2_BPM_L3FTS"
#elif defined(BR2_BPM_L3FT)
#define OUT_DIR  "Result/BR2_BPM_L3FT"
#elif defined(BR2_BPM_L3ARC_D)
#define OUT_DIR  "Result/BR2_BPM_L3ARC_D"
#elif defined(BR2_BPM_L3ARC)
#define OUT_DIR  "Result/BR2_BPM_L3ARC"
#elif defined(BR2_BPM_L3A)
#define OUT_DIR  "Result/BR2_BPM_L3A"
#elif defined(BR2_BPM_N0)
#define OUT_DIR  "Result/BR2_BPM_N0"
#elif defined(BR2_G0_P2)
#ifndef BR2_P2_ALPHA_DEG
#define BR2_P2_ALPHA_DEG 25
#endif
#ifdef BR2_P2_L2B
#if BR2_P2_ALPHA_DEG == 10
#define OUT_DIR  "Result/BR2_G0_P2_a10_elastic"
#elif BR2_P2_ALPHA_DEG == 20
#define OUT_DIR  "Result/BR2_G0_P2_a20_elastic"
#else
#define OUT_DIR  "Result/BR2_G0_P2_a25_elastic"
#endif
#elif defined(BR2_P2_BOTFIXED)
#if BR2_P2_ALPHA_DEG == 10
#define OUT_DIR  "Result/BR2_G0_P2_a10_botfixed"
#elif BR2_P2_ALPHA_DEG == 20
#define OUT_DIR  "Result/BR2_G0_P2_a20_botfixed"
#else
#define OUT_DIR  "Result/BR2_G0_P2_a25_botfixed"
#endif
#elif BR2_P2_ALPHA_DEG == 10
#define OUT_DIR  "Result/BR2_G0_P2_a10"
#elif BR2_P2_ALPHA_DEG == 20
#define OUT_DIR  "Result/BR2_G0_P2_a20"
#else
#define OUT_DIR  "Result/BR2_G0_P2_a25"
#endif
#elif defined(BR2_G0_PLATE_B)
#define OUT_DIR  "Result/BR2_G0_P1"
#elif defined(BR2_G0_LOAD_B1)
#define OUT_DIR  "Result/BR2_G0_LOAD_B1"
#elif defined(BR2_G0_TOPO_A3)
#define OUT_DIR  "Result/BR2_G0_TOPO_A3"
#elif defined(BR2_G0_TOPO_A2)
#define OUT_DIR  "Result/BR2_G0_TOPO_A2"
#elif defined(BR2_G0_TOPO_A1)
#define OUT_DIR  "Result/BR2_G0_TOPO_A1"
#else
#define OUT_DIR  "Result/BR2_G0_F"
#endif
#else
#if ENABLE_BOUNDARY_COMPLETION
#define OUT_DIR  "Result/BR2_F"
#else
#define OUT_DIR  "Result/BR2_F_NoBC"
#endif
#endif

static char g_out_dir[512];
static int g_skip_vtk = 0;

static void br2_set_out_dir(const char *dir)
{
#ifdef BR2_BPM_L1NET_V
    const char *fallback = "Result/BR2_BPM_L1NET_V";
#elif defined(BR2_BPM_L1NET_Q2)
    const char *fallback = "Result/BR2_BPM_L1NET_Q2";
#elif defined(BR2_BPM_L1NET_Q1)
    const char *fallback = "Result/BR2_BPM_L1NET_Q1B";
#elif defined(BR2_BPM_L1NET_C2)
    const char *fallback = "Result/BR2_BPM_L1NET_C2";
#elif defined(BR2_BPM_L1NET_C)
    const char *fallback = "Result/BR2_BPM_L1NET_C";
#elif defined(BR2_BPM_L1NET_S1)
    const char *fallback = "Result/BR2_BPM_L1NET_S1";
#elif defined(BR2_BPM_L1NET_S2)
    const char *fallback = "Result/BR2_BPM_L1NET_S2";
#elif defined(BR2_BPM_L1NET_S3)
    const char *fallback = "Result/BR2_BPM_L1NET_S3";
#elif defined(BR2_BPM_L1NET_S4)
    const char *fallback = "Result/BR2_BPM_L1NET_S4";
#elif defined(BR2_BPM_L3XBC_PUREDEM)
    const char *fallback = OUT_DIR;
#elif defined(BR2_BPM_L3XBC)
    const char *fallback = "Result/BR2_BPM_L3XBCR";
#elif defined(BR2_BPM_L3XBH)
    const char *fallback = "Result/BR2_BPM_L3XBH";
#elif defined(BR2_BPM_L3MAP)
    const char *fallback = "Result/BR2_BPM_L3MAP";
#elif defined(BR2_BPM_L3PCG)
    const char *fallback = "Result/BR2_BPM_L3PCG";
#elif defined(BR2_BPM_L3PCF)
    const char *fallback = "Result/BR2_BPM_L3PCF";
#elif defined(BR2_BPM_L3KST)
    const char *fallback = "Result/BR2_BPM_L3KST";
#elif defined(BR2_BPM_L3PSM)
    const char *fallback = "Result/BR2_BPM_L3PSM";
#elif defined(BR2_BPM_L3CSE)
    const char *fallback = "Result/BR2_BPM_L3CSE";
#elif defined(BR2_BPM_L3CSD)
    const char *fallback = "Result/BR2_BPM_L3CSD";
#elif defined(BR2_BPM_L3PFB_VTK)
    const char *fallback = "Result/BR2_BPM_L3PFB_VTK";
#elif defined(BR2_BPM_L3PFB)
    const char *fallback = "Result/BR2_BPM_L3PFB";
#elif defined(BR2_BPM_L3PFD)
    const char *fallback = "Result/BR2_BPM_L3PFD";
#elif defined(BR2_BPM_L3PFE)
    const char *fallback = "Result/BR2_BPM_L3PFE";
#elif defined(BR2_BPM_L3PPM)
    const char *fallback = "Result/BR2_BPM_L3PPM";
#elif defined(BR2_BPM_L3PPE)
    const char *fallback = "Result/BR2_BPM_L3PPE";
#elif defined(BR2_BPM_L3PPD)
    const char *fallback = "Result/BR2_BPM_L3PPD";
#elif defined(BR2_BPM_L3PP)
    const char *fallback = "Result/BR2_BPM_L3PP";
#elif defined(BR2_BPM_L3SYM)
    const char *fallback = "Result/BR2_BPM_L3SYM";
#elif defined(BR2_BPM_L3FTS)
    const char *fallback = "Result/BR2_BPM_L3FTS";
#elif defined(BR2_BPM_L3FT)
    const char *fallback = "Result/BR2_BPM_L3FT";
#elif defined(BR2_BPM_L3ARC_D)
    const char *fallback = "Result/BR2_BPM_L3ARC_D";
#elif defined(BR2_BPM_L3ARC)
    const char *fallback = "Result/BR2_BPM_L3ARC";
#elif defined(BR2_BPM_L3A)
    const char *fallback = "Result/BR2_BPM_L3A";
#elif defined(BR2_BPM_N0)
    const char *fallback = "Result/BR2_BPM_N0";
#elif defined(BR2_PACK_ADR024_G0)
#ifdef BR2_G0_P2
#ifdef BR2_P2_L2B
#if BR2_P2_ALPHA_DEG == 10
    const char *fallback = "Result/BR2_G0_P2_a10_elastic";
#elif BR2_P2_ALPHA_DEG == 20
    const char *fallback = "Result/BR2_G0_P2_a20_elastic";
#else
    const char *fallback = "Result/BR2_G0_P2_a25_elastic";
#endif
#elif defined(BR2_P2_BOTFIXED)
#if BR2_P2_ALPHA_DEG == 10
    const char *fallback = "Result/BR2_G0_P2_a10_botfixed";
#elif BR2_P2_ALPHA_DEG == 20
    const char *fallback = "Result/BR2_G0_P2_a20_botfixed";
#else
    const char *fallback = "Result/BR2_G0_P2_a25_botfixed";
#endif
#elif BR2_P2_ALPHA_DEG == 10
    const char *fallback = "Result/BR2_G0_P2_a10";
#elif BR2_P2_ALPHA_DEG == 20
    const char *fallback = "Result/BR2_G0_P2_a20";
#else
    const char *fallback = "Result/BR2_G0_P2_a25";
#endif
#elif defined(BR2_G0_PLATE_B)
    const char *fallback = "Result/BR2_G0_P1";
#elif defined(BR2_G0_LOAD_B1)
    const char *fallback = "Result/BR2_G0_LOAD_B1";
#elif defined(BR2_G0_TOPO_A3)
    const char *fallback = "Result/BR2_G0_TOPO_A3";
#elif defined(BR2_G0_TOPO_A2)
    const char *fallback = "Result/BR2_G0_TOPO_A2";
#elif defined(BR2_G0_TOPO_A1)
    const char *fallback = "Result/BR2_G0_TOPO_A1";
#else
    const char *fallback = "Result/BR2_G0_F";
#endif
#else
#if ENABLE_BOUNDARY_COMPLETION
    const char *fallback = "Result/BR2_F";
#else
    const char *fallback = "Result/BR2_F_NoBC";
#endif
#endif
    const char *d = (dir && dir[0]) ? dir : fallback;
    strncpy(g_out_dir, d, sizeof(g_out_dir) - 1);
    g_out_dir[sizeof(g_out_dir) - 1] = '\0';
}

static void br2_path(char *buf, size_t n, const char *suffix)
{
    snprintf(buf, n, "%s%s", g_out_dir, suffix);
}

static FILE *br2_fopen(const char *suffix, const char *mode)
{
    char path[512];
    br2_path(path, sizeof(path), suffix);
    return fopen(path, mode);
}

#define RD          0.050
#define DIAMETER    (2.0 * RD)
#define THICKNESS   0.005
#define SPACING     0.004
#ifndef BAND_HALF
#define BAND_HALF   0.0125
#endif
#define PLATE_X_HALF 0.010
#define Y_CUT       (0.5 * SPACING)
#define THETA_C_DEG 25.0
#define PLATE_GAP   1.0e-4

#define DT           1.0e-8
#if defined(BR2_PACK_ADR024_G0) || defined(BR2_BPM_PACK)
/* G0 / BPM: close mesh/Rd gap (~1.6e-3) then fracture observation */
#define MAX_STEPS    250000
#define T_RAMP       1.0e-3
#define U_MAX        3.0e-3
#else
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#endif
#define REL_KE_TOL   1.0e-5
#define SETTLE_NEED  300
#define PRINT_EVERY  10000
#define REACT_CHECK_EVERY 5000
#define REACT_TOL          1.0e-2
#define REACT_STREAK_NEED  10
#define SAMPLE_EVERY       2000
#ifdef BR2_P2_L2B
/* L2-B elastic: fewer frames (stress triad only; not fracture movie). */
#define VTK_EVERY          10000
#elif defined(BR2_BPM_L3XBC)
/* L3XBCR crack-path review: denser frames (~40 timesteps to WIN_HI=20000). */
#define VTK_EVERY          500
#elif defined(BR2_PACK_ADR024_G0) || defined(BR2_BPM_PACK)
/*
 * Dense VTK timeline for human review of subtle loading/fracture evolution.
 * Was 100000 (~3 mid frames). 2000 ≈ SAMPLE_EVERY → ~125 frames over 250k steps
 * so ParaView play at fixed fps is much slower relative to process.
 */
#define VTK_EVERY          2000
#else
#define VTK_EVERY          50000
#endif

/* Fracture case amp (ADR016 API unchanged): larger u so Fn can exceed Ft.
 * Pipeline-enabling only — NOT material strength calibration.
 * Phase-1: -DFT_BREAK=<Ft*> overrides after Direct-Tension lock. */
#ifndef U_MAX
#define U_MAX            5.0e-4
#endif
#ifndef FT_BREAK
#ifdef BR2_P2_L2B
#define FT_BREAK         1.0e12  /* immortal: pure elastic window (L2-B) */
#elif defined(BR2_PUREDEM_FIELD_AUDIT)
#define FT_BREAK         1.0e12  /* immortal: field audit only, no fracture */
#elif defined(BR2_BPM_L3FT)
#define FT_BREAK         5.0e3
#elif defined(BR2_BPM_L3PP_PHYS)
#define FT_BREAK         5.0e2   /* frozen Ft=500 diagnostic; not calibration */
#elif defined(BR2_BPM_L3SYM)
#define FT_BREAK         5.0e2   /* diagnostic only; not a calibrated material */
#elif defined(BR2_BPM_L3FTS)
#define FT_BREAK         5.0e1   /* overwritten at runtime from argv */
#else
#define FT_BREAK         5.0e1   /* N; FF/PF breakable */
#endif
#endif /* !FT_BREAK */
#ifdef CAL_USE_MC_BOND
#ifndef CAL_MC_C
#define CAL_MC_C         50.0e6  /* Pa; exploratory only — NOT cBond* */
#endif
#ifndef CAL_MC_PHI_DEG
#define CAL_MC_PHI_DEG   30.0    /* deg; exploratory only — NOT phiBond* */
#endif
#endif
/* Optional Phase-2 material lock for PureDEM Brazilian validation. */
#ifdef CAL_KN
#ifndef CAL_KS_OVER_KN
#define CAL_KS_OVER_KN 0.0
#endif
#endif
#if defined(BR2_PUREDEM_FIELD_AUDIT)
#ifndef FIELD_AUDIT_UTIL
#define FIELD_AUDIT_UTIL 0.85
#endif
#ifndef FIELD_AUDIT_FT
#define FIELD_AUDIT_FT   500.0   /* material Ft for util gate (not immortal) */
#endif
#endif
#ifdef BR2_BPM_L3FTS
static double g_ft_break = 5.0e1;
#define FT_NOW g_ft_break
#else
#define FT_NOW ((double)FT_BREAK)
#endif
#define FT_STRONG        1.0e12  /* PP / immortal */

#define RESIDUAL_TOL     0.02
#define TOL_IFACE        0.25
#define PF_FORCE_TOL     1.0e-3
#define PF_ACTIVE_FLOOR  1.0e-12
#define PF_ACTIVE_RATIO_MIN 0.80
#define TX_CONT_RATIO_MIN   0.80

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static PlateContactPairs *g_top_pairs = NULL, *g_bot_pairs = NULL;
#ifdef BR2_G0_LOAD_B1
#define B1_SHARE_H   (0.5 * SPACING) /* R=0.002: outer row only */
#define B1_SHARE_CAP 64
static int g_b1_top_id[B1_SHARE_CAP];
static int g_b1_bot_id[B1_SHARE_CAP];
static int g_b1_n_top = 0;
static int g_b1_n_bot = 0;
#endif
static double g_E = 60.0e9, g_nu = 0.20;
static RigidDisplayMesh g_plates;
static const int PLATE_PHYS_IDS[2] = {4, 5};
/* P1 only: rigid display base seat (mesh face → DEM face). Motion adds cur_offset. */
static double g_plate_seat_top = 0.0;
static double g_plate_seat_bot = 0.0;

static double plate_offset_by_phys(int phys_id, void *ctx)
{
    (void)ctx;
    if (phys_id == 5 && g_top)
        return g_plate_seat_top + g_top->cur_offset;
    if (phys_id == 4 && g_bot)
        return g_plate_seat_bot + g_bot->cur_offset;
    return 0.0;
}

#if defined(BR2_PACK_ADR024_G0) || defined(BR2_BPM_PACK)
#define BR2_NEED_PLATE_DISPLAY_FIT 1
#endif
#ifdef BR2_NEED_PLATE_DISPLAY_FIT
/* Reseat + set display half-width; keep thickness in z. */
static void plate_display_fit_contact(double y_top, double y_bot, double x_half)
{
    int i;
    double ymin_top = 1.0e300, ymax_bot = -1.0e300;
    double max_ax = 0.0;
    int n_top = 0, n_bot = 0;

    if (g_plates.node_num <= 0) return;
    for (i = 0; i < g_plates.node_num; ++i) {
        double ax = fabs(g_plates.x0[i]);
        if (ax > max_ax) max_ax = ax;
        if (g_plates.node_phys[i] == 5) {
            if (g_plates.y0[i] < ymin_top) ymin_top = g_plates.y0[i];
            n_top++;
        } else if (g_plates.node_phys[i] == 4) {
            if (g_plates.y0[i] > ymax_bot) ymax_bot = g_plates.y0[i];
            n_bot++;
        }
    }
    if (n_top > 0) g_plate_seat_top = y_top - ymin_top;
    if (n_bot > 0) g_plate_seat_bot = y_bot - ymax_bot;

    if (max_ax > 1.0e-15 && x_half > 0.0) {
        double sx = x_half / max_ax;
        for (i = 0; i < g_plates.node_num; ++i)
            g_plates.x0[i] *= sx;
    }
    printf("[BR2] plate display: seat_top=%.6e seat_bot=%.6e x_half=%.6e "
           "(mesh max_ax=%.6e)\n",
           g_plate_seat_top, g_plate_seat_bot, x_half, max_ax);
}
#endif

#ifdef BR2_G0_P2
#define P2_GATE_N        20
#define P2_POLAR_FRAC_Y  0.80
#define P2_POLAR_MAX     0.20

static void write_p2_classical_gates(FILE *rep)
{
    int i, n = 0, n_polar = 0, n_lateral = 0;
    int *order = NULL;
    int *used = NULL;
    double cy = 0.0, cx = 0.0;
    FILE *csv;

    if (bond_num <= 0 || !bond_break_step || !s_x0 || !s_y0 || !s_z0) return;
    order = (int *)malloc(sizeof(int) * (size_t)bond_num);
    used = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!order || !used) {
        free(order);
        free(used);
        return;
    }
    for (;;) {
        int best = -1, best_step = 0x7fffffff;
        for (i = 0; i < bond_num; ++i) {
            int st = bond_break_step[i];
            if (st < 0 || used[i]) continue;
            if (st < best_step || (st == best_step && (best < 0 || i < best))) {
                best = i;
                best_step = st;
            }
        }
        if (best < 0) break;
        used[best] = 1;
        order[n++] = best;
        if (n >= P2_GATE_N) break;
    }

    csv = br2_fopen("/monitor/p2_early_breaks.csv", "w");
    if (csv)
        fprintf(csv, "rank,bond_id,break_step,mx,my,mz,adx,ady,polar,lateral\n");
    for (i = 0; i < n; ++i) {
        int b = order[i];
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double mx = 0.5 * (s_x0[a] + s_x0[c]);
        double my = 0.5 * (s_y0[a] + s_y0[c]);
        double mz = 0.5 * (s_z0[a] + s_z0[c]);
        double adx = fabs(bond_rx0[b]);
        double ady = fabs(bond_ry0[b]);
        int polar = (fabs(my) >= P2_POLAR_FRAC_Y * RD) ? 1 : 0;
        int lateral = (adx > ady) ? 1 : 0;
        if (polar) n_polar++;
        if (lateral) n_lateral++;
        cx += mx;
        cy += my;
        if (csv)
            fprintf(csv, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    i + 1, b, bond_break_step[b], mx, my, mz, adx, ady,
                    polar, lateral);
    }
    if (csv) fclose(csv);
    if (n > 0) {
        cx /= (double)n;
        cy /= (double)n;
    }

    {
        double polar_frac = n > 0 ? (double)n_polar / (double)n : 0.0;
        double lat_frac = n > 0 ? (double)n_lateral / (double)n : 0.0;
        int a_ok = (polar_frac < P2_POLAR_MAX) ? 1 : 0;
        FILE *g = br2_fopen("/monitor/p2_gates.csv", "w");
        if (g) {
            fprintf(g, "metric,value,criterion,result\n");
            fprintf(g, "alpha_deg,%d,,info\n", BR2_P2_ALPHA_DEG);
            fprintf(g, "early_N,%d,,info\n", n);
            fprintf(g, "polar_frac,%.6f,<%.2f,%s\n",
                    polar_frac, P2_POLAR_MAX, a_ok ? "PASS" : "FAIL");
            fprintf(g, "centroid_x,%.8e,,info\n", cx);
            fprintf(g, "centroid_y,%.8e,,info\n", cy);
            fprintf(g, "centroid_y_over_Rd,%.6f,,info\n", cy / RD);
            fprintf(g, "lateral_frac,%.6f,,info\n", lat_frac);
            fprintf(g, "criterion_A_polar_crush,,<%.0f%% of first %d,"
                    "%s\n",
                    P2_POLAR_MAX * 100.0, P2_GATE_N, a_ok ? "PASS" : "FAIL");
            fclose(g);
        }
        printf("[BR2_G0_P2] gates N=%d polar_frac=%.3f (A %s) "
               "centroid_y/Rd=%.3f lateral_frac=%.3f alpha=%d\n",
               n, polar_frac, a_ok ? "PASS" : "FAIL", cy / RD, lat_frac,
               BR2_P2_ALPHA_DEG);
        if (rep) {
            fprintf(rep, "## P2 Classical gates (informative)\n\n");
            fprintf(rep, "Goal: **approach** Hondros-field characteristics "
                    "(not recover continuum solution).\n\n");
            fprintf(rep, "| Gate | Value | Criterion | Result |\n");
            fprintf(rep, "|------|------:|-----------|--------|\n");
            fprintf(rep, "| α (contact half-angle) | %d° | fixed | info |\n",
                    BR2_P2_ALPHA_DEG);
            fprintf(rep, "| Early breaks N | %d | first %d by step | info |\n",
                    n, P2_GATE_N);
            fprintf(rep,
                    "| **A Polar crush** | polar_frac=%.3f | "
                    "<%.0f%% in |y|>=%.2f Rd | **%s** |\n",
                    polar_frac, P2_POLAR_MAX * 100.0, P2_POLAR_FRAC_Y,
                    a_ok ? "PASS" : "FAIL");
            fprintf(rep, "| B Centroid y/Rd | %.3f | near 0 preferred | info |\n",
                    cy / RD);
            fprintf(rep, "| C Lateral share | %.3f | high preferred | info |\n\n",
                    lat_frac);
            fprintf(rep, "CSV: `monitor/p2_gates.csv`, "
                    "`monitor/p2_early_breaks.csv`\n\n");
        }
    }
    free(order);
    free(used);
}
#endif

#if !defined(BR2_PACK_ADR024_G0) && !defined(BR2_BPM_PACK)
static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);
    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x; sphere_y[count] = y; sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R; sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}
#endif

static void ensure_dirs(void)
{
    char path[640];
    const char *subs[] = {
        "", "/curve", "/monitor", "/vtk", "/events", "/report", "/debug"
    };
    int i;
    for (i = 0; i < (int)(sizeof(subs) / sizeof(subs[0])); ++i) {
        snprintf(path, sizeof(path), "%s%s", g_out_dir, subs[i]);
#ifdef _WIN32
        _mkdir(path);
#else
        mkdir(path, 0755);
#endif
    }
}

void br2_fracture_stats_free(Br2FractureStats *s)
{
    if (!s) return;
    free(s->break_step);
    free(s->break_force);
    free(s->bond_active);
    memset(s, 0, sizeof(*s));
}

static void capture_fracture_stats(Br2FractureStats *st,
                                   int steps_end,
                                   int first_id,
                                   int first_step,
                                   int broken_end,
                                   int event_count)
{
    int b;
    if (!st) return;
    st->steps_end = steps_end;
    st->first_break_id = first_id;
    st->first_break_step = first_step;
    st->broken_end = broken_end;
    st->event_count = event_count;
    st->bond_num = bond_num;
    st->break_step = (int *)calloc((size_t)bond_num, sizeof(int));
    st->break_force = (double *)calloc((size_t)bond_num, sizeof(double));
    st->bond_active = (int *)calloc((size_t)bond_num, sizeof(int));
    if (!st->break_step || !st->break_force || !st->bond_active) {
        br2_fracture_stats_free(st);
        return;
    }
    for (b = 0; b < bond_num; ++b) {
        st->break_step[b] = bond_break_step[b];
        st->break_force[b] = bond_break_force[b];
        st->bond_active[b] = bond_active[b];
    }
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void set_bond_kn_all(double kn, double ks)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = ks;
    }
}

/* Bond Break = ON: FF breakable; PF/PP immortal (A2 interface isolation).
 * L2-B: all bonds immortal (FT_STRONG). */
static void set_bond_ft_fracture(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
#ifdef BR2_P2_L2B
        bond_ft[b] = FT_STRONG;
#else
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        if (is_ff)
#ifdef BR2_BPM_L3FTS
            bond_ft[b] = g_ft_break;
#else
            bond_ft[b] = FT_BREAK;
#endif
        else
            bond_ft[b] = FT_STRONG;
#endif
    }
}

#ifdef BR2_G0_TOPO_A3
#define A3_Y_MIN (9.5 * SPACING) /* 0.038: outer two layers + inward to third */
static int a3_bond_exists(int a, int c)
{
    int b;
    if (a > c) {
        int t = a;
        a = c;
        c = t;
    }
    for (b = 0; b < bond_num; ++b) {
        if (bond_sphereA[b] == a && bond_sphereB[b] == c)
            return 1;
    }
    return 0;
}

/* Extra FF: adjacent polar rows, dx=±sp, dy=±sp. Packing/rcut unchanged. */
static int a3_add_polar_inward_diag(void)
{
    int i, j, n_add = 0, n_046 = 0, n_042 = 0;
    const double tol = 0.20 * SPACING;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (fabs(sphere_y[i]) + 1.0e-12 < A3_Y_MIN) continue;
        if (fabs(sphere_x[i]) > BAND_HALF + 1.0e-12) continue;
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, midy;
            if (sphere_motion_mode[j] != MOTION_FREE) continue;
            if (fabs(sphere_y[j]) + 1.0e-12 < A3_Y_MIN) continue;
            if (fabs(sphere_x[j]) > BAND_HALF + 1.0e-12) continue;
            if (sphere_y[i] * sphere_y[j] < 0.0) continue;
            dx = fabs(sphere_x[i] - sphere_x[j]);
            dy = fabs(sphere_y[i] - sphere_y[j]);
            if (fabs(dx - SPACING) > tol) continue;
            if (fabs(dy - SPACING) > tol) continue;
            if (a3_bond_exists(i, j)) continue;
            if (bond_num >= proto_cap_bond) {
                fprintf(stderr, "[A-3] bond cap exceeded\n");
                return -1;
            }
            bond_sphereA[bond_num] = i;
            bond_sphereB[bond_num] = j;
            bond_kn[bond_num] = 1.0e3;
            bond_ks[bond_num] = 0.0;
            bond_active[bond_num] = BOND_ACTIVE;
            bond_num++;
            n_add++;
            midy = 0.5 * (fabs(sphere_y[i]) + fabs(sphere_y[j]));
            if (midy > 0.043)
                n_046++;
            else
                n_042++;
        }
    }
    printf("[A-3] polar inward diag FF added=%d (0.046-0.042=%d, 0.042-0.038=%d)\n",
           n_add, n_046, n_042);
    return (n_add > 0) ? 0 : -1;
}
#endif

#ifdef BR2_BPM_PACK
#ifndef BPM_R_MIN
#define BPM_R_MIN        0.0016
#endif
#ifndef BPM_R_MAX
#define BPM_R_MAX        0.0024
#endif
#define BPM_PHI_TARGET   0.84
#ifndef BPM_PACK_SEED
#define BPM_PACK_SEED    20260819u
#endif
#define BPM_RELAX_FAC    1.0
#define BPM_SEP_EPS      1.0e-6
#ifndef BPM_S_START
#define BPM_S_START      0.85
#endif
#define BPM_DS_INIT      0.02
#define BPM_DS_TOL       1.0e-4
#define BPM_MAX_STAGE    200
#define BPM_MAX_RECOV    600
#define BPM_ITER_STAGE   4000
#define BPM_SHAKE_FRAC   0.05
#define BPM_SHAKE_PER    3
#define BPM_DRIFT_FRAC   0.0
#define BPM_PRUNE_STALL  3
#define BPM_VOID_DIV     4
#ifndef BPM_MAX_INSERT
#define BPM_MAX_INSERT   518
#endif
#define BPM_RATTLER_Z    2
#define BPM_RATTLER_PASS 5
#define BPM_GAP_TOL_REL  0.01

static int g_bpm_overlap_pairs = -1;
static double g_bpm_min_lambda = 0.0;
static double g_bpm_r_mean = 0.0;

#if defined(BR2_BPM_L1NET_Q1) || defined(BR2_BPM_L1NET_Q2) || defined(BR2_BPM_L1NET_V)
/* Shared L1Q/L1V helpers: local phi + hop2 FF quality on DEM band. */
#define L1Q_PHI_R_FAC   3.0
#define L1Q_P_WEAK      0.20

static int l1q_in_band(int i)
{
    return (fabs(sphere_x[i]) <= BAND_HALF + 1.0e-12) ? 1 : 0;
}

static int l1q_pair_overlap(int a, int b)
{
    double dx, dy, d, lim;
    if (a == b) return 0;
    dx = sphere_x[a] - sphere_x[b];
    dy = sphere_y[a] - sphere_y[b];
    d = sqrt(dx * dx + dy * dy);
    lim = (sphere_radius[a] + sphere_radius[b]) * (1.0 - 1.0e-12);
    return (d < lim) ? 1 : 0;
}

static int l1q_eval_band(const int *band, int nb, double R_mean,
                         double *phi_loc, int *hop2, double *Q,
                         double *Q_mean, double *Q_p20)
{
    int i, j, u, v, head, tail, *adj, *deg, *qbuf, *dist, *seen;
    double *phi_n, *hop_n, *Q_sort;
    double rphi, rphi2, phi_min, phi_max, h_min, h_max;
    int stamp = 1;

    if (nb <= 0) return -1;
    rphi = L1Q_PHI_R_FAC * R_mean;
    rphi2 = rphi * rphi;

    adj = (int *)malloc((size_t)nb * (size_t)nb * sizeof(int));
    deg = (int *)calloc((size_t)nb, sizeof(int));
    qbuf = (int *)malloc((size_t)nb * sizeof(int));
    dist = (int *)malloc((size_t)nb * sizeof(int));
    seen = (int *)calloc((size_t)nb, sizeof(int));
    phi_n = (double *)malloc((size_t)nb * sizeof(double));
    hop_n = (double *)malloc((size_t)nb * sizeof(double));
    Q_sort = (double *)malloc((size_t)nb * sizeof(double));
    if (!adj || !deg || !qbuf || !dist || !seen || !phi_n || !hop_n ||
        !Q_sort) {
        free(adj); free(deg); free(qbuf); free(dist); free(seen);
        free(phi_n); free(hop_n); free(Q_sort);
        return -1;
    }

    for (i = 0; i < nb; ++i) {
        int ii = band[i];
        double area = 0.0;
        for (j = 0; j < nb; ++j) {
            int jj = band[j];
            double dx = sphere_x[ii] - sphere_x[jj];
            double dy = sphere_y[ii] - sphere_y[jj];
            if (dx * dx + dy * dy <= rphi2 + 1.0e-18)
                area += M_PI * sphere_radius[jj] * sphere_radius[jj];
        }
        phi_loc[i] = area / (M_PI * rphi2);
    }

    for (i = 0; i < nb; ++i) {
        int ii = band[i];
        for (j = i + 1; j < nb; ++j) {
            int jj = band[j];
            double dx = sphere_x[ii] - sphere_x[jj];
            double dy = sphere_y[ii] - sphere_y[jj];
            double d = sqrt(dx * dx + dy * dy);
            double lim = (sphere_radius[ii] + sphere_radius[jj]) *
                         (1.0 + BPM_GAP_TOL_REL);
            if (d <= lim + 1.0e-15) {
                adj[i * nb + deg[i]++] = j;
                adj[j * nb + deg[j]++] = i;
            }
        }
    }

    for (i = 0; i < nb; ++i) {
        int cnt = 0;
        head = tail = 0;
        stamp++;
        if (stamp == 0) {
            memset(seen, 0, (size_t)nb * sizeof(int));
            stamp = 1;
        }
        qbuf[tail++] = i;
        seen[i] = stamp;
        dist[i] = 0;
        while (head < tail) {
            u = qbuf[head++];
            if (dist[u] >= 2) continue;
            for (j = 0; j < deg[u]; ++j) {
                v = adj[u * nb + j];
                if (seen[v] == stamp) continue;
                seen[v] = stamp;
                dist[v] = dist[u] + 1;
                if (dist[v] <= 2) {
                    cnt++;
                    if (dist[v] < 2)
                        qbuf[tail++] = v;
                }
            }
        }
        hop2[i] = cnt;
    }

    phi_min = phi_max = phi_loc[0];
    h_min = h_max = (double)hop2[0];
    for (i = 1; i < nb; ++i) {
        if (phi_loc[i] < phi_min) phi_min = phi_loc[i];
        if (phi_loc[i] > phi_max) phi_max = phi_loc[i];
        if ((double)hop2[i] < h_min) h_min = (double)hop2[i];
        if ((double)hop2[i] > h_max) h_max = (double)hop2[i];
    }
    for (i = 0; i < nb; ++i) {
        phi_n[i] = (phi_max > phi_min + 1.0e-15)
                       ? (phi_loc[i] - phi_min) / (phi_max - phi_min)
                       : 0.5;
        hop_n[i] = (h_max > h_min + 1.0e-15)
                       ? (((double)hop2[i] - h_min) / (h_max - h_min))
                       : 0.5;
        Q[i] = 0.5 * phi_n[i] + 0.5 * hop_n[i];
        Q_sort[i] = Q[i];
    }
    for (i = 1; i < nb; ++i) {
        double key = Q_sort[i];
        j = i - 1;
        while (j >= 0 && Q_sort[j] > key) {
            Q_sort[j + 1] = Q_sort[j];
            j--;
        }
        Q_sort[j + 1] = key;
    }
    {
        int idx = (int)floor(L1Q_P_WEAK * (double)(nb - 1) + 1.0e-12);
        if (idx < 0) idx = 0;
        if (idx >= nb) idx = nb - 1;
        *Q_p20 = Q_sort[idx];
    }
    *Q_mean = 0.0;
    for (i = 0; i < nb; ++i)
        *Q_mean += Q[i];
    *Q_mean /= (double)nb;

    free(adj); free(deg); free(qbuf); free(dist); free(seen);
    free(phi_n); free(hop_n); free(Q_sort);
    return 0;
}

static double l1q_weak_mean(const double *Q, int nb, double Q_p20)
{
    int i, nw = 0;
    double s = 0.0;
    for (i = 0; i < nb; ++i) {
        if (Q[i] < Q_p20 + 1.0e-15) {
            s += Q[i];
            nw++;
        }
    }
    return (nw > 0) ? (s / (double)nw) : 0.0;
}

#ifdef BR2_BPM_L1NET_V
/* Report-only: no jam-after heal; pack quality after cavity-aware densify. */
static int bpm_l1v_report_q(double R_mean)
{
    int i, nb = 0, *band, *hop2;
    double *phi_loc, *Q, Q_mean, Q_p20, Q_weak;

    if (R_mean <= 0.0) return -1;
    band = (int *)malloc((size_t)sphere_num * sizeof(int));
    if (!band) return -1;
    for (i = 0; i < sphere_num; ++i)
        if (l1q_in_band(i)) band[nb++] = i;
    if (nb <= 0) {
        free(band);
        return -1;
    }
    phi_loc = (double *)malloc((size_t)nb * sizeof(double));
    Q = (double *)malloc((size_t)nb * sizeof(double));
    hop2 = (int *)malloc((size_t)nb * sizeof(int));
    if (!phi_loc || !Q || !hop2) {
        free(band); free(phi_loc); free(Q); free(hop2);
        return -1;
    }
    if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean,
                      &Q_p20) != 0) {
        free(band); free(phi_loc); free(Q); free(hop2);
        return -1;
    }
    Q_weak = l1q_weak_mean(Q, nb, Q_p20);
    printf("[L1V] Q_report: nb=%d Q_mean=%.4f Q_p20=%.4f Q_weak=%.4f "
           "R_mean=%.6e\n",
           nb, Q_mean, Q_p20, Q_weak, R_mean);
    free(band); free(phi_loc); free(Q); free(hop2);
    return 0;
}
#endif /* BR2_BPM_L1NET_V */
#endif /* Q1 || Q2 || V */

#ifdef BR2_BPM_L1NET_Q1
/* L1Q1: near-equal-R swaps + void nudge (kept; OUT=Q1B). */
#define L1Q1_MAX_PASS    3
#define L1Q1_SWAP_DIST   10.0
#define L1Q1_R_MATCH     0.05

static unsigned g_l1q1_rng;

static unsigned l1q1_randu(void)
{
    g_l1q1_rng = g_l1q1_rng * 1664525u + 1013904223u;
    return g_l1q1_rng;
}

static int l1q1_swap_ok(int a, int b)
{
    int k;
    double xa, ya, xb, yb;
    xa = sphere_x[a]; ya = sphere_y[a];
    xb = sphere_x[b]; yb = sphere_y[b];
    sphere_x[a] = xb; sphere_y[a] = yb;
    sphere_x[b] = xa; sphere_y[b] = ya;
    for (k = 0; k < sphere_num; ++k) {
        if (k != a && l1q_pair_overlap(a, k)) {
            sphere_x[a] = xa; sphere_y[a] = ya;
            sphere_x[b] = xb; sphere_y[b] = yb;
            return 0;
        }
        if (k != b && l1q_pair_overlap(b, k)) {
            sphere_x[a] = xa; sphere_y[a] = ya;
            sphere_x[b] = xb; sphere_y[b] = yb;
            return 0;
        }
    }
    return 1;
}

static void l1q1_unswap(int a, int b, double xa, double ya, double xb, double yb)
{
    sphere_x[a] = xa; sphere_y[a] = ya;
    sphere_x[b] = xb; sphere_y[b] = yb;
}

static int l1q1_nudge_ok(int a, double nx, double ny, double step)
{
    int k;
    double xa = sphere_x[a], ya = sphere_y[a];
    sphere_x[a] = xa + step * nx;
    sphere_y[a] = ya + step * ny;
    if (fabs(sphere_x[a]) > BAND_HALF + 1.0e-12) {
        sphere_x[a] = xa; sphere_y[a] = ya;
        return 0;
    }
    {
        double rr = sphere_x[a] * sphere_x[a] + sphere_y[a] * sphere_y[a];
        double rmax = RD - sphere_radius[a];
        if (rr > rmax * rmax + 1.0e-18) {
            sphere_x[a] = xa; sphere_y[a] = ya;
            return 0;
        }
    }
    for (k = 0; k < sphere_num; ++k) {
        if (k != a && l1q_pair_overlap(a, k)) {
            sphere_x[a] = xa; sphere_y[a] = ya;
            return 0;
        }
    }
    return 1;
}

static int bpm_l1q1_heal(double R_mean)
{
    int *band, nb, i, pass, n_swap_tot = 0, n_nudge_tot = 0;
    double *phi_loc, *Q;
    int *hop2;
    double Q_mean0, Q_p20_0, Q_mean1, Q_p20_1, Q_weak0, Q_weak1;
    double swap_r2;

    if (!(R_mean > 0.0) || sphere_num <= 0) return -1;
    g_l1q1_rng = (unsigned)BPM_PACK_SEED ^ 0x513101u;

    band = (int *)malloc((size_t)sphere_num * sizeof(int));
    if (!band) return -1;
    nb = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (l1q_in_band(i))
            band[nb++] = i;
    }
    if (nb < 8) {
        free(band);
        fprintf(stderr, "[L1Q1] DEM-band too small nb=%d\n", nb);
        return -1;
    }

    phi_loc = (double *)malloc((size_t)nb * sizeof(double));
    Q = (double *)malloc((size_t)nb * sizeof(double));
    hop2 = (int *)malloc((size_t)nb * sizeof(int));
    if (!phi_loc || !Q || !hop2) {
        free(band); free(phi_loc); free(Q); free(hop2);
        return -1;
    }

    if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean0,
                      &Q_p20_0) != 0) {
        free(band); free(phi_loc); free(Q); free(hop2);
        return -1;
    }
    Q_weak0 = l1q_weak_mean(Q, nb, Q_p20_0);
    printf("[L1Q1] before: nb=%d Q_mean=%.4f Q_p20=%.4f Q_weak=%.4f "
           "R_mean=%.6e\n",
           nb, Q_mean0, Q_p20_0, Q_weak0, R_mean);

    swap_r2 = (L1Q1_SWAP_DIST * R_mean) * (L1Q1_SWAP_DIST * R_mean);
    for (pass = 0; pass < L1Q1_MAX_PASS; ++pass) {
        int n_swap = 0, n_nudge = 0;
        double rphi = L1Q_PHI_R_FAC * R_mean;
        if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean1,
                          &Q_p20_1) != 0)
            break;
        for (i = 0; i < nb; ++i) {
            int a, b_try, t, n_cand, *cands;
            double xa, ya, xb, yb, Qi, Qj;
            if (Q[i] >= Q_p20_1 - 1.0e-15)
                continue;
            a = band[i];
            cands = (int *)malloc((size_t)nb * sizeof(int));
            if (!cands) continue;
            n_cand = 0;
            for (t = 0; t < nb; ++t) {
                double dx, dy, ra, rb;
                if (Q[t] < 0.5 - 1.0e-15) continue;
                if (t == i) continue;
                ra = sphere_radius[a];
                rb = sphere_radius[band[t]];
                if (fabs(ra - rb) > L1Q1_R_MATCH * (ra + rb) + 1.0e-18)
                    continue;
                dx = sphere_x[a] - sphere_x[band[t]];
                dy = sphere_y[a] - sphere_y[band[t]];
                if (dx * dx + dy * dy > swap_r2 + 1.0e-18) continue;
                cands[n_cand++] = t;
            }
            if (n_cand > 0) {
                b_try = cands[l1q1_randu() % (unsigned)n_cand];
                free(cands);
                Qi = Q[i];
                Qj = Q[b_try];
                xa = sphere_x[a]; ya = sphere_y[a];
                xb = sphere_x[band[b_try]]; yb = sphere_y[band[b_try]];
                if (l1q1_swap_ok(a, band[b_try])) {
                    if (Qj + 1.0e-15 >= Qi) {
                        n_swap++;
                        n_swap_tot++;
                        continue;
                    }
                    l1q1_unswap(a, band[b_try], xa, ya, xb, yb);
                }
            } else {
                free(cands);
            }
            {
                double cxn = 0.0, cyn = 0.0, wsum = 0.0, nx, ny, nn;
                int j;
                for (j = 0; j < nb; ++j) {
                    double dx, dy, d2;
                    if (j == i) continue;
                    dx = sphere_x[band[j]] - sphere_x[a];
                    dy = sphere_y[band[j]] - sphere_y[a];
                    d2 = dx * dx + dy * dy;
                    if (d2 > rphi * rphi + 1.0e-18) continue;
                    cxn += sphere_x[band[j]];
                    cyn += sphere_y[band[j]];
                    wsum += 1.0;
                }
                if (wsum < 1.0e-12) continue;
                cxn /= wsum; cyn /= wsum;
                nx = sphere_x[a] - cxn;
                ny = sphere_y[a] - cyn;
                nn = sqrt(nx * nx + ny * ny);
                if (nn < 1.0e-18) continue;
                nx /= nn; ny /= nn;
                if (l1q1_nudge_ok(a, nx, ny, 0.15 * sphere_radius[a])) {
                    n_nudge++;
                    n_nudge_tot++;
                }
            }
        }
        printf("[L1Q1] pass=%d swaps=%d nudges=%d\n", pass, n_swap, n_nudge);
        if (n_swap + n_nudge == 0) break;
    }

    if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean1,
                      &Q_p20_1) != 0) {
        free(band); free(phi_loc); free(Q); free(hop2);
        return -1;
    }
    Q_weak1 = l1q_weak_mean(Q, nb, Q_p20_1);
    printf("[L1Q1] after:  Q_mean=%.4f Q_p20=%.4f Q_weak=%.4f "
           "swaps_tot=%d nudges_tot=%d\n",
           Q_mean1, Q_p20_1, Q_weak1, n_swap_tot, n_nudge_tot);

    free(band); free(phi_loc); free(Q); free(hop2);
    return 0;
}
#endif /* BR2_BPM_L1NET_Q1 */

#ifdef BR2_BPM_L1NET_Q2
/* L1Q2: P20 weak gap-closing moves accepted only if no new overlap.
 * Then verify; radii frozen; no bond-rule change. */
#define L1Q2_SOFT_ITERS   60
#define L1Q2_ATTRACT_MAX  1.40
#define L1Q2_STEP_FAC     0.02
#define L1Q2_MAX_DISP     1.0

static void l1q2_clamp_disk(int a)
{
    double rr, rmax, s;
    rmax = RD - sphere_radius[a];
    if (rmax < 0.0) rmax = 0.0;
    rr = sphere_x[a] * sphere_x[a] + sphere_y[a] * sphere_y[a];
    if (rr > rmax * rmax + 1.0e-18) {
        s = rmax / sqrt(rr);
        sphere_x[a] *= s;
        sphere_y[a] *= s;
    }
}

static int l1q2_would_overlap(int a)
{
    int j;
    for (j = 0; j < sphere_num; ++j) {
        double dx, dy, d, lim;
        if (j == a) continue;
        dx = sphere_x[a] - sphere_x[j];
        dy = sphere_y[a] - sphere_y[j];
        d = sqrt(dx * dx + dy * dy);
        lim = sphere_radius[a] + sphere_radius[j];
        if (d + 1.0e-12 < lim)
            return 1;
    }
    return 0;
}

static int bpm_l1q2_heal(double R_mean)
{
    int *band, *weak, nb, nw, i, j, it;
    double *phi_loc, *Q;
    int *hop2;
    double Q_mean0, Q_p20_0, Q_mean1, Q_p20_1, Q_weak0, Q_weak1;
    double *x0, *y0, max_step, max_disp;
    int n_moved = 0, n_accept = 0;
    ParticlePackReport vfin;

    if (!(R_mean > 0.0) || sphere_num <= 0) return -1;

    band = (int *)malloc((size_t)sphere_num * sizeof(int));
    if (!band) return -1;
    nb = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (l1q_in_band(i))
            band[nb++] = i;
    }
    if (nb < 8) {
        free(band);
        fprintf(stderr, "[L1Q2] DEM-band too small nb=%d\n", nb);
        return -1;
    }

    phi_loc = (double *)malloc((size_t)nb * sizeof(double));
    Q = (double *)malloc((size_t)nb * sizeof(double));
    hop2 = (int *)malloc((size_t)nb * sizeof(int));
    weak = (int *)malloc((size_t)nb * sizeof(int));
    x0 = (double *)malloc((size_t)nb * sizeof(double));
    y0 = (double *)malloc((size_t)nb * sizeof(double));
    if (!phi_loc || !Q || !hop2 || !weak || !x0 || !y0) {
        free(band); free(phi_loc); free(Q); free(hop2); free(weak);
        free(x0); free(y0);
        return -1;
    }

    if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean0,
                      &Q_p20_0) != 0) {
        free(band); free(phi_loc); free(Q); free(hop2); free(weak);
        free(x0); free(y0);
        return -1;
    }
    Q_weak0 = l1q_weak_mean(Q, nb, Q_p20_0);
    nw = 0;
    for (i = 0; i < nb; ++i) {
        if (Q[i] < Q_p20_0 + 1.0e-15) {
            weak[nw] = i;
            x0[nw] = sphere_x[band[i]];
            y0[nw] = sphere_y[band[i]];
            nw++;
        }
    }
    printf("[L1Q2] before: nb=%d nw=%d Q_mean=%.4f Q_p20=%.4f Q_weak=%.4f "
           "R_mean=%.6e\n",
           nb, nw, Q_mean0, Q_p20_0, Q_weak0, R_mean);

    max_step = L1Q2_STEP_FAC * R_mean;
    max_disp = L1Q2_MAX_DISP * R_mean;

    for (it = 0; it < L1Q2_SOFT_ITERS; ++it) {
        for (i = 0; i < nw; ++i) {
            int gi = band[weak[i]];
            double fx = 0.0, fy = 0.0, fn;
            double xa = sphere_x[gi], ya = sphere_y[gi];
            double nx, ny, ddx, ddy, dd;
            for (j = 0; j < sphere_num; ++j) {
                double dx, dy, d, sumR, gap;
                if (j == gi) continue;
                dx = sphere_x[j] - sphere_x[gi];
                dy = sphere_y[j] - sphere_y[gi];
                d = sqrt(dx * dx + dy * dy);
                if (d < 1.0e-18) continue;
                sumR = sphere_radius[gi] + sphere_radius[j];
                if (d <= sumR + 1.0e-15) continue;
                if (d >= L1Q2_ATTRACT_MAX * sumR) continue;
                gap = d - sumR;
                fx += gap * (dx / d);
                fy += gap * (dy / d);
            }
            fn = sqrt(fx * fx + fy * fy);
            if (fn < 1.0e-18) continue;
            nx = xa + max_step * (fx / fn);
            ny = ya + max_step * (fy / fn);
            ddx = nx - x0[i];
            ddy = ny - y0[i];
            dd = sqrt(ddx * ddx + ddy * ddy);
            if (dd > max_disp + 1.0e-18) {
                nx = x0[i] + ddx * (max_disp / dd);
                ny = y0[i] + ddy * (max_disp / dd);
            }
            sphere_x[gi] = nx;
            sphere_y[gi] = ny;
            l1q2_clamp_disk(gi);
            n_moved++;
            if (l1q2_would_overlap(gi)) {
                sphere_x[gi] = xa;
                sphere_y[gi] = ya;
            } else {
                n_accept++;
            }
        }
    }

    particle_pack_verify(&vfin, 1.0e-12);
    if (vfin.overlap_pairs != 0) {
        fprintf(stderr, "[L1Q2] residual overlap_pairs=%d — abort heal\n",
                vfin.overlap_pairs);
        free(band); free(phi_loc); free(Q); free(hop2); free(weak);
        free(x0); free(y0);
        return -1;
    }

    if (l1q_eval_band(band, nb, R_mean, phi_loc, hop2, Q, &Q_mean1,
                      &Q_p20_1) != 0) {
        free(band); free(phi_loc); free(Q); free(hop2); free(weak);
        free(x0); free(y0);
        return -1;
    }
    Q_weak1 = l1q_weak_mean(Q, nb, Q_p20_1);
    printf("[L1Q2] after:  Q_mean=%.4f Q_p20=%.4f Q_weak=%.4f "
           "tried=%d accepted=%d overlap=0\n",
           Q_mean1, Q_p20_1, Q_weak1, n_moved, n_accept);

    free(band); free(phi_loc); free(Q); free(hop2); free(weak);
    free(x0); free(y0);
    return 0;
}
#endif /* BR2_BPM_L1NET_Q2 */

static int bpm_n0_pack(int *tet_phys)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    RandDensePackConfig pcfg;
    RandDensePackReport prep_pack;
    ParticlePackReport prep;
    int n_rattler = 0;
    double Rd_use;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = RD;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = SPACING;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) return -1;
    Rd_use = (gctx.Rd > 0.0) ? gctx.Rd : RD;

    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.cx = gctx.center[0];
    pcfg.cy = gctx.center[1];
    pcfg.Rd = Rd_use;
    pcfg.R_min = BPM_R_MIN;
    pcfg.R_max = BPM_R_MAX;
    pcfg.rho = 2000.0;
    pcfg.thickness = THICKNESS;
    pcfg.phi_target = BPM_PHI_TARGET;
    pcfg.seed = BPM_PACK_SEED;
    pcfg.relax = BPM_RELAX_FAC;
    pcfg.sep_eps = BPM_SEP_EPS;
    pcfg.s_start = BPM_S_START;
    pcfg.ds_init = BPM_DS_INIT;
    pcfg.ds_tol = BPM_DS_TOL;
    pcfg.max_stage = BPM_MAX_STAGE;
    pcfg.max_recov = BPM_MAX_RECOV;
    pcfg.iter_per_stage = BPM_ITER_STAGE;
    pcfg.shake_frac = BPM_SHAKE_FRAC;
    pcfg.shake_per_level = BPM_SHAKE_PER;
    pcfg.void_step_div = BPM_VOID_DIV;
    pcfg.max_insert = BPM_MAX_INSERT;
    pcfg.rattler_tol_rel = BPM_GAP_TOL_REL;
    pcfg.rattler_z_min = BPM_RATTLER_Z;
    pcfg.rattler_max_pass = BPM_RATTLER_PASS;
    pcfg.drift_frac = BPM_DRIFT_FRAC;
    pcfg.prune_stall_gate = BPM_PRUNE_STALL;
#ifdef BR2_BPM_L1NET_V
    pcfg.cavity_aware = 1;
    pcfg.cavity_local_iters = 64;
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && defined(BR2_PUREDEM_ELLIPSE_PATCH)
    pcfg.iface_band_half = PATCH_AX_RD * RD;
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && defined(BR2_PUREDEM_IFACE_NLAYERS)
    /* D3 n_layer opt-in: soft void bias for true cross-cut near-neighbors. */
    pcfg.iface_nlayers = (int)BR2_PUREDEM_IFACE_NLAYERS;
    if (pcfg.iface_nlayers < 0) pcfg.iface_nlayers = 0;
    pcfg.iface_band_half = BAND_HALF;
    pcfg.iface_cut_cm = 0.30;
    pcfg.iface_cut_mp = 0.80;
    pcfg.iface_gap_tol_rel = BPM_GAP_TOL_REL;
    pcfg.iface_Z_cap = 4.2;
    pcfg.iface_phi_cap = 0.85;
    printf("[L3XBC_PUREDEM] iface bias nlayers=%d depth=2*nlayers*Rmean "
           "cuts=0.30/0.80 Z_cap=%.1f phi_cap=%.2f (soft stop-bias only)\n",
           pcfg.iface_nlayers, pcfg.iface_Z_cap, pcfg.iface_phi_cap);
#endif
#ifdef BR2_BPM_JAM_AUDIT
    /* Read-only jam-stage topology CSV (no iface bias unless also enabled). */
#if defined(BR2_BPM_L3XBC_PUREDEM) && defined(BR2_PUREDEM_ELLIPSE_PATCH)
    pcfg.iface_band_half = PATCH_AX_RD * RD;
#else
    pcfg.iface_band_half = BAND_HALF;
#endif
    snprintf(pcfg.jam_audit_path, sizeof(pcfg.jam_audit_path),
             "%s/report/jam_stage_audit.csv", g_out_dir);
    printf("[L3XBC_PUREDEM] jam_audit -> %s\n", pcfg.jam_audit_path);
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && defined(BR2_PUREDEM_IFACE_SEED)
    /* Weak CM/MP interface seed at initial_placed only; relax unchanged. */
    pcfg.iface_seed_enable = (int)BR2_PUREDEM_IFACE_SEED;
    if (pcfg.iface_seed_enable < 0) pcfg.iface_seed_enable = 0;
    pcfg.iface_band_half = BAND_HALF;
    pcfg.iface_cut_cm = 0.30;
    pcfg.iface_cut_mp = 0.80;
    printf("[L3XBC_PUREDEM] iface_seed_enable=%d (placed prior only)\n",
           pcfg.iface_seed_enable);
#endif

#ifdef BR2_PACK_G1
    printf("[G1] generator=Mesh-guided (Tet prior); G0 random-dense NOT used\n");
    if (sphere_generate_disk_mesh_guided(&pcfg, MSH_PATH, &prep_pack) != 0)
        return -1;
#else
    if (sphere_generate_disk_random_dense(&pcfg, &prep_pack) != 0) return -1;
#endif
    if (sphere_pack_remove_rattlers(BPM_GAP_TOL_REL, BPM_RATTLER_Z,
                                    BPM_RATTLER_PASS, &n_rattler) != 0)
        return -1;
    if (sphere_clip_to_geometry(&gctx) != 0) return -1;
#ifdef BR2_PACK_AUDIT
    {
        char apath[640];
        double pxh = puredem_plate_x_half();
        snprintf(apath, sizeof(apath), "%s/report/pack_nearwall_audit.csv",
                 g_out_dir);
        packing_write_nearwall_audit(apath, pcfg.cx, pcfg.cy, pcfg.Rd, pxh,
                                     1.0 + BPM_GAP_TOL_REL);
    }
#endif
#if defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2)
    {
        double R_hex = 0.5 * (BPM_R_MIN + BPM_R_MAX);
        double mass_hex = 2000.0 * M_PI * R_hex * R_hex * THICKNESS;
        if (sphere_dem_band_hex_refill(gctx.center[0], gctx.center[1], Rd_use,
                                      R_hex, mass_hex, 2.0 * R_hex,
                                      BAND_HALF) != 0)
            return -1;
    }
#endif
    particle_pack_verify(&prep, 1.0e-12);
    g_bpm_overlap_pairs = prep.overlap_pairs;
    g_bpm_min_lambda = prep.min_lambda;
    g_bpm_r_mean = prep_pack.R_mean;
#if defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2)
    {
        int i;
        double sumR = 0.0;
        for (i = 0; i < sphere_num; ++i)
            sumR += sphere_radius[i];
        if (sphere_num > 0)
            g_bpm_r_mean = sumR / (double)sphere_num;
    }
#endif
    if (g_bpm_r_mean > 0.0)
        proto_sphere_radius = g_bpm_r_mean;
#ifdef BR2_BPM_L1NET_Q2
    if (bpm_l1q2_heal(g_bpm_r_mean > 0.0 ? g_bpm_r_mean
                                         : 0.5 * (BPM_R_MIN + BPM_R_MAX)) != 0)
        return -1;
    particle_pack_verify(&prep, 1.0e-12);
    g_bpm_overlap_pairs = prep.overlap_pairs;
    g_bpm_min_lambda = prep.min_lambda;
#elif defined(BR2_BPM_L1NET_Q1)
    if (bpm_l1q1_heal(g_bpm_r_mean > 0.0 ? g_bpm_r_mean
                                         : 0.5 * (BPM_R_MIN + BPM_R_MAX)) != 0)
        return -1;
    particle_pack_verify(&prep, 1.0e-12);
    g_bpm_overlap_pairs = prep.overlap_pairs;
    g_bpm_min_lambda = prep.min_lambda;
#elif defined(BR2_BPM_L1NET_V)
    (void)bpm_l1v_report_q(g_bpm_r_mean > 0.0 ? g_bpm_r_mean
                                              : 0.5 * (BPM_R_MIN + BPM_R_MAX));
#endif
    printf("[BR2_BPM_N0] L1 pack: seed=%u n=%d overlap=%d min_lambda=%.6f "
           "s=%.6f phi=%.4f R_mean=%.6e rattler=%d"
#if defined(BR2_BPM_L1NET_C) || defined(BR2_BPM_L1NET_C2)
           " [DEM-band hex]"
#elif defined(BR2_BPM_L1NET_Q2)
           " [L1Q2 soft-heal]"
#elif defined(BR2_BPM_L1NET_Q1)
           " [L1Q1 heal]"
#elif defined(BR2_BPM_L1NET_V)
           " [L1-V cavity]"
#endif
           "\n",
           (unsigned)BPM_PACK_SEED, sphere_num, prep.overlap_pairs,
           prep.min_lambda, prep_pack.s_final, prep_pack.phi_jammed,
           g_bpm_r_mean, n_rattler);
#ifdef BR2_BPM_L1NET_V
    printf("[L1V] pack_void: insert=%d r_void_max=%.6g n_void_ge_Rmin=%d "
           "min_gap_rel=%.3e\n",
           prep_pack.n_inserted, prep_pack.r_void_max_final,
           prep_pack.n_void_ge_Rmin_final, prep_pack.min_gap_rel);
#endif
    return 0;
}

static int bpm_n0_install_bonds(void)
{
    CandidateList cands;
    int i, j, n_ff = 0, n_pf = 0;
    double rcut_pf = SPACING * 1.42;

    proto_bond_rcut = rcut_pf;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 0.0;
    bond_num = 0;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;

    for (i = 0; i < sphere_num; ++i) {
        int mi = sphere_motion_mode[i];
        for (j = i + 1; j < sphere_num; ++j) {
            int mj = sphere_motion_mode[j];
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap = d - sumR;
            int ff = (mi == MOTION_FREE && mj == MOTION_FREE);
            int pf = ((mi == MOTION_PROXY && mj == MOTION_FREE) ||
                      (mi == MOTION_FREE && mj == MOTION_PROXY));
            if (ff) {
                if (sumR <= 0.0) continue;
                if (d > sumR * (1.0 + BPM_GAP_TOL_REL)) continue;
                if (candidate_list_push(&cands, i, j, d, gap,
                                        CAND_SRC_CONTACT) != 0) {
                    candidate_list_free(&cands);
                    return -1;
                }
                n_ff++;
            } else if (pf) {
                if (d > rcut_pf + 1.0e-12) continue;
                if (candidate_list_push(&cands, i, j, d, gap,
                                        CAND_SRC_INTERFACE) != 0) {
                    candidate_list_free(&cands);
                    return -1;
                }
                n_pf++;
            }
        }
    }

    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    {
        int n_free = 0;
        for (i = 0; i < sphere_num; ++i)
            if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
        printf("[BR2_BPM_N0] bonds FF=%d PF=%d PP=0 (inactive skipped) "
               "bond_num=%d rcut_pf=%.4f gap_tol_rel=%.3f "
               "Z_ff_mean=%.3f (2*FF/free, free=%d)\n",
               n_ff, n_pf, bond_num, rcut_pf, BPM_GAP_TOL_REL,
               (n_free > 0) ? (2.0 * (double)n_ff / (double)n_free) : 0.0,
               n_free);
    }
    return 0;
}

#ifdef BR2_BPM_L3SYM
#define L3SYM_YFRAC 0.90

static int bpm_polar_y_mirror(void)
{
    enum { CAP = 128 };
    int top[CAP], bot[CAP];
    int used_t[CAP], used_b[CAP];
    int nt = 0, nb = 0, i, j, n_pair, n_demote = 0, ov = 0;
    double ycut = L3SYM_YFRAC * RD;
    FILE *fp;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_y[i] > ycut) {
            if (nt < CAP) top[nt++] = i;
        } else if (sphere_y[i] < -ycut) {
            if (nb < CAP) bot[nb++] = i;
        }
    }
    for (i = 0; i < nt; ++i) used_t[i] = 0;
    for (i = 0; i < nb; ++i) used_b[i] = 0;
    n_pair = (nt < nb) ? nt : nb;

    fp = br2_fopen("/report/polar_mirror.csv", "w");
    if (fp)
        fprintf(fp, "role,id_top,id_bot,x0_top,y0_top,R_top,x0_bot,y0_bot,R_bot,x_new,y_abs\n");

    for (j = 0; j < n_pair; ++j) {
        int it = -1, ib = -1, ti = -1, bi = -1;
        double best = 1.0e300, xa, ya, xb, yb, xmid, yabs;
        if (nb <= nt) {
            for (i = 0; i < nb; ++i) {
                if (!used_b[i]) { bi = i; ib = bot[i]; break; }
            }
            for (i = 0; i < nt; ++i) {
                double dx;
                if (used_t[i]) continue;
                dx = fabs(sphere_x[top[i]] - sphere_x[ib]);
                if (dx < best) { best = dx; ti = i; it = top[i]; }
            }
        } else {
            for (i = 0; i < nt; ++i) {
                if (!used_t[i]) { ti = i; it = top[i]; break; }
            }
            for (i = 0; i < nb; ++i) {
                double dx;
                if (used_b[i]) continue;
                dx = fabs(sphere_x[bot[i]] - sphere_x[it]);
                if (dx < best) { best = dx; bi = i; ib = bot[i]; }
            }
        }
        if (it < 0 || ib < 0 || ti < 0 || bi < 0) break;
        used_t[ti] = 1;
        used_b[bi] = 1;
        xa = sphere_x[it]; ya = sphere_y[it];
        xb = sphere_x[ib]; yb = sphere_y[ib];
        xmid = 0.5 * (xa + xb);
        yabs = 0.5 * (fabs(ya) + fabs(yb));
        sphere_x[it] = xmid;
        sphere_x[ib] = xmid;
        sphere_y[it] = yabs;
        sphere_y[ib] = -yabs;
        sphere_z[it] = 0.0;
        sphere_z[ib] = 0.0;
        if (fp)
            fprintf(fp, "pair,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    it, ib, xa, ya, sphere_radius[it], xb, yb, sphere_radius[ib],
                    xmid, yabs);
    }
    for (i = 0; i < nt; ++i) {
        int s;
        double y0;
        if (used_t[i]) continue;
        s = top[i];
        y0 = sphere_y[s];
        sphere_y[s] = 0.99 * ycut;
        sphere_z[s] = 0.0;
        n_demote++;
        if (fp)
            fprintf(fp, "demote_top,%d,-1,%.8e,%.8e,%.8e,0,0,0,%.8e,%.8e\n",
                    s, sphere_x[s], y0, sphere_radius[s],
                    sphere_x[s], sphere_y[s]);
    }
    for (i = 0; i < nb; ++i) {
        int s;
        double y0;
        if (used_b[i]) continue;
        s = bot[i];
        y0 = sphere_y[s];
        sphere_y[s] = -0.99 * ycut;
        sphere_z[s] = 0.0;
        n_demote++;
        if (fp)
            fprintf(fp, "demote_bot,-1,%d,0,0,0,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    s, sphere_x[s], y0, sphere_radius[s],
                    sphere_x[s], fabs(sphere_y[s]));
    }
    if (fp) fclose(fp);

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sum = sphere_radius[i] + sphere_radius[j];
            if (d + 1.0e-12 < sum) ov++;
        }
    }
    printf("[L3SYM] |y|>0.9Rd FREE top=%d bot=%d pair=%d demote=%d "
           "overlap=%d (R kept; not a final pack)\n",
           nt, nb, n_pair, n_demote, ov);
    return 0;
}
#endif
#endif

#ifdef BR2_BPM_L3PSM
#define L3PSM_YFRAC 0.80
static int l3psm_polar_mirror(void)
{
    enum { CAP = 128 };
    int top[CAP], bot[CAP];
    int used_t[CAP], used_b[CAP];
    int nt = 0, nb = 0, i, n_pair = 0, n_unmatched = 0;
    double ycut = L3PSM_YFRAC * RD;
    FILE *fp;
    ParticlePackReport prep;

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (sphere_y[i] >= ycut) {
            if (nt < CAP) top[nt++] = i;
        } else if (sphere_y[i] <= -ycut) {
            if (nb < CAP) bot[nb++] = i;
        }
    }
    for (i = 0; i < nt; ++i) used_t[i] = 0;
    for (i = 0; i < nb; ++i) used_b[i] = 0;

    fp = br2_fopen("/report/polar_mirror.csv", "w");
    if (fp)
        fprintf(fp,
                "id_top,id_bot,x_top,y_top,R_top,x_bot0,y_bot0,R_bot0,"
                "x_bot1,y_bot1,R_bot1\n");

    for (;;) {
        int bi = -1, ti = -1, ib, it;
        double best = 1.0e300;
        for (i = 0; i < nb; ++i) {
            if (!used_b[i]) { bi = i; break; }
        }
        if (bi < 0) break;
        ib = bot[bi];
        for (i = 0; i < nt; ++i) {
            double dx;
            if (used_t[i]) continue;
            dx = fabs(sphere_x[top[i]] - sphere_x[ib]);
            if (dx < best) { best = dx; ti = i; }
        }
        if (ti < 0) break;
        it = top[ti];
        used_t[ti] = 1;
        used_b[bi] = 1;
        if (fp)
            fprintf(fp, "%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    it, ib,
                    sphere_x[it], sphere_y[it], sphere_radius[it],
                    sphere_x[ib], sphere_y[ib], sphere_radius[ib],
                    sphere_x[it], -sphere_y[it], sphere_radius[it]);
        sphere_x[ib] = sphere_x[it];
        sphere_y[ib] = -sphere_y[it];
        sphere_z[ib] = 0.0;
        sphere_radius[ib] = sphere_radius[it];
        n_pair++;
    }
    for (i = 0; i < nt; ++i)
        if (!used_t[i]) n_unmatched++;
    if (fp) fclose(fp);

    memset(&prep, 0, sizeof(prep));
    particle_pack_verify(&prep, 1.0e-12);
    printf("[L3PSM] |y|>=0.8Rd FREE top=%d bot=%d pair=%d unmatched_top=%d "
           "overlap=%d min_lambda=%.6f (top master; no demote; no Cy0)\n",
           nt, nb, n_pair, n_unmatched, prep.overlap_pairs, prep.min_lambda);
    return 0;
}
#endif

static int bond_type_code(int a, int c)
{
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) return 0;
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 2;
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1;
    return -1;
}

/* FF polar overload diagnosis (read-only). Polar: |y|/Rd>=0.80; core: |y|/Rd<0.30. */
#define FF_POLAR_Y 0.80
#define FF_CORE_Y  0.30

typedef struct {
    int n_alive, n_broken, n_ten, n_comp, n_r50, n_r90, n_will;
    double max_fn, max_ratio, max_yfrac, max_rfrac;
    int polar_alive, polar_broken, polar_ten, polar_r90;
    double polar_max_fn, polar_max_ratio;
    int core_alive, core_broken, core_ten, core_r90;
    double core_max_fn, core_max_ratio;
    int band_alive, band_r90;
} FfOverloadStat;

static int ff_is(int b)
{
    int a, c;
    if (b < 0 || b >= bond_num) return 0;
    a = bond_sphereA[b];
    c = bond_sphereB[b];
    return (sphere_motion_mode[a] == MOTION_FREE &&
            sphere_motion_mode[c] == MOTION_FREE);
}

static void ff_midpoint(int b, double *mx, double *my, double *mz)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    *mx = 0.5 * (sphere_x[a] + sphere_x[c]);
    *my = 0.5 * (sphere_y[a] + sphere_y[c]);
    *mz = 0.5 * (sphere_z[a] + sphere_z[c]);
}

static const char *ff_yregion(double yfrac)
{
    if (yfrac >= FF_POLAR_Y) return "polar";
    if (yfrac < FF_CORE_Y) return "core";
    return "band";
}

static void ff_collect(FfOverloadStat *s)
{
    int b;
    memset(s, 0, sizeof(*s));
    for (b = 0; b < bond_num; ++b) {
        double mx, my, mz, yf, rf, fn, ft, ratio;
        int alive, broken;
        if (!ff_is(b)) continue;
        ff_midpoint(b, &mx, &my, &mz);
        yf = fabs(my) / RD;
        rf = sqrt(mx * mx + my * my) / RD;
        fn = bond_fn[b];
        ft = bond_ft[b];
        ratio = (ft > 0.0) ? (fn / ft) : 0.0;
        alive = (bond_active[b] == BOND_ACTIVE);
        broken = (bond_active[b] == BOND_BROKEN);
        if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN &&
            alive && bond_sig_c && bond_A && bond_sig_c[b] > 0.0 &&
            bond_A[b] > 1.0e-30) {
            double A = bond_A[b];
            double sigma = fn / A;
            double mb_term = 0.0;
            if (bond_I && bond_Rb && bond_mb && bond_I[b] > 1.0e-30) {
                double beta = (bond_beta && bond_beta[b] > 0.0) ? bond_beta[b]
                                                               : 1.0;
                mb_term = beta * fabs(bond_mb[b]) * bond_Rb[b] / bond_I[b];
                sigma += mb_term;
            }
            ratio = sigma / bond_sig_c[b];
            if (fn > 0.0 && sigma > bond_sig_c[b]) s->n_will++;
            if (fn > 0.0 && ratio > 0.5) s->n_r50++;
            if (fn > 0.0 && ratio > 0.9) s->n_r90++;
        } else if (proto_bond_mech_law == BOND_MECH_SPRING_MC && alive &&
                   bond_A && bond_A[b] > 1.0e-30) {
            /* MC: bond_ft is stress [Pa]; compare sigma/tau to envelope. */
            const double deg2rad = M_PI / 180.0;
            double A = bond_A[b];
            double sigma_n = fn / A;
            double tau_b = fabs(bond_fs[b]) / A;
            double c = bond_c ? bond_c[b] : 0.0;
            double phi = bond_phi ? bond_phi[b] : 0.0;
            double tau_max = c - sigma_n * tan(phi * deg2rad);
            double r_t = (ft > 0.0 && sigma_n > 0.0) ? (sigma_n / ft) : 0.0;
            double r_s = (tau_max > 1.0e-30) ? (tau_b / tau_max) : 0.0;
            int will = 0;
            if (ft > 0.0 && sigma_n > ft) will = 1;
            if (tau_b > tau_max) will = 1;
            ratio = (r_t > r_s) ? r_t : r_s;
            if (will) s->n_will++;
            if (ratio > 0.5) s->n_r50++;
            if (ratio > 0.9) s->n_r90++;
        } else {
            if (alive && ft > 0.0 && fn > 0.5 * ft) s->n_r50++;
            if (alive && ft > 0.0 && fn > 0.9 * ft) s->n_r90++;
            if (alive && ft > 0.0 && fn > ft) s->n_will++;
        }
        if (alive) s->n_alive++;
        if (broken) s->n_broken++;
        if (alive && fn > 0.0) s->n_ten++;
        if (alive && fn < 0.0) s->n_comp++;
        if (alive && fn > s->max_fn) {
            s->max_fn = fn;
            s->max_ratio = ratio;
            s->max_yfrac = yf;
            s->max_rfrac = rf;
        }
        if (yf >= FF_POLAR_Y) {
            if (alive) s->polar_alive++;
            if (broken) s->polar_broken++;
            if (alive && fn > 0.0) s->polar_ten++;
            if (alive && ratio > 0.9) s->polar_r90++;
            if (alive && fn > s->polar_max_fn) {
                s->polar_max_fn = fn;
                s->polar_max_ratio = ratio;
            }
        } else if (yf < FF_CORE_Y) {
            if (alive) s->core_alive++;
            if (broken) s->core_broken++;
            if (alive && fn > 0.0) s->core_ten++;
            if (alive && ratio > 0.9) s->core_r90++;
            if (alive && fn > s->core_max_fn) {
                s->core_max_fn = fn;
                s->core_max_ratio = ratio;
            }
        } else {
            if (alive) s->band_alive++;
            if (alive && ratio > 0.9) s->band_r90++;
        }
    }
}

static void write_ff_snap(FILE *fp, int step, double t, const char *tag)
{
    int b;
    if (!fp) return;
    for (b = 0; b < bond_num; ++b) {
        double mx, my, mz, yf, rf, fn, ft, ratio;
        if (!ff_is(b)) continue;
        ff_midpoint(b, &mx, &my, &mz);
        yf = fabs(my) / RD;
        rf = sqrt(mx * mx + my * my) / RD;
        fn = bond_fn[b];
        ft = bond_ft[b];
        ratio = (ft > 0.0) ? (fn / ft) : 0.0;
        fprintf(fp,
                "%d,%.8e,%s,%d,%.8e,%.8e,%.8e,%.8e,%s,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e\n",
                step, t, tag, b, mx, my, rf, yf, ff_yregion(yf),
                fn, bond_fs[b], ft, ratio,
                (int)bond_active[b], bond_break_step[b], bond_break_force[b]);
    }
    fflush(fp);
}

#ifdef BR2_BPM_L3XBC_PUREDEM
/* first_break_pre field summary for DEM-only A/B fork. */
static void write_puredem_field_report(int step, double t)
{
    FILE *fp;
    int b, first_id = -1;
    double fx = 0, fy = 0;
    double s_polar = 0, s_mid = 0, s_core = 0, s_core_r = 0;
    double s_cm_u = 0, s_cm_l = 0, s_all_u = 0, s_all_l = 0;
    int n_polar = 0, n_mid = 0, n_core = 0, n_core_r = 0;
    int nt_polar = 0, nt_mid = 0, nt_core = 0, nt_core_r = 0;
    int n_cm_u = 0, n_cm_l = 0, nt_cm_u = 0, nt_cm_l = 0;
    const double CORE_R = 0.30;

    for (b = 0; b < bond_num; ++b) {
        double mx, my, mz, yf, rf, fn;
        const char *reg;
        int a, c, la_core, lc_core, la_mid, lc_mid;
        if (!ff_is(b) || bond_active[b] != BOND_ACTIVE) continue;
        ff_midpoint(b, &mx, &my, &mz);
        yf = fabs(my) / RD;
        rf = sqrt(mx * mx + my * my) / RD;
        fn = bond_fn[b];
        reg = ff_yregion(yf);
        if (fn > 0.0) {
            if (strcmp(reg, "polar") == 0) { s_polar += fn; nt_polar++; }
            else if (strcmp(reg, "core") == 0) { s_core += fn; nt_core++; }
            else { s_mid += fn; nt_mid++; }
            if (rf < CORE_R) { s_core_r += fn; nt_core_r++; }
            if (my >= 0.0) s_all_u += fn; else s_all_l += fn;
        }
        if (strcmp(reg, "polar") == 0) n_polar++;
        else if (strcmp(reg, "core") == 0) n_core++;
        else n_mid++;
        if (rf < CORE_R) n_core_r++;

        a = bond_sphereA[b];
        c = bond_sphereB[b];
        {
            double ra = sqrt(sphere_x[a]*sphere_x[a]+sphere_y[a]*sphere_y[a])/RD;
            double rc = sqrt(sphere_x[c]*sphere_x[c]+sphere_y[c]*sphere_y[c])/RD;
            double ya = fabs(sphere_y[a])/RD, yc = fabs(sphere_y[c])/RD;
            la_core = (ra < CORE_R);
            lc_core = (rc < CORE_R);
            la_mid = (!la_core && ya < FF_POLAR_Y);
            lc_mid = (!lc_core && yc < FF_POLAR_Y);
            if ((la_core && lc_mid) || (lc_core && la_mid)) {
                if (my >= 0.0) {
                    n_cm_u++;
                    if (fn > 0.0) { s_cm_u += fn; nt_cm_u++; }
                } else {
                    n_cm_l++;
                    if (fn > 0.0) { s_cm_l += fn; nt_cm_l++; }
                }
            }
        }
        if (bond_ft[b] > 0.0 && bond_fn[b] > bond_ft[b] && first_id < 0) {
            first_id = b;
            fx = mx / RD;
            fy = my / RD;
        }
    }
    if (proto_bond_mech_law == BOND_MECH_SPRING_MC) {
        double best_util = -1.0;
        const double deg2rad = M_PI / 180.0;
        first_id = -1;
        for (b = 0; b < bond_num; ++b) {
            double mx, my, mz, A, sigma_n, tau_b, tau_max, c, phi, ft, util;
            int will = 0;
            if (!ff_is(b) || bond_active[b] != BOND_ACTIVE) continue;
            if (!bond_A || bond_A[b] <= 1.0e-30) continue;
            A = bond_A[b];
            ft = bond_ft[b];
            c = bond_c ? bond_c[b] : 0.0;
            phi = bond_phi ? bond_phi[b] : 0.0;
            sigma_n = bond_fn[b] / A;
            tau_b = fabs(bond_fs[b]) / A;
            tau_max = c - sigma_n * tan(phi * deg2rad);
            if (ft > 0.0 && sigma_n > ft) will = 1;
            if (tau_b > tau_max) will = 1;
            if (!will) continue;
            {
                double r_t = (ft > 0.0) ? (sigma_n / ft) : 0.0;
                double r_s = (tau_max > 1.0e-30) ? (tau_b / tau_max) : 0.0;
                util = (r_t > r_s) ? r_t : r_s;
            }
            if (util <= best_util) continue;
            best_util = util;
            first_id = b;
            ff_midpoint(b, &mx, &my, &mz);
            fx = mx / RD;
            fy = my / RD;
        }
    }
    if (proto_bond_mech_law == BOND_MECH_PARALLEL_MIN) {
        double best_util = -1.0;
        first_id = -1;
        for (b = 0; b < bond_num; ++b) {
            double mx, my, mz, A, sigma, mb_term, util;
            if (!ff_is(b) || bond_active[b] != BOND_ACTIVE) continue;
            if (!bond_sig_c || !bond_A || bond_sig_c[b] <= 0.0 ||
                bond_A[b] <= 1.0e-30)
                continue;
            A = bond_A[b];
            sigma = bond_fn[b] / A;
            mb_term = 0.0;
            if (bond_I && bond_Rb && bond_mb && bond_I[b] > 1.0e-30) {
                double beta = (bond_beta && bond_beta[b] > 0.0) ? bond_beta[b]
                                                               : 1.0;
                mb_term = beta * fabs(bond_mb[b]) * bond_Rb[b] / bond_I[b];
                sigma += mb_term;
            }
            if (bond_fn[b] <= 0.0) continue;
            util = sigma / bond_sig_c[b];
            if (util <= best_util) continue;
            best_util = util;
            first_id = b;
            ff_midpoint(b, &mx, &my, &mz);
            fx = mx / RD;
            fy = my / RD;
        }
    }
    if (first_id < 0) {
        double best = -1.0;
        for (b = 0; b < bond_num; ++b) {
            double mx, my, mz;
            if (!ff_is(b) || bond_active[b] != BOND_ACTIVE) continue;
            if (bond_fn[b] <= best) continue;
            best = bond_fn[b];
            ff_midpoint(b, &mx, &my, &mz);
            first_id = b;
            fx = mx / RD;
            fy = my / RD;
        }
    }

    fp = br2_fopen("/report/puredem_field.csv", "w");
    if (!fp) return;
    fprintf(fp, "key,value\n");
    fprintf(fp, "step,%d\n", step);
    fprintf(fp, "time,%.8e\n", t);
    fprintf(fp, "first_break_id,%d\n", first_id);
    fprintf(fp, "first_break_x_over_Rd,%.8e\n", fx);
    fprintf(fp, "first_break_y_over_Rd,%.8e\n", fy);
    fprintf(fp, "SigmaFn_plus_upper,%.8e\n", s_all_u);
    fprintf(fp, "SigmaFn_plus_lower,%.8e\n", s_all_l);
    fprintf(fp, "SigmaFn_plus_polar,%.8e\n", s_polar);
    fprintf(fp, "SigmaFn_plus_mid,%.8e\n", s_mid);
    fprintf(fp, "SigmaFn_plus_core_y,%.8e\n", s_core);
    fprintf(fp, "SigmaFn_plus_core_r,%.8e\n", s_core_r);
    fprintf(fp, "Nbond_polar,%d\n", n_polar);
    fprintf(fp, "Nbond_mid,%d\n", n_mid);
    fprintf(fp, "Nbond_core_y,%d\n", n_core);
    fprintf(fp, "Nbond_core_r,%d\n", n_core_r);
    fprintf(fp, "Nten_polar,%d\n", nt_polar);
    fprintf(fp, "Nten_mid,%d\n", nt_mid);
    fprintf(fp, "Nten_core_y,%d\n", nt_core);
    fprintf(fp, "Nten_core_r,%d\n", nt_core_r);
    fprintf(fp, "CORE_MID_Nbond_upper,%d\n", n_cm_u);
    fprintf(fp, "CORE_MID_Nbond_lower,%d\n", n_cm_l);
    fprintf(fp, "CORE_MID_Nten_upper,%d\n", nt_cm_u);
    fprintf(fp, "CORE_MID_Nten_lower,%d\n", nt_cm_l);
    fprintf(fp, "CORE_MID_SigmaFn_plus_upper,%.8e\n", s_cm_u);
    fprintf(fp, "CORE_MID_SigmaFn_plus_lower,%.8e\n", s_cm_l);
    if (first_id >= 0 && proto_bond_mech_law == BOND_MECH_PARALLEL_MIN &&
        bond_A && bond_sig_c && bond_A[first_id] > 1.0e-30) {
        double A = bond_A[first_id];
        double fn = bond_fn[first_id];
        double fn_a = fn / A;
        double mb = (bond_mb) ? bond_mb[first_id] : 0.0;
        double mb_term = 0.0;
        double sigma, util;
        if (bond_I && bond_Rb && bond_I[first_id] > 1.0e-30) {
            double beta = (bond_beta && bond_beta[first_id] > 0.0)
                              ? bond_beta[first_id]
                              : 1.0;
            mb_term = beta * fabs(mb) * bond_Rb[first_id] / bond_I[first_id];
        }
        sigma = fn_a + mb_term;
        util = (bond_sig_c[first_id] > 0.0) ? (sigma / bond_sig_c[first_id])
                                            : 0.0;
        fprintf(fp, "pb_first_bond,%d\n", first_id);
        fprintf(fp, "pb_Fn,%.8e\n", fn);
        fprintf(fp, "pb_Fn_over_A,%.8e\n", fn_a);
        fprintf(fp, "pb_Mb,%.8e\n", mb);
        fprintf(fp, "pb_Mb_term,%.8e\n", mb_term);
        fprintf(fp, "pb_sigma,%.8e\n", sigma);
        fprintf(fp, "pb_sig_c,%.8e\n", bond_sig_c[first_id]);
        fprintf(fp, "pb_util,%.8e\n", util);
        fprintf(fp, "pb_Mb_frac,%.8e\n",
                (sigma > 1.0e-30) ? (mb_term / sigma) : 0.0);
    }
    if (first_id >= 0 && proto_bond_mech_law == BOND_MECH_SPRING_MC &&
        bond_A && bond_A[first_id] > 1.0e-30) {
        const double deg2rad = M_PI / 180.0;
        double A = bond_A[first_id];
        double fn = bond_fn[first_id];
        double fs = bond_fs[first_id];
        double sigma_n = fn / A;
        double tau_b = fabs(fs) / A;
        double c = bond_c ? bond_c[first_id] : 0.0;
        double phi = bond_phi ? bond_phi[first_id] : 0.0;
        double ft = bond_ft[first_id];
        double tau_max = c - sigma_n * tan(phi * deg2rad);
        int mode = bond_break_mode ? bond_break_mode[first_id] : 0;
        fprintf(fp, "mc_first_bond,%d\n", first_id);
        fprintf(fp, "mc_sigma_n,%.8e\n", sigma_n);
        fprintf(fp, "mc_tau,%.8e\n", tau_b);
        fprintf(fp, "mc_tau_max,%.8e\n", tau_max);
        fprintf(fp, "mc_ft,%.8e\n", ft);
        fprintf(fp, "mc_c,%.8e\n", c);
        fprintf(fp, "mc_phi_deg,%.8e\n", phi);
        fprintf(fp, "mc_break_mode,%d\n", mode);
        fprintf(fp, "law,MC_exploratory\n");
        fprintf(fp,
                "note,Exploratory MC-Bond Brazilian — uncalibrated strength "
                "parameters\n");
    }
    fclose(fp);
    printf("[L3XBC_PUREDEM] field report @ step=%d first~%d "
           "(x/Rd,y/Rd)=(%.3f,%.3f) SigmaFn+ U/L=%.3e/%.3e "
           "CORE-MID ten SigmaFn+ U/L=%.3e/%.3e\n",
           step, first_id, fx, fy, s_all_u, s_all_l, s_cm_u, s_cm_l);
}
#endif

#ifdef BR2_L2MECH_LOAD
/* Diagnostic-only center chain for Layer-2 mechanism experiments.
 * Does not gate bond break. sigma_t_* = sum(Fn+)/sum(A) over active FF bonds. */
static void write_l2mech_center_row(FILE *fp, int step, double t,
                                    double u_plate, double P,
                                    double KE, double IE, int n_broken)
{
    double sum_fn_c = 0.0, sum_A_c = 0.0, sum_fn_p = 0.0, sum_A_p = 0.0;
    double fn_core_max = 0.0, fn_polar_max = 0.0;
    double sig_c = 0.0, sig_p = 0.0, ratio = 0.0;
    int b;
    const double CORE_R = 0.30;
    if (!fp) return;
    for (b = 0; b < bond_num; ++b) {
        double mx, my, mz, rf, yf, fn, A;
        if (!ff_is(b) || bond_active[b] != BOND_ACTIVE) continue;
        ff_midpoint(b, &mx, &my, &mz);
        rf = sqrt(mx * mx + my * my) / RD;
        yf = fabs(my) / RD;
        fn = bond_fn[b];
        A = (bond_A && bond_A[b] > 1.0e-30) ? bond_A[b]
            : (M_PI * SPACING * SPACING * 0.25);
        if (rf < CORE_R) {
            if (fn > fn_core_max) fn_core_max = fn;
            if (fn > 0.0) {
                sum_fn_c += fn;
                sum_A_c += A;
            }
        }
        if (yf >= FF_POLAR_Y) {
            if (fn > fn_polar_max) fn_polar_max = fn;
            if (fn > 0.0) {
                sum_fn_p += fn;
                sum_A_p += A;
            }
        }
    }
    if (sum_A_c > 1.0e-30) sig_c = sum_fn_c / sum_A_c;
    if (sum_A_p > 1.0e-30) sig_p = sum_fn_p / sum_A_p;
    if (fabs(sig_p) > 1.0e-30) ratio = sig_c / sig_p;
    fprintf(fp,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
            step, t, u_plate, P, sig_c, ratio, fn_core_max, fn_polar_max,
            KE, IE, (IE > 1.0e-30) ? (KE / IE) : 0.0, n_broken);
    fflush(fp);
}
#endif

static void write_ff_summary_row(FILE *fp, int step, double t,
                                 const FfOverloadStat *s,
                                 const PlateContact *ptop,
                                 const PlateContact *pbot)
{
    if (!fp || !s) return;
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,"
            "%d,%d,%d,%d,%.8e,%.8e,%d,%d,%d,%d,%.8e,%.8e,%d,%d,"
            "%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e\n",
            step, t, s->n_alive, s->n_broken, s->n_will,
            s->n_ten, s->n_comp, s->n_r50, s->n_r90,
            s->max_fn, s->max_ratio, s->max_yfrac, s->max_rfrac,
            s->polar_alive, s->polar_broken, s->polar_ten, s->polar_r90,
            s->polar_max_fn, s->polar_max_ratio,
            s->core_alive, s->core_broken, s->core_ten, s->core_r90,
            s->core_max_fn, s->core_max_ratio,
            s->band_alive, s->band_r90,
            ptop->contacts_fem, ptop->contacts_dem,
            pbot->contacts_fem, pbot->contacts_dem,
            ptop->reaction_fem, ptop->reaction_dem,
            pbot->reaction_fem, pbot->reaction_dem);
    fflush(fp);
}

static void log_ff_breaks_at_time(FILE *fp, int step, double t)
{
    int b;
    if (!fp) return;
    for (b = 0; b < bond_num; ++b) {
        double mx, my, mz, yf, rf, fnb, ft, ratio;
        if (!ff_is(b)) continue;
        if (bond_break_step[b] != step) continue;
        ff_midpoint(b, &mx, &my, &mz);
        yf = fabs(my) / RD;
        rf = sqrt(mx * mx + my * my) / RD;
        fnb = bond_break_force[b];
        ft = bond_ft[b];
        ratio = (ft > 0.0) ? (fnb / ft) : 0.0;
        fprintf(fp, "%d,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%s,%.8e,%.8e,%.8e\n",
                step, t, b, mx, my, rf, yf, ff_yregion(yf), fnb, ft, ratio);
    }
    fflush(fp);
}

static int count_broken_total(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

/* Log bonds that broke at this step. Returns number of new event rows. */
static int log_new_breaks(FILE *ev, int step, double t)
{
    int b, n = 0;
    if (!ev) return 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_break_step[b] != step) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        fprintf(ev, "%d,%.8e,%d,%d\n",
                step, t, b, bond_type_code(a, c));
        n++;
    }
    if (n > 0) fflush(ev);
    return n;
}

/* --- Phase 3 Layer3 observations (observe only; no numeric gates) --- */

static int uf_find(int *p, int x)
{
    while (p[x] != x) { p[x] = p[p[x]]; x = p[x]; }
    return x;
}

static void uf_union(int *p, int *sz, int a, int b)
{
    a = uf_find(p, a); b = uf_find(p, b);
    if (a == b) return;
    if (sz[a] < sz[b]) { int t = a; a = b; b = t; }
    p[b] = a;
    sz[a] += sz[b];
}

static int largest_broken_cluster(void)
{
    int *parent = NULL, *sz = NULL, *touch = NULL;
    int s, b, maxsz = 0;
    if (sphere_num <= 0) return 0;
    parent = (int *)malloc((size_t)sphere_num * sizeof(int));
    sz = (int *)malloc((size_t)sphere_num * sizeof(int));
    touch = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!parent || !sz || !touch) {
        free(parent); free(sz); free(touch);
        return 0;
    }
    for (s = 0; s < sphere_num; ++s) { parent[s] = s; sz[s] = 1; }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        touch[a] = touch[c] = 1;
        uf_union(parent, sz, a, c);
    }
    for (s = 0; s < sphere_num; ++s) {
        int r;
        if (!touch[s]) continue;
        r = uf_find(parent, s);
        if (sz[r] > maxsz) maxsz = sz[r];
    }
    free(parent); free(sz); free(touch);
    return maxsz;
}

static void observe_first_break(int *bid, int *bstep, double *bt,
                                double *mx, double *my, double *mz, int *btype)
{
    int b, best = -1, best_step = 0x7fffffff;
    *bid = -1; *bstep = -1; *bt = -1.0;
    *mx = *my = *mz = 0.0; *btype = -1;
    for (b = 0; b < bond_num; ++b) {
        int st;
        if (bond_active[b] != BOND_BROKEN) continue;
        st = bond_break_step[b];
        if (st < 0) continue;
        if (st < best_step) { best_step = st; best = b; }
    }
    if (best < 0) return;
    {
        int a = bond_sphereA[best], c = bond_sphereB[best];
        *bid = best;
        *bstep = best_step;
        *bt = (double)best_step * proto_dt;
        *mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        *my = 0.5 * (sphere_y[a] + sphere_y[c]);
        *mz = 0.5 * (sphere_z[a] + sphere_z[c]);
        *btype = bond_type_code(a, c);
    }
}

#ifdef BR2_BPM_N0
static int bpm_n0_write_gates(int first_step,
                              int first_dem_step, int first_dem_both_step,
                              int n_top_dem, int n_bot_dem,
                              int first_ff_pre_step, int fb_n_will,
                              double fb_polar_ratio, double fb_core_ratio,
                              int ff_all_broken_step, int contact_lost_step,
                              double max_core_ratio)
{
    int b, n_first = 0, n_g0 = 0, n_a1 = 0;
    int p1, p2, p3, p4, p5, p6, all_ok;
    double fold0 = -1.0, rfrac0 = -1.0, yfrac0 = -1.0;
    FILE *fp;

    p1 = (g_bpm_overlap_pairs == 0) ? 1 : 0;
    p2 = (first_dem_both_step >= 0 && n_top_dem > 1 && n_bot_dem > 1) ? 1 : 0;
    p3 = 0;
    if (first_ff_pre_step >= 0 && fb_core_ratio > 0.0 &&
        !(fb_polar_ratio >= 0.99 && fb_core_ratio < 0.05))
        p3 = 1;
    p4 = (first_ff_pre_step >= 0 && fb_n_will >= 3) ? 1 : 0;

    if (first_step >= 0) {
        for (b = 0; b < bond_num; ++b) {
            double mx, my, dx, dy, fold, rfrac, yfrac;
            int a, c;
            if (!ff_is(b)) continue;
            if (bond_active[b] != BOND_BROKEN) continue;
            if (bond_break_step[b] != first_step) continue;
            a = bond_sphereA[b];
            c = bond_sphereB[b];
            mx = 0.5 * (sphere_x[a] + sphere_x[c]);
            my = 0.5 * (sphere_y[a] + sphere_y[c]);
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            fold = atan2(fabs(dy), fabs(dx)) * 180.0 / M_PI;
            if (fold < 0.0) fold = 0.0;
            if (fold > 90.0) fold = 90.0;
            rfrac = sqrt(mx * mx + my * my) / RD;
            yfrac = fabs(my) / RD;
            n_first++;
            if (fold >= 30.0 && fold < 60.0 && rfrac >= 0.85) n_g0++;
            if (fold < 15.0 && yfrac >= 0.80) n_a1++;
            if (n_first == 1) {
                fold0 = fold;
                rfrac0 = rfrac;
                yfrac0 = yfrac;
            }
        }
    }
    p5 = 1;
    if (n_first <= 0) p5 = 0;
    else if (n_g0 == n_first) p5 = 0;
    else if (n_a1 == n_first) p5 = 0;

    p6 = 1;
    if (max_core_ratio <= 1.0e-12 && ff_all_broken_step >= 0) p6 = 0;
    if (contact_lost_step >= 0) p6 = 0;

    all_ok = (p1 && p2 && p3 && p4 && p5 && p6) ? 1 : 0;

    fp = br2_fopen("/report/gates_p.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,value,criterion\n");
        fprintf(fp, "P1,%s,overlap=%d min_lambda=%.6f,overlap=0\n",
                p1 ? "PASS" : "FAIL", g_bpm_overlap_pairs, g_bpm_min_lambda);
        fprintf(fp, "P2,%s,top_dem=%d bot_dem=%d both_step=%d,"
                "each_side>1 after first DEM both\n",
                p2 ? "PASS" : "FAIL", n_top_dem, n_bot_dem,
                first_dem_both_step);
        fprintf(fp, "P3,%s,pre_step=%d polar_fn/ft=%.4f core_fn/ft=%.4f,"
                "core>0 and not polar~1/core~0\n",
                p3 ? "PASS" : "FAIL", first_ff_pre_step,
                fb_polar_ratio, fb_core_ratio);
        fprintf(fp, "P4,%s,n_will=%d,n_will>=3 at first n_will>0\n",
                p4 ? "PASS" : "FAIL", fb_n_will);
        fprintf(fp, "P5,%s,n_first=%d n_g0=%d n_a1=%d fold=%.2f r/Rd=%.3f y/Rd=%.3f,"
                "not G0-45deg and not A1-polar-horizontal\n",
                p5 ? "PASS" : "FAIL", n_first, n_g0, n_a1, fold0, rfrac0, yfrac0);
        fprintf(fp, "P6,%s,max_core_ratio=%.4f ff_all_broken=%d contact_lost=%d,"
                "contact kept; core never loaded then wipe = FAIL\n",
                p6 ? "PASS" : "FAIL", max_core_ratio,
                ff_all_broken_step, contact_lost_step);
        fprintf(fp, "P_all,%s,,,,\n", all_ok ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[BR2_BPM_N0] P1=%s overlap=%d first_dem=%d both=%d "
           "top_dem=%d bot_dem=%d\n",
           p1 ? "PASS" : "FAIL", g_bpm_overlap_pairs,
           first_dem_step, first_dem_both_step, n_top_dem, n_bot_dem);
    printf("[BR2_BPM_N0] P2=%s P3=%s (polar=%.4f core=%.4f) "
           "P4=%s n_will=%d\n",
           p2 ? "PASS" : "FAIL", p3 ? "PASS" : "FAIL",
           fb_polar_ratio, fb_core_ratio,
           p4 ? "PASS" : "FAIL", fb_n_will);
    printf("[BR2_BPM_N0] P5=%s n_first=%d n_g0=%d n_a1=%d "
           "fold=%.1f r/Rd=%.3f y/Rd=%.3f\n",
           p5 ? "PASS" : "FAIL", n_first, n_g0, n_a1, fold0, rfrac0, yfrac0);
    printf("[BR2_BPM_N0] P6=%s max_core=%.4f ff_all=%d contact_lost=%d\n",
           p6 ? "PASS" : "FAIL", max_core_ratio,
           ff_all_broken_step, contact_lost_step);
    printf("[BR2_BPM_N0] P_all=%s\n", all_ok ? "PASS" : "FAIL");
    return all_ok ? 0 : 1;
}
#endif

#ifdef BR2_BPM_L3A
#define BPM_L3_TAG "BR2_BPM_L3A"
#elif defined(BR2_BPM_L1NET_V)
#define BPM_L3_TAG "BR2_BPM_L1NET_V"
#elif defined(BR2_BPM_L1NET_Q2)
#define BPM_L3_TAG "BR2_BPM_L1NET_Q2"
#elif defined(BR2_BPM_L1NET_Q1)
#define BPM_L3_TAG "BR2_BPM_L1NET_Q1"
#elif defined(BR2_BPM_L1NET_C2)
#define BPM_L3_TAG "BR2_BPM_L1NET_C2"
#elif defined(BR2_BPM_L1NET_C)
#define BPM_L3_TAG "BR2_BPM_L1NET_C"
#elif defined(BR2_BPM_L1NET_S1)
#define BPM_L3_TAG "BR2_BPM_L1NET_S1"
#elif defined(BR2_BPM_L1NET_S2)
#define BPM_L3_TAG "BR2_BPM_L1NET_S2"
#elif defined(BR2_BPM_L1NET_S3)
#define BPM_L3_TAG "BR2_BPM_L1NET_S3"
#elif defined(BR2_BPM_L1NET_S4)
#define BPM_L3_TAG "BR2_BPM_L1NET_S4"
#elif defined(BR2_BPM_L3XBC_PUREDEM)
#define BPM_L3_TAG "BR2_BPM_L3XBC_PUREDEM"
#elif defined(BR2_BPM_L3XBC)
#define BPM_L3_TAG "BR2_BPM_L3XBC"
#elif defined(BR2_BPM_L3XBH)
#define BPM_L3_TAG "BR2_BPM_L3XBH"
#elif defined(BR2_BPM_L3MAP)
#define BPM_L3_TAG "BR2_BPM_L3MAP"
#elif defined(BR2_BPM_L3PCG)
#define BPM_L3_TAG "BR2_BPM_L3PCG"
#elif defined(BR2_BPM_L3PCF)
#define BPM_L3_TAG "BR2_BPM_L3PCF"
#elif defined(BR2_BPM_L3KST)
#define BPM_L3_TAG "BR2_BPM_L3KST"
#elif defined(BR2_BPM_L3PSM)
#define BPM_L3_TAG "BR2_BPM_L3PSM"
#elif defined(BR2_BPM_L3CSE)
#define BPM_L3_TAG "BR2_BPM_L3CSE"
#elif defined(BR2_BPM_L3PFB)
#define BPM_L3_TAG "BR2_BPM_L3PFB"
#elif defined(BR2_BPM_L3PFD)
#define BPM_L3_TAG "BR2_BPM_L3PFD"
#elif defined(BR2_BPM_L3PFE)
#define BPM_L3_TAG "BR2_BPM_L3PFE"
#elif defined(BR2_BPM_L3PPM)
#define BPM_L3_TAG "BR2_BPM_L3PPM"
#elif defined(BR2_BPM_L3PPE)
#define BPM_L3_TAG "BR2_BPM_L3PPE"
#elif defined(BR2_BPM_L3PPD)
#define BPM_L3_TAG "BR2_BPM_L3PPD"
#elif defined(BR2_BPM_L3PP)
#define BPM_L3_TAG "BR2_BPM_L3PP"
#elif defined(BR2_BPM_L3SYM)
#define BPM_L3_TAG "BR2_BPM_L3SYM"
#elif defined(BR2_BPM_L3FTS)
#define BPM_L3_TAG "BR2_BPM_L3FTS"
#elif defined(BR2_BPM_L3FT)
#define BPM_L3_TAG "BR2_BPM_L3FT"
#elif defined(BR2_BPM_L3ARC_D)
#define BPM_L3_TAG "BR2_BPM_L3ARC_D"
#elif defined(BR2_BPM_L3ARC)
#define BPM_L3_TAG "BR2_BPM_L3ARC"
#endif
#ifdef BR2_BPM_L3
static int bpm_l3a_write_gates(int first_dem_step, int first_dem_both_step,
                               int n_top_dem, int n_bot_dem,
                               int first_ff_pre_step, int fb_n_will,
                               double fb_polar_ratio, double fb_core_ratio,
                               int contact_lost_step, double max_core_ratio)
{
    int l3c, l3r, all_ok;
    FILE *fp;

    l3c = (first_dem_both_step >= 0 && n_top_dem > 1 && n_bot_dem > 1) ? 1 : 0;
    l3r = 0;
    if (first_ff_pre_step >= 0 && fb_core_ratio > 0.0 &&
        !(fb_polar_ratio >= 0.99 && fb_core_ratio < 0.05))
        l3r = 1;
    all_ok = (l3c && l3r) ? 1 : 0;

    fp = br2_fopen("/report/gates_l3.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,value,criterion\n");
        fprintf(fp, "L3-C,%s,top_dem=%d bot_dem=%d both_step=%d,"
                "each_side>1 after first DEM both\n",
                l3c ? "PASS" : "FAIL", n_top_dem, n_bot_dem,
                first_dem_both_step);
        fprintf(fp, "L3-R,%s,pre_step=%d n_will=%d polar_fn/ft=%.4f core_fn/ft=%.4f,"
                "core>0 and not polar~1/core~0\n",
                l3r ? "PASS" : "FAIL", first_ff_pre_step, fb_n_will,
                fb_polar_ratio, fb_core_ratio);
        fprintf(fp, "contact_lost,INFO,step=%d first_dem=%d max_core_ratio=%.4f,"
                "record only not a gate\n",
                contact_lost_step, first_dem_step, max_core_ratio);
#ifdef BR2_BPM_L3FT
        fprintf(fp, "L3_all,%s,alpha_deg=%d,DEM-only arc Ft=5e3 kn frozen\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PFB)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,PF stretch 0.005 plus iso\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PFD)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,L3PP frozen; PF debond count-only\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PFE)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,L3PP frozen; PF energy ledger\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PPM)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,PF extra PP overlap_rel>gap_tol\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PPE)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,PF allow PP overlap; FF skip frozen\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PPD)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,L3PP frozen; PP ledger 16250-18650\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3PP)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,after-break PP kn=E*SPACING Ft=500 frozen\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3ARC_D)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,DEM-only arc r=Rd |x|<=BAND_HALF FEM skip\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3ARC)
        fprintf(fp, "L3_all,%s,alpha_deg=%d,circular indentor r=Rd vs flat plate\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#else
        fprintf(fp, "L3_all,%s,alpha_deg=%d,flat plate y=pm Rd alpha\n",
                all_ok ? "PASS" : "FAIL", BR2_P2_ALPHA_DEG);
#endif
        fclose(fp);
    }

#ifdef BR2_BPM_L3FT
    printf("[%s] alpha=%d geom=arc r=Rd DEM-only Ft=5e3\n",
           BPM_L3_TAG, BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_DEMARC)
    printf("[%s] alpha=%d geom=arc r=Rd DEM-only |x|<=BAND_HALF\n",
           BPM_L3_TAG, BR2_P2_ALPHA_DEG);
#elif defined(BR2_BPM_L3ARC)
    printf("[%s] alpha=%d geom=arc r=Rd\n", BPM_L3_TAG, BR2_P2_ALPHA_DEG);
#else
    printf("[%s] alpha=%d geom=flat y=pm Rd\n", BPM_L3_TAG, BR2_P2_ALPHA_DEG);
#endif
    printf("[%s] L3-C=%s top_dem=%d bot_dem=%d both_step=%d "
           "first_dem=%d\n",
           BPM_L3_TAG, l3c ? "PASS" : "FAIL", n_top_dem, n_bot_dem,
           first_dem_both_step, first_dem_step);
    printf("[%s] L3-R=%s n_will=%d polar=%.4f core=%.4f\n",
           BPM_L3_TAG, l3r ? "PASS" : "FAIL", fb_n_will,
           fb_polar_ratio, fb_core_ratio);
    printf("[%s] contact_lost=%d (record only)\n",
           BPM_L3_TAG, contact_lost_step);
    printf("[%s] L3_all=%s\n", BPM_L3_TAG, all_ok ? "PASS" : "FAIL");
    return all_ok ? 0 : 1;
}
#endif

/* Observed propagation hint: unit vector first-break mid → centroid of broken mids. */
static void observe_prop_dir(double fx, double fy, double fz,
                             double *dx, double *dy, double *dz)
{
    int b, n = 0;
    double cx = 0.0, cy = 0.0, cz = 0.0, L;
    *dx = *dy = *dz = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        cx += 0.5 * (sphere_x[a] + sphere_x[c]);
        cy += 0.5 * (sphere_y[a] + sphere_y[c]);
        cz += 0.5 * (sphere_z[a] + sphere_z[c]);
        n++;
    }
    if (n < 2) return;
    cx /= (double)n; cy /= (double)n; cz /= (double)n;
    *dx = cx - fx; *dy = cy - fy; *dz = cz - fz;
    L = sqrt((*dx)*(*dx) + (*dy)*(*dy) + (*dz)*(*dz));
    if (L < 1.0e-30) { *dx = *dy = *dz = 0.0; return; }
    *dx /= L; *dy /= L; *dz /= L;
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static void zero_all_velocities(void)
{
    int i, s;
    for (i = 0; i < node_num; ++i)
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_vx[s] = sphere_vy[s] = sphere_vz[s] = 0.0;
    }
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] +
               sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i])) return 1;
    return 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

#ifdef BR2_G0_LOAD_B1
static int b1_in_plate_x(const PlateContact *p, double x)
{
    return (x >= p->x_lo - 1.0e-12 && x <= p->x_hi + 1.0e-12);
}

static void b1_collect_share(const PlateContact *ptop, const PlateContact *pbot)
{
    int i;
    g_b1_n_top = 0;
    g_b1_n_bot = 0;
    for (i = 0; i < sphere_num; ++i) {
        double gap;
        if (sphere_motion_mode[i] != MOTION_FREE)
            continue;
        if (b1_in_plate_x(ptop, sphere_x[i])) {
            gap = ptop->face_y0 - (sphere_y[i] + sphere_radius[i]);
            if (gap <= B1_SHARE_H + 1.0e-12 && g_b1_n_top < B1_SHARE_CAP)
                g_b1_top_id[g_b1_n_top++] = i;
        }
        if (b1_in_plate_x(pbot, sphere_x[i])) {
            gap = (sphere_y[i] - sphere_radius[i]) - pbot->face_y0;
            if (gap <= B1_SHARE_H + 1.0e-12 && g_b1_n_bot < B1_SHARE_CAP)
                g_b1_bot_id[g_b1_n_bot++] = i;
        }
    }
    printf("[B-1] SHARE_H=%.8e (R) frozen outer-row n_top=%d n_bot=%d\n",
           B1_SHARE_H, g_b1_n_top, g_b1_n_bot);
    for (i = 0; i < g_b1_n_top; ++i) {
        int s = g_b1_top_id[i];
        printf("[B-1] top[%d] id=%d x=%.8e y=%.8e y+R=%.8e gap0=%.8e\n",
               i, s, sphere_x[s], sphere_y[s],
               sphere_y[s] + sphere_radius[s],
               ptop->face_y0 - (sphere_y[s] + sphere_radius[s]));
    }
    for (i = 0; i < g_b1_n_bot; ++i) {
        int s = g_b1_bot_id[i];
        printf("[B-1] bot[%d] id=%d x=%.8e y=%.8e y-R=%.8e gap0=%.8e\n",
               i, s, sphere_x[s], sphere_y[s],
               sphere_y[s] - sphere_radius[s],
               (sphere_y[s] - sphere_radius[s]) - pbot->face_y0);
    }
}

static void b1_undo_geom_dem(PlateContact *p)
{
    int i;
    double face_y = plate_contact_face_y(p);
    for (i = 0; i < sphere_num; ++i) {
        double x, y, R, pen, F;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
        if (x < p->x_lo || x > p->x_hi) continue;
        if (p->normal_sign < 0) {
            pen = (y + R) - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - (y - R);
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }
        sphere_fy[i] -= F;
    }
}

static void b1_share_dem(PlateContact *p, const int *ids, int n_share)
{
    double P, Fi;
    int k;
    if (!p || n_share <= 0) return;
    P = p->reaction_dem;
    b1_undo_geom_dem(p);
    if (P <= 1.0e-18) {
        p->contacts_dem = 0;
        return;
    }
    Fi = P / (double)n_share;
    for (k = 0; k < n_share; ++k) {
        int s = ids[k];
        if (s < 0 || s >= sphere_num) continue;
        if (p->normal_sign < 0)
            sphere_fy[s] -= Fi;
        else
            sphere_fy[s] += Fi;
    }
    p->contacts_dem = n_share;
}
#endif

static void plates_apply_fem(void)
{
#ifdef BR2_BPM_DEMARC
    if (g_top) {
        g_top->contacts_fem = 0;
        g_top->reaction_fem = 0.0;
        g_top->max_pen_fem = 0.0;
    }
    if (g_bot) {
        g_bot->contacts_fem = 0;
        g_bot->reaction_fem = 0.0;
        g_bot->max_pen_fem = 0.0;
    }
    return;
#endif
    plate_contact_apply_to_fem(g_top, g_top_pairs);
    plate_contact_apply_to_fem(g_bot, g_bot_pairs);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, g_top_pairs);
    plate_contact_apply_to_dem(g_bot, g_bot_pairs);
#ifdef BR2_G0_LOAD_B1
    b1_share_dem(g_top, g_b1_top_id, g_b1_n_top);
    b1_share_dem(g_bot, g_b1_bot_id, g_b1_n_bot);
#endif
}

static void measure_gap_u(double *gap_max, double *gap_mean, int *n_pf)
{
    int b, n = 0;
    double sum = 0.0, mx = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int ip, ifr;
        double uax, uay, uaz, ubx, uby, ubz, dux, duy, duz, g;
        if (!((ma == MOTION_PROXY && mb == MOTION_FREE) ||
              (ma == MOTION_FREE && mb == MOTION_PROXY))) continue;
        ip = (ma == MOTION_PROXY) ? a : c;
        ifr = (ma == MOTION_FREE) ? a : c;
        uax = sphere_x[ip] - s_x0[ip];
        uay = sphere_y[ip] - s_y0[ip];
        uaz = sphere_z[ip] - s_z0[ip];
        ubx = sphere_x[ifr] - s_x0[ifr];
        uby = sphere_y[ifr] - s_y0[ifr];
        ubz = sphere_z[ifr] - s_z0[ifr];
        dux = uax - ubx; duy = uay - uby; duz = uaz - ubz;
        g = sqrt(dux*dux + duy*duy + duz*duz);
        if (g > mx) mx = g;
        sum += g;
        n++;
    }
    *n_pf = n;
    *gap_max = mx;
    *gap_mean = n ? sum / (double)n : 0.0;
}

/* Appendix A metrics */
static void measure_tx(double *pf_f, double *ff_f, int *n_pf_active)
{
    int b;
    *pf_f = *ff_f = 0.0;
    *n_pf_active = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double afn;
        int is_pf, is_ff;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                (ma == MOTION_FREE && mb == MOTION_PROXY);
        is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        if (is_pf) {
            *pf_f += afn;
            if (afn > PF_ACTIVE_FLOOR) (*n_pf_active)++;
        } else if (is_ff) {
            *ff_f += afn;
        }
    }
}

/* PP/PF/FF census for bond_history.csv (elastic: broken=0). */
static void measure_bond_census(int *pp_t, int *pp_a, int *pp_b,
                                int *pf_t, int *pf_a, int *pf_b,
                                int *ff_t, int *ff_a, int *ff_b)
{
    int b;
    *pp_t = *pp_a = *pp_b = 0;
    *pf_t = *pf_a = *pf_b = 0;
    *ff_t = *ff_a = *ff_b = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        int alive = (bond_active[b] != BOND_BROKEN); /* includes ACTIVE + INACTIVE(PP) */
        int broken = (bond_active[b] == BOND_BROKEN);
        int is_pp = (ma == MOTION_PROXY && mb == MOTION_PROXY);
        int is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                    (ma == MOTION_FREE && mb == MOTION_PROXY);
        if (is_pp) {
            (*pp_t)++;
            if (alive) (*pp_a)++;
            if (broken) (*pp_b)++;
        } else if (is_pf) {
            (*pf_t)++;
            if (alive) (*pf_a)++;
            if (broken) (*pf_b)++;
        } else if (is_ff) {
            (*ff_t)++;
            if (alive) (*ff_a)++;
            if (broken) (*ff_b)++;
        }
    }
}

/* Local copy of BR3-B Voigt stress pattern (reference coords g_x0). */
static int build_B_tet(double x1, double y1, double z1,
                       double x2, double y2, double z2,
                       double x3, double y3, double z3,
                       double x4, double y4, double z4,
                       double B[6][12], double *Vol)
{
    double J[3][3], invJ[3][3], det;
    double bx[4], by[4], bz[4];
    int i, c0;

    J[0][0] = x2 - x1; J[0][1] = x3 - x1; J[0][2] = x4 - x1;
    J[1][0] = y2 - y1; J[1][1] = y3 - y1; J[1][2] = y4 - y1;
    J[2][0] = z2 - z1; J[2][1] = z3 - z1; J[2][2] = z4 - z1;

    det = J[0][0] * (J[1][1]*J[2][2] - J[1][2]*J[2][1])
        - J[0][1] * (J[1][0]*J[2][2] - J[1][2]*J[2][0])
        + J[0][2] * (J[1][0]*J[2][1] - J[1][1]*J[2][0]);
    if (fabs(det) < 1.0e-30) return -1;
    *Vol = fabs(det) / 6.0;

    invJ[0][0] = (J[1][1]*J[2][2] - J[1][2]*J[2][1]) / det;
    invJ[0][1] = (J[0][2]*J[2][1] - J[0][1]*J[2][2]) / det;
    invJ[0][2] = (J[0][1]*J[1][2] - J[0][2]*J[1][1]) / det;
    invJ[1][0] = (J[1][2]*J[2][0] - J[1][0]*J[2][2]) / det;
    invJ[1][1] = (J[0][0]*J[2][2] - J[0][2]*J[2][0]) / det;
    invJ[1][2] = (J[0][2]*J[1][0] - J[0][0]*J[1][2]) / det;
    invJ[2][0] = (J[1][0]*J[2][1] - J[1][1]*J[2][0]) / det;
    invJ[2][1] = (J[0][1]*J[2][0] - J[0][0]*J[2][1]) / det;
    invJ[2][2] = (J[0][0]*J[1][1] - J[0][1]*J[1][0]) / det;

    bx[0] = -(invJ[0][0]+invJ[1][0]+invJ[2][0]);
    by[0] = -(invJ[0][1]+invJ[1][1]+invJ[2][1]);
    bz[0] = -(invJ[0][2]+invJ[1][2]+invJ[2][2]);
    bx[1] = invJ[0][0]; by[1] = invJ[0][1]; bz[1] = invJ[0][2];
    bx[2] = invJ[1][0]; by[2] = invJ[1][1]; bz[2] = invJ[1][2];
    bx[3] = invJ[2][0]; by[3] = invJ[2][1]; bz[3] = invJ[2][2];

    for (i = 0; i < 6; ++i)
        for (c0 = 0; c0 < 12; ++c0) B[i][c0] = 0.0;
    for (i = 0; i < 4; ++i) {
        c0 = 3 * i;
        B[0][c0+0] = bx[i]; B[1][c0+1] = by[i]; B[2][c0+2] = bz[i];
        B[3][c0+0] = by[i]; B[3][c0+1] = bx[i];
        B[4][c0+0] = bz[i]; B[4][c0+2] = bx[i];
        B[5][c0+1] = bz[i]; B[5][c0+2] = by[i];
    }
    return 0;
}

static int tet_stress_voigt(int t, double stress[6])
{
    double B[6][12], Vol, C[6][6], ue[12], strain[6];
    int nid[4], i, j;
    double lam, mu;

    if (t < 0 || t >= tet_num) return -1;
    nid[0] = tet_node1[t]; nid[1] = tet_node2[t];
    nid[2] = tet_node3[t]; nid[3] = tet_node4[t];

    if (build_B_tet(g_x0[nid[0]], g_y0[nid[0]], g_z0[nid[0]],
                    g_x0[nid[1]], g_y0[nid[1]], g_z0[nid[1]],
                    g_x0[nid[2]], g_y0[nid[2]], g_z0[nid[2]],
                    g_x0[nid[3]], g_y0[nid[3]], g_z0[nid[3]], B, &Vol) != 0)
        return -1;

    lam = g_E * g_nu / ((1.0 + g_nu) * (1.0 - 2.0 * g_nu));
    mu = g_E / (2.0 * (1.0 + g_nu));
    for (i = 0; i < 6; ++i)
        for (j = 0; j < 6; ++j) C[i][j] = 0.0;
    C[0][0]=lam+2*mu; C[0][1]=lam; C[0][2]=lam;
    C[1][0]=lam; C[1][1]=lam+2*mu; C[1][2]=lam;
    C[2][0]=lam; C[2][1]=lam; C[2][2]=lam+2*mu;
    C[3][3]=mu; C[4][4]=mu; C[5][5]=mu;

    for (i = 0; i < 4; ++i) {
        ue[3*i+0] = node_x[nid[i]] - g_x0[nid[i]];
        ue[3*i+1] = node_y[nid[i]] - g_y0[nid[i]];
        ue[3*i+2] = node_z[nid[i]] - g_z0[nid[i]];
    }
    for (i = 0; i < 6; ++i) {
        strain[i] = 0.0;
        for (j = 0; j < 12; ++j) strain[i] += B[i][j] * ue[j];
    }
    for (i = 0; i < 6; ++i) {
        stress[i] = 0.0;
        for (j = 0; j < 6; ++j) stress[i] += C[i][j] * strain[j];
    }
    return 0;
}

/*
 * Near-center FEM band (geometric center is DEM void):
 *   |y| < Y_CUT and BAND_HALF < |x| < BAND_HALF + 2*SPACING
 */
static void sample_near_center_fem(double *sxx_mean, double *syy_mean, int *n_tet)
{
    int t, n = 0;
    double sum_xx = 0.0, sum_yy = 0.0;
    double x_lo = BAND_HALF;
    double x_hi = BAND_HALF + 2.0 * SPACING;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, stress[6];
        cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
        cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
        if (fabs(cy) >= Y_CUT) continue;
        if (!(fabs(cx) > x_lo && fabs(cx) < x_hi)) continue;
        if (tet_stress_voigt(t, stress) != 0) continue;
        sum_xx += stress[0];
        sum_yy += stress[1];
        n++;
    }
    *n_tet = n;
    *sxx_mean = n ? sum_xx / (double)n : 0.0;
    *syy_mean = n ? sum_yy / (double)n : 0.0;
}

/* Hondros stresses on loading diameter (x=0), finite arc half-angle alpha [rad].
 * Pref = P/(π R t α). Small-α center limit: σxx→P/(πRt), σyy→-3P/(πRt). */
static void hondros_on_diameter(double P, double y, double alpha,
                                double *sxx_a, double *syy_a)
{
    double R = RD, tck = THICKNESS;
    double eta, eta2, eta4, s2a, c2a, denom, term, at, pref;
    double lim_xx = P / (M_PI * R * tck);
    double lim_yy = -3.0 * P / (M_PI * R * tck);

    if (alpha < 1.0e-8) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    eta = y / R;
    eta2 = eta * eta;
    eta4 = eta2 * eta2;
    if (fabs(1.0 - eta2) < 1.0e-10 || fabs(eta) > 0.999) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    s2a = sin(2.0 * alpha);
    c2a = cos(2.0 * alpha);
    denom = 1.0 - 2.0 * eta2 * c2a + eta4;
    if (fabs(denom) < 1.0e-30) {
        *sxx_a = lim_xx;
        *syy_a = lim_yy;
        return;
    }
    term = (1.0 - eta2) * s2a / denom;
    at = atan(((1.0 + eta2) / (1.0 - eta2)) * tan(alpha));
    pref = P / (M_PI * R * tck * alpha);
    *sxx_a = pref * (term + at);
    *syy_a = -pref * (term - at);
}

/*
 * Line probe along loading axis (vary y).
 * Box-average FEM tet stress near (xq, y, zq).
 * BR2: xq sits on FEM side of DEM strip (centerline x=0 is DEM void).
 */
static void write_line_probe_csv(const char *path, double P, double alpha,
                                 double xq, double zq,
                                 double x_tol, double y_tol, double z_tol)
{
    FILE *fp;
    int i, t;
    const int n_pts = 41;
    if (!path) return;
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp,
            "distance,y_over_R,sigma_xx,sigma_yy,"
            "sigma_xx_hondros,sigma_yy_hondros,n_tet,x_probe,z_probe\n");
    for (i = 0; i < n_pts; ++i) {
        double y = -0.95 * RD + (1.90 * RD) * ((double)i / (double)(n_pts - 1));
        double sum_xx = 0.0, sum_yy = 0.0;
        double sxx_f = 0.0, syy_f = 0.0, sxx_a = 0.0, syy_a = 0.0;
        int n = 0;
        for (t = 0; t < tet_num; ++t) {
            int n1 = tet_node1[t], n2 = tet_node2[t];
            int n3 = tet_node3[t], n4 = tet_node4[t];
            double cx, cy, cz, stress[6];
            cx = 0.25 * (g_x0[n1] + g_x0[n2] + g_x0[n3] + g_x0[n4]);
            cy = 0.25 * (g_y0[n1] + g_y0[n2] + g_y0[n3] + g_y0[n4]);
            cz = 0.25 * (g_z0[n1] + g_z0[n2] + g_z0[n3] + g_z0[n4]);
            if (fabs(cx - xq) > x_tol) continue;
            if (fabs(cy - y) > y_tol) continue;
            if (fabs(cz - zq) > z_tol) continue;
            if (tet_stress_voigt(t, stress) != 0) continue;
            sum_xx += stress[0];
            sum_yy += stress[1];
            n++;
        }
        if (n > 0) {
            sxx_f = sum_xx / (double)n;
            syy_f = sum_yy / (double)n;
        }
        hondros_on_diameter(P, y, alpha, &sxx_a, &syy_a);
        fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%.8e,%.8e\n",
                y, y / RD, sxx_f, syy_f, sxx_a, syy_a, n, xq, zq);
    }
    fclose(fp);
    printf("[BR2] wrote %s (line probe)\n", path);
}

static void write_stress_vtk(int step)
{
    char path[256];
    double *sxx = NULL, *syy = NULL, *sxy = NULL;
    int t;
    if (tet_num <= 0) return;
    sxx = (double *)malloc((size_t)tet_num * sizeof(double));
    syy = (double *)malloc((size_t)tet_num * sizeof(double));
    sxy = (double *)malloc((size_t)tet_num * sizeof(double));
    if (!sxx || !syy || !sxy) {
        free(sxx); free(syy); free(sxy);
        return;
    }
    for (t = 0; t < tet_num; ++t) {
        double st[6];
        if (tet_stress_voigt(t, st) != 0) {
            sxx[t] = syy[t] = sxy[t] = 0.0;
        } else {
            sxx[t] = st[0];
            syy[t] = st[1];
            sxy[t] = st[3];
        }
    }
    sprintf(path, "%s/vtk/stress_step_%06d.vtk", g_out_dir, step);
    vtk_write_fem_stress(path, sxx, syy, sxy, g_tet_phys, g_x0, g_y0, g_z0);
    free(sxx); free(syy); free(sxy);
}

#ifdef BR2_BPM_DEMARC
static int vtk_write_arc_indentor(const char *path)
{
    FILE *fp;
    const int nseg = 64;
    int i, ntop, nbot, nhit, npts, i0;
    double R, alpha, aclip, Cy, th, cth, sth;
    const PlateContactPairs *hits[2];

    if (!path || !g_top || !g_bot) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    R = (g_top->arc_R > 0.0) ? g_top->arc_R : RD;
    alpha = g_top->arc_alpha;
    if (R > BAND_HALF) {
        aclip = asin(BAND_HALF / R);
        if (aclip < alpha) alpha = aclip;
    }
    ntop = nseg + 1;
    nbot = nseg + 1;
    nhit = 0;
    if (g_top_pairs) nhit += g_top_pairs->n;
    if (g_bot_pairs) nhit += g_bot_pairs->n;
    npts = ntop + nbot + nhit;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "L3ARC_D circular indentor r=Rd DEM-only\n");
    fprintf(fp, "ASCII\nDATASET POLYDATA\nPOINTS %d float\n", npts);

    Cy = plate_contact_arc_cy(g_top);
    for (i = 0; i < ntop; ++i) {
        th = -alpha + (2.0 * alpha) * ((double)i / (double)nseg);
        sth = sin(th);
        cth = cos(th);
        fprintf(fp, "%.8e %.8e %.8e\n", R * sth, Cy + R * cth, 0.0);
    }
    Cy = plate_contact_arc_cy(g_bot);
    for (i = 0; i < nbot; ++i) {
        th = -alpha + (2.0 * alpha) * ((double)i / (double)nseg);
        sth = sin(th);
        cth = cos(th);
        fprintf(fp, "%.8e %.8e %.8e\n", R * sth, Cy - R * cth, 0.0);
    }
    hits[0] = g_top_pairs;
    hits[1] = g_bot_pairs;
    for (i0 = 0; i0 < 2; ++i0) {
        const PlateContactPairs *hp = hits[i0];
        if (!hp) continue;
        for (i = 0; i < hp->n; ++i)
            fprintf(fp, "%.8e %.8e %.8e\n", hp->x[i], hp->y[i], hp->z[i]);
    }

    fprintf(fp, "LINES 2 %d\n", ntop + 1 + nbot + 1);
    fprintf(fp, "%d", ntop);
    for (i = 0; i < ntop; ++i) fprintf(fp, " %d", i);
    fprintf(fp, "\n%d", nbot);
    for (i = 0; i < nbot; ++i) fprintf(fp, " %d", ntop + i);
    fprintf(fp, "\n");
    if (nhit > 0) {
        fprintf(fp, "VERTICES %d %d\n", nhit, nhit + 1);
        fprintf(fp, "%d", nhit);
        for (i = 0; i < nhit; ++i) fprintf(fp, " %d", ntop + nbot + i);
        fprintf(fp, "\n");
    }

    fprintf(fp, "POINT_DATA %d\nSCALARS kind int 1\nLOOKUP_TABLE default\n", npts);
    for (i = 0; i < ntop + nbot; ++i) fprintf(fp, "0\n");
    for (i = 0; i < nhit; ++i) fprintf(fp, "1\n");
    fprintf(fp, "SCALARS plate int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < ntop; ++i) fprintf(fp, "0\n");
    for (i = 0; i < nbot; ++i) fprintf(fp, "1\n");
    hits[0] = g_top_pairs;
    hits[1] = g_bot_pairs;
    for (i0 = 0; i0 < 2; ++i0) {
        const PlateContactPairs *hp = hits[i0];
        int tag = (i0 == 0) ? 0 : 1;
        if (!hp) continue;
        for (i = 0; i < hp->n; ++i) fprintf(fp, "%d\n", tag);
    }
    fclose(fp);
    return 0;
}
#endif

static void write_vtk_snapshot(int step)
{
    char path[256];
    if (g_skip_vtk) return;
    snprintf(path, sizeof(path), "%s/vtk/Solid_step_%06d.vtk", g_out_dir, step);
    vtk_write_mesh_region(path, g_tet_phys, g_x0, g_y0, g_z0);
    write_stress_vtk(step);
    snprintf(path, sizeof(path), "%s/vtk/Particle_step_%06d.vtk", g_out_dir, step);
    vtk_write_spheres(path);
    snprintf(path, sizeof(path), "%s/vtk/Bond_step_%06d.vtk", g_out_dir, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/InterfaceBond_step_%06d.vtk", g_out_dir, step);
    vtk_write_bonds(path);
    snprintf(path, sizeof(path), "%s/vtk/Crack_step_%06d.vtk", g_out_dir, step);
    vtk_write_broken_bonds(path);
#ifdef BR2_BPM_DEMARC
    snprintf(path, sizeof(path), "%s/vtk/Plate_step_%06d.vtk", g_out_dir, step);
    vtk_write_arc_indentor(path);
#else
    if (g_plates.tet_num > 0) {
        snprintf(path, sizeof(path), "%s/vtk/Plate_step_%06d.vtk", g_out_dir, step);
        vtk_write_rigid_plates(path, &g_plates, plate_offset_by_phys, NULL);
    }
#endif
}

static void write_history_row(FILE *csv, FILE *dat, int step, double t,
                              double load, double disp,
                              double R_top, double R_bot, double residual,
                              double ke, double se, double etot,
                              double pf_f, double ff_f, int n_pf_active,
                              int bond_break, double gap_u_max,
                              int tx_ok, int pfa_ok, int bal_ok)
{
    fprintf(csv,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%d,%d,%d\n",
            step, t, load, disp, R_top, R_bot, residual,
            ke, se, etot, pf_f, ff_f, n_pf_active, bond_break,
            gap_u_max, tx_ok, pfa_ok, bal_ok);
    fflush(csv);
    if (dat) {
        fprintf(dat,
                "%d %.8e %.8e %.8e %.8e %.8e %.8e "
                "%.8e %.8e %.8e %.8e %.8e %d %d %.8e %d %d %d\n",
                step, t, load, disp, R_top, R_bot, residual,
                ke, se, etot, pf_f, ff_f, n_pf_active, bond_break,
                gap_u_max, tx_ok, pfa_ok, bal_ok);
        fflush(dat);
    }
}

static void write_center_stress_row(FILE *fp, int step, double t, double P,
                                    double sxx_f, double syy_f,
                                    double sxx_a, double syy_a,
                                    double err_t, double err_c,
                                    double ratio_fem, double ratio_h,
                                    double err_ratio, int n_tet)
{
    if (!fp) return;
    fprintf(fp,
            "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
            step, t, P, sxx_f, syy_f, sxx_a, syy_a,
            err_t, err_c, ratio_fem, ratio_h, err_ratio, n_tet);
    fflush(fp);
}

static const char *plate_tag_from_id(int plate_id, int top_id, int bot_id)
{
    if (plate_id == top_id) return "top";
    if (plate_id == bot_id) return "bottom";
    return "unknown";
}

static void write_plate_pairs(FILE *fp, int step, double t,
                              const PlateContactPairs *pairs,
                              int top_id, int bot_id)
{
    int k;
    if (!fp || !pairs) return;
    for (k = 0; k < pairs->n; ++k) {
        const char *plate = plate_tag_from_id(pairs->plate[k], top_id, bot_id);
        const char *kind = (pairs->kind[k] == 1) ? "dem" : "fem";
        fprintf(fp, "%d,%.8e,%s,%s,%.8e,%.8e,%.8e\n",
                step, t, plate, kind,
                pairs->x[k], pairs->y[k], pairs->z[k]);
    }
}

static void compute_hondros_compare(double P, double sxx_f, double syy_f,
                                    double *sxx_a, double *syy_a,
                                    double *err_t, double *err_c,
                                    double *ratio_fem, double *ratio_h,
                                    double *err_ratio)
{
    const double eps = 1.0e-30;
    *sxx_a = 2.0 * P / (M_PI * DIAMETER * THICKNESS);
    *syy_a = -6.0 * P / (M_PI * DIAMETER * THICKNESS);
    *err_t = fabs(sxx_f - *sxx_a) / (fabs(*sxx_a) + eps);
    *err_c = fabs(syy_f - *syy_a) / (fabs(*syy_a) + eps);
    *ratio_h = -1.0 / 3.0;
    if (fabs(syy_f) > eps) {
        *ratio_fem = sxx_f / syy_f;
        *err_ratio = fabs(*ratio_fem - (*ratio_h)) / (1.0 / 3.0);
    } else {
        *ratio_fem = 0.0;
        *err_ratio = 0.0;
    }
}

#ifdef BR2_BPM_L3PP
static void write_pp_stability_row(FILE *fp, int step, double t, int n_new_break)
{
    int i, j;
    int n_ov = 0, n_deep = 0;
    double max_rel = 0.0, max_ov = 0.0, max_v = 0.0, max_f = 0.0;
    if (!fp) return;
    for (i = 0; i < sphere_num; ++i) {
        int mi = sphere_motion_mode[i];
        double v, f;
        if (mi == MOTION_FREE) {
            v = sqrt(sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i]
                     + sphere_vz[i] * sphere_vz[i]);
            f = sqrt(sphere_fx[i] * sphere_fx[i] + sphere_fy[i] * sphere_fy[i]
                     + sphere_fz[i] * sphere_fz[i]);
            if (v > max_v) max_v = v;
            if (f > max_f) max_f = f;
        }
        for (j = i + 1; j < sphere_num; ++j) {
            int mj, b, bonded = 0;
            double dx, dy, dz, d, lim, ov, rel;
            mj = sphere_motion_mode[j];
            if (mi != MOTION_FREE && mj != MOTION_FREE) continue;
            if (mi == MOTION_PROXY && mj == MOTION_PROXY) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            lim = sphere_radius[i] + sphere_radius[j];
            if (d >= lim || d < 1.0e-18) continue;
            for (b = 0; b < bond_num; ++b) {
                int a = bond_sphereA[b], c = bond_sphereB[b];
                if (bond_active[b] != BOND_ACTIVE) continue;
                if ((a == i && c == j) || (a == j && c == i)) {
                    bonded = 1;
                    break;
                }
            }
            if (bonded) continue;
            ov = lim - d;
            rel = ov / lim;
            n_ov++;
            if (rel > max_rel) max_rel = rel;
            if (ov > max_ov) max_ov = ov;
            if (rel > 0.10) n_deep++;
        }
    }
    fprintf(fp, "%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%d\n",
            step, t, n_ov, n_deep, max_rel, max_ov, max_f, max_v, n_new_break);
    fflush(fp);
}
#endif

#ifdef BR2_BPM_L3PP_LEDGER
#define L3PPD_WIN_LO 16250
#define L3PPD_WIN_HI 18650
static void write_pp_contact_ledger(FILE *fp, int step, double t,
                                    int n_ff_alive, int n_new_break)
{
    PpContactEvalStats s;
    double max_v = 0.0;
    int i;
    if (!fp) return;
    pp_contact_eval_stats_copy(&s);
    for (i = 0; i < sphere_num; ++i) {
        double v;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v = sqrt(sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i]
                 + sphere_vz[i] * sphere_vz[i]);
        if (v > max_v) max_v = v;
    }
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,%d,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e\n",
            step, t, n_ff_alive,
            s.n_overlap, s.n_applied, s.n_skip_bond, s.n_skip_bond_ff,
            s.n_skip_bond_pf, s.n_skip_dist_eps, s.n_ov_ff, s.n_ov_fp,
            s.n_app_ff, s.n_app_fp, s.n_close_cross, s.n_vdt_gt_Rmin,
            s.max_ov, s.max_rel, s.max_f, s.sum_f,
            s.max_vclose_dt, s.max_vrel_dt, s.min_dist_over_lim, max_v,
            proto_dt, n_new_break, s.n_pf_extra, s.max_rel_pf_extra);
    fflush(fp);
}
#endif

#ifdef BR2_BPM_L3PFE
static int l3pfe_is_pf(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    return (ma == MOTION_PROXY && mb == MOTION_FREE) ||
           (ma == MOTION_FREE && mb == MOTION_PROXY);
}

static int l3pfe_is_ff(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    return sphere_motion_mode[a] == MOTION_FREE &&
           sphere_motion_mode[c] == MOTION_FREE;
}

static void write_pf_constraint_csv(void)
{
    FILE *fp = br2_fopen("/report/pf_constraint.csv", "w");
    int b, n_pf = 0, n_pf_strong = 0, n_ff = 0, n_ff_breakable = 0;
    if (!fp) return;
    fprintf(fp, "item,value\n");
    fprintf(fp, "pf_breakable,0\n");
    fprintf(fp, "pf_ft,%.3e\n", (double)FT_STRONG);
    fprintf(fp, "proxy_motion,hostTet_kinematic\n");
    fprintf(fp, "skip_active_bond,1\n");
    fprintf(fp, "pf_extra_rel,0\n");
    fprintf(fp, "skip_pf_allow_contact,0\n");
    for (b = 0; b < bond_num; ++b) {
        if (l3pfe_is_pf(b)) {
            n_pf++;
            if (bond_ft[b] >= 0.5 * FT_STRONG) n_pf_strong++;
        } else if (l3pfe_is_ff(b)) {
            n_ff++;
            if (bond_ft[b] < 0.5 * FT_STRONG) n_ff_breakable++;
        }
    }
    fprintf(fp, "n_pf,%d\n", n_pf);
    fprintf(fp, "n_pf_ft_strong,%d\n", n_pf_strong);
    fprintf(fp, "n_ff,%d\n", n_ff);
    fprintf(fp, "n_ff_breakable,%d\n", n_ff_breakable);
    fclose(fp);
    printf("[L3PFE] PF Ft=STRONG immortal n_pf=%d n_strong=%d; "
           "PROXY kinematic hostTet; FF breakable n_ff=%d\n",
           n_pf, n_pf_strong, n_ff);
}

static void write_pf_energy_ledger(FILE *fp, int step, double t, int n_new_break)
{
    PpContactEvalStats s;
    int b, i;
    int n_pf_active = 0, n_pf_broken = 0, n_ff_active = 0, n_fp_overlap = 0;
    double pe_pf = 0.0, pe_ff = 0.0, pe_pf_comp = 0.0, pe_pf_ten = 0.0;
    double ke_free = 0.0, max_v_free = 0.0, max_p_free = 0.0;
    double max_vrel_fp = 0.0, max_p_fp = 0.0, max_fn_pf = 0.0;
    double max_stretch_rel_pf = 0.0;
    double max_rel_pf_bonded = 0.0, max_rel_pf_unbonded = 0.0;
    if (!fp) return;
    pp_contact_eval_stats_copy(&s);
    for (i = 0; i < sphere_num; ++i) {
        double v, p;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v = sqrt(sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i]
                 + sphere_vz[i] * sphere_vz[i]);
        p = sphere_mass[i] * v;
        ke_free += 0.5 * sphere_mass[i] * v * v;
        if (v > max_v_free) max_v_free = v;
        if (p > max_p_free) max_p_free = p;
    }
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int is_pf = l3pfe_is_pf(b);
        int is_ff = l3pfe_is_ff(b);
        double dx, dy, dz, L, st, pe_b, lim, rel, vrel, mu;
        double dvx, dvy, dvz;
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (is_pf && bond_active[b] == BOND_BROKEN) n_pf_broken++;
        if (bond_active[b] != BOND_ACTIVE) {
            if (is_pf && L > 1.0e-18) {
                lim = sphere_radius[a] + sphere_radius[c];
                if (L < lim && lim > 1.0e-18) {
                    rel = (lim - L) / lim;
                    n_fp_overlap++;
                    if (rel > max_rel_pf_unbonded) max_rel_pf_unbonded = rel;
                }
            }
            continue;
        }
        st = L - bond_L0[b];
        pe_b = 0.5 * bond_kn[b] * st * st;
        if (is_ff) {
            n_ff_active++;
            pe_ff += pe_b;
        } else if (is_pf) {
            n_pf_active++;
            pe_pf += pe_b;
            if (st < 0.0) pe_pf_comp += pe_b;
            else pe_pf_ten += pe_b;
            if (fabs(bond_fn[b]) > max_fn_pf) max_fn_pf = fabs(bond_fn[b]);
            if (bond_L0[b] > 1.0e-18) {
                double sr = fabs(st) / bond_L0[b];
                if (sr > max_stretch_rel_pf) max_stretch_rel_pf = sr;
            }
            lim = sphere_radius[a] + sphere_radius[c];
            if (L < lim && lim > 1.0e-18) {
                rel = (lim - L) / lim;
                n_fp_overlap++;
                if (rel > max_rel_pf_bonded) max_rel_pf_bonded = rel;
            }
            dvx = sphere_vx[a] - sphere_vx[c];
            dvy = sphere_vy[a] - sphere_vy[c];
            dvz = sphere_vz[a] - sphere_vz[c];
            vrel = sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
            mu = sphere_mass[a] * sphere_mass[c]
                 / (sphere_mass[a] + sphere_mass[c] + 1.0e-30);
            if (vrel > max_vrel_fp) max_vrel_fp = vrel;
            if (mu * vrel > max_p_fp) max_p_fp = mu * vrel;
        }
    }
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%d,%.8e,%.8e,%d,%.8e,%d\n",
            step, t, n_pf_active, n_pf_broken, n_ff_active,
            pe_pf, pe_pf_comp, pe_pf_ten, pe_ff, ke_free,
            max_v_free, max_p_free, max_vrel_fp, max_p_fp, max_fn_pf,
            s.max_f, max_stretch_rel_pf,
            max_rel_pf_bonded, max_rel_pf_unbonded, n_fp_overlap,
            s.max_rel, s.sum_f, s.n_skip_bond_pf, s.max_rel_pf_extra,
            n_new_break);
    fflush(fp);
}
#endif

#ifdef BR2_BPM_L3PFD
#define L3PFD_TH03 0.3
static int *g_n_ff_init = NULL;

static int l3pfd_is_pf(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    return (ma == MOTION_PROXY && mb == MOTION_FREE) ||
           (ma == MOTION_FREE && mb == MOTION_PROXY);
}

static int l3pfd_is_ff(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    return sphere_motion_mode[a] == MOTION_FREE &&
           sphere_motion_mode[c] == MOTION_FREE;
}

static int l3pfd_free_of_pf(int b)
{
    int a = bond_sphereA[b];
    if (sphere_motion_mode[a] == MOTION_FREE) return a;
    return bond_sphereB[b];
}

static void l3pfd_init_ff_counts(void)
{
    FILE *fp;
    int b;
    if (g_n_ff_init) free(g_n_ff_init);
    g_n_ff_init = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_n_ff_init) return;
    for (b = 0; b < bond_num; ++b) {
        if (!l3pfd_is_ff(b)) continue;
        g_n_ff_init[bond_sphereA[b]]++;
        g_n_ff_init[bond_sphereB[b]]++;
    }
    fp = br2_fopen("/report/pf_debond_rule.csv", "w");
    if (fp) {
        fprintf(fp, "item,value\n");
        fprintf(fp, "physics,count_only\n");
        fprintf(fp, "pf_break,0\n");
        fprintf(fp, "theta0,0\n");
        fprintf(fp, "theta03,%.3f\n", L3PFD_TH03);
        fprintf(fp, "stretch_valve,%.3f\n", BPM_GAP_TOL_REL);
        fclose(fp);
    }
    printf("[L3PFD] count-only; theta=0 and %.2f; stretch valve=%.3f; no PF break\n",
           L3PFD_TH03, BPM_GAP_TOL_REL);
}

static void l3pfd_count_ff_alive(int *n_alive)
{
    int b, s;
    for (s = 0; s < sphere_num; ++s) n_alive[s] = 0;
    for (b = 0; b < bond_num; ++b) {
        if (!l3pfd_is_ff(b) || bond_active[b] != BOND_ACTIVE) continue;
        n_alive[bond_sphereA[b]]++;
        n_alive[bond_sphereB[b]]++;
    }
}

static void write_pf_debond_dump(FILE *fp, int step, const int *n_ff_alive)
{
    int b;
    if (!fp) return;
    fprintf(fp,
            "step,bond,i,j,free_id,n_ff_init,n_ff_alive,ff_ratio,"
            "L,L0,stretch_rel,PE,fn,trig_th0,trig_th03,trig_stretch,W_if_unload\n");
    for (b = 0; b < bond_num; ++b) {
        int a, c, free_id, n0, na, t0, t03, ts;
        double dx, dy, dz, L, st, pe, stretch, ratio;
        if (!l3pfd_is_pf(b)) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        free_id = l3pfd_free_of_pf(b);
        n0 = g_n_ff_init ? g_n_ff_init[free_id] : 0;
        na = n_ff_alive[free_id];
        if (n0 <= 0) {
            ratio = 1.0;
            t0 = 0;
            t03 = 0;
        } else {
            ratio = (double)na / (double)n0;
            t0 = (na == 0) ? 1 : 0;
            t03 = (ratio <= L3PFD_TH03) ? 1 : 0;
        }
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe = (bond_active[b] == BOND_ACTIVE) ? 0.5 * bond_kn[b] * st * st : 0.0;
        stretch = (bond_L0[b] > 1.0e-18) ? fabs(st) / bond_L0[b] : 0.0;
        ts = (stretch > BPM_GAP_TOL_REL) ? 1 : 0;
        fprintf(fp,
                "%d,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%.8e\n",
                step, b, a, c, free_id, n0, na, ratio,
                L, bond_L0[b], stretch, pe, bond_fn[b],
                t0, t03, ts, pe);
    }
}

static void write_pf_debond_ledger(FILE *fp, int step, double t, int n_new_break)
{
    int *n_alive;
    int b, s;
    int n_pf = 0, n_th0 = 0, n_th03 = 0, n_st = 0;
    int n_free_pf = 0, n_free_iso = 0, n_free_th03 = 0;
    double sum_pe = 0.0, w0 = 0.0, w03 = 0.0, ws = 0.0;
    double max_stretch = 0.0, min_ratio = 1.0;
    unsigned char *has_pf;
    if (!fp) return;
    n_alive = (int *)calloc((size_t)sphere_num, sizeof(int));
    has_pf = (unsigned char *)calloc((size_t)sphere_num, sizeof(unsigned char));
    if (!n_alive || !has_pf) {
        free(n_alive);
        free(has_pf);
        return;
    }
    l3pfd_count_ff_alive(n_alive);
    for (b = 0; b < bond_num; ++b) {
        int a, c, free_id, n0, na, t0, t03, ts;
        double dx, dy, dz, L, st, pe, stretch, ratio;
        if (!l3pfd_is_pf(b)) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        free_id = l3pfd_free_of_pf(b);
        has_pf[free_id] = 1;
        n_pf++;
        n0 = g_n_ff_init ? g_n_ff_init[free_id] : 0;
        na = n_alive[free_id];
        if (n0 <= 0) {
            ratio = 1.0;
            t0 = 0;
            t03 = 0;
        } else {
            ratio = (double)na / (double)n0;
            t0 = (na == 0) ? 1 : 0;
            t03 = (ratio <= L3PFD_TH03) ? 1 : 0;
        }
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe = (bond_active[b] == BOND_ACTIVE) ? 0.5 * bond_kn[b] * st * st : 0.0;
        stretch = (bond_L0[b] > 1.0e-18) ? fabs(st) / bond_L0[b] : 0.0;
        ts = (stretch > BPM_GAP_TOL_REL) ? 1 : 0;
        sum_pe += pe;
        if (t0) { n_th0++; w0 += pe; }
        if (t03) { n_th03++; w03 += pe; }
        if (ts) { n_st++; ws += pe; }
        if (stretch > max_stretch) max_stretch = stretch;
        if (n0 > 0 && ratio < min_ratio) min_ratio = ratio;
    }
    for (s = 0; s < sphere_num; ++s) {
        int n0, na;
        double ratio;
        if (!has_pf[s]) continue;
        n_free_pf++;
        n0 = g_n_ff_init ? g_n_ff_init[s] : 0;
        na = n_alive[s];
        if (n0 <= 0) continue;
        ratio = (double)na / (double)n0;
        if (na == 0) n_free_iso++;
        if (ratio <= L3PFD_TH03) n_free_th03++;
    }
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%.8e,%.8e,%d\n",
            step, t, n_pf, n_th0, n_th03, n_st,
            sum_pe, w0, w03, ws,
            n_free_pf, n_free_iso, n_free_th03, max_stretch, min_ratio,
            n_new_break);
    fflush(fp);
    if (step == 0 || step == 1325 || step == 5929 || step == 10000 ||
        step == 12000 || step == 16250 || step == 17836 || step == 18650) {
        char pbuf[80];
        FILE *fdump;
        sprintf(pbuf, "/monitor/pf_bonds_%06d.csv", step);
        fdump = br2_fopen(pbuf, "w");
        if (fdump) {
            write_pf_debond_dump(fdump, step, n_alive);
            fclose(fdump);
        }
    }
    free(n_alive);
    free(has_pf);
}
#endif

#ifdef BR2_BPM_L3PFB
#define L3PFB_STRETCH 0.005
static int *g_l3pfb_n_ff_init = NULL;
static int g_l3pfb_n_st = 0;
static int g_l3pfb_n_iso = 0;

static int l3pfb_is_pf(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    return (ma == MOTION_PROXY && mb == MOTION_FREE) ||
           (ma == MOTION_FREE && mb == MOTION_PROXY);
}

static int l3pfb_is_ff(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    return sphere_motion_mode[a] == MOTION_FREE &&
           sphere_motion_mode[c] == MOTION_FREE;
}

static int l3pfb_free_of_pf(int b)
{
    int a = bond_sphereA[b];
    if (sphere_motion_mode[a] == MOTION_FREE) return a;
    return bond_sphereB[b];
}

static void l3pfb_init_ff_counts(void)
{
    int b;
    if (g_l3pfb_n_ff_init) free(g_l3pfb_n_ff_init);
    g_l3pfb_n_ff_init = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!g_l3pfb_n_ff_init) return;
    for (b = 0; b < bond_num; ++b) {
        if (!l3pfb_is_ff(b)) continue;
        g_l3pfb_n_ff_init[bond_sphereA[b]]++;
        g_l3pfb_n_ff_init[bond_sphereB[b]]++;
    }
    printf("[L3PFB] PF |stretch|>%.3f main; FF-iso aux; Ft_FF frozen\n",
           L3PFB_STRETCH);
}

static int l3pfb_check_break(int step)
{
    int *n_alive;
    int b, s, n_new = 0;
    g_l3pfb_n_st = 0;
    g_l3pfb_n_iso = 0;
    n_alive = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!n_alive) return 0;
    for (s = 0; s < sphere_num; ++s) n_alive[s] = 0;
    for (b = 0; b < bond_num; ++b) {
        if (!l3pfb_is_ff(b) || bond_active[b] != BOND_ACTIVE) continue;
        n_alive[bond_sphereA[b]]++;
        n_alive[bond_sphereB[b]]++;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c, free_id, n0, na, trig_st, trig_iso;
        double dx, dy, dz, L, st, stretch;
        if (!l3pfb_is_pf(b) || bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        free_id = l3pfb_free_of_pf(b);
        n0 = g_l3pfb_n_ff_init ? g_l3pfb_n_ff_init[free_id] : 0;
        na = n_alive[free_id];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        stretch = (bond_L0[b] > 1.0e-18) ? fabs(st) / bond_L0[b] : 0.0;
        trig_st = (stretch > L3PFB_STRETCH) ? 1 : 0;
        trig_iso = (n0 > 0 && na == 0) ? 1 : 0;
        if (!trig_st && !trig_iso) continue;
        bond_active[b] = BOND_BROKEN;
        if (bond_break_step[b] < 0) {
            bond_break_step[b] = step;
            bond_break_force[b] = bond_fn[b];
        }
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
        pp_state_on_bond_break(b, step);
        n_new++;
        if (trig_st) g_l3pfb_n_st++;
        else g_l3pfb_n_iso++;
    }
    free(n_alive);
    return n_new;
}

static void write_l3pfb_ledger(FILE *fp, int step, double t, int n_new_pf,
                              int contact_lost_step)
{
    PpContactEvalStats s;
    int b, n_pf_act = 0, n_pf_br = 0;
    double pe_pf = 0.0, ke = 0.0, max_stretch = 0.0;
    int i;
    if (!fp) return;
    pp_contact_eval_stats_copy(&s);
    for (i = 0; i < sphere_num; ++i) {
        double v;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v = sphere_vx[i] * sphere_vx[i] + sphere_vy[i] * sphere_vy[i]
            + sphere_vz[i] * sphere_vz[i];
        ke += 0.5 * sphere_mass[i] * v;
    }
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, st, pe, stretch;
        if (!l3pfb_is_pf(b)) continue;
        if (bond_active[b] == BOND_BROKEN) {
            n_pf_br++;
            continue;
        }
        if (bond_active[b] != BOND_ACTIVE) continue;
        n_pf_act++;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe = 0.5 * bond_kn[b] * st * st;
        pe_pf += pe;
        stretch = (bond_L0[b] > 1.0e-18) ? fabs(st) / bond_L0[b] : 0.0;
        if (stretch > max_stretch) max_stretch = stretch;
    }
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
            step, t, n_pf_act, n_pf_br, n_new_pf,
            g_l3pfb_n_st, g_l3pfb_n_iso, pe_pf, ke,
            s.max_rel, s.max_ov, contact_lost_step, max_stretch);
    fflush(fp);
}
#endif

#ifdef BR2_CONTACT_SYM_LEDGER
#define L3CSD_WIN_HI 3000
#define L3CSD_POLAR_Y 0.80
static void l3csd_dem_xstats(const PlateContactPairs *pairs,
                             double *xmin, double *xmax, double *xmean, int *n)
{
    int k;
    double sx = 0.0;
    *xmin = 1.0e300;
    *xmax = -1.0e300;
    *xmean = 0.0;
    *n = 0;
    if (!pairs) return;
    for (k = 0; k < pairs->n; ++k) {
        if (pairs->kind[k] != 1) continue;
        if (pairs->x[k] < *xmin) *xmin = pairs->x[k];
        if (pairs->x[k] > *xmax) *xmax = pairs->x[k];
        sx += pairs->x[k];
        (*n)++;
    }
    if (*n > 0) *xmean = sx / (double)(*n);
    if (*n == 0) {
        *xmin = 0.0;
        *xmax = 0.0;
    }
}

static void write_l3csd_polar_inventory(void)
{
    FILE *fp = br2_fopen("/report/polar_dem_inventory.csv", "w");
    FILE *sum;
    int i, n_top = 0, n_bot = 0, n_top_arc = 0, n_bot_arc = 0;
    int n_top_band = 0, n_bot_band = 0;
    double x_arc = RD * sin((double)BR2_P2_ALPHA_DEG * M_PI / 180.0);
    if (!fp) return;
    fprintf(fp, "sphere,x,y,y_over_Rd,in_arc,in_band,side\n");
    for (i = 0; i < sphere_num; ++i) {
        double yf, ax;
        const char *side;
        int in_arc, in_band;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        yf = fabs(sphere_y[i]) / RD;
        if (yf < L3CSD_POLAR_Y) continue;
        ax = fabs(sphere_x[i]);
        in_arc = (ax <= x_arc) ? 1 : 0;
        in_band = (ax <= BAND_HALF) ? 1 : 0;
        if (sphere_y[i] >= 0.0) {
            side = "top";
            n_top++;
            if (in_arc) n_top_arc++;
            if (in_band) n_top_band++;
        } else {
            side = "bot";
            n_bot++;
            if (in_arc) n_bot_arc++;
            if (in_band) n_bot_band++;
        }
        fprintf(fp, "%d,%.8e,%.8e,%.8e,%d,%d,%s\n",
                i, sphere_x[i], sphere_y[i], yf, in_arc, in_band, side);
    }
    fclose(fp);
    sum = br2_fopen("/report/polar_dem_summary.csv", "w");
    if (sum) {
        fprintf(sum, "item,value\n");
        fprintf(sum, "n_polar_free_top,%d\n", n_top);
        fprintf(sum, "n_polar_free_bot,%d\n", n_bot);
        fprintf(sum, "n_polar_top_in_arc,%d\n", n_top_arc);
        fprintf(sum, "n_polar_bot_in_arc,%d\n", n_bot_arc);
        fprintf(sum, "n_polar_top_in_band,%d\n", n_top_band);
        fprintf(sum, "n_polar_bot_in_band,%d\n", n_bot_band);
        fprintf(sum, "x_arc,%.8e\n", x_arc);
        fprintf(sum, "BAND_HALF,%.8e\n", BAND_HALF);
        fclose(sum);
    }
    printf("[L3CSD] polar FREE |y|/Rd>=%.2f top=%d bot=%d arc %d/%d band %d/%d\n",
           L3CSD_POLAR_Y, n_top, n_bot, n_top_arc, n_bot_arc,
           n_top_band, n_bot_band);
}

static void write_l3csd_ledger(FILE *fp, int step, double t,
                              const PlateContact *top, const PlateContact *bot,
                              const PlateContactPairs *tp, const PlateContactPairs *bp)
{
    double tx0, tx1, txm, bx0, bx1, bxm, Rt, Rb, ratio;
    int ntx, nbx, n_ff_br = 0, n_pf_br = 0, b;
    if (!fp || !top || !bot) return;
    l3csd_dem_xstats(tp, &tx0, &tx1, &txm, &ntx);
    l3csd_dem_xstats(bp, &bx0, &bx1, &bxm, &nbx);
    Rt = plate_contact_reaction_total(top);
    Rb = plate_contact_reaction_total(bot);
    ratio = (Rt > 1.0e-18) ? Rb / Rt : 0.0;
    for (b = 0; b < bond_num; ++b) {
        int code;
        if (bond_active[b] != BOND_BROKEN) continue;
        code = bond_type_code(bond_sphereA[b], bond_sphereB[b]);
        if (code == 2) n_ff_br++;
        else if (code == 1) n_pf_br++;
    }
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
            step, t,
            top->contacts_dem, bot->contacts_dem,
            top->contacts_fem, bot->contacts_fem,
            top->reaction_dem, bot->reaction_dem, Rt, Rb, ratio,
            top->max_pen_dem, bot->max_pen_dem,
            txm, tx0, tx1, bxm, bx0, bx1,
            n_ff_br, n_pf_br);
    fflush(fp);
}

static void write_l3csd_pair_dump(int step, double t,
                                  const PlateContactPairs *tp,
                                  const PlateContactPairs *bp,
                                  int top_id, int bot_id)
{
    char pbuf[80];
    FILE *fp;
    sprintf(pbuf, "/monitor/contact_pairs_%06d.csv", step);
    fp = br2_fopen(pbuf, "w");
    if (!fp) return;
    fprintf(fp, "step,time,plate,kind,x,y,z\n");
    write_plate_pairs(fp, step, t, tp, top_id, bot_id);
    write_plate_pairs(fp, step, t, bp, top_id, bot_id);
    fclose(fp);
}
#endif

#ifdef BR2_BPM_L3CSE
static double l3cse_max_pen_side(int top_side, double Cy, double alpha)
{
    double max_pen = -1.0e300;
    int i, any = 0;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, R, d, dy, ang, pen;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
        if (x < -BAND_HALF || x > BAND_HALF) continue;
        dy = y - Cy;
        if (top_side) {
            if (dy <= 0.0) continue;
            ang = atan2(fabs(x), dy);
        } else {
            if (dy >= 0.0) continue;
            ang = atan2(fabs(x), -dy);
        }
        if (ang > alpha + 1.0e-15) continue;
        d = sqrt(x * x + dy * dy);
        if (d < 1.0e-18) continue;
        pen = (d + R) - RD;
        if (!any || pen > max_pen) max_pen = pen;
        any = 1;
    }
    return any ? max_pen : 0.0;
}

static double l3cse_solve_cy(int top_side, double target, double alpha)
{
    double lo = -0.02, hi = 0.02, mid;
    int k;
    for (k = 0; k < 50; ++k) {
        double pen;
        mid = 0.5 * (lo + hi);
        pen = l3cse_max_pen_side(top_side, mid, alpha);
        if (top_side) {
            if (pen > target) lo = mid;
            else hi = mid;
        } else {
            if (pen > target) hi = mid;
            else lo = mid;
        }
    }
    return 0.5 * (lo + hi);
}

static void l3cse_seat_arc(PlateContact *top, PlateContact *bot)
{
    const double alpha = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
    double pen_t0, pen_b0, target, pen_t1, pen_b1;
    FILE *fp;
    if (!top || !bot) return;
    pen_t0 = l3cse_max_pen_side(1, 0.0, alpha);
    pen_b0 = l3cse_max_pen_side(0, 0.0, alpha);
    target = (pen_t0 < pen_b0) ? pen_t0 : pen_b0;
    top->arc_cy0 = l3cse_solve_cy(1, target, alpha);
    bot->arc_cy0 = l3cse_solve_cy(0, target, alpha);
    pen_t1 = l3cse_max_pen_side(1, top->arc_cy0, alpha);
    pen_b1 = l3cse_max_pen_side(0, bot->arc_cy0, alpha);
    printf("[L3CSE] Cy0_top=%.6e Cy0_bot=%.6e pen0=%.3e/%.3e target=%.3e "
           "pen_seat=%.3e/%.3e\n",
           top->arc_cy0, bot->arc_cy0, pen_t0, pen_b0, target, pen_t1, pen_b1);
    fp = br2_fopen("/report/arc_cy0_seat.csv", "w");
    if (!fp) return;
    fprintf(fp, "cy0_top,cy0_bot,pen_top0,pen_bot0,target,pen_top_seat,pen_bot_seat\n");
    fprintf(fp, "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
            top->arc_cy0, bot->arc_cy0, pen_t0, pen_b0, target, pen_t1, pen_b1);
    fclose(fp);
}
#endif

#ifdef BR2_BPM_L3KST
#define L3KST_WIN_HI 3000
#define L3KST_YFRAC 0.80
static double g_kst_max_absdu = 0.0;
static double g_kst_max_vsum = 0.0;
static double g_kst_ratio_1325 = -1.0;

static void write_l3kst_kin(FILE *fp, int step, double t,
                            const PlateContact *top, const PlateContact *bot,
                            double *u_top_prev, double *u_bot_prev)
{
    double ut, ub, aut, aub, du, vt, vb, vsum, Rt, Rb, ratio, pratio;
    double Cyt, Cyb;
    if (!fp || !top || !bot) return;
    ut = top->cur_offset;
    ub = bot->cur_offset;
    aut = fabs(ut);
    aub = fabs(ub);
    du = aut - aub;
    if (fabs(du) > g_kst_max_absdu) g_kst_max_absdu = fabs(du);
    if (step == 0) {
        vt = 0.0;
        vb = 0.0;
    } else {
        vt = (ut - *u_top_prev) / DT;
        vb = (ub - *u_bot_prev) / DT;
    }
    vsum = vt + vb;
    if (fabs(vsum) > g_kst_max_vsum) g_kst_max_vsum = fabs(vsum);
    *u_top_prev = ut;
    *u_bot_prev = ub;
    Cyt = plate_contact_arc_cy(top);
    Cyb = plate_contact_arc_cy(bot);
    Rt = plate_contact_reaction_total(top);
    Rb = plate_contact_reaction_total(bot);
    ratio = (Rt > 1.0e-18) ? Rb / Rt : 0.0;
    pratio = (Rb > 1.0e-18) ? Rt / Rb : 0.0;
    if (step == 1325) g_kst_ratio_1325 = pratio;
    fprintf(fp,
            "%d,%.8e,%.16e,%.16e,%.8e,%.8e,%.8e,%.8e,%.16e,%.16e,"
            "%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
            step, t, ut, ub, du, vt, vb, vsum, Cyt, Cyb,
            top->contacts_dem, bot->contacts_dem,
            top->contacts_fem, bot->contacts_fem,
            top->reaction_dem, bot->reaction_dem, Rt, Rb, ratio, pratio,
            top->max_pen_dem, bot->max_pen_dem);
    fflush(fp);
}

static void write_l3kst_strip(const char *tag, int step, double t)
{
    FILE *fp;
    int i, b, header;
    int n_free_up = 0, n_free_dn = 0;
    int n_free_strip_up = 0, n_free_strip_dn = 0;
    int n_proxy_up = 0, n_proxy_dn = 0;
    int n_ff_up = 0, n_ff_dn = 0, n_ff_cross = 0;
    int n_ff_strip_up = 0, n_ff_strip_dn = 0, n_ff_strip_cross = 0;
    int n_pf_up = 0, n_pf_dn = 0, n_pf_cross = 0;
    int n_pf_strip_up = 0, n_pf_strip_dn = 0;
    double ycut = L3KST_YFRAC * RD;
    int first_bid = -1, first_type = -1;
    double first_y = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        double y = sphere_y[i], x = sphere_x[i];
        int in = (fabs(y) < ycut);
        int strip = (fabs(x) <= BAND_HALF);
        int up = (y >= 0.0);
        if (!in) continue;
        if (sphere_motion_mode[i] == MOTION_FREE) {
            if (up) n_free_up++; else n_free_dn++;
            if (strip) {
                if (up) n_free_strip_up++; else n_free_strip_dn++;
            }
        } else if (sphere_motion_mode[i] == MOTION_PROXY) {
            if (up) n_proxy_up++; else n_proxy_dn++;
        }
    }
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        int code = bond_type_code(a, c);
        double ya = sphere_y[a], yc = sphere_y[c];
        double xa = sphere_x[a], xc = sphere_x[c];
        int ina = (fabs(ya) < ycut), inc = (fabs(yc) < ycut);
        int sa = (fabs(xa) <= BAND_HALF), scx = (fabs(xc) <= BAND_HALF);
        if (code == 2 && ina && inc) {
            if (ya >= 0.0 && yc >= 0.0) n_ff_up++;
            else if (ya < 0.0 && yc < 0.0) n_ff_dn++;
            else n_ff_cross++;
            if (sa && scx) {
                if (ya >= 0.0 && yc >= 0.0) n_ff_strip_up++;
                else if (ya < 0.0 && yc < 0.0) n_ff_strip_dn++;
                else n_ff_strip_cross++;
            }
        } else if (code == 1) {
            int fi = (sphere_motion_mode[a] == MOTION_FREE) ? a : c;
            int pi = (fi == a) ? c : a;
            double yf = sphere_y[fi], yp = sphere_y[pi];
            double xf = sphere_x[fi];
            if (fabs(yf) < ycut) {
                if (yf >= 0.0) n_pf_up++; else n_pf_dn++;
                if (yf * yp < 0.0) n_pf_cross++;
                if (fabs(xf) <= BAND_HALF) {
                    if (yf >= 0.0) n_pf_strip_up++; else n_pf_strip_dn++;
                }
            }
        }
        if (bond_active[b] == BOND_BROKEN && bond_break_step[b] == step) {
            if (first_bid < 0 || b < first_bid) {
                first_bid = b;
                first_type = code;
                first_y = 0.5 * (ya + yc);
            }
        }
    }
    header = (step == 0) ? 1 : 0;
    fp = br2_fopen("/report/strip_topo.csv", header ? "w" : "a");
    if (!fp) return;
    if (header)
        fprintf(fp,
                "tag,step,time,"
                "n_free_in_up,n_free_in_dn,n_free_strip_up,n_free_strip_dn,"
                "n_proxy_in_up,n_proxy_in_dn,"
                "n_ff_in_up,n_ff_in_dn,n_ff_in_cross,"
                "n_ff_strip_up,n_ff_strip_dn,n_ff_strip_cross,"
                "n_pf_in_up,n_pf_in_dn,n_pf_cross_y,"
                "n_pf_strip_up,n_pf_strip_dn,"
                "first_bond,first_type,first_y,first_y_over_Rd\n");
    fprintf(fp,
            "%s,%d,%.8e,"
            "%d,%d,%d,%d,%d,%d,"
            "%d,%d,%d,%d,%d,%d,"
            "%d,%d,%d,%d,%d,"
            "%d,%d,%.8e,%.8e\n",
            tag, step, t,
            n_free_up, n_free_dn, n_free_strip_up, n_free_strip_dn,
            n_proxy_up, n_proxy_dn,
            n_ff_up, n_ff_dn, n_ff_cross,
            n_ff_strip_up, n_ff_strip_dn, n_ff_strip_cross,
            n_pf_up, n_pf_dn, n_pf_cross,
            n_pf_strip_up, n_pf_strip_dn,
            first_bid, first_type, first_y,
            (RD > 0.0) ? first_y / RD : 0.0);
    fclose(fp);
    printf("[L3KST] %s step=%d free_in %d/%d strip %d/%d proxy %d/%d "
           "FF %d/%d/cross%d PF %d/%d/cross%d first_y=%.4e\n",
           tag, step, n_free_up, n_free_dn, n_free_strip_up, n_free_strip_dn,
           n_proxy_up, n_proxy_dn, n_ff_up, n_ff_dn, n_ff_cross,
           n_pf_up, n_pf_dn, n_pf_cross, first_y);
}
#endif

#ifdef BR2_BPM_L3PCF
#define L3PCF_LO 1000
#define L3PCF_HI 1400
#define L3PCF_CAP 64
typedef struct {
    int id;
    double x, y, R, d, pen, gap, fn;
} L3PcfHit;

static int l3pcf_in_sector(const PlateContact *p, double x, double y, double Cy)
{
    double dy = y - Cy, ang;
    if (p->normal_sign < 0) {
        if (dy <= 0.0) return 0;
        ang = atan2(fabs(x), dy);
    } else {
        if (dy >= 0.0) return 0;
        ang = atan2(fabs(x), -dy);
    }
    return (ang <= p->arc_alpha + 1.0e-15) ? 1 : 0;
}

static int l3pcf_collect(const PlateContact *p, L3PcfHit *out, int cap)
{
    int i, n = 0;
    double Cy, Rwall;
    if (!p || !out || cap < 1) return 0;
    Cy = plate_contact_arc_cy(p);
    Rwall = (p->arc_R > 0.0) ? p->arc_R : RD;
    for (i = 0; i < sphere_num && n < cap; ++i) {
        double x, y, R, d, pen, gap, fn;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
        if (x < p->x_lo || x > p->x_hi) continue;
        if (!l3pcf_in_sector(p, x, y, Cy)) continue;
        d = sqrt(x * x + (y - Cy) * (y - Cy));
        if (d < 1.0e-18) continue;
        pen = (d + R) - Rwall;
        gap = -pen;
        if (pen <= -p->gap_tol) continue;
        fn = p->kn * (pen + p->gap_tol);
        out[n].id = i;
        out[n].x = x;
        out[n].y = y;
        out[n].R = R;
        out[n].d = d;
        out[n].pen = pen;
        out[n].gap = gap;
        out[n].fn = fn;
        n++;
    }
    return n;
}

static void l3pcf_sort_fn(L3PcfHit *a, int n)
{
    int i, j;
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            if (a[j].fn > a[i].fn) {
                L3PcfHit tmp = a[i];
                a[i] = a[j];
                a[j] = tmp;
            }
        }
    }
}

static void write_l3pcf_step(FILE *fd_hits, FILE *fd_sum, FILE *fd_pairs,
                             int step, double t,
                             const PlateContact *top, const PlateContact *bot)
{
    L3PcfHit ht[L3PCF_CAP], hb[L3PCF_CAP];
    int nt, nb, i, j, used[L3PCF_CAP];
    double st = 0.0, sb = 0.0, mt = 0.0, mb = 0.0, pratio;
    nt = l3pcf_collect(top, ht, L3PCF_CAP);
    nb = l3pcf_collect(bot, hb, L3PCF_CAP);
    l3pcf_sort_fn(ht, nt);
    l3pcf_sort_fn(hb, nb);
    for (i = 0; i < nt; ++i) {
        st += ht[i].fn;
        if (ht[i].fn > mt) mt = ht[i].fn;
        if (fd_hits)
            fprintf(fd_hits,
                    "%d,%.8e,top,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, t, i + 1, ht[i].id, ht[i].x, ht[i].y, ht[i].R,
                    ht[i].pen, ht[i].gap, ht[i].fn);
    }
    for (i = 0; i < nb; ++i) {
        sb += hb[i].fn;
        if (hb[i].fn > mb) mb = hb[i].fn;
        if (fd_hits)
            fprintf(fd_hits,
                    "%d,%.8e,bot,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, t, i + 1, hb[i].id, hb[i].x, hb[i].y, hb[i].R,
                    hb[i].pen, hb[i].gap, hb[i].fn);
    }
    if (fd_hits) fflush(fd_hits);
    pratio = (sb > 1.0e-18) ? st / sb : 0.0;
    if (fd_sum) {
        fprintf(fd_sum,
                "%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, t, nt, nb, st, sb, mt, mb,
                (nt > 0) ? st / (double)nt : 0.0,
                (nb > 0) ? sb / (double)nb : 0.0,
                pratio, (st > 1.0e-18) ? sb / st : 0.0);
        fflush(fd_sum);
    }
    for (i = 0; i < nb; ++i) used[i] = 0;
    if (fd_pairs) {
        for (i = 0; i < nt; ++i) {
            int bj = -1;
            double best = 1.0e300;
            for (j = 0; j < nb; ++j) {
                double dx;
                if (used[j]) continue;
                dx = fabs(ht[i].x - hb[j].x);
                if (dx < best) { best = dx; bj = j; }
            }
            if (bj < 0) {
                fprintf(fd_pairs,
                        "%d,%.8e,%d,-1,%.8e,0,%.8e,0,%.8e,0,%.8e,0,unmatched_top\n",
                        step, t, ht[i].id, ht[i].x, ht[i].fn, ht[i].pen,
                        ht[i].fn);
                continue;
            }
            used[bj] = 1;
            fprintf(fd_pairs,
                    "%d,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,pair\n",
                    step, t, ht[i].id, hb[bj].id,
                    ht[i].x, hb[bj].x, ht[i].x - hb[bj].x,
                    ht[i].fn, hb[bj].fn,
                    (hb[bj].fn > 1.0e-18) ? ht[i].fn / hb[bj].fn : 0.0,
                    ht[i].pen, hb[bj].pen);
        }
        for (j = 0; j < nb; ++j) {
            if (used[j]) continue;
            fprintf(fd_pairs,
                    "%d,%.8e,-1,%d,0,%.8e,%.8e,0,%.8e,0,0,%.8e,unmatched_bot\n",
                    step, t, hb[j].id, hb[j].x, hb[j].x, hb[j].fn, hb[j].pen);
        }
        fflush(fd_pairs);
    }
    if (step == L3PCF_LO || step == 1325 || step == L3PCF_HI)
        printf("[L3PCF] step=%d n=%d/%d sumFn=%.4e/%.4e max=%.4e/%.4e "
               "P_top/P_bot=%.4f\n",
               step, nt, nb, st, sb, mt, mb, pratio);
}
#endif

#ifdef BR2_BPM_L3PCG
#define L3PCG_SNAP 1325
#define L3PCG_YFRAC 0.80
#define L3PCG_CAP 64
#define L3PCG_XMIRR_TOL (0.5 * SPACING)

typedef struct {
    int id, mode, zff, zpf, in_band, in_arc;
    double x, y, R, rho, gapc;
} L3PcgBall;

typedef struct {
    int id;
    double x, y, R, d, pen, gap, fn, rho;
    int zff, zpf, mode;
} L3PcgHit;

static void l3pcg_coord(int s, int *zff, int *zpf)
{
    int b;
    *zff = 0;
    *zpf = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, code;
        if (bond_active[b] == BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a != s && c != s) continue;
        code = bond_type_code(a, c);
        if (code == 2) (*zff)++;
        else if (code == 1) (*zpf)++;
    }
}

static void l3pcg_fill_ball(int i, L3PcgBall *o)
{
    double x, y, R, ax, x_arc;
    x = sphere_x[i];
    y = sphere_y[i];
    R = sphere_radius[i];
    ax = fabs(x);
    x_arc = RD * sin((double)BR2_P2_ALPHA_DEG * M_PI / 180.0);
    o->id = i;
    o->x = x;
    o->y = y;
    o->R = R;
    o->rho = sqrt(x * x + y * y) + R;
    o->gapc = RD - o->rho;
    o->mode = sphere_motion_mode[i];
    l3pcg_coord(i, &o->zff, &o->zpf);
    o->in_band = (ax <= BAND_HALF + 1.0e-15) ? 1 : 0;
    o->in_arc = (ax <= x_arc + 1.0e-15) ? 1 : 0;
}

static int l3pcg_collect_polar(L3PcgBall *out, int cap, int top_side)
{
    int i, n = 0;
    double ycut = L3PCG_YFRAC * RD;
    if (!out || cap < 1) return 0;
    for (i = 0; i < sphere_num && n < cap; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        if (fabs(sphere_y[i]) < ycut) continue;
        if (top_side && sphere_y[i] < 0.0) continue;
        if (!top_side && sphere_y[i] >= 0.0) continue;
        l3pcg_fill_ball(i, &out[n]);
        n++;
    }
    return n;
}

static int l3pcg_in_sector(const PlateContact *p, double x, double y, double Cy)
{
    double dy = y - Cy, ang;
    if (p->normal_sign < 0) {
        if (dy <= 0.0) return 0;
        ang = atan2(fabs(x), dy);
    } else {
        if (dy >= 0.0) return 0;
        ang = atan2(fabs(x), -dy);
    }
    return (ang <= p->arc_alpha + 1.0e-15) ? 1 : 0;
}

static int l3pcg_collect_hit(const PlateContact *p, L3PcgHit *out, int cap)
{
    int i, n = 0;
    double Cy, Rwall;
    if (!p || !out || cap < 1) return 0;
    Cy = plate_contact_arc_cy(p);
    Rwall = (p->arc_R > 0.0) ? p->arc_R : RD;
    for (i = 0; i < sphere_num && n < cap; ++i) {
        double x, y, R, d, pen, gap, fn;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
        if (x < p->x_lo || x > p->x_hi) continue;
        if (!l3pcg_in_sector(p, x, y, Cy)) continue;
        d = sqrt(x * x + (y - Cy) * (y - Cy));
        if (d < 1.0e-18) continue;
        pen = (d + R) - Rwall;
        gap = -pen;
        if (pen <= -p->gap_tol) continue;
        fn = p->kn * (pen + p->gap_tol);
        out[n].id = i;
        out[n].x = x;
        out[n].y = y;
        out[n].R = R;
        out[n].d = d;
        out[n].pen = pen;
        out[n].gap = gap;
        out[n].fn = fn;
        out[n].rho = sqrt(x * x + y * y) + R;
        out[n].mode = sphere_motion_mode[i];
        l3pcg_coord(i, &out[n].zff, &out[n].zpf);
        n++;
    }
    return n;
}

static void l3pcg_pair_xmirror(int nt, const double *xt,
                               int nb, const double *xb,
                               int *map_t2b, int *map_b2t)
{
    int used_t[L3PCG_CAP], used_b[L3PCG_CAP];
    int i, j;
    for (i = 0; i < nt; ++i) { used_t[i] = 0; map_t2b[i] = -1; }
    for (j = 0; j < nb; ++j) { used_b[j] = 0; map_b2t[j] = -1; }
    for (;;) {
        int bi = -1, bj = -1;
        double best = 1.0e300;
        for (i = 0; i < nt; ++i) {
            if (used_t[i]) continue;
            for (j = 0; j < nb; ++j) {
                double dxm;
                if (used_b[j]) continue;
                dxm = fabs(xt[i] + xb[j]);
                if (dxm < best) { best = dxm; bi = i; bj = j; }
            }
        }
        if (bi < 0 || best > L3PCG_XMIRR_TOL) break;
        used_t[bi] = 1;
        used_b[bj] = 1;
        map_t2b[bi] = bj;
        map_b2t[bj] = bi;
    }
}

static void write_l3pcg_t0(void)
{
    L3PcgBall top[L3PCG_CAP], bot[L3PCG_CAP];
    double xt[L3PCG_CAP], xb[L3PCG_CAP];
    int map_t2b[L3PCG_CAP], map_b2t[L3PCG_CAP];
    int nt, nb, i, j, n_pair = 0, n_ut = 0, n_ub = 0;
    int n_band_t = 0, n_band_b = 0;
    FILE *fe, *fx;
    double max_abs_dgap = 0.0, sum_dgap_band = 0.0;
    int n_dgap_band = 0;

    nt = l3pcg_collect_polar(top, L3PCG_CAP, 1);
    nb = l3pcg_collect_polar(bot, L3PCG_CAP, 0);
    fe = br2_fopen("/report/polar_envelope_t0.csv", "w");
    if (fe) {
        fprintf(fe, "id,side,x,y,R,rho,gap_circle,mode,zff,zpf,in_band,in_arc\n");
        for (i = 0; i < nt; ++i) {
            if (top[i].in_band) n_band_t++;
            fprintf(fe, "%d,top,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%d\n",
                    top[i].id, top[i].x, top[i].y, top[i].R, top[i].rho,
                    top[i].gapc, top[i].mode, top[i].zff, top[i].zpf,
                    top[i].in_band, top[i].in_arc);
        }
        for (i = 0; i < nb; ++i) {
            if (bot[i].in_band) n_band_b++;
            fprintf(fe, "%d,bot,%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d,%d,%d,%d\n",
                    bot[i].id, bot[i].x, bot[i].y, bot[i].R, bot[i].rho,
                    bot[i].gapc, bot[i].mode, bot[i].zff, bot[i].zpf,
                    bot[i].in_band, bot[i].in_arc);
        }
        fclose(fe);
    }
    for (i = 0; i < nt; ++i) xt[i] = top[i].x;
    for (i = 0; i < nb; ++i) xb[i] = bot[i].x;
    l3pcg_pair_xmirror(nt, xt, nb, xb, map_t2b, map_b2t);
    fx = br2_fopen("/report/polar_xmirror_t0.csv", "w");
    if (fx)
        fprintf(fx,
                "tag,id_top,id_bot,x_top,x_bot,x_mirror_err,"
                "R_top,R_bot,rho_top,rho_bot,gapc_top,gapc_bot,dgapc,"
                "zff_top,zff_bot,zpf_top,zpf_bot,in_band_top,in_band_bot\n");
    for (i = 0; i < nt; ++i) {
        int bj = map_t2b[i];
        if (bj < 0) {
            n_ut++;
            if (fx)
                fprintf(fx,
                        "unmatched_top,%d,-1,%.8e,0,%.8e,"
                        "%.8e,0,%.8e,0,%.8e,0,%.8e,"
                        "%d,0,%d,0,%d,0\n",
                        top[i].id, top[i].x, top[i].x,
                        top[i].R, top[i].rho, top[i].gapc, top[i].gapc,
                        top[i].zff, top[i].zpf, top[i].in_band);
            continue;
        }
        {
            double err = top[i].x + bot[bj].x;
            double dgap = top[i].gapc - bot[bj].gapc;
            n_pair++;
            if (fabs(dgap) > max_abs_dgap) max_abs_dgap = fabs(dgap);
            if (top[i].in_band && bot[bj].in_band) {
                sum_dgap_band += dgap;
                n_dgap_band++;
            }
            if (fx)
                fprintf(fx,
                        "pair,%d,%d,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%d,%d,%d,%d,%d,%d\n",
                        top[i].id, bot[bj].id, top[i].x, bot[bj].x, err,
                        top[i].R, bot[bj].R, top[i].rho, bot[bj].rho,
                        top[i].gapc, bot[bj].gapc, dgap,
                        top[i].zff, bot[bj].zff, top[i].zpf, bot[bj].zpf,
                        top[i].in_band, bot[bj].in_band);
        }
    }
    for (j = 0; j < nb; ++j) {
        if (map_b2t[j] >= 0) continue;
        n_ub++;
        if (fx)
            fprintf(fx,
                    "unmatched_bot,-1,%d,0,%.8e,%.8e,"
                    "0,%.8e,0,%.8e,0,%.8e,%.8e,"
                    "0,%d,0,%d,0,%d\n",
                    bot[j].id, bot[j].x, bot[j].x,
                    bot[j].R, bot[j].rho, bot[j].gapc, -bot[j].gapc,
                    bot[j].zff, bot[j].zpf, bot[j].in_band);
    }
    if (fx) fclose(fx);
    printf("[L3PCG] t0 polar FREE |y|>=%.2fRd top=%d bot=%d band %d/%d "
           "xmirror pair=%d unmatched %d/%d max_|dgapc|=%.4e mean_dgapc_band=%.4e\n",
           L3PCG_YFRAC, nt, nb, n_band_t, n_band_b, n_pair, n_ut, n_ub,
           max_abs_dgap,
           (n_dgap_band > 0) ? sum_dgap_band / (double)n_dgap_band : 0.0);
}

static void write_l3pcg_contact(int step, double t,
                                const PlateContact *topp, const PlateContact *botp)
{
    L3PcgHit ht[L3PCG_CAP], hb[L3PCG_CAP];
    double xt[L3PCG_CAP], xb[L3PCG_CAP];
    int map_t2b[L3PCG_CAP], map_b2t[L3PCG_CAP];
    int nt, nb, i, j, n_pair = 0;
    double st = 0.0, sb = 0.0, dP, attrib = 0.0;
    FILE *fc, *fa;
    char pbuf[80];

    nt = l3pcg_collect_hit(topp, ht, L3PCG_CAP);
    nb = l3pcg_collect_hit(botp, hb, L3PCG_CAP);
    for (i = 0; i < nt; ++i) { xt[i] = ht[i].x; st += ht[i].fn; }
    for (i = 0; i < nb; ++i) { xb[i] = hb[i].x; sb += hb[i].fn; }
    dP = st - sb;
    l3pcg_pair_xmirror(nt, xt, nb, xb, map_t2b, map_b2t);

    sprintf(pbuf, "/monitor/contact_xmirror_%06d.csv", step);
    fc = br2_fopen(pbuf, "w");
    if (fc)
        fprintf(fc,
                "tag,id_top,id_bot,x_top,x_bot,x_mirror_err,"
                "y_top,y_bot,R_top,R_bot,rho_top,rho_bot,"
                "pen_top,pen_bot,dpen,fn_top,fn_bot,dFn,"
                "zff_top,zff_bot,zpf_top,zpf_bot\n");
    fa = br2_fopen("/report/deltaP_attribution.csv", "w");
    if (fa)
        fprintf(fa,
                "tag,id_top,id_bot,x_top,x_bot,x_mirror_err,"
                "fn_top,fn_bot,dFn,pen_top,pen_bot,dpen,frac_of_deltaP,"
                "R_top,R_bot,zff_top,zff_bot,zpf_top,zpf_bot\n");

    for (i = 0; i < nt; ++i) {
        int bj = map_t2b[i];
        if (bj < 0) {
            attrib += ht[i].fn;
            if (fc)
                fprintf(fc,
                        "unmatched_top,%d,-1,%.8e,0,%.8e,"
                        "%.8e,0,%.8e,0,%.8e,0,"
                        "%.8e,0,%.8e,%.8e,0,%.8e,"
                        "%d,0,%d,0\n",
                        ht[i].id, ht[i].x, ht[i].x,
                        ht[i].y, ht[i].R, ht[i].rho,
                        ht[i].pen, ht[i].pen, ht[i].fn, ht[i].fn,
                        ht[i].zff, ht[i].zpf);
            if (fa)
                fprintf(fa,
                        "unmatched_top,%d,-1,%.8e,0,%.8e,"
                        "%.8e,0,%.8e,%.8e,0,%.8e,%.8e,"
                        "%.8e,0,%d,0,%d,0\n",
                        ht[i].id, ht[i].x, ht[i].x,
                        ht[i].fn, ht[i].fn, ht[i].pen, ht[i].pen,
                        (fabs(dP) > 1.0e-18) ? ht[i].fn / dP : 0.0,
                        ht[i].R, ht[i].zff, ht[i].zpf);
            printf("[L3PCG] unmatched_top id=%d x=%.4e Fn=%.1f pen=%.3e "
                   "Zff=%d Zpf=%d R=%.4e\n",
                   ht[i].id, ht[i].x, ht[i].fn, ht[i].pen,
                   ht[i].zff, ht[i].zpf, ht[i].R);
            continue;
        }
        {
            double err = ht[i].x + hb[bj].x;
            double dFn = ht[i].fn - hb[bj].fn;
            double dpen = ht[i].pen - hb[bj].pen;
            n_pair++;
            attrib += dFn;
            if (fc)
                fprintf(fc,
                        "pair,%d,%d,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%d,%d,%d,%d\n",
                        ht[i].id, hb[bj].id, ht[i].x, hb[bj].x, err,
                        ht[i].y, hb[bj].y, ht[i].R, hb[bj].R,
                        ht[i].rho, hb[bj].rho,
                        ht[i].pen, hb[bj].pen, dpen,
                        ht[i].fn, hb[bj].fn, dFn,
                        ht[i].zff, hb[bj].zff, ht[i].zpf, hb[bj].zpf);
            if (fa)
                fprintf(fa,
                        "pair,%d,%d,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                        "%.8e,%.8e,%d,%d,%d,%d\n",
                        ht[i].id, hb[bj].id, ht[i].x, hb[bj].x, err,
                        ht[i].fn, hb[bj].fn, dFn, ht[i].pen, hb[bj].pen, dpen,
                        (fabs(dP) > 1.0e-18) ? dFn / dP : 0.0,
                        ht[i].R, hb[bj].R,
                        ht[i].zff, hb[bj].zff, ht[i].zpf, hb[bj].zpf);
            printf("[L3PCG] pair T%d(x=%.4e Fn=%.1f pen=%.3e) "
                   "B%d(x=%.4e Fn=%.1f pen=%.3e) "
                   "|x+x|=%.3e dFn=%.1f frac=%.3f\n",
                   ht[i].id, ht[i].x, ht[i].fn, ht[i].pen,
                   hb[bj].id, hb[bj].x, hb[bj].fn, hb[bj].pen,
                   fabs(err), dFn,
                   (fabs(dP) > 1.0e-18) ? dFn / dP : 0.0);
        }
    }
    for (j = 0; j < nb; ++j) {
        double dFn;
        if (map_b2t[j] >= 0) continue;
        dFn = -hb[j].fn;
        attrib += dFn;
        if (fc)
            fprintf(fc,
                    "unmatched_bot,-1,%d,0,%.8e,%.8e,"
                    "0,%.8e,0,%.8e,0,%.8e,"
                    "0,%.8e,%.8e,0,%.8e,%.8e,"
                    "0,%d,0,%d\n",
                    hb[j].id, hb[j].x, hb[j].x,
                    hb[j].y, hb[j].R, hb[j].rho,
                    hb[j].pen, -hb[j].pen, hb[j].fn, dFn,
                    hb[j].zff, hb[j].zpf);
        if (fa)
            fprintf(fa,
                    "unmatched_bot,-1,%d,0,%.8e,%.8e,"
                    "0,%.8e,%.8e,0,%.8e,%.8e,%.8e,"
                    "0,%.8e,0,%d,0,%d\n",
                    hb[j].id, hb[j].x, hb[j].x,
                    hb[j].fn, dFn, hb[j].pen, -hb[j].pen,
                    (fabs(dP) > 1.0e-18) ? dFn / dP : 0.0,
                    hb[j].R, hb[j].zff, hb[j].zpf);
        printf("[L3PCG] unmatched_bot id=%d x=%.4e Fn=%.1f pen=%.3e "
               "Zff=%d Zpf=%d R=%.4e\n",
               hb[j].id, hb[j].x, hb[j].fn, hb[j].pen,
               hb[j].zff, hb[j].zpf, hb[j].R);
    }
    if (fc) fclose(fc);
    if (fa) {
        fprintf(fa,
                "TOTAL,-1,-1,0,0,0,%.8e,%.8e,%.8e,0,0,0,1,0,0,0,0,0,0\n",
                st, sb, dP);
        fclose(fa);
    }
    printf("[L3PCG] step=%d n=%d/%d pair=%d sumFn=%.4e/%.4e dP=%.4e "
           "attrib=%.4e P_top/P_bot=%.4f\n",
           step, nt, nb, n_pair, st, sb, dP, attrib,
           (sb > 1.0e-18) ? st / sb : 0.0);
}
#endif

#ifdef BR2_BPM_L3MAP
#define L3MAP_SNAP 1325
#define L3MAP_YFRAC 0.80
#define L3MAP_CAP 64
#define L3MAP_NQ 101
#define L3MAP_HULL_EPS 1.0e-4

typedef struct {
    int id;
    double x, y, R, theta, gapc, pen, Fu, Fh, Su, Sh;
} L3MapBall;

static int l3map_in_sector(double x, double y, double Cy, int top_side,
                           double alpha)
{
    double dy = y - Cy, ang;
    if (top_side) {
        if (dy <= 0.0) return 0;
        ang = atan2(fabs(x), dy);
    } else {
        if (dy >= 0.0) return 0;
        ang = atan2(fabs(x), -dy);
    }
    return (ang <= alpha + 1.0e-15) ? 1 : 0;
}

static double l3map_theta(double x, double y, double Cy, int top_side)
{
    double dy = y - Cy;
    if (top_side) return atan2(x, dy);
    return atan2(x, -dy);
}

static double l3map_alpha(const PlateContact *p)
{
    double a_arc, a_band;
    a_arc = p ? p->arc_alpha : ((double)BR2_P2_ALPHA_DEG * M_PI / 180.0);
    a_band = (BAND_HALF < RD) ? asin(BAND_HALF / RD) : a_arc;
    return (a_arc < a_band) ? a_arc : a_band;
}

static double l3map_kernel(double dth, double h)
{
    double a = fabs(dth);
    if (a >= h) return 0.0;
    return 1.0 - a / h;
}

static int l3map_fill_one(int i, int top_side, double Cy, double Rwall,
                          double alpha, L3MapBall *o)
{
    double x, y, R, d;
    x = sphere_x[i];
    y = sphere_y[i];
    R = sphere_radius[i];
    if (sphere_motion_mode[i] != MOTION_FREE) return 0;
    if (x < -BAND_HALF || x > BAND_HALF) return 0;
    if (!l3map_in_sector(x, y, Cy, top_side, alpha)) return 0;
    d = sqrt(x * x + (y - Cy) * (y - Cy));
    if (d < 1.0e-18) return 0;
    o->id = i;
    o->x = x;
    o->y = y;
    o->R = R;
    o->theta = l3map_theta(x, y, Cy, top_side);
    o->gapc = RD - (sqrt(x * x + y * y) + R);
    o->pen = (d + R) - Rwall;
    o->Fu = o->Fh = o->Su = o->Sh = 0.0;
    return 1;
}

static int l3map_collect_polar(int top_side, double Cy, double Rwall,
                               double alpha, L3MapBall *out, int cap)
{
    int i, n = 0;
    double ycut = L3MAP_YFRAC * RD;
    for (i = 0; i < sphere_num && n < cap; ++i) {
        L3MapBall b;
        if (top_side && sphere_y[i] < 0.0) continue;
        if (!top_side && sphere_y[i] >= 0.0) continue;
        if (fabs(sphere_y[i]) < ycut) continue;
        if (!l3map_fill_one(i, top_side, Cy, Rwall, alpha, &b)) continue;
        out[n++] = b;
    }
    return n;
}

static int l3map_collect_hull(int top_side, double Cy, double Rwall,
                              double alpha, L3MapBall *out, int cap)
{
    int i, n = 0;
    for (i = 0; i < sphere_num && n < cap; ++i) {
        L3MapBall b;
        if (top_side && sphere_y[i] < 0.0) continue;
        if (!top_side && sphere_y[i] >= 0.0) continue;
        if (!l3map_fill_one(i, top_side, Cy, Rwall, alpha, &b)) continue;
        if (b.gapc >= L3MAP_HULL_EPS) continue;
        out[n++] = b;
    }
    return n;
}

static int l3map_collect_xbin(int top_side, double Cy, double Rwall,
                              double alpha, L3MapBall *out, int cap)
{
    int i, nbin, b, n = 0;
    int best[L3MAP_CAP];
    double best_gap[L3MAP_CAP];
    double width;
    nbin = (int)ceil(2.0 * BAND_HALF / SPACING);
    if (nbin < 1) nbin = 1;
    if (nbin > L3MAP_CAP) nbin = L3MAP_CAP;
    width = 2.0 * BAND_HALF / (double)nbin;
    for (b = 0; b < nbin; ++b) {
        best[b] = -1;
        best_gap[b] = 1.0e300;
    }
    for (i = 0; i < sphere_num; ++i) {
        L3MapBall tmp;
        int ib;
        if (top_side && sphere_y[i] < 0.0) continue;
        if (!top_side && sphere_y[i] >= 0.0) continue;
        if (!l3map_fill_one(i, top_side, Cy, Rwall, alpha, &tmp)) continue;
        ib = (int)floor((tmp.x + BAND_HALF) / width);
        if (ib < 0) ib = 0;
        if (ib >= nbin) ib = nbin - 1;
        if (tmp.gapc < best_gap[ib]) {
            best_gap[ib] = tmp.gapc;
            best[ib] = i;
        }
    }
    for (b = 0; b < nbin && n < cap; ++b) {
        if (best[b] < 0) continue;
        if (!l3map_fill_one(best[b], top_side, Cy, Rwall, alpha, &out[n]))
            continue;
        n++;
    }
    return n;
}

static void l3map_project(L3MapBall *a, int n, double alpha, double kn,
                          double uabs)
{
    int q, i;
    double h, dth, p0, th, su, sh, ksum, k, psi, dl;
    if (n < 1 || alpha <= 0.0) return;
    h = SPACING / RD;
    dth = 2.0 * alpha / (double)(L3MAP_NQ - 1);
    p0 = kn * uabs / RD;
    for (i = 0; i < n; ++i)
        a[i].Fu = a[i].Fh = a[i].Su = a[i].Sh = 0.0;
    for (q = 0; q < L3MAP_NQ; ++q) {
        th = -alpha + (double)q * dth;
        su = 1.0;
        sh = 1.0 - (th / alpha) * (th / alpha);
        sh = (sh > 0.0) ? sqrt(sh) : 0.0;
        ksum = 0.0;
        for (i = 0; i < n; ++i)
            ksum += l3map_kernel(th - a[i].theta, h);
        if (ksum < 1.0e-18) continue;
        dl = RD * dth;
        for (i = 0; i < n; ++i) {
            k = l3map_kernel(th - a[i].theta, h);
            if (k <= 0.0) continue;
            psi = k / ksum;
            a[i].Fu += p0 * su * psi * dl;
            a[i].Fh += p0 * sh * psi * dl;
            a[i].Su += su * psi * dl;
            a[i].Sh += sh * psi * dl;
        }
    }
}

static void l3map_side_stats(const L3MapBall *a, int n, int use_hertz,
                             double *P, double *mono, double *sumxF,
                             int *nload)
{
    int i, nl = 0;
    double s = 0.0, mx = 0.0, sx = 0.0, f;
    for (i = 0; i < n; ++i) {
        f = use_hertz ? a[i].Fh : a[i].Fu;
        if (f <= 1.0e-18) continue;
        nl++;
        s += f;
        sx += a[i].x * f;
        if (f > mx) mx = f;
    }
    *P = s;
    *sumxF = sx;
    *nload = nl;
    *mono = (nl > 0 && s > 1.0e-18) ? mx / (s / (double)nl) : 0.0;
}

static void l3map_side_shape(const L3MapBall *a, int n, int use_hertz,
                             double *Ps)
{
    int i;
    double s = 0.0, f;
    for (i = 0; i < n; ++i) {
        f = use_hertz ? a[i].Sh : a[i].Su;
        s += f;
    }
    *Ps = s;
}

static void l3map_write_roster(FILE *fp, const char *setname, const char *side,
                               const L3MapBall *a, int n)
{
    int i;
    if (!fp) return;
    for (i = 0; i < n; ++i)
        fprintf(fp,
                "%s,%s,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                setname, side, a[i].id, a[i].x, a[i].y, a[i].R, a[i].theta,
                a[i].gapc, a[i].pen, a[i].Fu, a[i].Fh, a[i].Su, a[i].Sh);
}

static void l3map_write_sum_row(FILE *fp, int step, const char *setname,
                                const char *shape, int nt, int nb,
                                const L3MapBall *top, const L3MapBall *bot,
                                int use_hertz)
{
    double Pt, Pb, mt, mb, xt, xb, Pst, Psb, pr, psr;
    int nlt, nlb;
    if (!fp) return;
    l3map_side_stats(top, nt, use_hertz, &Pt, &mt, &xt, &nlt);
    l3map_side_stats(bot, nb, use_hertz, &Pb, &mb, &xb, &nlb);
    l3map_side_shape(top, nt, use_hertz, &Pst);
    l3map_side_shape(bot, nb, use_hertz, &Psb);
    pr = (Pb > 1.0e-18) ? Pt / Pb : 0.0;
    psr = (Psb > 1.0e-18) ? Pst / Psb : 0.0;
    fprintf(fp,
            "%d,%s,%s,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e,%.8e\n",
            step, setname, shape, nt, nb, nlt, nlb, Pt, Pb, pr, mt, mb,
            xt, xb, Pst, Psb, psr);
}

static void l3map_print_row(int step, const char *setname, const char *shape,
                            int nt, int nb, const L3MapBall *top,
                            const L3MapBall *bot, int use_hertz)
{
    double Pt, Pb, mt, mb, xt, xb, Pst, Psb;
    int nlt, nlb;
    l3map_side_stats(top, nt, use_hertz, &Pt, &mt, &xt, &nlt);
    l3map_side_stats(bot, nb, use_hertz, &Pb, &mb, &xb, &nlb);
    l3map_side_shape(top, nt, use_hertz, &Pst);
    l3map_side_shape(bot, nb, use_hertz, &Psb);
    printf("[L3MAP] step=%d set=%s shape=%s n=%d/%d nload=%d/%d "
           "P=%.4e/%.4e ratio=%.4f mono=%.3f/%.3f sumxF=%.4e/%.4e "
           "shapeP=%.4e/%.4e sratio=%.4f\n",
           step, setname, shape, nt, nb, nlt, nlb, Pt, Pb,
           (Pb > 1.0e-18) ? Pt / Pb : 0.0, mt, mb, xt, xb, Pst, Psb,
           (Psb > 1.0e-18) ? Pst / Psb : 0.0);
}

static void l3map_write_geom_baseline(FILE *fp_sum, FILE *fp_ros, int step,
                                      const PlateContact *topp,
                                      const PlateContact *botp)
{
    L3MapBall ht[L3MAP_CAP], hb[L3MAP_CAP];
    int nt = 0, nb = 0, i;
    double Cy, Rwall, alpha, kn, Pt = 0.0, Pb = 0.0, xt = 0.0, xb = 0.0;
    double mt = 0.0, mb = 0.0;
    int nlt = 0, nlb = 0;
    if (!topp || !botp) return;
    alpha = l3map_alpha(topp);
    kn = topp->kn;
    Cy = plate_contact_arc_cy(topp);
    Rwall = (topp->arc_R > 0.0) ? topp->arc_R : RD;
    for (i = 0; i < sphere_num && nt < L3MAP_CAP; ++i) {
        L3MapBall b;
        if (sphere_y[i] < 0.0) continue;
        if (!l3map_fill_one(i, 1, Cy, Rwall, alpha, &b)) continue;
        if (b.pen <= -topp->gap_tol) continue;
        b.Fu = kn * (b.pen + topp->gap_tol);
        b.Fh = b.Fu;
        ht[nt++] = b;
        Pt += b.Fu;
        xt += b.x * b.Fu;
        if (b.Fu > mt) mt = b.Fu;
        nlt++;
    }
    Cy = plate_contact_arc_cy(botp);
    Rwall = (botp->arc_R > 0.0) ? botp->arc_R : RD;
    alpha = l3map_alpha(botp);
    kn = botp->kn;
    for (i = 0; i < sphere_num && nb < L3MAP_CAP; ++i) {
        L3MapBall b;
        if (sphere_y[i] >= 0.0) continue;
        if (!l3map_fill_one(i, 0, Cy, Rwall, alpha, &b)) continue;
        if (b.pen <= -botp->gap_tol) continue;
        b.Fu = kn * (b.pen + botp->gap_tol);
        b.Fh = b.Fu;
        hb[nb++] = b;
        Pb += b.Fu;
        xb += b.x * b.Fu;
        if (b.Fu > mb) mb = b.Fu;
        nlb++;
    }
    l3map_write_roster(fp_ros, "geom", "top", ht, nt);
    l3map_write_roster(fp_ros, "geom", "bot", hb, nb);
    if (fp_sum)
        fprintf(fp_sum,
                "%d,geom,penalty,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                "%.8e,%.8e,0,0,0\n",
                step, nt, nb, nlt, nlb, Pt, Pb,
                (Pb > 1.0e-18) ? Pt / Pb : 0.0,
                (nlt > 0 && Pt > 1.0e-18) ? mt / (Pt / (double)nlt) : 0.0,
                (nlb > 0 && Pb > 1.0e-18) ? mb / (Pb / (double)nlb) : 0.0,
                xt, xb);
    printf("[L3MAP] step=%d set=geom shape=penalty n=%d/%d "
           "P=%.4e/%.4e ratio=%.4f mono=%.3f/%.3f sumxF=%.4e/%.4e\n",
           step, nt, nb, Pt, Pb, (Pb > 1.0e-18) ? Pt / Pb : 0.0,
           (nlt > 0 && Pt > 1.0e-18) ? mt / (Pt / (double)nlt) : 0.0,
           (nlb > 0 && Pb > 1.0e-18) ? mb / (Pb / (double)nlb) : 0.0,
           xt, xb);
}

static void write_l3map_step(FILE *fd_sum, int step, double t,
                             const PlateContact *topp, const PlateContact *botp)
{
    L3MapBall tpol[L3MAP_CAP], bpol[L3MAP_CAP];
    L3MapBall tbin[L3MAP_CAP], bbin[L3MAP_CAP];
    L3MapBall thul[L3MAP_CAP], bhul[L3MAP_CAP];
    int nt, nb;
    double Cyt, Cyb, Rwt, Rwb, at, ab, kn, ut, ub;
    char pbuf[80];
    FILE *fr;
    (void)t;
    Cyt = topp ? plate_contact_arc_cy(topp) : 0.0;
    Cyb = botp ? plate_contact_arc_cy(botp) : 0.0;
    Rwt = (topp && topp->arc_R > 0.0) ? topp->arc_R : RD;
    Rwb = (botp && botp->arc_R > 0.0) ? botp->arc_R : RD;
    at = l3map_alpha(topp);
    ab = l3map_alpha(botp);
    kn = topp ? topp->kn : (60.0e9 * SPACING);
    ut = topp ? fabs(topp->cur_offset) : 0.0;
    ub = botp ? fabs(botp->cur_offset) : 0.0;

    sprintf(pbuf, "/report/map_roster_%06d.csv", step);
    fr = br2_fopen(pbuf, "w");
    if (fr)
        fprintf(fr, "set,side,id,x,y,R,theta,gap_circle,pen,F_uniform,F_hertz,"
                    "S_uniform,S_hertz\n");

    nt = l3map_collect_polar(1, Cyt, Rwt, at, tpol, L3MAP_CAP);
    nb = l3map_collect_polar(0, Cyb, Rwb, ab, bpol, L3MAP_CAP);
    l3map_project(tpol, nt, at, kn, ut);
    l3map_project(bpol, nb, ab, kn, ub);
    l3map_write_roster(fr, "polar", "top", tpol, nt);
    l3map_write_roster(fr, "polar", "bot", bpol, nb);
    l3map_write_sum_row(fd_sum, step, "polar", "uniform", nt, nb, tpol, bpol, 0);
    l3map_write_sum_row(fd_sum, step, "polar", "hertz", nt, nb, tpol, bpol, 1);
    l3map_print_row(step, "polar", "uniform", nt, nb, tpol, bpol, 0);
    l3map_print_row(step, "polar", "hertz", nt, nb, tpol, bpol, 1);

    nt = l3map_collect_xbin(1, Cyt, Rwt, at, tbin, L3MAP_CAP);
    nb = l3map_collect_xbin(0, Cyb, Rwb, ab, bbin, L3MAP_CAP);
    l3map_project(tbin, nt, at, kn, ut);
    l3map_project(bbin, nb, ab, kn, ub);
    l3map_write_roster(fr, "xbin", "top", tbin, nt);
    l3map_write_roster(fr, "xbin", "bot", bbin, nb);
    l3map_write_sum_row(fd_sum, step, "xbin", "uniform", nt, nb, tbin, bbin, 0);
    l3map_write_sum_row(fd_sum, step, "xbin", "hertz", nt, nb, tbin, bbin, 1);
    l3map_print_row(step, "xbin", "uniform", nt, nb, tbin, bbin, 0);
    l3map_print_row(step, "xbin", "hertz", nt, nb, tbin, bbin, 1);

    nt = l3map_collect_hull(1, Cyt, Rwt, at, thul, L3MAP_CAP);
    nb = l3map_collect_hull(0, Cyb, Rwb, ab, bhul, L3MAP_CAP);
    l3map_project(thul, nt, at, kn, ut);
    l3map_project(bhul, nb, ab, kn, ub);
    l3map_write_roster(fr, "hull", "top", thul, nt);
    l3map_write_roster(fr, "hull", "bot", bhul, nb);
    l3map_write_sum_row(fd_sum, step, "hull", "uniform", nt, nb, thul, bhul, 0);
    l3map_write_sum_row(fd_sum, step, "hull", "hertz", nt, nb, thul, bhul, 1);
    l3map_print_row(step, "hull", "uniform", nt, nb, thul, bhul, 0);
    l3map_print_row(step, "hull", "hertz", nt, nb, thul, bhul, 1);

    if (step == L3MAP_SNAP)
        l3map_write_geom_baseline(fd_sum, fr, step, topp, botp);
    if (fr) fclose(fr);
    if (fd_sum) fflush(fd_sum);
}
#endif

#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
#ifdef BR2_BPM_L3XBC
/* Extended crack-path window; L3XBH short gate stays at 4000. */
#define L3XBH_WIN_HI 20000
#else
#define L3XBH_WIN_HI 4000
#endif
static void write_l3xbh_hits(int step, const PlateContact *top,
                             const PlateContact *bot)
{
    char pbuf[80];
    FILE *fp;
    int k;
    sprintf(pbuf, "/report/mapx_hits_%06d.csv", step);
    fp = br2_fopen(pbuf, "w");
    if (!fp) return;
    fprintf(fp, "plate,rank,id,x,y,R,gap_circle,fn\n");
    for (k = 0; k < top->dem_map_n; ++k) {
        int id = top->dem_map_id[k];
        double x = sphere_x[id], y = sphere_y[id], R = sphere_radius[id];
        fprintf(fp, "top,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                k + 1, id, x, y, R, RD - (sqrt(x * x + y * y) + R),
                top->dem_map_fn[k]);
    }
    for (k = 0; k < bot->dem_map_n; ++k) {
        int id = bot->dem_map_id[k];
        double x = sphere_x[id], y = sphere_y[id], R = sphere_radius[id];
        fprintf(fp, "bot,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                k + 1, id, x, y, R, RD - (sqrt(x * x + y * y) + R),
                bot->dem_map_fn[k]);
    }
    fclose(fp);
}

static void write_l3xbh_bins(int step, const PlateContact *top,
                             const PlateContact *bot)
{
    char pbuf[80];
    FILE *fp;
    int k;
    sprintf(pbuf, "/report/mapx_bins_%06d.csv", step);
    fp = br2_fopen(pbuf, "w");
    if (!fp) return;
    fprintf(fp,
            "plate,bin,x_center,valid,fn_raw,fn_eff,xf_raw,xf_eff,fn_loss,xf_loss\n");
    for (k = 0; k < top->dem_map_bin_n; ++k) {
        double loss = top->dem_map_bin_fn_raw[k] - top->dem_map_bin_fn_eff[k];
        double xfl = top->dem_map_bin_xf_raw[k] - top->dem_map_bin_xf_eff[k];
        fprintf(fp, "top,%d,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                k, top->dem_map_bin_x[k], top->dem_map_bin_valid[k],
                top->dem_map_bin_fn_raw[k], top->dem_map_bin_fn_eff[k],
                top->dem_map_bin_xf_raw[k], top->dem_map_bin_xf_eff[k], loss, xfl);
    }
    for (k = 0; k < bot->dem_map_bin_n; ++k) {
        double loss = bot->dem_map_bin_fn_raw[k] - bot->dem_map_bin_fn_eff[k];
        double xfl = bot->dem_map_bin_xf_raw[k] - bot->dem_map_bin_xf_eff[k];
        fprintf(fp, "bot,%d,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                k, bot->dem_map_bin_x[k], bot->dem_map_bin_valid[k],
                bot->dem_map_bin_fn_raw[k], bot->dem_map_bin_fn_eff[k],
                bot->dem_map_bin_xf_raw[k], bot->dem_map_bin_xf_eff[k], loss, xfl);
    }
    fclose(fp);
}

static void write_l3xbh_ledger(FILE *fp, int step, double t,
                               const PlateContact *top, const PlateContact *bot)
{
    double Pt, Pb, pr, loss_t = 0.0, loss_b = 0.0, xloss_t = 0.0, xloss_b = 0.0;
    int k, miss_t = 0, miss_b = 0, eff_t = 0, eff_b = 0;
    if (!fp || !top || !bot) return;
    for (k = 0; k < top->dem_map_bin_n; ++k) {
        if (top->dem_map_bin_valid[k]) eff_t++; else miss_t++;
        loss_t += top->dem_map_bin_fn_raw[k] - top->dem_map_bin_fn_eff[k];
        xloss_t += top->dem_map_bin_xf_raw[k] - top->dem_map_bin_xf_eff[k];
    }
    for (k = 0; k < bot->dem_map_bin_n; ++k) {
        if (bot->dem_map_bin_valid[k]) eff_b++; else miss_b++;
        loss_b += bot->dem_map_bin_fn_raw[k] - bot->dem_map_bin_fn_eff[k];
        xloss_b += bot->dem_map_bin_xf_raw[k] - bot->dem_map_bin_xf_eff[k];
    }
    Pt = plate_contact_reaction_total(top);
    Pb = plate_contact_reaction_total(bot);
    pr = (Pb > 1.0e-18) ? Pt / Pb : 0.0;
    fprintf(fp,
            "%d,%.8e,%d,%d,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
            "%.8e,%.8e\n",
            step, t,
            top->dem_map_bin_n, bot->dem_map_bin_n, eff_t, eff_b, miss_t, miss_b,
            Pt, Pb, pr, top->reaction_dem_xf, bot->reaction_dem_xf,
            loss_t, loss_b, xloss_t, xloss_b, loss_t - loss_b,
            top->dem_uncovered_load, bot->dem_uncovered_load);
    fflush(fp);
}

static void l3xbh_print_break(int step)
{
    int b, bid = -1, btype = -1;
    double ymid = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_BROKEN) continue;
        if (bond_break_step[b] != step) continue;
        bid = b;
        btype = bond_type_code(bond_sphereA[b], bond_sphereB[b]);
        ymid = 0.5 * (sphere_y[bond_sphereA[b]] + sphere_y[bond_sphereB[b]]);
        break;
    }
    printf("[%s] first_break step=%d bond=%d type=%d y=%.4e y/Rd=%.3f\n",
           BPM_L3_TAG,
           step, bid, btype, ymid, ymid / RD);
}
#endif

int br2_fracture_simulate(const char *out_dir,
                          int emit_via_result,
                          int skip_vtk,
                          Br2FractureStats *stats_out)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    double fem_damp_use = fem_damp;
    double dem_damp_use = dem_damp;
#ifdef BR2_L2MECH_LOAD
    /* Exp-A: leave damp values unchanged. Switches reserved for Exp-B. */
#ifdef BR2_L2MECH_RAYLEIGH0
    fem_damp_use = 0.0;
#endif
#ifdef BR2_L2MECH_LIGHT_DAMP
#ifndef BR2_L2MECH_DEM_DAMP
#define BR2_L2MECH_DEM_DAMP 20.0
#endif
    dem_damp_use = (double)BR2_L2MECH_DEM_DAMP;
#endif
#endif
    /* Optional Phase-2 material override: -DCAL_KN / -DCAL_KS_OVER_KN.
     * When set, kn/ks are NOT taken from E*SPACING and must not be overwritten. */
#ifdef CAL_KN
    const double kn_bond = (double)CAL_KN;
    const double ks_bond = (double)CAL_KS_OVER_KN * (double)CAL_KN;
#else
    const double kn_bond = E * SPACING;
    const double ks_bond = 0.0;
#endif
    const double kn_plate = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * M_PI / 180.0);
    const double disp_close = U_MAX;
    const double u_span = disp_close;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *dat, *stress_fp, *ev, *rep, *fd_pu, *fd_bond, *fd_bratio;
    FILE *fd_pairs = NULL, *fd_psum = NULL;
    FILE *fd_ffsum = NULL, *fd_ffsnap = NULL, *fd_ffbrk = NULL;
#ifdef BR2_L2MECH_LOAD
    FILE *fd_l2mech = NULL;
#endif
#ifdef BR2_BPM_L3PP
    FILE *fd_ppstab = NULL;
#endif
#ifdef BR2_BPM_L3PP_LEDGER
    FILE *fd_ppledger = NULL;
#endif
#ifdef BR2_BPM_L3PFE
    FILE *fd_pfene = NULL;
#endif
#ifdef BR2_BPM_L3PFD
    FILE *fd_pfdeb = NULL;
#endif
#ifdef BR2_BPM_L3PFB
    FILE *fd_pfb = NULL;
#endif
#ifdef BR2_CONTACT_SYM_LEDGER
    FILE *fd_csd = NULL;
#endif
#ifdef BR2_BPM_L3KST
    FILE *fd_kst = NULL;
    double kst_u_top_prev = 0.0, kst_u_bot_prev = 0.0;
    int did_kst_break = 0;
#endif
#ifdef BR2_BPM_L3PCF
    FILE *fd_pcf_hits = NULL, *fd_pcf_sum = NULL, *fd_pcf_pairs = NULL;
#endif
#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
    FILE *fd_xbh = NULL;
    int did_xbh_break = 0;
#endif
    int first_dem_step = -1, first_ff_pre_step = -1;
#ifdef BR2_PUREDEM_FIELD_AUDIT
    int field_audit_stop = 0;
#endif
    int ff_all_broken_step = -1, contact_lost_step = -1;
    int did_snap_half = 0, did_snap_90 = 0;
    int n_ff_all = 0;
    double fc_polar_ratio = 0.0, fc_core_ratio = 0.0;
    double fb_polar_ratio = 0.0, fb_core_ratio = 0.0;
    int fb_n_will = 0, fb_polar_r90 = 0, fb_core_r90 = 0;
#if defined(BR2_BPM_PACK)
    int first_dem_both_step = -1;
    int fc_n_top_dem = 0, fc_n_bot_dem = 0;
    double max_core_ratio = 0.0;
    int p_gates_ok = 1;
#endif
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0;
    int converged = 0;
    int fail_nan = 0, fail_birth = 0, fail_conv = 0, fail_e = 0;
    int settle_streak = 0, react_streak = 0, have_prev_check = 0;
    int layer1 = 0;
    int event_count = 0, broken0 = 0, broken_end = 0;
    int fail_break = 0, fail_event = 0, fail_consist = 0, fail_census = 0;
    int pipe_ok = 0, driver_ok = 0, phase2_pass = 0;
    int layer3_complete = 0, phase3_pass = 0;
    int n_new_break = 0;
    int did_first_break_vtk = 0;
    int have_bratio = 0, have_crack = 0;
    int first_id = -1, first_step = -1, first_type = -1;
    double first_t = -1.0, first_x = 0, first_y = 0, first_z = 0;
    int cluster_max = 0;
    double pdx = 0, pdy = 0, pdz = 0;
    double broken_ratio = 0.0;
    int n_post = 0, n_tx_ok = 0, n_pfa_ok = 0, n_bal_ok = 0;
    int have_hist = 0, have_dat = 0, have_stress = 0, have_ev = 0, have_vtk = 0;
    int have_pu = 0, have_bondh = 0;
    int pp_t = 0, pp_a = 0, pp_b = 0, pf_t = 0, pf_a = 0, pf_b = 0;
    int ff_t = 0, ff_a = 0, ff_b = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot, relres;
    double ke_prev = 1.0e300, max_ke_tot = 0.0;
    double R_top = 0, R_bot = 0, R_bot_prev = 0;
    double residual = 0, load = 0, disp = 0, P_load = 0;
    double gap_max = 0, gap_mean = 0;
    double pf_f = 0, ff_f = 0;
    double tx_ratio = 0, pfa_ratio = 0, bal_ratio = 0;
    int gap_n = 0, n_pf_active = 0;
    double sxx_f = 0, syy_f = 0, sxx_a = 0, syy_a = 0;
    double err_t = 0, err_c = 0, ratio_fem = 0, ratio_h = -1.0/3.0, err_ratio = 0;
    int n_stress = 0;
    PlateContactPairs top_pairs, bot_pairs;

    g_E = E; g_nu = nu;
    br2_set_out_dir(out_dir);
    g_skip_vtk = skip_vtk;
    proto_bond_emit_via_result = emit_via_result;
#ifdef BR2_BPM_L3PP_PHYS
    proto_pp_interaction_law = PP_LAW_CONTACT_PLUS_BOND;
    proto_pp_contact_kn = kn_bond;
    proto_pp_skip_active_bond = 1;
    proto_pp_contact_consume_table = 0;
    proto_pp_state_contact_policy = PP_STATE_CONTACT_ON_BREAK_CREATE;
#ifdef BR2_BPM_L3PP_LEDGER
    proto_pp_diag_enable = 1;
#ifdef BR2_BPM_L3PFB
    proto_pp_pf_extra_rel = 0.0;
    proto_pp_skip_pf_allow_contact = 0;
    printf("[L3PFB] PF stretch>%.3f or FF-iso; Ft_FF/kn/dt/arc/PP frozen; "
           "no PF extra\n", L3PFB_STRETCH);
#ifdef BR2_BPM_L3PFB_VTK
    printf("[L3PFB] VTK ON dir=Result/BR2_BPM_L3PFB_VTK (does not overwrite L3PFB)\n");
#endif
#ifdef BR2_BPM_L1NET_V
    printf("[L1NET_V] L3XBC/Ft/kn/PF/dt/bond frozen; O'Hern cavity-aware fill; "
           "OUT=Result/BR2_BPM_L1NET_V\n");
#elif defined(BR2_BPM_L3XBC_PUREDEM)
    printf("[L3XBC_PUREDEM] same L3XBC pack/FF/kn/Ft/plate; FEM/proxy/PF mech OFF; "
           "tag=%s R=[%.4g,%.4g] insert=%d seed=%u OUT=%s\n",
           BR2_BPM_SEED_STR(BR2_PUREDEM_RTAG), (double)BPM_R_MIN, (double)BPM_R_MAX,
           (int)BPM_MAX_INSERT, (unsigned)BPM_PACK_SEED, OUT_DIR);
#ifdef CAL_KN
#ifdef CAL_USE_MC_BOND
    printf("[CAL_MATERIAL] EFFECTIVE kn=%.6e ks=%.6e rk=ks/kn=%.3f "
           "ft_MC=%.3e Pa c=%.3e Pa phi=%.1fdeg "
           "(Exploratory MC-Bond; NOT LDB validation)\n",
           kn_bond, ks_bond, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
           (double)CAL_MC_C, (double)CAL_MC_PHI_DEG);
#else
    printf("[CAL_MATERIAL] EFFECTIVE kn=%.6e ks=%.6e rk=ks/kn=%.3f Ft=%.4f N "
           "(CAL_KN override; NOT E*SPACING=%.3e)\n",
           kn_bond, ks_bond, (double)CAL_KS_OVER_KN, (double)FT_BREAK,
           E * SPACING);
#endif
#else
    printf("[CAL_MATERIAL] EFFECTIVE kn=%.6e ks=%.6e Ft=%.4f N "
           "(legacy E*SPACING)\n",
           kn_bond, ks_bond, (double)FT_BREAK);
#endif
#elif defined(BR2_BPM_L1NET_Q2)
    printf("[L1NET_Q2] L3XBC frozen; P20 weak soft-relax+project; "
           "OUT=Result/BR2_BPM_L1NET_Q2\n");
#elif defined(BR2_BPM_L1NET_Q1)
    printf("[L1NET_Q1] L3XBC frozen; Q_local P20 near-equal-R swaps; "
           "OUT=Result/BR2_BPM_L1NET_Q1B\n");
#elif defined(BR2_BPM_L1NET_C2)
    printf("[L1NET_C2] L3XBC frozen; DEM-band hex polar-aligned y=+/-(Rd-R); "
           "OUT=Result/BR2_BPM_L1NET_C2\n");
#elif defined(BR2_BPM_L1NET_C)
    printf("[L1NET_C] L3XBC map frozen; DEM-band hex refill only; "
           "OUT=Result/BR2_BPM_L1NET_C\n");
#elif defined(BR2_BPM_L1NET_S1)
    printf("[L1NET_S1] L3XBC map frozen; seed=%u only; "
           "OUT=Result/BR2_BPM_L1NET_S1\n", (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_L1NET_S2)
    printf("[L1NET_S2] L3XBC map frozen; seed=%u only; "
           "OUT=Result/BR2_BPM_L1NET_S2\n", (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_L1NET_S3)
    printf("[L1NET_S3] L3XBC map frozen; seed=%u only; "
           "OUT=Result/BR2_BPM_L1NET_S3\n", (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_L1NET_S4)
    printf("[L1NET_S4] L3XBC map frozen; seed=%u only; "
           "OUT=Result/BR2_BPM_L1NET_S4\n", (unsigned)BPM_PACK_SEED);
#elif defined(BR2_BPM_L3XBC)
    printf("[L3XBCR] L3XBC map frozen; extend to multi-break/through path; "
           "no seed/Ft/kn/dt/PF/N0 change; OUT=Result/BR2_BPM_L3XBCR\n");
#elif defined(BR2_BPM_L3XBH)
    printf("[L3XBH] xbin+Hertz hull-gated DEM map; empty bin=0; "
           "L3PFB frozen; no P-share/N0/Ft/kn/dt\n");
#elif defined(BR2_BPM_L3MAP)
    printf("[L3MAP] virtual polar/xbin/hull arc map at t0+1325; count-only; "
           "L3PFB frozen; no contact_plate force change\n");
#elif defined(BR2_BPM_L3PCG)
    printf("[L3PCG] polar x-mirror pen/envelope at t0+1325; count-only; "
           "L3PFB frozen; no Cy0/particle change\n");
#elif defined(BR2_BPM_L3PCF)
    printf("[L3PCF] polar per-contact Fn/pen/gap 1000-1400; count-only; "
           "L3PFB frozen; no Cy0/particle change\n");
#elif defined(BR2_BPM_L3KST)
    printf("[L3KST] A kinematics 0-3000 + B strip topo t0/first-break; "
           "count-only; L3PFB frozen; no Cy0/PSM\n");
#elif defined(BR2_BPM_L3PSM)
    printf("[L3PSM] polar |y|>=0.8Rd top-master mirror before bonds; "
           "ledger 0-3000; no Cy0; L3PFB frozen\n");
#elif defined(BR2_BPM_L3CSE)
    printf("[L3CSE] seat ARC Cy0 to polar DEM envelope; ledger 0-3000; "
           "no force-share; L3PFB frozen\n");
#elif defined(BR2_BPM_L3CSD)
    printf("[L3CSD] contact symmetry count-only 0-3000; L3PFB physics frozen; no delta change\n");
#endif
#elif defined(BR2_BPM_L3PFD)
    proto_pp_pf_extra_rel = 0.0;
    proto_pp_skip_pf_allow_contact = 0;
    printf("[L3PFD] L3PP physics frozen; PF debond count-only; "
           "theta=0/0.3 stretch valve=%.3f; no PF extra\n", BPM_GAP_TOL_REL);
#elif defined(BR2_BPM_L3PFE)
    proto_pp_pf_extra_rel = 0.0;
    proto_pp_skip_pf_allow_contact = 0;
    printf("[L3PFE] L3PP physics frozen; PF Ft=STRONG immortal; "
           "PROXY kinematic hostTet; energy 0-18650; no PF extra\n");
#elif defined(BR2_BPM_L3PPM)
    proto_pp_pf_extra_rel = BPM_GAP_TOL_REL;
    proto_pp_skip_pf_allow_contact = 0;
    printf("[L3PPM] PF extra PP if overlap_rel>%.3f; FF skip; ledger %d-%d\n",
           proto_pp_pf_extra_rel, L3PPD_WIN_LO, L3PPD_WIN_HI);
#elif defined(BR2_BPM_L3PPE)
    proto_pp_skip_pf_allow_contact = 1;
    printf("[L3PPE] PF active still gets PP overlap; FF active still skip; "
           "ledger %d-%d\n", L3PPD_WIN_LO, L3PPD_WIN_HI);
#else
    printf("[L3PPD] L3PP physics frozen; ledger %d-%d pair dump 16250/17836/18650\n",
           L3PPD_WIN_LO, L3PPD_WIN_HI);
#endif
#endif
    printf("[%s] CONTACT_PLUS_BOND kn=%.3e skip_active_bond=1 "
           "ON_BREAK_CREATE (diagnostic, not a material model)\n",
           BPM_L3_TAG, kn_bond);
#endif
    body_registry_br15(bodies, &n_body);
    ensure_dirs();

#ifdef BR2_PACK_ADR024_G0
#ifdef BR2_G0_P2
#ifdef BR2_P2_L2B
    printf("[BR2_P2_L2B] Pure elastic window α=%d° | bonds IMMORTAL | no fracture\n",
           BR2_P2_ALPHA_DEG);
    printf("[BR2_P2_L2B] OUT=%s U_MAX=%.3e Ft=%.3e (isolate crack pollution)\n",
           g_out_dir, U_MAX, FT_NOW);
#else
    printf("[BR2_G0_P2] Classical Brazilian arc | α=%d° | NOT default G0 | NOT P1\n",
           BR2_P2_ALPHA_DEG);
    printf("[BR2_G0_P2] OUT=%s U_MAX=%.3e Ft=%.3e BC=OFF y=±Rd arc\n",
           g_out_dir, U_MAX, FT_NOW);
#endif
#elif defined(BR2_G0_PLATE_B)
    printf("[BR2_G0_P1] Plate-B A/B | ADR024 pack | Bond Break=ON | NOT default G0\n");
    printf("[BR2_G0_P1] OUT=%s U_MAX=%.3e Ft=%.3e BC=OFF bottom=FIXED dem_envelope\n",
           g_out_dir, U_MAX, FT_NOW);
#elif defined(BR2_G0_LOAD_B1)
    printf("[BR2_G0_LOAD_B1] A-1 baseline; P equal-share on outer-row DEM, SHARE_H=R\n");
    printf("[BR2_G0_LOAD_B1] OUT=%s pack/rcut/kn/ks/ft/plate/face_y0 frozen; P from contact_plate\n",
           g_out_dir);
#elif defined(BR2_G0_TOPO_A3)
    printf("[BR2_G0_TOPO_A3] A-1 baseline; polar inward diag FF |y|>=0.038 dx=dy=sp\n");
    printf("[BR2_G0_TOPO_A3] OUT=%s pack/rcut/plate/kn/ks/ft frozen; no hex, no SHARE\n",
           g_out_dir);
#elif defined(BR2_G0_TOPO_A2)
    printf("[BR2_G0_TOPO_A2] polar hex refill; rcut/sp=1.05 (keep A-1, no 45deg)\n");
    printf("[BR2_G0_TOPO_A2] OUT=%s plate/kn/ks/ft/contact frozen; baseline=TOPO_A1\n",
           g_out_dir);
#elif defined(BR2_G0_TOPO_A1)
    printf("[BR2_G0_TOPO_A1] min topology: rcut/sp=1.05 (no 45deg diagonal FF)\n");
    printf("[BR2_G0_TOPO_A1] OUT=%s pack/plate/kn/ks/ft/contact frozen; baseline=G0_F\n",
           g_out_dir);
#else
    printf("[BR2_G0_F] Fracture acceptance | ADR024 pack | Bond Break=ON\n");
    printf("[BR2_G0_F] OUT=%s U_MAX=%.3e Ft=%.3e BC=OFF\n",
           g_out_dir, U_MAX, FT_NOW);
#endif
#elif defined(BR2_BPM_L3)
    printf("[%s] frozen N0 network | alpha=%d deg\n",
           BPM_L3_TAG, BR2_P2_ALPHA_DEG);
#ifdef BR2_BPM_DEMARC
    printf("[%s] OUT=%s circular r=Rd DEM-only |x|<=BAND_HALF FEM skip "
           "U_MAX=%.3e Ft=%.3e L3-C/L3-R\n",
           BPM_L3_TAG, g_out_dir, U_MAX, FT_NOW);
#elif defined(BR2_BPM_L3ARC)
    printf("[%s] OUT=%s circular indentor r=Rd U_MAX=%.3e Ft=%.3e L3-C/L3-R\n",
           BPM_L3_TAG, g_out_dir, U_MAX, FT_NOW);
#else
    printf("[%s] OUT=%s y=pm Rd flat arc U_MAX=%.3e Ft=%.3e L3-C/L3-R only\n",
           BPM_L3_TAG, g_out_dir, U_MAX, FT_NOW);
#endif
#elif defined(BR2_BPM_N0)
    printf("[BR2_BPM_N0] L1 random dense + L2 FF contact + PF interface | Bond Break=ON\n");
    printf("[BR2_BPM_N0] OUT=%s U_MAX=%.3e Ft=%.3e plate_x_half=%.3e L3=OFF\n",
           g_out_dir, U_MAX, FT_NOW, PLATE_X_HALF);
#else
    printf("[BR2_F] Phase-2 Observation Pipeline | Bond Break=ON\n");
    printf("[BR2_F] Definition: docs/BR2_Fracture_Definition.md\n");
    printf("[BR2_F] Geometry Loaded: YES (%s)\n", MSH_PATH);
    printf("[BR2_F] Delta vs Elastic: Bond Break ON + OUT=%s + U_MAX=%.3e Ft=%.3e emit=%d\n",
           g_out_dir, U_MAX, FT_NOW, emit_via_result);
#endif
    printf("[BR2] Postprocess -> %s/{curve,events,vtk,report,debug}\n", g_out_dir);
    fflush(stdout);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize(); return 1;
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
#if defined(BR2_G0_TOPO_A1) || defined(BR2_G0_TOPO_A2)
    /* A-1/A-2: drop 45deg diagonals (sqrt(2)*sp). Orthogonal/hex NN only. */
    proto_bond_rcut = SPACING * 1.05;
#else
    proto_bond_rcut = SPACING * 1.42;
#endif
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_gap_tol = 1.0e-6 * R; /* unused under DISTANCE; kept for clarity */
    proto_sphere_mass = mass;

#ifdef BR2_PACK_ADR024_G0
    {
        GeometryExtractConfig gcfg;
        ProtoGeometryContext gctx;
        ParticlePackReport prep;
        memset(&gcfg, 0, sizeof(gcfg));
        gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
        gcfg.n_specimen_phys = 2;
        gcfg.tet_physical_id = g_tet_phys;
        gcfg.shape = GEOM_SHAPE_DISK_2D;
        gcfg.use_meta_Rd = 1;
        gcfg.meta_Rd = RD;
        gcfg.meta_thickness = SPACING;
        gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
        if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
            sphere_generate_disk_sc_ymid(gctx.center[0], gctx.center[1],
                                         gctx.Rd > 0.0 ? gctx.Rd : RD,
                                         R, mass, SPACING) != 0 ||
            sphere_clip_to_geometry(&gctx) != 0) {
            prototype_finalize(); return 1;
        }
#ifdef BR2_G0_TOPO_A2
        /* After pack+clip, before host tet: polar DEM band SC -> hex, same R. */
        if (sphere_polar_hex_refill(gctx.center[0], gctx.center[1],
                                    gctx.Rd > 0.0 ? gctx.Rd : RD,
                                    R, mass, SPACING,
                                    8.5 * SPACING, BAND_HALF) != 0) {
            prototype_finalize(); return 1;
        }
#endif
        particle_pack_verify(&prep, 1.0e-12);
        if (prep.overlap_pairs != 0) {
            fprintf(stderr, "[BR2_G0_F] overlap_pairs=%d FAIL\n", prep.overlap_pairs);
            prototype_finalize(); return 2;
        }
        printf("[BR2_G0_F] ADR024 pack: n=%d overlap=0 BC=OFF min_lambda=%.6f\n",
               sphere_num, prep.min_lambda);
        (void)x_half; (void)sign_pos; (void)sign_neg;
    }
#elif defined(BR2_BPM_PACK)
    if (bpm_n0_pack(g_tet_phys) != 0) {
        fprintf(stderr, "[BR2_BPM] L1 pack failed\n");
        prototype_finalize(); return 1;
    }
    if (g_bpm_overlap_pairs != 0) {
#ifdef BR2_BPM_L3
        FILE *gp = br2_fopen("/report/gates_l3.csv", "w");
        if (gp) {
            fprintf(gp, "gate,result,value,criterion\n");
            fprintf(gp, "L3-C,FAIL,overlap=%d,network invalid\n",
                    g_bpm_overlap_pairs);
            fprintf(gp, "L3_all,FAIL,,,,\n");
            fclose(gp);
        }
#else
        FILE *gp = br2_fopen("/report/gates_p.csv", "w");
        if (gp) {
            fprintf(gp, "gate,result,value,criterion\n");
            fprintf(gp, "P1,FAIL,overlap=%d,overlap=0\n", g_bpm_overlap_pairs);
            fprintf(gp, "P_all,FAIL,,,,\n");
            fclose(gp);
        }
#endif
        fprintf(stderr, "[BR2_BPM] overlap_pairs=%d FAIL\n",
                g_bpm_overlap_pairs);
        prototype_finalize(); return 2;
    }
    (void)x_half; (void)sign_pos; (void)sign_neg;
#else
    if (gen_global_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
#if ENABLE_BOUNDARY_COMPLETION
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
        printf("[BR2] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
#else
        (void)x_half; (void)sign_pos; (void)sign_neg;
        printf("[BR2_F_NoBC] spheres=%d Boundary Completion OFF "
               "(module retained; ENABLE_BOUNDARY_COMPLETION=0)\n",
               sphere_num);
#endif
    }
#endif
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
#ifdef BR2_BPM_L3PSM
    if (l3psm_polar_mirror() != 0) { prototype_finalize(); return 1; }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
#endif
#ifdef BR2_BPM_L3XBC_PUREDEM
    /* Patch reclass: remap FREE by puredem_in_dem (shared with packing/plate).
     * V3: ellipse DEM only; polar collar forced PROXY via puredem_in_transition. */
    {
        int i, n_free = 0, n_proxy = 0, n_prom = 0, n_demote = 0, n_trans = 0;
        double xmax = 0.0, ymax = 0.0;
        for (i = 0; i < sphere_num; ++i) {
            double ax = fabs(sphere_x[i]), ay = fabs(sphere_y[i]);
            int want_free = puredem_in_dem(sphere_x[i], sphere_y[i]);
            int was_free = (sphere_motion_mode[i] == MOTION_FREE) ? 1 : 0;
            if (want_free) {
                if (!was_free) n_prom++;
                sphere_motion_mode[i] = MOTION_FREE;
                sphere_region[i] = REGION_DEM;
                n_free++;
                if (ax > xmax) xmax = ax;
                if (ay > ymax) ymax = ay;
            } else {
                if (was_free) n_demote++;
                sphere_motion_mode[i] = MOTION_PROXY;
                sphere_region[i] = REGION_FEM;
                n_proxy++;
                if (puredem_in_transition(sphere_x[i], sphere_y[i]))
                    n_trans++;
            }
        }
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
#ifdef BR2_PUREDEM_POLAR_TRANSITION
        printf("[L3XBC_PUREDEM] patch_reclass ELLIPSE+TRANS ax=%.4f ay=%.4f "
               "trans_half=%.4f trans_h=%.4f Rd free=%d proxy=%d trans=%d "
               "prom=%d demote=%d max|x|/Rd=%.4f max|y|/Rd=%.4f\n",
               PATCH_AX_RD, PATCH_AY_RD, TRANS_HALF_RD, TRANS_H_RD,
               n_free, n_proxy, n_trans, n_prom, n_demote, xmax / RD, ymax / RD);
#elif defined(BR2_PUREDEM_POLAR_STEMS)
        printf("[L3XBC_PUREDEM] patch_reclass ELLIPSE+STEM ax=%.4f ay=%.4f "
               "stem_half=%.4f y0=%.4f y1=%.4f Rd free=%d proxy=%d prom=%d "
               "demote=%d max|x|/Rd=%.4f max|y|/Rd=%.4f\n",
               PATCH_AX_RD, PATCH_AY_RD, STEM_HALF_RD, STEM_Y0_RD, STEM_Y1_RD,
               n_free, n_proxy, n_prom, n_demote, xmax / RD, ymax / RD);
#else
        printf("[L3XBC_PUREDEM] patch_reclass ELLIPSE ax=%.4f ay=%.4f Rd "
               "free=%d proxy=%d prom=%d demote=%d max|x|/Rd=%.4f max|y|/Rd=%.4f\n",
               PATCH_AX_RD, PATCH_AY_RD, n_free, n_proxy, n_prom, n_demote,
               xmax / RD, ymax / RD);
#endif
#elif defined(BR2_PUREDEM_FULLDISK)
        printf("[L3XBC_PUREDEM] fulldisk_reclass FREE=disk free=%d proxy=%d "
               "prom=%d demote=%d max|x|/Rd=%.4f max|y|/Rd=%.4f "
               "plate_x_half=%.6f\n",
               n_free, n_proxy, n_prom, n_demote, xmax / RD, ymax / RD,
               puredem_plate_x_half());
#else
        printf("[L3XBC_PUREDEM] band_reclass BAND_HALF=%.6e eta_B=%.4f "
               "free=%d proxy=%d prom=%d demote=%d max|x|/Rd=%.4f\n",
               (double)BAND_HALF, (double)BAND_HALF / RD,
               n_free, n_proxy, n_prom, n_demote, xmax / RD);
#endif
        {
            FILE *fp = br2_fopen("/report/puredem_band_topo.csv", "w");
            if (fp) {
                int cm = 0, mp = 0, n_core = 0, n_mid = 0, n_pol = 0;
                int lat_core = 0, n_core_ff = 0, n_h_core = 0, n_v_core = 0;
                int a, b;
                fprintf(fp,
                        "patch_kind,ax_rd,ay_rd,stem_half_rd,stem_y0_rd,stem_y1_rd,"
                        "BAND_HALF,eta_B,N_free,N_proxy,"
                        "max_abs_x,max_abs_x_over_Rd,max_abs_y,max_abs_y_over_Rd,"
                        "n_core,n_mid,n_polar,CM,MP,lat_core_ff,n_core_ff,"
                        "aniso_core\n");
                for (i = 0; i < sphere_num; ++i) {
                    double yf;
                    if (sphere_motion_mode[i] != MOTION_FREE) continue;
                    yf = fabs(sphere_y[i]) / RD;
                    if (yf >= 0.80) n_pol++;
                    else if (yf < 0.30) n_core++;
                    else n_mid++;
                }
                for (a = 0; a < sphere_num; ++a) {
                    if (sphere_motion_mode[a] != MOTION_FREE) continue;
                    for (b = a + 1; b < sphere_num; ++b) {
                        double dx, dy, d, lim, ya, yb;
                        int ra, rb;
                        if (sphere_motion_mode[b] != MOTION_FREE) continue;
                        dx = sphere_x[a] - sphere_x[b];
                        dy = sphere_y[a] - sphere_y[b];
                        d = sqrt(dx * dx + dy * dy);
                        lim = sphere_radius[a] + sphere_radius[b];
                        if (d > lim * 1.01 || lim <= 0.0) continue;
                        ya = fabs(sphere_y[a]) / RD;
                        yb = fabs(sphere_y[b]) / RD;
                        ra = (ya >= 0.80) ? 2 : ((ya < 0.30) ? 0 : 1);
                        rb = (yb >= 0.80) ? 2 : ((yb < 0.30) ? 0 : 1);
                        if ((ra == 0 && rb == 1) || (ra == 1 && rb == 0)) cm++;
                        if ((ra == 1 && rb == 2) || (ra == 2 && rb == 1)) mp++;
                        if (ra == 0 && rb == 0) {
                            double axd = fabs(dx), ayd = fabs(dy);
                            n_core_ff++;
                            if (axd > ayd * 0.5) {
                                lat_core++;
                                if (axd >= ayd * 2.0) n_h_core++;
                                else if (ayd >= axd * 2.0) n_v_core++;
                            }
                        }
                    }
                }
                {
                    double aniso = 0.0;
                    int denom = n_h_core + n_v_core;
                    if (denom > 0)
                        aniso = fabs((double)n_h_core - (double)n_v_core) /
                                  (double)denom;
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
#ifdef BR2_PUREDEM_POLAR_TRANSITION
                    fprintf(fp,
                            "ellipse_trans,%.8e,%.8e,%.8e,%.8e,0,%.8e,%.8e,"
                            "%d,%d,%.8e,%.8e,%.8e,%.8e,"
                            "%d,%d,%d,%d,%d,%d,%d,%.8e\n",
                            PATCH_AX_RD, PATCH_AY_RD,
                            (double)TRANS_HALF_RD, (double)TRANS_H_RD,
                            (double)BAND_HALF, (double)BAND_HALF / RD,
                            n_free, n_proxy, xmax, xmax / RD, ymax, ymax / RD,
                            n_core, n_mid, n_pol, cm, mp, lat_core, n_core_ff,
                            aniso);
#elif defined(BR2_PUREDEM_POLAR_STEMS)
                    fprintf(fp,
                            "ellipse_stem,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                            "%d,%d,%.8e,%.8e,%.8e,%.8e,"
                            "%d,%d,%d,%d,%d,%d,%d,%.8e\n",
                            PATCH_AX_RD, PATCH_AY_RD,
                            (double)STEM_HALF_RD, (double)STEM_Y0_RD,
                            (double)STEM_Y1_RD,
                            (double)BAND_HALF, (double)BAND_HALF / RD,
                            n_free, n_proxy, xmax, xmax / RD, ymax, ymax / RD,
                            n_core, n_mid, n_pol, cm, mp, lat_core, n_core_ff,
                            aniso);
#else
                    fprintf(fp,
                            "ellipse,%.8e,%.8e,0,0,0,%.8e,%.8e,%d,%d,%.8e,%.8e,"
                            "%.8e,%.8e,%d,%d,%d,%d,%d,%d,%d,%.8e\n",
                            PATCH_AX_RD, PATCH_AY_RD, (double)BAND_HALF,
                            (double)BAND_HALF / RD, n_free, n_proxy, xmax,
                            xmax / RD, ymax, ymax / RD, n_core, n_mid, n_pol,
                            cm, mp, lat_core, n_core_ff, aniso);
#endif
#elif defined(BR2_PUREDEM_FULLDISK)
                    fprintf(fp,
                            "fulldisk,0,0,0,0,0,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,"
                            "%d,%d,%d,%d,%d,%d,%d,%.8e\n",
                            puredem_plate_x_half(),
                            puredem_plate_x_half() / RD,
                            n_free, n_proxy, xmax, xmax / RD, ymax, ymax / RD,
                            n_core, n_mid, n_pol, cm, mp, lat_core, n_core_ff,
                            aniso);
#else
                    fprintf(fp,
                            "strip,0,0,0,0,0,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,"
                            "%d,%d,%d,%d,%d,%d,%d,%.8e\n",
                            (double)BAND_HALF, (double)BAND_HALF / RD,
                            n_free, n_proxy, xmax, xmax / RD, ymax, ymax / RD,
                            n_core, n_mid, n_pol, cm, mp, lat_core, n_core_ff,
                            aniso);
#endif
                }
                fclose(fp);
            }
        }
    }
#endif
#ifdef BR2_BPM_PACK
    if (bpm_n0_install_bonds() != 0) { prototype_finalize(); return 1; }
#ifdef BR2_BPM_L3SYM
    /* After N0 bond pairs frozen; only polar coords change. L0 set in bond_create. */
    if (bpm_polar_y_mirror() != 0) { prototype_finalize(); return 1; }
#endif
#else
    bond_num = 0;
    if (bond_search_neighbor() != 0) { prototype_finalize(); return 1; }
#ifdef BR2_G0_TOPO_A3
    if (a3_add_polar_inward_diag() != 0) { prototype_finalize(); return 1; }
#endif
#endif
    if (bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond, ks_bond);
    set_bond_ft_fracture();
#ifdef BR2_BPM_L3XBC_PUREDEM
    /* Keep PF rows ACTIVE (topology + skip_active_bond), zero stiffness so no PF force. */
    {
        int b, n_pf_off = 0;
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
            int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                        (ma == MOTION_FREE && mb == MOTION_PROXY);
            if (!is_pf) continue;
            bond_kn[b] = 0.0;
            bond_ks[b] = 0.0;
            n_pf_off++;
        }
        proto_coupling_dem_only = 1;
        printf("[L3XBC_PUREDEM] PF mech off n_pf=%d (ACTIVE kept); "
               "coupling_dem_only=1 (no FEM/proxy/map)\n", n_pf_off);
    }
    /* Sanity: print one FREE-FREE bond after PF zeroing (must match CAL_*). */
    {
        int b;
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            if (sphere_motion_mode[a] != MOTION_FREE ||
                sphere_motion_mode[c] != MOTION_FREE)
                continue;
            printf("[CAL_MATERIAL] sample FF bond_id=%d kn=%.6e ks=%.6e ft=%.4f\n",
                   b, bond_kn[b], bond_ks[b], bond_ft[b]);
            break;
        }
    }
#endif
#ifdef CAL_USE_MC_BOND
    /* Exploratory MC-Bond: CS force + MC fracture; temporary ft/c/phi. */
    {
        int b, n_ff = 0;
        proto_bond_mech_law = BOND_MECH_SPRING_MC;
        if (bond_mc_fill_area_all() != 0) {
            fprintf(stderr, "[MC_EXPLORATORY] bond_mc_fill_area_all failed\n");
            prototype_finalize();
            return 1;
        }
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            int is_ff = (sphere_motion_mode[a] == MOTION_FREE &&
                         sphere_motion_mode[c] == MOTION_FREE);
            if (is_ff) {
                bond_ft[b] = (double)FT_BREAK; /* Pa */
                if (bond_c) bond_c[b] = (double)CAL_MC_C;
                if (bond_phi) bond_phi[b] = (double)CAL_MC_PHI_DEG;
                n_ff++;
            } else {
                bond_ft[b] = FT_STRONG;
                if (bond_c) bond_c[b] = 1.0e30;
                if (bond_phi) bond_phi[b] = 0.0;
            }
        }
        printf("[MC_EXPLORATORY] law=SPRING_MC n_ff=%d "
               "ft=%.3e Pa c=%.3e Pa phi=%.1f deg — "
               "Exploratory MC-Bond Brazilian; uncalibrated; NOT LDB validation\n",
               n_ff, (double)FT_BREAK, (double)CAL_MC_C,
               (double)CAL_MC_PHI_DEG);
    }
#endif
#if defined(BR2_BPM_L3XBC_PUREDEM) && defined(BR2_PUREDEM_PBMIN)
    /* PB-Min matched baseline: same topology/Plate; switch law only. */
    {
        int b, i, n_ff_pb = 0, n_pf_pb = 0;
        double Rsum = 0.0, R_ref, E_ref, Ft_ref = (double)FT_BREAK;
        int nR = 0;
        proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            Rsum += sphere_radius[i];
            nR++;
            if (sphere_inertia && sphere_mass) {
                double R = sphere_radius[i];
                sphere_inertia[i] = 0.4 * sphere_mass[i] * R * R;
            }
            if (sphere_wx) {
                sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
                sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            }
        }
        R_ref = (nR > 0) ? (Rsum / (double)nR) : (0.5 * (BPM_R_MIN + BPM_R_MAX));
        if (R_ref <= 0.0) R_ref = 0.5 * SPACING;
        E_ref = 2.0 * kn_bond / (M_PI * R_ref);
        if (bond_pb_calibrate_all(E_ref, nu) != 0) {
            fprintf(stderr, "[L3XBC_PUREDEM_PBMIN] calibrate failed\n");
            prototype_finalize();
            return 1;
        }
        for (b = 0; b < bond_num; ++b) {
            int a = bond_sphereA[b], c = bond_sphereB[b];
            int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
            int is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
            int is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                        (ma == MOTION_FREE && mb == MOTION_PROXY);
            if (is_pf || !is_ff) {
                if (bond_pb_kn) bond_pb_kn[b] = 0.0;
                if (bond_pb_ks) bond_pb_ks[b] = 0.0;
                bond_kn[b] = 0.0;
                bond_ks[b] = 0.0;
                if (bond_sig_c) bond_sig_c[b] = 0.0;
                if (bond_tau_c) bond_tau_c[b] = 0.0;
                n_pf_pb++;
                continue;
            }
            /* σc,ij = Ft/(π Rb,ij²); tau_c=0 disables shear break */
            if (bond_Rb && bond_Rb[b] > 0.0 && bond_sig_c) {
                double Rb = bond_Rb[b];
                bond_sig_c[b] = Ft_ref / (M_PI * Rb * Rb);
            } else if (bond_sig_c) {
                bond_sig_c[b] = 0.0;
            }
            if (bond_tau_c) bond_tau_c[b] = 0.0;
            n_ff_pb++;
        }
        printf("[L3XBC_PUREDEM_PBMIN] PARALLEL_MIN matched: "
               "E_ref=%.6e R_ref=%.6e Ft=%.1f n_ff=%d n_pf_off=%d "
               "tau_c=0 (shear off) %s\n",
               E_ref, R_ref, Ft_ref, n_ff_pb, n_pf_pb,
               bond_pb_calibration_statement());
    }
#endif
#ifdef BR2_BPM_L3PFE
    write_pf_constraint_csv();
#endif
#ifdef BR2_BPM_L3PFD
    l3pfd_init_ff_counts();
#endif
#ifdef BR2_BPM_L3PFB
    l3pfb_init_ff_counts();
#endif
#ifdef BR2_CONTACT_SYM_LEDGER
    write_l3csd_polar_inventory();
#endif
#ifdef BR2_BPM_L3KST
    write_l3kst_strip("t0", 0, 0.0);
#endif
#ifdef BR2_BPM_L3PCG
    write_l3pcg_t0();
#endif
#ifdef BR2_BPM_L3MAP
    {
        FILE *fd_map = br2_fopen("/report/map_virtual_summary.csv", "w");
        if (fd_map) {
            fprintf(fd_map,
                    "step,set,shape,n_top,n_bot,nload_top,nload_bot,"
                    "P_top,P_bot,P_ratio,mono_top,mono_bot,sumxF_top,sumxF_bot,"
                    "shapeP_top,shapeP_bot,shapeP_ratio\n");
            write_l3map_step(fd_map, 0, 0.0, NULL, NULL);
            fclose(fd_map);
        } else {
            write_l3map_step(NULL, 0, 0.0, NULL, NULL);
        }
    }
#endif
    broken0 = count_broken_total();
#ifdef BR2_P2_L2B
    printf("[BR2_P2_L2B] Bond immortal: Ft=%.3e broken0=%d (expect 0 breaks)\n",
           (double)FT_STRONG, broken0);
#else
    printf("[BR2_F] Bond Break ON: Ft_FF=%.3e Ft_PF=STRONG Ft_PP=STRONG broken0=%d\n",
           FT_NOW, broken0);
#endif

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) n_pf++;
    }
    printf("[BR2] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
#if defined(BR2_G0_TOPO_A1) || defined(BR2_G0_TOPO_A2)
    {
        int n_diag = 0;
        for (i = 0; i < bond_num; ++i) {
            int a = bond_sphereA[i], c = bond_sphereB[i];
            double dx, dy, L;
            if (!(sphere_motion_mode[a] == MOTION_FREE &&
                  sphere_motion_mode[c] == MOTION_FREE))
                continue;
            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            L = sqrt(dx * dx + dy * dy);
            if (L > 1.20 * SPACING)
                n_diag++;
        }
#ifdef BR2_G0_TOPO_A3
        printf("[A-3] rcut/sp=1.05 + polar inward diag  FF=%d n_diag_Lgt1.2sp=%d\n",
               n_ff, n_diag);
#elif defined(BR2_G0_TOPO_A2)
        printf("[A-2] rcut/sp=1.05 FF=%d n_diag_Lgt1.2sp=%d (expect 0)\n",
               n_ff, n_diag);
        {
            int si, n_pol = 0, zmin = 1000000000, zsum = 0;
            int *zcnt;
            zcnt = (int *)calloc((size_t)sphere_num, sizeof(int));
            if (zcnt) {
                for (i = 0; i < bond_num; ++i) {
                    int a = bond_sphereA[i], c = bond_sphereB[i];
                    if (!(sphere_motion_mode[a] == MOTION_FREE &&
                          sphere_motion_mode[c] == MOTION_FREE))
                        continue;
                    zcnt[a]++;
                    zcnt[c]++;
                }
                for (si = 0; si < sphere_num; ++si) {
                    if (sphere_motion_mode[si] != MOTION_FREE)
                        continue;
                    if (fabs(sphere_y[si]) < 0.80 * RD)
                        continue;
                    if (fabs(sphere_x[si]) > BAND_HALF + 1.0e-12)
                        continue;
                    n_pol++;
                    zsum += zcnt[si];
                    if (zcnt[si] < zmin)
                        zmin = zcnt[si];
                }
                printf("[A-2] polar FREE |y|>=0.80Rd |x|<=BAND: n=%d Z_mean=%.2f Z_min=%d\n",
                       n_pol,
                       (n_pol > 0) ? ((double)zsum / (double)n_pol) : 0.0,
                       (n_pol > 0) ? zmin : -1);
                free(zcnt);
            }
        }
#else
        printf("[A-1] rcut/sp=1.05 FF=%d n_diag_Lgt1.2sp=%d (expect 0)\n",
               n_ff, n_diag);
#endif
    }
#endif

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1;
#ifdef BR2_G0_PLATE_B
    /* set after DEM envelope measure below */
    top.face_y0 = RD;
#elif defined(BR2_PACK_ADR024_G0)
    top.face_y0 = RD; /* Experiment A: analytic y=±Rd */
#else
    top.face_y0 = RD + PLATE_GAP;
#endif
    top.kn = kn_plate; top.x_lo = -RD; top.x_hi = RD; top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
#ifdef BR2_G0_PLATE_B
    bottom.face_y0 = -RD;
#elif defined(BR2_PACK_ADR024_G0)
    bottom.face_y0 = -RD;
#else
    bottom.face_y0 = -(RD + PLATE_GAP);
#endif
    bottom.kn = kn_plate; bottom.x_lo = -RD; bottom.x_hi = RD; bottom.gap_tol = 0.0;

#ifdef BR2_G0_PLATE_B
    /* Experiment B: DEM envelope (y), plate narrower than DEM strip (x). */
    {
        int si;
        double y_top_dem = -1.0e300, y_bot_dem = 1.0e300;
        /* Plate half-width: strictly inside DEM strip (band full half = BAND_HALF). */
        const double plate_x_frac = 0.60; /* relative to DEM band half-width */
        double x_half_plate = plate_x_frac * BAND_HALF;
        for (si = 0; si < sphere_num; ++si) {
            double yt, yb;
            if (sphere_motion_mode[si] != MOTION_FREE) continue;
            yt = sphere_y[si] + sphere_radius[si];
            yb = sphere_y[si] - sphere_radius[si];
            if (yt > y_top_dem) y_top_dem = yt;
            if (yb < y_bot_dem) y_bot_dem = yb;
        }
        if (sphere_num > 0 && y_top_dem > y_bot_dem) {
            top.face_y0 = y_top_dem;
            bottom.face_y0 = y_bot_dem;
        }
        top.x_lo = -x_half_plate;
        top.x_hi = x_half_plate;
        bottom.x_lo = -x_half_plate;
        bottom.x_hi = x_half_plate;
        printf("[BR2_G0_P1] DEM envelope y_top=%.8e y_bot=%.8e | "
               "plate_x_half=%.8e (%.0f%% of BAND_HALF=%.8e, strip full=%.8e)\n",
               top.face_y0, bottom.face_y0, x_half_plate,
               plate_x_frac * 100.0, BAND_HALF, 2.0 * BAND_HALF);
        printf("[BR2_G0_P1] motion: top→-U_MAX  bottom FIXED; "
               "contact/display narrower than DEM strip\n");

        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
        plate_contact_set_ramp(&bottom, 0.0, T_RAMP);
        g_top = &top;
        g_bot = &bottom;

        rigid_display_clear(&g_plates);
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
            printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
            rigid_display_clear(&g_plates);
        } else {
            plate_display_fit_contact(top.face_y0, bottom.face_y0, x_half_plate);
        }
    }
#elif defined(BR2_G0_P2)
    /* P2 Classical Brazilian: finite contact arc half-angle α (chord width).
     * Default dual-plate: face_y0=±Rd (analytic).
     * BOTFIXED: seat to outer AABB/DEM poles then bottom u=0 (no permanent gap). */
    {
        const double alpha_rad = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
        double x_half_arc = RD * sin(alpha_rad);
        if (x_half_arc < SPACING) x_half_arc = SPACING;
        top.x_lo = -x_half_arc;
        top.x_hi = x_half_arc;
        bottom.x_lo = -x_half_arc;
        bottom.x_hi = x_half_arc;

#ifdef BR2_P2_BOTFIXED
        {
            int i;
            double y_top_dem = -1.0e300, y_bot_dem = 1.0e300;
            double y_top_fem = -1.0e300, y_bot_fem = 1.0e300;
            int n_dem = 0, n_fem = 0;
            for (i = 0; i < sphere_num; ++i) {
                double yt, yb;
                if (sphere_motion_mode[i] != MOTION_FREE) continue;
                yt = sphere_y[i] + sphere_radius[i];
                yb = sphere_y[i] - sphere_radius[i];
                if (yt > y_top_dem) y_top_dem = yt;
                if (yb < y_bot_dem) y_bot_dem = yb;
                n_dem++;
            }
            for (i = 0; i < node_num; ++i) {
                if (g_y0[i] > y_top_fem) y_top_fem = g_y0[i];
                if (g_y0[i] < y_bot_fem) y_bot_fem = g_y0[i];
                n_fem++;
            }
            /* Outer envelope of FEM AABB poles + free DEM sphere extremities */
            top.face_y0 = -1.0e300;
            bottom.face_y0 = 1.0e300;
            if (n_dem > 0 && y_top_dem > y_bot_dem) {
                if (y_top_dem > top.face_y0) top.face_y0 = y_top_dem;
                if (y_bot_dem < bottom.face_y0) bottom.face_y0 = y_bot_dem;
            }
            if (n_fem > 0 && y_top_fem > y_bot_fem) {
                if (y_top_fem > top.face_y0) top.face_y0 = y_top_fem;
                if (y_bot_fem < bottom.face_y0) bottom.face_y0 = y_bot_fem;
            }
            if (!(top.face_y0 > bottom.face_y0)) {
                top.face_y0 = RD;
                bottom.face_y0 = -RD;
                printf("[BR2_G0_P2] BOTFIXED seat FALLBACK ±Rd (no FEM/DEM poles)\n");
            } else {
                printf("[BR2_G0_P2] BOTFIXED seat: face_y=[%.8e,%.8e] "
                       "DEM=[%.8e,%.8e] n=%d  FEM_AABB=[%.8e,%.8e] n=%d  "
                       "(outer poles; initial gap closed)\n",
                       top.face_y0, bottom.face_y0,
                       (n_dem > 0) ? y_top_dem : 0.0,
                       (n_dem > 0) ? y_bot_dem : 0.0, n_dem,
                       (n_fem > 0) ? y_top_fem : 0.0,
                       (n_fem > 0) ? y_bot_fem : 0.0, n_fem);
            }
        }
        printf("[BR2_G0_P2] Classical contact: seat poles + α=%d°  x_half=%.6e "
               "(chord approx Rd*sinα)\n",
               BR2_P2_ALPHA_DEG, x_half_arc);
        printf("[BR2_G0_P2] motion: top→-U_MAX  bottom FIXED after seat\n");
#else
        top.face_y0 = RD;
        bottom.face_y0 = -RD;
        printf("[BR2_G0_P2] Classical contact: y=±Rd  α=%d°  x_half=%.6e "
               "(chord approx Rd*sinα; NOT DEM envelope)\n",
               BR2_P2_ALPHA_DEG, x_half_arc);
        printf("[BR2_G0_P2] motion: dual plate ±U_MAX (same G0); Ft/Ramp frozen to G0\n");
#endif
        printf("[BR2_G0_P2] OUT=%s  goal=approach Hondros characteristics\n",
               g_out_dir);

        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
#ifdef BR2_P2_BOTFIXED
        plate_contact_set_ramp(&bottom, 0.0, T_RAMP);
#else
        plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
#endif
        g_top = &top;
        g_bot = &bottom;

        rigid_display_clear(&g_plates);
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
            printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
            rigid_display_clear(&g_plates);
        } else {
            plate_display_fit_contact(top.face_y0, bottom.face_y0, x_half_arc);
        }
    }
#elif defined(BR2_BPM_L3XBC_PUREDEM)
    /* PUREDEM: arc Brazilian plate; FREE contact gated by puredem_in_patch. */
    {
        const double alpha_rad = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
#if defined(BR2_PUREDEM_ELLIPSE_PATCH) || defined(BR2_PUREDEM_FULLDISK)
        /* Ellipse / full-disk: plate x from puredem_plate_x_half().
         * FULLDISK keeps PUREDEM_PLATE_X_HALF (=band035 0.0175) so loading
         * arc matches corridor M1; only DEM FREE domain is the full disk. */
        double x_half_plate = puredem_plate_x_half();
#else
        /* Strip PUREDEM: plate x-window must match DEM corridor BAND_HALF. */
        double x_half_plate = (double)BAND_HALF;
#endif
        if (x_half_plate < SPACING) x_half_plate = SPACING;
        top.face_y0 = RD;
        bottom.face_y0 = -RD;
        top.x_lo = -x_half_plate;
        top.x_hi = x_half_plate;
        bottom.x_lo = -x_half_plate;
        bottom.x_hi = x_half_plate;
        /* V2 stems / V3 transition: real Brazilian arc at Rd.
         * V1 ellipse-only used ay*Rd so plate could reach FREE poles. */
#ifdef BR2_BPM_L3XBC_MAP_M1
        printf("[L3XBC_MAP] M1+M2 local multi-sphere weighted "
               "(K<=3, theta_max=2*atan(Rmean/Rd), g_max=2*Rmean; "
               "no remote hard remap; uncovered_load logged)\n");
#else
        printf("[L3XBC_MAP] M0 empty-bin hard remap to adjacent owners\n");
#endif
#if defined(BR2_PUREDEM_POLAR_STEMS) || defined(BR2_PUREDEM_POLAR_TRANSITION)
        plate_contact_set_arc(&top, RD, alpha_rad);
        plate_contact_set_arc(&bottom, RD, alpha_rad);
#elif defined(BR2_PUREDEM_ELLIPSE_PATCH)
        {
            const double arc_R_plate = puredem_patch_ay();
            plate_contact_set_arc(&top, arc_R_plate, alpha_rad);
            plate_contact_set_arc(&bottom, arc_R_plate, alpha_rad);
        }
#else
        /* Strip and FULLDISK: Hertz arc at Rd, alpha frozen. */
        plate_contact_set_arc(&top, RD, alpha_rad);
        plate_contact_set_arc(&bottom, RD, alpha_rad);
#endif
#ifdef BR2_PUREDEM_POLAR_TRANSITION
        printf("[L3XBC_PUREDEM] arc plate x=[%.6f,%.6f] ax=%.2f ay=%.2f "
               "trans_half=%.2f trans_h=%.3f arc_R=%.6f(=Rd) alpha=%d "
               "(FEM/Proxy polar; DEM FREE ellipse only)\n",
               top.x_lo, top.x_hi, PATCH_AX_RD, PATCH_AY_RD,
               TRANS_HALF_RD, TRANS_H_RD, RD, BR2_P2_ALPHA_DEG);
#elif defined(BR2_PUREDEM_POLAR_STEMS)
        printf("[L3XBC_PUREDEM] arc plate x=[%.6f,%.6f] ax=%.2f ay=%.2f "
               "stem=%.2f arc_R=%.6f(=Rd) alpha=%d\n",
               top.x_lo, top.x_hi, PATCH_AX_RD, PATCH_AY_RD, STEM_HALF_RD,
               RD, BR2_P2_ALPHA_DEG);
#elif defined(BR2_PUREDEM_ELLIPSE_PATCH)
        printf("[L3XBC_PUREDEM] arc plate x=[%.6f,%.6f] ax=%.2f ay=%.2f "
               "arc_R=%.6f alpha=%d\n",
               top.x_lo, top.x_hi, PATCH_AX_RD, PATCH_AY_RD,
               puredem_patch_ay(), BR2_P2_ALPHA_DEG);
#elif defined(BR2_PUREDEM_FULLDISK)
        printf("[L3XBC_PUREDEM] FULLDISK DEM FREE; arc plate x=[%.6f,%.6f] "
               "plate_x_half=%.6f(=M1 band035 lock) arc_R=%.6f alpha=%d\n",
               top.x_lo, top.x_hi, x_half_plate, RD, BR2_P2_ALPHA_DEG);
#else
        printf("[L3XBC_PUREDEM] arc plate x=[%.6f,%.6f] alpha=%d\n",
               top.x_lo, top.x_hi, BR2_P2_ALPHA_DEG);
#endif
        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
#ifdef BR2_L2MECH_LOAD
        /* Exp-A: parabolic accel→const |v| on BOTH plates (symmetric Brazilian).
         * Each |v| = U_MAX/T_RAMP → relative close rate matches legacy dual
         * linear ramp. Bottom-fixed omitted here: without seat, fixed bottom
         * never engages (gap ~1.6e-3 >> early parab u). */
        {
            const double v_plate = disp_close / T_RAMP;
            plate_contact_set_parab_vel(&top, -v_plate, T_RAMP);
            plate_contact_set_parab_vel(&bottom, +v_plate, T_RAMP);
            printf("[L2mech] Exp-A PARAB_VEL dual |v|=%.6e T=%.3e "
                   "(band/plate_x_half unchanged)\n",
                   v_plate, T_RAMP);
        }
#else
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
        plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
#endif
        g_top = &top;
        g_bot = &bottom;
        rigid_display_clear(&g_plates);
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
            printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
            rigid_display_clear(&g_plates);
        } else {
            plate_display_fit_contact(top.face_y0, bottom.face_y0, x_half_plate);
        }
    }
#elif defined(BR2_BPM_DEMARC)
    {
        const double alpha_rad = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
        top.face_y0 = RD;
        bottom.face_y0 = -RD;
        top.x_lo = -BAND_HALF;
        top.x_hi = BAND_HALF;
        bottom.x_lo = -BAND_HALF;
        bottom.x_hi = BAND_HALF;
        printf("[%s] circular indentor r=Rd alpha=%d  "
               "DEM-only (d+R)-Rd |x|<=BAND_HALF FEM skip\n",
               BPM_L3_TAG, BR2_P2_ALPHA_DEG);
        printf("[%s] motion: dual plate pm U_MAX (same N0); no flat VTK Ft=%.3e\n",
               BPM_L3_TAG, FT_NOW);
        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
        plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
        plate_contact_set_arc(&top, RD, alpha_rad);
        plate_contact_set_arc(&bottom, RD, alpha_rad);
#ifdef BR2_BPM_L3CSE
        l3cse_seat_arc(&top, &bottom);
#endif
        g_top = &top;
        g_bot = &bottom;
        rigid_display_clear(&g_plates);
    }
#elif defined(BR2_BPM_L3ARC)
    {
        const double alpha_rad = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
        double x_half_arc = RD * sin(alpha_rad);
        if (x_half_arc < SPACING) x_half_arc = SPACING;
        top.face_y0 = RD;
        bottom.face_y0 = -RD;
        top.x_lo = -x_half_arc;
        top.x_hi = x_half_arc;
        bottom.x_lo = -x_half_arc;
        bottom.x_hi = x_half_arc;
        plate_contact_set_arc(&top, RD, alpha_rad);
        plate_contact_set_arc(&bottom, RD, alpha_rad);
        printf("[BR2_BPM_L3ARC] circular indentor r=Rd alpha=%d  "
               "center=(0,u) FREE mapped by (d+R)-Rd in sector\n",
               BR2_P2_ALPHA_DEG);
        printf("[BR2_BPM_L3ARC] motion: dual plate pm U_MAX (same N0); not flat\n");
        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
        plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
        plate_contact_set_arc(&top, RD, alpha_rad);
        plate_contact_set_arc(&bottom, RD, alpha_rad);
        g_top = &top;
        g_bot = &bottom;
        rigid_display_clear(&g_plates);
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
            printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
            rigid_display_clear(&g_plates);
        } else {
            plate_display_fit_contact(top.face_y0, bottom.face_y0, x_half_arc);
        }
    }
#elif defined(BR2_BPM_L3A)
    /* Frozen N0 network; only load boundary: y=±Rd + finite arc α. */
    {
        const double alpha_rad = (double)BR2_P2_ALPHA_DEG * M_PI / 180.0;
        double x_half_arc = RD * sin(alpha_rad);
        if (x_half_arc < SPACING) x_half_arc = SPACING;
        top.face_y0 = RD;
        bottom.face_y0 = -RD;
        top.x_lo = -x_half_arc;
        top.x_hi = x_half_arc;
        bottom.x_lo = -x_half_arc;
        bottom.x_hi = x_half_arc;
        printf("[BR2_BPM_L3A] load boundary: y=pm Rd  alpha=%d  x_half=%.6e "
               "(Rd*sin(a); NOT DEM pole seat, NOT 5-share)\n",
               BR2_P2_ALPHA_DEG, x_half_arc);
        printf("[BR2_BPM_L3A] motion: dual plate pm U_MAX (same N0/G0)\n");
        g_plate_seat_top = 0.0;
        g_plate_seat_bot = 0.0;
        plate_contact_reset(&top);
        plate_contact_reset(&bottom);
        plate_contact_set_ramp(&top, -disp_close, T_RAMP);
        plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
        g_top = &top;
        g_bot = &bottom;
        rigid_display_clear(&g_plates);
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
            printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
            rigid_display_clear(&g_plates);
        } else {
            plate_display_fit_contact(top.face_y0, bottom.face_y0, x_half_arc);
        }
    }
#else
    /* G0_F load-geom freeze: cover FREE/DEM strip only; seat on DEM poles. */
    {
        int si;
        double y_top_dem = -1.0e300, y_bot_dem = 1.0e300;
        const double x_half_plate = PLATE_X_HALF;
        int n_env = 0;
        for (si = 0; si < sphere_num; ++si) {
            double yt, yb, x;
            if (sphere_motion_mode[si] != MOTION_FREE) continue;
            x = sphere_x[si];
            if (x < -x_half_plate || x > x_half_plate) continue;
            yt = sphere_y[si] + sphere_radius[si];
            yb = sphere_y[si] - sphere_radius[si];
            if (yt > y_top_dem) y_top_dem = yt;
            if (yb < y_bot_dem) y_bot_dem = yb;
            n_env++;
        }
        if (n_env > 0 && y_top_dem > y_bot_dem) {
            top.face_y0 = y_top_dem;
            bottom.face_y0 = y_bot_dem;
        } else {
            printf("[BR2_G0] WARN: DEM envelope empty; keep face_y0=±Rd\n");
        }
        top.x_lo = -x_half_plate;
        top.x_hi = x_half_plate;
        bottom.x_lo = -x_half_plate;
        bottom.x_hi = x_half_plate;
        printf("[BR2_G0] load-geom freeze: x=[%.6f,%.6f] "
               "face_y0=[%.8e,%.8e] n_FREE_in_plate=%d "
               "(kn/ks/ft/Bond/contact unchanged)\n",
               top.x_lo, top.x_hi, top.face_y0, bottom.face_y0, n_env);
#ifdef BR2_G0_LOAD_B1
        b1_collect_share(&top, &bottom);
#endif
    }
    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    plate_contact_set_ramp(&top, -disp_close, T_RAMP);
    plate_contact_set_ramp(&bottom, +disp_close, T_RAMP);
    g_top = &top;
    g_bot = &bottom;

    rigid_display_clear(&g_plates);
    if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &g_plates) != 0) {
        printf("[BR2] WARN: plate display mesh not loaded (VTK Plate_* skipped)\n");
        rigid_display_clear(&g_plates);
    } else {
        plate_display_fit_contact(top.face_y0, bottom.face_y0, PLATE_X_HALF);
    }
#endif

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
#ifdef BR2_BPM_DEMARC
    top.contacts_fem = 0;
    top.reaction_fem = 0.0;
    top.max_pen_fem = 0.0;
    bottom.contacts_fem = 0;
    bottom.reaction_fem = 0.0;
    bottom.max_pen_fem = 0.0;
#else
    plate_contact_apply_to_fem(&top, NULL);
#endif
    plate_contact_apply_to_dem(&top, NULL);
#ifndef BR2_BPM_DEMARC
    plate_contact_apply_to_fem(&bottom, NULL);
#endif
    plate_contact_apply_to_dem(&bottom, NULL);
#ifdef BR2_G0_LOAD_B1
    b1_share_dem(&top, g_b1_top_id, g_b1_n_top);
    b1_share_dem(&bottom, g_b1_bot_id, g_b1_n_bot);
#endif
    printf("[BR2] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem, bottom.contacts_fem, bottom.contacts_dem);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp_use);
#ifdef BR2_L2MECH_LOAD
    printf("[L2mech] damp switches: RAYLEIGH0=%d LIGHT_DAMP=%d "
           "fem_damp=%.3e dem_damp=%.3e\n",
#ifdef BR2_L2MECH_RAYLEIGH0
           1,
#else
           0,
#endif
#ifdef BR2_L2MECH_LIGHT_DAMP
           1,
#else
           0,
#endif
           fem_damp_use, dem_damp_use);
#endif
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
#ifdef BR2_BPM_L3XBC_PUREDEM
    plate_ops.apply_fem = NULL; /* DEM-only: no plate→FEM */
#else
    plate_ops.apply_fem = plates_apply_fem;
#endif
    plate_ops.apply_dem = plates_apply_dem;

    csv = br2_fopen("/curve/history.csv", "w");
    dat = br2_fopen("/curve/prototype_history.dat", "w");
    fd_pu = br2_fopen("/curve/force_displacement.csv", "w");
    fd_bond = br2_fopen("/curve/bond_history.csv", "w");
    fd_bratio = br2_fopen("/curve/broken_ratio.csv", "w");
    stress_fp = br2_fopen("/monitor/CenterStress.csv", "w");
    ev = br2_fopen("/events/bond_break.csv", "w");
    fd_pairs = br2_fopen("/monitor/plate_contact_pairs.csv", "w");
    fd_psum = br2_fopen("/monitor/plate_contact_summary.csv", "w");
    if (!csv) { prototype_finalize(); return 1; }
    have_hist = 1;
    if (dat) {
        have_dat = 1;
        fprintf(dat, "# step time load disp reaction_top reaction_bottom residual "
                "KE SE TotalEnergy PF_force FF_force PF_active bond_break "
                "gap_u_max tx_ok pfa_ok bal_ok\n");
    }
    fprintf(csv,
            "step,time,load,disp,reaction_top,reaction_bottom,residual,"
            "KE,SE,TotalEnergy,PF_force,FF_force,PF_active,bond_break,"
            "gap_u_max,tx_ok,pfa_ok,bal_ok\n");
    if (fd_pu) {
        have_pu = 1;
        fprintf(fd_pu,
                "step,time,disp,load,reaction_top,reaction_bottom,residual\n");
    }
    if (fd_bond) {
        have_bondh = 1;
        fprintf(fd_bond,
                "step,time,"
                "PP_total,PP_alive,PP_broken,"
                "PF_total,PF_alive,PF_broken,"
                "FF_total,FF_alive,FF_broken\n");
    }
    if (fd_bratio) {
        have_bratio = 1;
        fprintf(fd_bratio,
                "step,time,broken_total,bond_total,broken_ratio,"
                "PP_broken,PF_broken,FF_broken\n");
    }
    if (stress_fp) {
        have_stress = 1;
        fprintf(stress_fp,
                "step,time,P,sxx_fem,syy_fem,sxx_hondros,syy_hondros,"
                "err_t,err_c,ratio_fem,ratio_hondros,err_ratio,n_tet\n");
    }
    if (ev) {
        have_ev = 1;
        fprintf(ev, "step,time,bond_id,bond_type\n");
        /* keep open for Phase-2 event logging */
    }
    if (fd_pairs) {
        fprintf(fd_pairs, "step,time,plate,kind,x,y,z\n");
    }
    if (fd_psum) {
        fprintf(fd_psum,
                "step,time,"
                "top_contacts_fem,top_contacts_dem,bot_contacts_fem,bot_contacts_dem,"
                "top_reaction_fem,top_reaction_dem,bot_reaction_fem,bot_reaction_dem\n");
    }
#ifdef BR2_L2MECH_LOAD
    fd_l2mech = br2_fopen("/monitor/l2mech_center.csv", "w");
    if (fd_l2mech) {
        fprintf(fd_l2mech,
                "step,t,u,P,sigma_t_center,sigma_t_core_over_polar,"
                "fn_core_max,fn_polar_max,KE,IE,KE_over_IE,n_broken\n");
        fflush(fd_l2mech);
    }
#endif
    n_ff_all = n_ff;
    fd_ffsum = br2_fopen("/monitor/ff_overload_summary.csv", "w");
    fd_ffsnap = br2_fopen("/monitor/ff_bond_snap.csv", "w");
    fd_ffbrk = br2_fopen("/monitor/ff_break_at_time.csv", "w");
#ifdef BR2_BPM_L3PP
    fd_ppstab = br2_fopen("/monitor/pp_stability.csv", "w");
    if (fd_ppstab) {
        fprintf(fd_ppstab,
                "step,time,n_overlap_unbonded,n_deep_gt_0.1,"
                "max_overlap_rel,max_overlap,max_F,max_v,n_new_break\n");
        fflush(fd_ppstab);
    }
#endif
#ifdef BR2_BPM_L3PP_LEDGER
    fd_ppledger = br2_fopen("/monitor/pp_contact_ledger.csv", "w");
    if (fd_ppledger) {
        fprintf(fd_ppledger,
                "step,time,n_ff_alive,n_overlap,n_applied,n_skip_bond,"
                "n_skip_bond_ff,n_skip_bond_pf,n_skip_dist_eps,"
                "n_ov_ff,n_ov_fp,n_app_ff,n_app_fp,n_close_cross,n_vdt_gt_Rmin,"
                "max_ov,max_rel,max_F_pp,sum_F_pp,max_vclose_dt,max_vrel_dt,"
                "min_dist_over_lim,max_v_free,dt,n_new_break,"
                "n_pf_extra,max_rel_pf_extra\n");
        fflush(fd_ppledger);
    }
#endif
#ifdef BR2_BPM_L3PFE
    fd_pfene = br2_fopen("/monitor/pf_energy_ledger.csv", "w");
    if (fd_pfene) {
        fprintf(fd_pfene,
                "step,time,n_pf_active,n_pf_broken,n_ff_active,"
                "PE_pf,PE_pf_comp,PE_pf_ten,PE_ff,KE_free,"
                "max_v_free,max_p_free,max_vrel_fp,max_p_fp,max_F_pf,"
                "max_F_pp,max_stretch_rel_pf,"
                "max_rel_pf_bonded,max_rel_pf_unbonded,n_fp_overlap,"
                "max_overlap_rel,sum_F_pp,n_skip_bond_pf,max_rel_pf_extra,"
                "n_new_break\n");
        fflush(fd_pfene);
    }
#endif
#ifdef BR2_BPM_L3PFD
    fd_pfdeb = br2_fopen("/monitor/pf_debond_ledger.csv", "w");
    if (fd_pfdeb) {
        fprintf(fd_pfdeb,
                "step,time,n_pf,n_trig_th0,n_trig_th03,n_trig_stretch,"
                "sum_PE_pf,W_th0,W_th03,W_stretch,"
                "n_free_pf,n_free_iso,n_free_th03,max_stretch,min_ff_ratio,"
                "n_new_break\n");
        fflush(fd_pfdeb);
    }
#endif
#ifdef BR2_BPM_L3PFB
    fd_pfb = br2_fopen("/monitor/pf_break_ledger.csv", "w");
    if (fd_pfb) {
        fprintf(fd_pfb,
                "step,time,n_pf_active,n_pf_broken,n_new_pf,"
                "n_break_stretch,n_break_iso,PE_pf,KE_free,"
                "max_overlap_rel,max_overlap,contact_lost,max_stretch\n");
        fflush(fd_pfb);
    }
#endif
#ifdef BR2_CONTACT_SYM_LEDGER
    fd_csd = br2_fopen("/monitor/contact_sym_ledger.csv", "w");
    if (fd_csd) {
        fprintf(fd_csd,
                "step,time,n_top_dem,n_bot_dem,n_top_fem,n_bot_fem,"
                "Rdem_top,Rdem_bot,R_top,R_bot,R_bot_over_top,"
                "pen_top,pen_bot,"
                "xtop_mean,xtop_min,xtop_max,xbot_mean,xbot_min,xbot_max,"
                "n_ff_broken,n_pf_broken\n");
        fflush(fd_csd);
    }
#endif
#ifdef BR2_BPM_L3KST
    fd_kst = br2_fopen("/monitor/kinematics_ledger.csv", "w");
    if (fd_kst) {
        fprintf(fd_kst,
                "step,time,u_top,u_bot,abs_u_diff,v_top,v_bot,v_sum,"
                "Cy_top,Cy_bot,"
                "n_top_dem,n_bot_dem,n_top_fem,n_bot_fem,"
                "Rdem_top,Rdem_bot,R_top,R_bot,R_bot_over_top,P_top_over_bot,"
                "pen_top,pen_bot\n");
        fflush(fd_kst);
    }
#endif
#ifdef BR2_BPM_L3PCF
    fd_pcf_hits = br2_fopen("/monitor/polar_fn_hits.csv", "w");
    if (fd_pcf_hits) {
        fprintf(fd_pcf_hits, "step,time,plate,rank,id,x,y,R,pen,gap,fn\n");
        fflush(fd_pcf_hits);
    }
    fd_pcf_sum = br2_fopen("/monitor/polar_fn_summary.csv", "w");
    if (fd_pcf_sum) {
        fprintf(fd_pcf_sum,
                "step,time,n_top,n_bot,sum_top,sum_bot,max_top,max_bot,"
                "mean_top,mean_bot,P_top_over_bot,R_bot_over_top\n");
        fflush(fd_pcf_sum);
    }
    fd_pcf_pairs = br2_fopen("/monitor/polar_fn_pairs.csv", "w");
    if (fd_pcf_pairs) {
        fprintf(fd_pcf_pairs,
                "step,time,id_top,id_bot,x_top,x_bot,dx,fn_top,fn_bot,"
                "fn_ratio,pen_top,pen_bot,tag\n");
        fflush(fd_pcf_pairs);
    }
#endif
#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
    fd_xbh = br2_fopen("/monitor/mapx_ledger.csv", "w");
    if (fd_xbh) {
        fprintf(fd_xbh,
                "step,time,nbin_top,nbin_bot,eff_top,eff_bot,miss_top,miss_bot,"
                "P_top,P_bot,P_ratio,sumxF_top,sumxF_bot,"
                "loss_top,loss_bot,xloss_top,xloss_bot,loss_delta,"
                "uncovered_top,uncovered_bot\n");
        fflush(fd_xbh);
    }
#endif
    if (fd_ffsum) {
        fprintf(fd_ffsum,
                "step,time,n_alive,n_broken,n_will,n_ten,n_comp,n_r50,n_r90,"
                "max_fn,max_fn_over_ft,max_y_over_Rd,max_r_over_Rd,"
                "polar_alive,polar_broken,polar_ten,polar_r90,polar_max_fn,polar_max_ratio,"
                "core_alive,core_broken,core_ten,core_r90,core_max_fn,core_max_ratio,"
                "band_alive,band_r90,"
                "top_contacts_fem,top_contacts_dem,bot_contacts_fem,bot_contacts_dem,"
                "top_reaction_fem,top_reaction_dem,bot_reaction_fem,bot_reaction_dem\n");
    }
    if (fd_ffsnap) {
        fprintf(fd_ffsnap,
                "step,time,tag,bond,x,y,r_over_Rd,y_over_Rd,region,"
                "fn,fs,ft,fn_over_ft,active,break_step,break_force\n");
    }
    if (fd_ffbrk) {
        fprintf(fd_ffbrk,
                "step,time,bond,x,y,r_over_Rd,y_over_Rd,region,"
                "fn_break,ft,fn_over_ft\n");
    }

    write_vtk_snapshot(0);
    have_vtk = 1;
#ifdef BR2_BPM_L3XBC_TOPO_ONLY
    printf("[L3XBC_TOPO_ONLY] step0 VTK written; skip loading (topology audit)\n");
    prototype_finalize();
    return 0;
#endif

    g_top_pairs = &top_pairs;
    g_bot_pairs = &bot_pairs;

    for (step = 0; step <= MAX_STEPS; ++step) {
        int tx_ok = 0, pfa_ok = 0, bal_ok = 0;
#ifdef BR2_BPM_L3PP_LEDGER
        int n_ff_alive_now = 0;
#endif
        top_pairs.n = 0;
        bot_pairs.n = 0;
        steps_end = step;
#ifdef BR2_BPM_L3PP_LEDGER
        {
            FILE *fd_ppdump = NULL;
#ifdef BR2_BPM_L3PFE
            if (step == 12000 || step == 16250 || step == 17836 || step == 18650) {
#else
            if (step == 16250 || step == 17836 || step == 18650) {
#endif
                char pbuf[80];
                sprintf(pbuf, "/monitor/pp_pairs_%06d.csv", step);
                fd_ppdump = br2_fopen(pbuf, "w");
                if (fd_ppdump) {
                    fprintf(fd_ppdump,
                            "i,j,mi,mj,kind,dist,lim,overlap,overlap_rel,"
                            "has_active_bond,skip,F,vrel,vclose,vclose_dt,"
                            "cross_center,vdt_over_Rmin\n");
                    pp_contact_set_pair_dump(fd_ppdump);
                }
            }
            coupling_step(&plate_ops, damp_free_spheres, dem_damp_use);
            pp_contact_set_pair_dump(NULL);
            if (fd_ppdump) fclose(fd_ppdump);
        }
#else
        coupling_step(&plate_ops, damp_free_spheres, dem_damp_use);
#endif
        {
            FfOverloadStat st;
            int n_c_dem, n_c_fem, do_sum;
            ff_collect(&st);
            n_c_dem = top.contacts_dem + bottom.contacts_dem;
            n_c_fem = top.contacts_fem + bottom.contacts_fem;
            if (first_dem_step < 0 && n_c_dem > 0) {
                first_dem_step = step;
                fc_polar_ratio = st.polar_max_ratio;
                fc_core_ratio = st.core_max_ratio;
                write_ff_snap(fd_ffsnap, step, proto_time, "first_dem_contact");
            }
#ifdef BR2_BPM_PACK
            if (st.core_max_ratio > max_core_ratio)
                max_core_ratio = st.core_max_ratio;
            if (first_dem_both_step < 0 &&
                top.contacts_dem > 0 && bottom.contacts_dem > 0) {
                first_dem_both_step = step;
                fc_n_top_dem = top.contacts_dem;
                fc_n_bot_dem = bottom.contacts_dem;
            }
#endif
            if (first_ff_pre_step < 0 && st.n_will > 0) {
                first_ff_pre_step = step;
                fb_n_will = st.n_will;
                fb_polar_r90 = st.polar_r90;
                fb_core_r90 = st.core_r90;
                fb_polar_ratio = st.polar_max_ratio;
                fb_core_ratio = st.core_max_ratio;
                write_ff_snap(fd_ffsnap, step, proto_time, "first_break_pre");
#ifdef BR2_BPM_L3XBC_PUREDEM
                write_puredem_field_report(step, proto_time);
#endif
            }
#ifdef BR2_PUREDEM_FIELD_AUDIT
            if (!field_audit_stop && step > 0) {
                double util_mat = (FIELD_AUDIT_FT > 0.0)
                    ? (st.max_fn / (double)FIELD_AUDIT_FT) : 0.0;
                if (util_mat >= FIELD_AUDIT_UTIL) {
                field_audit_stop = 1;
                write_vtk_snapshot(step);
                write_puredem_field_report(step, proto_time);
                printf("[PUREDEM_FIELD_AUDIT] stop util=%.4f step=%d "
                       "max_fn=%.4e Ft_mat=%.1f (immortal; no fracture)\n",
                       util_mat, step, st.max_fn, (double)FIELD_AUDIT_FT);
                {
                    FILE *fa = br2_fopen("/report/puredem_field_audit.csv", "w");
                    if (fa) {
                        fprintf(fa, "step,time,max_fn,Ft_mat,max_fn_over_Ft,target,status\n");
                        fprintf(fa, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,STOP_UTIL\n",
                                step, proto_time, st.max_fn,
                                (double)FIELD_AUDIT_FT, util_mat,
                                (double)FIELD_AUDIT_UTIL);
                        fclose(fa);
                    }
                }
                }
            }
#endif
            if (step == 0)
                write_ff_snap(fd_ffsnap, step, proto_time, "step0");
            if (!did_snap_half && n_ff_all > 0 &&
                st.n_broken * 2 >= n_ff_all) {
                did_snap_half = 1;
                write_ff_snap(fd_ffsnap, step, proto_time, "half_broken");
            }
            if (!did_snap_90 && n_ff_all > 0 &&
                st.n_broken * 10 >= n_ff_all * 9) {
                did_snap_90 = 1;
                write_ff_snap(fd_ffsnap, step, proto_time, "ninety_broken");
            }
            do_sum = (step <= 20000) || (step % SAMPLE_EVERY == 0) ||
                     (st.n_will > 0) || (n_c_dem > 0);
            if (do_sum)
                write_ff_summary_row(fd_ffsum, step, proto_time, &st, &top, &bottom);
            if (ff_all_broken_step < 0 && n_ff_all > 0 && st.n_alive == 0)
                ff_all_broken_step = step;
            if (first_dem_step >= 0 && contact_lost_step < 0 &&
                n_c_dem == 0 && n_c_fem == 0)
                contact_lost_step = step;
#ifdef BR2_BPM_L3PP_LEDGER
            n_ff_alive_now = st.n_alive;
#endif
        }
        n_new_break = bond_check_break(step);
        if (n_new_break < 0) n_new_break = 0;
#if defined(BR2_BPM_L3PFB) && !defined(BR2_BPM_L3XBC_PUREDEM)
        n_new_break += l3pfb_check_break(step);
#endif
#ifdef BR2_BPM_L3KST
        if (!did_kst_break && n_new_break > 0) {
            write_l3kst_strip("first_break", step, proto_time);
            did_kst_break = 1;
        }
#endif
        event_count += log_new_breaks(ev, step, proto_time);
        log_ff_breaks_at_time(fd_ffbrk, step, proto_time);
#ifdef BR2_BPM_L3PP
        if (fd_ppstab &&
            (step == 0 || n_new_break > 0 || step % SAMPLE_EVERY == 0 ||
             (step <= 20000 && step % 50 == 0)))
            write_pp_stability_row(fd_ppstab, step, proto_time, n_new_break);
#endif
#ifdef BR2_BPM_L3PP_LEDGER
        if (fd_ppledger && step >= L3PPD_WIN_LO && step <= L3PPD_WIN_HI)
            write_pp_contact_ledger(fd_ppledger, step, proto_time,
                                    n_ff_alive_now, n_new_break);
#ifdef BR2_BPM_L3PFE
        if (fd_pfene &&
            (step == 0 || n_new_break > 0 ||
             (step < 10000 && step % 200 == 0) ||
             (step >= 10000 && step <= L3PPD_WIN_HI && step % 50 == 0)))
            write_pf_energy_ledger(fd_pfene, step, proto_time, n_new_break);
#endif
#ifdef BR2_BPM_L3PFD
        if (fd_pfdeb &&
            (step == 0 || n_new_break > 0 ||
             step == 1325 || step == 5929 ||
             (step < 10000 && step % 200 == 0) ||
             (step >= 10000 && step <= L3PPD_WIN_HI && step % 50 == 0)))
            write_pf_debond_ledger(fd_pfdeb, step, proto_time, n_new_break);
#endif
#ifdef BR2_BPM_L3PFB
        if (fd_pfb &&
            (step == 0 || n_new_break > 0 ||
             (step < 10000 && step % 200 == 0) ||
             (step >= 10000 && step <= L3PPD_WIN_HI && step % 50 == 0)))
            write_l3pfb_ledger(fd_pfb, step, proto_time,
                              g_l3pfb_n_st + g_l3pfb_n_iso, contact_lost_step);
#endif
#ifdef BR2_CONTACT_SYM_LEDGER
        if (fd_csd && step <= L3CSD_WIN_HI)
            write_l3csd_ledger(fd_csd, step, proto_time, &top, &bottom,
                               &top_pairs, &bot_pairs);
        if (step == 7 || step == 8 || step == 1325 || step == 1677)
            write_l3csd_pair_dump(step, proto_time, &top_pairs, &bot_pairs,
                                  top.body_id, bottom.body_id);
        if (step >= L3CSD_WIN_HI) {
            printf("[%s] stop at step=%d first_dem=%d both=%d "
                   "top_dem=%d bot_dem=%d contact_lost=%d\n",
                   BPM_L3_TAG,
                   step, first_dem_step, first_dem_both_step,
                   fc_n_top_dem, fc_n_bot_dem, contact_lost_step);
            break;
        }
#endif
#ifdef BR2_BPM_L3KST
        if (fd_kst && step <= L3KST_WIN_HI)
            write_l3kst_kin(fd_kst, step, proto_time, &top, &bottom,
                            &kst_u_top_prev, &kst_u_bot_prev);
        if (step >= L3KST_WIN_HI) {
            printf("[L3KST] stop at step=%d first_dem=%d both=%d "
                   "max_|uT|-|uB|=%.3e max_|vT+vB|=%.3e P_top/P_bot@1325=%.4f\n",
                   step, first_dem_step, first_dem_both_step,
                   g_kst_max_absdu, g_kst_max_vsum, g_kst_ratio_1325);
            break;
        }
#endif
#ifdef BR2_BPM_L3PCF
        if (step >= L3PCF_LO && step <= L3PCF_HI)
            write_l3pcf_step(fd_pcf_hits, fd_pcf_sum, fd_pcf_pairs,
                             step, proto_time, &top, &bottom);
        if (step >= L3PCF_HI) {
            printf("[L3PCF] stop at step=%d window %d-%d first_dem=%d both=%d\n",
                   step, L3PCF_LO, L3PCF_HI,
                   first_dem_step, first_dem_both_step);
            break;
        }
#endif
#ifdef BR2_BPM_L3PCG
        if (step == L3PCG_SNAP)
            write_l3pcg_contact(step, proto_time, &top, &bottom);
        if (step >= L3PCG_SNAP) {
            printf("[L3PCG] stop at step=%d first_dem=%d both=%d\n",
                   step, first_dem_step, first_dem_both_step);
            break;
        }
#endif
#ifdef BR2_BPM_L3MAP
        if (step == L3MAP_SNAP) {
            FILE *fd_map = br2_fopen("/report/map_virtual_summary.csv", "a");
            write_l3map_step(fd_map, step, proto_time, &top, &bottom);
            if (fd_map) fclose(fd_map);
            printf("[L3MAP] stop at step=%d first_dem=%d both=%d\n",
                   step, first_dem_step, first_dem_both_step);
            break;
        }
#endif
#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
        write_l3xbh_ledger(fd_xbh, step, proto_time, &top, &bottom);
        if (step == 8 || step == 1325) {
            write_l3xbh_hits(step, &top, &bottom);
            write_l3xbh_bins(step, &top, &bottom);
        }
        if (step == 8 || step == 1325)
            printf("[%s] step=%d n=%d/%d P=%.4e/%.4e ratio=%.4f "
                   "sumxF=%.4e/%.4e\n",
                   BPM_L3_TAG, step, top.contacts_dem, bottom.contacts_dem,
                   plate_contact_reaction_total(&top),
                   plate_contact_reaction_total(&bottom),
                   (plate_contact_reaction_total(&bottom) > 1.0e-18) ?
                   plate_contact_reaction_total(&top) /
                   plate_contact_reaction_total(&bottom) : 0.0,
                   top.reaction_dem_xf, bottom.reaction_dem_xf);
        if (!did_xbh_break && n_new_break > 0) {
            write_l3xbh_hits(step, &top, &bottom);
            write_l3xbh_bins(step, &top, &bottom);
            l3xbh_print_break(step);
            printf("[%s] first_break n=%d/%d P=%.4e/%.4e ratio=%.4f "
                   "sumxF=%.4e/%.4e\n",
                   BPM_L3_TAG, top.contacts_dem, bottom.contacts_dem,
                   plate_contact_reaction_total(&top),
                   plate_contact_reaction_total(&bottom),
                   (plate_contact_reaction_total(&bottom) > 1.0e-18) ?
                   plate_contact_reaction_total(&top) /
                   plate_contact_reaction_total(&bottom) : 0.0,
                   top.reaction_dem_xf, bottom.reaction_dem_xf);
            did_xbh_break = 1;
#ifdef BR2_BPM_L3XBH
            break; /* L3XBH: short first-break gate only */
#endif
#ifdef BR2_BPM_L3XBC
        } else if (n_new_break > 0) {
            /* Sparse path snapshots after first break (map frozen). */
            static int xbc_path_dumps;
            if (xbc_path_dumps < 8) {
                write_l3xbh_hits(step, &top, &bottom);
                write_l3xbh_bins(step, &top, &bottom);
                xbc_path_dumps++;
            }
            printf("[%s] break+ n=%d step=%d broken=%d P=%.4e/%.4e "
                   "ratio=%.4f contact_lost=%d\n",
                   BPM_L3_TAG, n_new_break, step, count_broken_total(),
                   plate_contact_reaction_total(&top),
                   plate_contact_reaction_total(&bottom),
                   (plate_contact_reaction_total(&bottom) > 1.0e-18) ?
                   plate_contact_reaction_total(&top) /
                   plate_contact_reaction_total(&bottom) : 0.0,
                   contact_lost_step);
#endif
        }
#ifdef BR2_BPM_L3XBC_PUREDEM
#ifndef BR2_PUREDEM_FIELD_AUDIT
        /* A/B fork needs first_break_pre field; stop shortly after first break. */
        if (first_ff_pre_step >= 0 && step >= first_ff_pre_step + 25) {
            printf("[L3XBC_PUREDEM] stop after first_break_pre+%d step=%d "
                   "broken=%d\n",
                   step - first_ff_pre_step, step, count_broken_total());
            break;
        }
#else
        if (field_audit_stop) {
            printf("[PUREDEM_FIELD_AUDIT] exit step=%d broken=%d\n",
                   step, count_broken_total());
            break;
        }
#endif
#endif
#ifndef BR2_PUREDEM_FIELD_AUDIT
        if (step >= L3XBH_WIN_HI) {
            printf("[%s] stop at step=%d broken=%d n=%d/%d "
                   "P_ratio=%.4f contact_lost=%d\n",
                   BPM_L3_TAG, step, count_broken_total(),
                   top.contacts_dem, bottom.contacts_dem,
                   (plate_contact_reaction_total(&bottom) > 1.0e-18) ?
                   plate_contact_reaction_total(&top) /
                   plate_contact_reaction_total(&bottom) : 0.0,
                   contact_lost_step);
            break;
        }
#endif
#endif
#ifndef BR2_PUREDEM_FIELD_AUDIT
        if (step >= L3PPD_WIN_HI) {
            printf("[%s] stop at window end step=%d ff_all_broken=%d "
                   "contact_lost=%d\n",
                   BPM_L3_TAG, step, ff_all_broken_step, contact_lost_step);
            break;
        }
#endif
#endif /* BR2_BPM_L3PP_LEDGER */
        if (!g_skip_vtk && n_new_break > 0 && !did_first_break_vtk) {
            write_vtk_snapshot(step);
            did_first_break_vtk = 1;
            have_vtk = 1;
        }
#ifdef BR2_BPM_L3PFB_VTK
        if (step == 1677 || step == 5916 || step == 9629)
            write_vtk_snapshot(step);
#endif

        R_top = plate_contact_reaction_total(&top);
        R_bot = plate_contact_reaction_total(&bottom);
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }
        load = plate_contact_load_avg(&top, &bottom);
        disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
        P_load = load;

        if (any_nan()) { fail_nan = 1; break; }

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;
        relres = ke_tot / (pe_tot + 1.0e-30);
        if (ke_tot > max_ke_tot) max_ke_tot = ke_tot;

        if (ke_tot > 1.0e2 && ke_tot > 1.0e3 * (pe_tot + 1.0e-30)) {
            fail_birth = 1;
            printf("[BR2_F] ENERGY_BIRTH step=%d\n", step);
            break;
        }

        if (proto_time >= T_RAMP) {
            if (ke_tot < ke_prev) zero_all_velocities();
            if (relres < REL_KE_TOL) settle_streak++;
            else settle_streak = 0;
        }
        ke_prev = ke_tot;

#ifdef BR2_L2MECH_LOAD
        if (fd_l2mech &&
            (step == 0 || step % 100 == 0 || n_new_break > 0 ||
             (first_ff_pre_step >= 0 && step == first_ff_pre_step))) {
            write_l2mech_center_row(fd_l2mech, step, proto_time,
                                    fabs(top.cur_offset) + fabs(bottom.cur_offset),
                                    load, ke_tot, pe_tot,
                                    count_broken_total());
        }
#endif

        if (step % SAMPLE_EVERY == 0 || step == 0) {
            measure_gap_u(&gap_max, &gap_mean, &gap_n);
            measure_tx(&pf_f, &ff_f, &n_pf_active);
            tx_ok = (pf_f > PF_FORCE_TOL && ff_f > 0.0) ? 1 : 0;
            pfa_ok = (n_pf_active > 0) ? 1 : 0;
            bal_ok = (residual < RESIDUAL_TOL) ? 1 : 0;

            if (proto_time >= T_RAMP) {
                n_post++;
                if (tx_ok) n_tx_ok++;
                if (pfa_ok) n_pfa_ok++;
                if (bal_ok) n_bal_ok++;
            }

            write_history_row(csv, dat, step, proto_time, load, disp,
                              R_top, R_bot, residual, ke_tot, pe_tot,
                              ke_tot + pe_tot, pf_f, ff_f, n_pf_active,
                              count_broken_total(), gap_max, tx_ok, pfa_ok, bal_ok);
            if (fd_pairs) {
                write_plate_pairs(fd_pairs, step, proto_time, &top_pairs,
                                  top.body_id, bottom.body_id);
                write_plate_pairs(fd_pairs, step, proto_time, &bot_pairs,
                                  top.body_id, bottom.body_id);
                fflush(fd_pairs);
            }
            if (fd_psum) {
                fprintf(fd_psum,
                        "%d,%.8e,%d,%d,%d,%d,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time,
                        top.contacts_fem, top.contacts_dem,
                        bottom.contacts_fem, bottom.contacts_dem,
                        top.reaction_fem, top.reaction_dem,
                        bottom.reaction_fem, bottom.reaction_dem);
                fflush(fd_psum);
            }

            if (fd_pu) {
                fprintf(fd_pu, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                        step, proto_time, disp, load, R_top, R_bot, residual);
                fflush(fd_pu);
            }
            measure_bond_census(&pp_t, &pp_a, &pp_b, &pf_t, &pf_a, &pf_b,
                                &ff_t, &ff_a, &ff_b);
            if (fd_bond) {
                fprintf(fd_bond,
                        "%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%d,%d\n",
                        step, proto_time,
                        pp_t, pp_a, pp_b, pf_t, pf_a, pf_b, ff_t, ff_a, ff_b);
                fflush(fd_bond);
            }
            if (fd_bratio) {
                int bt = pp_t + pf_t + ff_t;
                int bb = pp_b + pf_b + ff_b;
                double br = bt > 0 ? (double)bb / (double)bt : 0.0;
                fprintf(fd_bratio, "%d,%.8e,%d,%d,%.8e,%d,%d,%d\n",
                        step, proto_time, bb, bt, br, pp_b, pf_b, ff_b);
                fflush(fd_bratio);
            }

            sample_near_center_fem(&sxx_f, &syy_f, &n_stress);
            compute_hondros_compare(P_load, sxx_f, syy_f,
                                    &sxx_a, &syy_a, &err_t, &err_c,
                                    &ratio_fem, &ratio_h, &err_ratio);
            write_center_stress_row(stress_fp, step, proto_time, P_load,
                                    sxx_f, syy_f, sxx_a, syy_a,
                                    err_t, err_c, ratio_fem, ratio_h,
                                    err_ratio, n_stress);
        }

#ifdef BR2_PACK_ADR024_G0
        /* Overload diag: interval VTK only; do not dump every break. */
        if (step > 0 && step % VTK_EVERY == 0) {
            write_vtk_snapshot(step);
            have_vtk = 1;
        }
#else
        if (step > 0 && step % VTK_EVERY == 0) {
            write_vtk_snapshot(step);
            have_vtk = 1;
        }
#endif

        if (ff_all_broken_step >= 0 && contact_lost_step >= 0 &&
            step >= ff_all_broken_step + SAMPLE_EVERY &&
            step >= contact_lost_step + SAMPLE_EVERY) {
            printf("[FF-OVERLOAD] stop after collapse step=%d "
                   "ff_all_broken@%d contact_lost@%d\n",
                   step, ff_all_broken_step, contact_lost_step);
            break;
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2_F] step=%d t=%.3e R=%.3e/%.3e broken=%d events=%d\n",
                   step, proto_time, R_top, R_bot, count_broken_total(), event_count);
            fflush(stdout);
        }

        if (proto_time >= T_RAMP && step % REACT_CHECK_EVERY == 0) {
            if (have_prev_check) {
                double denom = fabs(R_bot_prev) + 1.0e-12;
                if (fabs(R_bot - R_bot_prev) / denom < REACT_TOL) react_streak++;
                else react_streak = 0;
            }
            R_bot_prev = R_bot;
            have_prev_check = 1;
        }

        if (proto_time >= T_RAMP && settle_streak >= SETTLE_NEED &&
            react_streak >= REACT_STREAK_NEED) {
            converged = 1;
            printf("[BR2_F] converged step=%d t=%.4e\n", step, proto_time);
            break;
        }
        proto_time += proto_dt;
    }
    fclose(csv);
    if (dat) fclose(dat);
    if (fd_pu) fclose(fd_pu);
    if (fd_bond) fclose(fd_bond);
    if (fd_bratio) fclose(fd_bratio);
    if (stress_fp) fclose(stress_fp);
    if (ev) fclose(ev);
    if (fd_pairs) fclose(fd_pairs);
    if (fd_psum) fclose(fd_psum);
    if (fd_ffsum) fclose(fd_ffsum);
    if (fd_ffsnap) fclose(fd_ffsnap);
    if (fd_ffbrk) fclose(fd_ffbrk);
#ifdef BR2_L2MECH_LOAD
    if (fd_l2mech) fclose(fd_l2mech);
#endif
#ifdef BR2_BPM_L3PP
    if (fd_ppstab) fclose(fd_ppstab);
#endif
#ifdef BR2_BPM_L3PP_LEDGER
    if (fd_ppledger) fclose(fd_ppledger);
#endif
#ifdef BR2_BPM_L3PFE
    if (fd_pfene) fclose(fd_pfene);
#endif
#ifdef BR2_BPM_L3PFD
    if (fd_pfdeb) fclose(fd_pfdeb);
    if (g_n_ff_init) { free(g_n_ff_init); g_n_ff_init = NULL; }
#endif
#ifdef BR2_BPM_L3PFB
    if (fd_pfb) fclose(fd_pfb);
    if (g_l3pfb_n_ff_init) { free(g_l3pfb_n_ff_init); g_l3pfb_n_ff_init = NULL; }
#endif
#ifdef BR2_CONTACT_SYM_LEDGER
    if (fd_csd) fclose(fd_csd);
#endif
#ifdef BR2_BPM_L3KST
    if (fd_kst) fclose(fd_kst);
#endif
#ifdef BR2_BPM_L3PCF
    if (fd_pcf_hits) fclose(fd_pcf_hits);
    if (fd_pcf_sum) fclose(fd_pcf_sum);
    if (fd_pcf_pairs) fclose(fd_pcf_pairs);
#endif
#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
    if (fd_xbh) fclose(fd_xbh);
#endif
    g_top_pairs = NULL;
    g_bot_pairs = NULL;

    /* Final snapshot */
    measure_gap_u(&gap_max, &gap_mean, &gap_n);
    measure_tx(&pf_f, &ff_f, &n_pf_active);
    R_top = plate_contact_reaction_total(&top);
    R_bot = plate_contact_reaction_total(&bottom);
    load = plate_contact_load_avg(&top, &bottom);
    disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);
    P_load = load;
    {
        double den = R_top > R_bot ? R_top : R_bot;
        residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
    }
    measure_bond_census(&pp_t, &pp_a, &pp_b, &pf_t, &pf_a, &pf_b,
                        &ff_t, &ff_a, &ff_b);
    broken_end = count_broken_total();

    write_vtk_snapshot(steps_end);
    have_crack = 1;

    if (!converged && !fail_nan && !fail_birth) fail_conv = 1;
    if (!isfinite(ke_fem) || !isfinite(se_fem) || !isfinite(pe) ||
        ke_fem < 0.0 || se_fem < 0.0 || pe < 0.0) fail_e = 1;

#ifdef BR2_P2_L2B
    /* L2-B pure elastic: require zero breaks; crack event gates N/A. */
    if (broken_end != broken0) fail_break = 1;
    fail_event = 0;
    fail_consist = 0;
    if (pp_a + pp_b != pp_t || pf_a + pf_b != pf_t || ff_a + ff_b != ff_t)
        fail_census = 1;
    driver_ok = (!fail_nan && !fail_birth && !fail_e && have_bondh && have_ev
                 && !fail_break) ? 1 : 0;
    pipe_ok = (!fail_census && have_pu && have_stress) ? 1 : 0;
    phase2_pass = (driver_ok && pipe_ok) ? 1 : 0;
    layer1 = (!fail_nan && !fail_birth && !fail_e) ? 1 : 0;
#else
    /* Phase-2 Observation Pipeline gates (Frozen; retain) */
    if (broken_end <= broken0) fail_break = 1;
    if (event_count <= 0) fail_event = 1;
    if (event_count != (broken_end - broken0)) fail_consist = 1;
    if (pp_a + pp_b != pp_t || pf_a + pf_b != pf_t || ff_a + ff_b != ff_t)
        fail_census = 1;

    driver_ok = (!fail_nan && !fail_birth && !fail_e && have_bondh && have_ev) ? 1 : 0;
    pipe_ok = (!fail_break && !fail_event && !fail_consist && !fail_census) ? 1 : 0;
    phase2_pass = (driver_ok && pipe_ok) ? 1 : 0;
    layer1 = (!fail_nan && !fail_birth && !fail_e) ? 1 : 0;
#endif

    /* Phase-3 Layer3 observations (no numeric gates) */
    observe_first_break(&first_id, &first_step, &first_t,
                        &first_x, &first_y, &first_z, &first_type);
#ifdef BR2_BPM_N0
    p_gates_ok = (bpm_n0_write_gates(first_step, first_dem_step,
                                     first_dem_both_step,
                                     fc_n_top_dem, fc_n_bot_dem,
                                     first_ff_pre_step, fb_n_will,
                                     fb_polar_ratio, fb_core_ratio,
                                     ff_all_broken_step, contact_lost_step,
                                     max_core_ratio) == 0);
#elif defined(BR2_BPM_L3)
    p_gates_ok = (bpm_l3a_write_gates(first_dem_step, first_dem_both_step,
                                      fc_n_top_dem, fc_n_bot_dem,
                                      first_ff_pre_step, fb_n_will,
                                      fb_polar_ratio, fb_core_ratio,
                                      contact_lost_step, max_core_ratio) == 0);
#endif
    cluster_max = largest_broken_cluster();
    if (first_id >= 0)
        observe_prop_dir(first_x, first_y, first_z, &pdx, &pdy, &pdz);
    {
        int bt = pp_t + pf_t + ff_t;
        int bb = pp_b + pf_b + ff_b;
        broken_ratio = bt > 0 ? (double)bb / (double)bt : 0.0;
    }
    {
        FILE *lo = br2_fopen("/monitor/layer3_observations.csv", "w");
        if (lo) {
            fprintf(lo,
                    "first_break_id,first_break_step,first_break_time,"
                    "first_break_x,first_break_y,first_break_z,first_break_type,"
                    "broken_end,broken_ratio,largest_broken_cluster,"
                    "prop_dx,prop_dy,prop_dz\n");
            fprintf(lo,
                    "%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%d,%.8e,%.8e,%.8e\n",
                    first_id, first_step, first_t,
                    first_x, first_y, first_z, first_type,
                    broken_end, broken_ratio, cluster_max, pdx, pdy, pdz);
            fclose(lo);
        }
    }

#ifdef BR2_P2_L2B
    layer3_complete = 0;
    phase3_pass = phase2_pass; /* elastic triad, not crack Layer3 */
#else
    /* Layer3 Observation Complete: viz + trackable evolution + narrative support */
    layer3_complete = (phase2_pass && have_crack && have_bratio &&
                       have_pu && first_id >= 0 && broken_end > 0) ? 1 : 0;
    phase3_pass = layer3_complete;
#endif

#ifdef BR2_G0_P2
    /* End-of-run diameter probes (x=0 void; FEM at band flanks). Same layout as
     * tools/p2_diameter_probe.py postprocess. */
    {
        double alpha_rad = ((double)BR2_P2_ALPHA_DEG) * M_PI / 180.0;
        double xL = -(BAND_HALF + SPACING);
        double xR = +(BAND_HALF + SPACING);
        double zq = 0.5 * THICKNESS;
        double xt = 0.75 * SPACING, yt = 0.6 * SPACING, zt = THICKNESS;
        char pL[512], pR[512], pC[512];
        br2_path(pL, sizeof(pL), "/monitor/probe_diameter_bandL.csv");
        br2_path(pR, sizeof(pR), "/monitor/probe_diameter_bandR.csv");
        br2_path(pC, sizeof(pC), "/monitor/probe_diameter_centerline.csv");
        write_line_probe_csv(pL, P_load, alpha_rad, xL, zq, xt, yt, zt);
        write_line_probe_csv(pR, P_load, alpha_rad, xR, zq, xt, yt, zt);
        write_line_probe_csv(pC, P_load, alpha_rad, 0.0, zq, xt, yt, zt);
    }
#endif

#ifdef BR2_PACK_ADR024_G0
#ifdef BR2_G0_P2
#ifdef BR2_P2_L2B
    rep = br2_fopen("/report/BR2_P2_L2B_elastic_Report.md", "w");
#elif BR2_P2_ALPHA_DEG == 10
    rep = br2_fopen("/report/BR2_G0_P2_a10_Report.md", "w");
#elif BR2_P2_ALPHA_DEG == 20
    rep = br2_fopen("/report/BR2_G0_P2_a20_Report.md", "w");
#else
    rep = br2_fopen("/report/BR2_G0_P2_a25_Report.md", "w");
#endif
#elif defined(BR2_G0_PLATE_B)
    rep = br2_fopen("/report/BR2_G0_P1_Report.md", "w");
#else
    rep = br2_fopen("/report/BR2_G0_F_Report.md", "w");
#endif
#elif defined(BR2_BPM_L3FT)
    rep = br2_fopen("/report/BR2_BPM_L3FT_Report.md", "w");
#elif defined(BR2_BPM_L3ARC_D)
    rep = br2_fopen("/report/BR2_BPM_L3ARC_D_Report.md", "w");
#elif defined(BR2_BPM_L3ARC)
    rep = br2_fopen("/report/BR2_BPM_L3ARC_Report.md", "w");
#elif defined(BR2_BPM_L3A)
    rep = br2_fopen("/report/BR2_BPM_L3A_Report.md", "w");
#elif defined(BR2_BPM_N0)
    rep = br2_fopen("/report/BR2_BPM_N0_Report.md", "w");
#else
    rep = br2_fopen("/report/BR2_F_Report.md", "w");
#endif
    if (rep) {
#ifdef BR2_PACK_ADR024_G0
#ifdef BR2_G0_P2
#ifdef BR2_P2_L2B
        fprintf(rep, "# BR2_P2_L2B Pure Elastic Window (α=%d°)\n\n",
                BR2_P2_ALPHA_DEG);
        fprintf(rep, "**Role:** L2-B isolate crack pollution of stress field.\n");
        fprintf(rep, "**Bonds:** IMMORTAL (Ft=1e12). Geometry=P2 α, no fracture.\n");
        fprintf(rep, "**Q:** Without breaks, does mid-band still lack horizontal "
                "tension vs Hondros?\n");
#else
        fprintf(rep, "# BR2_G0_P2 Classical Brazilian (α=%d°) — contact arc scan\n\n",
                BR2_P2_ALPHA_DEG);
        fprintf(rep, "**Role:** Experiment P2 (not default). Baseline remains "
                "`Result/BR2_G0_F`. Does not overwrite P1.\n");
        fprintf(rep, "**Scientific Q:** How to approach Hondros-field "
                "characteristics under FEM–DEM symbiotic disc?\n");
        fprintf(rep, "**Not:** recovery of continuum Hondros closed form.\n");
#endif
        fprintf(rep, "**Delta only vs G0:** face_y0=±Rd; contact half-width "
                "`Rd·sin(α)`; display seat+width match; α=%d°.\n",
                BR2_P2_ALPHA_DEG);
        fprintf(rep, "**Unchanged:** packing, Ft, T_ramp, U_MAX, bond break "
                "criterion, dual-plate motion (same G0).\n");
        fprintf(rep, "**Contrast P1:** P1 = local DEM contact / force-chain; "
                "P2 = geometric boundary + finite arc.\n\n");
#elif defined(BR2_G0_PLATE_B)
        fprintf(rep, "# BR2_G0_P1 Plate-B A/B — DEM envelope + fixed bottom\n\n");
        fprintf(rep, "**Role:** Experiment B (not default). Compare vs `Result/BR2_G0_F` (A).\n");
        fprintf(rep, "**Pack:** same ADR024 Extractor→SC→Clip; BC=OFF.\n");
        fprintf(rep, "**Delta only:** (1) face_y0 = DEM y_top/y_bot; "
                "(2) bottom u=0, top -U_MAX; "
                "(3) contact/display half-width = DEM envelope x_half "
                "(not full ±Rd); (4) VTK seat = face match (seat+cur_offset).\n");
        fprintf(rep, "**Unchanged:** packing, bond, Ft, contact algorithm.\n\n");
#else
        fprintf(rep, "# BR2_G0_F Fracture Acceptance — ADR024 no-BC pack\n\n");
        fprintf(rep, "**Geometry:** Extractor → SC → Clip DELETE; BC=OFF; "
                "plate x=[-0.010,+0.010]; face_y0=DEM polar envelope\n");
        fprintf(rep, "**Vs BR2_F:** not identity; narrative observables only\n");
        fprintf(rep, "**Not:** default driver promote (needs this + prior elastic A/B)\n\n");
#endif
#else
        fprintf(rep, "# BR2 Fracture Report — Phase 3 Physical Observation\n\n");
        fprintf(rep, "**Definition:** `docs/BR2_Fracture_Definition.md`\n");
        fprintf(rep, "**Verdict class:** Layer3 Observation Complete "
                "(not Fracture Validation PASS)\n\n");
#endif

        fprintf(rep, "## Phase status\n\n");
        fprintf(rep, "| Phase | Role | Status |\n|-------|------|--------|\n");
        fprintf(rep, "| 1 | Definition | Frozen |\n");
        fprintf(rep, "| 2 | Observation Pipeline | %s (Frozen) |\n",
                phase2_pass ? "PASS" : "FAIL");
        fprintf(rep, "| 3 | Physical Observation & Visualization | %s |\n\n",
                phase3_pass ? "COMPLETE" : "INCOMPLETE");

        fprintf(rep, "```text\n");
        fprintf(rep, "U_MAX=%.3e Ft=%.3e  (temporary verification; not calibration)\n",
                U_MAX, FT_NOW);
        fprintf(rep, "ADR016 untouched | event_count==Δbroken retained\n");
        fprintf(rep, "```\n\n");

        fprintf(rep, "## Phase-2 Gates (Frozen)\n\n");
        fprintf(rep, "| Gate | Value | Result |\n|------|------:|--------|\n");
        fprintf(rep, "| Driver OK | — | %s |\n", driver_ok ? "PASS" : "FAIL");
        fprintf(rep, "| Break activity | %d → %d | %s |\n",
                broken0, broken_end, fail_break ? "FAIL" : "PASS");
        fprintf(rep, "| Event exists | %d | %s |\n",
                event_count, fail_event ? "FAIL" : "PASS");
        fprintf(rep, "| event_count == Δbroken | %d vs %d | %s |\n",
                event_count, broken_end - broken0, fail_consist ? "FAIL" : "PASS");
        fprintf(rep, "| Census | PP %d+%d=%d; PF %d+%d=%d; FF %d+%d=%d | %s |\n\n",
                pp_a, pp_b, pp_t, pf_a, pf_b, pf_t, ff_a, ff_b, ff_t,
                fail_census ? "FAIL" : "PASS");

#ifdef BR2_G0_P2
#ifndef BR2_P2_L2B
        write_p2_classical_gates(rep);
#endif
#endif

        fprintf(rep, "## Expected Physical Narrative（Informative — Observed）\n\n");
        fprintf(rep, "```text\n");
        fprintf(rep, "Elastic loading\n");
        fprintf(rep, "        |  Observe: P–u rises; Broken Ratio flat\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "First bond break observed");
        if (first_id >= 0)
            fprintf(rep, "  (id=%d step=%d t=%.3e at (%.3e,%.3e,%.3e))\n",
                    first_id, first_step, first_t, first_x, first_y, first_z);
        else
            fprintf(rep, "  (not observed)\n");
        fprintf(rep, "        |\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Broken Ratio begins to increase  (final=%.4f)\n", broken_ratio);
        fprintf(rep, "        |\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Discrete crack becomes visually identifiable\n");
        fprintf(rep, "        |  Observe: Crack_step_*.vtk broken-bond PolyData\n");
        fprintf(rep, "        v\n");
        fprintf(rep, "Crack propagates through additional bond failures\n");
        fprintf(rep, "        |  Observe: cluster_max=%d  prop≈(%.3f,%.3f,%.3f)\n",
                cluster_max, pdx, pdy, pdz);
        fprintf(rep, "        v\n");
        fprintf(rep, "Post-peak response (if observed in force_displacement.csv)\n");
        fprintf(rep, "```\n\n");
        fprintf(rep, "All steps are **Observed / May**; none are Must / PASS gates.\n\n");

        fprintf(rep, "## Layer3 Observations（no numeric gates）\n\n");
        fprintf(rep, "| Observation | Value |\n|-------------|------:|\n");
        fprintf(rep, "| First Break Time | %.8e |\n", first_t);
        fprintf(rep, "| First Break Step | %d |\n", first_step);
        fprintf(rep, "| First Break Location (x,y,z) | %.6e, %.6e, %.6e |\n",
                first_x, first_y, first_z);
        fprintf(rep, "| First Break BondType | %d |\n", first_type);
        fprintf(rep, "| Broken Ratio (final) | %.6e |\n", broken_ratio);
        fprintf(rep, "| Largest Connected Broken Cluster | %d |\n", cluster_max);
        fprintf(rep, "| Crack Propagation Direction (unit) | %.4f, %.4f, %.4f |\n",
                pdx, pdy, pdz);
        fprintf(rep, "| Crack VTK | YES (broken-bond PolyData) |\n\n");
        fprintf(rep, "CSV: `monitor/layer3_observations.csv`\n\n");

        fprintf(rep, "## Planned Figures（ObservationSpec closure）\n\n");
        fprintf(rep, "| Figure | Source |\n|--------|--------|\n");
        fprintf(rep, "| Fig. A Force–Displacement | `curve/force_displacement.csv` |\n");
        fprintf(rep, "| Fig. B Broken Ratio | `curve/broken_ratio.csv` |\n");
        fprintf(rep, "| Fig. C Crack VTK | `vtk/Crack_step_*.vtk` |\n");
        fprintf(rep, "| Fig. D First Break Timeline (optional) | `events/bond_break.csv` |\n\n");

        fprintf(rep, "## Exports\n\n");
        fprintf(rep, "| Channel | Present |\n|---------|:-------:|\n");
        fprintf(rep, "| bond_history.csv | %s |\n", have_bondh ? "YES" : "NO");
        fprintf(rep, "| broken_ratio.csv | %s |\n", have_bratio ? "YES" : "NO");
        fprintf(rep, "| events/bond_break.csv | %s |\n", have_ev ? "YES" : "NO");
        fprintf(rep, "| force_displacement.csv | %s |\n", have_pu ? "YES" : "NO");
        fprintf(rep, "| Crack_step_*.vtk (broken PolyData) | %s |\n",
                have_crack ? "YES" : "NO");
        fprintf(rep, "| layer3_observations.csv | YES |\n\n");

        fprintf(rep, "## Case amplitude note\n\n");
        fprintf(rep, "**Temporary verification parameters. Not used for material calibration.**\n\n");

        fprintf(rep, "**Layer3 Observation Complete: %s**\n",
                phase3_pass ? "YES" : "NO");
        fprintf(rep, "\nPeak load / crack angle / experiment match remain "
                "out of Phase-3 hard gates.\n");
        fclose(rep);
    }

    {
        FILE *t = br2_fopen("/report/report.txt", "w");
        if (t) {
#ifdef BR2_PACK_ADR024_G0
#ifdef BR2_G0_P2
            fprintf(t, "BR2_G0_P2_a%d Phase2=%s Phase3_Layer3=%s\n",
                    BR2_P2_ALPHA_DEG,
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE");
#elif defined(BR2_G0_PLATE_B)
            fprintf(t, "BR2_G0_P1 Phase2=%s Phase3_Layer3=%s\n",
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE");
#else
            fprintf(t, "BR2_G0_F Phase2=%s Phase3_Layer3=%s\n",
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE");
#endif
#elif defined(BR2_BPM_L3FT)
            fprintf(t, "BR2_BPM_L3FT alpha=%d Ft=5e3 Phase2=%s L3_all=%s\n",
                    BR2_P2_ALPHA_DEG,
                    phase2_pass ? "PASS" : "FAIL",
                    p_gates_ok ? "PASS" : "FAIL");
#elif defined(BR2_BPM_L3ARC_D)
            fprintf(t, "BR2_BPM_L3ARC_D alpha=%d Phase2=%s L3_all=%s\n",
                    BR2_P2_ALPHA_DEG,
                    phase2_pass ? "PASS" : "FAIL",
                    p_gates_ok ? "PASS" : "FAIL");
#elif defined(BR2_BPM_L3ARC)
            fprintf(t, "BR2_BPM_L3ARC alpha=%d Phase2=%s L3_all=%s\n",
                    BR2_P2_ALPHA_DEG,
                    phase2_pass ? "PASS" : "FAIL",
                    p_gates_ok ? "PASS" : "FAIL");
#elif defined(BR2_BPM_L3A)
            fprintf(t, "BR2_BPM_L3A alpha=%d Phase2=%s L3_all=%s\n",
                    BR2_P2_ALPHA_DEG,
                    phase2_pass ? "PASS" : "FAIL",
                    p_gates_ok ? "PASS" : "FAIL");
#elif defined(BR2_BPM_N0)
            fprintf(t, "BR2_BPM_N0 Phase2=%s Phase3_Layer3=%s P_all=%s\n",
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE",
                    p_gates_ok ? "PASS" : "FAIL");
#else
            fprintf(t, "BR2_F Phase2=%s Phase3_Layer3=%s\n",
                    phase2_pass ? "PASS" : "FAIL",
                    phase3_pass ? "COMPLETE" : "INCOMPLETE");
#endif
            fprintf(t, "broken=%d→%d events=%d delta=%d cluster=%d\n",
                    broken0, broken_end, event_count, broken_end - broken0,
                    cluster_max);
            fprintf(t, "first_break id=%d step=%d t=%.6e\n",
                    first_id, first_step, first_t);
            fclose(t);
        }
    }

#ifdef BR2_PACK_ADR024_G0
#ifdef BR2_G0_P2
    printf("[BR2_G0_P2_a%d] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           BR2_P2_ALPHA_DEG,
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
#elif defined(BR2_G0_PLATE_B)
    printf("[BR2_G0_P1] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
#elif defined(BR2_G0_TOPO_A2)
    printf("[BR2_G0_TOPO_A2] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fc_polar_ratio, fc_core_ratio);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#elif defined(BR2_G0_LOAD_B1)
    printf("[BR2_G0_LOAD_B1] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fc_polar_ratio, fc_core_ratio);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#elif defined(BR2_G0_TOPO_A3)
    printf("[BR2_G0_TOPO_A3] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fc_polar_ratio, fc_core_ratio);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#elif defined(BR2_G0_TOPO_A1)
    printf("[BR2_G0_TOPO_A1] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fc_polar_ratio, fc_core_ratio);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#else
    printf("[BR2_G0_F] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fc_polar_ratio, fc_core_ratio);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#endif
#elif defined(BR2_BPM_L3)
    printf("[%s] Phase2=%s L3_all=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           BPM_L3_TAG,
           phase2_pass ? "PASS" : "FAIL",
           p_gates_ok ? "PASS" : "FAIL",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
#ifdef BR2_BPM_L3KST
    printf("[L3KST] max_|uT|-|uB|=%.3e max_|vT+vB|=%.3e P_top/P_bot@1325=%.4f\n",
           g_kst_max_absdu, g_kst_max_vsum, g_kst_ratio_1325);
#endif
#ifdef BR2_BPM_L3PSM
    printf("[L3PSM] FF=%d PF=%d (N0 311/103) first=%d@%d y=%.6e y/Rd=%.4f\n",
           n_ff, n_pf, first_id, first_step, first_y,
           (RD > 0.0) ? first_y / RD : 0.0);
#endif
    printf("[FF-OVERLOAD] first_dem=%d first_dem_both=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_dem_both_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f "
           "top_dem=%d bot_dem=%d\n",
           fc_polar_ratio, fc_core_ratio, fc_n_top_dem, fc_n_bot_dem);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#elif defined(BR2_BPM_N0)
    printf("[BR2_BPM_N0] Phase2=%s Layer3=%s P_all=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           p_gates_ok ? "PASS" : "FAIL",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
    printf("[FF-OVERLOAD] first_dem=%d first_dem_both=%d first_break_pre=%d "
           "ff_all_broken=%d contact_lost=%d\n",
           first_dem_step, first_dem_both_step, first_ff_pre_step,
           ff_all_broken_step, contact_lost_step);
    printf("[FF-OVERLOAD] at_first_dem  polar_fn/ft=%.4f core_fn/ft=%.4f "
           "top_dem=%d bot_dem=%d\n",
           fc_polar_ratio, fc_core_ratio, fc_n_top_dem, fc_n_bot_dem);
    printf("[FF-OVERLOAD] at_first_break_pre n_will=%d "
           "polar_r90=%d core_r90=%d polar_fn/ft=%.4f core_fn/ft=%.4f\n",
           fb_n_will, fb_polar_r90, fb_core_r90,
           fb_polar_ratio, fb_core_ratio);
#else
    printf("[BR2_F] Phase2=%s Layer3=%s | broken=%d→%d events=%d "
           "cluster=%d first=%d@%d\n",
           phase2_pass ? "PASS" : "FAIL",
           phase3_pass ? "COMPLETE" : "INCOMPLETE",
           broken0, broken_end, event_count, cluster_max,
           first_id, first_step);
#endif

    capture_fracture_stats(stats_out, steps_end, first_id, first_step,
                           broken_end, event_count);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    rigid_display_clear(&g_plates);
    prototype_finalize();
#ifdef BR2_BPM_L3
    return p_gates_ok ? 0 : 1;
#elif defined(BR2_BPM_N0)
    return (phase2_pass && phase3_pass && p_gates_ok) ? 0 : 1;
#else
    return (phase2_pass && phase3_pass) ? 0 : 1;
#endif
}

#ifndef BR2_F_NO_MAIN
#ifdef BR2_BPM_L3FTS
int main(int argc, char **argv)
{
    char out[256];
    int skip_vtk = 1;
    if (argc < 2) {
        fprintf(stderr, "usage: proto_br2_bpm_l3fts <Ft> [vtk]\n");
        return 2;
    }
    g_ft_break = atof(argv[1]);
    if (!(g_ft_break > 0.0)) {
        fprintf(stderr, "Ft must be > 0\n");
        return 2;
    }
    if (argc >= 3 && strcmp(argv[2], "vtk") == 0)
        skip_vtk = 0;
    if (skip_vtk)
        snprintf(out, sizeof(out), "Result/BR2_BPM_L3FTS/ft_%.0f", g_ft_break);
    else
        snprintf(out, sizeof(out), "Result/BR2_BPM_L3FTS/ft_%.0f_vtk", g_ft_break);
    return br2_fracture_simulate(out, 0, skip_vtk, NULL);
}
#elif defined(BR2_BPM_L3SYM)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3SYM", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PP)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PP", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PPD)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PPD", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PPE)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PPE", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PPM)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PPM", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PFE)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PFE", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PFD)
int main(void)
{
    return br2_fracture_simulate("Result/BR2_BPM_L3PFD", 0, 1, NULL);
}
#elif defined(BR2_BPM_L3PFB)
int main(void)
{
#ifdef BR2_BPM_L3PFB_VTK
    return br2_fracture_simulate("Result/BR2_BPM_L3PFB_VTK", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_V)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_V", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_Q2)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_Q2", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_Q1)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_Q1B", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_C2)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_C2", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_C)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_C", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_S1)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_S1", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_S2)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_S2", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_S3)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_S3", 0, 0, NULL);
#elif defined(BR2_BPM_L1NET_S4)
    return br2_fracture_simulate("Result/BR2_BPM_L1NET_S4", 0, 0, NULL);
#elif defined(BR2_BPM_L3XBC_PUREDEM)
    return br2_fracture_simulate(OUT_DIR, 0, 0, NULL);
#elif defined(BR2_BPM_L3XBC)
    return br2_fracture_simulate("Result/BR2_BPM_L3XBCR", 0, 0, NULL);
#elif defined(BR2_BPM_L3XBH)
    return br2_fracture_simulate("Result/BR2_BPM_L3XBH", 0, 1, NULL);
#elif defined(BR2_BPM_L3MAP)
    return br2_fracture_simulate("Result/BR2_BPM_L3MAP", 0, 1, NULL);
#elif defined(BR2_BPM_L3PCG)
    return br2_fracture_simulate("Result/BR2_BPM_L3PCG", 0, 1, NULL);
#elif defined(BR2_BPM_L3PCF)
    return br2_fracture_simulate("Result/BR2_BPM_L3PCF", 0, 1, NULL);
#elif defined(BR2_BPM_L3KST)
    return br2_fracture_simulate("Result/BR2_BPM_L3KST", 0, 1, NULL);
#elif defined(BR2_BPM_L3PSM)
    return br2_fracture_simulate("Result/BR2_BPM_L3PSM", 0, 1, NULL);
#elif defined(BR2_BPM_L3CSE)
    return br2_fracture_simulate("Result/BR2_BPM_L3CSE", 0, 1, NULL);
#elif defined(BR2_BPM_L3CSD)
    return br2_fracture_simulate("Result/BR2_BPM_L3CSD", 0, 1, NULL);
#else
    return br2_fracture_simulate("Result/BR2_BPM_L3PFB", 0, 1, NULL);
#endif
}
#else
int main(void)
{
    return br2_fracture_simulate(NULL, 0, 0, NULL);
}
#endif
#endif
