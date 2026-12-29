#ifndef PROTO_TYPES_H
#define PROTO_TYPES_H

/* Architecture Freeze v1.0: motion mode, not object type */
#define MOTION_PROXY 0
#define MOTION_FREE  1
#define MOTION_UNSET (-1)

#define BOND_INACTIVE 0
#define BOND_ACTIVE   1
#define BOND_BROKEN   2 /* permanent — never returns to ACTIVE (G6-5+) */

/* VTK / ParaView BondState display mapping (separate from bond_active storage) */
#define BONDSTATE_ACTIVE 0
#define BONDSTATE_BROKEN 1

#define REGION_FEM 0
#define REGION_DEM 1
#define REGION_UNSET (-1)

/* host_id / sphere_hostTet: no Point-in-Tet assignment yet */
#define HOST_INVALID (-1)

/*
 * Prototype V2 — DEM internal bond generation policy (bond_search_neighbor).
 *
 * CONTACT  : DEFAULT (frozen). Initial Contact Bonding.
 *            surface_gap = dist(i,j) - (Ri+Rj) <= proto_bond_gap_tol
 *            is the theoretical criterion. proto_bond_rcut, if > 0, is only
 *            a search-radius pre-filter (performance), never a theoretical
 *            criterion, under CONTACT.
 * DISTANCE : LEGACY. dist(i,j) <= proto_bond_rcut (old V1 criterion).
 *            Kept for reproducing old Benchmark data / A-B regression only;
 *            not used by default.
 *
 * InterfaceBond (bond_search_interface.c) is a separate policy (geometric
 * search radius for FEM-DEM coupling) and is unaffected by this switch.
 *
 * Physical/Topology Audit (Phase 3.5): Contact Bond itself has been
 * verified correct (CBV minimal check; B2/B2+/B3 byte-identical to legacy
 * Distance results). B1R's large stiffness drop after switching to CONTACT
 * comes from removing the ad-hoc face-diagonal bonds that used to compensate
 * for the weak bending stiffness of the SC (simple-cubic, 6-neighbor)
 * topology — not from an error in the Contact Bond criterion. Whether an
 * (uncalibrated or recalibrated) SC Contact Bond network is adequate for
 * engineering DEM topologies remains open and is deferred to the
 * Brazilian / Rock Cutter stage, where SC/FCC/Random Packing will be
 * evaluated together.
 */
#define BOND_POLICY_CONTACT  1
#define BOND_POLICY_DISTANCE 0

/*
 * ADR027 Phase 3 — Particle–Particle Interaction Law (runtime, not topology).
 * Default BOND_LED preserves pre-Phase-3 Bond-led DEM (no soft PP contact).
 */
#define PP_LAW_BOND_LED           0  /* default: bond springs only */
#define PP_LAW_CONTACT_ONLY       1  /* soft overlap repulsion; no bond force */
#define PP_LAW_CONTACT_PLUS_BOND  2  /* soft contact + bond springs */

/*
 * Bond mechanical law (runtime). Default SPRING_CENTER keeps legacy T4/V2/BR2.
 * PARALLEL_MIN: minimal BPM-like (PARALLEL_MIN v0.1) — opt-in only.
 * SPRING_MC: CS elastic force + Mohr–Coulomb bond fracture (opt-in only).
 *   MC uses bond_ft as tensile STRESS ft [Pa], NOT CS force threshold [N].
 */
#define BOND_MECH_SPRING_CENTER  0
#define BOND_MECH_PARALLEL_MIN   1
#define BOND_MECH_SPRING_MC      2

/* bond_break_mode (MC / diagnostics); CS path leaves 0 */
#define BOND_BREAK_MODE_NONE 0
#define BOND_BREAK_MODE_T    1
#define BOND_BREAK_MODE_S    2
#define BOND_BREAK_MODE_TS   3

#endif /* PROTO_TYPES_H */
