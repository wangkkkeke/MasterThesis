#ifndef CANTILEVER_MESH_H
#define CANTILEVER_MESH_H

/*
 * ADR026 cantilever mesh — Baseline V2 pre-partition
 *
 * Formal symbiotic mesh: LEFT_FEM | geometric GAP | RIGHT_FEM
 *   - GAP has no tets and no DEM Physical in .geo
 *   - DEM filled by Prototype Mask (BAND_HALF)
 *
 * Overlay solid mesh retained only as pure-FEM ruler (not D3 morphology).
 */
#define CANTILEVER_MSH_PATH          "gmsh/cantilever/cantilever.msh"
#define CANTILEVER_MSH_SOLID_PATH    "gmsh/cantilever/cantilever_solid_overlay.msh"

/* Physical Volume IDs (Gmsh) — both import as REGION_FEM */
#define CANT_PHY_SPECIMEN_LEFT   1
#define CANT_PHY_SPECIMEN_RIGHT  2
/* Legacy single-specimen id (solid overlay mesh only) */
#define CANT_PHY_SPECIMEN        1

#define CANT_PHY_FIXED_END       10
#define CANT_PHY_TIP_LOAD        11

/* Geometry freeze (must match cantilever.geo gap) */
#define CANT_L_BEAM              1.0
#define CANT_W_BEAM              0.01
#define CANT_H_BEAM              0.01
#define CANT_BAND_HALF           0.0125
#define CANT_GAP_HALF            CANT_BAND_HALF
#define CANT_GAP_WIDTH           (2.0 * CANT_GAP_HALF)
#define CANT_GAP_XMIN            (0.5 * CANT_L_BEAM - CANT_GAP_HALF)
#define CANT_GAP_XMAX            (0.5 * CANT_L_BEAM + CANT_GAP_HALF)

#endif /* CANTILEVER_MESH_H */
