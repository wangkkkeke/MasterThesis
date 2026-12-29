#ifndef MESH_IMPORT_H
#define MESH_IMPORT_H

/*
 * Gmsh ASCII (.msh, "MeshFormat 2.2") importer -- BR0-2.
 *
 * Reads $Nodes into node_x/y/z (ALL mesh nodes, including nodes that
 * only belong to a non-FEM physical volume -- kept for simplicity,
 * unreferenced ones just carry node_mass=0 and are never touched by
 * fem_step). Reads $Elements and keeps ONLY 4-node tetrahedra (Gmsh
 * elm-type 4) whose Physical Volume id is listed in fem_physical_ids
 * (n_fem_ids entries) -- those become tet_node1..4 / tet_region =
 * REGION_FEM. Tets belonging to any other Physical Volume (e.g. a DEM
 * strip) are skipped entirely: that space is filled by the Sphere
 * Generator afterwards (BR0-3), not by Gmsh.
 *
 * out_tet_physical_id (optional, pass NULL to skip): caller-allocated
 * array of at least proto_cap_tet ints; filled with the raw Gmsh
 * Physical Volume id for each KEPT tet (tet_phys[0..tet_num-1]), so a
 * driver can distinguish FEM sub-regions (e.g. LeftFEM vs TopPlaten)
 * that all share tet_region==REGION_FEM. Purely diagnostic/VTK-coloring
 * use -- the solver itself only ever looks at tet_region.
 *
 * Returns 0 on success, -1 on error (missing file, malformed sections,
 * or array capacity overflow -- see proto_alloc_arrays caps).
 */
int mesh_import_gmsh(const char *path, const int *fem_physical_ids, int n_fem_ids,
                     int *out_tet_physical_id);

/*
 * Same as mesh_import_gmsh, plus collect unique nodes on Physical Surfaces /
 * Curves (Gmsh elem types 1/2/3) for boundary application (ADR026).
 * fixed_surf_id / tip_surf_id <= 0 → skip that set.
 * Out arrays: node indices valid after import (post-compact).
 * n_* written; pass max capacity in *n_* on entry OR use max_* args.
 */
int mesh_import_gmsh_with_bc(const char *path,
                             const int *fem_volume_ids, int n_vol_ids,
                             int *out_tet_physical_id,
                             int fixed_surf_id,
                             int *out_fixed, int max_fixed, int *n_fixed,
                             int tip_surf_id,
                             int *out_tip, int max_tip, int *n_tip);

#endif /* MESH_IMPORT_H */
