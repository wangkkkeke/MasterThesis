#ifndef VTK_DETAIL_H
#define VTK_DETAIL_H

/*
 * Detailed multi-block VTK for symbiotic cases (ParaView).
 * Paths are full file paths; each call writes one file.
 */
int vtk_write_mesh(const char *path,
                   const double *x0, const double *y0, const double *z0);
/* Only REGION_FEM / active tets — fracture zone disappears */
int vtk_write_mesh_active(const char *path,
                          const double *x0, const double *y0, const double *z0);
int vtk_write_spheres(const char *path);
/* Real triangulated UV-sphere geometry per particle (opens "already
 * looking like spheres" in ParaView, no manual Glyph setup needed).
 * nlat/nlon <= 0 fall back to defaults (4, 6) -- fine up to a few
 * thousand particles; for very large particle counts prefer
 * vtk_write_spheres() + Glyph instead (see RN-008/RN-009). */
int vtk_write_spheres_mesh(const char *path, int nlat, int nlon);
int vtk_write_bonds(const char *path);
/* Same as vtk_write_mesh but with an extra CELL scalar "physical_id"
 * taken from tet_phys_id[0..tet_num-1] (e.g. Gmsh Physical Volume id
 * per kept tet, see mesh_import_gmsh's out_tet_physical_id) so FEM
 * sub-regions (LeftFEM/RightFEM/TopPlaten/BottomPlaten/...) can be
 * colored separately in ParaView. tet_phys_id may be NULL (all zero). */
int vtk_write_mesh_region(const char *path, const int *tet_phys_id,
                          const double *x0, const double *y0, const double *z0);
/* FEM tet CELL stress contour (BR2 P2). sxx/syy required; sxy may be NULL.
 * Optional tet_phys_id; optional x0/y0/z0 for POINT displacement. */
int vtk_write_fem_stress(const char *path,
                         const double *sxx, const double *syy, const double *sxy,
                         const int *tet_phys_id,
                         const double *x0, const double *y0, const double *z0);
/* Broken bonds only as line PolyData (BR2 Fracture Phase 3 Crack VTK).
 * CELL: BondID, BondType (0=PP,1=PF,2=FF), BreakStep, BreakTime, Broken=1. */
int vtk_write_broken_bonds(const char *path);
int vtk_write_nodes(const char *path,
                    const double *x0, const double *y0, const double *z0);
int vtk_write_all_detail(const char *prefix,
                         const double *x0, const double *y0, const double *z0);

#endif
