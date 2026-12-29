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
/* Only spheres with sphere_motion_mode == mode (e.g. MOTION_PROXY). */
int vtk_write_spheres_mode(const char *path, int mode);
/* Only particles incident to ≥1 broken bond (standalone crack-grain view).
 * Scalars: radius, sphere_id, broken_flag, n_broken_bonds, FirstBreakStep. */
int vtk_write_spheres_broken(const char *path);
/* Convex cutter arc as POLYDATA line (follows tip Cy = arc_cy0+offset). */
int vtk_write_cutter_convex(const char *path,
                            double cx, double Cy, double R, double alpha_rad,
                            int n_seg);
/* Optional DEM rest + hop for Particle VTK coloring (ux/uy/hop). NULL ok. */
void vtk_set_sphere_ref(const double *sx0, const double *sy0, const double *sz0,
                        const int *hop);
/* Optional cutter tip for Crack DistToTip (midpoint→tip). */
void vtk_set_tip_ref(double tip_x, double tip_y, double tip_z);
/* Detached: FREE cluster not bonded to any PROXY, and |u| >= frac * R.
 * frac<=0 disables displacement gate (topology-only). Default 0.5. */
void vtk_set_detach_u_frac(double frac);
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

/*
 * Process visualization acceptance (L1): not a physics gate.
 * Writes Particle/Bond[/Crack]_step_%06d.vtk under out_dir/vtk/.
 * with_crack!=0 also writes Crack (broken bonds).
 * Does NOT write FEM continuum mesh (DEM observation only).
 */
int vtk_timeline_write(const char *out_dir, int step, int with_crack);

/*
 * Full continuum + DEM observation timeline (cantilever pedagogy / wave field):
 *   Mesh_step + Particle + Bond [+ Crack]
 * Mesh carries deformed tet continuum with displacement & velocity vectors
 * (for continuous-beam and field-continuity ParaView review).
 * Pass non-NULL x0,y0,z0 reference geometry for u = x - x0.
 */
int vtk_timeline_write_beam(const char *out_dir, int step, int with_crack,
                            const double *x0, const double *y0, const double *z0);

/* ParaView collection: pvd_path lists rel_pattern % step for each dumped step. */
int vtk_timeline_write_pvd(const char *pvd_path, const char *rel_pattern,
                           const int *steps, int n_steps);

/*
 * B5-E presentation timeline (glyph particles + continuum + cutter):
 *   Mesh_step / Particle_step / Bond_step / Crack_step /
 *   Cutter_step / Interface_step (PROXY only)
 * Particle uses center+radius for ParaView Glyph (smooth spheres).
 */
int vtk_timeline_write_b5e(const char *out_dir, int step, int with_crack,
                           const double *nx0, const double *ny0, const double *nz0,
                           double cutter_cx, double cutter_Cy,
                           double cutter_R, double cutter_alpha);

/* 1 if this step should dump (0, every, end). */
int vtk_timeline_want(int step, int step_end, int every);

/*
 * Irazu Strategy A timeline (teacher review):
 *   Particle_step / Mesh_step / Crack_step / CrackParticle_step
 * Plates written by driver via vtk_write_plates_flat.
 * Does NOT write Bond/spheres_mesh (too heavy for 10k+ grains).
 */
int vtk_timeline_write_irazu(const char *out_dir, int step, int with_crack,
                             const double *x0, const double *y0, const double *z0);

/* Flat top/bottom loading plates as two hex cells (ParaView display). */
int vtk_write_plates_flat(const char *path,
                          double top_face_y, double bot_face_y,
                          double x_lo, double x_hi,
                          double z0, double z1, double plate_h,
                          double top_offset, double bot_offset);

/* Apply to Mesh/Stress CELL sigma_* (A5/A6 use -1 vs A1 tension-positive). */
void vtk_set_fem_stress_sign(double sign);

/*
 * Verify files exist for listed steps; write out_dir/report/vtk_timeline.csv.
 * Pass criterion: step0 + end present; if step_end>0 need >=3 particle frames.
 * crack_required enforces Crack_*; mesh_required enforces Mesh_* continuum.
 */
int vtk_timeline_verify(const char *out_dir, const int *steps, int n_steps,
                        int step_end, int crack_required);
int vtk_timeline_verify_beam(const char *out_dir, const int *steps, int n_steps,
                             int step_end, int crack_required);

#endif
