# Architecture Freeze v1.0 — Prototype Makefile
CC      = gcc
CFLAGS  = -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis
LDFLAGS = -lm

CORE = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c
GEOM = geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c
SPH  = sphere/sphere_generate.c sphere/sphere_generate_regular.c \
       sphere/sphere_classify.c sphere/sphere_clear_force.c \
       sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c
BOND = bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
       bond/bond_result_emit.c
FEM  = fem/driver_fem_step.c fem/fem_solver.c
DEM  = dem/dem_solver.c
CPL  = coupling/force_mapping_proxy_to_tet.c coupling/coupling_step.c
IO   = vtk/vtk_write.c csv/csv_write.c

CASE01_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
             driver/driver_case01.c

VERIFY_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
             verify/verify_case01.c

VERIFY02_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
               verify/verify_case02.c

VERIFY03_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
               verify/verify_case03.c

CANTILEVER_SRC = $(CORE) $(FEM) $(IO) driver/driver_cantilever.c
TENSION_SRC    = $(CORE) $(FEM) driver/driver_fem_tension.c
SHEAR_SRC      = $(CORE) $(FEM) driver/driver_fem_shear.c
/* Phase-0 F0: Explicit Dynamic Kernel Verification (Foundation) */
F0_SRC         = $(CORE) $(FEM) driver/driver_f0_explicit_kernel.c
/* Phase-0 F1: Single Tetrahedron Elastic Verification */
F1_SRC         = $(CORE) $(FEM) driver/driver_f1_single_tet_elastic.c
/* Phase-0 F2: Pure FEM Cantilever (Structure) */
F2_SRC         = $(CORE) $(FEM) driver/driver_f2_pure_fem_cantilever.c
/* Phase-0 F2.5: FEM Capability Audit (diagnostic, not a Benchmark) */
F25_SRC        = $(CORE) $(FEM) driver/driver_f25_fem_capability_audit.c
/* Phase-0 F2.6: Quasi-static Convergence Audit (diagnostic, not a Benchmark) */
F26_SRC        = $(CORE) $(FEM) driver/driver_f26_quasi_static_convergence_audit.c
/* Prototype V2 P1: Proxy Kinematics */
P1_SRC         = $(CORE) geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c driver/driver_p1_proxy_kinematics.c
/* Prototype V2 P2: Interface Coupling */
P2_SRC         = $(CORE) geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c bond/bond_create.c bond/bond_force.c coupling/force_mapping_proxy_to_tet.c driver/driver_p2_interface_coupling.c
/* Prototype V2 P3.1: Interface Static Continuity */
P31_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_p3_1_interface_static_continuity.c
/* Prototype V2 P3.2: Interface Dynamic Continuity */
P32_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_p3_2_interface_dynamic_continuity.c
/* Prototype V2 P4.1: Bond Break Correctness (minimal, single bond) */
P41_SRC        = $(CORE) bond/bond_create.c bond/bond_force.c bond/bond_break.c \
                 driver/driver_p4_1_bond_break_correctness.c
/* Prototype V2 P4.2: Bond Failure Evolution (many-bond network) */
P42_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c bond/bond_break.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_p4_2_bond_failure_evolution.c
SYMBAR_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_symbiotic_bar.c
ONETONE_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_onetone_demo.c
LR1_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_lr_one_sphere.c
LEVEL1_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_level1_onetone.c
LEVEL2_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_level2_field.c
LEVEL3_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_level3_mapping.c
LEVEL4_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(IO) \
                 vtk/vtk_write_detail.c driver/driver_level4_multibond.c
/* G1: generator only — no FEM/DEM/Bond solver objects */
G1_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g1_structured.c
/* G2: neighbor+bond generate only — no FEM/DEM force solvers */
G2_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 bond/bond_search_neighbor.c bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g2_neighbor_bond.c
/* G3: generator + frozen DEM bond/force/step (no FEM/CPL) */
G3_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g3_integrated_dem.c
/* V1: mechanical suite — Generator + bond_force only (no new features) */
V1_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_v1_mech_suite.c
/* G4-1: PackingGenerator uniform random — no Solver */
G41_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/packing_fig_svg.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g4_1_uniform_sample.c
G42_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/packing_fig_svg.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g4_2_rsa.c
G43_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_cylinder.c packing/packing_fig_svg.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g4_3_region_api.c
G44_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_cylinder.c packing/packing_fig_svg.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g4_4_packing_stats.c
/* G5-1: RegionTet::inside only — no packing/solver */
G51_SRC        = $(GEOM) packing/region_tet.c \
                 driver/driver_g5_1_region_tet.c
/* G5-2: Inactive Tet filter — mesh + region only */
G52_SRC        = $(CORE) $(GEOM) packing/region_tet.c packing/region_inactive.c \
                 driver/driver_g5_2_inactive_tet.c
/* G5-3: Host Search — inactive list + host_id + N1..N4 */
G53_SRC        = $(CORE) $(GEOM) packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 driver/driver_g5_3_host_search.c
/* G5-4: DEM fill + host — Solver-ready Particle list, no dynamics */
G54_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 packing/packing_fig_svg.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g5_4_dem_fill.c
/* G6-1: G5 Generator particles → Bond → dem_step (no FEM/Mapping) */
G61_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_1_gen_solver.c
/* G6-2: Structured SC time loop — bond + dem_step × N, VTK animation */
G62_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_2_time_loop.c
/* G6-3: Boundary-controlled DEM — FIXED/PRESCRIBED_DISPLACEMENT + time loop */
G63_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_3_boundary_load.c
/* G6-4: Wave propagation — BC pulse + layer arrival delay */
G64_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_4_wave.c
/* G6-5: Elastic->Fracture — Fn=kn*(L-L0)>Ft => BROKEN */
G65_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_5_bond_break.c
/* Phase-3 S1: Generator -> Symbiotic data pipeline (no solver) */
S1_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s1_symbiotic_data.c
/* Phase-3 S2: Batch Proxy Update x=Sum Ni xi (geometry only) */
S2_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s2_proxy_batch.c
/* Phase-3 S3: Automatic Interface Bond (Proxy-Free topology) */
S3_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s3_interface_bond.c
/* Phase-3 S4: Automatic Force Return (reuse L4 mapping) */
S4_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/bond_create.c bond/bond_force.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s4_force_return.c
/* Phase-3 S5-1: One Coupled Step FEM->Proxy->Bond->DEM->ForceReturn */
S51_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/bond_create.c bond/bond_force.c \
                 fem/driver_fem_step.c fem/fem_solver.c dem/dem_solver.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s5_1_one_coupled_step.c
/* Phase-3 S5-2: Coupled Loop System Validation */
S52_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/bond_create.c bond/bond_force.c \
                 fem/driver_fem_step.c fem/fem_solver.c dem/dem_solver.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s5_2_coupled_loop.c
/* Visualization Layer V1 */
VIS            = vis/display_model.c vis/vtu_write.c vis/view_export.c
/* Phase-4 B1: Cantilever Continuity Benchmark */
B1_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b1_cantilever_symbiotic.c
/* Phase-4 B2: Uniaxial Tension Calibration */
B2_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b2_uniaxial_tension.c
/* Phase-4 B1R: Cantilever re-run with B2 kn */
B1R_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b1r_cantilever_rerun.c
/* Phase-4 B3: Stress wave across symbiotic interface */
B3_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b3_stress_wave.c
/* Phase-4 B2+: Uniaxial analytic u/eps/sig profiles */
B2P_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b2plus_uniaxial_profile.c
/* Prototype V2 CBV: Initial Contact Bonding minimal verification (standalone,
   does NOT use bond/bond_search_neighbor.c; local surface_gap<=gap_tol check) */
CBV_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_cbv_contact_bond_verify.c
/* Boundary Interaction: Rigid Analytical Wall Contact (Penalty Method) */
CONTACT        = contact/contact_wall.c
/* Engineering Benchmark BR0-2: Gmsh Mesh Import Validation */
BR0_2_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br0_2_mesh_import.c
/* Engineering Benchmark BR1: Brazilian Static Elastic (Wall Contact loading) */
BR1_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br1_static_elastic.c
/* RN-011 K / CouplingAlgorithm v2 gate: J3 via coupling_step LAG|SYNC */
RN011_K_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_rn011_phase_k_timesync.c
/* BR2-A: Load Path Transfer Audit (observe only, SYNC) */
/* BR2 Elastic: ADR015 Plate + Postprocess Standard v1.0 */
BR2_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_elastic.c
/* BR2 Target VS-1: Architecture Freeze v1.1 vertical slice */
TARGET_VS      = boundary/boundary_representation.c boundary/boundary_builder.c \
                 boundary/boundary_builder_validation.c \
                 result/interaction_result.c \
                 interaction/interaction_contact.c interaction/interaction_generate.c \
                 assembly/interaction_assembly.c
BR2_TARGET_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 $(TARGET_VS) \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_target_elastic.c
BR2_CAND_B_PROBE_SRC = $(BR2_TARGET_SRC)
BR2_CAND_B_PHYSICAL_SRC = $(BR2_TARGET_SRC)
BR2_CAND_B_MB_SRC = $(BR2_TARGET_SRC)
BR2_CAND_B_MA_SRC = $(BR2_TARGET_SRC)
BR2_BUILDER_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) \
                 mesh/mesh_import_gmsh.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 boundary/boundary_representation.c boundary/boundary_builder.c \
                 boundary/boundary_builder_validation.c \
                 driver/driver_br2_builder.c
BR2_BUILDER_B_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) \
                 mesh/mesh_import_gmsh.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 boundary/boundary_representation.c boundary/boundary_builder.c \
                 boundary/boundary_builder_validation.c \
                 driver/driver_br2_builder_b.c
BR2_INTEGRATION_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) \
                 mesh/mesh_import_gmsh.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 boundary/boundary_representation.c boundary/boundary_builder.c \
                 result/interaction_result.c \
                 interaction/interaction_contact.c interaction/interaction_generate.c \
                 assembly/interaction_assembly.c \
                 driver/driver_br2_integration.c
BR2_INTEGRATION_B_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) \
                 mesh/mesh_import_gmsh.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 boundary/boundary_representation.c boundary/boundary_builder.c \
                 result/interaction_result.c \
                 interaction/interaction_contact.c interaction/interaction_generate.c \
                 assembly/interaction_assembly.c \
                 driver/driver_br2_integration_b.c
/* BR2 Fracture Phase-2: Elastic + bond_break ON → Result/BR2_F */
BR2_F_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture.c
/* BR2 Fracture obs: denser VTK + mild V_CAP → Result/BR2_F_obs (no overwrite BR2_F) */
BR2_F_OBS_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture_obs.c
/* BR2 Fracture viz: ACTIVE-only Bond VTK + longer run → Result/BR2_F_viz */
BR2_F_VIZ_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture_viz.c
BR2_A_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br2_a_load_path_audit.c
BR2_A1_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br2_a1_interface_force_audit.c
C2_M1_SRC      = $(CORE) $(GEOM) $(SPH) \
                 mesh/mesh_import_gmsh.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_c2_m1_endpoint_identity.c
C2_M2_SRC      = $(CORE) $(GEOM) $(SPH) \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_c2_m2_transmission.c
C3_B_SRC       = $(CORE) $(GEOM) $(SPH) $(BOND) \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 bond/bond_search_neighbor.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_break.c \
                 driver/driver_c3_b_transmission.c
GMIG1_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_gmig1_bond_emit.c
GMIG1_M4F_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_br2_fracture.c \
                 driver/driver_gmig1_m4f_br2f.c
C2_M3_SRC      = $(CORE) $(GEOM) $(SPH) $(FEM) \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_c2_m3_consistency.c
/* BR2-A1 Pure FEM Hondros control (ADR015 Plate; no DEM packing) */
BR2_A1_PFEM_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 contact/contact_plate.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_a1_pure_fem_hondros.c
BR2_B_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br2_b_interface_continuity.c
BR2_B3A_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br2_b3a_dem_region_audit.c
BR3_A_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br3_a_stress_field_audit.c
BR3_B_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br3_b_stress_correctness.c
BR3_B1_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_br3_b1_pure_fem_contact_control.c
BR3_C_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c dem/dem_boundary_completion.c \
                 driver/driver_br3_c_load_equivalence.c

.PHONY: all stage1 stage2 case01 verify_case01 verify_case02 verify_case03 \
        cantilever fem_theory tension shear symbar onetone lr1 \
        level1 level2 level3 level4 g1 g2 g3 v1 g41 g42 g43 g44 g51 g52 g53 g54 g61 g62 g63 g64 g65 \
        s1 s2 s3 s4 s51 s52 b1 b2 b1r b3 b2p f0 f1 f2 f25 f26 p1 p2 p31 p32 p41 p42 cbv br0_2 br1 br2 br2_target br2_cand_b_probe br2_cand_b_physical br2_cand_b_mb br2_cand_b_ma br2_builder br2_builder_b br2_builder_b_ma br2_integration br2_integration_b br2_a br2_a1 br2_a1_pfem br2_b br2_b3a br3_a br3_b br3_b1 br3_c c2_m1 c2_m2 c2_m3 c3_b gmig1 gmig1_m4f rn011_k clean

all: stage1 stage2 case01 verify_case01 verify_case02 verify_case03 \
     tension shear cantilever symbar onetone lr1 level1 level2 level3 level4 \
     g1 g2 g3 v1 g41 g42 g43 g44 g51 g52 g53 g54 g61 g62 g63 g64 g65 s1 s2 s3 s4 s51 s52 b1 b2 b1r b3 b2p f0 f1 f2 f25 f26 p1 p2 p31 p32 p41 p42 cbv br0_2 br1

fem_theory: tension shear

stage1: proto_stage1
proto_stage1: $(CORE) driver/driver_stage1.c
	$(CC) $(CFLAGS) -o $@ $(CORE) driver/driver_stage1.c $(LDFLAGS)

stage2: proto_stage2
proto_stage2: $(GEOM) driver/driver_stage2.c
	$(CC) $(CFLAGS) -o $@ $(GEOM) driver/driver_stage2.c $(LDFLAGS)

case01: proto_case01
proto_case01: $(CASE01_SRC)
	$(CC) $(CFLAGS) -o $@ $(CASE01_SRC) $(LDFLAGS)

verify_case01: proto_verify_case01
proto_verify_case01: $(VERIFY_SRC)
	$(CC) $(CFLAGS) -o $@ $(VERIFY_SRC) $(LDFLAGS)

verify_case02: proto_verify_case02
proto_verify_case02: $(VERIFY02_SRC)
	$(CC) $(CFLAGS) -o $@ $(VERIFY02_SRC) $(LDFLAGS)

verify_case03: proto_verify_case03
proto_verify_case03: $(VERIFY03_SRC)
	$(CC) $(CFLAGS) -o $@ $(VERIFY03_SRC) $(LDFLAGS)

cantilever: proto_cantilever
proto_cantilever: $(CANTILEVER_SRC)
	$(CC) $(CFLAGS) -o $@ $(CANTILEVER_SRC) $(LDFLAGS)

tension: proto_tension
proto_tension: $(TENSION_SRC)
	$(CC) $(CFLAGS) -o $@ $(TENSION_SRC) $(LDFLAGS)

f0: proto_f0
proto_f0: $(F0_SRC)
	$(CC) $(CFLAGS) -o $@ $(F0_SRC) $(LDFLAGS)

f1: proto_f1
proto_f1: $(F1_SRC)
	$(CC) $(CFLAGS) -o $@ $(F1_SRC) $(LDFLAGS)

f2: proto_f2
proto_f2: $(F2_SRC)
	$(CC) $(CFLAGS) -o $@ $(F2_SRC) $(LDFLAGS)

f25: proto_f25
proto_f25: $(F25_SRC)
	$(CC) $(CFLAGS) -o $@ $(F25_SRC) $(LDFLAGS)

f26: proto_f26
proto_f26: $(F26_SRC)
	$(CC) $(CFLAGS) -o $@ $(F26_SRC) $(LDFLAGS)

p1: proto_p1
proto_p1: $(P1_SRC)
	$(CC) $(CFLAGS) -o $@ $(P1_SRC) $(LDFLAGS)

p2: proto_p2
proto_p2: $(P2_SRC)
	$(CC) $(CFLAGS) -o $@ $(P2_SRC) $(LDFLAGS)

p31: proto_p31
proto_p31: $(P31_SRC)
	$(CC) $(CFLAGS) -o $@ $(P31_SRC) $(LDFLAGS)

p32: proto_p32
proto_p32: $(P32_SRC)
	$(CC) $(CFLAGS) -o $@ $(P32_SRC) $(LDFLAGS)

p41: proto_p41
proto_p41: $(P41_SRC)
	$(CC) $(CFLAGS) -o $@ $(P41_SRC) $(LDFLAGS)

p42: proto_p42
proto_p42: $(P42_SRC)
	$(CC) $(CFLAGS) -o $@ $(P42_SRC) $(LDFLAGS)

shear: proto_shear
proto_shear: $(SHEAR_SRC)
	$(CC) $(CFLAGS) -o $@ $(SHEAR_SRC) $(LDFLAGS)

symbar: proto_symbar
proto_symbar: $(SYMBAR_SRC)
	$(CC) $(CFLAGS) -o $@ $(SYMBAR_SRC) $(LDFLAGS)

onetone: proto_onetone
proto_onetone: $(ONETONE_SRC)
	$(CC) $(CFLAGS) -o $@ $(ONETONE_SRC) $(LDFLAGS)

lr1: proto_lr1
proto_lr1: $(LR1_SRC)
	$(CC) $(CFLAGS) -o $@ $(LR1_SRC) $(LDFLAGS)

level1: proto_level1
proto_level1: $(LEVEL1_SRC)
	$(CC) $(CFLAGS) -o $@ $(LEVEL1_SRC) $(LDFLAGS)

level2: proto_level2
proto_level2: $(LEVEL2_SRC)
	$(CC) $(CFLAGS) -o $@ $(LEVEL2_SRC) $(LDFLAGS)

level3: proto_level3
proto_level3: $(LEVEL3_SRC)
	$(CC) $(CFLAGS) -o $@ $(LEVEL3_SRC) $(LDFLAGS)

level4: proto_level4
proto_level4: $(LEVEL4_SRC)
	$(CC) $(CFLAGS) -o $@ $(LEVEL4_SRC) $(LDFLAGS)

g1: proto_g1
proto_g1: $(G1_SRC)
	$(CC) $(CFLAGS) -o $@ $(G1_SRC) $(LDFLAGS)

g2: proto_g2
proto_g2: $(G2_SRC)
	$(CC) $(CFLAGS) -o $@ $(G2_SRC) $(LDFLAGS)

g3: proto_g3
proto_g3: $(G3_SRC)
	$(CC) $(CFLAGS) -o $@ $(G3_SRC) $(LDFLAGS)

v1: proto_v1
proto_v1: $(V1_SRC)
	$(CC) $(CFLAGS) -o $@ $(V1_SRC) $(LDFLAGS)

g41: proto_g41
proto_g41: $(G41_SRC)
	$(CC) $(CFLAGS) -o $@ $(G41_SRC) $(LDFLAGS)

g42: proto_g42
proto_g42: $(G42_SRC)
	$(CC) $(CFLAGS) -o $@ $(G42_SRC) $(LDFLAGS)

g43: proto_g43
proto_g43: $(G43_SRC)
	$(CC) $(CFLAGS) -o $@ $(G43_SRC) $(LDFLAGS)

g44: proto_g44
proto_g44: $(G44_SRC)
	$(CC) $(CFLAGS) -o $@ $(G44_SRC) $(LDFLAGS)

g51: proto_g51
proto_g51: $(G51_SRC)
	$(CC) $(CFLAGS) -o $@ $(G51_SRC) $(LDFLAGS)

g52: proto_g52
proto_g52: $(G52_SRC)
	$(CC) $(CFLAGS) -o $@ $(G52_SRC) $(LDFLAGS)

g53: proto_g53
proto_g53: $(G53_SRC)
	$(CC) $(CFLAGS) -o $@ $(G53_SRC) $(LDFLAGS)

g54: proto_g54
proto_g54: $(G54_SRC)
	$(CC) $(CFLAGS) -o $@ $(G54_SRC) $(LDFLAGS)

g61: proto_g61
proto_g61: $(G61_SRC)
	$(CC) $(CFLAGS) -o $@ $(G61_SRC) $(LDFLAGS)

g62: proto_g62
proto_g62: $(G62_SRC)
	$(CC) $(CFLAGS) -o $@ $(G62_SRC) $(LDFLAGS)

g63: proto_g63
proto_g63: $(G63_SRC)
	$(CC) $(CFLAGS) -o $@ $(G63_SRC) $(LDFLAGS)

g64: proto_g64
proto_g64: $(G64_SRC)
	$(CC) $(CFLAGS) -o $@ $(G64_SRC) $(LDFLAGS)

g65: proto_g65
proto_g65: $(G65_SRC)
	$(CC) $(CFLAGS) -o $@ $(G65_SRC) $(LDFLAGS)

s1: proto_s1
proto_s1: $(S1_SRC)
	$(CC) $(CFLAGS) -o $@ $(S1_SRC) $(LDFLAGS)

s2: proto_s2
proto_s2: $(S2_SRC)
	$(CC) $(CFLAGS) -o $@ $(S2_SRC) $(LDFLAGS)

s3: proto_s3
proto_s3: $(S3_SRC)
	$(CC) $(CFLAGS) -o $@ $(S3_SRC) $(LDFLAGS)

s4: proto_s4
proto_s4: $(S4_SRC)
	$(CC) $(CFLAGS) -o $@ $(S4_SRC) $(LDFLAGS)

s51: proto_s51
proto_s51: $(S51_SRC)
	$(CC) $(CFLAGS) -o $@ $(S51_SRC) $(LDFLAGS)

s52: proto_s52
proto_s52: $(S52_SRC)
	$(CC) $(CFLAGS) -o $@ $(S52_SRC) $(LDFLAGS)

b1: proto_b1
proto_b1: $(B1_SRC)
	$(CC) $(CFLAGS) -o $@ $(B1_SRC) $(LDFLAGS)

b2: proto_b2
proto_b2: $(B2_SRC)
	$(CC) $(CFLAGS) -o $@ $(B2_SRC) $(LDFLAGS)

b1r: proto_b1r
proto_b1r: $(B1R_SRC)
	$(CC) $(CFLAGS) -o $@ $(B1R_SRC) $(LDFLAGS)

b3: proto_b3
proto_b3: $(B3_SRC)
	$(CC) $(CFLAGS) -o $@ $(B3_SRC) $(LDFLAGS)

b2p: proto_b2p
proto_b2p: $(B2P_SRC)
	$(CC) $(CFLAGS) -o $@ $(B2P_SRC) $(LDFLAGS)

cbv: proto_cbv
proto_cbv: $(CBV_SRC)
	$(CC) $(CFLAGS) -o $@ $(CBV_SRC) $(LDFLAGS)

br0_2: proto_br0_2
proto_br0_2: $(BR0_2_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR0_2_SRC) $(LDFLAGS)

br1: proto_br1
proto_br1: $(BR1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR1_SRC) $(LDFLAGS)

rn011_k: proto_rn011_k
proto_rn011_k: $(RN011_K_SRC)
	$(CC) $(CFLAGS) -o $@ $(RN011_K_SRC) $(LDFLAGS)

br2: proto_br2
proto_br2: $(BR2_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_SRC) $(LDFLAGS)

br2_target: proto_br2_target
proto_br2_target: $(BR2_TARGET_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_TARGET_SRC) $(LDFLAGS)

br2_cand_b_probe: proto_br2_cand_b_probe
proto_br2_cand_b_probe: $(BR2_CAND_B_PROBE_SRC)
	$(CC) $(CFLAGS) -DROUND21_CANDIDATE_B_PROBE -o $@ $(BR2_CAND_B_PROBE_SRC) $(LDFLAGS)

br2_cand_b_physical: proto_br2_cand_b_physical
proto_br2_cand_b_physical: $(BR2_CAND_B_PHYSICAL_SRC)
	$(CC) $(CFLAGS) -DROUND21_CANDIDATE_B_PHYSICAL -o $@ $(BR2_CAND_B_PHYSICAL_SRC) $(LDFLAGS)

br2_cand_b_mb: proto_br2_cand_b_mb
proto_br2_cand_b_mb: $(BR2_CAND_B_MB_SRC)
	$(CC) $(CFLAGS) -DROUND22_MB_MITIGATION -o $@ $(BR2_CAND_B_MB_SRC) $(LDFLAGS)

br2_cand_b_ma: proto_br2_cand_b_ma
proto_br2_cand_b_ma: $(BR2_CAND_B_MA_SRC)
	$(CC) $(CFLAGS) -DROUND22_MA_MITIGATION -o $@ $(BR2_CAND_B_MA_SRC) $(LDFLAGS)

br2_builder: proto_br2_builder
proto_br2_builder: $(BR2_BUILDER_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_BUILDER_SRC) $(LDFLAGS)

br2_builder_b: proto_br2_builder_b
proto_br2_builder_b: $(BR2_BUILDER_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_BUILDER_B_SRC) $(LDFLAGS)

br2_builder_b_ma: proto_br2_builder_b_ma
proto_br2_builder_b_ma: $(BR2_BUILDER_B_SRC)
	$(CC) $(CFLAGS) -DROUND22_MA_MITIGATION -o $@ $(BR2_BUILDER_B_SRC) $(LDFLAGS)

br2_integration: proto_br2_integration
proto_br2_integration: $(BR2_INTEGRATION_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_INTEGRATION_SRC) $(LDFLAGS)

br2_integration_b: proto_br2_integration_b
proto_br2_integration_b: $(BR2_INTEGRATION_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_INTEGRATION_B_SRC) $(LDFLAGS)

br2_f: proto_br2_f
proto_br2_f: $(BR2_F_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_F_SRC) $(LDFLAGS)

br2_f_obs: proto_br2_f_obs
proto_br2_f_obs: $(BR2_F_OBS_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_F_OBS_SRC) $(LDFLAGS)

br2_f_viz: proto_br2_f_viz
proto_br2_f_viz: $(BR2_F_VIZ_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_F_VIZ_SRC) $(LDFLAGS)

br2_a: proto_br2_a
proto_br2_a: $(BR2_A_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_A_SRC) $(LDFLAGS)

br2_a1: proto_br2_a1
proto_br2_a1: $(BR2_A1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_A1_SRC) $(LDFLAGS)

c3_b: proto_c3_b
proto_c3_b: $(C3_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(C3_B_SRC) $(LDFLAGS)

gmig1: proto_gmig1
proto_gmig1: $(GMIG1_SRC)
	$(CC) $(CFLAGS) -o $@ $(GMIG1_SRC) $(LDFLAGS)

gmig1_m4f: proto_gmig1_m4f
proto_gmig1_m4f: $(GMIG1_M4F_SRC)
	$(CC) $(CFLAGS) -DBR2_F_NO_MAIN -DENABLE_BOUNDARY_COMPLETION=1 -o $@ $(GMIG1_M4F_SRC) $(LDFLAGS)

c2_m3: proto_c2_m3
proto_c2_m3: $(C2_M3_SRC)
	$(CC) $(CFLAGS) -o $@ $(C2_M3_SRC) $(LDFLAGS)

c2_m2: proto_c2_m2
proto_c2_m2: $(C2_M2_SRC)
	$(CC) $(CFLAGS) -o $@ $(C2_M2_SRC) $(LDFLAGS)

c2_m1: proto_c2_m1
proto_c2_m1: $(C2_M1_SRC)
	$(CC) $(CFLAGS) -o $@ $(C2_M1_SRC) $(LDFLAGS)

br2_a1_pfem: proto_br2_a1_pfem
proto_br2_a1_pfem: $(BR2_A1_PFEM_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_A1_PFEM_SRC) $(LDFLAGS)

br2_b: proto_br2_b
proto_br2_b: $(BR2_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_B_SRC) $(LDFLAGS)

br2_b3a: proto_br2_b3a
proto_br2_b3a: $(BR2_B3A_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_B3A_SRC) $(LDFLAGS)

br3_a: proto_br3_a
proto_br3_a: $(BR3_A_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR3_A_SRC) $(LDFLAGS)

br3_b: proto_br3_b
proto_br3_b: $(BR3_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR3_B_SRC) $(LDFLAGS)

br3_b1: proto_br3_b1
proto_br3_b1: $(BR3_B1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR3_B1_SRC) $(LDFLAGS)

br3_c: proto_br3_c
proto_br3_c: $(BR3_C_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR3_C_SRC) $(LDFLAGS)

clean:
	rm -f proto_stage1 proto_stage1.exe proto_stage2 proto_stage2.exe
	rm -f proto_case01 proto_case01.exe
	rm -f proto_verify_case01 proto_verify_case01.exe
	rm -f proto_verify_case02 proto_verify_case02.exe
	rm -f proto_verify_case03 proto_verify_case03.exe
	rm -f proto_cantilever proto_cantilever.exe
	rm -f proto_tension proto_tension.exe proto_shear proto_shear.exe
	rm -f proto_symbar proto_symbar.exe proto_onetone proto_onetone.exe
	rm -f proto_lr1 proto_lr1.exe
	rm -f proto_level1 proto_level1.exe proto_level2 proto_level2.exe
	rm -f proto_level3 proto_level3.exe proto_level4 proto_level4.exe
	rm -f proto_g1 proto_g1.exe proto_g2 proto_g2.exe proto_g3 proto_g3.exe
	rm -f proto_v1 proto_v1.exe proto_g41 proto_g41.exe proto_g42 proto_g42.exe
	rm -f proto_g43 proto_g43.exe proto_g44 proto_g44.exe
	rm -f proto_g51 proto_g51.exe proto_g52 proto_g52.exe proto_g53 proto_g53.exe
	rm -f proto_g54 proto_g54.exe proto_g61 proto_g61.exe
	rm -f proto_g62 proto_g62.exe proto_g63 proto_g63.exe
	rm -f proto_g64 proto_g64.exe proto_g65 proto_g65.exe
	rm -f proto_s1 proto_s1.exe proto_s2 proto_s2.exe
	rm -f proto_s3 proto_s3.exe proto_s4 proto_s4.exe
	rm -f proto_s51 proto_s51.exe proto_s52 proto_s52.exe
	rm -f proto_b1 proto_b1.exe proto_b2 proto_b2.exe proto_b1r proto_b1r.exe proto_b3 proto_b3.exe proto_b2p proto_b2p.exe
	rm -f proto_f0 proto_f0.exe proto_f1 proto_f1.exe proto_f2 proto_f2.exe
	rm -f proto_f25 proto_f25.exe
	rm -f proto_f26 proto_f26.exe
	rm -f proto_p1 proto_p1.exe
	rm -f proto_p2 proto_p2.exe
	rm -f proto_p31 proto_p31.exe
	rm -f proto_p32 proto_p32.exe
	rm -f proto_p41 proto_p41.exe
	rm -f proto_p42 proto_p42.exe
	rm -f proto_cbv proto_cbv.exe
	rm -f proto_br0_2 proto_br0_2.exe proto_br1 proto_br1.exe
	rm -f proto_rn011_k proto_rn011_k.exe
	rm -f proto_br2 proto_br2.exe proto_br2_target proto_br2_target.exe proto_br2_f proto_br2_f.exe proto_br2_f_obs proto_br2_f_obs.exe proto_br2_f_viz proto_br2_f_viz.exe proto_br2_a proto_br2_a.exe proto_br2_a1 proto_br2_a1.exe proto_br2_a1_pfem proto_br2_a1_pfem.exe proto_br2_b proto_br2_b.exe proto_br2_b3a proto_br2_b3a.exe proto_br3_a proto_br3_a.exe proto_br3_b proto_br3_b.exe proto_br3_b1 proto_br3_b1.exe proto_br3_c proto_br3_c.exe
	rm -f mesh/*.o geometry/*.o sphere/*.o bond/*.o fem/*.o dem/*.o
	rm -f vis/*.o contact/*.o coupling/*.o
