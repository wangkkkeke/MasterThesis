# Architecture Freeze v1.0 �?Prototype Makefile
CC      = gcc
CFLAGS  = -std=c99 -Wall -Wextra -O0 -g -Iinclude -Ivis
LDFLAGS = -lm

CORE = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c
GEOM = geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c
SPH  = sphere/sphere_generate.c sphere/sphere_generate_regular.c \
       sphere/sphere_classify.c sphere/sphere_clear_force.c \
       sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c
BOND = bond/bond_search_neighbor.c bond/candidate_list.c \
       bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
       bond/bond_force_parallel.c bond/bond_pb_calibrate.c \
       bond/bond_result_emit.c \
       interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
       interaction/pp_state_policy.c bond/pp_contact_table.c
FEM  = fem/driver_fem_step.c fem/fem_solver.c
DEM  = dem/dem_solver.c
CPL  = coupling/force_mapping_proxy_to_tet.c coupling/coupling_step.c \
       interaction/pc_attach.c interaction/pc_force_channel.c
IO   = vtk/vtk_write.c csv/csv_write.c

# ADR027 Phase 4.x / 5.1 evidence (PC attach; product default enable=0)
ADR027_P41_SRC = $(CORE) interaction/pc_attach.c \
                 driver/driver_adr027_phase41_pc_attach.c
ADR027_P42_SRC = $(CORE) interaction/pc_attach.c \
                 driver/driver_adr027_phase42_multi_attach.c
ADR027_P43_SRC = $(CORE) bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 interaction/pc_attach.c \
                 driver/driver_adr027_phase43_never_vs_break.c
ADR027_P51_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_adr027_phase51_coupling_pc.c
ADR027_P52_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_adr027_phase52_projection_only.c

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
# Phase-0 F0: Explicit Dynamic Kernel Verification (Foundation)
F0_SRC         = $(CORE) $(FEM) driver/driver_f0_explicit_kernel.c
# Phase-0 F1: Single Tetrahedron Elastic Verification
F1_SRC         = $(CORE) $(FEM) driver/driver_f1_single_tet_elastic.c
# Phase-0 F2: Pure FEM Cantilever (Structure)
F2_SRC         = $(CORE) $(FEM) driver/driver_f2_pure_fem_cantilever.c
# ADR025 Stage-1 F1 cantilever (WBS-4.1 packaging; Result/ADR025_F1)
ADR025_F1_SRC  = $(CORE) $(FEM) driver/driver_adr025_f1_cantilever.c
# F1 section convergence vs EB (Pure FEM; P=-1)
F1_SEC_SRC     = $(CORE) $(FEM) driver/driver_f1_section_conv.c
# F1 T10 Pure FEM vs EB (independent of T4/V2)
F1_T10_SRC     = $(CORE) fem/fem_t10.c driver/driver_f1_t10.c
# F1 T10 unit/QS verify (independent; does not overwrite F1_T10)
F1_T10_VERIFY_SRC = $(CORE) fem/fem_t10.c driver/driver_f1_t10_verify.c
# Acceptance A large-deflection T10 mesh scan (Fz=-80, gate |u|>2H)
F2_LARGEDEF_T10_SRC = $(CORE) fem/fem_t10.c driver/driver_f2_largedef_t10_scan.c
F2_LARGEDEF_T10_EXPORT_SRC = $(CORE) fem/fem_t10.c driver/driver_f2_largedef_t10_export.c
# F1 T10 + V2 (independent; does not overwrite T4/V2 paths or TrackB_*)
F1_T10_V2_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(DEM) \
                fem/fem_t10.c \
                coupling/force_mapping_proxy_to_t10.c \
                geometry/geometry_extractor.c geometry/geometry_mask.c \
                sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                result/interaction_result.c assembly/interaction_assembly.c \
                driver/driver_f1_t10_v2.c
# ADR025 Stage-2 S0 Geometry Mask (Brazilian strip instance)
ADR025_S0_SRC  = $(CORE) geometry/geometry_extractor.c geometry/geometry_mask.c \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_adr025_s0_mask.c
# Phase-0 F2.5: FEM Capability Audit (diagnostic, not a Benchmark)
F25_SRC        = $(CORE) $(FEM) driver/driver_f25_fem_capability_audit.c
# Phase-0 F2.6: Quasi-static Convergence Audit (diagnostic, not a Benchmark)
F26_SRC        = $(CORE) $(FEM) driver/driver_f26_quasi_static_convergence_audit.c
# Prototype V2 P1: Proxy Kinematics
P1_SRC         = $(CORE) geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c driver/driver_p1_proxy_kinematics.c
# Prototype V2 P2: Interface Coupling
P2_SRC         = $(CORE) geometry/point_in_tet.c geometry/barycentric.c geometry/shape_function.c sphere/sphere_find_host_tet.c sphere/sphere_proxy_update.c bond/bond_create.c bond/bond_force.c coupling/force_mapping_proxy_to_tet.c driver/driver_p2_interface_coupling.c
# Prototype V2 P3.1: Interface Static Continuity
P31_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_p3_1_interface_static_continuity.c
# Prototype V2 P3.2: Interface Dynamic Continuity
P32_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_p3_2_interface_dynamic_continuity.c
# Prototype V2 P4.1: Bond Break Correctness (minimal, single bond)
P41_SRC        = $(CORE) bond/bond_create.c bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 driver/driver_p4_1_bond_break_correctness.c
# Prototype V2 P4.2: Bond Failure Evolution (many-bond network)
P42_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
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
# G1: generator only �?no FEM/DEM/Bond solver objects
G1_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g1_structured.c
# G2: neighbor+bond generate only �?no FEM/DEM force solvers
G2_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g2_neighbor_bond.c
# G3: generator + frozen DEM bond/force/step (no FEM/CPL)
G3_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g3_integrated_dem.c
# V1: mechanical suite �?Generator + bond_force only (no new features)
V1_SRC         = $(CORE) sphere/sphere_generate_regular.c \
                 sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_v1_mech_suite.c
# G4-1: PackingGenerator uniform random �?no Solver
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
# G5-1: RegionTet::inside only �?no packing/solver
G51_SRC        = $(GEOM) packing/region_tet.c \
                 driver/driver_g5_1_region_tet.c
# G5-2: Inactive Tet filter �?mesh + region only
G52_SRC        = $(CORE) $(GEOM) packing/region_tet.c packing/region_inactive.c \
                 driver/driver_g5_2_inactive_tet.c
# G5-3: Host Search �?inactive list + host_id + N1..N4
G53_SRC        = $(CORE) $(GEOM) packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 driver/driver_g5_3_host_search.c
# G5-4: DEM fill + host �?Solver-ready Particle list, no dynamics
G54_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 packing/packing_fig_svg.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g5_4_dem_fill.c
# G6-1: G5 Generator particles �?Bond �?dem_step (no FEM/Mapping)
G61_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_1_gen_solver.c
# G6-2: Structured SC time loop �?bond + dem_step × N, VTK animation
G62_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_2_time_loop.c
# G6-3: Boundary-controlled DEM �?FIXED/PRESCRIBED_DISPLACEMENT + time loop
G63_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_3_boundary_load.c
# G6-4: Wave propagation �?BC pulse + layer arrival delay
G64_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_4_wave.c
# G6-5: Elastic->Fracture �?Fn=kn*(L-L0)>Ft => BROKEN
G65_SRC        = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_g6_5_bond_break.c
# MC-Bond fracture unit tests (verification-only c/phi/ft; no Brazilian)
BOND_MC_UNIT_SRC = $(CORE) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_mc_unit.c
.PHONY: bond_mc_unit
bond_mc_unit: proto_bond_mc_unit
	./proto_bond_mc_unit
proto_bond_mc_unit: $(BOND_MC_UNIT_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_MC_UNIT_SRC) $(LDFLAGS)
# Phase-3 S1: Generator -> Symbiotic data pipeline (no solver)
S1_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s1_symbiotic_data.c
# Phase-3 S2: Batch Proxy Update x=Sum Ni xi (geometry only)
S2_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s2_proxy_batch.c
# Phase-3 S3: Automatic Interface Bond (Proxy-Free topology)
S3_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s3_interface_bond.c
# Phase-3 S4: Automatic Force Return (reuse L4 mapping)
S4_SRC         = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s4_force_return.c
# Phase-3 S5-1: One Coupled Step FEM->Proxy->Bond->DEM->ForceReturn
S51_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 fem/driver_fem_step.c fem/fem_solver.c dem/dem_solver.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s5_1_one_coupled_step.c
# Phase-3 S5-2: Coupled Loop System Validation
S52_SRC        = $(CORE) $(GEOM) \
                 sphere/sphere_generate_regular.c sphere/sphere_proxy_update.c \
                 sphere/sphere_clear_force.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 packing/region_tet.c packing/region_inactive.c \
                 sphere/sphere_assign_host.c \
                 bond/bond_search_interface.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 fem/driver_fem_step.c fem/fem_solver.c dem/dem_solver.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_s5_2_coupled_loop.c
# Visualization Layer V1
VIS            = vis/display_model.c vis/vtu_write.c vis/view_export.c
# Phase-4 B1: Cantilever Continuity Benchmark
B1_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b1_cantilever_symbiotic.c
# Phase-4 B2: Uniaxial Tension Calibration
B2_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b2_uniaxial_tension.c
# Phase-4 B1R: Cantilever re-run with B2 kn
B1R_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b1r_cantilever_rerun.c
# Phase-4 B3: Stress wave across symbiotic interface
B3_SRC         = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b3_stress_wave.c
# Phase-4 B2+: Uniaxial analytic u/eps/sig profiles
B2P_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 $(VIS) \
                 driver/driver_b2plus_uniaxial_profile.c
# Prototype V2 CBV: Initial Contact Bonding minimal verification (standalone,
#   does NOT use bond/bond_search_neighbor.c; local surface_gap<=gap_tol check)
CBV_SRC        = $(CORE) sphere/sphere_generate_regular.c \
                 bond/bond_create.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_cbv_contact_bond_verify.c
# B5-E E0: convex cutter Contact probe (exploratory; no FEM/DEM/Bond)
B5E_E0_SRC     = $(CORE) contact/contact_plate.c contact/plate_motion.c \
                 driver/driver_b5e_e0_convex_contact.c
# B6-E E0: 3D disc pure-roll kinematics (exploratory; no Bond/rock)
B6E_E0_SRC     = driver/driver_b6e_e0_disc_kinematics.c
# B6-E E1: 3D PureDEM disc rolling breakage (exploratory)
B6E_E1_SRC     = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 sphere/sphere_pack_box_dense.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c \
                 bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_contact_force.c interaction/pp_state_policy.c bond/pp_contact_table.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 contact/contact_disc.c \
                 fem/fem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b6e_e1_puredem_roll.c
# B5-E E1: Pure DEM indentation with convex cutter (exploratory)
B5E_E1_SRC     = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c \
                 bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 fem/fem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b5e_e1_puredem_indent.c
# B5-E E1-PACK: SC -> rect_random_dense geometry-only compare (exploratory)
B5E_E1_PACK_SRC = $(CORE) sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
                 fem/fem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b5e_e1_rdense_pack.c
# B5-E E2: symbiotic indent with E1-PACK rdense + convex cutter (exploratory)
B5E_E2_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 sphere/sphere_pack_rect_dense.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b5e_e2_sym_indent.c
# B6-E E2: 3D SYM disc roll (strip pocket on NZ>=2 mesh; exploratory)
B6E_E2_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 sphere/sphere_pack_box_dense.c \
                 contact/contact_disc.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b6e_e2_sym_roll.c
# B6-E E2-R3D: true 3D pocket SYM roll (Gmsh FAR void + box_pocket; exploratory)
B6E_E2_R3D_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 sphere/sphere_pack_box_dense.c \
                 contact/contact_disc.c \
                 mesh/mesh_import_gmsh.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b6e_e2_r3d_sym_roll.c
# B6-E E3: Matched PureDEM + compare vs SYM-R3D (exploratory)
B6E_E3_PUREDEM_SRC = $(CORE) sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 sphere/sphere_pack_box_dense.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c \
                 bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_contact_force.c interaction/pp_state_policy.c bond/pp_contact_table.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 contact/contact_disc.c \
                 fem/fem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b6e_e3_puredem_roll.c
B6E_E3_COMPARE_SRC = driver/driver_b6e_e3_compare.c
# B5-E E3 PureDEM-REF: full-block rdense (same pack/mat/gap/load as E2)
B5E_E3_PUREDEM_SRC = $(CORE) sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c \
                 bond/bond_create.c bond/bond_force.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 dem/dem_solver.c boundary/boundary_bc.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 fem/fem_solver.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_b5e_e3_puredem_rdense.c
# B5-E E3 compare aggregator (CSV only; no re-sim)
B5E_E3_COMPARE_SRC = driver/driver_b5e_e3_compare.c
# B5-E E3-FEMCONTACT: why cutter hits FEM top (audit only)
B5E_E3_FEMCONTACT_SRC = $(CORE) contact/contact_plate.c contact/plate_motion.c \
                 driver/driver_b5e_e3_femcontact_audit.c
# Boundary Interaction: Rigid Analytical Wall Contact (Penalty Method)
CONTACT        = contact/contact_wall.c
# Engineering Benchmark BR0-2: Gmsh Mesh Import Validation
BR0_2_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br0_2_mesh_import.c
# Engineering Benchmark BR1: Brazilian Static Elastic (Wall Contact loading)
BR1_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) $(CONTACT) \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br1_static_elastic.c
# RN-011 K / CouplingAlgorithm v2 gate: J3 via coupling_step LAG|SYNC
RN011_K_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 driver/driver_rn011_phase_k_timesync.c
# BR2-A: Load Path Transfer Audit (observe only, SYNC)
# BR2 Elastic: ADR015 Plate + Postprocess Standard v1.0
BR2_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_elastic.c
# BR2 Target VS-1: Architecture Freeze v1.1 vertical slice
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
# BR2 Fracture Phase-2: Elastic + bond_break ON �?Result/BR2_F
BR2_F_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture.c
# BR2 Fracture obs: denser VTK + mild V_CAP �?Result/BR2_F_obs (no overwrite BR2_F)
BR2_F_OBS_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture_obs.c
# BR2 Fracture viz: ACTIVE-only Bond VTK + longer run �?Result/BR2_F_viz
BR2_F_VIZ_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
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
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 driver/driver_c3_b_transmission.c
GMIG1_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_gmig1_bond_emit.c
GMIG1_M4F_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_br2_fracture.c \
                 driver/driver_gmig1_m4f_br2f.c
BR2_F_VTK_PAT_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_br2_fracture.c \
                 driver/driver_br2_f_vtk_physical.c
BR2_RSA_PACK_SRC = $(CORE) $(GEOM) $(SPH) \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 packing/packing_rsa.c packing/packing_uniform_random.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_rsa_packing.c
BR2_DENSE_SRC  = $(CORE) $(GEOM) $(SPH) $(DEM) \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 packing/packing_rsa.c packing/packing_uniform_random.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_dense_random.c
BR2_G0_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_g0_setup.c
BR2_G0_A1_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_g0_a1_geom.c
# L1 acceptance: random dense non-uniform packing + census only (no bond/load).
# Writes Result/BR2_L1_PACK; never touches BR2_G0_* baselines.
BR2_L1_PACK_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_random_dense.c \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_br2_l1_pack.c
# L1 static packing diagnosis: read-only post-process of Result/BR2_L1_PACK.
BR2_L1_DIAG_SRC = driver/driver_br2_l1_diag.c
BR2_G0_AB_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_br2_g0_elastic_ab.c
# G0 fracture acceptance: ADR024 pack + bond_break �?Result/BR2_G0_F (never BR2_F)
BR2_G0_F_SRC   = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 dem/dem_boundary_completion.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_fracture.c
# BPM N0: frozen L1 pack + L2 FF contact + G0 PF interface �?Result/BR2_BPM_N0
BR2_BPM_N0_SRC = $(BR2_G0_F_SRC) sphere/sphere_pack_random_dense.c \
                 sphere/sphere_pack_mesh_guided.c
# ADR025 Stage 2.5 far-field no-sphere
ADR025_S25_SRC = $(CORE) geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c mesh/mesh_import_gmsh.c \
                 driver/driver_adr025_s25_far_no_sphere.c
# ADR025 Stage 3 Proxy Layer + Mapping
ADR025_S3_SRC  = $(CORE) $(GEOM) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_find_host_tet.c \
                 sphere/sphere_proxy_update.c sphere/sphere_proxy_layer.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_adr025_s3_proxy_mapping.c
# ADR025 Stage 4 InterfaceBond
ADR025_S4_SRC  = $(CORE) $(GEOM) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_find_host_tet.c \
                 sphere/sphere_proxy_update.c sphere/sphere_proxy_layer.c \
                 sphere/sphere_clear_force.c \
                 bond/bond_search_interface.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_adr025_s4_interface_bond.c
# D3 BR2_Strip symbiotic loading (ADR025 Stage 5�?)
BR2_STRIP_SRC  = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_strip.c
# D3 BR2_Strip_F symbiotic fracture (ADR025 Stage 7 S4+S6)
BR2_STRIP_F_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_strip_f.c
# ADR027 BR2 Projection Integration / Physical Acceptance (no Proxy)
BR2_PROJ_PA_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_projection_pa.c
# ADR027 Phase A Projection Baseline Physical Acceptance
BR2_PROJ_BASE_A_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_projection_baseline_a.c
# C0 symbiotic elastic cantilever strip (VERIF C0/C1/C2 ladder)
C0_CANT_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_c0_cantilever_strip.c
# C1 field continuity + softening source
C1_CANT_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_c1_cantilever_field.c
# C0 calibration campaign (baseline + screen + fine kn)
CALIB_C0_SRC   = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_calib_c0_cantilever.c
# C2 cantilever DEM fracture zone (Prototype v1 freeze + bond break)
C2_CANT_SRC    = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_c2_cantilever_strip_f.c
# V2 Equivalent Bridge Stiffness Calibration (Phase V2-Implementation)
EBC_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_equiv_bridge_calib.c
# V2 Bridge Topology Design Track A (Phase V2-Design)
BTD_SRC        = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_bridge_topology_design.c
# V2 Bridge Topology Design Track B �?shear ks (fixed T2)
BTD_B_SRC      = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_bridge_shear_ks.c
# V2 Bridge-only S/R kinematics (no cantilever ks scan)
BTD_BO_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 mesh/mesh_import_gmsh.c \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_bridge_only_mech.c
# D3 pure DEM control (ADR025 Stage 8 S5)
BR2_DEM_SRC    = $(CORE) $(GEOM) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_generate.c \
                 sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c bond/bond_create.c bond/bond_force.c \
                 bond/bond_result_emit.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 dem/dem_solver.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_dem.c
# Verification: S5 DEM-subdomain plate reaction compare (no ADR025 change)
S5_DEM_R_SRC   = driver/driver_s5_dem_reaction_compare.c
# ADR025 R1 efficiency strip vs pure DEM
R1_EFF_SRC     = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_proxy_layer.c \
                 mesh/mesh_import_gmsh.c mesh/mesh_import_rigid_display.c \
                 contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_adr025_r1_efficiency.c
# Ch5 fracture observation package (post-process, no re-solve)
CH5_OBS_SRC    = driver/driver_ch5_fracture_obs.c
C2_M3_SRC      = $(CORE) $(GEOM) $(SPH) $(FEM) \
                 mesh/mesh_import_gmsh.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 result/interaction_result.c \
                 assembly/interaction_assembly.c \
                 driver/driver_c2_m3_consistency.c
# BR2-A1 Pure FEM Hondros control (ADR015 Plate; no DEM packing)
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

.PHONY: adr027_p41 adr027_p42 adr027_p43 adr027_p51 adr027_p52
adr027_p41: tools/adr027_phase41.exe
tools/adr027_phase41.exe: $(ADR027_P41_SRC) include/pc_projection_attach.h
	$(CC) $(CFLAGS) -o $@ $(ADR027_P41_SRC) $(LDFLAGS)
adr027_p42: tools/adr027_phase42.exe
tools/adr027_phase42.exe: $(ADR027_P42_SRC) include/pc_projection_attach.h
	$(CC) $(CFLAGS) -o $@ $(ADR027_P42_SRC) $(LDFLAGS)
adr027_p43: tools/adr027_phase43.exe
tools/adr027_phase43.exe: $(ADR027_P43_SRC) include/pc_projection_attach.h
	$(CC) $(CFLAGS) -o $@ $(ADR027_P43_SRC) $(LDFLAGS)
adr027_p51: tools/adr027_phase51.exe
tools/adr027_phase51.exe: $(ADR027_P51_SRC) include/pc_projection_attach.h include/coupling_step.h
	$(CC) $(CFLAGS) -o $@ $(ADR027_P51_SRC) $(LDFLAGS)
adr027_p52: tools/adr027_phase52.exe
tools/adr027_phase52.exe: $(ADR027_P52_SRC) include/pc_projection_attach.h include/coupling_step.h
	$(CC) $(CFLAGS) -o $@ $(ADR027_P52_SRC) $(LDFLAGS)

.PHONY: all stage1 stage2 case01 verify_case01 verify_case02 verify_case03 \
        cantilever fem_theory tension shear symbar onetone lr1 \
        level1 level2 level3 level4 g1 g2 g3 v1 g41 g42 g43 g44 g51 g52 g53 g54 g61 g62 g63 g64 g65 \
        s1 s2 s3 s4 s51 s52 b1 b2 b1r b3 b2p f0 f1 f2 f25 f26 adr025_f1 adr025_s0 adr025_s25 adr025_s3 adr025_s4 br2_strip br2_strip_f br2_dem s5_dem_r r1 ch5 c0 c1 c2 calib_c0 equiv_bridge ebc btd bridge_topo p1 p2 p31 p32 p41 p42 cbv br0_2 br1 br2 br2_target br2_cand_b_probe br2_cand_b_physical br2_cand_b_mb br2_cand_b_ma br2_builder br2_builder_b br2_builder_b_ma br2_integration br2_integration_b br2_a br2_a1 br2_a1_pfem br2_b br2_b3a br3_a br3_b br3_b1 br3_c c2_m1 c2_m2 c2_m3 c3_b gmig1 gmig1_m4f br2_f br2_f_vtk_pat br2_rsa_pack br2_dense br2_g0 br2_g0_ab br2_g0_f br2_bpm_n0 br2_bpm_l3a br2_bpm_l3arc br2_bpm_l3arc_d br2_bpm_l3ft br2_bpm_l3fts br2_bpm_l3sym br2_bpm_l3pp br2_bpm_l3ppd br2_bpm_l3ppe br2_bpm_l3ppm br2_bpm_l3pfe br2_bpm_l3pfd br2_bpm_l3pfb br2_bpm_l3pfb_vtk br2_bpm_l3csd br2_bpm_l3map br2_g0_p1 br2_g0_p2 rn011_k clean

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

adr025_f1: proto_adr025_f1
proto_adr025_f1: $(ADR025_F1_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR025_F1_SRC) $(LDFLAGS)

f1_sec: proto_f1_sec
proto_f1_sec: $(F1_SEC_SRC)
	$(CC) $(CFLAGS) -o $@ $(F1_SEC_SRC) $(LDFLAGS)

f1_t10: proto_f1_t10
proto_f1_t10: $(F1_T10_SRC)
	$(CC) $(CFLAGS) -o $@ $(F1_T10_SRC) $(LDFLAGS)

f2_largedef_t10: proto_f2_largedef_t10
proto_f2_largedef_t10: $(F2_LARGEDEF_T10_SRC)
	$(CC) $(CFLAGS) -o $@ $(F2_LARGEDEF_T10_SRC) $(LDFLAGS)

f2_largedef_t10_export: proto_f2_largedef_t10_export
proto_f2_largedef_t10_export: $(F2_LARGEDEF_T10_EXPORT_SRC)
	$(CC) $(CFLAGS) -o $@ $(F2_LARGEDEF_T10_EXPORT_SRC) $(LDFLAGS)

f1_t10_verify: proto_f1_t10_verify
proto_f1_t10_verify: $(F1_T10_VERIFY_SRC)
	$(CC) $(CFLAGS) -o $@ $(F1_T10_VERIFY_SRC) $(LDFLAGS)

f1_t10_v2: proto_f1_t10_v2
proto_f1_t10_v2: $(F1_T10_V2_SRC)
	$(CC) $(CFLAGS) -o $@ $(F1_T10_V2_SRC) $(LDFLAGS)

# Case W: T10 FEM 0.75 + BPM_PACKED DEM 0.25 tip pulse wave demo
CASE_W_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(DEM) \
             fem/fem_t10.c \
             coupling/force_mapping_proxy_to_t10.c \
             sphere/sphere_pack_box_dense.c \
             result/interaction_result.c assembly/interaction_assembly.c \
             vtk/vtk_write.c vtk/vtk_write_detail.c \
             driver/driver_case_w_wave_t10_bpm.c
case_w: proto_case_w
proto_case_w: $(CASE_W_SRC)
	$(CC) $(CFLAGS) -o $@ $(CASE_W_SRC) $(LDFLAGS)

# Case B2 Scheme A: FEM|DEM-gap|FEM tip on FEM; BPM_PACKED + B.1 QS
CASE_B2_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(DEM) \
             fem/fem_t10.c \
             coupling/force_mapping_proxy_to_t10.c \
             sphere/sphere_pack_box_dense.c \
             result/interaction_result.c assembly/interaction_assembly.c \
             vtk/vtk_write.c vtk/vtk_write_detail.c \
             driver/driver_case_b2_static_t10_bpm.c
case_b2: proto_case_b2
proto_case_b2: $(CASE_B2_SRC)
	$(CC) $(CFLAGS) -o $@ $(CASE_B2_SRC) $(LDFLAGS)

# PARALLEL_MIN v0.1 independent bond verify (no cantilever/V2/BR2)
BOND_PB_MIN_SRC = $(CORE) dem/dem_solver.c \
                  sphere/sphere_clear_force.c \
                  bond/bond_create.c bond/bond_force.c \
                  bond/bond_force_parallel.c bond/bond_pb_calibrate.c \
                  bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                  interaction/pp_state_policy.c bond/pp_contact_table.c \
                  driver/driver_bond_pb_min_verify.c
bond_pb_min: proto_bond_pb_min_verify
proto_bond_pb_min_verify: $(BOND_PB_MIN_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_MIN_SRC) $(LDFLAGS)

# Pure DEM cantilever: SPRING_CENTER vs PARALLEL_MIN vs EB (no FEM/V2/BR2)
BOND_PB_CANT_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_cantilever_dem.c
bond_pb_cant: proto_bond_pb_cantilever_dem
proto_bond_pb_cantilever_dem: $(BOND_PB_CANT_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_CANT_SRC) $(LDFLAGS)

# PARALLEL_MIN section convergence 2x2/4x4/6x6 (no FEM/V2/BR2)
BOND_PB_SECCONV_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_section_conv.c
bond_pb_secconv: proto_bond_pb_section_conv
proto_bond_pb_section_conv: $(BOND_PB_SECCONV_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_SECCONV_SRC) $(LDFLAGS)

# PARALLEL_MIN macro stiffness audit (kinematic probes; no Bond Law change)
BOND_PB_STIFF_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_stiff_audit.c
bond_pb_stiff: proto_bond_pb_stiff_audit
proto_bond_pb_stiff_audit: $(BOND_PB_STIFF_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_STIFF_SRC) $(LDFLAGS)

# Mb bending_scale probe (diagnostic; formal v0.1 <=> scale=1)
BOND_PB_BENDSC_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bend_scale.c
bond_pb_bendsc: proto_bond_pb_bend_scale
proto_bond_pb_bend_scale: $(BOND_PB_BENDSC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BENDSC_SRC) $(LDFLAGS)

# Bending channel decomposition Fn / Fs / MbMt
BOND_PB_BENDDC_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bend_decomp.c
bond_pb_benddc: proto_bond_pb_bend_decomp
proto_bond_pb_bend_decomp: $(BOND_PB_BENDDC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BENDDC_SRC) $(LDFLAGS)

# us translation/rotation decomposition for Fs/EI
BOND_PB_USDC_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_us_decomp.c
bond_pb_usdc: proto_bond_pb_us_decomp
proto_bond_pb_us_decomp: $(BOND_PB_USDC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_USDC_SRC) $(LDFLAGS)

# us physics review (single-bond kinematics; no formal law change)
bond_pb_usphys: proto_bond_pb_us_physics
proto_bond_pb_us_physics: driver/driver_bond_pb_us_physics.c
	$(CC) $(CFLAGS) -o $@ driver/driver_bond_pb_us_physics.c $(LDFLAGS)

# PARALLEL_MIN macro bending EI calib + frozen-QS channel diag
BOND_PB_BENDCAL_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bend_calib.c
bond_pb_bendcal: proto_bond_pb_bend_calib
proto_bond_pb_bend_calib: $(BOND_PB_BENDCAL_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BENDCAL_SRC) $(LDFLAGS)

# Consistent EB pure-bend probe (no QS)
BOND_PB_EBBEND_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_eb_bend_probe.c
bond_pb_ebbend: proto_bond_pb_eb_bend_probe
proto_bond_pb_eb_bend_probe: $(BOND_PB_EBBEND_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_EBBEND_SRC) $(LDFLAGS)

# QS deformation mode vs EB
BOND_PB_QSMODE_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_qs_mode.c
bond_pb_qsmode: proto_bond_pb_qs_mode
proto_bond_pb_qs_mode: $(BOND_PB_QSMODE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_QSMODE_SRC) $(LDFLAGS)

# End BC / tip load transfer diagnostic
BOND_PB_ENDBC_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_end_bc.c
bond_pb_endbc: proto_bond_pb_end_bc
proto_bond_pb_end_bc: $(BOND_PB_ENDBC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_ENDBC_SRC) $(LDFLAGS)

# 2x2 lattice anisotropy + 2x2/4x4 EB probe
BOND_PB_ANISO_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_lattice_aniso.c
bond_pb_aniso: proto_bond_pb_lattice_aniso
proto_bond_pb_lattice_aniso: $(BOND_PB_ANISO_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_ANISO_SRC) $(LDFLAGS)

# Section convergence EB kinematic 2x2/4x4/6x6
BOND_PB_SECEB_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_sec_conv_eb.c
bond_pb_seceb: proto_bond_pb_sec_conv_eb
proto_bond_pb_sec_conv_eb: $(BOND_PB_SECEB_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_SECEB_SRC) $(LDFLAGS)

# QS section kinematics vs EB
BOND_PB_SECKIN_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_qs_seckin.c
bond_pb_seckin: proto_bond_pb_qs_seckin
proto_bond_pb_qs_seckin: $(BOND_PB_SECKIN_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_SECKIN_SRC) $(LDFLAGS)

# QS section rotation / BC kinematics
BOND_PB_ROTKIN_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_qs_rotkin.c
bond_pb_rotkin: proto_bond_pb_qs_rotkin
proto_bond_pb_qs_rotkin: $(BOND_PB_ROTKIN_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_ROTKIN_SRC) $(LDFLAGS)

# Root BC sensitivity A/B/C
BOND_PB_ROOTBC_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_root_bc.c
bond_pb_rootbc: proto_bond_pb_root_bc
proto_bond_pb_root_bc: $(BOND_PB_ROOTBC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_ROOTBC_SRC) $(LDFLAGS)

# Pure-bend / four-point-bend QS vs tip end-force QS
BOND_PB_PUREBEND_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_purebend.c
bond_pb_purebend: proto_bond_pb_purebend
proto_bond_pb_purebend: $(BOND_PB_PUREBEND_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_PUREBEND_SRC) $(LDFLAGS)

# GA_eff shear stiffness diagnostic (probe vs cantilever)
BOND_PB_GAEFF_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_gaeff.c
bond_pb_gaeff: proto_bond_pb_gaeff
proto_bond_pb_gaeff: $(BOND_PB_GAEFF_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_GAEFF_SRC) $(LDFLAGS)

# 4x4 section end-force cantilever QS vs 2x2 baseline
BOND_PB_CANT44_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_cant_4x4.c
bond_pb_cant44: proto_bond_pb_cant_4x4
proto_bond_pb_cant_4x4: $(BOND_PB_CANT44_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_CANT44_SRC) $(LDFLAGS)

# SC vs RSA packing topology cantilever QS
BOND_PB_PACKTOP_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   packing/packing_uniform_random.c packing/packing_rsa.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_packtop.c
bond_pb_packtop: proto_bond_pb_packtop
proto_bond_pb_packtop: $(BOND_PB_PACKTOP_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_PACKTOP_SRC) $(LDFLAGS)

# High-Z random packing vs SC (sparse RSA voided)
BOND_PB_PACKHIZ_SRC = $(CORE) $(GEOM) \
                   sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
                   packing/packing_uniform_random.c packing/packing_rsa.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_packhiz.c
bond_pb_packhiz: proto_bond_pb_packhiz
proto_bond_pb_packhiz: $(BOND_PB_PACKHIZ_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_PACKHIZ_SRC) $(LDFLAGS)

# BPM_PACKED Step 1-2: 3D box dense packing only (phi required)
BOND_PB_BPM_S12_SRC = $(CORE) \
                   sphere/sphere_pack_box_dense.c \
                   driver/driver_bond_pb_bpm_pack_s12.c
bond_pb_bpm_s12: proto_bond_pb_bpm_pack_s12
proto_bond_pb_bpm_pack_s12: $(BOND_PB_BPM_S12_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_S12_SRC) $(LDFLAGS)

# BPM_PACKED Steps 3-5: CONTACT -> 1:1 Builder -> PARALLEL_MIN census (no QS)
BOND_PB_BPM_S35_SRC = $(CORE) \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_census.c
bond_pb_bpm_s35: proto_bond_pb_bpm_census
proto_bond_pb_bpm_census: $(BOND_PB_BPM_S35_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_S35_SRC) $(LDFLAGS)

# BPM_PACKED Stage B: kinematic EA/GA/EI probes (no cantilever QS)
BOND_PB_BPM_SB_SRC = $(CORE) \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stageb.c
bond_pb_bpm_sb: proto_bond_pb_bpm_stageb
proto_bond_pb_bpm_stageb: $(BOND_PB_BPM_SB_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_SB_SRC) $(LDFLAGS)

BOND_PB_BPM_SB1_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stageb1.c
bond_pb_bpm_sb1: proto_bond_pb_bpm_stageb1
proto_bond_pb_bpm_stageb1: $(BOND_PB_BPM_SB1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_SB1_SRC) $(LDFLAGS)

BOND_PB_BPM_AUD_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_audit.c
bond_pb_bpm_aud: proto_bond_pb_bpm_stagec_audit
proto_bond_pb_bpm_stagec_audit: $(BOND_PB_BPM_AUD_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_AUD_SRC) $(LDFLAGS)

BOND_PB_BPM_XF_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_xforce.c
bond_pb_bpm_xf: proto_bond_pb_bpm_stagec_xforce
proto_bond_pb_bpm_stagec_xforce: $(BOND_PB_BPM_XF_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_XF_SRC) $(LDFLAGS)

BOND_PB_BPM_XS_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_xsection.c
bond_pb_bpm_xs: proto_bond_pb_bpm_stagec_xsection
proto_bond_pb_bpm_stagec_xsection: $(BOND_PB_BPM_XS_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_XS_SRC) $(LDFLAGS)

BOND_PB_BPM_TC_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_tipcensus.c
bond_pb_bpm_tc: proto_bond_pb_bpm_stagec_tipcensus
proto_bond_pb_bpm_stagec_tipcensus: $(BOND_PB_BPM_TC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_TC_SRC) $(LDFLAGS)

BOND_PB_BPM_LC_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_layerchain.c
bond_pb_bpm_lc: proto_bond_pb_bpm_stagec_layerchain
proto_bond_pb_bpm_stagec_layerchain: $(BOND_PB_BPM_LC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_LC_SRC) $(LDFLAGS)

BOND_PB_BPM_EQ_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_eqdiag.c
bond_pb_bpm_eq: proto_bond_pb_bpm_stagec_eqdiag
proto_bond_pb_bpm_stagec_eqdiag: $(BOND_PB_BPM_EQ_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_EQ_SRC) $(LDFLAGS)

BOND_PB_BPM_SC_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec.c
bond_pb_bpm_sc: proto_bond_pb_bpm_stagec
proto_bond_pb_bpm_stagec: $(BOND_PB_BPM_SC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_SC_SRC) $(LDFLAGS)

BOND_PB_BPM_RA_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
                   sphere/sphere_pack_box_dense.c sphere/sphere_clear_force.c \
                   dem/dem_solver.c \
                   bond/bond_search_neighbor.c bond/candidate_list.c \
                   bond/interaction_build_bonds.c bond/bond_create.c \
                   bond/bond_force.c bond/bond_force_parallel.c \
                   bond/bond_pb_calibrate.c \
                   bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                   bond/bond_result_emit.c \
                   result/interaction_result.c assembly/interaction_assembly.c \
                   interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                   interaction/pp_state_policy.c bond/pp_contact_table.c \
                   driver/driver_bond_pb_bpm_stagec_rootaudit.c
bond_pb_bpm_ra: proto_bond_pb_bpm_stagec_rootaudit
proto_bond_pb_bpm_stagec_rootaudit: $(BOND_PB_BPM_RA_SRC)
	$(CC) $(CFLAGS) -o $@ $(BOND_PB_BPM_RA_SRC) $(LDFLAGS)

adr025_s0: proto_adr025_s0
proto_adr025_s0: $(ADR025_S0_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR025_S0_SRC) $(LDFLAGS)

adr025_s25: proto_adr025_s25
proto_adr025_s25: $(ADR025_S25_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR025_S25_SRC) $(LDFLAGS)

adr025_s3: proto_adr025_s3
proto_adr025_s3: $(ADR025_S3_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR025_S3_SRC) $(LDFLAGS)

adr025_s4: proto_adr025_s4
proto_adr025_s4: $(ADR025_S4_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR025_S4_SRC) $(LDFLAGS)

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

b5e_e0: proto_b5e_e0
proto_b5e_e0: $(B5E_E0_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E0_SRC) $(LDFLAGS)

b6e_e0: proto_b6e_e0
proto_b6e_e0: $(B6E_E0_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E0_SRC) $(LDFLAGS)

b6e_e1: proto_b6e_e1
proto_b6e_e1: $(B6E_E1_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E1_SRC) $(LDFLAGS)

b6e_e2: proto_b6e_e2
proto_b6e_e2: $(B6E_E2_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E2_SRC) $(LDFLAGS)

b6e_e2_r3d: proto_b6e_e2_r3d
proto_b6e_e2_r3d: $(B6E_E2_R3D_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E2_R3D_SRC) $(LDFLAGS)

b6e_e3: proto_b6e_e3_puredem proto_b6e_e3_compare
proto_b6e_e3_puredem: $(B6E_E3_PUREDEM_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E3_PUREDEM_SRC) $(LDFLAGS)

proto_b6e_e3_compare: $(B6E_E3_COMPARE_SRC)
	$(CC) $(CFLAGS) -o $@ $(B6E_E3_COMPARE_SRC) $(LDFLAGS)

b5e_e1: proto_b5e_e1
proto_b5e_e1: $(B5E_E1_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E1_SRC) $(LDFLAGS)

b5e_e1_rdense_pack: proto_b5e_e1_rdense_pack
proto_b5e_e1_rdense_pack: $(B5E_E1_PACK_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E1_PACK_SRC) $(LDFLAGS)

b5e_e2: proto_b5e_e2
proto_b5e_e2: $(B5E_E2_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E2_SRC) $(LDFLAGS)

b5e_e3_puredem: proto_b5e_e3_puredem
proto_b5e_e3_puredem: $(B5E_E3_PUREDEM_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E3_PUREDEM_SRC) $(LDFLAGS)

b5e_e3_compare: proto_b5e_e3_compare
proto_b5e_e3_compare: $(B5E_E3_COMPARE_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E3_COMPARE_SRC) $(LDFLAGS)

b5e_e3_femcontact: proto_b5e_e3_femcontact
proto_b5e_e3_femcontact: $(B5E_E3_FEMCONTACT_SRC)
	$(CC) $(CFLAGS) -o $@ $(B5E_E3_FEMCONTACT_SRC) $(LDFLAGS)

b5e_e3: proto_b5e_e3_puredem proto_b5e_e3_compare

br0_2: proto_br0_2
proto_br0_2: $(BR0_2_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR0_2_SRC) $(LDFLAGS)

br1: proto_br1
proto_br1: $(BR1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR1_SRC) $(LDFLAGS)

rn011_k: proto_rn011_k
proto_rn011_k: $(RN011_K_SRC)
	$(CC) $(CFLAGS) -o $@ $(RN011_K_SRC) $(LDFLAGS)

# Historic pre-G0 BR2 stack (not Baseline-G0). Binary: proto_br2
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

# Dual baseline (ADR024 promote 2026-08-04):
#   Baseline-G0 (default geometry): make br2 | br2_g0_f  �?Result/BR2_G0_F
#   D3 symbiotic strip:             make br2_strip       �?Result/BR2_Strip
#   D3 strip fracture (Stage7):     make br2_strip_f     �?Result/BR2_Strip_F
#   Baseline-F  (LEGACY fracture):  make br2_f            �?Result/BR2_F
#   Historic early stack binary:    make proto_br2        (not daily default)
# Never overwrite Result/BR2_F. BC stays OFF on G0/strip path.
br2: br2_g0_f

# D3 ADR025 strip symbiotic loading (Stage 5�?)
br2_strip: proto_br2_strip
proto_br2_strip: $(BR2_STRIP_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_STRIP_SRC) $(LDFLAGS)

# D3 ADR025 strip symbiotic fracture (Stage 7 S4+S6)
br2_strip_f: proto_br2_strip_f
proto_br2_strip_f: $(BR2_STRIP_F_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_STRIP_F_SRC) $(LDFLAGS)

# Lock-era D3 P2 diagnostic (SPACING=0.004; Ft_delay only; continuous window)
# OUT: Result/BR2_D3_P2diag_s0 — does NOT overwrite BR2_Strip_F
BR2_D3_P2DIAG_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_random_dense.c sphere/sphere_proxy_layer.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_d3_p2diag.c
.PHONY: br2_d3_p2diag
br2_d3_p2diag: proto_br2_d3_p2diag
proto_br2_d3_p2diag: $(BR2_D3_P2DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_D3_P2DIAG_SRC) $(LDFLAGS)

# P3: same driver + -DBR2_D3_P3; Ft=184.4 N; OUT=Result/BR2_D3_P3_s0
.PHONY: br2_d3_p3
br2_d3_p3: proto_br2_d3_p3
proto_br2_d3_p3: $(BR2_D3_P2DIAG_SRC)
	$(CC) $(CFLAGS) -DBR2_D3_P3 -o $@ $(BR2_D3_P2DIAG_SRC) $(LDFLAGS)

# Peer-mechanism reproduction gate v2 (frozen D3 only; Strip_F archived not scored)
.PHONY: peer_mech_repro
peer_mech_repro:
	py -3 tools/_peer_mech_repro_gate_tmp.py

br2_proj_pa: proto_br2_proj_pa
proto_br2_proj_pa: $(BR2_PROJ_PA_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PA_SRC) $(LDFLAGS)

br2_proj_base_a: proto_br2_proj_base_a
proto_br2_proj_base_a: $(BR2_PROJ_BASE_A_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_BASE_A_SRC) $(LDFLAGS)

BR2_PROJ_TRIAL_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_product_trial.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_product_trial: proto_br2_proj_product_trial
proto_br2_proj_product_trial: $(BR2_PROJ_TRIAL_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_TRIAL_SRC) $(LDFLAGS)

BR2_PROJ_PHD_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_d.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_d: proto_br2_proj_phase_d
proto_br2_proj_phase_d: $(BR2_PROJ_PHD_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHD_SRC) $(LDFLAGS)

BR2_PROJ_PHG_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_g.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_g: proto_br2_proj_phase_g
proto_br2_proj_phase_g: $(BR2_PROJ_PHG_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHG_SRC) $(LDFLAGS)

BR2_PROJ_PHI_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_i.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_i: proto_br2_proj_phase_i
proto_br2_proj_phase_i: $(BR2_PROJ_PHI_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHI_SRC) $(LDFLAGS)

BR2_PROJ_PHO_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_o.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_o: proto_br2_proj_phase_o
proto_br2_proj_phase_o: $(BR2_PROJ_PHO_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHO_SRC) $(LDFLAGS)

BR2_PROJ_PHP_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_p.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_p: proto_br2_proj_phase_p
proto_br2_proj_phase_p: $(BR2_PROJ_PHP_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHP_SRC) $(LDFLAGS)

BR2_PROJ_PHQ_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_q.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_q: proto_br2_proj_phase_q
proto_br2_proj_phase_q: $(BR2_PROJ_PHQ_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHQ_SRC) $(LDFLAGS)

BR2_PROJ_PHR_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_r.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_r: proto_br2_proj_phase_r
proto_br2_proj_phase_r: $(BR2_PROJ_PHR_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHR_SRC) $(LDFLAGS)

BR2_PROJ_PHS_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_s.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_s: proto_br2_proj_phase_s
proto_br2_proj_phase_s: $(BR2_PROJ_PHS_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHS_SRC) $(LDFLAGS)

BR2_PROJ_PHT_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_t.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_t: proto_br2_proj_phase_t
proto_br2_proj_phase_t: $(BR2_PROJ_PHT_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHT_SRC) $(LDFLAGS)

BR2_PROJ_PHU_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_u.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_u: proto_br2_proj_phase_u
proto_br2_proj_phase_u: $(BR2_PROJ_PHU_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHU_SRC) $(LDFLAGS)

BR2_PROJ_PHV_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_v.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_v: proto_br2_proj_phase_v
proto_br2_proj_phase_v: $(BR2_PROJ_PHV_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHV_SRC) $(LDFLAGS)

BR2_PROJ_PHW_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_w.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_w: proto_br2_proj_phase_w
proto_br2_proj_phase_w: $(BR2_PROJ_PHW_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHW_SRC) $(LDFLAGS)

BR2_PROJ_PHX_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_x.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_x: proto_br2_proj_phase_x
proto_br2_proj_phase_x: $(BR2_PROJ_PHX_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHX_SRC) $(LDFLAGS)

BR2_PROJ_PHY_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_y.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_y: proto_br2_proj_phase_y
proto_br2_proj_phase_y: $(BR2_PROJ_PHY_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHY_SRC) $(LDFLAGS)

BR2_PROJ_PHZ_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_z.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_z: proto_br2_proj_phase_z
proto_br2_proj_phase_z: $(BR2_PROJ_PHZ_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHZ_SRC) $(LDFLAGS)

BR2_PROJ_PHAB_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_ab.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c
br2_proj_phase_ab: proto_br2_proj_phase_ab
proto_br2_proj_phase_ab: $(BR2_PROJ_PHAB_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHAB_SRC) $(LDFLAGS)

BR2_PROJ_PHAD_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_ad.c) \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c \
                 mesh/mesh_import_rigid_display.c
br2_proj_phase_ad: proto_br2_proj_phase_ad
proto_br2_proj_phase_ad: $(BR2_PROJ_PHAD_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHAD_SRC) $(LDFLAGS)

# Phase AE: ATTACH-hop1 reference geometry (no FEM/DEM/BR2)
BR2_PROJ_PHAE_SRC = $(CORE) bond/bond_create.c bond/bond_force.c \
                 driver/driver_br2_projection_phase_ae.c
br2_proj_phase_ae: proto_br2_proj_phase_ae
proto_br2_proj_phase_ae: $(BR2_PROJ_PHAE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHAE_SRC) $(LDFLAGS)

# Phase AA1: single-bond kinematic unit (no FEM/DEM/BR2)
BR2_PROJ_PAA1_SRC = $(CORE) bond/bond_create.c bond/bond_force.c \
                 driver/driver_br2_projection_phase_aa1.c
br2_proj_phase_aa1: proto_br2_proj_phase_aa1
proto_br2_proj_phase_aa1: $(BR2_PROJ_PAA1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PAA1_SRC) $(LDFLAGS)

BR2_PROJ_PHB_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_b.c)
br2_proj_phase_b: proto_br2_proj_phase_b
proto_br2_proj_phase_b: $(BR2_PROJ_PHB_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHB_SRC) $(LDFLAGS)

BR2_PROJ_PHC_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_c.c) \
                 packing/packing_uniform_random.c packing/packing_rsa.c
br2_proj_phase_c: proto_br2_proj_phase_c
proto_br2_proj_phase_c: $(BR2_PROJ_PHC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHC_SRC) $(LDFLAGS)

BR2_PROJ_PHCRA_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_c_ra.c) \
                 packing/packing_uniform_random.c packing/packing_rsa.c
br2_proj_phase_c_ra: proto_br2_proj_phase_c_ra
proto_br2_proj_phase_c_ra: $(BR2_PROJ_PHCRA_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHCRA_SRC) $(LDFLAGS)

BR2_PROJ_PHCD_SRC = $(BR2_PROJ_BASE_A_SRC:driver/driver_br2_projection_baseline_a.c=driver/driver_br2_projection_phase_c_density.c) \
                 packing/packing_uniform_random.c packing/packing_rsa.c
br2_proj_phase_c_density: proto_br2_proj_phase_c_density
proto_br2_proj_phase_c_density: $(BR2_PROJ_PHCD_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PROJ_PHCD_SRC) $(LDFLAGS)

BR2_PP_GAP_SRC = $(CORE) $(GEOM) $(SPH) \
                 bond/bond_search_neighbor.c bond/candidate_list.c bond/interaction_build_bonds.c \
                 packing/packing_uniform_random.c packing/packing_rsa.c \
                 mesh/mesh_import_gmsh.c \
                 driver/driver_br2_pp_neighbor_gap_diag.c
br2_pp_gap_diag: proto_br2_pp_gap_diag
proto_br2_pp_gap_diag: $(BR2_PP_GAP_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_PP_GAP_SRC) $(LDFLAGS)

ADR027_CAPN_SRC = $(CORE) \
                 bond/bond_search_neighbor.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/interaction_build_contacts.c \
                 bond/neighbor_search_geom.c bond/pp_contact_table.c \
                 interaction/pp_state_policy.c \
                 driver/driver_adr027_cap_nprime_contract_smoke.c
adr027_cap_nprime_smoke: proto_adr027_cap_nprime_smoke
proto_adr027_cap_nprime_smoke: $(ADR027_CAPN_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR027_CAPN_SRC) $(LDFLAGS)

ADR027_CAPN_CAP_SRC = $(CORE) \
                 bond/bond_search_neighbor.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/interaction_build_contacts.c \
                 bond/neighbor_search_geom.c bond/pp_contact_table.c \
                 bond/bond_create.c \
                 interaction/pp_state_policy.c \
                 driver/driver_adr027_cap_nprime_builder_capability.c
adr027_cap_nprime_builder: proto_adr027_cap_nprime_builder
proto_adr027_cap_nprime_builder: $(ADR027_CAPN_CAP_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR027_CAPN_CAP_SRC) $(LDFLAGS)

ADR027_IC_SRC = $(CORE) \
                 bond/bond_search_neighbor.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/interaction_build_contacts.c \
                 bond/neighbor_search_geom.c bond/pp_contact_table.c \
                 bond/bond_create.c bond/bond_force.c bond/bond_result_emit.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                 interaction/pp_state_policy.c \
                 driver/driver_adr027_interaction_consumption.c
adr027_interaction_consumption: proto_adr027_interaction_consumption
proto_adr027_interaction_consumption: $(ADR027_IC_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR027_IC_SRC) $(LDFLAGS)

ADR027_STATE_SRC = $(CORE) \
                 bond/bond_search_neighbor.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/interaction_build_contacts.c \
                 bond/neighbor_search_geom.c bond/pp_contact_table.c \
                 bond/bond_create.c bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 bond/bond_result_emit.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
                 interaction/pp_state_policy.c \
                 driver/driver_adr027_pp_state_break_contact.c
adr027_pp_state: proto_adr027_pp_state
proto_adr027_pp_state: $(ADR027_STATE_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR027_STATE_SRC) $(LDFLAGS)

ADR027_PI_SMOKE_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 bond/interaction_build_contacts.c bond/neighbor_search_geom.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 driver/driver_adr027_product_integration_smoke.c
adr027_product_integration_smoke: proto_adr027_product_integration_smoke
proto_adr027_product_integration_smoke: $(ADR027_PI_SMOKE_SRC)
	$(CC) $(CFLAGS) -o $@ $(ADR027_PI_SMOKE_SRC) $(LDFLAGS)

# D3 ADR025 pure DEM control (Stage 8 S5 �?0%)
br2_dem: proto_br2_dem
proto_br2_dem: $(BR2_DEM_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_DEM_SRC) $(LDFLAGS)

# Verification evidence: DEM subdomain plate reaction (post strip_f + br2_dem)
s5_dem_r: proto_s5_dem_r
proto_s5_dem_r: $(S5_DEM_R_SRC)
	$(CC) $(CFLAGS) -o $@ $(S5_DEM_R_SRC) $(LDFLAGS)

# ADR025 R1 local vs full DEM efficiency
r1: proto_r1_eff
proto_r1_eff: $(R1_EFF_SRC)
	$(CC) $(CFLAGS) -o $@ $(R1_EFF_SRC) $(LDFLAGS)

# Ch5 fracture observation (reads BR2_Strip_F + BR2_DEM)
ch5: proto_ch5_obs
proto_ch5_obs: $(CH5_OBS_SRC)
	$(CC) $(CFLAGS) -o $@ $(CH5_OBS_SRC) $(LDFLAGS)

# C0 symbiotic elastic cantilever
c0: proto_c0_cantilever
proto_c0_cantilever: $(C0_CANT_SRC)
	$(CC) $(CFLAGS) -o $@ $(C0_CANT_SRC) $(LDFLAGS)

# C1 field continuity + softening source
c1: proto_c1_field
proto_c1_field: $(C1_CANT_SRC)
	$(CC) $(CFLAGS) -o $@ $(C1_CANT_SRC) $(LDFLAGS)

# C0 calibration campaign
calib_c0: proto_calib_c0
proto_calib_c0: $(CALIB_C0_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_C0_SRC) $(LDFLAGS)

# V2 Equivalent Bridge Calibration
equiv_bridge: proto_equiv_bridge
ebc: proto_equiv_bridge
proto_equiv_bridge: $(EBC_SRC)
	$(CC) $(CFLAGS) -o $@ $(EBC_SRC) $(LDFLAGS)

btd: proto_btd
bridge_topo: proto_btd
proto_btd: $(BTD_SRC)
	$(CC) $(CFLAGS) -o $@ $(BTD_SRC) $(LDFLAGS)

btd_b: proto_btd_b
bridge_shear: proto_btd_b
proto_btd_b: $(BTD_B_SRC)
	$(CC) $(CFLAGS) -o $@ $(BTD_B_SRC) $(LDFLAGS)

btd_bo: proto_btd_bo
bridge_only: proto_btd_bo
proto_btd_bo: $(BTD_BO_SRC)
	$(CC) $(CFLAGS) -o $@ $(BTD_BO_SRC) $(LDFLAGS)

# C2 DEM fracture zone cantilever (Prototype v1 freeze)
c2: proto_c2_cantilever
proto_c2_cantilever: $(C2_CANT_SRC)
	$(CC) $(CFLAGS) -o $@ $(C2_CANT_SRC) $(LDFLAGS)

# LEGACY historical SC+BC fracture; do not use for new geometry work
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

br2_f_vtk_pat: proto_br2_f_vtk_pat
proto_br2_f_vtk_pat: $(BR2_F_VTK_PAT_SRC)
	$(CC) $(CFLAGS) -DBR2_F_NO_MAIN -DENABLE_BOUNDARY_COMPLETION=1 -o $@ $(BR2_F_VTK_PAT_SRC) $(LDFLAGS)

br2_rsa_pack: proto_br2_rsa_pack
proto_br2_rsa_pack: $(BR2_RSA_PACK_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_RSA_PACK_SRC) $(LDFLAGS)

br2_dense: proto_br2_dense
proto_br2_dense: $(BR2_DENSE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_DENSE_SRC) $(LDFLAGS)

br2_g0: proto_br2_g0
proto_br2_g0: $(BR2_G0_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_G0_SRC) $(LDFLAGS)

br2_g0_a1: proto_br2_g0_a1
proto_br2_g0_a1: $(BR2_G0_A1_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_G0_A1_SRC) $(LDFLAGS)

br2_l1_pack: proto_br2_l1_pack
proto_br2_l1_pack: $(BR2_L1_PACK_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_L1_PACK_SRC) $(LDFLAGS)

# Irazu 3D Brazilian packing probe (D=51mm,t=26mm). Dual material tracks.
# Density judged in VTK; does not overwrite BR15 / G0 baselines.
BR2_IRAZU_PACK_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_box_dense.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_pack.c
.PHONY: br2_irazu_pack br2_irazu_pack_granite
br2_irazu_pack: proto_br2_irazu_pack
proto_br2_irazu_pack: $(BR2_IRAZU_PACK_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_PACK_SRC) $(LDFLAGS)
br2_irazu_pack_granite: proto_br2_irazu_pack_granite
proto_br2_irazu_pack_granite: $(BR2_IRAZU_PACK_SRC)
	$(CC) $(CFLAGS) -DBR2_MAT_GRANITE -o $@ $(BR2_IRAZU_PACK_SRC) $(LDFLAGS)

# Gravity-settle packing probe (generation only; compare VTK to box jam).
BR2_IRAZU_GSETTLE_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_pack_gsettle.c
.PHONY: br2_irazu_pack_gsettle
br2_irazu_pack_gsettle: proto_br2_irazu_pack_gsettle
proto_br2_irazu_pack_gsettle: $(BR2_IRAZU_GSETTLE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_GSETTLE_SRC) $(LDFLAGS)

# BR2 D3 DEM-strip gravity settle (pack only; isolated from Irazu full-disk)
BR2_D3_STRIP_GSETTLE_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_strip_gsettle.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_d3_strip_gsettle.c
.PHONY: br2_d3_strip_gsettle
br2_d3_strip_gsettle: proto_br2_d3_strip_gsettle
proto_br2_d3_strip_gsettle: $(BR2_D3_STRIP_GSETTLE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_D3_STRIP_GSETTLE_SRC) $(LDFLAGS)

# BR2 D3 Irazu strip: pack + CONTACT FF + L/P constitutive smoke (no load)
BR2_D3_STRIP_BOND_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_strip_gsettle.c \
                 bond/bond_search_interface.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_force_parallel.c \
                 bond/bond_pb_calibrate.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_d3_strip_bond_l0.c
.PHONY: br2_d3_strip_bond
br2_d3_strip_bond: proto_br2_d3_strip_bond
proto_br2_d3_strip_bond: $(BR2_D3_STRIP_BOND_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_D3_STRIP_BOND_SRC) $(LDFLAGS)

# BR2 D3 Irazu strip Brazilian fracture (L/P via BR2_BOND_TRACK)
BR2_D3_STRIP_FRAC_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_strip_gsettle.c \
                 bond/bond_search_interface.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_d3_strip_fracture.c
.PHONY: br2_d3_strip_frac
br2_d3_strip_frac: proto_br2_d3_strip_frac
proto_br2_d3_strip_frac: $(BR2_D3_STRIP_FRAC_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_D3_STRIP_FRAC_SRC) $(LDFLAGS)

# Irazu51 pure DEM Brazilian (B0 / S5 baseline; L-aligned params)
BR2_IRAZU_PUREDEM_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_puredem.c
.PHONY: br2_irazu_puredem
br2_irazu_puredem: proto_br2_irazu_puredem
proto_br2_irazu_puredem: $(BR2_IRAZU_PUREDEM_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_PUREDEM_SRC) $(LDFLAGS)

# Irazu Strategy A: strip FREE + far Proxy + InterfaceBond/Mapping (A2 smoke)
BR2_IRAZU_A2_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_break.c bond/bond_break_parallel.c \
                 bond/bond_break_mc.c interaction/pp_state_policy.c bond/pp_contact_table.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a2_strip.c
.PHONY: br2_irazu_a2
br2_irazu_a2: proto_br2_irazu_a2
proto_br2_irazu_a2: $(BR2_IRAZU_A2_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A2_SRC) $(LDFLAGS)

# A3 dual constitutive smoke: SPRING_CENTER + PARALLEL_MIN (same Irazu strip)
BR2_IRAZU_A3_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c bond/candidate_list.c \
                 bond/interaction_build_bonds.c bond/bond_create.c \
                 bond/bond_force.c bond/bond_force_parallel.c \
                 bond/bond_pb_calibrate.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 interaction/pp_state_policy.c bond/pp_contact_table.c \
                 coupling/force_mapping_proxy_to_tet.c \
                 mesh/mesh_import_gmsh.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a3_dual.c
.PHONY: br2_irazu_a3
br2_irazu_a3: proto_br2_irazu_a3
proto_br2_irazu_a3: $(BR2_IRAZU_A3_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A3_SRC) $(LDFLAGS)

# A4 QS smoke: Vslow/Vmid/Vfast + KE/IE on Irazu Strategy A
BR2_IRAZU_A4_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a4_qs.c
.PHONY: br2_irazu_a4
br2_irazu_a4: proto_br2_irazu_a4
proto_br2_irazu_a4: $(BR2_IRAZU_A4_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A4_SRC) $(LDFLAGS)

# A5 Hondros midplane field smoke (Irazu Strategy A)
BR2_IRAZU_A5_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a5_hondros.c
.PHONY: br2_irazu_a5
br2_irazu_a5: proto_br2_irazu_a5
proto_br2_irazu_a5: $(BR2_IRAZU_A5_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A5_SRC) $(LDFLAGS)

# A6 fracture smoke: FF breakable + PF immortal, first_break center→ends
BR2_IRAZU_A6_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a6_fracture.c
.PHONY: br2_irazu_a6
br2_irazu_a6: proto_br2_irazu_a6
proto_br2_irazu_a6: $(BR2_IRAZU_A6_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A6_SRC) $(LDFLAGS)

# A7 crack through-going display (no post-peak hard gate; see A8)
BR2_IRAZU_A7_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a7_postpeak.c
.PHONY: br2_irazu_a7
br2_irazu_a7: proto_br2_irazu_a7
proto_br2_irazu_a7: $(BR2_IRAZU_A7_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A7_SRC) $(LDFLAGS)

# A8 post-peak: far-field FEM damage softening (CZM surrogate) + soft drop
BR2_IRAZU_A8_SRC = $(CORE) $(GEOM) $(SPH) $(BOND) $(FEM) $(DEM) $(CPL) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_cyl_gsettle.c \
                 sphere/sphere_proxy_layer.c \
                 bond/bond_search_interface.c \
                 bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
                 mesh/mesh_import_gmsh.c contact/contact_plate.c contact/plate_motion.c \
                 result/interaction_result.c assembly/interaction_assembly.c \
                 vtk/vtk_write.c vtk/vtk_write_detail.c \
                 driver/driver_br2_irazu_a8_fem_damage.c
.PHONY: br2_irazu_a8
br2_irazu_a8: proto_br2_irazu_a8
proto_br2_irazu_a8: $(BR2_IRAZU_A8_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_IRAZU_A8_SRC) $(LDFLAGS)

br2_l1_diag: proto_br2_l1_diag
proto_br2_l1_diag: $(BR2_L1_DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_L1_DIAG_SRC) $(LDFLAGS)

# L2 first cut: contact bonding + isotropy census (no BR2 load).
BR2_L2_BOND_SRC = $(CORE) $(GEOM) $(SPH) \
                 geometry/geometry_extractor.c geometry/geometry_mask.c \
                 sphere/sphere_pack_clip.c sphere/sphere_pack_random_dense.c \
                 mesh/mesh_import_gmsh.c \
                 bond/bond_create.c \
                 driver/driver_br2_l2_bond.c
br2_l2_bond: proto_br2_l2_bond
proto_br2_l2_bond: $(BR2_L2_BOND_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_L2_BOND_SRC) $(LDFLAGS)

# L2 I-1 region split: read-only on frozen bond_list + L1 sphere_list.
BR2_L2_ANGLE_SRC = driver/driver_br2_l2_angle_diag.c
br2_l2_angle_diag: proto_br2_l2_angle_diag
proto_br2_l2_angle_diag: $(BR2_L2_ANGLE_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_L2_ANGLE_SRC) $(LDFLAGS)

# Legacy static gap map (driver_br2_l3map.c). Not the L3PFB virtual-map knife.
BR2_L3MAP_SRC = driver/driver_br2_l3map.c
br2_l3map_static: proto_br2_l3map_static
proto_br2_l3map_static: $(BR2_L3MAP_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_L3MAP_SRC) $(LDFLAGS)

br2_g0_ab: proto_br2_g0_ab
proto_br2_g0_ab: $(BR2_G0_AB_SRC)
	$(CC) $(CFLAGS) -o $@ $(BR2_G0_AB_SRC) $(LDFLAGS)

br2_g0_f: proto_br2_g0_f
proto_br2_g0_f: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# BPM N0 first physics gates: L1 pack + L2 FF contact + PF interface.
# Does NOT overwrite Result/BR2_G0_* or Result/BR2_L1_PACK / BR2_L2_BOND.
br2_bpm_n0: proto_br2_bpm_n0
proto_br2_bpm_n0: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_N0 -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3A: same frozen N0 pack/bonds; only load boundary y=±Rd + α=20° arc.
# Does NOT overwrite Result/BR2_BPM_N0.
br2_bpm_l3a: proto_br2_bpm_l3a
proto_br2_bpm_l3a: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3A -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3ARC: frozen N0 pack/bonds; circular indentor r=Rd, alpha=20. Not a flat plate.
# Does NOT overwrite N0 / L3A / L3MAP.
br2_bpm_l3arc: proto_br2_bpm_l3arc
proto_br2_bpm_l3arc: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3ARC -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3ARC_D: same arc r=Rd; DEM-only (no FEM plate force); |x|<=BAND_HALF.
# Does NOT overwrite N0 / L3A / L3ARC / L3MAP.
br2_bpm_l3arc_d: proto_br2_bpm_l3arc_d
proto_br2_bpm_l3arc_d: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3ARC_D -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3FT: frozen L3ARC_D load path; only FF Ft 50 -> 5e3. kn/ks/plate/pack frozen.
# Does NOT overwrite N0 / L3A / L3ARC / L3ARC_D / L3MAP.
br2_bpm_l3ft: proto_br2_bpm_l3ft
proto_br2_bpm_l3ft: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3FT -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3FTS: Ft scan; skip_vtk default. Optional argv "vtk" -> ft_<Ft>_vtk, does not overwrite scan dirs.
br2_bpm_l3fts: proto_br2_bpm_l3fts
proto_br2_bpm_l3fts: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3FTS -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3SYM: diagnostic polar |y|>0.9Rd y-mirror. Ft=500, L3ARC_D path. Does not overwrite L3FTS/N0.
br2_bpm_l3sym: proto_br2_bpm_l3sym
proto_br2_bpm_l3sym: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3SYM -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PP: after-break PP contact kn=E*SPACING. Ft=500 / arc frozen. Diagnostic only.
br2_bpm_l3pp: proto_br2_bpm_l3pp
proto_br2_bpm_l3pp: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PP -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PPD: L3PP physics frozen; PP contact ledger 16250-18650. Does not overwrite L3PP.
br2_bpm_l3ppd: proto_br2_bpm_l3ppd
proto_br2_bpm_l3ppd: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PPD -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PPE: PF active still gets PP overlap; FF skip unchanged. Does not overwrite L3PP/L3PPD.
br2_bpm_l3ppe: proto_br2_bpm_l3ppe
proto_br2_bpm_l3ppe: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PPE -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PPM: PF extra PP only if overlap_rel>gap_tol(0.01). Does not overwrite L3PP.
br2_bpm_l3ppm: proto_br2_bpm_l3ppm
proto_br2_bpm_l3ppm: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PPM -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PFE: L3PP physics frozen; PF energy ledger. Does not overwrite L3PP/L3PPD/L3PPE/L3PPM.
br2_bpm_l3pfe: proto_br2_bpm_l3pfe
proto_br2_bpm_l3pfe: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFE -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PFD: L3PP frozen; PF debond trigger count-only. Does not overwrite L3PFE.
br2_bpm_l3pfd: proto_br2_bpm_l3pfd
proto_br2_bpm_l3pfd: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFD -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PFB: PF |stretch|>0.005 or FF-iso. Ft/kn/dt/arc/PP frozen. Does not overwrite L3PFD.
br2_bpm_l3pfb: proto_br2_bpm_l3pfb
proto_br2_bpm_l3pfb: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PFB_VTK: same physics as L3PFB, VTK on. Does not overwrite L3PFB.
br2_bpm_l3pfb_vtk: proto_br2_bpm_l3pfb_vtk
proto_br2_bpm_l3pfb_vtk: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3PFB_VTK -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3CSD: L3PFB frozen; top/bot contact symmetry ledger 0-3000. Does not overwrite L3PFB.
br2_bpm_l3csd: proto_br2_bpm_l3csd
proto_br2_bpm_l3csd: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3CSD -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3CSE: L3PFB frozen; seat ARC Cy0 to polar DEM envelope. Does not overwrite L3PFB/L3CSD.
br2_bpm_l3cse: proto_br2_bpm_l3cse
proto_br2_bpm_l3cse: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3CSE -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PSM: L3PFB frozen; polar |y|>=0.8Rd top-master mirror before bonds. No Cy0.
br2_bpm_l3psm: proto_br2_bpm_l3psm
proto_br2_bpm_l3psm: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3PSM -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3KST: L3PFB frozen; kinematics + interior strip census. Does not overwrite L3PFB.
br2_bpm_l3kst: proto_br2_bpm_l3kst
proto_br2_bpm_l3kst: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3KST -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PCF: L3PFB frozen; per-contact polar Fn ledger 1000-1400. Does not overwrite L3PFB.
br2_bpm_l3pcf: proto_br2_bpm_l3pcf
proto_br2_bpm_l3pcf: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3PCF -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3PCG: L3PFB frozen; polar x-mirror envelope/pen. Does not overwrite L3PFB/L3PCF.
br2_bpm_l3pcg: proto_br2_bpm_l3pcg
proto_br2_bpm_l3pcg: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3PCG -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3MAP: L3PFB frozen; virtual arc-to-DEM map diagnosis. Does not overwrite L3PFB/L3PCG.
br2_bpm_l3map: proto_br2_bpm_l3map
proto_br2_bpm_l3map: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3MAP -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3XBH: xbin+Hertz hull-gated mapping in plate_contact_apply_to_dem. New dir.
br2_bpm_l3xbh: proto_br2_bpm_l3xbh
proto_br2_bpm_l3xbh: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBH -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3XBC: L3XBH + missing-bin limited compensation. New dir.
br2_bpm_l3xbc: proto_br2_bpm_l3xbc
proto_br2_bpm_l3xbc: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L3XBC pure-DEM����: same pack/FF/kn/Ft/plate; FEM/proxy/PF mech OFF.
# Default: Rbase + seed=20260819; OUT=Result/BR2_BPM_L3XBC_PUREDEM_Rbase_s<seed>
br2_bpm_l3xbc_puredem: proto_br2_bpm_l3xbc_puredem
proto_br2_bpm_l3xbc_puredem: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# PUREDEM seed repeats (params frozen; only BPM_PACK_SEED + OUT change).
br2_bpm_l3xbc_puredem_s20260820: proto_br2_bpm_l3xbc_puredem_s20260820
proto_br2_bpm_l3xbc_puredem_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_s20260821: proto_br2_bpm_l3xbc_puredem_s20260821
proto_br2_bpm_l3xbc_puredem_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_s20260822: proto_br2_bpm_l3xbc_puredem_s20260822
proto_br2_bpm_l3xbc_puredem_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_s20260823: proto_br2_bpm_l3xbc_puredem_s20260823
proto_br2_bpm_l3xbc_puredem_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# PUREDEM resolution tiers (BAND/kn/Ft/Builder frozen; only R range + MAX_INSERT).
br2_bpm_l3xbc_puredem_rcoarse: proto_br2_bpm_l3xbc_puredem_rcoarse
proto_br2_bpm_l3xbc_puredem_rcoarse: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_RTAG=Rcoarse -DBPM_R_MIN=0.0020 -DBPM_R_MAX=0.0030 -DBPM_MAX_INSERT=330 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine: proto_br2_bpm_l3xbc_puredem_rfine
proto_br2_bpm_l3xbc_puredem_rfine: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_RTAG=Rfine -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# D3 iface n_layer=1 opt-in: soft void bias + TOPO_ONLY (step0, no loading).
# OUT=Result/BR2_BPM_L3XBC_PUREDEM_<tag>_iface1_s20260819u �� keeps baseline dirs intact.
br2_bpm_l3xbc_puredem_rcoarse_iface1_topo: proto_br2_bpm_l3xbc_puredem_rcoarse_iface1_topo
proto_br2_bpm_l3xbc_puredem_rcoarse_iface1_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_PUREDEM_IFACE_NLAYERS=1 -DBR2_PUREDEM_RTAG=Rcoarse_iface1 -DBPM_R_MIN=0.0020 -DBPM_R_MAX=0.0030 -DBPM_MAX_INSERT=330 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rbase_iface1_topo: proto_br2_bpm_l3xbc_puredem_rbase_iface1_topo
proto_br2_bpm_l3xbc_puredem_rbase_iface1_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_PUREDEM_IFACE_NLAYERS=1 -DBR2_PUREDEM_RTAG=Rbase_iface1 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_iface1_topo: proto_br2_bpm_l3xbc_puredem_rfine_iface1_topo
proto_br2_bpm_l3xbc_puredem_rfine_iface1_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_PUREDEM_IFACE_NLAYERS=1 -DBR2_PUREDEM_RTAG=Rfine_iface1 -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Jam-stage topology audit (no iface bias): step0 TOPO_ONLY + jam CSV.
br2_bpm_l3xbc_puredem_rbase_jamaudit: proto_br2_bpm_l3xbc_puredem_rbase_jamaudit
proto_br2_bpm_l3xbc_puredem_rbase_jamaudit: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBR2_PUREDEM_RTAG=Rbase_jamaudit -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_jamaudit: proto_br2_bpm_l3xbc_puredem_rfine_jamaudit
proto_br2_bpm_l3xbc_puredem_rfine_jamaudit: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBR2_PUREDEM_RTAG=Rfine_jamaudit -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# A/B iface-seed experiment (JAM_AUDIT snaps); B only sets IFACE_SEED=1.
br2_bpm_l3xbc_puredem_rbase_ifaceseed: proto_br2_bpm_l3xbc_puredem_rbase_ifaceseed
proto_br2_bpm_l3xbc_puredem_rbase_ifaceseed: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBR2_PUREDEM_IFACE_SEED=1 -DBR2_PUREDEM_RTAG=Rbase_ifaceseed -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_ifaceseed: proto_br2_bpm_l3xbc_puredem_rfine_ifaceseed
proto_br2_bpm_l3xbc_puredem_rfine_ifaceseed: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBR2_PUREDEM_IFACE_SEED=1 -DBR2_PUREDEM_RTAG=Rfine_ifaceseed -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# s_start mechanism matrix (JAM_AUDIT + snaps); relax unchanged.
br2_bpm_l3xbc_puredem_rbase_s085: proto_br2_bpm_l3xbc_puredem_rbase_s085
proto_br2_bpm_l3xbc_puredem_rbase_s085: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.85 -DBR2_PUREDEM_RTAG=Rbase_s085 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rbase_s090: proto_br2_bpm_l3xbc_puredem_rbase_s090
proto_br2_bpm_l3xbc_puredem_rbase_s090: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.90 -DBR2_PUREDEM_RTAG=Rbase_s090 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rbase_s095: proto_br2_bpm_l3xbc_puredem_rbase_s095
proto_br2_bpm_l3xbc_puredem_rbase_s095: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.95 -DBR2_PUREDEM_RTAG=Rbase_s095 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_s085: proto_br2_bpm_l3xbc_puredem_rfine_s085
proto_br2_bpm_l3xbc_puredem_rfine_s085: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.85 -DBR2_PUREDEM_RTAG=Rfine_s085 -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_s090: proto_br2_bpm_l3xbc_puredem_rfine_s090
proto_br2_bpm_l3xbc_puredem_rfine_s090: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.90 -DBR2_PUREDEM_RTAG=Rfine_s090 -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_rfine_s095: proto_br2_bpm_l3xbc_puredem_rfine_s095
proto_br2_bpm_l3xbc_puredem_rfine_s095: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT -DBPM_S_START=0.95 -DBR2_PUREDEM_RTAG=Rfine_s095 -DBPM_R_MIN=0.0012 -DBPM_R_MAX=0.0018 -DBPM_MAX_INSERT=920 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# PB-Min matched A/B (same pack/topology/Plate; Bond law only). Full loading.
br2_bpm_l3xbc_puredem_rbase_pbmin: proto_br2_bpm_l3xbc_puredem_rbase_pbmin
proto_br2_bpm_l3xbc_puredem_rbase_pbmin: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_PBMIN -DBR2_PUREDEM_RTAG=Rbase_pbmin -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Corridor width screening (eta_B=BAND_HALF/Rd): force-flow de-peak, not crack-centering.
# Requires band_reclass (MOTION_FREE by |x|<=BAND_HALF). Baseline eta_B=0.25 tagged OUT.
# MAX_INSERT scales ~ eta_B; kn/Ft/CS/Builder frozen.
br2_bpm_l3xbc_puredem_band025: proto_br2_bpm_l3xbc_puredem_band025
proto_br2_bpm_l3xbc_puredem_band025: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035: proto_br2_bpm_l3xbc_puredem_band035
proto_br2_bpm_l3xbc_puredem_band035: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# eta_B=0.35 multi-seed mechanism check (same width/kn/Ft/Builder; only seed).
br2_bpm_l3xbc_puredem_band035_s20260820: proto_br2_bpm_l3xbc_puredem_band035_s20260820
proto_br2_bpm_l3xbc_puredem_band035_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_s20260821: proto_br2_bpm_l3xbc_puredem_band035_s20260821
proto_br2_bpm_l3xbc_puredem_band035_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_s20260822: proto_br2_bpm_l3xbc_puredem_band035_s20260822
proto_br2_bpm_l3xbc_puredem_band035_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_s20260823: proto_br2_bpm_l3xbc_puredem_band035_s20260823
proto_br2_bpm_l3xbc_puredem_band035_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Arc-map M0 vs M1 FIELD_AUDIT (band035; packing/kn/Ft/Builder frozen; immortal).
# M0 = legacy empty-bin hard remap; M1 = local multi-sphere weighted (+ theta/g max).
BAND035_FIELD_CFLAGS = -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725

br2_bpm_l3xbc_puredem_band035_m0_field: proto_br2_bpm_l3xbc_puredem_band035_m0_field
proto_br2_bpm_l3xbc_puredem_band035_m0_field: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m1_field: proto_br2_bpm_l3xbc_puredem_band035_m1_field
proto_br2_bpm_l3xbc_puredem_band035_m1_field: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m0_field_s20260820: proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260820
proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_field_s20260821: proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260821
proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_field_s20260822: proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260822
proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_field_s20260823: proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260823
proto_br2_bpm_l3xbc_puredem_band035_m0_field_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m1_field_s20260820: proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260820
proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_field_s20260821: proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260821
proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_field_s20260822: proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260822
proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_field_s20260823: proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260823
proto_br2_bpm_l3xbc_puredem_band035_m1_field_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_FIELD_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Arc-map M0 vs M1 fracture (band035; CS kn/Ft=500; no FIELD_AUDIT; packing frozen).
# Same early-stop as PUREDEM A/B: first_break_pre+25. OUT tag=*_m0_brk / *_m1_brk.
BAND035_BRK_CFLAGS = -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725

br2_bpm_l3xbc_puredem_band035_m0_brk: proto_br2_bpm_l3xbc_puredem_band035_m0_brk
proto_br2_bpm_l3xbc_puredem_band035_m0_brk: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m1_brk: proto_br2_bpm_l3xbc_puredem_band035_m1_brk
proto_br2_bpm_l3xbc_puredem_band035_m1_brk: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m0_brk_s20260820: proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260820
proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_brk_s20260821: proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260821
proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_brk_s20260822: proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260822
proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m0_brk_s20260823: proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260823
proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_m1_brk_s20260820: proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260820
proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_brk_s20260821: proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260821
proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_brk_s20260822: proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260822
proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)
br2_bpm_l3xbc_puredem_band035_m1_brk_s20260823: proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260823
proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Extra seeds 20260824�C20260843 (M0/M1 fracture expand; packing/map frozen).
BAND035_BRK_EXTRA_SEEDS := 20260824 20260825 20260826 20260827 20260828 20260829 20260830 20260831 20260832 20260833 20260834 20260835 20260836 20260837 20260838 20260839 20260840 20260841 20260842 20260843
BAND035_BRK_M0_EXTRA := $(foreach s,$(BAND035_BRK_EXTRA_SEEDS),proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s$(s))
BAND035_BRK_M1_EXTRA := $(foreach s,$(BAND035_BRK_EXTRA_SEEDS),proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s$(s))
band035_brk_extra: $(BAND035_BRK_M0_EXTRA) $(BAND035_BRK_M1_EXTRA)

define BAND035_M0_BRK_SEED_RULE
proto_br2_bpm_l3xbc_puredem_band035_m0_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(BAND035_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_band035_m0_brk -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
define BAND035_M1_BRK_SEED_RULE
proto_br2_bpm_l3xbc_puredem_band035_m1_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(BAND035_BRK_CFLAGS) -DBR2_BPM_L3XBC_MAP_M1 -DBR2_PUREDEM_RTAG=Rbase_band035_m1_brk -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(BAND035_BRK_EXTRA_SEEDS),$(eval $(call BAND035_M0_BRK_SEED_RULE,$(s))))
$(foreach s,$(BAND035_BRK_EXTRA_SEEDS),$(eval $(call BAND035_M1_BRK_SEED_RULE,$(s))))

# Full-disk DEM control vs corridor M1 (same Plate arc / M1 map / kn/Ft/CS).
# Only DEM FREE domain = entire disk; plate_x_half locked at 0.0175.
FULLDISK_BRK_CFLAGS = -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FULLDISK -DBR2_BPM_L3XBC_MAP_M1 -DPUREDEM_PLATE_X_HALF=0.0175 -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=2200
FULLDISK_BRK_SEEDS := 20260819 20260820 20260821 20260822 20260823
FULLDISK_BRK_BINS := $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_brk_s$(s))
band035_fulldisk_brk: $(FULLDISK_BRK_BINS)

define FULLDISK_M1_BRK_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_BRK_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_brk -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_M1_BRK_SEED_RULE,$(s))))

# G1 vs G0 packing-only audit (TOPO_ONLY, no Brazilian / no FIELD).
# Same Full-disk Rbase geometry / plate / seeds; compare pack_nearwall_audit.csv.
FULLDISK_PACK_AUDIT_CFLAGS = $(FULLDISK_BRK_CFLAGS) -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_PACK_AUDIT
.PHONY: fulldisk_g0_pack_audit fulldisk_g1_pack_audit
fulldisk_g0_pack_audit: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_g0_pack_s$(s))
fulldisk_g1_pack_audit: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_g1_pack_s$(s))
define FULLDISK_G0_PACK_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_g0_pack_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_PACK_AUDIT_CFLAGS) \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_g0_pack \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
define FULLDISK_G1_PACK_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_g1_pack_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_PACK_AUDIT_CFLAGS) -DBR2_PACK_G1 \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_g1_pack \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_G0_PACK_SEED_RULE,$(s))))
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_G1_PACK_SEED_RULE,$(s))))

# ---------------------------------------------------------------------------
# M1 Calibration driver (independent specimen != BR2)
# SPACING=0.004 R=0.002 DISTANCE rcut=1.05*sp W=0.048 H=0.100 SC 12x25
# kn/ks CALIBRATABLE; first round: Elastic observation chain (no Ft retune)
# Docs: docs/Calibration_Baseline_Lock_20260826/
# ---------------------------------------------------------------------------
CALIB_M1_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_generate_regular.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m1_rect.c

.PHONY: calib_m1_elastic calib_m1_tension calib_m1_ks_scan
calib_m1_elastic: proto_calib_m1_elastic
proto_calib_m1_elastic: $(CALIB_M1_SRC)
	$(CC) $(CFLAGS) -DCALIB_M1_ELASTIC -o $@ $(CALIB_M1_SRC) $(LDFLAGS)

calib_m1_tension: proto_calib_m1_tension
proto_calib_m1_tension: $(CALIB_M1_SRC)
	$(CC) $(CFLAGS) -DCALIB_M1_DIRECT_TENSION -o $@ $(CALIB_M1_SRC) $(LDFLAGS)

# T1-b: freeze kn=2.4e8 / Ft=immortal / M1 topo; scan ks -> nu (Python runner)
#   python tools/calib_m1_ks_scan.py
#   -> Result/CALIB_M1_ks_scan.csv + CALIB_M1_ks_scan_note.txt
.PHONY: calib_m1_ks_scan calib_m2_ident_probe
calib_m1_ks_scan:
	python tools/calib_m1_ks_scan.py

# M2 read-only identifiability probe (NOT calibration driver)
CALIB_M2_IDENT_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_ident_probe.c
calib_m2_ident_probe: proto_calib_m2_ident_probe
proto_calib_m2_ident_probe: $(CALIB_M2_IDENT_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_IDENT_SRC) $(LDFLAGS)

CALIB_M2_PACK_DIAG_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	driver/driver_calib_m2_pack_diag.c
.PHONY: calib_m2_pack_diag
calib_m2_pack_diag: proto_calib_m2_pack_diag
proto_calib_m2_pack_diag: $(CALIB_M2_PACK_DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_PACK_DIAG_SRC) $(LDFLAGS)

CALIB_M2_HARDEN_DIAG_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	driver/driver_calib_m2_harden_diag.c
.PHONY: calib_m2_harden_diag
calib_m2_harden_diag: proto_calib_m2_harden_diag
proto_calib_m2_harden_diag: $(CALIB_M2_HARDEN_DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_HARDEN_DIAG_SRC) $(LDFLAGS)

CALIB_M2_JAM_SENS_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	driver/driver_calib_m2_jam_sens.c
.PHONY: calib_m2_jam_sens
calib_m2_jam_sens: proto_calib_m2_jam_sens
proto_calib_m2_jam_sens: $(CALIB_M2_JAM_SENS_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_JAM_SENS_SRC) $(LDFLAGS)

CALIB_M2_J3_REFINE_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	driver/driver_calib_m2_j3_refine.c
.PHONY: calib_m2_j3_refine
calib_m2_j3_refine: proto_calib_m2_j3_refine
proto_calib_m2_j3_refine: $(CALIB_M2_J3_REFINE_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_J3_REFINE_SRC) $(LDFLAGS)

CALIB_M2_J3_AB_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_j3_stageab.c
.PHONY: calib_m2_j3_stageab
calib_m2_j3_stageab: proto_calib_m2_j3_stageab
proto_calib_m2_j3_stageab: $(CALIB_M2_J3_AB_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_J3_AB_SRC) $(LDFLAGS)

# J3 geometry-exit: fixed-s hard unstack (no s shrink); E-nu HOLD
CALIB_M2_J3_OVCLEAN_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_j3_ovclean.c
.PHONY: calib_m2_j3_ovclean
calib_m2_j3_ovclean: proto_calib_m2_j3_ovclean
proto_calib_m2_j3_ovclean: $(CALIB_M2_J3_OVCLEAN_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_J3_OVCLEAN_SRC) $(LDFLAGS)

# M2 formal kn -> E_model map (3 kn points; ks/topology/geometry frozen)
CALIB_M2_KN_TO_E_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_kn_to_E.c
.PHONY: calib_m2_kn_to_E
calib_m2_kn_to_E: proto_calib_m2_kn_to_E
proto_calib_m2_kn_to_E: $(CALIB_M2_KN_TO_E_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_KN_TO_E_SRC) $(LDFLAGS)

# M2 formal r=ks/kn -> nu map (kn=2.4e8 fixed; 5 r points; no lock)
CALIB_M2_R_TO_NU_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_r_to_nu.c
.PHONY: calib_m2_r_to_nu
calib_m2_r_to_nu: proto_calib_m2_r_to_nu
proto_calib_m2_r_to_nu: $(CALIB_M2_R_TO_NU_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_R_TO_NU_SRC) $(LDFLAGS)

# M2 joint fine-tune: r=0.15 fixed, scan kn (no lock / no T2 / no 2x2)
CALIB_M2_JOINT_KN_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_joint_kn_r015.c
.PHONY: calib_m2_joint_kn_r015
calib_m2_joint_kn_r015: proto_calib_m2_joint_kn_r015
proto_calib_m2_joint_kn_r015: $(CALIB_M2_JOINT_KN_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_JOINT_KN_SRC) $(LDFLAGS)

# M2 local 2x2 (kn,r) map �� no lock / no T2
CALIB_M2_JOINT_2X2_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_joint_2x2.c
.PHONY: calib_m2_joint_2x2
calib_m2_joint_2x2: proto_calib_m2_joint_2x2
proto_calib_m2_joint_2x2: $(CALIB_M2_JOINT_2X2_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_JOINT_2X2_SRC) $(LDFLAGS)

# M2 reachability 3x3 (kn x r); REACHABILITY_FAIL if nu stuck high at r=0.30
CALIB_M2_REACH_3X3_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_reach_3x3.c
.PHONY: calib_m2_reach_3x3
calib_m2_reach_3x3: proto_calib_m2_reach_3x3
proto_calib_m2_reach_3x3: $(CALIB_M2_REACH_3X3_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_REACH_3X3_SRC) $(LDFLAGS)

# M2 seed-variance diagnostic (kn/ks fixed; seed22=completeness; no lock / no T2)
CALIB_M2_SEED_VAR_DIAG_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_seed_var_diag.c
.PHONY: calib_m2_seed_var_diag
calib_m2_seed_var_diag: proto_calib_m2_seed_var_diag
proto_calib_m2_seed_var_diag: $(CALIB_M2_SEED_VAR_DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_SEED_VAR_DIAG_SRC) $(LDFLAGS)

# M2 packing-variance root-cause audit (read-only; seeds 19/20/23; no lock)
CALIB_M2_PACK_VAR_AUDIT_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_pack_var_audit.c
.PHONY: calib_m2_pack_var_audit
calib_m2_pack_var_audit: proto_calib_m2_pack_var_audit
proto_calib_m2_pack_var_audit: $(CALIB_M2_PACK_VAR_AUDIT_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_PACK_VAR_AUDIT_SRC) $(LDFLAGS)

# M2 Packing Reproducibility v2 (fixed N+{Ri}; arrangement seeds; no kn lock)
CALIB_M2_PACK_REPRO_V2_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_pack_repro_v2.c
.PHONY: calib_m2_pack_repro_v2
calib_m2_pack_repro_v2: proto_calib_m2_pack_repro_v2
proto_calib_m2_pack_repro_v2: $(CALIB_M2_PACK_REPRO_V2_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_PACK_REPRO_V2_SRC) $(LDFLAGS)

# v2 outlier diag: arr22 OVclean + arr23 fabric->EA->E/nu (no lock)
CALIB_M2_PACK_REPRO_V2_OUTLIER_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_v2_outlier_diag.c
.PHONY: calib_m2_v2_outlier_diag
calib_m2_v2_outlier_diag: proto_calib_m2_v2_outlier_diag
proto_calib_m2_v2_outlier_diag: $(CALIB_M2_PACK_REPRO_V2_OUTLIER_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_PACK_REPRO_V2_OUTLIER_SRC) $(LDFLAGS)

# v2 fabric stage diag (lock_composition; arr22 skipped; no kn lock)
CALIB_M2_FABRIC_STAGE_DIAG_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_fabric_stage_diag.c
.PHONY: calib_m2_fabric_stage_diag
calib_m2_fabric_stage_diag: proto_calib_m2_fabric_stage_diag
proto_calib_m2_fabric_stage_diag: $(CALIB_M2_FABRIC_STAGE_DIAG_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_FABRIC_STAGE_DIAG_SRC) $(LDFLAGS)

CALIB_M2_FABRIC_ACCEPT_PROBE_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_calib_m2_fabric_accept_probe.c
.PHONY: calib_m2_fabric_accept_probe
calib_m2_fabric_accept_probe: proto_calib_m2_fabric_accept_probe
proto_calib_m2_fabric_accept_probe: $(CALIB_M2_FABRIC_ACCEPT_PROBE_SRC)
	$(CC) $(CFLAGS) -o $@ $(CALIB_M2_FABRIC_ACCEPT_PROBE_SRC) $(LDFLAGS)

# ---------------------------------------------------------------------------
# Phase-1 BPM material calibration (LDB: SIGMA_T_TARGET=6.9 MPa) [ARCHIVED path]
# kn=2.4e8 FIXED �� emergent E,nu; Direct Tension �� Ft*; Brazilian validates.
# Do NOT retune kn to match E_target; BTS=8.8 MPa does not set Ft*.
# ---------------------------------------------------------------------------
BR2_BPM_CAL_SRC = mesh/proto_soa.c mesh/proto_memory.c mesh/proto_init.c \
	sphere/sphere_pack_rect_dense.c sphere/sphere_clear_force.c \
	dem/dem_solver.c \
	bond/bond_search_neighbor.c bond/candidate_list.c \
	bond/interaction_build_bonds.c bond/bond_create.c \
	bond/bond_force.c bond/bond_force_parallel.c \
	bond/bond_break.c bond/bond_break_parallel.c bond/bond_break_mc.c \
	bond/bond_result_emit.c \
	result/interaction_result.c assembly/interaction_assembly.c \
	interaction/pp_contact_force.c interaction/pp_interaction_apply.c \
	interaction/pp_state_policy.c bond/pp_contact_table.c \
	driver/driver_br2_bpm_cal.c

CAL_SEEDS := 20260819 20260820 20260821 20260822 20260823
CAL_FT_SCAN := 100 250 500 1000 2000

cal_elastic_ucs: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_s$(s))
define CAL_UCS_SEED_RULE
proto_br2_bpm_cal_ucs_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_SEED_RULE,$(s))))

# Phase-2 capability: CS ks/kn at frozen kn=2.4e8 (rk=0,0.25,0.5). No PB/DT/BTS.
CAL_KS_SCAN_DEFS := rk0:0.0 rk025:0.25 rk05:0.5
.PHONY: cal_elastic_ks_scan
cal_elastic_ks_scan: \
	$(foreach d,$(CAL_KS_SCAN_DEFS),$(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_$(word 1,$(subst :, ,$(d)))_s$(s)))
define CAL_UCS_KS_SEED_RULE
proto_br2_bpm_cal_ucs_$(1)_s$(3): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=2.4e8 -DCAL_KS_OVER_KN=$(2) -DBPM_PACK_SEED=$(3)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_KS_SCAN_DEFS),$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_KS_SEED_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(s)))))

# Phase-2 elastic calib: rk=0.25 frozen; kn = {0.5,1,1.5,2,2.5} x 2.4e8
CAL_KN_AT_RK025_DEFS := kn0p5x:1.2e8 kn1x:2.4e8 kn1p5x:3.6e8 kn2x:4.8e8 kn2p5x:6.0e8
.PHONY: cal_elastic_kn_at_rk025
cal_elastic_kn_at_rk025: \
	$(foreach d,$(CAL_KN_AT_RK025_DEFS),$(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_rk025_$(word 1,$(subst :, ,$(d)))_s$(s)))
define CAL_UCS_KN_RK025_RULE
proto_br2_bpm_cal_ucs_rk025_$(1)_s$(3): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=$(2) -DCAL_KS_OVER_KN=0.25 -DBPM_PACK_SEED=$(3)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_KN_AT_RK025_DEFS),$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_KN_RK025_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(s)))))

# Local tweak: rk=0.30 at kn=1.5x/2x (seek E~68-69, nu~0.26)
CAL_KN_AT_RK030_DEFS := kn1p5x:3.6e8 kn2x:4.8e8
.PHONY: cal_elastic_kn_at_rk030
cal_elastic_kn_at_rk030: \
	$(foreach d,$(CAL_KN_AT_RK030_DEFS),$(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_rk030_$(word 1,$(subst :, ,$(d)))_s$(s)))
define CAL_UCS_KN_RK030_RULE
proto_br2_bpm_cal_ucs_rk030_$(1)_s$(3): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=$(2) -DCAL_KS_OVER_KN=0.30 -DBPM_PACK_SEED=$(3)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_KN_AT_RK030_DEFS),$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_KN_RK030_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(s)))))

# Single refine point: rk=0.30, kn=4.2e8 (interp toward E~68.5, nu~0.26)
.PHONY: cal_elastic_rk030_kn4p2e8
cal_elastic_rk030_kn4p2e8: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_rk030_kn4p2e8_s$(s))
define CAL_UCS_RK030_KN42_RULE
proto_br2_bpm_cal_ucs_rk030_kn4p2e8_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=4.2e8 -DCAL_KS_OVER_KN=0.30 -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_RK030_KN42_RULE,$(s))))

# Final elastic confirm: rk=0.30, kn=4.3e8
.PHONY: cal_elastic_rk030_kn4p3e8
cal_elastic_rk030_kn4p3e8: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_rk030_kn4p3e8_s$(s))
define CAL_UCS_RK030_KN43_RULE
proto_br2_bpm_cal_ucs_rk030_kn4p3e8_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_RK030_KN43_RULE,$(s))))

# MC-Bond elastic regression (same kn*/rk*; fracture immortal; shear OFF)
.PHONY: cal_elastic_mc_knstar
cal_elastic_mc_knstar: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_mc_kn4p3e8_s$(s))
define CAL_UCS_MC_KNSTAR_RULE
proto_br2_bpm_cal_ucs_mc_kn4p3e8_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_USE_MC_BOND -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_MC_KNSTAR_RULE,$(s))))

# MC-Bond pure-tension regression: FT_BREAK = ft [Pa]; c shear-OFF; no Brazilian
CAL_MC_FT_SCAN := 2e6 5e6 6.9e6 10e6 20e6
.PHONY: cal_tension_mc_ft_scan
cal_tension_mc_ft_scan: $(foreach ft,$(CAL_MC_FT_SCAN),proto_br2_bpm_cal_ten_mc_ft$(ft)_s20260819)
define CAL_TEN_MC_FT_RULE
proto_br2_bpm_cal_ten_mc_ft$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_TENSION -DCAL_USE_MC_BOND -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 -DFT_BREAK=$(1) -DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach ft,$(CAL_MC_FT_SCAN),$(eval $(call CAL_TEN_MC_FT_RULE,$(ft))))

# T0: MC direct tension ft* candidate (24 MPa) — multiseed freeze probe
CAL_MC_FT_T0 := 24e6
.PHONY: cal_tension_mc_t0_multiseed
cal_tension_mc_t0_multiseed: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ten_mc_ft24e6_s$(s))
define CAL_TEN_MC_FT_SEED_RULE
proto_br2_bpm_cal_ten_mc_ft$(1)_s$(2): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_TENSION -DCAL_USE_MC_BOND -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 -DFT_BREAK=$(1) -DBPM_PACK_SEED=$(2)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_TEN_MC_FT_SEED_RULE,24e6,$(s))))

# MC-Bond UCS BREAKING capability (not formal c*/phi* inversion; no Brazilian).
# ft_MC_trial=2.40e7 Pa (NOT frozen ft*). Temporary (c,phi) probe matrix.
# Gate: real post_peak/cascade; c/phi must change UCS and T/S/TS — not strain-cap fake peak.
CAL_MC_UCSB_FT := 2.40e7
# tag:c:phi_deg
CAL_MC_UCSB_DEFS := c1e9_p0:1.0e9:0.0 c50e6_p30:50.0e6:30.0 c20e6_p30:20.0e6:30.0 c50e6_p0:50.0e6:0.0 c50e6_p45:50.0e6:45.0
.PHONY: cal_ucs_break_mc_capability
cal_ucs_break_mc_capability: \
	$(foreach d,$(CAL_MC_UCSB_DEFS),proto_br2_bpm_cal_ucsb_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_UCSB_MC_RULE
proto_br2_bpm_cal_ucsb_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_BREAKING -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_UCSB_FT) -DCAL_MC_C=$(2) -DCAL_MC_PHI_DEG=$(3) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_UCSB_DEFS),$(eval $(call CAL_UCSB_MC_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(word 3,$(subst :, ,$(d))))))

# C0 formal 1D c-scan at fixed phi=30deg (ft_MC_trial temporary; NOT freeze c*).
# Points: c=100/200/300 MPa. No S0/Tri/Brazilian.
CAL_MC_C0_FT := 2.40e7
CAL_MC_C0_PHI := 30.0
CAL_MC_C0_DEFS := c100e6:100.0e6 c200e6:200.0e6 c300e6:300.0e6
.PHONY: cal_ucs_break_mc_c0_cscan
cal_ucs_break_mc_c0_cscan: \
	$(foreach d,$(CAL_MC_C0_DEFS),proto_br2_bpm_cal_ucsb_c0_$(word 1,$(subst :, ,$(d)))_p30_s20260819)
define CAL_UCSB_C0_RULE
proto_br2_bpm_cal_ucsb_c0_$(1)_p30_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_BREAKING -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_C0_FT) -DCAL_MC_C=$(2) -DCAL_MC_PHI_DEG=$(CAL_MC_C0_PHI) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_C0_DEFS),$(eval $(call CAL_UCSB_C0_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))))))

# C0 densify: c=240 MPa at phi=30 (interp toward UCS=220; NOT freeze c*)
.PHONY: cal_ucs_break_mc_c0_c240
cal_ucs_break_mc_c0_c240: proto_br2_bpm_cal_ucsb_c0_c240e6_p30_s20260819
proto_br2_bpm_cal_ucsb_c0_c240e6_p30_s20260819: $(BR2_BPM_CAL_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_CAL_UCS_BREAKING -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_C0_FT) -DCAL_MC_C=240.0e6 -DCAL_MC_PHI_DEG=$(CAL_MC_C0_PHI) \
		-DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_CAL_SRC) $(LDFLAGS)

# C0 multiseed: ft*=24 MPa, c=240 MPa, phi=30 (T0 probe ok → UCS closure probe)
.PHONY: cal_ucs_break_mc_c0_multiseed
cal_ucs_break_mc_c0_multiseed: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucsb_c0_c240e6_p30_s$(s))
define CAL_UCSB_C0_SEED_RULE
proto_br2_bpm_cal_ucsb_c0_c240e6_p30_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_BREAKING -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_C0_FT) -DCAL_MC_C=240.0e6 -DCAL_MC_PHI_DEG=$(CAL_MC_C0_PHI) \
		-DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCSB_C0_SEED_RULE,$(s))))

# C0 multiseed densify: c=280 MPa (c240 mean low → upshift probe)
.PHONY: cal_ucs_break_mc_c0_c280_multiseed
cal_ucs_break_mc_c0_c280_multiseed: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucsb_c0_c280e6_p30_s$(s))
define CAL_UCSB_C0_C280_SEED_RULE
proto_br2_bpm_cal_ucsb_c0_c280e6_p30_s$(1): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_BREAKING -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_C0_FT) -DCAL_MC_C=280.0e6 -DCAL_MC_PHI_DEG=$(CAL_MC_C0_PHI) \
		-DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCSB_C0_C280_SEED_RULE,$(s))))

# S0 direct shear: c_trial=240 MPa; phi=30/45/60; sn=5/10/20 MPa. No Tri/Brazilian.
# Tags avoid dots so Windows gcc appends .exe correctly.
CAL_MC_S0_FT := 2.40e7
CAL_MC_S0_C := 240.0e6
# tag:phi:sn
CAL_MC_S0_DEFS := p30_sn5e6:30.0:5.0e6 p30_sn10e6:30.0:10.0e6 p30_sn20e6:30.0:20.0e6 \
	p45_sn5e6:45.0:5.0e6 p45_sn10e6:45.0:10.0e6 p45_sn20e6:45.0:20.0e6 \
	p60_sn5e6:60.0:5.0e6 p60_sn10e6:60.0:10.0e6 p60_sn20e6:60.0:20.0e6
.PHONY: cal_shear_S0_mc_matrix
cal_shear_S0_mc_matrix: \
	$(foreach d,$(CAL_MC_S0_DEFS),proto_br2_bpm_cal_s0_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_S0_MC_RULE
proto_br2_bpm_cal_s0_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_SHEAR -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_S0_FT) -DCAL_MC_C=$(CAL_MC_S0_C) \
		-DCAL_MC_PHI_DEG=$(2) -DCAL_SIGMA_N=$(3) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_S0_DEFS),$(eval $(call CAL_S0_MC_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(word 3,$(subst :, ,$(d))))))

# S0-phi identifiability at lowered c_trial=50 MPa (NOT c*; NOT UCS retune).
CAL_MC_S0C50_C := 50.0e6
CAL_MC_S0C50_DEFS := p30_sn5e6:30.0:5.0e6 p30_sn10e6:30.0:10.0e6 p30_sn20e6:30.0:20.0e6 \
	p45_sn5e6:45.0:5.0e6 p45_sn10e6:45.0:10.0e6 p45_sn20e6:45.0:20.0e6 \
	p60_sn5e6:60.0:5.0e6 p60_sn10e6:60.0:10.0e6 p60_sn20e6:60.0:20.0e6
.PHONY: cal_shear_S0_mc_c50_phiid
cal_shear_S0_mc_c50_phiid: \
	$(foreach d,$(CAL_MC_S0C50_DEFS),proto_br2_bpm_cal_s0c50_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_S0C50_MC_RULE
proto_br2_bpm_cal_s0c50_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_SHEAR -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_S0_FT) -DCAL_MC_C=$(CAL_MC_S0C50_C) \
		-DCAL_MC_PHI_DEG=$(2) -DCAL_SIGMA_N=$(3) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_S0C50_DEFS),$(eval $(call CAL_S0C50_MC_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(word 3,$(subst :, ,$(d))))))

# S0 protocol check: force-servo normal; c=50, phi=30; sn=5/10/20/40. No phi scan.
CAL_MC_S0SRV_C := 50.0e6
CAL_MC_S0SRV_PHI := 30.0
CAL_MC_S0SRV_DEFS := sn5e6:5.0e6 sn10e6:10.0e6 sn20e6:20.0e6 sn40e6:40.0e6
.PHONY: cal_shear_S0_mc_nservo_proto
cal_shear_S0_mc_nservo_proto: \
	$(foreach d,$(CAL_MC_S0SRV_DEFS),proto_br2_bpm_cal_s0srv_p30_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_S0SRV_MC_RULE
proto_br2_bpm_cal_s0srv_p30_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_SHEAR -DCAL_USE_MC_BOND \
		-DCAL_S0_FORCE_SERVO=1 \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=$(CAL_MC_S0_FT) -DCAL_MC_C=$(CAL_MC_S0SRV_C) \
		-DCAL_MC_PHI_DEG=$(CAL_MC_S0SRV_PHI) -DCAL_SIGMA_N=$(2) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_S0SRV_DEFS),$(eval $(call CAL_S0SRV_MC_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))))))

# Stage A controlled-shear preflight (doc 16): W=H=0.05, Rbase, SB=4d, BLK lock,
# ft immortal, sn=10 MPa only, single seed. Pathway trial c/phi — NOT freeze.
.PHONY: cal_shear_stageA_sn10
cal_shear_stageA_sn10: proto_br2_bpm_cal_shear_stageA_sn10_s20260819
proto_br2_bpm_cal_shear_stageA_sn10_s20260819: $(BR2_BPM_CAL_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_CAL_DIRECT_SHEAR -DCAL_USE_MC_BOND \
		-DCAL_S0_STAGE_A=1 -DCAL_S0_FORCE_SERVO=1 \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=50.0e6 -DCAL_MC_PHI_DEG=60.0 \
		-DCAL_SIGMA_N=10.0e6 -DCAL_BLK_C=1.0e9 \
		-DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_CAL_SRC) $(LDFLAGS)

# Formal controlled-shear matrix (doc 16). Pathway trial — NOT freeze cBond/phistar.
# Current trial: c=120 MPa, phi=60 deg; sn=5/10/20 (2 MPa deferred).
CAL_SHEAR_MATRIX_DEFS := sn5e6:5.0e6 sn10e6:10.0e6 sn20e6:20.0e6
.PHONY: cal_shear_matrix_4pt
cal_shear_matrix_4pt: $(foreach d,$(CAL_SHEAR_MATRIX_DEFS),proto_br2_bpm_cal_shear_mtx_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_SHEAR_MATRIX_RULE
proto_br2_bpm_cal_shear_mtx_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_SHEAR -DCAL_USE_MC_BOND \
		-DCAL_S0_STAGE_A=1 -DCAL_S0_FORCE_SERVO=1 \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=120.0e6 -DCAL_MC_PHI_DEG=60.0 \
		-DCAL_SIGMA_N=$(2) -DCAL_BLK_C=1.0e9 \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_SHEAR_MATRIX_DEFS),$(eval $(call CAL_SHEAR_MATRIX_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))))))

# Biaxial srv2: ft immortal; c=50; phi=30; s3=10/20 only (servo hold check).
CAL_MC_BX_C := 50.0e6
CAL_MC_BX_PHI := 30.0
CAL_MC_BX_DEFS := s3_5e6:5.0e6 s3_10e6:10.0e6 s3_20e6:20.0e6
CAL_MC_BX_SRV2_DEFS := s3_10e6:10.0e6 s3_20e6:20.0e6
.PHONY: cal_biax_mc_ftimm_proto cal_biax_mc_ftimm_srv2
cal_biax_mc_ftimm_proto: \
	$(foreach d,$(CAL_MC_BX_DEFS),proto_br2_bpm_cal_bx_ftimm_$(word 1,$(subst :, ,$(d)))_s20260819)
cal_biax_mc_ftimm_srv2: \
	$(foreach d,$(CAL_MC_BX_SRV2_DEFS),proto_br2_bpm_cal_bx_srv2_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_BX_FTIMM_RULE
proto_br2_bpm_cal_bx_ftimm_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_BIAXIAL -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=$(CAL_MC_BX_C) \
		-DCAL_MC_PHI_DEG=$(CAL_MC_BX_PHI) -DCAL_SIGMA_3=$(2) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_BX_DEFS),$(eval $(call CAL_BX_FTIMM_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))))))
define CAL_BX_SRV2_RULE
proto_br2_bpm_cal_bx_srv2_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_BIAXIAL -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=$(CAL_MC_BX_C) \
		-DCAL_MC_PHI_DEG=$(CAL_MC_BX_PHI) -DCAL_SIGMA_3=$(2) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_BX_SRV2_DEFS),$(eval $(call CAL_BX_SRV2_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))))))

# Biaxial phi-ident: srv2 frozen; ft immortal; c=50; phi=30/45/60 x s3=5/10/20.
CAL_MC_BX_PHIID_DEFS := \
	p30_s3_5e6:30.0:5.0e6 p30_s3_10e6:30.0:10.0e6 p30_s3_20e6:30.0:20.0e6 \
	p45_s3_5e6:45.0:5.0e6 p45_s3_10e6:45.0:10.0e6 p45_s3_20e6:45.0:20.0e6 \
	p60_s3_5e6:60.0:5.0e6 p60_s3_10e6:60.0:10.0e6 p60_s3_20e6:60.0:20.0e6
.PHONY: cal_biax_mc_ftimm_phiid
cal_biax_mc_ftimm_phiid: \
	$(foreach d,$(CAL_MC_BX_PHIID_DEFS),proto_br2_bpm_cal_bx_phi_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_BX_PHIID_RULE
proto_br2_bpm_cal_bx_phi_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_BIAXIAL -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=$(CAL_MC_BX_C) \
		-DCAL_MC_PHI_DEG=$(2) -DCAL_SIGMA_3=$(3) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_BX_PHIID_DEFS),$(eval $(call CAL_BX_PHIID_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(word 3,$(subst :, ,$(d))))))

# Biaxial high-phi destroy window: srv2 frozen; c_trial=10 (NOT cstar); phi=45/60 x s3=5/10/20.
CAL_MC_BX_C10 := 10.0e6
CAL_MC_BX_PHIWIN_DEFS := \
	p45_s3_5e6:45.0:5.0e6 p45_s3_10e6:45.0:10.0e6 p45_s3_20e6:45.0:20.0e6 \
	p60_s3_5e6:60.0:5.0e6 p60_s3_10e6:60.0:10.0e6 p60_s3_20e6:60.0:20.0e6
.PHONY: cal_biax_mc_ftimm_phiwin_c10
cal_biax_mc_ftimm_phiwin_c10: \
	$(foreach d,$(CAL_MC_BX_PHIWIN_DEFS),proto_br2_bpm_cal_bx_c10_$(word 1,$(subst :, ,$(d)))_s20260819)
define CAL_BX_PHIWIN_C10_RULE
proto_br2_bpm_cal_bx_c10_$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_BIAXIAL -DCAL_USE_MC_BOND \
		-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
		-DFT_BREAK=1.0e12 -DCAL_MC_C=$(CAL_MC_BX_C10) \
		-DCAL_MC_PHI_DEG=$(2) -DCAL_SIGMA_3=$(3) \
		-DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_MC_BX_PHIWIN_DEFS),$(eval $(call CAL_BX_PHIWIN_C10_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(word 3,$(subst :, ,$(d))))))

# Phase-2 protocol check (do NOT re-run full kn scan until this passes):
# kn=2.4e8, seed19+20 only �� pack ��, grip symmetry, CFL dt, intercept R2
.PHONY: cal_elastic_proto_check
cal_elastic_proto_check: proto_br2_bpm_cal_ucs_proto_s20260819 proto_br2_bpm_cal_ucs_proto_s20260820
proto_br2_bpm_cal_ucs_proto_s20260819: $(BR2_BPM_CAL_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=2.4e8 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_CAL_SRC) $(LDFLAGS)
proto_br2_bpm_cal_ucs_proto_s20260820: $(BR2_BPM_CAL_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=2.4e8 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_CAL_SRC) $(LDFLAGS)

# Phase-2: Elastic-only kn coarse scan (Ft immortal; no DT/Brazilian).
# Tags: 0.5x=1.2e8, 1x=2.4e8, 2x=4.8e8, 4x=9.6e8
# Rebuild after proto_check PASSes; binaries pick up protocol fixes.
CAL_KN_SCAN_DEFS := kn1p2e8:1.2e8 kn2p4e8:2.4e8 kn4p8e8:4.8e8 kn9p6e8:9.6e8
.PHONY: cal_elastic_kn_scan
cal_elastic_kn_scan: \
	$(foreach d,$(CAL_KN_SCAN_DEFS),$(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_ucs_$(word 1,$(subst :, ,$(d)))_s$(s)))
define CAL_UCS_KN_SEED_RULE
proto_br2_bpm_cal_ucs_$(1)_s$(3): $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_UCS_ELASTIC -DCAL_KN=$(2) -DBPM_PACK_SEED=$(3)u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach d,$(CAL_KN_SCAN_DEFS),$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_UCS_KN_SEED_RULE,$(word 1,$(subst :, ,$(d))),$(word 2,$(subst :, ,$(d))),$(s)))))

# Full-disk immortal P�C�� (��ָ��); M1 + FULLDISK + FIELD_AUDIT
FULLDISK_ELASTIC_CFLAGS = $(FULLDISK_BRK_CFLAGS) -DBR2_PUREDEM_FIELD_AUDIT
cal_elastic_disk: $(foreach s,$(CAL_SEEDS),proto_br2_bpm_cal_disk_elastic_s$(s))
define CAL_DISK_ELASTIC_SEED_RULE
proto_br2_bpm_cal_disk_elastic_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_ELASTIC_CFLAGS) -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_elastic -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(CAL_SEEDS),$(eval $(call CAL_DISK_ELASTIC_SEED_RULE,$(s))))

cal_tension_scan: $(foreach ft,$(CAL_FT_SCAN),proto_br2_bpm_cal_ten_Ft$(ft)_s20260819)
define CAL_TEN_FT_RULE
proto_br2_bpm_cal_ten_Ft$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_TENSION -DFT_BREAK=$(1).0 -DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach ft,$(CAL_FT_SCAN),$(eval $(call CAL_TEN_FT_RULE,$(ft))))

# Phase-2 DT remap after elastic freeze: kn*=4.3e8, rk*=0.30 (Ft*=670 VOID)
.PHONY: cal_tension_scan_knstar
cal_tension_scan_knstar: $(foreach ft,$(CAL_FT_SCAN),proto_br2_bpm_cal_ten_knstar_Ft$(ft)_s20260819)
define CAL_TEN_KNSTAR_FT_RULE
proto_br2_bpm_cal_ten_knstar_Ft$(1)_s20260819: $$(BR2_BPM_CAL_SRC)
	$$(CC) $$(CFLAGS) -DBR2_BPM_CAL_DIRECT_TENSION -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 -DFT_BREAK=$(1).0 -DBPM_PACK_SEED=20260819u -o $$@ $$(BR2_BPM_CAL_SRC) $$(LDFLAGS)
endef
$(foreach ft,$(CAL_FT_SCAN),$(eval $(call CAL_TEN_KNSTAR_FT_RULE,$(ft))))

# After Ft* lock: make fulldisk_calFtSTAR_brk FTSTAR=670
FTSTAR ?=
fulldisk_calFtSTAR_brk: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_calFt$(FTSTAR)_brk_s$(s))
define FULLDISK_CALFT_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_calFt$$(FTSTAR)_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_BRK_CFLAGS) -DFT_BREAK=$$(FTSTAR) \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_calFt$$(FTSTAR)_brk \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_CALFT_SEED_RULE,$(s))))

# Phase-2 Brazilian validation: kn*=4.3e8, rk*=0.30, Ft*=184.4 (independent; do not retune)
.PHONY: fulldisk_calFt184p4_knstar_brk
fulldisk_calFt184p4_knstar_brk: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_calFt184p4_knstar_brk_s$(s))
define FULLDISK_FT184P4_KNSTAR_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_calFt184p4_knstar_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_BRK_CFLAGS) -DFT_BREAK=184.4 \
	  -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_calFt184p4_knstar_brk \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_FT184P4_KNSTAR_SEED_RULE,$(s))))

# Layer-2 mechanism Exp-A: parabolic plate load only (same kn*/Ft*/band as CS
# baseline). Independent OUT tag; do not overwrite calFt184p4 / mcExploratory.
# Damping switches (RAYLEIGH0 / LIGHT_DAMP) are compile-optional; Exp-A leaves OFF.
.PHONY: fulldisk_L2mech_load_brk fulldisk_L2mech_load_brk_s0
fulldisk_L2mech_load_brk: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_L2mech_load_brk_s$(s))
fulldisk_L2mech_load_brk_s0: proto_br2_bpm_l3xbc_puredem_fulldisk_m1_L2mech_load_brk_s20260819
define FULLDISK_L2MECH_LOAD_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_L2mech_load_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_BRK_CFLAGS) -DBR2_L2MECH_LOAD \
	  -DFT_BREAK=184.4 -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_L2mech_load_brk \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_L2MECH_LOAD_SEED_RULE,$(s))))

# Layer-2 Exp-C Band scan (Exp-A sealed; Exp-B skipped).
# Single variable: PUREDEM_PLATE_X_HALF/Rd ∈ {0.10,0.15,0.18,0.20,0.25,0.35}.
# BAND_HALF frozen at 0.35Rd (=0.0175); NOT linked to plate width.
# Load law = Exp-A parabolic (BR2_L2MECH_LOAD). kn*/Ft*/packing frozen.
# band035 reuses Exp-A OUT (identical flags); do not rebuild/overwrite.
FULLDISK_L2MECH_BAND_BASE = -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM \
	-DBR2_PUREDEM_FULLDISK -DBR2_BPM_L3XBC_MAP_M1 -DBAND_HALF=0.0175 \
	-DBPM_MAX_INSERT=2200 -DBR2_L2MECH_LOAD -DFT_BREAK=184.4 \
	-DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30
# tag_suffix : plate_x_half(m)   (Rd=0.05 → eta = half/Rd)
L2MECH_BAND_SPECS := 010:0.0050 015:0.0075 018:0.0090 020:0.0100 025:0.0125
.PHONY: fulldisk_L2mech_band_scan
fulldisk_L2mech_band_scan: $(foreach spec,$(L2MECH_BAND_SPECS),$(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_L2mech_band$(word 1,$(subst :, ,$(spec)))_brk_s$(s)))

define FULLDISK_L2MECH_BAND_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_L2mech_band$(1)_brk_s$(2): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_L2MECH_BAND_BASE) \
	  -DPUREDEM_PLATE_X_HALF=$(3) \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_L2mech_band$(1)_brk \
	  -DBPM_PACK_SEED=$(2)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach spec,$(L2MECH_BAND_SPECS),$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_L2MECH_BAND_SEED_RULE,$(word 1,$(subst :, ,$(spec))),$(s),$(word 2,$(subst :, ,$(spec)))))))

# Exploratory MC-Bond Brazilian (NOT LDB validation): kn*/ks* + partially
# calibrated strength trial (c=100 MPa, phi=60 from controlled shear; ft=24 MPa
# still exploratory). Full-disk / Rbase / M1 / same 5 seeds. Do not retune.
.PHONY: fulldisk_mc_exploratory_brk
fulldisk_mc_exploratory_brk: $(foreach s,$(FULLDISK_BRK_SEEDS),proto_br2_bpm_l3xbc_puredem_fulldisk_m1_mcExploratory_brk_s$(s))
define FULLDISK_MC_EXPLORATORY_SEED_RULE
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_mcExploratory_brk_s$(1): $$(BR2_BPM_N0_SRC)
	$$(CC) $$(CFLAGS) $$(FULLDISK_BRK_CFLAGS) -DCAL_USE_MC_BOND \
	  -DFT_BREAK=2.40e7 -DCAL_MC_C=100.0e6 -DCAL_MC_PHI_DEG=60.0 \
	  -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_mcExploratory_ft24c100p60_brk \
	  -DBPM_PACK_SEED=$(1)u -o $$@ $$(BR2_BPM_N0_SRC) $$(LDFLAGS)
endef
$(foreach s,$(FULLDISK_BRK_SEEDS),$(eval $(call FULLDISK_MC_EXPLORATORY_SEED_RULE,$(s))))

# Formal MC-Bond Brazilian smoke under STRENGTH_LOCK (ft*/c*/phi*).
# Gate: Result/CALIB_LOCK/BRAZILIAN_GATE.txt — do not retune from BTS.
.PHONY: fulldisk_mc_locked_brk_s20
fulldisk_mc_locked_brk_s20: proto_br2_bpm_l3xbc_puredem_fulldisk_m1_mcLocked_brk_s20260820
proto_br2_bpm_l3xbc_puredem_fulldisk_m1_mcLocked_brk_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(FULLDISK_BRK_CFLAGS) -DCAL_USE_MC_BOND \
	  -DFT_BREAK=2.40e7 -DCAL_MC_C=2.8e8 -DCAL_MC_PHI_DEG=30.0 \
	  -DCAL_KN=4.3e8 -DCAL_KS_OVER_KN=0.30 \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_mcLocked_ft24c280p30_brk \
	  -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

proto_br2_bpm_cal_fulldisk_FtSTAR: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) $(FULLDISK_BRK_CFLAGS) -DFT_BREAK=$(FTSTAR) \
	  -DBR2_PUREDEM_RTAG=Rbase_fulldisk_m1_calFt$(FTSTAR)_brk \
	  -DBPM_PACK_SEED=20260819u \
	  -o proto_br2_bpm_l3xbc_puredem_fulldisk_m1_calFt$(FTSTAR)_brk_s20260819 \
	  $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050: proto_br2_bpm_l3xbc_puredem_band050
proto_br2_bpm_l3xbc_puredem_band050: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075: proto_br2_bpm_l3xbc_puredem_band075
proto_br2_bpm_l3xbc_puredem_band075: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Multi-seed field scan (eta x seed): only BAND_HALF/seed change; kn/Ft/CS frozen.
br2_bpm_l3xbc_puredem_band025_s20260820: proto_br2_bpm_l3xbc_puredem_band025_s20260820
proto_br2_bpm_l3xbc_puredem_band025_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band025_s20260821: proto_br2_bpm_l3xbc_puredem_band025_s20260821
proto_br2_bpm_l3xbc_puredem_band025_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band025_s20260822: proto_br2_bpm_l3xbc_puredem_band025_s20260822
proto_br2_bpm_l3xbc_puredem_band025_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band025_s20260823: proto_br2_bpm_l3xbc_puredem_band025_s20260823
proto_br2_bpm_l3xbc_puredem_band025_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050_s20260820: proto_br2_bpm_l3xbc_puredem_band050_s20260820
proto_br2_bpm_l3xbc_puredem_band050_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050_s20260821: proto_br2_bpm_l3xbc_puredem_band050_s20260821
proto_br2_bpm_l3xbc_puredem_band050_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050_s20260822: proto_br2_bpm_l3xbc_puredem_band050_s20260822
proto_br2_bpm_l3xbc_puredem_band050_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050_s20260823: proto_br2_bpm_l3xbc_puredem_band050_s20260823
proto_br2_bpm_l3xbc_puredem_band050_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075_s20260820: proto_br2_bpm_l3xbc_puredem_band075_s20260820
proto_br2_bpm_l3xbc_puredem_band075_s20260820: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075_s20260821: proto_br2_bpm_l3xbc_puredem_band075_s20260821
proto_br2_bpm_l3xbc_puredem_band075_s20260821: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075_s20260822: proto_br2_bpm_l3xbc_puredem_band075_s20260822
proto_br2_bpm_l3xbc_puredem_band075_s20260822: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075_s20260823: proto_br2_bpm_l3xbc_puredem_band075_s20260823
proto_br2_bpm_l3xbc_puredem_band075_s20260823: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Corridor width TOPO_ONLY preflight (band_reclass gate before loading).
br2_bpm_l3xbc_puredem_band025_topo: proto_br2_bpm_l3xbc_puredem_band025_topo
proto_br2_bpm_l3xbc_puredem_band025_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBAND_HALF=0.0125 -DBPM_MAX_INSERT=518 -DBR2_PUREDEM_RTAG=Rbase_band025_topo -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band035_topo: proto_br2_bpm_l3xbc_puredem_band035_topo
proto_br2_bpm_l3xbc_puredem_band035_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBAND_HALF=0.0175 -DBPM_MAX_INSERT=725 -DBR2_PUREDEM_RTAG=Rbase_band035_topo -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band050_topo: proto_br2_bpm_l3xbc_puredem_band050_topo
proto_br2_bpm_l3xbc_puredem_band050_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBAND_HALF=0.0250 -DBPM_MAX_INSERT=1036 -DBR2_PUREDEM_RTAG=Rbase_band050_topo -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_band075_topo: proto_br2_bpm_l3xbc_puredem_band075_topo
proto_br2_bpm_l3xbc_puredem_band075_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBAND_HALF=0.0375 -DBPM_MAX_INSERT=1554 -DBR2_PUREDEM_RTAG=Rbase_band075_topo -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# Ellipse patch V1: ax=0.5 Rd, ay=0.75 Rd �� 2D local DEM subdomain (not strip width scan).
PATCH_V1_FLAGS = -DBR2_PUREDEM_ELLIPSE_PATCH -DPATCH_AX_RD=0.50 -DPATCH_AY_RD=0.75 -DBPM_MAX_INSERT=1200

br2_bpm_l3xbc_puredem_patch_v1_topo: proto_br2_bpm_l3xbc_puredem_patch_v1_topo
proto_br2_bpm_l3xbc_puredem_patch_v1_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT $(PATCH_V1_FLAGS) -DBR2_PUREDEM_RTAG=patch_v1 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v1_field: proto_br2_bpm_l3xbc_puredem_patch_v1_field
proto_br2_bpm_l3xbc_puredem_patch_v1_field: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V1_FLAGS) -DBR2_PUREDEM_RTAG=patch_v1 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# V2: ellipse + polar stems (STEM_HALF=0.25, Y0=0.75, Y1=0.98); Plate arc_R=Rd
PATCH_V2_FLAGS = -DBR2_PUREDEM_ELLIPSE_PATCH -DBR2_PUREDEM_POLAR_STEMS -DPATCH_AX_RD=0.50 -DPATCH_AY_RD=0.75 -DSTEM_HALF_RD=0.25 -DSTEM_Y0_RD=0.75 -DSTEM_Y1_RD=0.98 -DBPM_MAX_INSERT=1200

br2_bpm_l3xbc_puredem_patch_v2_topo: proto_br2_bpm_l3xbc_puredem_patch_v2_topo
proto_br2_bpm_l3xbc_puredem_patch_v2_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_field: proto_br2_bpm_l3xbc_puredem_patch_v2_field
proto_br2_bpm_l3xbc_puredem_patch_v2_field: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_field_s20: proto_br2_bpm_l3xbc_puredem_patch_v2_field_s20
proto_br2_bpm_l3xbc_puredem_patch_v2_field_s20: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_field_s21: proto_br2_bpm_l3xbc_puredem_patch_v2_field_s21
proto_br2_bpm_l3xbc_puredem_patch_v2_field_s21: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_field_s22: proto_br2_bpm_l3xbc_puredem_patch_v2_field_s22
proto_br2_bpm_l3xbc_puredem_patch_v2_field_s22: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_field_s23: proto_br2_bpm_l3xbc_puredem_patch_v2_field_s23
proto_br2_bpm_l3xbc_puredem_patch_v2_field_s23: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# V2 fracture (CS kn/Ft=500; no FIELD_AUDIT; geometry frozen). OUT tag=patch_v2_brk
br2_bpm_l3xbc_puredem_patch_v2_brk: proto_br2_bpm_l3xbc_puredem_patch_v2_brk
proto_br2_bpm_l3xbc_puredem_patch_v2_brk: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2_brk -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_brk_s20: proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s20
proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s20: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2_brk -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_brk_s21: proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s21
proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s21: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2_brk -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_brk_s22: proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s22
proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s22: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2_brk -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v2_brk_s23: proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s23
proto_br2_bpm_l3xbc_puredem_patch_v2_brk_s23: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM $(PATCH_V2_FLAGS) -DBR2_PUREDEM_RTAG=patch_v2_brk -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# V3: central DEM ellipse + polar FEM/Proxy transition (no FREE stem sidewall).
# DEM FREE = ellipse ax=0.50 ay=0.75; PROXY collar h=0.075Rd (~2R); plate arc_R=Rd.
PATCH_V3_FLAGS = -DBR2_PUREDEM_ELLIPSE_PATCH -DBR2_PUREDEM_POLAR_TRANSITION -DPATCH_AX_RD=0.50 -DPATCH_AY_RD=0.75 -DTRANS_HALF_RD=0.50 -DTRANS_H_RD=0.075 -DBPM_MAX_INSERT=1200

br2_bpm_l3xbc_puredem_patch_v3_topo: proto_br2_bpm_l3xbc_puredem_patch_v3_topo
proto_br2_bpm_l3xbc_puredem_patch_v3_topo: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_BPM_L3XBC_TOPO_ONLY -DBR2_BPM_JAM_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v3_field: proto_br2_bpm_l3xbc_puredem_patch_v3_field
proto_br2_bpm_l3xbc_puredem_patch_v3_field: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260819u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v3_field_s20: proto_br2_bpm_l3xbc_puredem_patch_v3_field_s20
proto_br2_bpm_l3xbc_puredem_patch_v3_field_s20: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260820u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v3_field_s21: proto_br2_bpm_l3xbc_puredem_patch_v3_field_s21
proto_br2_bpm_l3xbc_puredem_patch_v3_field_s21: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260821u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v3_field_s22: proto_br2_bpm_l3xbc_puredem_patch_v3_field_s22
proto_br2_bpm_l3xbc_puredem_patch_v3_field_s22: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260822u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l3xbc_puredem_patch_v3_field_s23: proto_br2_bpm_l3xbc_puredem_patch_v3_field_s23
proto_br2_bpm_l3xbc_puredem_patch_v3_field_s23: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L3XBC_PUREDEM -DBR2_PUREDEM_FIELD_AUDIT $(PATCH_V3_FLAGS) -DBR2_PUREDEM_RTAG=patch_v3 -DBPM_PACK_SEED=20260823u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET A: L3XBC map frozen; only BPM_PACK_SEED changes. S0=reuse L3XBCR.
br2_bpm_l1net_s1: proto_br2_bpm_l1net_s1
proto_br2_bpm_l1net_s1: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_S1 -DBPM_PACK_SEED=20251101u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l1net_s2: proto_br2_bpm_l1net_s2
proto_br2_bpm_l1net_s2: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_S2 -DBPM_PACK_SEED=20240315u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l1net_s3: proto_br2_bpm_l1net_s3
proto_br2_bpm_l1net_s3: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_S3 -DBPM_PACK_SEED=20190707u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

br2_bpm_l1net_s4: proto_br2_bpm_l1net_s4
proto_br2_bpm_l1net_s4: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_S4 -DBPM_PACK_SEED=20151225u -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET-C: L3XBC map frozen; DEM-band triangular/hex refill only (N0 seed substrate).
br2_bpm_l1net_c: proto_br2_bpm_l1net_c
proto_br2_bpm_l1net_c: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_C -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET-C2: same as C, polar rows at y=+/-(Rd-R); new OUT dir.
br2_bpm_l1net_c2: proto_br2_bpm_l1net_c2
proto_br2_bpm_l1net_c2: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_C2 -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET-Q1: local Q(phi+hop2) P20 near-equal-R swaps; writes Result/BR2_BPM_L1NET_Q1B.
br2_bpm_l1net_q1: proto_br2_bpm_l1net_q1
proto_br2_bpm_l1net_q1: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_Q1 -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET-Q2: P20 weak soft-sphere relax + hard projection; OUT=Q2.
br2_bpm_l1net_q2: proto_br2_bpm_l1net_q2
proto_br2_bpm_l1net_q2: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_Q2 -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# L1NET-V: O'Hern cavity-aware densify fill (sample R from dist + local relax).
br2_bpm_l1net_v: proto_br2_bpm_l1net_v
proto_br2_bpm_l1net_v: $(BR2_BPM_N0_SRC)
	$(CC) $(CFLAGS) -DBR2_BPM_L3PFB -DBR2_BPM_L3XBC -DBR2_BPM_L1NET_V -o $@ $(BR2_BPM_N0_SRC) $(LDFLAGS)

# TOPO A-1: rcut/sp=1.05, drop 45deg diagonal FF. Does NOT overwrite G0_F or geom A1.
br2_g0_topo_a1: proto_br2_g0_topo_a1
proto_br2_g0_topo_a1: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_TOPO_A1 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# LOAD B-1: A-1 packing/rcut; equal-share plate P on outer-row DEM (SHARE_H=R).
# Does NOT overwrite G0_F / TOPO_A1 / TOPO_A2.
br2_g0_load_b1: proto_br2_g0_load_b1
proto_br2_g0_load_b1: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_TOPO_A1 -DBR2_G0_LOAD_B1 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# TOPO A-3: A-1 packing/rcut; extra polar inward diag FF |y|>=0.038. No hex.
br2_g0_topo_a3: proto_br2_g0_topo_a3
proto_br2_g0_topo_a3: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_TOPO_A1 -DBR2_G0_TOPO_A3 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# TOPO A-2: keep A-1 rcut; polar DEM band SC -> hex (same R). Does NOT overwrite G0_F / TOPO_A1 / geom A1.
br2_g0_topo_a2: proto_br2_g0_topo_a2
proto_br2_g0_topo_a2: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_TOPO_A2 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# Experiment B (Plate A/B): DEM envelope seat + fixed bottom �?Result/BR2_G0_P1
# Does NOT replace default br2_g0_f / Result/BR2_G0_F.
br2_g0_p1: proto_br2_g0_p1
proto_br2_g0_p1: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_PLATE_B -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# P2 Classical Brazilian: geometry ±Rd + contact arc α (deg); OUT=Result/BR2_G0_P2_a{α}
# Does NOT overwrite G0_F / G0_P1. Scan: a10, a20, a25.
br2_g0_p2: proto_br2_g0_p2_a10 proto_br2_g0_p2_a20 proto_br2_g0_p2_a25
proto_br2_g0_p2_a10: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=10 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)
proto_br2_g0_p2_a20: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=20 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)
proto_br2_g0_p2_a25: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=25 -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# L2-B: P2 pure elastic (α=20), immortal bonds �?Result/BR2_G0_P2_a20_elastic
br2_p2_l2b: proto_br2_p2_l2b_a20
proto_br2_p2_l2b_a20: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=20 -DBR2_P2_L2B -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

# P2 bottom fixed A/B (α=20): top -U_MAX, bottom u=0 �?Result/BR2_G0_P2_a20_botfixed
br2_p2_botfixed: proto_br2_p2_a20_botfixed
proto_br2_p2_a20_botfixed: $(BR2_G0_F_SRC)
	$(CC) $(CFLAGS) -DBR2_PACK_ADR024_G0 -DBR2_G0_P2 -DBR2_P2_ALPHA_DEG=20 -DBR2_P2_BOTFIXED -o $@ $(BR2_G0_F_SRC) $(LDFLAGS)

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

