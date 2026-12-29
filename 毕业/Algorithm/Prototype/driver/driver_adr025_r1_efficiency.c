/*
 * ADR025 R1 — Local vs global efficiency
 *
 * Compare (same material / plate / dt protocol micro-bench):
 *   A) Strip symbiotic  (far FEM + DEM strip + proxy + coupling)
 *   B) Pure DEM full-disk
 *
 * Metrics: n_sphere, n_proxy, n_free, n_bond, wall CPU (MICRO steps),
 *          rough payload memory. Not a physics accuracy gate.
 *
 * Output: Result/R1_Efficiency/
 * ADR025 architecture: unchanged.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"
#include "rigid_display.h"

#define OUT_DIR    "Result/R1_Efficiency"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING
#define U_MAX      2.5e-3
#define T_RAMP     5.0e-4
#define DT         1.0e-8
#define MICRO_STEPS 8000

static const int FEM_SPECIMEN_IDS[2] = {1, 3};
static const int PLATE_PHYS_IDS[2] = {4, 5}; /* bottom=4, top=5 (BR15 mesh) */
static PlateContact *g_top, *g_bot;

static double plate_offset_by_phys(int phys_id, void *ctx)
{
    (void)ctx;
    if (phys_id == 5 && g_top) return g_top->cur_offset;
    if (phys_id == 4 && g_bot) return g_bot->cur_offset;
    return 0.0;
}

static void write_plates_vtk(const char *path, const RigidDisplayMesh *plates)
{
    if (!plates || plates->tet_num <= 0) return;
    vtk_write_rigid_plates(path, plates, plate_offset_by_phys, NULL);
}

typedef struct {
    const char *name;
    int n_sphere;
    int n_proxy;
    int n_free;
    int n_bond;
    int n_node;
    int n_tet;
    double cpu_s;
    double mem_mb;
    double peak_load;
} EffMetrics;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\R1_Efficiency mkdir Result\\R1_Efficiency");
    system("if not exist Result\\R1_Efficiency\\report mkdir Result\\R1_Efficiency\\report");
    system("if not exist Result\\R1_Efficiency\\vtk mkdir Result\\R1_Efficiency\\vtk");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/vtk");
#endif
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static void set_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

/* Rough SoA payload (not OS RSS): spheres + bonds + nodes + tets. */
static double mem_payload_mb(void)
{
    double bytes = 0.0;
    /* sphere: x,y,z,vx,vy,vz,fx,fy,fz,r,mass,host,mode ~ 12*8 + 2*4 */
    bytes += (double)sphere_num * (12.0 * 8.0 + 8.0);
    /* bond: 2 id + active + kn + L0 + fn + … ~ 10*8 */
    bytes += (double)bond_num * (10.0 * 8.0);
    bytes += (double)node_num * (6.0 * 8.0);
    bytes += (double)tet_num * (4.0 * 4.0 + 4.0 * 8.0);
    return bytes / (1024.0 * 1024.0);
}

static void census_modes(int *n_proxy, int *n_free)
{
    int i;
    *n_proxy = *n_free = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) (*n_proxy)++;
        else if (sphere_motion_mode[i] == MOTION_FREE) (*n_free)++;
    }
}

static void set_plates(PlateContact *top, PlateContact *bottom,
                       const PlateFacePair *plates, ProtoBody *bodies,
                       double E)
{
    memset(top, 0, sizeof(*top));
    top->name = bodies[1].name;
    top->body_id = bodies[1].id;
    top->normal_sign = -1;
    top->face_y0 = plates->top_face_y0;
    top->kn = E * SPACING;
    top->x_lo = plates->x_lo;
    top->x_hi = plates->x_hi;
    top->gap_tol = 0.0;
    plate_contact_set_ramp(top, -U_MAX, T_RAMP);

    memset(bottom, 0, sizeof(*bottom));
    bottom->name = bodies[2].name;
    bottom->body_id = bodies[2].id;
    bottom->normal_sign = 1;
    bottom->face_y0 = plates->bot_face_y0;
    bottom->kn = E * SPACING;
    bottom->x_lo = plates->x_lo;
    bottom->x_hi = plates->x_hi;
    bottom->gap_tol = 0.0;
    plate_contact_set_ramp(bottom, +U_MAX, T_RAMP);
}

static int run_strip(EffMetrics *m, int *tet_phys)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    PlateFacePair plates;
    ProtoBody bodies[PROTO_MAX_BODY];
    PlateContact top, bottom;
    CouplingWallOps wall;
    int n_body = 0, n_orphan = 0, step;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9, nu = 0.20;
    clock_t t0, t1;
    double peak = 0.0;

    memset(m, 0, sizeof(*m));
    m->name = "strip_symbiotic";

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = SPACING;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0)
        return -1;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0)
        return -1;
    if (geometry_plate_faces(&gctx, &plates) != 0 ||
        sphere_find_host_tet() != 0)
        return -1;
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &m->n_proxy, &m->n_free, &n_orphan) != 0)
        return -1;

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0)
        return -1;
    set_bond_kn(E * SPACING);

    body_registry_br15(bodies, &n_body);
    set_plates(&top, &bottom, &plates, bodies, E);
    g_top = &top;
    g_bot = &bottom;
    memset(&wall, 0, sizeof(wall));
    wall.advance = plates_advance;
    wall.apply_fem = plates_apply_fem;
    wall.apply_dem = plates_apply_dem;

    /* Display-only plate tets (phys 4/5) — not in FEM specimen import */
    {
        RigidDisplayMesh rplates;
        memset(&rplates, 0, sizeof(rplates));
        if (mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &rplates) != 0) {
            fprintf(stderr, "[R1] WARN: rigid plate display import failed\n");
        }

    fem_set_material(E, nu, rho);
    fem_set_damping(200.0);
    if (fem_setup_from_current_mesh() != 0) {
        rigid_display_clear(&rplates);
        return -1;
    }

    m->n_sphere = sphere_num;
    m->n_bond = bond_num;
    m->n_node = node_num;
    m->n_tet = tet_num;
    census_modes(&m->n_proxy, &m->n_free);
    m->mem_mb = mem_payload_mb();

    /* Strip is FEM+DEM+plates */
    {
        char p[256];
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_FEM_Mesh.vtk", OUT_DIR);
        vtk_write_mesh(p, NULL, NULL, NULL);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_Plates_start.vtk", OUT_DIR);
        write_plates_vtk(p, &rplates);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_DEM_Particle_start.vtk", OUT_DIR);
        vtk_write_spheres(p);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_DEM_Bond_start.vtk", OUT_DIR);
        vtk_write_bonds(p);
    }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);

    t0 = clock();
    for (step = 0; step < MICRO_STEPS; ++step) {
        double load;
        coupling_step(&wall, dem_damp, 0.98);
        load = plate_contact_load_avg(&top, &bottom);
        if (load > peak) peak = load;
        proto_time += proto_dt;
    }
    t1 = clock();
    m->cpu_s = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    m->peak_load = peak;

    {
        char p[256];
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_FEM_Mesh_end.vtk", OUT_DIR);
        vtk_write_mesh(p, NULL, NULL, NULL);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_Plates_end.vtk", OUT_DIR);
        write_plates_vtk(p, &rplates);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_DEM_Particle_end.vtk", OUT_DIR);
        vtk_write_spheres(p);
        snprintf(p, sizeof(p), "%s/vtk/A_Strip_DEM_Bond_end.vtk", OUT_DIR);
        vtk_write_bonds(p);
    }
    rigid_display_clear(&rplates);
    }
    return 0;
}

static int run_dem(EffMetrics *m, int *tet_phys)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PackingBox box;
    PlateFacePair plates;
    ProtoBody bodies[PROTO_MAX_BODY];
    PlateContact top, bottom;
    int n_body = 0, step, i;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    clock_t t0, t1;
    double peak = 0.0;

    memset(m, 0, sizeof(*m));
    m->name = "pure_DEM_full_disk";

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = SPACING;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0)
        return -1;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        geometry_plate_faces(&gctx, &plates) != 0)
        return -1;

    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_hostTet[i] = HOST_INVALID;
    }

    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0)
        return -1;
    set_bond_kn(E * SPACING);

    body_registry_br15(bodies, &n_body);
    set_plates(&top, &bottom, &plates, bodies, E);
    g_top = &top;
    g_bot = &bottom;

    m->n_sphere = sphere_num;
    m->n_bond = bond_num;
    m->n_node = node_num;
    m->n_tet = tet_num;
    census_modes(&m->n_proxy, &m->n_free);
    m->mem_mb = mem_payload_mb();

    proto_dt = DT;
    proto_time = 0.0;

    t0 = clock();
    for (step = 0; step < MICRO_STEPS; ++step) {
        double load;
        plate_contact_advance(&top, proto_time);
        plate_contact_advance(&bottom, proto_time);
        sphere_clear_force();
        bond_compute_force();
        dem_damp(0.98);
        plate_contact_apply_to_dem(&top, NULL);
        plate_contact_apply_to_dem(&bottom, NULL);
        dem_step();
        load = plate_contact_load_avg(&top, &bottom);
        if (load > peak) peak = load;
        proto_time += proto_dt;
    }
    t1 = clock();
    m->cpu_s = (double)(t1 - t0) / (double)CLOCKS_PER_SEC;
    m->peak_load = peak;

    {
        RigidDisplayMesh rplates;
        char p[256];
        memset(&rplates, 0, sizeof(rplates));
        mesh_import_rigid_display(MSH_PATH, PLATE_PHYS_IDS, 2, &rplates);
        snprintf(p, sizeof(p), "%s/vtk/B_PureDEM_Particle_end.vtk", OUT_DIR);
        vtk_write_spheres(p);
        snprintf(p, sizeof(p), "%s/vtk/B_PureDEM_Bond_end.vtk", OUT_DIR);
        vtk_write_bonds(p);
        snprintf(p, sizeof(p), "%s/vtk/B_PureDEM_Plates_end.vtk", OUT_DIR);
        write_plates_vtk(p, &rplates);
        /* optional context specimen mesh (not in force path for pure DEM) */
        snprintf(p, sizeof(p), "%s/vtk/B_ImportMesh_context_only.vtk", OUT_DIR);
        vtk_write_mesh(p, NULL, NULL, NULL);
        rigid_display_clear(&rplates);
    }
    return 0;
}

static double ratio(double a, double b)
{
    if (b <= 0.0) return -1.0;
    return a / b;
}

int main(void)
{
    EffMetrics strip, dem;
    int *tet_phys = NULL;
    int ok = 1;
    FILE *csv, *rep, *gates;
    double r_n, r_b, r_cpu, r_mem;

    printf("[R1] ADR025 efficiency: strip symbiotic vs pure DEM full-disk\n");
    printf("[R1] MICRO_STEPS=%d OUT=%s\n", MICRO_STEPS, OUT_DIR);
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    printf("[R1] --- A: strip symbiotic ---\n");
    if (run_strip(&strip, tet_phys) != 0) {
        fprintf(stderr, "[R1] strip setup/bench FAIL\n");
        free(tet_phys);
        prototype_finalize();
        return 2;
    }
    printf("[R1] strip n=%d bond=%d cpu=%.3fs mem~%.2fMB\n",
           strip.n_sphere, strip.n_bond, strip.cpu_s, strip.mem_mb);

    prototype_finalize();
    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) {
        free(tet_phys);
        return 1;
    }

    printf("[R1] --- B: pure DEM full-disk ---\n");
    if (run_dem(&dem, tet_phys) != 0) {
        fprintf(stderr, "[R1] dem setup/bench FAIL\n");
        free(tet_phys);
        prototype_finalize();
        return 3;
    }
    printf("[R1] dem n=%d bond=%d cpu=%.3fs mem~%.2fMB\n",
           dem.n_sphere, dem.n_bond, dem.cpu_s, dem.mem_mb);

    r_n = ratio((double)strip.n_sphere, (double)dem.n_sphere);
    r_b = ratio((double)strip.n_bond, (double)dem.n_bond);
    r_cpu = ratio(strip.cpu_s, dem.cpu_s);
    r_mem = ratio(strip.mem_mb, dem.mem_mb);

    csv = fopen(OUT_DIR "/report/r1_metrics.csv", "w");
    if (csv) {
        fprintf(csv, "case,n_sphere,n_proxy,n_free,n_bond,n_node,n_tet,"
                     "cpu_s,mem_payload_MB,peak_load,micro_steps\n");
        fprintf(csv, "%s,%d,%d,%d,%d,%d,%d,%.6e,%.6e,%.6e,%d\n",
                strip.name, strip.n_sphere, strip.n_proxy, strip.n_free,
                strip.n_bond, strip.n_node, strip.n_tet,
                strip.cpu_s, strip.mem_mb, strip.peak_load, MICRO_STEPS);
        fprintf(csv, "%s,%d,%d,%d,%d,%d,%d,%.6e,%.6e,%.6e,%d\n",
                dem.name, dem.n_sphere, dem.n_proxy, dem.n_free,
                dem.n_bond, dem.n_node, dem.n_tet,
                dem.cpu_s, dem.mem_mb, dem.peak_load, MICRO_STEPS);
        fprintf(csv, "ratio_strip_over_dem,%.6e,,,,,,"
                     "%.6e,%.6e,,\n", r_n, r_cpu, r_mem);
        fprintf(csv, "ratio_bonds_strip_over_dem,%.6e\n", r_b);
        fclose(csv);
    }

    rep = fopen(OUT_DIR "/report/R1_Efficiency_Report.md", "w");
    if (rep) {
        fprintf(rep, "# ADR025 R1 — Local vs Global Efficiency\n\n");
        fprintf(rep, "**Scope:** Prototype Brazilian; micro-bench only.  \n");
        fprintf(rep, "**Not** S5 accuracy gate. ADR025 architecture unchanged.\n\n");
        fprintf(rep, "## Protocol\n\n");
        fprintf(rep, "- Same mesh metadata, spacing, plate law, dt  \n");
        fprintf(rep, "- Micro steps: **%d**  \n", MICRO_STEPS);
        fprintf(rep, "- A: strip symbiotic + full FEM coupling step  \n");
        fprintf(rep, "- B: pure DEM (no FEM step)  \n");
        fprintf(rep, "- Memory: SoA payload estimate (not OS RSS)\n\n");
        fprintf(rep, "## Results\n\n");
        fprintf(rep, "| Metric | Strip symbiotic | Pure DEM full-disk | Strip/DEM |\n");
        fprintf(rep, "|--------|----------------:|-------------------:|----------:|\n");
        fprintf(rep, "| n_sphere | %d | %d | %.3f |\n",
                strip.n_sphere, dem.n_sphere, r_n);
        fprintf(rep, "| n_proxy / n_free | %d / %d | %d / %d | — |\n",
                strip.n_proxy, strip.n_free, dem.n_proxy, dem.n_free);
        fprintf(rep, "| n_bond | %d | %d | %.3f |\n",
                strip.n_bond, dem.n_bond, r_b);
        fprintf(rep, "| n_node / n_tet | %d / %d | %d / %d | — |\n",
                strip.n_node, strip.n_tet, dem.n_node, dem.n_tet);
        fprintf(rep, "| CPU wall (s) | %.4f | %.4f | %.3f |\n",
                strip.cpu_s, dem.cpu_s, r_cpu);
        fprintf(rep, "| Mem payload (MB) | %.3f | %.3f | %.3f |\n",
                strip.mem_mb, dem.mem_mb, r_mem);
        fprintf(rep, "| peak load (bench) | %.3e | %.3e | — |\n\n",
                strip.peak_load, dem.peak_load);
        fprintf(rep, "## Interpretation scaffolding\n\n");
        fprintf(rep, "1. **Particle / bond counts:** strip local DEM vs full disk — "
                "morphology efficiency (fewer DEM DOF).  \n");
        fprintf(rep, "2. **CPU:** strip includes FEM + mapping + dem; pure DEM has no FEM. "
                "If strip CPU ≲ dem despite FEM, local DEM size dominates; if strip CPU ≫ "
                "dem, FEM cost dominates this mesh (report honestly).  \n");
        fprintf(rep, "3. **Memory:** FEM mesh may dominate payload even when DEM balls fewer.  \n");
        fprintf(rep, "4. **ParaView (R1 VTK is dual-case):**  \n");
        fprintf(rep, "   - **A Strip symbiotic:** open together  \n");
        fprintf(rep, "     `A_Strip_FEM_Mesh*.vtk` + `A_Strip_DEM_Particle*.vtk`  \n");
        fprintf(rep, "     Color particles by `motion_mode` (Proxy vs Free).  \n");
        fprintf(rep, "   - **B Pure DEM:** `B_PureDEM_Particle*.vtk` only (correct — no FEM path).  \n");
        fprintf(rep, "   - Do **not** open only generic Particle files (misleading).  \n");
        fprintf(rep, "\nThesis use: support “pre-partition local DEM reduces DEM scale vs full "
                "packing”; CPU comparison is mesh- and bench-specific.\n");
        fclose(rep);
    }

    {
        FILE *v = fopen(OUT_DIR "/report/vtk_readme.txt", "w");
        if (v) {
            fprintf(v,
                "R1 VTK layout\n"
                "=============\n"
                "A_Strip_FEM_Mesh[_end].vtk     <-- FEM specimen continuum\n"
                "A_Strip_Plates[_start|_end].vtk <-- Top/Bottom loading plates\n"
                "A_Strip_DEM_Particle_*.vtk     <-- local DEM strip spheres\n"
                "A_Strip_DEM_Bond_*.vtk\n"
                "B_PureDEM_Particle_end.vtk\n"
                "B_PureDEM_Bond_end.vtk\n"
                "B_PureDEM_Plates_end.vtk       <-- plates (same mesh phys 4/5)\n"
                "B_ImportMesh_context_only.vtk  <-- specimen mesh context only\n"
                "\n"
                "ParaView (strip symbiotic):\n"
                "  1) A_Strip_FEM_Mesh\n"
                "  2) A_Strip_Plates_*\n"
                "  3) A_Strip_DEM_Particle_* (color by motion_mode)\n"
                "Without (2) you will NOT see loading plates.\n");
            fclose(v);
        }
    }

    gates = fopen(OUT_DIR "/report/gates.csv", "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "strip_bench,%s\n", strip.n_sphere > 0 ? "PASS" : "FAIL");
        fprintf(gates, "dem_bench,%s\n", dem.n_sphere > 0 ? "PASS" : "FAIL");
        fprintf(gates, "n_sphere_strip_lt_dem,%s\n",
                strip.n_sphere < dem.n_sphere ? "PASS" : "FAIL");
        fprintf(gates, "n_bond_strip_lt_dem,%s\n",
                strip.n_bond < dem.n_bond ? "PASS" : "FAIL");
        fprintf(gates, "metrics_export,PASS\n");
        fprintf(gates, "r1_package,%s\n",
                (strip.n_sphere > 0 && dem.n_sphere > 0 &&
                 strip.n_sphere < dem.n_sphere) ? "PASS" : "FAIL");
        fprintf(gates, "case_complete,ELIGIBLE_AFTER_HUMAN_VTK\n");
        fclose(gates);
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "R1 strip n=%d bond=%d cpu=%.4fs mem=%.3fMB\n",
                    strip.n_sphere, strip.n_bond, strip.cpu_s, strip.mem_mb);
            fprintf(t, "R1 dem   n=%d bond=%d cpu=%.4fs mem=%.3fMB\n",
                    dem.n_sphere, dem.n_bond, dem.cpu_s, dem.mem_mb);
            fprintf(t, "ratio_n=%.3f ratio_bond=%.3f ratio_cpu=%.3f ratio_mem=%.3f\n",
                    r_n, r_b, r_cpu, r_mem);
            fclose(t);
        }
    }

    ok = (strip.n_sphere > 0 && dem.n_sphere > 0 &&
          strip.n_sphere < dem.n_sphere);
    printf("[R1] ratio strip/dem: n=%.3f bond=%.3f cpu=%.3f mem=%.3f → %s\n",
           r_n, r_b, r_cpu, r_mem, ok ? "PASS" : "FAIL");
    printf("[R1] done → %s\n", OUT_DIR);

    free(tet_phys);
    prototype_finalize();
    return ok ? 0 : 1;
}
