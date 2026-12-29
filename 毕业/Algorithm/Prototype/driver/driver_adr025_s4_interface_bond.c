/*
 * ADR025 Stage-4 — InterfaceBond (S2)
 *
 * Build on Stage-3 strip pack + Proxy Layer:
 *   bond_search_interface (PROXY–FREE only, A=proxy B=free)
 *   bond_create + spring force + optional Ft break
 *
 * Gates:
 *   IB1: n_iface > 0; every bond is PROXY–FREE; A=proxy B=free
 *   IB2: rest ≈ zero Fn (max |Fn| < tol * kn * R)
 *   IB3: action-reaction after free stretch (|sum F_all| small)
 *   IB4: force maps to FEM nodes (sum node F equals sum proxy bond F after map)
 *   IB5: optional break — Ft set, stretch beyond, n_new_break >= 1
 *
 * Result/ADR025_S4/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"

#define OUT_DIR    "Result/ADR025_S4"
#define MSH_PATH   "gmsh/brazilian/disk_br15.msh"
#define RD_META    0.050
#define SPACING    0.005
#define R_SPHERE   (0.5 * SPACING)
#define BAND_HALF  0.0125
#define IFACE_HALF (0.5 * SPACING)
#define SHELL_W    SPACING
#define E_MOD      60.0e9
#define STRETCH_U  2.0e-4
#define BREAK_U    5.0e-4

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR025_S4 mkdir Result\\ADR025_S4");
    system("if not exist Result\\ADR025_S4\\report mkdir Result\\ADR025_S4\\report");
    system("if not exist Result\\ADR025_S4\\events mkdir Result\\ADR025_S4\\events");
    system("if not exist Result\\ADR025_S4\\curve mkdir Result\\ADR025_S4\\curve");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/events " OUT_DIR "/curve");
#endif
}

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void sum_sphere_force_modes(double *px, double *py, double *pz,
                                   double *fx, double *fy, double *fz)
{
    int i;
    *px = *py = *pz = *fx = *fy = *fz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) {
            *px += sphere_fx[i]; *py += sphere_fy[i]; *pz += sphere_fz[i];
        } else if (sphere_motion_mode[i] == MOTION_FREE) {
            *fx += sphere_fx[i]; *fy += sphere_fy[i]; *fz += sphere_fz[i];
        }
    }
}

static void sum_node_force(double *sx, double *sy, double *sz)
{
    int i;
    *sx = *sy = *sz = 0.0;
    for (i = 0; i < node_num; ++i) {
        *sx += node_fx[i];
        *sy += node_fy[i];
        *sz += node_fz[i];
    }
}

static double max_abs_fn_active(void)
{
    int b;
    double m = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        if (fabs(bond_fn[b]) > m) m = fabs(bond_fn[b]);
    }
    return m;
}

static int count_active(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_ACTIVE) n++;
    return n;
}

static int verify_iface_topology(int *n_bad_pair)
{
    int b, bad = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        if (sphere_motion_mode[a] != MOTION_PROXY ||
            sphere_motion_mode[c] != MOTION_FREE)
            bad++;
    }
    if (n_bad_pair) *n_bad_pair = bad;
    return bad == 0;
}

static void set_all_bond_kn(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
}

static void set_all_bond_ft(double ft)
{
    int b;
    for (b = 0; b < bond_num; ++b)
        bond_ft[b] = ft;
}

/* Rigid-shift all FREE along +y (band is vertical, normal x) */
static void shift_free(double duy)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_y[i] += duy;
    }
}

int main(void)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    int *tet_phys = NULL;
    int n_proxy = 0, n_free = 0, n_orphan = 0;
    int keep_bits, n_topo_bad = 0;
    int pass_ib1 = 1, pass_ib2 = 1, pass_ib3 = 1, pass_ib4 = 1, pass_ib5 = 1;
    int pass, n_break = 0, active0, active1;
    double kn, max_fn0, max_fn1;
    double spx, spy, spz, sfx, sfy, sfz;
    double snx, sny, snz, react_err, fn_scale;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    FILE *ev, *csv;

    printf("[ADR025-S4] InterfaceBond | PROXY–FREE spring + break smoke\n");
    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_Rd = RD_META;
    gcfg.meta_thickness = SPACING;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_brazilian_strip(&gctx, BAND_HALF, IFACE_HALF, &mask) != 0 ||
        sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    keep_bits = (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE);
    if (sphere_clip_to_mask(&mask, keep_bits) != 0) {
        free(tet_phys); prototype_finalize(); return 2;
    }
    particle_pack_verify(&prep, 1.0e-12);

    proto_sphere_radius = R_SPHERE;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;

    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_apply_proxy_layer_from_mask(&mask, SHELL_W,
                                           &n_proxy, &n_free, &n_orphan) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    bond_num = 0;
    if (bond_search_interface() != 0 || bond_create() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    kn = E_MOD * SPACING;
    set_all_bond_kn(kn);
    set_all_bond_ft(0.0); /* immortal first */

    /* IB1 topology */
    if (bond_num <= 0 || !verify_iface_topology(&n_topo_bad))
        pass_ib1 = 0;

    /* IB2 rest force */
    clear_sphere_force();
    bond_compute_force();
    max_fn0 = max_abs_fn_active();
    fn_scale = kn * R_SPHERE + 1.0e-30;
    if (max_fn0 > 1.0e-6 * fn_scale) pass_ib2 = 0;

    /* IB3 stretch FREE, action-reaction on spheres */
    shift_free(STRETCH_U);
    clear_sphere_force();
    bond_compute_force();
    max_fn1 = max_abs_fn_active();
    sum_sphere_force_modes(&spx, &spy, &spz, &sfx, &sfy, &sfz);
    {
        double rx = spx + sfx, ry = spy + sfy, rz = spz + sfz;
        double s = fabs(spx) + fabs(spy) + fabs(spz) +
                   fabs(sfx) + fabs(sfy) + fabs(sfz) + 1.0e-30;
        react_err = (fabs(rx) + fabs(ry) + fabs(rz)) / s;
        if (react_err > 1.0e-9 || max_fn1 < 1.0e-12) pass_ib3 = 0;
        if (!isfinite(react_err) || !isfinite(max_fn1)) pass_ib3 = 0;
    }

    /* IB4 map proxy forces (already on sphere_f) to FEM nodes */
    clear_node_force();
    force_mapping_proxy_to_tet();
    sum_node_force(&snx, &sny, &snz);
    {
        double ex = fabs(snx - spx) + fabs(sny - spy) + fabs(snz - spz);
        double sc = fabs(spx) + fabs(spy) + fabs(spz) + 1.0e-30;
        if (ex / sc > 1.0e-9) pass_ib4 = 0;
    }

    /* IB5 break: set Ft below current Fn by enlarging stretch */
    active0 = count_active();
    set_all_bond_ft(0.5 * max_fn1); /* half of current tension if >0 */
    if (max_fn1 < 1.0e-12) {
        /* ensure tension */
        shift_free(BREAK_U);
        clear_sphere_force();
        bond_compute_force();
        max_fn1 = max_abs_fn_active();
        set_all_bond_ft(0.5 * max_fn1);
    }
    n_break = bond_check_break(1);
    active1 = count_active();
    if (n_break <= 0 || active1 >= active0) pass_ib5 = 0;

    pass = pass_ib1 && pass_ib2 && pass_ib3 && pass_ib4 && pass_ib5;

    csv = fopen(OUT_DIR "/curve/iface_bonds.csv", "w");
    if (csv) {
        int b;
        fprintf(csv, "id,A_proxy,B_free,L0,kn,active,fn\n");
        for (b = 0; b < bond_num; ++b)
            fprintf(csv, "%d,%d,%d,%.8e,%.8e,%d,%.8e\n",
                    b, bond_sphereA[b], bond_sphereB[b],
                    bond_L0[b], bond_kn[b], bond_active[b], bond_fn[b]);
        fclose(csv);
    }
    ev = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (ev) {
        int b;
        fprintf(ev, "bond_id,break_step,break_force,A,B\n");
        for (b = 0; b < bond_num; ++b) {
            if (bond_active[b] != BOND_BROKEN) continue;
            fprintf(ev, "%d,%d,%.8e,%d,%d\n",
                    b, bond_break_step[b], bond_break_force[b],
                    bond_sphereA[b], bond_sphereB[b]);
        }
        fclose(ev);
    }

    {
        FILE *rep = fopen(OUT_DIR "/report/S4_Report.md", "w");
        if (rep) {
            fprintf(rep, "# ADR025 Stage 4 — InterfaceBond (S2)\n\n");
            fprintf(rep, "Uses existing `bond_search_interface` + `bond_compute_force` + `bond_check_break`.\n\n");
            fprintf(rep, "## Setup\n\n");
            fprintf(rep, "| Item | Value |\n|------|------:|\n");
            fprintf(rep, "| spheres | %d |\n", sphere_num);
            fprintf(rep, "| proxy / free | %d / %d |\n", n_proxy, n_free);
            fprintf(rep, "| n_iface bonds | %d |\n", bond_num);
            fprintf(rep, "| kn | %.3e |\n", kn);
            fprintf(rep, "| rcut | %.6e |\n", proto_bond_rcut);
            fprintf(rep, "| topo bad pairs | %d |\n", n_topo_bad);
            fprintf(rep, "| max \\|Fn\\| rest | %.3e |\n", max_fn0);
            fprintf(rep, "| max \\|Fn\\| stretch | %.3e |\n", max_fn1);
            fprintf(rep, "| react_err | %.3e |\n", react_err);
            fprintf(rep, "| new breaks | %d |\n", n_break);
            fprintf(rep, "| active %d → %d |\n\n", active0, active1);

            fprintf(rep, "## Gates\n\n");
            fprintf(rep, "| Gate | Meaning | Result |\n|------|---------|--------|\n");
            fprintf(rep, "| IB1 | iface bonds, PROXY–FREE topology | **%s** |\n",
                    pass_ib1 ? "PASS" : "FAIL");
            fprintf(rep, "| IB2 | rest near-zero Fn | **%s** |\n",
                    pass_ib2 ? "PASS" : "FAIL");
            fprintf(rep, "| IB3 | stretch load + action-reaction | **%s** |\n",
                    pass_ib3 ? "PASS" : "FAIL");
            fprintf(rep, "| IB4 | map proxy F to FEM nodes | **%s** |\n",
                    pass_ib4 ? "PASS" : "FAIL");
            fprintf(rep, "| IB5 | break activity under Ft | **%s** |\n",
                    pass_ib5 ? "PASS" : "FAIL");
            fprintf(rep, "\n**Stage 4: %s**\n", pass ? "PASS" : "FAIL");
            fprintf(rep, "\nNext: Stage 5 fill local DEM denser / Stage 6 loading (S3/S4/S6).\n");
            fclose(rep);
        }
    }

    {
        FILE *t = fopen(OUT_DIR "/report/report.txt", "w");
        if (t) {
            fprintf(t, "ADR025-S4 Stage4=%s IB1=%s IB2=%s IB3=%s IB4=%s IB5=%s\n",
                    pass ? "PASS" : "FAIL",
                    pass_ib1 ? "PASS" : "FAIL",
                    pass_ib2 ? "PASS" : "FAIL",
                    pass_ib3 ? "PASS" : "FAIL",
                    pass_ib4 ? "PASS" : "FAIL",
                    pass_ib5 ? "PASS" : "FAIL");
            fprintf(t, "iface=%d breaks=%d maxFn_stretch=%.6e react_err=%.3e\n",
                    bond_num, n_break, max_fn1, react_err);
            fclose(t);
        }
        FILE *g = fopen(OUT_DIR "/report/s4_gates.csv", "w");
        if (g) {
            fprintf(g, "gate,value,status\n");
            fprintf(g, "IB1_n_iface,%d,%s\n", bond_num, pass_ib1 ? "PASS" : "FAIL");
            fprintf(g, "IB2_max_fn_rest,%.16e,%s\n", max_fn0, pass_ib2 ? "PASS" : "FAIL");
            fprintf(g, "IB3_react_err,%.16e,%s\n", react_err, pass_ib3 ? "PASS" : "FAIL");
            fprintf(g, "IB4_map,1,%s\n", pass_ib4 ? "PASS" : "FAIL");
            fprintf(g, "IB5_breaks,%d,%s\n", n_break, pass_ib5 ? "PASS" : "FAIL");
            fprintf(g, "stage4,%d,%s\n", pass, pass ? "PASS" : "FAIL");
            fclose(g);
        }
    }

    printf("[ADR025-S4] IB1=%s IB2=%s IB3=%s IB4=%s IB5=%s | iface=%d breaks=%d → %s\n",
           pass_ib1 ? "PASS" : "FAIL",
           pass_ib2 ? "PASS" : "FAIL",
           pass_ib3 ? "PASS" : "FAIL",
           pass_ib4 ? "PASS" : "FAIL",
           pass_ib5 ? "PASS" : "FAIL",
           bond_num, n_break, pass ? "PASS" : "FAIL");

    free(tet_phys);
    prototype_finalize();
    return pass ? 0 : 1;
}
