/*
 * BR1.5 Phase 2 — Plate–Specimen Contact (ADR014)
 *
 * Geometry: Rigid Plate → Contact → FEM/DEM surface → PF → DEM → PF → FEM
 *
 * Formal acceptance = transmission chain (not contact counts):
 *   PF_force != 0, reaction balance residual < 5%, no DEM rigid drift.
 * Contact→FEM / Contact→DEM kept as Geometry Probe only.
 *
 * Visualization: continuous VTK series. Plates have no spheres.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define THETA_C_DEG 25.0
#define PLATE_GAP   1.0e-4
#define PLATE_H     0.010
#define PLATE_T     0.005

#define DT          1.0e-8
#define T_RAMP      5.0e-4
#define MAX_STEPS   80000
#define VTK_EVERY   2000
#define SAMPLE_EVERY 2000

/* Phase 2 formal tolerances (frozen). */
#define RESIDUAL_TOL_P2 0.05
#define PF_FORCE_TOL    1.0e-3
#define DRIFT_SPAN_TOL  1.0e-10
#define PLATE_FORCE_MIN 1.0e-6

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR  "Result/BR1_5"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_y0 = NULL;

static PlateContact *g_top = NULL;
static PlateContact *g_bot = NULL;
static PlateContactPairs g_pairs;

typedef struct {
    double plate_Fz;       /* 0.5*(R_top+R_bot), sum|F| magnitudes */
    double contact_Fz;     /* = plate_Fz (partition sum) */
    double contact_fem_Fz;
    double contact_dem_Fz;
    double pf_Fz;          /* sum |bond_fn| over PF */
    double pf_Fn;          /* same (normal-only bonds) */
    double pf_Ft;          /* sum |bond_fs| over PF (0 in v1) */
    double dem_internal_Fz;/* sum |bond_fn| over FF */
    double fem_map_Fz;     /* sum |fy| on PROXY after bond (maps to FEM) */
    double residual_balance; /* |R_top-R_bot|/max(R,*) */
    double residual_partition; /* |plate-(fem_c+dem_c)|/plate (~0) */
    double u_dem_span;     /* max(uy)-min(uy) FREE */
    double v_dem_max;      /* max |vy| FREE */
    int n_pf, n_ff;
} ForceChainSnap;

static int bond_is_pf(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    return (ma == MOTION_PROXY && mb == MOTION_FREE) ||
           (ma == MOTION_FREE && mb == MOTION_PROXY);
}

static int bond_is_ff(int b)
{
    int a = bond_sphereA[b], c = bond_sphereB[b];
    return sphere_motion_mode[a] == MOTION_FREE &&
           sphere_motion_mode[c] == MOTION_FREE;
}

static void sample_force_chain(ForceChainSnap *s, const PlateContact *top,
                               const PlateContact *bot)
{
    int b, i, first = 1;
    double R_top, R_bot, denom;
    double uy_min = 0.0, uy_max = 0.0, vmax = 0.0;

    memset(s, 0, sizeof(*s));
    R_top = top->reaction_fem + top->reaction_dem;
    R_bot = bot->reaction_fem + bot->reaction_dem;
    s->contact_fem_Fz = top->reaction_fem + bot->reaction_fem;
    s->contact_dem_Fz = top->reaction_dem + bot->reaction_dem;
    s->plate_Fz = R_top + R_bot;
    s->contact_Fz = s->contact_fem_Fz + s->contact_dem_Fz;

    for (b = 0; b < bond_num; ++b) {
        double afn, afs;
        if (bond_active[b] != BOND_ACTIVE) continue;
        afn = fabs(bond_fn[b]);
        afs = fabs(bond_fs[b]);
        if (bond_is_pf(b)) {
            s->pf_Fz += afn;
            s->pf_Fn += afn;
            s->pf_Ft += afs;
            s->n_pf++;
        } else if (bond_is_ff(b)) {
            s->dem_internal_Fz += afn;
            s->n_ff++;
        }
    }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY)
            s->fem_map_Fz += fabs(sphere_fy[i]);
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        {
            double uy = sphere_y[i] - (s_y0 ? s_y0[i] : sphere_y[i]);
            double av = fabs(sphere_vy[i]);
            if (first) { uy_min = uy_max = uy; first = 0; }
            else {
                if (uy < uy_min) uy_min = uy;
                if (uy > uy_max) uy_max = uy;
            }
            if (av > vmax) vmax = av;
        }
    }
    s->u_dem_span = first ? 0.0 : (uy_max - uy_min);
    s->v_dem_max = vmax;

    denom = R_top > R_bot ? R_top : R_bot;
    if (denom < PLATE_FORCE_MIN) s->residual_balance = 0.0;
    else s->residual_balance = fabs(R_top - R_bot) / denom;

    if (s->plate_Fz < PLATE_FORCE_MIN) s->residual_partition = 0.0;
    else s->residual_partition =
        fabs(s->contact_Fz - (s->contact_fem_Fz + s->contact_dem_Fz)) /
        s->plate_Fz;
}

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
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                return -1;
            }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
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

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR1_5 mkdir Result\\BR1_5");
    system("if not exist Result\\BR1_5\\vtk mkdir Result\\BR1_5\\vtk");
    system("if not exist Result\\BR1_5\\vtk\\series mkdir Result\\BR1_5\\vtk\\series");
    system("if not exist Result\\BR1_5\\curve mkdir Result\\BR1_5\\curve");
#else
    system("mkdir -p Result/BR1_5/vtk/series Result/BR1_5/curve");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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

static void set_bond_kn_all(double kn)
{
    int i;
    for (i = 0; i < bond_num; ++i) {
        bond_kn[i] = kn;
        bond_ks[i] = 0.5 * kn;
    }
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, &g_pairs);
    plate_contact_apply_to_fem(g_bot, &g_pairs);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, &g_pairs);
    plate_contact_apply_to_dem(g_bot, &g_pairs);
}

static int write_plates_vtk(const char *path, const PlateContact *top,
                            const PlateContact *bot)
{
    FILE *fp;
    double yt0 = plate_contact_face_y(top);
    double yt1 = yt0 + PLATE_H;
    double yb1 = plate_contact_face_y(bot);
    double yb0 = yb1 - PLATE_H;
    double x0 = -RD, x1 = RD, z0 = 0.0, z1 = PLATE_T;
    int i;

    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nRigid plates (ADR014)\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS 16 double\n");
    /* top hex */
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yt0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yt0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yt0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yt0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yt1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yt1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yt1, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yt1, z1);
    /* bottom hex */
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yb0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yb0, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yb0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yb0, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yb1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yb1, z0);
    fprintf(fp, "%.8e %.8e %.8e\n", x1, yb1, z1);
    fprintf(fp, "%.8e %.8e %.8e\n", x0, yb1, z1);

    fprintf(fp, "CELLS 2 18\n");
    fprintf(fp, "8 0 1 2 3 4 5 6 7\n");
    fprintf(fp, "8 8 9 10 11 12 13 14 15\n");
    fprintf(fp, "CELL_TYPES 2\n12\n12\n"); /* VTK_HEXAHEDRON */
    fprintf(fp, "CELL_DATA 2\n");
    fprintf(fp, "SCALARS body_id int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "%d\n%d\n", top->body_id, bot->body_id);
    fprintf(fp, "SCALARS body_type int 1\nLOOKUP_TABLE default\n1\n1\n");
    (void)i;
    fclose(fp);
    return 0;
}

static int write_contacts_vtk(const char *path, const PlateContactPairs *pairs)
{
    FILE *fp;
    int i, n = pairs->n;

    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "# vtk DataFile Version 3.0\nPlate contact pairs\nASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    if (n < 1) {
        fprintf(fp, "POINTS 0 double\n");
        fprintf(fp, "CELLS 0 0\nCELL_TYPES 0\n");
        fclose(fp);
        return 0;
    }
    fprintf(fp, "POINTS %d double\n", n);
    for (i = 0; i < n; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", pairs->x[i], pairs->y[i], pairs->z[i]);
    fprintf(fp, "CELLS %d %d\n", n, n * 2);
    for (i = 0; i < n; ++i) fprintf(fp, "1 %d\n", i);
    fprintf(fp, "CELL_TYPES %d\n", n);
    for (i = 0; i < n; ++i) fprintf(fp, "1\n");
    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS contact_kind int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", pairs->kind[i]);
    fprintf(fp, "SCALARS plate_body int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < n; ++i) fprintf(fp, "%d\n", pairs->plate[i]);
    fprintf(fp, "COLOR_SCALARS rgb 3\n");
    for (i = 0; i < n; ++i) {
        if (pairs->kind[i] == 0)
            fprintf(fp, "0.1 0.4 1.0\n"); /* FEM blue */
        else
            fprintf(fp, "1.0 0.2 0.1\n"); /* DEM red */
    }
    fclose(fp);
    return 0;
}

static int write_frame(int frame, int step)
{
    char pm[256], ps[256], pp[256], pc[256];
    int rc = 0;
    (void)step;
    snprintf(pm, sizeof(pm), OUT_DIR "/vtk/series/mesh_%06d.vtk", frame);
    snprintf(ps, sizeof(ps), OUT_DIR "/vtk/series/spheres_%06d.vtk", frame);
    snprintf(pp, sizeof(pp), OUT_DIR "/vtk/series/plates_%06d.vtk", frame);
    snprintf(pc, sizeof(pc), OUT_DIR "/vtk/series/contacts_%06d.vtk", frame);
    rc |= vtk_write_mesh_region(pm, g_tet_phys, g_x0, g_y0, g_z0);
    rc |= vtk_write_spheres(ps);
    rc |= write_plates_vtk(pp, g_top, g_bot);
    rc |= write_contacts_vtk(pc, &g_pairs);
    return rc;
}

static void write_pvd(const char *name, const char *prefix, int n_frames)
{
    char path[256];
    FILE *fp;
    int f;
    snprintf(path, sizeof(path), OUT_DIR "/vtk/%s.pvd", name);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (f = 0; f < n_frames; ++f) {
        double t = (double)f * (double)VTK_EVERY * DT;
        fprintf(fp, "    <DataSet timestep=\"%.6e\" group=\"\" part=\"0\" "
                    "file=\"series/%s_%06d.vtk\"/>\n", t, prefix, f);
    }
    fprintf(fp, "  </Collection>\n</VTKFile>\n");
    fclose(fp);
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_plate = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    /* Close geo gap then apply small crush — flat platen starts at Rd+gap. */
    const double disp_close = PLATE_GAP + 2.0e-5;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    ForceChainSnap snap, snap_end;
    FILE *csv, *chain, *rep;
    int i, step, frame = 0, n_frames = 0;
    int n_proxy = 0, n_free = 0;
    int pass = 1;
    int fail_geom = 0, fail_nan = 0;
    int fail_pf = 0, fail_balance = 0, fail_drift = 0, fail_dem_int = 0;
    int peak_top_fem = 0, peak_top_dem = 0, peak_bot_fem = 0, peak_bot_dem = 0;
    int lp_top_fem = 0, lp_top_dem = 0, lp_bot_fem = 0, lp_bot_dem = 0;
    double lp_ratio_top = 0.0, lp_ratio_bot = 0.0;
    double peak_ratio_top = 0.0, peak_ratio_bot = 0.0;
    double peak_pf = 0.0, peak_ff = 0.0, min_residual = 1.0e300;
    int n_balance_ok = 0, n_balance_chk = 0;
    memset(&snap_end, 0, sizeof(snap_end));

    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[BR1.5][P2] Plate-Specimen Contact (ADR014)\n");
    printf("[BR1.5][P2] Formal gate: transmission chain (PF/balance/drift)\n");
    printf("[BR1.5][P2] Geometry probe: Contact->FEM/DEM (not coupling proof)\n");

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) {
        prototype_finalize();
        return 1;
    }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize();
            return 1;
        }
        printf("[BR1.5][P2] spheres=%d (BC top+%d bot+%d)\n", sphere_num, nt, nb);
    }

    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize();
        return 1;
    }
    set_bond_kn_all(kn_bond);

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    printf("[BR1.5][P2] proxy=%d free=%d bonds=%d | Rigid spheres=0 (by construction)\n",
           n_proxy, n_free, bond_num);

    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_y0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) s_y0[i] = sphere_y[i];

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name;
    top.body_id = bodies[1].id;
    top.normal_sign = -1;
    top.face_y0 = RD + PLATE_GAP;
    top.kn = kn_plate;
    top.disp_max = -disp_close;
    top.t_ramp = T_RAMP;
    top.x_lo = -RD;
    top.x_hi = RD;
    top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name;
    bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1;
    bottom.face_y0 = -(RD + PLATE_GAP);
    bottom.kn = kn_plate;
    bottom.disp_max = +disp_close;
    bottom.t_ramp = T_RAMP;
    bottom.x_lo = -RD;
    bottom.x_hi = RD;
    bottom.gap_tol = 0.0;

    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    g_top = &top;
    g_bot = &bottom;

    /* Check 0: geometric load-path probe (loose gap_tol, diagnostic only). */
    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    g_pairs.n = 0;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, &g_pairs);
    plate_contact_apply_to_dem(&top, &g_pairs);
    plate_contact_apply_to_fem(&bottom, &g_pairs);
    plate_contact_apply_to_dem(&bottom, &g_pairs);

    lp_top_fem = top.contacts_fem;
    lp_top_dem = top.contacts_dem;
    lp_bot_fem = bottom.contacts_fem;
    lp_bot_dem = bottom.contacts_dem;
    lp_ratio_top = plate_contact_ratio_dem(&top);
    lp_ratio_bot = plate_contact_ratio_dem(&bottom);
    printf("[BR1.5][P2] LoadPath %s: Contact->FEM=%d Contact->DEM=%d ratio=%.3f\n",
           top.name, lp_top_fem, lp_top_dem, lp_ratio_top);
    printf("[BR1.5][P2] LoadPath %s: Contact->FEM=%d Contact->DEM=%d ratio=%.3f\n",
           bottom.name, lp_bot_fem, lp_bot_dem, lp_ratio_bot);

    if (lp_top_fem < 1 || lp_top_dem < 1 || lp_bot_fem < 1 || lp_bot_dem < 1) {
        fail_geom = 1;
        printf("[BR1.5][P2] Geometry probe WARN: expected FEM>0 and DEM>0 on both plates\n");
        printf("[BR1.5][P2] (geometry probe does NOT fail formal transmission gate)\n");
    }

    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);

    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    csv = fopen(OUT_DIR "/curve/phase2_contact_history.csv", "w");
    chain = fopen(OUT_DIR "/curve/phase2_force_chain.csv", "w");
    if (!csv || !chain) { prototype_finalize(); return 1; }
    fprintf(csv, "step,time,top_fem,top_dem,top_ratio,bot_fem,bot_dem,bot_ratio,"
                 "R_top,R_bot,face_top,face_bot\n");
    fprintf(chain, "time,plate_Fz,contact_Fz,contact_fem_Fz,contact_dem_Fz,"
                   "pf_Fz,pf_Fn,pf_Ft,dem_internal_Fz,fem_map_Fz,"
                   "residual_balance,residual_partition,u_dem_span,v_dem_max,"
                   "n_pf,n_ff\n");

    /* Frame 0 before loop */
    g_pairs.n = 0;
    plates_advance();
    plates_apply_fem();
    plates_apply_dem();
    write_frame(frame++, 0);
    n_frames = frame;
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;

    for (step = 1; step <= MAX_STEPS; ++step) {
        g_pairs.n = 0;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);
        sample_force_chain(&snap, &top, &bottom);
        snap_end = snap;

        if (top.contacts_fem > peak_top_fem) peak_top_fem = top.contacts_fem;
        if (top.contacts_dem > peak_top_dem) peak_top_dem = top.contacts_dem;
        if (bottom.contacts_fem > peak_bot_fem) peak_bot_fem = bottom.contacts_fem;
        if (bottom.contacts_dem > peak_bot_dem) peak_bot_dem = bottom.contacts_dem;
        {
            double rt = plate_contact_ratio_dem(&top);
            double rb = plate_contact_ratio_dem(&bottom);
            if (rt > peak_ratio_top) peak_ratio_top = rt;
            if (rb > peak_ratio_bot) peak_ratio_bot = rb;
        }
        if (snap.pf_Fz > peak_pf) peak_pf = snap.pf_Fz;
        if (snap.dem_internal_Fz > peak_ff) peak_ff = snap.dem_internal_Fz;

        if (proto_time >= T_RAMP && snap.plate_Fz >= PLATE_FORCE_MIN) {
            n_balance_chk++;
            if (snap.residual_balance < RESIDUAL_TOL_P2) n_balance_ok++;
            if (snap.residual_balance < min_residual) min_residual = snap.residual_balance;
        }

        if (step % SAMPLE_EVERY == 0 || step == 1) {
            fprintf(csv, "%d,%.6e,%d,%d,%.4f,%d,%d,%.4f,%.6e,%.6e,%.8e,%.8e\n",
                    step, proto_time,
                    top.contacts_fem, top.contacts_dem, plate_contact_ratio_dem(&top),
                    bottom.contacts_fem, bottom.contacts_dem, plate_contact_ratio_dem(&bottom),
                    top.reaction_fem + top.reaction_dem,
                    bottom.reaction_fem + bottom.reaction_dem,
                    plate_contact_face_y(&top), plate_contact_face_y(&bottom));
            fprintf(chain, "%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,%.6e,"
                           "%.6e,%.6e,%.6e,%.6e,%d,%d\n",
                    proto_time, snap.plate_Fz, snap.contact_Fz,
                    snap.contact_fem_Fz, snap.contact_dem_Fz,
                    snap.pf_Fz, snap.pf_Fn, snap.pf_Ft,
                    snap.dem_internal_Fz, snap.fem_map_Fz,
                    snap.residual_balance, snap.residual_partition,
                    snap.u_dem_span, snap.v_dem_max, snap.n_pf, snap.n_ff);
            fflush(csv);
            fflush(chain);
            printf("[BR1.5][P2] step=%d t=%.3e plate=%.3e pf=%.3e ff=%.3e bal=%.3f "
                   "geom T:%d/%d B:%d/%d\n",
                   step, proto_time, snap.plate_Fz, snap.pf_Fz, snap.dem_internal_Fz,
                   snap.residual_balance,
                   top.contacts_fem, top.contacts_dem,
                   bottom.contacts_fem, bottom.contacts_dem);
        }

        if (step % VTK_EVERY == 0) {
            write_frame(frame++, step);
            n_frames = frame;
        }

        for (i = 0; i < node_num; ++i) {
            if (!isfinite(node_x[i]) || !isfinite(node_y[i])) {
                fail_nan = 1;
                pass = 0;
                break;
            }
        }
        if (fail_nan) break;

        proto_time += proto_dt;
    }
    fclose(csv);
    fclose(chain);

    write_pvd("spheres", "spheres", n_frames);
    write_pvd("mesh", "mesh", n_frames);
    write_pvd("plates", "plates", n_frames);
    write_pvd("contacts", "contacts", n_frames);

    /* ---- Formal transmission-chain gate ---- */
    if (peak_pf < PF_FORCE_TOL) {
        fail_pf = 1;
        pass = 0;
    }
    if (n_balance_chk < 1 || (double)n_balance_ok / (double)n_balance_chk < 0.5) {
        /* require majority of post-ramp samples within 5% */
        fail_balance = 1;
        pass = 0;
    }
    if (snap_end.plate_Fz >= PLATE_FORCE_MIN &&
        snap_end.u_dem_span < DRIFT_SPAN_TOL && peak_ff < PF_FORCE_TOL) {
        /* DEM loaded but neither deforming nor carrying FF bonds => rigid drift / fake */
        fail_drift = 1;
        pass = 0;
    }
    if (peak_top_dem + peak_bot_dem > 0 && peak_ff < PF_FORCE_TOL && peak_pf < PF_FORCE_TOL) {
        fail_dem_int = 1;
        pass = 0;
    }
    if (fail_nan) pass = 0;

    rep = fopen(OUT_DIR "/phase2_contact_check.txt", "w");
    if (rep) {
        fprintf(rep, "BR1.5 Phase 2 — Transmission Chain (ADR014 freeze)\n");
        fprintf(rep, "Mesh: %s\n\n", MSH_PATH);
        fprintf(rep, "=== Geometry Probe (auxiliary, not coupling proof) ===\n");
        fprintf(rep, "  TopPlate    Contact->FEM=%d Contact->DEM=%d ratio=%.4f\n",
                lp_top_fem, lp_top_dem, lp_ratio_top);
        fprintf(rep, "  BottomPlate Contact->FEM=%d Contact->DEM=%d ratio=%.4f\n",
                lp_bot_fem, lp_bot_dem, lp_ratio_bot);
        fprintf(rep, "  Dynamic peak T FEM/DEM=%d/%d  B FEM/DEM=%d/%d\n",
                peak_top_fem, peak_top_dem, peak_bot_fem, peak_bot_dem);
        fprintf(rep, "  geom_warn=%d\n\n", fail_geom);

        fprintf(rep, "=== Transmission Chain (formal) ===\n");
        fprintf(rep, "  Item                  Quantity           Requirement\n");
        fprintf(rep, "  Plate reaction        Fp=%.6e      stable/nonzero\n", snap_end.plate_Fz);
        fprintf(rep, "  Contact force         Fc=%.6e      Fc~Fp\n", snap_end.contact_Fz);
        fprintf(rep, "  PF force              Fpf=%.6e     >%.1e (peak=%.6e)\n",
                snap_end.pf_Fz, PF_FORCE_TOL, peak_pf);
        fprintf(rep, "  DEM internal (FF)     Fdem=%.6e    non-zero if DEM loaded (peak=%.6e)\n",
                snap_end.dem_internal_Fz, peak_ff);
        fprintf(rep, "  FEM map (|proxy fy|)  Ffem=%.6e\n", snap_end.fem_map_Fz);
        fprintf(rep, "  residual balance      R=%.4f           <%.0f%% (min=%.4f, ok=%d/%d)\n",
                snap_end.residual_balance, RESIDUAL_TOL_P2 * 100.0,
                (min_residual > 1.0e200 ? -1.0 : min_residual),
                n_balance_ok, n_balance_chk);
        fprintf(rep, "  DEM u span / vmax     %.6e / %.6e\n",
                snap_end.u_dem_span, snap_end.v_dem_max);

        fprintf(rep, "\nFormal flags: fail_pf=%d fail_balance=%d fail_drift=%d "
                "fail_dem_int=%d fail_nan=%d\n",
                fail_pf, fail_balance, fail_drift, fail_dem_int, fail_nan);
        fprintf(rep, "VTK frames=%d  CSV: curve/phase2_force_chain.csv\n", n_frames);
        fprintf(rep, "VERDICT: %s\n", pass ? "PASS" : "FAIL");
        fprintf(rep, "Next: Phase 3 BR1 convergence under Contact loading.\n");
        fclose(rep);
    }

    printf("[BR1.5][P2] peak_pf=%.3e peak_ff=%.3e end_bal=%.3f frames=%d\n",
           peak_pf, peak_ff, snap_end.residual_balance, n_frames);
    printf("[BR1.5][P2] VERDICT: %s -> %s/phase2_contact_check.txt\n",
           pass ? "PASS" : "FAIL", OUT_DIR);

    free(g_tet_phys);
    free(g_x0);
    free(g_y0);
    free(g_z0);
    free(s_y0);
    prototype_finalize();
    return pass ? 0 : 1;
}
