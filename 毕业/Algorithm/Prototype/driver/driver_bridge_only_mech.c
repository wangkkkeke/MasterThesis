/*
 * V2 Bridge-only mechanism (not cantilever tip scan, not U1, not C2B).
 *
 * Freeze: T2, spacing=0.005, gap mesh, architecture unchanged.
 * Left FEM fully fixed. Right FEM rigid prescribed motion.
 *   default: kn_scale=2, scan ks/kn (S+R) 鈫?TrackB_BridgeOnly
 *   r_kn:    R only, ks/kn=0.05, scan kn_scale 鈫?TrackB_BridgeOnly_Rkn
 *
 * Gate: measured FEM Delta u / Delta theta must match applied before K.
 *
 * Build: make btd_bo
 * Run:   proto_btd_bo [r_kn]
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
#ifndef NAN
#define NAN (0.0 / 0.0)
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "cantilever_mesh.h"
#include "geometry_extractor.h"
#include "geometry_mask.h"
#include "sphere_pack_clip.h"
#include "sphere_proxy_layer.h"
#include "coupling_step.h"
#include "fem_setup.h"

#define E_MAT     6.0e10
#define NU_MAT    0.20
#define RHO_MAT   2000.0
#define DT        1.0e-7
#define T_RAMP    2.0e-3
#define STEPS_MAX 150000
#define SAMPLE_EVERY 2000
#define MIN_STEPS 40000
#define DAMP_FEM  200.0
#define DEM_DAMP  0.95

#define SPACING   0.005
#define BAND_HALF CANT_BAND_HALF
#define KS_RKN    0.05
#define N_KN      4
#define OUT_LEN   160

#define DU_APP    1.0e-4
#define DTH_APP   0.02
#define KIN_TOL   0.05
#define SEC_FRAC  0.10

#define CASE_S 0
#define CASE_R 1
#define N_KS   6

static const double KS_GRID[N_KS] = {0.0, 0.05, 0.1, 0.2, 0.5, 1.0};
static const double KN_GRID[N_KN] = {0.25, 0.5, 1.0, 2.0};

static char g_out[OUT_LEN];
static int g_rkn;
static double g_kn_scale = 2.0;
static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;
static signed char *g_side; /* -1 left, +1 right, 0 other */
static int g_case;
static double g_scale;
static double g_zmid, g_xpivot;

typedef struct Row {
    int cse;
    double kn_scale;
    double ks_scale;
    double kn, ks;
    int n_sph, n_bond, n_proxy, n_free, n_ff;
    double du_app, dth_app;
    double du_meas, dth_meas;
    double du_err, dth_err;
    double fn_sum, ft_sum, max_fn, max_fs;
    double fz_L, fz_R, my_L;
    double K_t, K_b;
    double K_t_over_cont, K_b_over_cont;
    int kin_ok, ok, steps;
} Row;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BridgeTopology_Design mkdir Result\\BridgeTopology_Design");
    if (g_rkn) {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn\\report mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn\\curve mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly_Rkn\\curve");
    } else {
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly\\report mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly\\report");
        system("if not exist Result\\BridgeTopology_Design\\TrackB_BridgeOnly\\curve mkdir Result\\BridgeTopology_Design\\TrackB_BridgeOnly\\curve");
    }
#else
    char cmd[512];
    snprintf(cmd, sizeof(cmd), "mkdir -p %s/report %s/curve", g_out, g_out);
    system(cmd);
#endif
}

static void out_path(char *buf, size_t n, const char *rel)
{
    snprintf(buf, n, "%s/%s", g_out, rel);
}

static int load_gap_mesh(void)
{
    static const int GAP[2] = { CANT_PHY_SPECIMEN_LEFT, CANT_PHY_SPECIMEN_RIGHT };
    int *tmp = (int *)malloc(sizeof(int) * 16384);
    int dummy_f[512], dummy_t[512], n1 = 512, n2 = 512;
    int rc, i, n_gap = 0;
    if (!tmp) return -1;
    rc = mesh_import_gmsh_with_bc(
        CANTILEVER_MSH_PATH, GAP, 2, tmp,
        CANT_PHY_FIXED_END, dummy_f, 512, &n1,
        CANT_PHY_TIP_LOAD, dummy_t, 512, &n2);
    if (rc != 0) { free(tmp); return rc; }
    g_tet_phys = (int *)malloc(sizeof(int) * (size_t)tet_num);
    if (!g_tet_phys) { free(tmp); return -1; }
    for (i = 0; i < tet_num; ++i) g_tet_phys[i] = tmp[i];
    free(tmp);

    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_side = (signed char *)malloc((size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0 || !g_side) return -1;
    g_zmid = 0.0;
    g_xpivot = CANT_GAP_XMAX;
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i];
        g_y0[i] = node_y[i];
        g_z0[i] = node_z[i];
        if (node_x[i] < 0.5 * CANT_L_BEAM) g_side[i] = -1;
        else g_side[i] = 1;
    }
    for (i = 0; i < tet_num; ++i) {
        double cx = 0.25 * (node_x[tet_node1[i]] + node_x[tet_node2[i]] +
                            node_x[tet_node3[i]] + node_x[tet_node4[i]]);
        if (cx > CANT_GAP_XMIN + 1e-9 && cx < CANT_GAP_XMAX - 1e-9) n_gap++;
    }
    printf("[BO] mesh nodes=%d tets=%d tet_in_gap=%d\n", node_num, tet_num, n_gap);
    fflush(stdout);
    return (n_gap == 0) ? 0 : -2;
}

static void restore_mesh(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_x[i] = g_x0[i]; node_y[i] = g_y0[i]; node_z[i] = g_z0[i];
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void apply_motion(void)
{
    int i;
    double s = g_scale;
    fem_clear_bc();
    for (i = 0; i < node_num; ++i) {
        double x = g_x0[i], y = g_y0[i], z = g_z0[i];
        if (g_side[i] > 0) {
            if (g_case == CASE_S)
                z = g_z0[i] + s * DU_APP;
            else {
                x = g_x0[i] - s * DTH_APP * (g_z0[i] - g_zmid);
                z = g_z0[i] + s * DTH_APP * (g_x0[i] - g_xpivot);
            }
        }
        fem_set_ref_position(i, x, y, z);
        fem_fix_node(i);
    }
}

static int generate_T2(const PackingBox *box, double mass)
{
    double R = 0.5 * SPACING, sp = SPACING;
    double xmin, xmax, x, y0, y1, z0, z1, yc[2], zc[2];
    int count = 0, iy, iz;
    if (!box || mass <= 0.0) return -1;
    xmin = box->xmin + R;
    xmax = box->xmax - R;
    if (xmax < xmin - 1e-18) return -1;
    y0 = box->ymin + R; y1 = box->ymax - R;
    z0 = box->zmin + R; z1 = box->zmax - R;
    yc[0] = y0; yc[1] = y1;
    zc[0] = z0; zc[1] = z1;
    sphere_num = 0;
    for (x = xmin; x <= xmax + 1e-12; x += sp) {
        for (iy = 0; iy < 2; ++iy) {
            for (iz = 0; iz < 2; ++iz) {
                if (count >= proto_cap_sphere) {
                    sphere_num = count;
                    return -1;
                }
                sphere_x[count] = x;
                sphere_y[count] = yc[iy];
                sphere_z[count] = zc[iz];
                sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
                sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
                sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
                sphere_radius[count] = R;
                sphere_mass[count] = mass;
                sphere_motion_mode[count] = MOTION_UNSET;
                sphere_region[count] = REGION_UNSET;
                sphere_hostTet[count] = HOST_INVALID;
                sphere_N1[count] = sphere_N2[count] = 0.0;
                sphere_N3[count] = sphere_N4[count] = 0.0;
                count++;
            }
        }
    }
    sphere_num = count;
    return (sphere_num > 0) ? 0 : -1;
}

static int setup_bridge(double ks_scale, int *n_px, int *n_fr)
{
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    GeometryMask mask;
    PackingBox box;
    ParticlePackReport prep;
    double sp = SPACING, R = 0.5 * sp;
    double mass = RHO_MAT * sp * sp * sp;
    double kn_abs = g_kn_scale * (E_MAT * sp);
    double ks_abs = ks_scale * kn_abs;
    int n_proxy = 0, n_free = 0, n_orph = 0, counts[4], b;

    restore_mesh();
    sphere_num = 0;
    bond_num = 0;
    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.tet_physical_id = g_tet_phys;
    gcfg.shape = GEOM_SHAPE_BOX;
    gcfg.plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0 ||
        geometry_packing_box(&gctx, &box) != 0 ||
        geometry_mask_box_strip(&gctx, BAND_HALF, 0.5 * sp, 1.0, 0.0, &mask) != 0 ||
        generate_T2(&box, mass) != 0 ||
        sphere_clip_to_geometry(&gctx) != 0 ||
        sphere_clip_to_mask(&mask, (1 << GEOM_ZONE_DEM) | (1 << GEOM_ZONE_INTERFACE)) != 0)
        return -1;
    particle_pack_verify(&prep, 1e-12);
    sphere_mask_zone_census(&mask, counts);
    if (prep.overlap_pairs != 0 || counts[GEOM_ZONE_DEM] <= 0) return -2;
    if (sphere_find_host_tet() != 0 ||
        sphere_apply_proxy_layer_from_mask(&mask, sp, &n_proxy, &n_free, &n_orph) != 0)
        return -3;
    if (n_proxy <= 0 || n_free <= 0) return -4;
    proto_sphere_radius = R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1e-9 * R + 1e-12;
    proto_bond_rcut = sp * 1.42;
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) return -5;
    if (bond_num <= 0) return -7;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn_abs;
        bond_ks[b] = ks_abs;
    }
    fem_set_material(E_MAT, NU_MAT, RHO_MAT);
    fem_set_damping(DAMP_FEM);
    if (fem_setup_from_current_mesh() != 0) return -6;
    restore_mesh();
    if (n_px) *n_px = n_proxy;
    if (n_fr) *n_fr = n_free;
    return 0;
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        sphere_vx[i] *= a; sphere_vy[i] *= a; sphere_vz[i] *= a;
    }
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_z[i]) || !isfinite(node_x[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_z[i])) return 1;
    return 0;
}

static void iface_kinematics(double *du, double *dth)
{
    int i, nL = 0, nR = 0;
    double uzL = 0, uzR = 0;
    double numL = 0, denL = 0, numR = 0, denR = 0;
    const double xl = CANT_GAP_XMIN, xr = CANT_GAP_XMAX;
    const double band = 2.0 * SPACING;
    for (i = 0; i < node_num; ++i) {
        double ux, uz, dz;
        int nearL = (g_side[i] < 0 && g_x0[i] > xl - band);
        int nearR = (g_side[i] > 0 && g_x0[i] < xr + band);
        if (!nearL && !nearR) continue;
        ux = node_x[i] - g_x0[i];
        uz = node_z[i] - g_z0[i];
        dz = g_z0[i] - g_zmid;
        if (nearL) {
            uzL += uz; nL++;
            numL += -ux * dz;
            denL += dz * dz;
        } else {
            uzR += uz; nR++;
            numR += -ux * dz;
            denR += dz * dz;
        }
    }
    *du = ((nR > 0) ? uzR / nR : 0.0) - ((nL > 0) ? uzL / nL : 0.0);
    {
        double thL = (denL > 1e-18) ? (numL / denL) : 0.0;
        double thR = (denR > 1e-18) ? (numR / denR) : 0.0;
        *dth = thR - thL;
    }
}

static void bridge_forces(double *fn_sum, double *ft_sum, double *max_fn,
                          double *max_fs, int *n_ff)
{
    int b;
    *fn_sum = *ft_sum = *max_fn = *max_fs = 0.0;
    *n_ff = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb;
        double fn, fs;
        int use;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        fn = fabs(bond_fn[b]);
        fs = fabs(bond_fs[b]);
        use = ((ma == MOTION_FREE && mb == MOTION_FREE) ||
               (ma == MOTION_PROXY && mb == MOTION_FREE) ||
               (ma == MOTION_FREE && mb == MOTION_PROXY));
        if (!use) continue;
        *fn_sum += fn;
        *ft_sum += fs;
        if (fn > *max_fn) *max_fn = fn;
        if (fs > *max_fs) *max_fs = fs;
        if (ma == MOTION_FREE && mb == MOTION_FREE) (*n_ff)++;
    }
}

static void react_LR(double *fzL, double *fzR, double *myL)
{
    int i;
    *fzL = *fzR = *myL = 0.0;
    for (i = 0; i < node_num; ++i) {
        double rx, rz;
        if (g_side[i] < 0) {
            *fzL += node_fz[i];
            rx = node_x[i] - g_xpivot;
            rz = node_z[i] - g_zmid;
            *myL += rz * node_fx[i] - rx * node_fz[i];
        } else if (g_side[i] > 0) {
            *fzR += node_fz[i];
        }
    }
}

static double sph_ke(void)
{
    int i;
    double ke = 0;
    for (i = 0; i < sphere_num; ++i) {
        double v2;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        v2 = sphere_vx[i]*sphere_vx[i] + sphere_vy[i]*sphere_vy[i] +
             sphere_vz[i]*sphere_vz[i];
        ke += 0.5 * sphere_mass[i] * v2;
    }
    return ke;
}

static int run_one(int cse, double ks_scale, Row *row)
{
    CouplingWallOps wall;
    int step, n_px = 0, n_fr = 0, n_ff = 0, settle = 0, rc;
    double ke = 0, fz_prev = 0;
    double kn_abs = g_kn_scale * (E_MAT * SPACING);
    double G = E_MAT / (2.0 * (1.0 + NU_MAT));
    double A = CANT_W_BEAM * CANT_H_BEAM;
    double I = CANT_W_BEAM * CANT_H_BEAM * CANT_H_BEAM * CANT_H_BEAM / 12.0;
    double Lgap = CANT_GAP_WIDTH;
    double Kt_c = G * A / Lgap;
    double Kb_c = E_MAT * I / Lgap;

    memset(row, 0, sizeof(*row));
    row->cse = cse;
    row->kn_scale = g_kn_scale;
    row->ks_scale = ks_scale;
    row->kn = kn_abs;
    row->ks = ks_scale * kn_abs;
    row->du_app = (cse == CASE_S) ? DU_APP : 0.0;
    row->dth_app = (cse == CASE_R) ? DTH_APP : 0.0;
    row->K_t = NAN;
    row->K_b = NAN;
    row->K_t_over_cont = NAN;
    row->K_b_over_cont = NAN;

    g_case = cse;
    g_scale = 0.0;
    rc = setup_bridge(ks_scale, &n_px, &n_fr);
    if (rc != 0) {
        fprintf(stderr, "[BO] setup fail rc=%d case=%c ks=%.3g\n",
                rc, cse == CASE_S ? 'S' : 'R', ks_scale);
        return 0;
    }
    row->n_sph = sphere_num;
    row->n_bond = bond_num;
    row->n_proxy = n_px;
    row->n_free = n_fr;

    memset(&wall, 0, sizeof(wall));
    wall.advance = apply_motion;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    proto_dt = DT;
    proto_time = 0.0;

    for (step = 0; step <= STEPS_MAX; ++step) {
        g_scale = (proto_time < T_RAMP) ? (proto_time / T_RAMP) : 1.0;
        if (g_scale > 1.0) g_scale = 1.0;
        coupling_step(&wall, dem_damp, DEM_DAMP);
        if (any_nan()) return 0;
        proto_time += DT;
        if (step % SAMPLE_EVERY == 0 && step > MIN_STEPS && g_scale >= 1.0 - 1e-12) {
            double fzL, fzR, myL, dF;
            ke = sph_ke();
            react_LR(&fzL, &fzR, &myL);
            dF = fabs(fzL - fz_prev) / (fabs(fzL) + 1.0);
            if (ke < 1e-10 && dF < 0.01) settle++;
            else settle = 0;
            fz_prev = fzL;
            if (settle >= 6) break;
        }
    }

    {
        double du, dth, fn, ft, mfn, mfs, fzL, fzR, myL;
        iface_kinematics(&du, &dth);
        bridge_forces(&fn, &ft, &mfn, &mfs, &n_ff);
        react_LR(&fzL, &fzR, &myL);
        row->du_meas = du;
        row->dth_meas = dth;
        row->du_err = (fabs(row->du_app) > 1e-18) ?
            fabs(du - row->du_app) / fabs(row->du_app) : fabs(du) / DU_APP;
        row->dth_err = (fabs(row->dth_app) > 1e-18) ?
            fabs(dth - row->dth_app) / fabs(row->dth_app) : fabs(dth) / DTH_APP;
        row->fn_sum = fn;
        row->ft_sum = ft;
        row->max_fn = mfn;
        row->max_fs = mfs;
        row->n_ff = n_ff;
        row->fz_L = fzL;
        row->fz_R = fzR;
        row->my_L = myL;
        row->steps = step;
        if (cse == CASE_S) {
            row->kin_ok = (row->du_err <= KIN_TOL &&
                           fabs(dth) * (0.5 * CANT_H_BEAM) <=
                           SEC_FRAC * fabs(DU_APP)) ? 1 : 0;
            if (row->kin_ok && fabs(du) > 1e-18) {
                row->K_t = fzL / du;
                row->K_t_over_cont = row->K_t / Kt_c;
            }
        } else {
            row->kin_ok = (row->dth_err <= KIN_TOL &&
                           fabs(du) <= SEC_FRAC * fabs(DTH_APP) *
                           (0.5 * CANT_H_BEAM) + 1e-12) ? 1 : 0;
            if (row->kin_ok && fabs(dth) > 1e-18) {
                row->K_b = myL / dth;
                row->K_b_over_cont = row->K_b / Kb_c;
            }
        }
        row->ok = (row->kin_ok && isfinite(fn) && n_ff > 0) ? 1 : 0;
    }
    return 1;
}

static const char *csename(int c)
{
    return (c == CASE_S) ? "S" : "R";
}

int main(int argc, char **argv)
{
    Row rows[16];
    int nrun = 0, i, j, cse, n_ok = 0, n_target;
    FILE *csv, *gates, *rep, *txt;
    double G, A, I, Lgap, Kt_c, Kb_c;
    int s_first_ok = 0, r_first_ok = 0;
    int s_ft_up = 0, r_ft_up = 0, s_np = 0, r_np = 0;
    int s_kin = 0, r_kin = 0;
    int kn_up = 0, kn_np = 0, rkn_kin = 0;
    double ratio0 = 0, ratio1 = 0;
    const char *verdict = "INCOMPLETE";
    char pathbuf[256];

    g_rkn = (argc >= 2 && strcmp(argv[1], "r_kn") == 0) ? 1 : 0;
    g_kn_scale = 2.0;
    if (g_rkn)
        snprintf(g_out, sizeof(g_out), "Result/BridgeTopology_Design/TrackB_BridgeOnly_Rkn");
    else
        snprintf(g_out, sizeof(g_out), "Result/BridgeTopology_Design/TrackB_BridgeOnly");

    printf("[BO] Bridge-only | T2 sp=%.4g mode=%s\n",
           SPACING, g_rkn ? "R_kn" : "S+R_ks");
    if (g_rkn)
        printf("[BO] R only; freeze ks/kn=%.3f; scan kn_scale; no ks scan\n", KS_RKN);
    else
        printf("[BO] kn_scale=2; S du=%.2e R dth=%.3g\n", DU_APP, DTH_APP);
    printf("[BO] no U1 / no C2B / no cantilever\n");
    fflush(stdout);
    ensure_dirs();

    if (prototype_initialize(8192, 16384, 16384, 131072) != 0) return 1;
    if (load_gap_mesh() != 0) {
        fprintf(stderr, "[BO] mesh fail\n");
        prototype_finalize();
        return 1;
    }

    G = E_MAT / (2.0 * (1.0 + NU_MAT));
    A = CANT_W_BEAM * CANT_H_BEAM;
    I = CANT_W_BEAM * pow(CANT_H_BEAM, 3.0) / 12.0;
    Lgap = CANT_GAP_WIDTH;
    Kt_c = G * A / Lgap;
    Kb_c = E_MAT * I / Lgap;
    printf("[BO] continuum Kt=%.4e Kb=%.4e (GA/L, EI/L)\n", Kt_c, Kb_c);
    fflush(stdout);

    if (g_rkn) {
        n_target = N_KN;
        for (i = 0; i < N_KN; ++i) {
            Row r;
            g_kn_scale = KN_GRID[i];
            printf("[BO] case=R kn_scale=%.3f ks/kn=%.3f ...\n",
                   g_kn_scale, KS_RKN);
            fflush(stdout);
            if (!run_one(CASE_R, KS_RKN, &r)) continue;
            rows[nrun++] = r;
            if (r.ok) n_ok++;
            printf("[BO]   kin=%s dth=%.4e(err=%.3f) Fn=%.3e Ft=%.3e "
                   "Kb=%.3e Kb/c=%.3f\n",
                   r.kin_ok ? "PASS" : "FAIL",
                   r.dth_meas, r.dth_err, r.fn_sum, r.ft_sum,
                   r.K_b, r.K_b_over_cont);
            fflush(stdout);
        }
    } else {
        n_target = 2 * N_KS;
        for (cse = 0; cse < 2; ++cse) {
            for (i = 0; i < N_KS; ++i) {
                Row r;
                printf("[BO] case=%s ks/kn=%.3f ...\n", csename(cse), KS_GRID[i]);
                fflush(stdout);
                if (!run_one(cse, KS_GRID[i], &r)) continue;
                rows[nrun++] = r;
                if (r.ok) n_ok++;
                printf("[BO]   kin=%s du=%.3e(err=%.3f) dth=%.3e(err=%.3f) "
                       "Ft=%.3e Kt=%.3e Kb=%.3e\n",
                       r.kin_ok ? "PASS" : "FAIL",
                       r.du_meas, r.du_err, r.dth_meas, r.dth_err,
                       r.ft_sum, r.K_t, r.K_b);
                fflush(stdout);
            }
        }
    }

    if (g_rkn) {
        double absr[N_KN];
        int nr = 0;
        for (i = 0; i < nrun; ++i) {
            if (!rows[i].kin_ok) continue;
            absr[nr] = fabs(rows[i].K_b_over_cont);
            if (nr == 0) ratio0 = absr[nr];
            ratio1 = absr[nr];
            nr++;
        }
        rkn_kin = nr;
        kn_np = (nr >= 2) ? (nr - 1) : 0;
        for (j = 0; j < kn_np; ++j)
            if (absr[j + 1] + 1e-12 >= absr[j]) kn_up++;
        if (rkn_kin < N_KN) verdict = "KIN_GATE_BLOCK";
        else if (kn_up == kn_np && ratio1 > 1.0 + 1e-6 && ratio0 < ratio1)
            verdict = "KN_SECTION_OVERSTIFF_SUPPORTED";
        else if (kn_np > 0 && kn_up == 0)
            verdict = "KN_NOT_DOMINANT";
        else
            verdict = "MIXED";
    } else {
        Row *srows[N_KS], *rrows[N_KS];
        int ns = 0, nr = 0;
        for (i = 0; i < nrun; ++i) {
            if (rows[i].cse == CASE_S && rows[i].kin_ok) srows[ns++] = &rows[i];
            if (rows[i].cse == CASE_R && rows[i].kin_ok) rrows[nr++] = &rows[i];
        }
        s_kin = ns; r_kin = nr;
        if (ns >= 2 && srows[0]->ks_scale < 1e-15 && srows[1]->ks_scale > 0) {
            s_first_ok = (srows[1]->ft_sum > srows[0]->ft_sum + 1e-12) ? 1 : 0;
            s_np = ns - 1;
            for (j = 0; j < s_np; ++j)
                if (srows[j + 1]->ft_sum + 1e-12 >= srows[j]->ft_sum) s_ft_up++;
        }
        if (nr >= 2 && rrows[0]->ks_scale < 1e-15 && rrows[1]->ks_scale > 0) {
            r_first_ok = (rrows[1]->ft_sum > rrows[0]->ft_sum + 1e-12) ? 1 : 0;
            r_np = nr - 1;
            for (j = 0; j < r_np; ++j)
                if (rrows[j + 1]->ft_sum + 1e-12 >= rrows[j]->ft_sum) r_ft_up++;
        }
        if (s_kin < 2 || r_kin < 2) verdict = "KIN_GATE_BLOCK";
        else if (s_first_ok && r_first_ok) verdict = "CAUSAL_SUPPORT_BRIDGE";
        else verdict = "CHAIN_BREAK";
    }

    out_path(pathbuf, sizeof(pathbuf), "curve/campaign.csv");
    csv = fopen(pathbuf, "w");
    if (csv) {
        fprintf(csv, "case,kn_scale,ks_scale,kn,ks,du_app,dth_app,du_meas,dth_meas,"
                "du_err,dth_err,fn_sum,ft_sum,max_fn,max_fs,fz_L,fz_R,my_L,"
                "K_t,K_b,K_t_over_cont,K_b_over_cont,kin_ok,ok,steps,"
                "n_sph,n_bond,n_proxy,n_free\n");
        for (i = 0; i < nrun; ++i) {
            Row *r = &rows[i];
            fprintf(csv, "%s,%.6g,%.6g,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%d,%d,%d,%d,%d,%d,%d\n",
                    csename(r->cse), r->kn_scale, r->ks_scale, r->kn, r->ks,
                    r->du_app, r->dth_app, r->du_meas, r->dth_meas,
                    r->du_err, r->dth_err, r->fn_sum, r->ft_sum,
                    r->max_fn, r->max_fs, r->fz_L, r->fz_R, r->my_L,
                    r->K_t, r->K_b, r->K_t_over_cont, r->K_b_over_cont,
                    r->kin_ok, r->ok, r->steps,
                    r->n_sph, r->n_bond, r->n_proxy, r->n_free);
        }
        fclose(csv);
    }

    out_path(pathbuf, sizeof(pathbuf), "report/gates.csv");
    gates = fopen(pathbuf, "w");
    if (gates) {
        fprintf(gates, "gate,result\n");
        fprintf(gates, "identity,%s\n",
                g_rkn ? "Bridge_only_R_kn" : "Bridge_only_not_cantilever");
        fprintf(gates, "U1,NOT_THIS_PHASE\n");
        fprintf(gates, "C2B,NOT_THIS_PHASE\n");
        fprintf(gates, "spacing,%.6g\n", SPACING);
        fprintf(gates, "kin_tol,%.4f\n", KIN_TOL);
        fprintf(gates, "Kb_continuum,%.16e\n", Kb_c);
        if (g_rkn) {
            fprintf(gates, "ks_over_kn_frozen,%.6g\n", KS_RKN);
            fprintf(gates, "R_kin_pass,%d/%d\n", rkn_kin, N_KN);
            fprintf(gates, "abs_Kb_over_cont_nondec_with_kn,%d/%d\n",
                    kn_up, kn_np);
            fprintf(gates, "abs_Kb_over_cont_at_kn0.25,%.6g\n", ratio0);
            fprintf(gates, "abs_Kb_over_cont_at_kn2,%.6g\n", ratio1);
            fprintf(gates, "verdict,%s\n", verdict);
        } else {
            fprintf(gates, "kn_scale,2\n");
            fprintf(gates, "Kt_continuum,%.16e\n", Kt_c);
            fprintf(gates, "S_kin_pass,%d/%d\n", s_kin, N_KS);
            fprintf(gates, "R_kin_pass,%d/%d\n", r_kin, N_KS);
            fprintf(gates, "verdict,%s\n", verdict);
        }
        fprintf(gates, "campaign_COMPLETE,%s\n",
                (nrun == n_target) ? "YES" : "NO");
        fclose(gates);
    }

    out_path(pathbuf, sizeof(pathbuf), "report/BO_Report.md");
    rep = fopen(pathbuf, "w");
    if (rep) {
        if (g_rkn) {
            fprintf(rep, "# Bridge-only R 鈥?kn_scale scan\n\n");
            fprintf(rep, "Freeze: T2, sp=0.005, ks/kn=0.05, R kinematics. "
                    "Scan kn_scale. No ks scan / U1 / C2B / cantilever.\n\n");
            fprintf(rep, "Kb_cont = EI/L = %.4e. K computed only if Delta theta gate PASS.\n\n",
                    Kb_c);
            fprintf(rep, "| kn_scale | kin | dth_meas | dth_err | Fn | Ft | "
                    "K_b | |K_b|/(EI/L) |\n|------|:---:|---------:|--------:|---:|---:|"
                    "----:|-----------:|\n");
            for (i = 0; i < nrun; ++i) {
                Row *r = &rows[i];
                fprintf(rep, "| %.2f | %s | %.4e | %.3f | %.3e | %.3e | "
                        "%.3e | %.3f |\n",
                        r->kn_scale, r->kin_ok ? "PASS" : "FAIL",
                        r->dth_meas, r->dth_err, r->fn_sum, r->ft_sum,
                        r->K_b, fabs(r->K_b_over_cont));
            }
            fprintf(rep, "\n## Mechanism\n\n");
            fprintf(rep, "| Check | Result |\n|------|--------|\n");
            fprintf(rep, "| R kin pass | %d/%d |\n", rkn_kin, N_KN);
            fprintf(rep, "| |Kb|/cont rises with kn | %d/%d |\n", kn_up, kn_np);
            fprintf(rep, "| |Kb|/cont at kn=0.25 | %.3f |\n", ratio0);
            fprintf(rep, "| |Kb|/cont at kn=2 | %.3f |\n", ratio1);
            fprintf(rep, "| verdict | %s |\n\n", verdict);
            fprintf(rep, "If |Kb|/(EI/L) tracks kn_scale and exceeds 1 at kn=2, "
                    "V2 over-stiff is consistent with T2+kn discrete section "
                    "rotation stiffness, not a cantilever loading artifact.\n");
        } else {
            fprintf(rep, "# Bridge-only mechanism (S/R)\n\n");
            fprintf(rep, "See default ks scan. mode=S+R_ks\n");
        }
        fclose(rep);
    }

    out_path(pathbuf, sizeof(pathbuf), "report/report.txt");
    txt = fopen(pathbuf, "w");
    if (txt) {
        fprintf(txt, "verdict=%s nrun=%d n_ok=%d\n", verdict, nrun, n_ok);
        for (i = 0; i < nrun; ++i) {
            Row *r = &rows[i];
            fprintf(txt, "%s kn_scale=%.3f ks=%.3f kin=%d dth=%.4e Fn=%.4e "
                    "Ft=%.4e Kb=%.4e |Kb|/c=%.3f\n",
                    csename(r->cse), r->kn_scale, r->ks_scale, r->kin_ok,
                    r->dth_meas, r->fn_sum, r->ft_sum, r->K_b,
                    fabs(r->K_b_over_cont));
        }
        fclose(txt);
    }

    printf("[BO] DONE n=%d/%d verdict=%s\n", n_ok, n_target, verdict);
    fflush(stdout);
    free(g_x0); free(g_y0); free(g_z0); free(g_side); free(g_tet_phys);
    prototype_finalize();
    return 0;
}
