/*
 * G-MIG-1 — M4 Bond Migration Compatibility Driver (ADR023).
 *
 * Path Legacy:  bond_compute_force -> sphere_f -> mapping -> node_f
 * Path Migrated: bond_emit_force_via_result -> sphere_f -> mapping -> node_f
 *
 * Output: Result/G1_Bond_Result_Emit/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "interaction_result.h"
#include "bond_result_emit.h"

#define MSH_PATH  "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR   "Result/G1_Bond_Result_Emit"
#define RD        0.050
#define SPACING   0.005
#define R_SPHERE  (0.5 * SPACING)
#define TOL_SF    1.0e-12
#define TOL_NF    1.0e-9
#define TOL_SUM   1.0e-9
#define TOL_FN    1.0e-15

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef struct {
    double *sfx, *sfy, *sfz;
    double *nfx, *nfy, *nfz;
    double *bond_fn_snap;
    double *bond_fs_snap;
    int *bond_active_snap;
} ForceSnapshot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G1_Bond_Result_Emit mkdir Result\\G1_Bond_Result_Emit");
#else
    system("mkdir -p " OUT_DIR);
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

static int snapshot_alloc(ForceSnapshot *s, int cap_n, int cap_s, int cap_b)
{
    s->sfx = (double *)calloc((size_t)cap_s, sizeof(double));
    s->sfy = (double *)calloc((size_t)cap_s, sizeof(double));
    s->sfz = (double *)calloc((size_t)cap_s, sizeof(double));
    s->nfx = (double *)calloc((size_t)cap_n, sizeof(double));
    s->nfy = (double *)calloc((size_t)cap_n, sizeof(double));
    s->nfz = (double *)calloc((size_t)cap_n, sizeof(double));
    s->bond_fn_snap = (double *)calloc((size_t)cap_b, sizeof(double));
    s->bond_fs_snap = (double *)calloc((size_t)cap_b, sizeof(double));
    s->bond_active_snap = (int *)calloc((size_t)cap_b, sizeof(int));
    if (!s->sfx || !s->sfy || !s->sfz || !s->nfx || !s->nfy || !s->nfz
        || !s->bond_fn_snap || !s->bond_fs_snap || !s->bond_active_snap)
        return -1;
    return 0;
}

static void snapshot_free(ForceSnapshot *s)
{
    free(s->sfx); free(s->sfy); free(s->sfz);
    free(s->nfx); free(s->nfy); free(s->nfz);
    free(s->bond_fn_snap); free(s->bond_fs_snap); free(s->bond_active_snap);
    memset(s, 0, sizeof(*s));
}

static void snapshot_sphere(ForceSnapshot *s)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        s->sfx[i] = sphere_fx[i];
        s->sfy[i] = sphere_fy[i];
        s->sfz[i] = sphere_fz[i];
    }
}

static void snapshot_node(ForceSnapshot *s)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        s->nfx[i] = node_fx[i];
        s->nfy[i] = node_fy[i];
        s->nfz[i] = node_fz[i];
    }
}

static void snapshot_bond_state(ForceSnapshot *s)
{
    int i;
    for (i = 0; i < bond_num; ++i) {
        s->bond_fn_snap[i] = bond_fn[i];
        s->bond_fs_snap[i] = bond_fs[i];
        s->bond_active_snap[i] = bond_active[i];
    }
}

static double max_abs_sphere_diff(const ForceSnapshot *a, const ForceSnapshot *b)
{
    int i;
    double m = 0.0, d;
    for (i = 0; i < sphere_num; ++i) {
        d = fabs(a->sfx[i] - b->sfx[i]); if (d > m) m = d;
        d = fabs(a->sfy[i] - b->sfy[i]); if (d > m) m = d;
        d = fabs(a->sfz[i] - b->sfz[i]); if (d > m) m = d;
    }
    return m;
}

static double max_abs_node_diff(const ForceSnapshot *a, const ForceSnapshot *b)
{
    int i;
    double m = 0.0, d;
    for (i = 0; i < node_num; ++i) {
        d = fabs(a->nfx[i] - b->nfx[i]); if (d > m) m = d;
        d = fabs(a->nfy[i] - b->nfy[i]); if (d > m) m = d;
        d = fabs(a->nfz[i] - b->nfz[i]); if (d > m) m = d;
    }
    return m;
}

static double max_bond_fn_diff(const ForceSnapshot *a, const ForceSnapshot *b)
{
    int i;
    double m = 0.0, d;
    for (i = 0; i < bond_num; ++i) {
        d = fabs(a->bond_fn_snap[i] - b->bond_fn_snap[i]); if (d > m) m = d;
        d = fabs(a->bond_fs_snap[i] - b->bond_fs_snap[i]); if (d > m) m = d;
    }
    return m;
}

static int bond_active_match(const ForceSnapshot *a, const ForceSnapshot *b)
{
    int i;
    for (i = 0; i < bond_num; ++i) {
        if (a->bond_active_snap[i] != b->bond_active_snap[i])
            return 0;
    }
    return 1;
}

static void sum_sphere_force(double *sx, double *sy, double *sz)
{
    int i;
    *sx = *sy = *sz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        *sx += sphere_fx[i];
        *sy += sphere_fy[i];
        *sz += sphere_fz[i];
    }
}

static int gen_global_spheres(double rd, double r, double sp, double mass)
{
    int N = (int)(rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (rd - r) * (rd - r);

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
            sphere_radius[count] = r;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static int bond_force_pair(int b, double *fx_a, double *fy_a, double *fz_a,
                           double *fx_b, double *fy_b, double *fz_b)
{
    int a, c;
    double dx, dy, dz, L, stretch, fn, nx, ny, nz;
    const double eps = 1.0e-30;

    if (bond_active[b] != BOND_ACTIVE) return 0;

    a = bond_sphereA[b];
    c = bond_sphereB[b];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) return 0;

    nx = dx / L;
    ny = dy / L;
    nz = dz / L;
    stretch = L - bond_L0[b];
    fn = bond_kn[b] * stretch;

    *fx_a = -fn * nx;
    *fy_a = -fn * ny;
    *fz_a = -fn * nz;
    *fx_b = fn * nx;
    *fy_b = fn * ny;
    *fz_b = fn * nz;
    return 1;
}

static double max_bond_action_reaction_residual(void)
{
    int b;
    double max_r = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double fxa, fya, fza, fxb, fyb, fzb, rx, ry, rz, mag;
        if (!bond_force_pair(b, &fxa, &fya, &fza, &fxb, &fyb, &fzb))
            continue;
        rx = fxa + fxb;
        ry = fya + fyb;
        rz = fza + fzb;
        mag = sqrt(rx * rx + ry * ry + rz * rz);
        if (mag > max_r) max_r = mag;
    }
    return max_r;
}

static int run_path_legacy(ForceSnapshot *out)
{
    clear_sphere_force();
    clear_node_force();
    bond_compute_force();
    snapshot_bond_state(out);
    snapshot_sphere(out);
    force_mapping_proxy_to_tet();
    snapshot_node(out);
    return 0;
}

static int run_path_migrated(ForceSnapshot *out)
{
    clear_sphere_force();
    clear_node_force();
    if (bond_emit_force_via_result() != 0) return -1;
    snapshot_bond_state(out);
    snapshot_sphere(out);
    force_mapping_proxy_to_tet();
    snapshot_node(out);
    return 0;
}

int main(void)
{
    InteractionResult ir;
    ForceSnapshot snap_a, snap_b;
    FILE *fp;
    int i, n_active_bonds = 0, n_rec = 0;
    double d_sf, d_nf, d_fn, ar_res;
    double sum_ax, sum_ay, sum_az, sum_bx, sum_by, sum_bz;
    double d_sum_x, d_sum_y, d_sum_z;
    int pass_m4a, pass_m4b, pass_m4c, pass_m4d, pass_m4e;
    int verdict;

    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;
    if (snapshot_alloc(&snap_a, 16384, 32768, 262144) != 0
        || snapshot_alloc(&snap_b, 16384, 32768, 262144) != 0
        || interaction_result_init(&ir, 4096) != 0) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, NULL) != 0
        || gen_global_spheres(RD, R_SPHERE, SPACING, 1.0) != 0
        || sphere_find_host_tet() != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = 1.5 * SPACING;
    proto_bond_emit_via_result = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }

    for (i = 0; i < bond_num; ++i) {
        bond_ft[i] = 0.0;
        if (bond_active[i] == BOND_ACTIVE) n_active_bonds++;
    }

    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_FREE)
            sphere_y[i] += 1.0e-6 * (double)(i % 7 + 1);
    }

    if (run_path_legacy(&snap_a) != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }

    ar_res = max_bond_action_reaction_residual();
    sum_sphere_force(&sum_ax, &sum_ay, &sum_az);

    if (run_path_migrated(&snap_b) != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }

    sum_sphere_force(&sum_bx, &sum_by, &sum_bz);
    d_sf = max_abs_sphere_diff(&snap_a, &snap_b);
    d_nf = max_abs_node_diff(&snap_a, &snap_b);
    d_fn = max_bond_fn_diff(&snap_a, &snap_b);
    d_sum_x = fabs(sum_ax - sum_bx);
    d_sum_y = fabs(sum_ay - sum_by);
    d_sum_z = fabs(sum_az - sum_bz);

    n_rec = bond_pack_force_result(&ir);

    pass_m4a = (d_sf <= TOL_SF);
    pass_m4b = (d_nf <= TOL_NF);
    pass_m4c = (ar_res <= TOL_SF);
    pass_m4d = (d_sum_x <= TOL_SUM && d_sum_y <= TOL_SUM && d_sum_z <= TOL_SUM);
    pass_m4e = (d_fn <= TOL_FN && bond_active_match(&snap_a, &snap_b));
    verdict = (pass_m4a && pass_m4b && pass_m4c && pass_m4d && pass_m4e);

    fp = fopen(OUT_DIR "/m4_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "active_bonds,%d\n", n_active_bonds);
        fprintf(fp, "result_records_dual,%d\n", n_rec);
        fprintf(fp, "M4a_delta_sphere_f,max,%.16e\n", d_sf);
        fprintf(fp, "M4b_delta_node_f,max,%.16e\n", d_nf);
        fprintf(fp, "M4c_action_reaction_residual,%.16e\n", ar_res);
        fprintf(fp, "M4d_delta_sum_sphere_fx,%.16e\n", d_sum_x);
        fprintf(fp, "M4d_delta_sum_sphere_fy,%.16e\n", d_sum_y);
        fprintf(fp, "M4d_delta_sum_sphere_fz,%.16e\n", d_sum_z);
        fprintf(fp, "M4e_delta_bond_fn_fs,max,%.16e\n", d_fn);
        fprintf(fp, "M4e_bond_active_match,%d\n", pass_m4e);
        fprintf(fp, "M4a_pass,%d\n", pass_m4a);
        fprintf(fp, "M4b_pass,%d\n", pass_m4b);
        fprintf(fp, "M4c_pass,%d\n", pass_m4c);
        fprintf(fp, "M4d_pass,%d\n", pass_m4d);
        fprintf(fp, "M4e_pass,%d\n", pass_m4e);
        fprintf(fp, "M4f_br2_fracture_pending,1\n");
        fprintf(fp, "migration_gate1_pass,%d\n", verdict);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/force_compare.csv", "w");
    if (fp) {
        fprintf(fp, "sphere_id,legacy_fx,legacy_fy,legacy_fz,migrated_fx,migrated_fy,migrated_fz\n");
        for (i = 0; i < sphere_num; ++i) {
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, snap_a.sfx[i], snap_a.sfy[i], snap_a.sfz[i],
                    snap_b.sfx[i], snap_b.sfy[i], snap_b.sfz[i]);
        }
        fclose(fp);
    }

    printf("[G-MIG-1] bonds=%d active=%d records=%d\n",
           bond_num, n_active_bonds, n_rec);
    printf("[G-MIG-1] M4a d_sf=%.3e M4b d_nf=%.3e M4c ar=%.3e\n",
           d_sf, d_nf, ar_res);
    printf("[G-MIG-1] M4d d_sum=(%.3e,%.3e,%.3e) M4e d_fn=%.3e\n",
           d_sum_x, d_sum_y, d_sum_z, d_fn);
    printf("[G-MIG-1] gate1_pass=%s (M4f BR2_F pending)\n",
           verdict ? "YES" : "NO");

    snapshot_free(&snap_a);
    snapshot_free(&snap_b);
    interaction_result_free(&ir);
    prototype_finalize();
    printf("[G-MIG-1] done -> " OUT_DIR "\n");
    return verdict ? 0 : 1;
}
