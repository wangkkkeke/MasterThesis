/*
 * C3-B — Temporary Result Transmission Test (audit driver).
 *
 * Compares Path A (bond_compute_force -> sphere_f) vs Path B (temporary
 * InteractionResult -> interaction_assembly_apply -> sphere_f).
 *
 * Does NOT modify bond_force.c, interaction_result.h, or interaction_assembly.c.
 * Temporary packing logic lives only in this driver.
 *
 * Output: Result/C3_B_Transmission/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "entity_ref.h"
#include "interaction_result.h"
#include "interaction_assembly.h"

#define MSH_PATH  "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR   "Result/C3_B_Transmission"
#define RD        0.050
#define SPACING   0.005
#define R_SPHERE  (0.5 * SPACING)
#define TOL_SF    1.0e-12
#define TOL_NF    1.0e-9
#define TOL_SUM   1.0e-9

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

typedef struct {
    double *sfx, *sfy, *sfz;
    double *nfx, *nfy, *nfz;
} ForceSnapshot;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C3_B_Transmission mkdir Result\\C3_B_Transmission");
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

static int snapshot_alloc(ForceSnapshot *s, int cap_n, int cap_s)
{
    s->sfx = (double *)calloc((size_t)cap_s, sizeof(double));
    s->sfy = (double *)calloc((size_t)cap_s, sizeof(double));
    s->sfz = (double *)calloc((size_t)cap_s, sizeof(double));
    s->nfx = (double *)calloc((size_t)cap_n, sizeof(double));
    s->nfy = (double *)calloc((size_t)cap_n, sizeof(double));
    s->nfz = (double *)calloc((size_t)cap_n, sizeof(double));
    if (!s->sfx || !s->sfy || !s->sfz || !s->nfx || !s->nfy || !s->nfz)
        return -1;
    return 0;
}

static void snapshot_free(ForceSnapshot *s)
{
    free(s->sfx); free(s->sfy); free(s->sfz);
    free(s->nfx); free(s->nfy); free(s->nfz);
    memset(s, 0, sizeof(*s));
}

static void snapshot_sphere(const ForceSnapshot *s)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        ((ForceSnapshot *)s)->sfx[i] = sphere_fx[i];
        ((ForceSnapshot *)s)->sfy[i] = sphere_fy[i];
        ((ForceSnapshot *)s)->sfz[i] = sphere_fz[i];
    }
}

static void snapshot_node(const ForceSnapshot *s)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        ((ForceSnapshot *)s)->nfx[i] = node_fx[i];
        ((ForceSnapshot *)s)->nfy[i] = node_fy[i];
        ((ForceSnapshot *)s)->nfz[i] = node_fz[i];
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

static void sum_node_force(double *nx, double *ny, double *nz)
{
    int i;
    *nx = *ny = *nz = 0.0;
    for (i = 0; i < node_num; ++i) {
        *nx += node_fx[i];
        *ny += node_fy[i];
        *nz += node_fz[i];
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

/* Mirror bond_compute_force math without writing sphere_f (read-only duplicate). */
static int bond_force_pair(int b, double *fx_a, double *fy_a, double *fz_a,
                           double *fx_b, double *fy_b, double *fz_b,
                           double *nx, double *ny, double *nz, double *gap)
{
    int a, c;
    double dx, dy, dz, L, stretch, fn;
    const double eps = 1.0e-30;

    if (bond_active[b] != BOND_ACTIVE) return 0;

    a = bond_sphereA[b];
    c = bond_sphereB[b];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) return 0;

    *nx = dx / L;
    *ny = dy / L;
    *nz = dz / L;
    stretch = L - bond_L0[b];
    fn = bond_kn[b] * stretch;
    *gap = stretch;

    *fx_a = -fn * (*nx);
    *fy_a = -fn * (*ny);
    *fz_a = -fn * (*nz);
    *fx_b = fn * (*nx);
    *fy_b = fn * (*ny);
    *fz_b = fn * (*nz);
    return 1;
}

typedef enum {
    PACK_SINGLE_B = 0,  /* one record: force on entity_b only */
    PACK_DUAL       = 1   /* two records: both endpoints via entity_b */
} PackMode;

static int pack_bond_result(InteractionResult *ir, PackMode mode)
{
    EntityRef ea, eb;
    int b, nrec = 0;
    double fxa, fya, fza, fxb, fyb, fzb, nx, ny, nz, gap;

    interaction_result_clear(ir);
    ea.type = ENTITY_SPHERE;
    eb.type = ENTITY_SPHERE;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (!bond_force_pair(b, &fxa, &fya, &fza, &fxb, &fyb, &fzb,
                             &nx, &ny, &nz, &gap))
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];

        if (mode == PACK_SINGLE_B) {
            ea.id = a;
            eb.id = c;
            if (interaction_result_append(ir, ea, eb, nx, ny, nz, gap,
                                          fxb, fyb, fzb, 1) != 0)
                return -1;
            nrec++;
        } else {
            ea.id = c;
            eb.id = a;
            if (interaction_result_append(ir, ea, eb, nx, ny, nz, gap,
                                          fxa, fya, fza, 1) != 0)
                return -1;
            nrec++;
            ea.id = a;
            eb.id = c;
            if (interaction_result_append(ir, ea, eb, nx, ny, nz, gap,
                                          fxb, fyb, fzb, 1) != 0)
                return -1;
            nrec++;
        }
    }
    return nrec;
}

static double max_bond_action_reaction_residual(void)
{
    int b;
    double max_r = 0.0;
    for (b = 0; b < bond_num; ++b) {
        double fxa, fya, fza, fxb, fyb, fzb, nx, ny, nz, gap, rx, ry, rz, mag;
        if (!bond_force_pair(b, &fxa, &fya, &fza, &fxb, &fyb, &fzb,
                             &nx, &ny, &nz, &gap))
            continue;
        rx = fxa + fxb;
        ry = fya + fyb;
        rz = fza + fzb;
        mag = sqrt(rx * rx + ry * ry + rz * rz);
        if (mag > max_r) max_r = mag;
    }
    return max_r;
}

static int run_path_b(InteractionResult *ir, PackMode mode, ForceSnapshot *out)
{
    clear_sphere_force();
    clear_node_force();
    if (pack_bond_result(ir, mode) < 0) return -1;
    if (interaction_assembly_apply(ir, NULL) != 0) return -1;
    snapshot_sphere(out);
    force_mapping_proxy_to_tet();
    snapshot_node(out);
    return 0;
}

static int run_path_a(ForceSnapshot *out)
{
    clear_sphere_force();
    clear_node_force();
    bond_compute_force();
    snapshot_sphere(out);
    force_mapping_proxy_to_tet();
    snapshot_node(out);
    return 0;
}

int main(void)
{
    InteractionResult ir;
    ForceSnapshot snap_a, snap_b1, snap_b2;
    FILE *fp;
    int i, n_active_bonds = 0, n_rec_single = 0, n_rec_dual = 0;
    double d_sf_single, d_nf_single, d_sf_dual, d_nf_dual;
    double ar_path_a, sum_ax, sum_ay, sum_az, sum_bx, sum_by, sum_bz;
    double sum_nax, sum_nay, sum_naz, sum_nbx, sum_nby, sum_nbz;
    int pass_ba_dual, pass_bb_dual, pass_bc;
    int verdict_dual;

    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;
    if (snapshot_alloc(&snap_a, 16384, 32768) != 0
        || snapshot_alloc(&snap_b1, 16384, 32768) != 0
        || snapshot_alloc(&snap_b2, 16384, 32768) != 0
        || interaction_result_init(&ir, 4096) != 0) {
        prototype_finalize();
        return 1;
    }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, NULL) != 0
        || gen_global_spheres(RD, R_SPHERE, SPACING, 1.0) != 0
        || sphere_find_host_tet() != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b1); snapshot_free(&snap_b2);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = 1.5 * SPACING;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b1); snapshot_free(&snap_b2);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }

    for (i = 0; i < bond_num; ++i) {
        bond_ft[i] = 0.0;
        if (bond_active[i] == BOND_ACTIVE) n_active_bonds++;
    }

    /* Small deterministic perturbation for nonzero bond forces. */
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] == MOTION_FREE)
            sphere_y[i] += 1.0e-6 * (double)(i % 7 + 1);
    }

    if (run_path_a(&snap_a) != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b1); snapshot_free(&snap_b2);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    ar_path_a = max_bond_action_reaction_residual();

    n_rec_single = pack_bond_result(&ir, PACK_SINGLE_B);
    if (run_path_b(&ir, PACK_SINGLE_B, &snap_b1) != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b1); snapshot_free(&snap_b2);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    d_sf_single = max_abs_sphere_diff(&snap_a, &snap_b1);
    d_nf_single = max_abs_node_diff(&snap_a, &snap_b1);

    n_rec_dual = pack_bond_result(&ir, PACK_DUAL);
    if (run_path_b(&ir, PACK_DUAL, &snap_b2) != 0) {
        snapshot_free(&snap_a); snapshot_free(&snap_b1); snapshot_free(&snap_b2);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    d_sf_dual = max_abs_sphere_diff(&snap_a, &snap_b2);
    d_nf_dual = max_abs_node_diff(&snap_a, &snap_b2);

    sum_sphere_force(&sum_ax, &sum_ay, &sum_az);
    clear_sphere_force();
    bond_compute_force();
    sum_sphere_force(&sum_bx, &sum_by, &sum_bz);

    sum_node_force(&sum_nax, &sum_nay, &sum_naz);
    memcpy(sphere_fx, snap_b2.sfx, sizeof(double) * (size_t)sphere_num);
    memcpy(sphere_fy, snap_b2.sfy, sizeof(double) * (size_t)sphere_num);
    memcpy(sphere_fz, snap_b2.sfz, sizeof(double) * (size_t)sphere_num);
    clear_node_force();
    force_mapping_proxy_to_tet();
    sum_node_force(&sum_nbx, &sum_nby, &sum_nbz);

    pass_ba_dual = (d_sf_dual <= TOL_SF);
    pass_bb_dual = (d_nf_dual <= TOL_NF);
    pass_bc = (ar_path_a <= TOL_SF);
    verdict_dual = (pass_ba_dual && pass_bb_dual && pass_bc);

    fp = fopen(OUT_DIR "/c3_b_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "active_bonds,%d\n", n_active_bonds);
        fprintf(fp, "result_records_single_b,%d\n", n_rec_single);
        fprintf(fp, "result_records_dual,%d\n", n_rec_dual);
        fprintf(fp, "delta_sphere_f_single,max,%.16e\n", d_sf_single);
        fprintf(fp, "delta_node_f_single,max,%.16e\n", d_nf_single);
        fprintf(fp, "delta_sphere_f_dual,max,%.16e\n", d_sf_dual);
        fprintf(fp, "delta_node_f_dual,max,%.16e\n", d_nf_dual);
        fprintf(fp, "action_reaction_residual_path_a,%.16e\n", ar_path_a);
        fprintf(fp, "sum_sphere_fx_path_a,%.16e\n", sum_bx);
        fprintf(fp, "sum_sphere_fy_path_a,%.16e\n", sum_by);
        fprintf(fp, "sum_sphere_fz_path_a,%.16e\n", sum_bz);
        fprintf(fp, "sum_node_fx_dual_mapped,%.16e\n", sum_nbx);
        fprintf(fp, "sum_node_fy_dual_mapped,%.16e\n", sum_nby);
        fprintf(fp, "sum_node_fz_dual_mapped,%.16e\n", sum_nbz);
        fprintf(fp, "C3_Ba_dual_pass,%d\n", pass_ba_dual);
        fprintf(fp, "C3_Bb_dual_pass,%d\n", pass_bb_dual);
        fprintf(fp, "C3_Bc_pass,%d\n", pass_bc);
        fprintf(fp, "transmission_dual_validated,%d\n", verdict_dual);
        fprintf(fp, "transmission_single_b_supported,%d\n", d_sf_single <= TOL_SF);
        fclose(fp);
    }

    printf("[C3-B] bonds=%d active=%d\n", bond_num, n_active_bonds);
    printf("[C3-B] d_sf single=%.3e dual=%.3e | d_nf single=%.3e dual=%.3e\n",
           d_sf_single, d_sf_dual, d_nf_single, d_nf_dual);
    printf("[C3-B] action_reaction=%.3e | dual_validated=%s\n",
           ar_path_a, verdict_dual ? "YES" : "NO");

    snapshot_free(&snap_a);
    snapshot_free(&snap_b1);
    snapshot_free(&snap_b2);
    interaction_result_free(&ir);
    prototype_finalize();
    printf("[C3-B] done -> " OUT_DIR "\n");
    return verdict_dual ? 0 : 1;
}
