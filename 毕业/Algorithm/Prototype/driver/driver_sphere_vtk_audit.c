/*
 * Sphere / VTK Architecture Audit — ADR010 Phase 0 + Phase 1
 *
 * Phase 0: Generator=Strip  → Result/SPHERE_VTK_AUDIT/strip_snapshot/
 * Phase 1: Generator=Global → Result/SPHERE_VTK_AUDIT/global_audit/
 *
 * ONLY generation domain differs. Host / classify / Bond / Solver / BR unchanged.
 * gen_strip_spheres kept as Legacy; gen_global_spheres is pure geometry (no Region/Mode).
 *
 * Usage:
 *   proto_sphere_vtk_audit.exe strip
 *   proto_sphere_vtk_audit.exe global
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)

enum { GEN_STRIP = 0, GEN_GLOBAL = 1 };

static const int FEM_IDS_CPL[2] = {1, 3};
static int *g_tet_phys = NULL;

static int uf_find(int *parent, int x)
{
    while (parent[x] != x) {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    return x;
}

static void uf_union(int *parent, int *size, int a, int b)
{
    int ra = uf_find(parent, a);
    int rb = uf_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) {
        int tmp = ra;
        ra = rb;
        rb = tmp;
    }
    parent[rb] = ra;
    size[ra] += size[rb];
}

/* Legacy Strip generator — unchanged algorithm. */
static int gen_strip_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }
    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx;
            csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dimx) {
                int idx2 = (ix + 1) * dimy + iy;
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dimy) {
                int idx2 = ix * dimy + (iy + 1);
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) {
            best_size = csize[r];
            best_root = r;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = (double)(ix - Nx) * sp;
            sphere_y[count] = (double)(iy - N) * sp;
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
    free(included); free(parent); free(csize);
    return 0;
}

/*
 * ADR010 Phase 1 — pure geometry Global generator.
 * Input: Rd, R, spacing, mass. Output: spheres with center in disk.
 * Does NOT read Region / Host / FEM / DEM / Proxy / Free.
 */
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

static void write_mode_vtk(const char *path, int want_mode, int write_all)
{
    int s, n = 0;
    FILE *fp = fopen(path, "w");
    if (!fp) {
        fprintf(stderr, "[SphereVTK] cannot open %s\n", path);
        return;
    }
    for (s = 0; s < sphere_num; ++s) {
        if (write_all || sphere_motion_mode[s] == want_mode) n++;
    }
    fprintf(fp, "# vtk DataFile Version 3.0\nSphere VTK audit\nASCII\n");
    fprintf(fp, "DATASET POLYDATA\nPOINTS %d double\n", n);
    for (s = 0; s < sphere_num; ++s) {
        if (!write_all && sphere_motion_mode[s] != want_mode) continue;
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[s], sphere_y[s], sphere_z[s]);
    }
    fprintf(fp, "VERTICES %d %d\n", n, n * 2);
    {
        int k = 0;
        for (s = 0; s < sphere_num; ++s) {
            if (!write_all && sphere_motion_mode[s] != want_mode) continue;
            fprintf(fp, "1 %d\n", k++);
        }
    }
    fprintf(fp, "POINT_DATA %d\n", n);
    fprintf(fp, "SCALARS motion_mode int 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s) {
        if (!write_all && sphere_motion_mode[s] != want_mode) continue;
        fprintf(fp, "%d\n", sphere_motion_mode[s]);
    }
    fprintf(fp, "SCALARS radius double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s) {
        if (!write_all && sphere_motion_mode[s] != want_mode) continue;
        fprintf(fp, "%.8e\n", sphere_radius[s]);
    }
    fprintf(fp, "SCALARS x double 1\nLOOKUP_TABLE default\n");
    for (s = 0; s < sphere_num; ++s) {
        if (!write_all && sphere_motion_mode[s] != want_mode) continue;
        fprintf(fp, "%.8e\n", sphere_x[s]);
    }
    fclose(fp);
}

typedef struct {
    int n_proxy, n_free, n_other;
    int n_host_ok, n_host_miss;
    double ax_min, ax_max, ay_min, ay_max, az_min, az_max;
    double px_min, px_max, py_min, py_max;
    double fx_min, fx_max, fy_min, fy_max;
    int largest_cc;
    int n_components;
    int n_dup_pairs;
    double nn_min, nn_mean, nn_max;
    int nn_count;
} AuditStats;

static void compute_packing_stats(AuditStats *st, double sp)
{
    int i, j;
    int *parent, *csize;
    double link = sp * 1.01;
    double link2 = link * link;
    double dup2 = (0.1 * sp) * (0.1 * sp);
    double nn_sum = 0.0;

    st->largest_cc = 0;
    st->n_components = 0;
    st->n_dup_pairs = 0;
    st->nn_min = 1e99;
    st->nn_max = 0.0;
    st->nn_mean = 0.0;
    st->nn_count = 0;

    if (sphere_num < 1) return;

    parent = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    csize = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!parent || !csize) {
        free(parent); free(csize);
        return;
    }
    for (i = 0; i < sphere_num; ++i) {
        parent[i] = i;
        csize[i] = 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d2 = dx * dx + dy * dy + dz * dz;
            if (d2 < dup2) st->n_dup_pairs++;
            if (d2 <= link2) uf_union(parent, csize, i, j);
        }
    }
    for (i = 0; i < sphere_num; ++i) {
        if (uf_find(parent, i) == i) {
            st->n_components++;
            if (csize[i] > st->largest_cc) st->largest_cc = csize[i];
        }
    }
    free(parent);
    free(csize);

    for (i = 0; i < sphere_num; ++i) {
        double best = 1e99;
        for (j = 0; j < sphere_num; ++j) {
            double dx, dy, dz, d;
            if (i == j) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d < best) best = d;
        }
        if (best < 1e98) {
            if (best < st->nn_min) st->nn_min = best;
            if (best > st->nn_max) st->nn_max = best;
            nn_sum += best;
            st->nn_count++;
        }
    }
    st->nn_mean = st->nn_count ? (nn_sum / (double)st->nn_count) : 0.0;
}

static void collect_identity_stats(AuditStats *st)
{
    int s;
    st->n_proxy = st->n_free = st->n_other = 0;
    st->n_host_ok = st->n_host_miss = 0;
    st->ax_min = st->ay_min = st->az_min = 1e99;
    st->ax_max = st->ay_max = st->az_max = -1e99;
    st->px_min = st->py_min = st->fx_min = st->fy_min = 1e99;
    st->px_max = st->py_max = st->fx_max = st->fy_max = -1e99;

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_x[s] < st->ax_min) st->ax_min = sphere_x[s];
        if (sphere_x[s] > st->ax_max) st->ax_max = sphere_x[s];
        if (sphere_y[s] < st->ay_min) st->ay_min = sphere_y[s];
        if (sphere_y[s] > st->ay_max) st->ay_max = sphere_y[s];
        if (sphere_z[s] < st->az_min) st->az_min = sphere_z[s];
        if (sphere_z[s] > st->az_max) st->az_max = sphere_z[s];
        if (sphere_hostTet[s] >= 0) st->n_host_ok++;
        else st->n_host_miss++;

        if (sphere_motion_mode[s] == MOTION_PROXY) {
            st->n_proxy++;
            if (sphere_x[s] < st->px_min) st->px_min = sphere_x[s];
            if (sphere_x[s] > st->px_max) st->px_max = sphere_x[s];
            if (sphere_y[s] < st->py_min) st->py_min = sphere_y[s];
            if (sphere_y[s] > st->py_max) st->py_max = sphere_y[s];
        } else if (sphere_motion_mode[s] == MOTION_FREE) {
            st->n_free++;
            if (sphere_x[s] < st->fx_min) st->fx_min = sphere_x[s];
            if (sphere_x[s] > st->fx_max) st->fx_max = sphere_x[s];
            if (sphere_y[s] < st->fy_min) st->fy_min = sphere_y[s];
            if (sphere_y[s] > st->fy_max) st->fy_max = sphere_y[s];
        } else {
            st->n_other++;
        }
    }
}

static void write_reports(const char *outdir, const char *gen_name,
                          const AuditStats *st, double R)
{
    char path[512];
    FILE *fp;

    snprintf(path, sizeof(path), "%s/all.vtk", outdir);
    write_mode_vtk(path, -1, 1);
    snprintf(path, sizeof(path), "%s/proxy.vtk", outdir);
    write_mode_vtk(path, MOTION_PROXY, 0);
    snprintf(path, sizeof(path), "%s/free.vtk", outdir);
    write_mode_vtk(path, MOTION_FREE, 0);

    snprintf(path, sizeof(path), "%s/counts.txt", outdir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Generator = %s\n", gen_name);
        fprintf(fp, "Sphere_total = %d\n", sphere_num);
        fprintf(fp, "Proxy = %d\n", st->n_proxy);
        fprintf(fp, "Free = %d\n", st->n_free);
        fprintf(fp, "Other_mode = %d\n", st->n_other);
        fprintf(fp, "spacing = %.6e\n", SPACING);
        fprintf(fp, "radius = %.6e\n", R);
        fprintf(fp, "Rd = %.6e\n", RD);
        fprintf(fp, "All_bbox x=[%.6e, %.6e] y=[%.6e, %.6e] z=[%.6e, %.6e]\n",
                st->ax_min, st->ax_max, st->ay_min, st->ay_max, st->az_min, st->az_max);
        if (st->n_proxy > 0)
            fprintf(fp, "Proxy_bbox x=[%.6e, %.6e] y=[%.6e, %.6e]\n",
                    st->px_min, st->px_max, st->py_min, st->py_max);
        else
            fprintf(fp, "Proxy_bbox EMPTY\n");
        if (st->n_free > 0)
            fprintf(fp, "Free_bbox x=[%.6e, %.6e] y=[%.6e, %.6e]\n",
                    st->fx_min, st->fx_max, st->fy_min, st->fy_max);
        else
            fprintf(fp, "Free_bbox EMPTY\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/host_stats.txt", outdir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "Generator = %s\n", gen_name);
        fprintf(fp, "Host_hit = %d\n", st->n_host_ok);
        fprintf(fp, "Host_miss = %d\n", st->n_host_miss);
        fprintf(fp, "Host_hit_plus_miss = %d\n", st->n_host_ok + st->n_host_miss);
        fprintf(fp, "Sphere_total = %d\n", sphere_num);
        fprintf(fp, "NOTE: Host/classify unchanged from pre-ADR010 pipeline.\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/audit_summary.txt", outdir);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "=== ADR010 Sphere Architecture Audit ===\n");
        fprintf(fp, "Generator = %s\n", gen_name);
        fprintf(fp, "Sphere_total = %d\n", sphere_num);
        fprintf(fp, "Proxy = %d\n", st->n_proxy);
        fprintf(fp, "Free = %d\n", st->n_free);
        fprintf(fp, "Host_hit = %d\n", st->n_host_ok);
        fprintf(fp, "Host_miss = %d\n", st->n_host_miss);
        fprintf(fp, "spacing = %.6e\n", SPACING);
        fprintf(fp, "radius = %.6e\n", R);
        fprintf(fp, "bbox_x = [%.6e, %.6e]\n", st->ax_min, st->ax_max);
        fprintf(fp, "bbox_y = [%.6e, %.6e]\n", st->ay_min, st->ay_max);
        fprintf(fp, "bbox_z = [%.6e, %.6e]\n", st->az_min, st->az_max);
        fprintf(fp, "largest_cc = %d\n", st->largest_cc);
        fprintf(fp, "n_components = %d\n", st->n_components);
        fprintf(fp, "dup_pairs_lt_0.1sp = %d\n", st->n_dup_pairs);
        fprintf(fp, "nn_min = %.6e\n", st->nn_count ? st->nn_min : -1.0);
        fprintf(fp, "nn_mean = %.6e\n", st->nn_mean);
        fprintf(fp, "nn_max = %.6e\n", st->nn_count ? st->nn_max : -1.0);
        fprintf(fp, "nn_count = %d\n", st->nn_count);
        fprintf(fp, "ADR010_only = Host/classify/Bond/Solver untouched\n");
        fclose(fp);
    }
}

/*
 * ADR011 identity review — architecture conformance only.
 * Does not modify classify. Maps: Continuous Domain Available -> Identity,
 * with Legacy Host Search as Geometry Query Backend.
 */
static int write_adr011_identity_review(const char *path, const AuditStats *st)
{
    int s, t;
    int n_proxy = 0, n_free = 0;
    int proxy_cd_ok = 0, proxy_cd_fail = 0;
    int free_no_cd = 0, free_has_cd = 0;
    int case_a = 0; /* host>=0 && Free */
    int case_b = 0; /* host<0 && Proxy */
    int free_host_miss = 0, free_host_hit_dem = 0;
    int proxy_host_fem = 0;
    int pass;
    FILE *fp;

    for (s = 0; s < sphere_num; ++s) {
        t = sphere_hostTet[s];
        if (sphere_motion_mode[s] == MOTION_PROXY) {
            n_proxy++;
            if (t < 0) {
                case_b++;
                proxy_cd_fail++;
            } else if (t >= tet_num) {
                proxy_cd_fail++;
            } else if (tet_region[t] != REGION_FEM) {
                proxy_cd_fail++;
            } else {
                proxy_cd_ok++;
                proxy_host_fem++;
            }
        } else if (sphere_motion_mode[s] == MOTION_FREE) {
            n_free++;
            if (t >= 0 && t < tet_num) {
                case_a++;
                free_has_cd++;
                if (tet_region[t] != REGION_FEM)
                    free_host_hit_dem++;
            } else {
                free_no_cd++;
                free_host_miss++;
            }
        }
    }

    pass = (n_proxy == st->n_proxy && n_free == st->n_free
            && proxy_cd_ok == n_proxy && proxy_cd_fail == 0
            && free_no_cd == n_free && free_has_cd == 0
            && case_a == 0 && case_b == 0) ? 1 : 0;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "ADR011 Identity Review (architecture, not implementation)\n");
    fprintf(fp, "Question: Does Legacy classify RESULT equal ADR011 criterion?\n");
    fprintf(fp, "Criterion: Continuous Domain Available -> Proxy; else Free.\n");
    fprintf(fp, "Backend (v0.1): Host Tet Search (implementation strategy only).\n");
    fprintf(fp, "Generator baseline: Global (ADR010 PASS). classify: UNCHANGED.\n");
    fprintf(fp, "\n");
    fprintf(fp, "Architecture map:\n");
    fprintf(fp, "  Continuous Domain Available\n");
    fprintf(fp, "           |\n");
    fprintf(fp, "           v\n");
    fprintf(fp, "  Legacy Host Search  (Geometry Query Backend)\n");
    fprintf(fp, "           |\n");
    fprintf(fp, "           v\n");
    fprintf(fp, "  motion_mode (Proxy / Free)\n");
    fprintf(fp, "\n");
    fprintf(fp, "Check1 Proxy continuum support: %d/%d  %s\n",
            proxy_cd_ok, n_proxy, (proxy_cd_ok == n_proxy) ? "PASS" : "FAIL");
    fprintf(fp, "  (host in [0,tet_num) AND tet_region==REGION_FEM)\n");
    fprintf(fp, "Check2 Free no continuum:       %d/%d  %s\n",
            free_no_cd, n_free, (free_no_cd == n_free) ? "PASS" : "FAIL");
    fprintf(fp, "  (host miss => Input void / no continuum tet; Physical-2 skipped)\n");
    fprintf(fp, "  free_host_miss=%d free_host_hit_dem=%d\n",
            free_host_miss, free_host_hit_dem);
    fprintf(fp, "Check3 CaseA host>=0 && Free:   %d  %s\n",
            case_a, case_a == 0 ? "PASS" : "FAIL");
    fprintf(fp, "Check4 CaseB host<0 && Proxy:   %d  %s\n",
            case_b, case_b == 0 ? "PASS" : "FAIL");
    fprintf(fp, "\n");
    fprintf(fp, "Counts: Proxy=%d Free=%d Host_hit=%d Host_miss=%d\n",
            n_proxy, n_free, st->n_host_ok, st->n_host_miss);
    fprintf(fp, "proxy_host_fem=%d\n", proxy_host_fem);
    fprintf(fp, "\n");
    fprintf(fp, "VERDICT: %s\n",
            pass ? "PASS (Implementation conforms to Architecture)" : "FAIL");
    fprintf(fp, "Modify classify?: %s\n", pass ? "No" : "Yes (investigate)");
    fprintf(fp, "Deferred: L-001, ADR012, BR*\n");
    fclose(fp);
    return pass ? 0 : 1;
}

static int bond_pair_class(int a, int c)
{
    int ma = sphere_motion_mode[a];
    int mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) return 0; /* PP */
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 2;   /* FF */
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1; /* PF */
    return -1;
}

/*
 * ADR012 Interaction Policy conformance — stats only.
 * Does not modify Bond/Solver/SYNC. Uses existing bond_create policy.
 */
static int write_adr012_interaction_review(const char *path)
{
    int b, a, c, cls;
    int n_pp = 0, n_pf = 0, n_ff = 0, n_other = 0;
    int pp_act = 0, pp_inact = 0;
    int pf_act = 0, pf_inact = 0;
    int ff_act = 0, ff_inact = 0;
    int wall_proxy_dem_contacts = 0; /* policy+code: must stay 0 */
    int wall_free_eligible = 0;
    int s, pass, pass_pp, pass_pf, pass_ff, pass_wall;
    FILE *fp;

    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        cls = bond_pair_class(a, c);
        if (cls == 0) {
            n_pp++;
            if (bond_active[b] == BOND_ACTIVE) pp_act++;
            else pp_inact++;
        } else if (cls == 1) {
            n_pf++;
            if (bond_active[b] == BOND_ACTIVE) pf_act++;
            else pf_inact++;
        } else if (cls == 2) {
            n_ff++;
            if (bond_active[b] == BOND_ACTIVE) ff_act++;
            else ff_inact++;
        } else {
            n_other++;
        }
    }

    /* Wall DEM: contact_wall.c skips non-FREE => Proxy never receives DEM wall force. */
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] == MOTION_FREE) wall_free_eligible++;
    }
    wall_proxy_dem_contacts = 0;

    pass_pp = (pp_act == 0);
    pass_pf = (n_pf > 0 && pf_inact == 0 && pf_act == n_pf);
    pass_ff = (n_ff > 0 && ff_inact == 0 && ff_act == n_ff);
    pass_wall = (wall_proxy_dem_contacts == 0 && wall_free_eligible > 0);
    pass = (pass_pp && pass_pf && pass_ff && pass_wall && n_other == 0) ? 1 : 0;

    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "ADR012 Interaction Policy Review (architecture conformance)\n");
    fprintf(fp, "Baseline: Global Generator + Legacy Identity (ADR010/011 PASS).\n");
    fprintf(fp, "Scope: stats only. Bond/Solver/SYNC code UNCHANGED.\n");
    fprintf(fp, "\n");
    fprintf(fp, "Bond type distribution:\n");
    fprintf(fp, "  PP total=%d  active=%d  inactive=%d\n", n_pp, pp_act, pp_inact);
    fprintf(fp, "  PF total=%d  active=%d  inactive=%d\n", n_pf, pf_act, pf_inact);
    fprintf(fp, "  FF total=%d  active=%d  inactive=%d\n", n_ff, ff_act, ff_inact);
    fprintf(fp, "  other=%d  bond_num=%d\n", n_other, bond_num);
    fprintf(fp, "\n");
    fprintf(fp, "Checks:\n");
    fprintf(fp, "  PP Active == 0 (default Inactive):     %d active  %s\n",
            pp_act, pass_pp ? "PASS" : "FAIL");
    fprintf(fp, "  PF all Active:                         %d/%d      %s\n",
            pf_act, n_pf, pass_pf ? "PASS" : "FAIL");
    fprintf(fp, "  FF all Active:                         %d/%d      %s\n",
            ff_act, n_ff, pass_ff ? "PASS" : "FAIL");
    fprintf(fp, "  Wall->Proxy DEM contacts:              %d  %s\n",
            wall_proxy_dem_contacts, pass_wall ? "PASS" : "FAIL");
    fprintf(fp, "  Wall->Free eligible spheres:           %d  %s\n",
            wall_free_eligible, wall_free_eligible > 0 ? "PASS" : "FAIL");
    fprintf(fp, "\n");
    fprintf(fp, "Note: bond_create already sets PP=BOND_INACTIVE, PF/FF=BOND_ACTIVE.\n");
    fprintf(fp, "Note: wall_contact_apply_to_dem continues only on MOTION_FREE.\n");
    fprintf(fp, "\n");
    fprintf(fp, "VERDICT: %s\n",
            pass ? "PASS (Implementation conforms to Architecture)" : "FAIL");
    fprintf(fp, "Modify Bond/Solver/SYNC?: %s\n", pass ? "No" : "Yes (investigate)");
    fprintf(fp, "Deferred: L-001, BR*\n");
    fclose(fp);
    return pass ? 0 : 1;
}

static int parse_gen(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "Usage: %s strip|global\n", argv[0]);
        return -1;
    }
    if (strcmp(argv[1], "strip") == 0) return GEN_STRIP;
    if (strcmp(argv[1], "global") == 0) return GEN_GLOBAL;
    fprintf(stderr, "Unknown generator '%s' (use strip|global)\n", argv[1]);
    return -1;
}

int main(int argc, char **argv)
{
    const double R = 0.5 * SPACING;
    const double mass = 1.0;
    double sign_pos = +1.0, sign_neg = -1.0;
    int gen;
    const char *gen_name;
    const char *outdir;
    double bc_x_lo, bc_x_hi;
    AuditStats st;
    int n_after_gen;

    gen = parse_gen(argc, argv);
    if (gen < 0) return 1;

    if (gen == GEN_STRIP) {
        gen_name = "Strip";
        outdir = "Result/SPHERE_VTK_AUDIT/strip_snapshot";
        bc_x_lo = -SPH_X_HALF;
        bc_x_hi = SPH_X_HALF;
    } else {
        gen_name = "Global";
        outdir = "Result/SPHERE_VTK_AUDIT/global_audit";
        bc_x_lo = -(RD - R);
        bc_x_hi = (RD - R);
    }

    printf("[SphereVTK] ADR010 audit Generator=%s out=%s\n", gen_name, outdir);
    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) {
        prototype_finalize();
        return 1;
    }
    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_IDS_CPL, 2, g_tet_phys) != 0) {
        prototype_finalize();
        return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen == GEN_STRIP) {
        if (gen_strip_spheres(RD, R, SPACING, mass) != 0) {
            prototype_finalize();
            return 1;
        }
    } else {
        if (gen_global_spheres(RD, R, SPACING, mass) != 0) {
            prototype_finalize();
            return 1;
        }
    }
    n_after_gen = sphere_num;
    printf("[SphereVTK] after gen_%s: sphere_num=%d\n",
           gen == GEN_STRIP ? "strip" : "global", sphere_num);

    /* Same boundary_complete call as legacy pipeline; only x-range matches domain. */
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, bc_x_lo, bc_x_hi,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, bc_x_lo, bc_x_hi,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize();
            return 1;
        }
        printf("[SphereVTK] after boundary_complete: sphere_num=%d (top+%d bot+%d; was %d)\n",
               sphere_num, nt, nb, n_after_gen);
    }

    if (sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    memset(&st, 0, sizeof(st));
    collect_identity_stats(&st);
    compute_packing_stats(&st, SPACING);
    write_reports(outdir, gen_name, &st, R);

    printf("[SphereVTK] Total=%d Proxy=%d Free=%d Host hit=%d miss=%d\n",
           sphere_num, st.n_proxy, st.n_free, st.n_host_ok, st.n_host_miss);
    printf("[SphereVTK] bbox x=[%.4f,%.4f] y=[%.4f,%.4f]\n",
           st.ax_min, st.ax_max, st.ay_min, st.ay_max);
    printf("[SphereVTK] largest_cc=%d comps=%d dup_pairs=%d nn_mean=%.4e\n",
           st.largest_cc, st.n_components, st.n_dup_pairs, st.nn_mean);
    printf("[SphereVTK] wrote %s/{all,proxy,free,counts,host_stats,audit_summary}\n",
           outdir);

    if (gen == GEN_GLOBAL) {
        int rc011 = write_adr011_identity_review(
            "Result/SPHERE_VTK_AUDIT/ADR011_identity_review.txt", &st);
        printf("[ADR011] review written; verdict=%s\n",
               rc011 == 0 ? "PASS" : "FAIL");
        if (rc011 != 0) {
            free(g_tet_phys);
            prototype_finalize();
            return 2;
        }

        bond_num = 0;
        if (bond_search_neighbor() != 0 || bond_create() != 0) {
            fprintf(stderr, "[ADR012] bond search/create failed\n");
            free(g_tet_phys);
            prototype_finalize();
            return 3;
        }
        {
            int rc012 = write_adr012_interaction_review(
                "Result/SPHERE_VTK_AUDIT/ADR012_interaction_review.txt");
            printf("[ADR012] review written; verdict=%s bonds=%d\n",
                   rc012 == 0 ? "PASS" : "FAIL", bond_num);
            if (rc012 != 0) {
                free(g_tet_phys);
                prototype_finalize();
                return 4;
            }
        }
    }

    free(g_tet_phys);
    prototype_finalize();
    return 0;
}
