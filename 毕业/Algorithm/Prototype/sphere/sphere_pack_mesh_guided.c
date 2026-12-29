/*
 * G1 Mesh-guided Packing (ADR027 Generator Independence).
 * Tet → size/seed prior → jitter → overlap reject → light relax → spheres.
 * Does NOT map Tet connectivity to Bond. Does NOT force balls onto the wall.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#include "proto_api.h"
#include "sphere_pack_clip.h"
#include "puredem_patch.h"

#ifndef G1_JITTER_ETA
#define G1_JITTER_ETA 0.25
#endif
#ifndef G1_BOUNDARY_ETA
#define G1_BOUNDARY_ETA 0.10
#endif
#ifndef G1_RELAX_ITERS
#define G1_RELAX_ITERS 80
#endif
#ifndef G1_BOUNDARY_BAND_FAC
#define G1_BOUNDARY_BAND_FAC 3.0 /* |c| > Rd - fac*R => near-boundary prior */
#endif

typedef struct {
    double x, y, z;
} G1Node;

typedef struct {
    double cx, cy, cz;
    double V;
    double R;
    int near_bdry;
} G1Cand;

static unsigned g1_rng;

static void g1_seed(unsigned s) { g1_rng = s ? s : 1u; }

static double g1_u01(void)
{
    g1_rng = g1_rng * 1664525u + 1013904223u;
    return (g1_rng >> 8) * (1.0 / 16777216.0);
}

static double g1_tet_vol6(double x0, double y0, double z0, double x1, double y1,
                          double z1, double x2, double y2, double z2, double x3,
                          double y3, double z3)
{
    double ax = x1 - x0, ay = y1 - y0, az = z1 - z0;
    double bx = x2 - x0, by = y2 - y0, bz = z2 - z0;
    double cx = x3 - x0, cy = y3 - y0, cz = z3 - z0;
    return ax * (by * cz - bz * cy) - ay * (bx * cz - bz * cx) +
           az * (bx * cy - by * cx);
}

/* Read msh2: volume tets with phys in {1,2,3}; keep those with centroid in disk. */
static int g1_load_tet_cands(const char *msh_path, double cx, double cy,
                             double Rd, double Rmin, double Rmax, G1Cand **out,
                             int *n_out, int *n_tet_all, int *n_tet_dem)
{
    FILE *fp;
    char line[512];
    G1Node *nodes = NULL;
    long *idmap = NULL;
    long max_id = 0;
    int n_nodes = 0, mode = 0, n_cand = 0, cap = 0;
    G1Cand *cand = NULL;
    int n_all = 0, n_dem = 0;

    *out = NULL;
    *n_out = 0;
    if (n_tet_all) *n_tet_all = 0;
    if (n_tet_dem) *n_tet_dem = 0;

    fp = fopen(msh_path, "r");
    if (!fp) {
        fprintf(stderr, "[G1] cannot open msh '%s'\n", msh_path);
        return -1;
    }

    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "$Nodes", 6) == 0) {
            long pos;
            int k;
            long id;
            double x, y, z;
            if (!fgets(line, sizeof(line), fp)) {
                fclose(fp);
                return -1;
            }
            n_nodes = atoi(line);
            if (n_nodes <= 0) {
                fclose(fp);
                return -1;
            }
            pos = ftell(fp);
            max_id = 0;
            for (k = 0; k < n_nodes; ++k) {
                if (!fgets(line, sizeof(line), fp)) {
                    fclose(fp);
                    return -1;
                }
                sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z);
                if (id > max_id) max_id = id;
            }
            idmap = (long *)malloc(sizeof(long) * (size_t)(max_id + 1));
            nodes = (G1Node *)malloc(sizeof(G1Node) * (size_t)n_nodes);
            if (!idmap || !nodes) {
                free(idmap);
                free(nodes);
                fclose(fp);
                return -1;
            }
            {
                long i;
                for (i = 0; i <= max_id; ++i) idmap[i] = -1;
            }
            fseek(fp, pos, SEEK_SET);
            for (k = 0; k < n_nodes; ++k) {
                if (!fgets(line, sizeof(line), fp)) {
                    free(idmap);
                    free(nodes);
                    fclose(fp);
                    return -1;
                }
                sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z);
                idmap[id] = k;
                nodes[k].x = x;
                nodes[k].y = y;
                nodes[k].z = z;
            }
            mode = 0;
        } else if (strncmp(line, "$Elements", 9) == 0) {
            int n_elem, e;
            if (!fgets(line, sizeof(line), fp)) {
                free(idmap);
                free(nodes);
                fclose(fp);
                return -1;
            }
            n_elem = atoi(line);
            for (e = 0; e < n_elem; ++e) {
                int elm_type, n_tags, phys = -1, t, nn;
                long nid[8];
                char *tok, *p;
                if (!fgets(line, sizeof(line), fp)) break;
                p = line;
                tok = strtok(p, " \t\r\n");
                if (!tok) continue;
                tok = strtok(NULL, " \t\r\n");
                if (!tok) continue;
                elm_type = atoi(tok);
                tok = strtok(NULL, " \t\r\n");
                if (!tok) continue;
                n_tags = atoi(tok);
                for (t = 0; t < n_tags; ++t) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) break;
                    if (t == 0) phys = atoi(tok);
                }
                if (elm_type != 4) {
                    /* skip non-tet */
                    continue;
                }
                for (nn = 0; nn < 4; ++nn) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) break;
                    nid[nn] = atol(tok);
                }
                if (nn < 4) continue;
                if (!(phys == 1 || phys == 2 || phys == 3)) continue;
                n_all++;
                {
                    long a = idmap[nid[0]], b = idmap[nid[1]], c = idmap[nid[2]],
                         d = idmap[nid[3]];
                    double v6, V, tcx, tcy, tcz, rr, Req;
                    G1Cand gc;
                    if (a < 0 || b < 0 || c < 0 || d < 0) continue;
                    v6 = g1_tet_vol6(nodes[a].x, nodes[a].y, nodes[a].z,
                                     nodes[b].x, nodes[b].y, nodes[b].z,
                                     nodes[c].x, nodes[c].y, nodes[c].z,
                                     nodes[d].x, nodes[d].y, nodes[d].z);
                    V = fabs(v6) / 6.0;
                    if (V <= 1.0e-30) continue;
                    tcx = 0.25 * (nodes[a].x + nodes[b].x + nodes[c].x +
                                  nodes[d].x);
                    tcy = 0.25 * (nodes[a].y + nodes[b].y + nodes[c].y +
                                  nodes[d].y);
                    tcz = 0.25 * (nodes[a].z + nodes[b].z + nodes[c].z +
                                  nodes[d].z);
                    (void)tcz;
                    rr = (tcx - cx) * (tcx - cx) + (tcy - cy) * (tcy - cy);
                    if (rr > Rd * Rd) continue;
                    n_dem++;
                    Req = pow(3.0 * V / (4.0 * M_PI), 1.0 / 3.0);
                    if (Req < Rmin) Req = Rmin;
                    if (Req > Rmax) Req = Rmax;
                    gc.cx = tcx;
                    gc.cy = tcy;
                    gc.cz = tcz;
                    gc.V = V;
                    gc.R = Req;
                    gc.near_bdry =
                        (sqrt(rr) > Rd - G1_BOUNDARY_BAND_FAC * Req) ? 1 : 0;
                    if (n_cand >= cap) {
                        int ncap = (cap > 0) ? (cap * 2) : 256;
                        G1Cand *nc =
                            (G1Cand *)realloc(cand, sizeof(G1Cand) * (size_t)ncap);
                        if (!nc) {
                            free(cand);
                            free(idmap);
                            free(nodes);
                            fclose(fp);
                            return -1;
                        }
                        cand = nc;
                        cap = ncap;
                    }
                    cand[n_cand++] = gc;
                }
            }
            mode = 0;
        }
        (void)mode;
    }
    fclose(fp);
    free(idmap);
    free(nodes);

    if (n_tet_all) *n_tet_all = n_all;
    if (n_tet_dem) *n_tet_dem = n_dem;
    *out = cand;
    *n_out = n_cand;
    return (n_cand > 0) ? 0 : -1;
}

static int g1_overlaps(int n, int i, double x, double y, double R, double sep)
{
    int j;
    for (j = 0; j < n; ++j) {
        double dx, dy, d, lim;
        if (j == i) continue;
        dx = x - sphere_x[j];
        dy = y - sphere_y[j];
        d = sqrt(dx * dx + dy * dy);
        lim = (R + sphere_radius[j]) * (1.0 + sep);
        if (d < lim) return 1;
    }
    return 0;
}

static void g1_clamp_disk(double cx, double cy, double Rd, int i)
{
    double dx = sphere_x[i] - cx;
    double dy = sphere_y[i] - cy;
    double r = sqrt(dx * dx + dy * dy);
    double rlim = (Rd - sphere_radius[i]) * (1.0 - 1.0e-12);
    if (rlim < 0.0) rlim = 0.0;
    if (r <= rlim || r < 1.0e-30) return;
    sphere_x[i] = cx + dx * (rlim / r);
    sphere_y[i] = cy + dy * (rlim / r);
}

/* One overlap-push sweep; returns max overlap (lim-d, clamped >=0). */
static double g1_relax_sweep(double cx, double cy, double Rd, int n,
                             double sep, double relax)
{
    int i, j;
    double ov_max = 0.0;
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            double lim = (sphere_radius[i] + sphere_radius[j]) * (1.0 + sep);
            double ov, push, ux, uy;
            if (d >= lim || d < 1.0e-18) continue;
            ov = lim - d;
            if (ov > ov_max) ov_max = ov;
            push = 0.5 * relax * ov;
            ux = dx / d;
            uy = dy / d;
            sphere_x[i] += push * ux;
            sphere_y[i] += push * uy;
            sphere_x[j] -= push * ux;
            sphere_y[j] -= push * uy;
        }
        g1_clamp_disk(cx, cy, Rd, i);
    }
    return ov_max;
}

static void g1_relax(double cx, double cy, double Rd, int n, int iters,
                     double sep, double relax)
{
    int it;
    for (it = 0; it < iters; ++it)
        (void)g1_relax_sweep(cx, cy, Rd, n, sep, relax);
}

static double g1_phi(int n, double Rd)
{
    int i;
    double sumR2 = 0.0;
    for (i = 0; i < n; ++i) sumR2 += sphere_radius[i] * sphere_radius[i];
    return (Rd > 0.0) ? (sumR2 / (Rd * Rd)) : 0.0;
}

/* Grow radii toward unit targets while keeping overlaps relaxable. */
static int g1_light_jam(double cx, double cy, double Rd, int n,
                        const double *R_unit, double *s_io, double sep,
                        double relax, double ds_init, double ds_tol,
                        int max_stage, int iter_stage)
{
    double s = (s_io && *s_io > 0.0) ? *s_io : 1.0;
    double ds = (ds_init > 0.0) ? ds_init : 0.02;
    int stage, i, it;
    if (n <= 0 || !R_unit) return -1;
    for (i = 0; i < n; ++i) {
        sphere_radius[i] = s * R_unit[i];
        g1_clamp_disk(cx, cy, Rd, i);
    }
    for (stage = 0; stage < max_stage && ds >= ds_tol; ++stage) {
        double s_try = s + ds;
        double ov = 0.0;
        if (s_try > 1.0) s_try = 1.0;
        for (i = 0; i < n; ++i) {
            sphere_radius[i] = s_try * R_unit[i];
            g1_clamp_disk(cx, cy, Rd, i);
        }
        for (it = 0; it < iter_stage; ++it) {
            ov = g1_relax_sweep(cx, cy, Rd, n, sep, relax);
            if (ov < sep * 0.5) break;
        }
        if (ov < sep * 2.0 || s_try <= s + 1.0e-15) {
            s = s_try;
            if (s >= 1.0 - 1.0e-12) break;
        } else {
            for (i = 0; i < n; ++i) {
                sphere_radius[i] = s * R_unit[i];
                g1_clamp_disk(cx, cy, Rd, i);
            }
            ds *= 0.5;
        }
    }
    if (s_io) *s_io = s;
    return 0;
}

/* Untethered void fill (ADR027 §8.4): no Tet binding, no wall-promote. */
static int g1_void_fill(double cx, double cy, double Rd, int *n_io,
                        double Rmin, double Rmax, double phi_tgt, int max_ins,
                        double sep, double relax, double rho, double thick)
{
    int n = *n_io, n_ins = 0, tries = 0, max_tries;
    if (n < 0 || max_ins <= 0) return 0;
    max_tries = max_ins * 80;
    while (n < proto_cap_sphere && n_ins < max_ins && tries < max_tries) {
        double R, x, y, rr, rlim, a, u;
        int k, ok = 0;
        tries++;
        if (g1_phi(n, Rd) >= phi_tgt) break;
        u = g1_u01();
        R = Rmin + u * (Rmax - Rmin);
        for (k = 0; k < 32; ++k) {
            a = 2.0 * M_PI * g1_u01();
            rr = Rd * sqrt(g1_u01());
            x = cx + rr * cos(a);
            y = cy + rr * sin(a);
            rlim = Rd - R;
            if (rlim < 0.0) break;
            {
                double dx = x - cx, dy = y - cy;
                double r = sqrt(dx * dx + dy * dy);
                if (r > rlim) {
                    if (r < 1.0e-18) continue;
                    x = cx + dx * (rlim / r);
                    y = cy + dy * (rlim / r);
                }
            }
            if (g1_overlaps(n, -1, x, y, R, sep)) continue;
            ok = 1;
            break;
        }
        if (!ok) continue;
        sphere_x[n] = x;
        sphere_y[n] = y;
        sphere_z[n] = 0.0;
        sphere_radius[n] = R;
        sphere_vx[n] = sphere_vy[n] = sphere_vz[n] = 0.0;
        sphere_fx[n] = sphere_fy[n] = sphere_fz[n] = 0.0;
        sphere_mass[n] = rho * M_PI * R * R * thick;
        if (sphere_motion_mode) sphere_motion_mode[n] = 0;
        n++;
        n_ins++;
        if ((n_ins % 8) == 0)
            g1_relax(cx, cy, Rd, n, 12, sep, relax);
    }
    *n_io = n;
    return n_ins;
}

int sphere_generate_disk_mesh_guided(const RandDensePackConfig *cfg,
                                     const char *msh_path,
                                     RandDensePackReport *rep)
{
    G1Cand *cand = NULL;
    int n_cand = 0, n_tet_all = 0, n_tet_dem = 0;
    int *ord = NULL;
    double *R_unit = NULL;
    int i, n = 0, n_try = 0, n_drop = 0, n_bdry = 0, n_void = 0, n_mesh = 0;
    double sep, relax, sumR2, s, phi_tgt;
    double eta = G1_JITTER_ETA;

    if (!cfg || !rep || !msh_path) return -1;
    memset(rep, 0, sizeof(*rep));
    if (cfg->Rd <= 0.0 || cfg->R_min <= 0.0 || cfg->R_max < cfg->R_min)
        return -1;

    if (g1_load_tet_cands(msh_path, cfg->cx, cfg->cy, cfg->Rd, cfg->R_min,
                          cfg->R_max, &cand, &n_cand, &n_tet_all,
                          &n_tet_dem) != 0) {
        fprintf(stderr, "[G1] tet candidate load failed\n");
        return -1;
    }

    ord = (int *)malloc(sizeof(int) * (size_t)n_cand);
    if (!ord) {
        free(cand);
        return -1;
    }
    for (i = 0; i < n_cand; ++i) ord[i] = i;
    /* Large-R first (stable packing), then seed-shuffled among equals via RNG. */
    g1_seed(cfg->seed);
    for (i = n_cand - 1; i > 0; --i) {
        int j = (int)(g1_u01() * (double)(i + 1));
        int t = ord[i];
        ord[i] = ord[j];
        ord[j] = t;
    }
    /* Sort by R descending (stable-ish: shuffle first then insertion by R). */
    {
        int a, b;
        for (a = 1; a < n_cand; ++a) {
            int key = ord[a];
            b = a - 1;
            while (b >= 0 && cand[ord[b]].R < cand[key].R) {
                ord[b + 1] = ord[b];
                b--;
            }
            ord[b + 1] = key;
        }
    }

    sep = (cfg->sep_eps > 0.0) ? cfg->sep_eps : 1.0e-9;
    relax = (cfg->relax > 0.0) ? cfg->relax : 1.0;
    s = (cfg->s_start > 0.0 && cfg->s_start <= 1.0) ? cfg->s_start : 0.90;
    phi_tgt = (cfg->phi_target > 0.0 && cfg->phi_target < 1.0) ? cfg->phi_target
                                                               : 0.84;
    sphere_num = 0;

    for (i = 0; i < n_cand && n < proto_cap_sphere; ++i) {
        const G1Cand *gc = &cand[ord[i]];
        double R_u = gc->R;
        double R = s * R_u;
        double x0 = gc->cx, y0 = gc->cy;
        double x, y;
        int k, ok = 0;
        /* near_bdry: only smaller jitter (mesh centroid stays the prior).
         * No radial remapping to Rd-R (that would be wall-promote). */
        double eta_use = gc->near_bdry ? G1_BOUNDARY_ETA : eta;
        n_try++;
        if (gc->near_bdry) n_bdry++;
        for (k = 0; k < 24; ++k) {
            double jx = (2.0 * g1_u01() - 1.0) * eta_use * R_u;
            double jy = (2.0 * g1_u01() - 1.0) * eta_use * R_u;
            x = x0 + jx;
            y = y0 + jy;
            {
                double dx = x - cfg->cx;
                double dy = y - cfg->cy;
                double rr = sqrt(dx * dx + dy * dy);
                double rlim = cfg->Rd - R;
                if (rlim < 0.0) break;
                if (rr > rlim) {
                    if (rr < 1.0e-18) continue;
                    x = cfg->cx + dx * (rlim / rr);
                    y = cfg->cy + dy * (rlim / rr);
                }
            }
            if (g1_overlaps(n, -1, x, y, R, sep)) continue;
            ok = 1;
            break;
        }
        if (!ok) {
            n_drop++;
            continue;
        }
        sphere_x[n] = x;
        sphere_y[n] = y;
        sphere_z[n] = 0.0;
        sphere_radius[n] = R;
        sphere_vx[n] = sphere_vy[n] = sphere_vz[n] = 0.0;
        sphere_fx[n] = sphere_fy[n] = sphere_fz[n] = 0.0;
        sphere_mass[n] = cfg->rho * M_PI * R * R * cfg->thickness;
        if (sphere_motion_mode) sphere_motion_mode[n] = 0; /* UNSET until classify */
        n++;
    }

    R_unit = (double *)malloc(sizeof(double) * (size_t)(n > 0 ? n : 1));
    if (!R_unit) {
        free(cand);
        free(ord);
        return -1;
    }
    for (i = 0; i < n; ++i) R_unit[i] = sphere_radius[i] / s;

    g1_relax(cfg->cx, cfg->cy, cfg->Rd, n, G1_RELAX_ITERS, sep, relax);
    /* Void at current (shrunk) scale first, then grow together. */
    n_mesh = n;
    n_void = g1_void_fill(cfg->cx, cfg->cy, cfg->Rd, &n, cfg->R_min * s,
                          cfg->R_max * s, phi_tgt * s * s, cfg->max_insert, sep,
                          relax, cfg->rho, cfg->thickness);
    {
        double *R2 = (double *)realloc(R_unit, sizeof(double) * (size_t)(n > 0 ? n : 1));
        int max_stage = (cfg->max_stage > 0) ? cfg->max_stage : 40;
        int iter_stage = (cfg->iter_per_stage > 0) ? cfg->iter_per_stage : 64;
        double ds_init = (cfg->ds_init > 0.0) ? cfg->ds_init : 0.02;
        double ds_tol = (cfg->ds_tol > 0.0) ? cfg->ds_tol : 1.0e-4;
        if (!R2) {
            free(R_unit);
            free(cand);
            free(ord);
            return -1;
        }
        R_unit = R2;
        for (i = 0; i < n; ++i) R_unit[i] = sphere_radius[i] / s;
        (void)g1_light_jam(cfg->cx, cfg->cy, cfg->Rd, n, R_unit, &s, sep, relax,
                           ds_init, ds_tol, max_stage, iter_stage);
    }
    /* Extra void at full scale if still under target. */
    n_void += g1_void_fill(cfg->cx, cfg->cy, cfg->Rd, &n, cfg->R_min, cfg->R_max,
                           phi_tgt, cfg->max_insert, sep, relax, cfg->rho,
                           cfg->thickness);
    {
        int it;
        double ov = 1.0;
        /* Clear geometric overlaps, then open a tiny hard gap for verify eps. */
        for (it = 0; it < 800 && ov > 1.0e-9; ++it)
            ov = g1_relax_sweep(cfg->cx, cfg->cy, cfg->Rd, n, 0.0, relax);
        for (it = 0; it < 200; ++it)
            ov = g1_relax_sweep(cfg->cx, cfg->cy, cfg->Rd, n, 1.0e-6, relax);
        printf("[G1] harden: ov_last=%.3e n=%d phi=%.4f\n", ov, n,
               g1_phi(n, cfg->Rd));
    }

    /* No cascade delete of soft overlaps: harden above already pushed them. */
    (void)0;

    for (i = 0; i < n; ++i) {
        double R = sphere_radius[i];
        sphere_mass[i] = cfg->rho * M_PI * R * R * cfg->thickness;
    }

    sumR2 = 0.0;
    rep->R_min_actual = 1.0e300;
    rep->R_max_actual = -1.0e300;
    rep->R_mean = 0.0;
    for (i = 0; i < n; ++i) {
        double R = sphere_radius[i];
        sumR2 += R * R;
        rep->R_mean += R;
        if (R < rep->R_min_actual) rep->R_min_actual = R;
        if (R > rep->R_max_actual) rep->R_max_actual = R;
    }
    if (n > 0) rep->R_mean /= (double)n;

    sphere_num = n;
    rep->n_spheres = n;
    rep->converged = 1;
    rep->s_final = s;
    rep->phi_jammed = (cfg->Rd > 0.0) ? (sumR2 / (cfg->Rd * cfg->Rd)) : 0.0;
    rep->phi_achieved = rep->phi_jammed;
    {
        double ming = 1.0e300;
        int j;
        for (i = 0; i < n; ++i) {
            for (j = i + 1; j < n; ++j) {
                double dx = sphere_x[i] - sphere_x[j];
                double dy = sphere_y[i] - sphere_y[j];
                double d = sqrt(dx * dx + dy * dy);
                double sumR = sphere_radius[i] + sphere_radius[j];
                double g = (sumR > 1.0e-30) ? (d / sumR - 1.0) : 0.0;
                if (g < ming) ming = g;
            }
        }
        rep->min_gap_rel = (n >= 2) ? ming : 0.0;
    }

    printf("[G1] mesh-guided: msh=%s tet_all=%d tet_dem=%d cand=%d "
           "mesh_keep=%d dropped=%d bdry_prior=%d void=%d s_final=%.4f "
           "phi=%.4f R=[%.6g,%.6g] mean=%.6g min_gap_rel=%.3e "
           "(NO wall-promote; Builder still independent)\n",
           msh_path, n_tet_all, n_tet_dem, n_cand, n_mesh, n_drop, n_bdry,
           n_void, s, rep->phi_jammed, rep->R_min_actual, rep->R_max_actual,
           rep->R_mean, rep->min_gap_rel);

    free(R_unit);
    free(cand);
    free(ord);
    (void)n_try;
    return (sphere_num > 0) ? 0 : -1;
}

/* Packing-only audit for G0/G1 fair compare. */
int packing_write_nearwall_audit(const char *path, double cx, double cy,
                                 double Rd, double plate_x_half,
                                 double z_alpha)
{
    FILE *fp;
    int i, j, n = sphere_num;
    int n_ov = 0, n_nw = 0, n_arc_top = 0, n_arc_bot = 0;
    double sumR2 = 0.0, min_drel = 1.0e300, max_void = 0.0;
    double *g_rad = NULL;
    double *ang = NULL;
    int *Z = NULL;
    int bins = 36, b;
    int arc_occ_top = 0, arc_occ_bot = 0;
    unsigned char *hit_top = NULL, *hit_bot = NULL;
    double phi, Zmean = 0.0;
    double g_sorted_tmp;
    double p50 = 0.0, p90 = 0.0;
    const double CORE = 0.30, POLAR = 0.80;

    if (!path || n <= 0) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    g_rad = (double *)malloc(sizeof(double) * (size_t)n);
    ang = (double *)malloc(sizeof(double) * (size_t)n);
    Z = (int *)calloc((size_t)n, sizeof(int));
    hit_top = (unsigned char *)calloc((size_t)bins, 1);
    hit_bot = (unsigned char *)calloc((size_t)bins, 1);
    if (!g_rad || !ang || !Z || !hit_top || !hit_bot) {
        free(g_rad);
        free(ang);
        free(Z);
        free(hit_top);
        free(hit_bot);
        fclose(fp);
        return -1;
    }

    if (z_alpha <= 0.0) z_alpha = 1.05;

    for (i = 0; i < n; ++i) {
        double dx = sphere_x[i] - cx;
        double dy = sphere_y[i] - cy;
        double r = sqrt(dx * dx + dy * dy);
        double R = sphere_radius[i];
        sumR2 += R * R;
        g_rad[i] = Rd - (r + R);
        ang[i] = atan2(dy, dx);
        if (g_rad[i] < 2.0 * R) n_nw++;
        /* loading arc: |x|<=plate_x_half and near outer rim */
        if (fabs(dx) <= plate_x_half + 1.0e-12 && g_rad[i] < 2.5 * R) {
            double a = atan2(fabs(dx), Rd); /* unused; use x bin */
            int bin = (int)floor((dx + plate_x_half) /
                                 (2.0 * plate_x_half + 1.0e-30) * bins);
            if (bin < 0) bin = 0;
            if (bin >= bins) bin = bins - 1;
            if (dy >= 0.0) {
                n_arc_top++;
                hit_top[bin] = 1;
            } else {
                n_arc_bot++;
                hit_bot[bin] = 1;
            }
            (void)a;
        }
        for (j = i + 1; j < n; ++j) {
            double ddx = sphere_x[i] - sphere_x[j];
            double ddy = sphere_y[i] - sphere_y[j];
            double d = sqrt(ddx * ddx + ddy * ddy);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double drel = (sumR > 1.0e-30) ? (d / sumR) : 1.0e300;
            if (drel < min_drel) min_drel = drel;
            if (d < sumR - 1.0e-15) n_ov++;
            if (d <= z_alpha * sumR) {
                Z[i]++;
                Z[j]++;
            }
        }
    }
    for (i = 0; i < n; ++i) Zmean += (double)Z[i];
    Zmean = (n > 0) ? (Zmean / (double)n) : 0.0;
    phi = (Rd > 0.0) ? (sumR2 / (Rd * Rd)) : 0.0; /* note: G0 report uses ΣR²/Rd² */

    /* crude max void proxy: max g_radial among interior? use max positive gap_rel */
    max_void = 0.0;
    for (i = 0; i < n; ++i) {
        if (g_rad[i] > max_void) max_void = g_rad[i];
    }

    /* g_radial percentiles among near-wall subset (g < 3R) else all */
    {
        double *tmp = (double *)malloc(sizeof(double) * (size_t)n);
        int m = 0, k;
        if (!tmp) {
            free(g_rad);
            free(ang);
            free(Z);
            free(hit_top);
            free(hit_bot);
            fclose(fp);
            return -1;
        }
        for (i = 0; i < n; ++i) {
            if (g_rad[i] < 3.0 * sphere_radius[i]) tmp[m++] = g_rad[i];
        }
        if (m < 3) {
            m = n;
            for (i = 0; i < n; ++i) tmp[i] = g_rad[i];
        }
        for (i = 1; i < m; ++i) {
            g_sorted_tmp = tmp[i];
            k = i - 1;
            while (k >= 0 && tmp[k] > g_sorted_tmp) {
                tmp[k + 1] = tmp[k];
                k--;
            }
            tmp[k + 1] = g_sorted_tmp;
        }
        p50 = tmp[(int)(0.50 * (m - 1))];
        p90 = tmp[(int)(0.90 * (m - 1))];
        free(tmp);
    }

    for (b = 0; b < bins; ++b) {
        if (hit_top[b]) arc_occ_top++;
        if (hit_bot[b]) arc_occ_bot++;
    }

    /* local phi/Z in polar / mid / core by |y|/Rd */
    {
        double a_core = 0, a_mid = 0, a_pol = 0;
        double z_core = 0, z_mid = 0, z_pol = 0;
        int n_core = 0, n_mid = 0, n_pol = 0;
        for (i = 0; i < n; ++i) {
            double yf = fabs(sphere_y[i] - cy) / Rd;
            double a = M_PI * sphere_radius[i] * sphere_radius[i];
            if (yf < CORE) {
                n_core++;
                a_core += a;
                z_core += Z[i];
            } else if (yf >= POLAR) {
                n_pol++;
                a_pol += a;
                z_pol += Z[i];
            } else {
                n_mid++;
                a_mid += a;
                z_mid += Z[i];
            }
        }
        fprintf(fp, "key,value\n");
        fprintf(fp, "generator,%s\n",
#ifdef BR2_PACK_G1
                "G1"
#else
                "G0"
#endif
        );
        fprintf(fp, "N,%d\n", n);
        fprintf(fp, "phi_R2_over_Rd2,%.8e\n", phi);
        fprintf(fp, "Z_ff_mean,%.8e\n", Zmean);
        fprintf(fp, "min_d_over_RiRj,%.8e\n", (n >= 2) ? min_drel : 0.0);
        fprintf(fp, "overlap_pairs,%d\n", n_ov);
        fprintf(fp, "g_radial_P50,%.8e\n", p50);
        fprintf(fp, "g_radial_P90,%.8e\n", p90);
        fprintf(fp, "g_radial_max,%.8e\n", max_void);
        fprintf(fp, "n_nearwall,%d\n", n_nw);
        fprintf(fp, "n_arc_top,%d\n", n_arc_top);
        fprintf(fp, "n_arc_bot,%d\n", n_arc_bot);
        fprintf(fp, "arc_bin_occ_top,%d\n", arc_occ_top);
        fprintf(fp, "arc_bin_occ_bot,%d\n", arc_occ_bot);
        fprintf(fp, "arc_bins,%d\n", bins);
        fprintf(fp, "arc_coverage_top,%.8e\n",
                (double)arc_occ_top / (double)bins);
        fprintf(fp, "arc_coverage_bot,%.8e\n",
                (double)arc_occ_bot / (double)bins);
        fprintf(fp, "plate_x_half,%.8e\n", plate_x_half);
        fprintf(fp, "z_alpha,%.8e\n", z_alpha);
        fprintf(fp, "n_core,%d\n", n_core);
        fprintf(fp, "n_mid,%d\n", n_mid);
        fprintf(fp, "n_polar,%d\n", n_pol);
        fprintf(fp, "Z_core,%.8e\n", n_core ? z_core / n_core : 0.0);
        fprintf(fp, "Z_mid,%.8e\n", n_mid ? z_mid / n_mid : 0.0);
        fprintf(fp, "Z_polar,%.8e\n", n_pol ? z_pol / n_pol : 0.0);
        fprintf(fp, "note,packing_only_audit_not_fracture\n");
    }

    fclose(fp);
    free(g_rad);
    free(ang);
    free(Z);
    free(hit_top);
    free(hit_bot);
    printf("[PACK_AUDIT] wrote %s N=%d phi=%.4f Z=%.3f gP50=%.4e gP90=%.4e "
           "ov=%d arc_cov=%.2f/%.2f\n",
           path, n, phi, Zmean, p50, p90, n_ov,
           (double)arc_occ_top / (double)bins,
           (double)arc_occ_bot / (double)bins);
    return 0;
}
