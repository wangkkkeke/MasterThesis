#include <math.h>
#include <stdio.h>
#include <string.h>

#include "proto_api.h"
#include "interaction_pp_law.h"
#include "pp_contact_table.h"

/*
 * Minimal PP Contact (Phase 3 evidence path — not full DEM contact model).
 *   overlap = (Ri+Rj) - dist
 *   if overlap > 0: F = kn * overlap along separation normal
 * No friction. No bond state mutation.
 *
 * Pairs: at least one MOTION_FREE (so FREE–FREE and FREE–PROXY can repel).
 * PROXY–PROXY skipped.
 *
 * Default product path remains O(N^2). Table path is opt-in via
 * proto_pp_contact_consume_table (Interaction Consumption Capability).
 *
 * proto_pp_diag_enable: count/dump only. Force formula and skip order unchanged.
 */

static PpContactEvalStats g_pp_eval;
static FILE *g_pp_dump_fp = NULL;

int proto_pp_diag_enable = 0;

void pp_contact_eval_stats_copy(PpContactEvalStats *out)
{
    if (!out) return;
    *out = g_pp_eval;
}

void pp_contact_set_pair_dump(FILE *fp)
{
    g_pp_dump_fp = fp;
}

static int pair_has_active_bond(int i, int j)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        if (bond_active[b] != BOND_ACTIVE)
            continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if ((a == i && c == j) || (a == j && c == i))
            return 1;
    }
    return 0;
}

static void pp_eval_reset(void)
{
    memset(&g_pp_eval, 0, sizeof(g_pp_eval));
    g_pp_eval.min_dist_over_lim = 1.0e300;
}

static void pp_diag_note(int i, int j, int mi, int mj, double dist, double lim,
                         double overlap, int bonded, int skip_code, double f,
                         double vrel, double vclose, double vclose_dt,
                         int cross, double rmin)
{
    int is_ff, is_fp;
    double rel, dt, vrel_dt, d_over;

    if (!proto_pp_diag_enable)
        return;

    is_ff = (mi == MOTION_FREE && mj == MOTION_FREE);
    is_fp = ((mi == MOTION_FREE && mj == MOTION_PROXY) ||
             (mi == MOTION_PROXY && mj == MOTION_FREE));
    rel = (lim > 0.0) ? (overlap / lim) : 0.0;
    dt = proto_dt;
    vrel_dt = vrel * dt;
    d_over = (lim > 0.0) ? (dist / lim) : 0.0;

    if (skip_code == 2) {
        g_pp_eval.n_skip_dist_eps++;
    } else {
        g_pp_eval.n_overlap++;
        if (is_ff) g_pp_eval.n_ov_ff++;
        if (is_fp) g_pp_eval.n_ov_fp++;
        if (d_over < g_pp_eval.min_dist_over_lim)
            g_pp_eval.min_dist_over_lim = d_over;
        if (overlap > g_pp_eval.max_ov) g_pp_eval.max_ov = overlap;
        if (rel > g_pp_eval.max_rel) g_pp_eval.max_rel = rel;
        if (vclose_dt > g_pp_eval.max_vclose_dt)
            g_pp_eval.max_vclose_dt = vclose_dt;
        if (vrel_dt > g_pp_eval.max_vrel_dt)
            g_pp_eval.max_vrel_dt = vrel_dt;
        if (cross) g_pp_eval.n_close_cross++;
        if (rmin > 0.0 && vrel_dt > rmin) g_pp_eval.n_vdt_gt_Rmin++;
        if (skip_code == 1) {
            g_pp_eval.n_skip_bond++;
            if (is_ff) g_pp_eval.n_skip_bond_ff++;
            if (is_fp) g_pp_eval.n_skip_bond_pf++;
        } else if (skip_code == 0 || skip_code == 3) {
            g_pp_eval.n_applied++;
            if (is_ff) g_pp_eval.n_app_ff++;
            if (is_fp) g_pp_eval.n_app_fp++;
            g_pp_eval.sum_f += f;
            if (f > g_pp_eval.max_f) g_pp_eval.max_f = f;
            if (skip_code == 3) {
                g_pp_eval.n_pf_extra++;
                if (rel > g_pp_eval.max_rel_pf_extra)
                    g_pp_eval.max_rel_pf_extra = rel;
            }
        }
    }

    if (g_pp_dump_fp) {
        fprintf(g_pp_dump_fp,
                "%d,%d,%d,%d,%s,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%.8e,%.8e,%d,%.8e\n",
                i, j, mi, mj, is_ff ? "FF" : (is_fp ? "PF" : "XX"),
                dist, lim, overlap, rel, bonded, skip_code, f,
                vrel, vclose, vclose_dt, cross,
                (rmin > 0.0) ? (vrel_dt / rmin) : 0.0);
    }
}

static void apply_pair_contact(int i, int j, double kn)
{
    double dx, dy, dz, dist, lim, overlap, f, nx, ny, nz;
    const double eps = 1.0e-30;
    int mi, mj;
    int bonded = 0;

    mi = sphere_motion_mode[i];
    mj = sphere_motion_mode[j];
    if (mi != MOTION_FREE && mi != MOTION_PROXY)
        return;
    if (mj != MOTION_FREE && mj != MOTION_PROXY)
        return;
    if (mi == MOTION_PROXY && mj == MOTION_PROXY)
        return;
    if (mi != MOTION_FREE && mj != MOTION_FREE)
        return;

    dx = sphere_x[i] - sphere_x[j];
    dy = sphere_y[i] - sphere_y[j];
    dz = sphere_z[i] - sphere_z[j];
    dist = sqrt(dx * dx + dy * dy + dz * dz);
    lim = sphere_radius[i] + sphere_radius[j];
    if (dist >= lim - 1.0e-18 || dist < eps) {
        if (proto_pp_diag_enable && dist < eps) {
            double rmin = (sphere_radius[i] < sphere_radius[j]) ?
                          sphere_radius[i] : sphere_radius[j];
            pp_diag_note(i, j, mi, mj, dist, lim, lim - dist, 0, 2,
                         0.0, 0.0, 0.0, 0.0, 0, rmin);
        }
        return;
    }
    if (proto_pp_skip_active_bond && pair_has_active_bond(i, j)) {
        int is_fp = ((mi == MOTION_FREE && mj == MOTION_PROXY) ||
                     (mi == MOTION_PROXY && mj == MOTION_FREE));
        int skip_pp;
        bonded = 1;
        if (is_fp && proto_pp_pf_extra_rel > 0.0) {
            double extra, rmin, dvx, dvy, dvz, vrel, vclose, vcdt;
            int cross;
            overlap = lim - dist;
            extra = overlap - proto_pp_pf_extra_rel * lim;
            if (extra > 0.0) {
                nx = dx / dist;
                ny = dy / dist;
                nz = dz / dist;
                f = kn * extra;
                sphere_fx[i] += f * nx;
                sphere_fy[i] += f * ny;
                sphere_fz[i] += f * nz;
                sphere_fx[j] -= f * nx;
                sphere_fy[j] -= f * ny;
                sphere_fz[j] -= f * nz;
                if (proto_pp_diag_enable) {
                    dvx = sphere_vx[i] - sphere_vx[j];
                    dvy = sphere_vy[i] - sphere_vy[j];
                    dvz = sphere_vz[i] - sphere_vz[j];
                    vrel = sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
                    vclose = -(dvx * nx + dvy * ny + dvz * nz);
                    vcdt = vclose * proto_dt;
                    cross = (vclose > 0.0 && vcdt > dist) ? 1 : 0;
                    rmin = (sphere_radius[i] < sphere_radius[j]) ?
                           sphere_radius[i] : sphere_radius[j];
                    pp_diag_note(i, j, mi, mj, dist, lim, overlap, 1, 3,
                                 f, vrel, vclose, vcdt, cross, rmin);
                }
                return;
            }
        }
        skip_pp = !(proto_pp_skip_pf_allow_contact && is_fp);
        if (skip_pp) {
            if (proto_pp_diag_enable) {
                double dvx, dvy, dvz, vrel, vclose, nx0, ny0, nz0, rmin, vcdt;
                int cross;
                nx0 = dx / dist;
                ny0 = dy / dist;
                nz0 = dz / dist;
                dvx = sphere_vx[i] - sphere_vx[j];
                dvy = sphere_vy[i] - sphere_vy[j];
                dvz = sphere_vz[i] - sphere_vz[j];
                vrel = sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
                vclose = -(dvx * nx0 + dvy * ny0 + dvz * nz0);
                vcdt = vclose * proto_dt;
                cross = (vclose > 0.0 && vcdt > dist) ? 1 : 0;
                rmin = (sphere_radius[i] < sphere_radius[j]) ?
                       sphere_radius[i] : sphere_radius[j];
                overlap = lim - dist;
                pp_diag_note(i, j, mi, mj, dist, lim, overlap, 1, 1,
                             kn * overlap, vrel, vclose, vcdt, cross, rmin);
            }
            return;
        }
    }
    overlap = lim - dist;
    nx = dx / dist;
    ny = dy / dist;
    nz = dz / dist;
    f = kn * overlap;
    sphere_fx[i] += f * nx;
    sphere_fy[i] += f * ny;
    sphere_fz[i] += f * nz;
    sphere_fx[j] -= f * nx;
    sphere_fy[j] -= f * ny;
    sphere_fz[j] -= f * nz;
    if (proto_pp_diag_enable) {
        double dvx, dvy, dvz, vrel, vclose, rmin, vcdt;
        int cross;
        dvx = sphere_vx[i] - sphere_vx[j];
        dvy = sphere_vy[i] - sphere_vy[j];
        dvz = sphere_vz[i] - sphere_vz[j];
        vrel = sqrt(dvx * dvx + dvy * dvy + dvz * dvz);
        vclose = -(dvx * nx + dvy * ny + dvz * nz);
        vcdt = vclose * proto_dt;
        cross = (vclose > 0.0 && vcdt > dist) ? 1 : 0;
        rmin = (sphere_radius[i] < sphere_radius[j]) ?
               sphere_radius[i] : sphere_radius[j];
        pp_diag_note(i, j, mi, mj, dist, lim, overlap, bonded, 0,
                     f, vrel, vclose, vcdt, cross, rmin);
    }
}

void pp_contact_compute_force(void)
{
    int i, j;
    double kn = proto_pp_contact_kn;

    if (kn <= 0.0)
        kn = 1.0e3;

    if (proto_pp_diag_enable)
        pp_eval_reset();

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j)
            apply_pair_contact(i, j, kn);
    }
    if (proto_pp_diag_enable && g_pp_eval.min_dist_over_lim > 1.0e299)
        g_pp_eval.min_dist_over_lim = 0.0;
}

void pp_contact_compute_force_from_table(void)
{
    int c;
    double kn_global = proto_pp_contact_kn;

    if (kn_global <= 0.0)
        kn_global = 1.0e3;

    if (proto_pp_diag_enable)
        pp_eval_reset();

    for (c = 0; c < pp_contact_num; ++c) {
        double kn;
        int a, b;
        if (pp_contact_active[c] != PP_CONTACT_ACTIVE)
            continue;
        a = pp_contact_sphereA[c];
        b = pp_contact_sphereB[c];
        if (a < 0 || b < 0 || a >= sphere_num || b >= sphere_num)
            continue;
        kn = pp_contact_kn[c];
        if (kn <= 0.0)
            kn = kn_global;
        apply_pair_contact(a, b, kn);
    }
    if (proto_pp_diag_enable && g_pp_eval.min_dist_over_lim > 1.0e299)
        g_pp_eval.min_dist_over_lim = 0.0;
}
