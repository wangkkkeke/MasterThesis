#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "pc_projection_attach.h"
#include "pc_force_channel.h"

/*
 * Phase O/T/AB C2: force channel — FEM face material-point motion → FORCE on
 * attach spheres only. No x/v overwrite. Form selects T0/T1/T2/T3.
 * Product default enable=0. T3 = AB1 outward clamp (diagnostic).
 */

int proto_pc_force_channel_enable = 0;
double proto_pc_force_channel_k = 0.0;
int proto_pc_force_channel_form = 0; /* 0=T0, 1=T1, 2=T2, 3=T3 */
int proto_pc_joint_boundary_mode = 0; /* 0=off, 1=AD1 clamp, 2=AD2 redist */
int proto_c4_hop1_force_enable = 0;

static double *g_b0x = 0;
static double *g_b0y = 0;
static double *g_b0z = 0;
static int g_b0_cap = 0;
static int g_b0_ok = 0;
static int g_n_applied = 0;
static double g_last_rms = 0.0;
static double g_sum_fx = 0.0;
static double g_sum_abs_fx = 0.0;
static double g_max_abs_fx = 0.0;
static double g_sum_ax_c2 = 0.0;
static double g_sum_fout = 0.0;
static double *g_c2_fx = 0;
static double *g_c2_fy = 0;
static int g_c2_n = 0;

static void ensure_c2_diag(void)
{
    int i;
    if (g_c2_n < sphere_num) {
        free(g_c2_fx); free(g_c2_fy);
        g_c2_fx = (double *)calloc((size_t)sphere_num, sizeof(double));
        g_c2_fy = (double *)calloc((size_t)sphere_num, sizeof(double));
        g_c2_n = sphere_num;
    } else if (g_c2_fx && g_c2_fy) {
        for (i = 0; i < g_c2_n; ++i) {
            g_c2_fx[i] = 0.0;
            g_c2_fy[i] = 0.0;
        }
    }
}

static void free_b0(void)
{
    free(g_b0x); g_b0x = 0;
    free(g_b0y); g_b0y = 0;
    free(g_b0z); g_b0z = 0;
    g_b0_cap = 0;
    g_b0_ok = 0;
}

int pc_force_channel_capture_B0(void)
{
    int i;
    if (pc_attach_num <= 0)
        return -1;
    if (g_b0_cap < pc_attach_num) {
        free_b0();
        g_b0x = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
        g_b0y = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
        g_b0z = (double *)malloc(sizeof(double) * (size_t)pc_attach_num);
        if (!g_b0x || !g_b0y || !g_b0z) {
            free_b0();
            return -1;
        }
        g_b0_cap = pc_attach_num;
    }
    pc_attach_mapping_update();
    for (i = 0; i < pc_attach_num; ++i) {
        g_b0x[i] = pc_attach_bx[i];
        g_b0y[i] = pc_attach_by[i];
        g_b0z[i] = pc_attach_bz[i];
    }
    g_b0_ok = 1;
    return 0;
}

int pc_force_channel_proxy_gate(void)
{
    return 0;
}

static double sphere_sx(int s)
{
    double x = sphere_x[s];
    if (fabs(x) < 1.0e-15)
        return 1.0;
    return (x >= 0.0) ? 1.0 : -1.0;
}

static void apply_one(int i, double fx, double fy, double fz,
                      double *s2, int *n)
{
    int s, a, b, c;
    double w0, w1, w2;
    double absfx;

    if (!pc_attach_valid[i])
        return;
    s = pc_attach_sphere_id[i];
    if (s < 0 || s >= sphere_num)
        return;

    a = pc_attach_n0[i];
    b = pc_attach_n1[i];
    c = pc_attach_n2[i];
    w0 = pc_attach_w0[i];
    w1 = pc_attach_w1[i];
    w2 = pc_attach_w2[i];

    sphere_fx[s] += fx;
    sphere_fy[s] += fy;
    sphere_fz[s] += fz;
    if (g_c2_fx && s >= 0 && s < g_c2_n) {
        g_c2_fx[s] += fx;
        g_c2_fy[s] += fy;
    }

    node_fx[a] -= w0 * fx;
    node_fy[a] -= w0 * fy;
    node_fz[a] -= w0 * fz;
    node_fx[b] -= w1 * fx;
    node_fy[b] -= w1 * fy;
    node_fz[b] -= w1 * fz;
    node_fx[c] -= w2 * fx;
    node_fy[c] -= w2 * fy;
    node_fz[c] -= w2 * fz;

    *s2 += fx * fx + fy * fy + fz * fz;
    g_sum_fx += fx;
    absfx = (fx >= 0.0) ? fx : -fx;
    g_sum_abs_fx += absfx;
    if (absfx > g_max_abs_fx)
        g_max_abs_fx = absfx;
    g_sum_fout += fx * sphere_sx(s);
    if (sphere_mass[s] > 0.0)
        g_sum_ax_c2 += fx / sphere_mass[s];
    (*n)++;
}

int pc_force_channel_apply(void)
{
    int i;
    double s2 = 0.0;
    int n = 0;
    int form;

    g_n_applied = 0;
    g_last_rms = 0.0;
    g_sum_fx = 0.0;
    g_sum_abs_fx = 0.0;
    g_max_abs_fx = 0.0;
    g_sum_ax_c2 = 0.0;
    g_sum_fout = 0.0;

    if (!proto_pc_force_channel_enable)
        return 0;
    if (proto_pc_force_channel_k == 0.0)
        return 0;
    if (!g_b0_ok || !g_b0x) {
        if (pc_force_channel_capture_B0() != 0)
            return -1;
    }
    if (pc_force_channel_proxy_gate() != 0)
        return -1;

    ensure_c2_diag();

    form = proto_pc_force_channel_form;
    if (form < 0 || form > 3)
        form = 0;

    if (form == 0 || form == 3) {
        /* T0: F = k * (uBx, 0, 0); T3: same then clamp local inward to 0 */
        for (i = 0; i < pc_attach_num; ++i) {
            int s;
            double uBx, fx, sx;
            if (!pc_attach_valid[i])
                continue;
            s = pc_attach_sphere_id[i];
            if (s < 0 || s >= sphere_num)
                continue;
            uBx = pc_attach_bx[i] - g_b0x[i];
            fx = proto_pc_force_channel_k * uBx;
            if (form == 3) {
                sx = sphere_sx(s);
                if (fx * sx < 0.0)
                    fx = 0.0;
            }
            apply_one(i, fx, 0.0, 0.0, &s2, &n);
        }
    } else if (form == 1) {
        /* T1: keep total outward force; redistribute equal outward on ATTACH */
        double tot_out = 0.0;
        int n_valid = 0;
        for (i = 0; i < pc_attach_num; ++i) {
            int s;
            double uBx, fx, sx;
            if (!pc_attach_valid[i])
                continue;
            s = pc_attach_sphere_id[i];
            if (s < 0 || s >= sphere_num)
                continue;
            uBx = pc_attach_bx[i] - g_b0x[i];
            fx = proto_pc_force_channel_k * uBx;
            sx = sphere_sx(s);
            tot_out += fx * sx;
            n_valid++;
        }
        if (n_valid > 0) {
            double f_each = tot_out / (double)n_valid;
            for (i = 0; i < pc_attach_num; ++i) {
                int s;
                double sx, fx;
                if (!pc_attach_valid[i])
                    continue;
                s = pc_attach_sphere_id[i];
                if (s < 0 || s >= sphere_num)
                    continue;
                sx = sphere_sx(s);
                fx = f_each * sx;
                apply_one(i, fx, 0.0, 0.0, &s2, &n);
            }
        }
    } else {
        /* T2: radial in-plane F = k * (u_B · ê_r) ê_r */
        for (i = 0; i < pc_attach_num; ++i) {
            int s;
            double uBx, uBy, x, y, r, erx, ery, ur, fx, fy;
            if (!pc_attach_valid[i])
                continue;
            s = pc_attach_sphere_id[i];
            if (s < 0 || s >= sphere_num)
                continue;
            uBx = pc_attach_bx[i] - g_b0x[i];
            uBy = pc_attach_by[i] - g_b0y[i];
            x = sphere_x[s];
            y = sphere_y[s];
            r = sqrt(x * x + y * y);
            if (r < 1.0e-15) {
                /* fallback T0 on axis */
                apply_one(i, proto_pc_force_channel_k * uBx, 0.0, 0.0, &s2, &n);
                continue;
            }
            erx = x / r;
            ery = y / r;
            ur = uBx * erx + uBy * ery;
            fx = proto_pc_force_channel_k * ur * erx;
            fy = proto_pc_force_channel_k * ur * ery;
            apply_one(i, fx, fy, 0.0, &s2, &n);
        }
    }

    /* Phase AD: joint C2 + ATTACH spring BOUNDARY_STATE (diagnostic). */
    if (proto_pc_joint_boundary_mode == 1 || proto_pc_joint_boundary_mode == 2) {
        double tot_out = 0.0;
        int n_valid = 0;
        /* AD1: clamp local joint inward to 0 */
        for (i = 0; i < pc_attach_num; ++i) {
            int s;
            double sx, fax, joint, fout, d;
            if (!pc_attach_valid[i])
                continue;
            s = pc_attach_sphere_id[i];
            if (s < 0 || s >= sphere_num)
                continue;
            sx = sphere_sx(s);
            fax = pc_attach_fax[i];
            joint = ((g_c2_fx && s < g_c2_n) ? g_c2_fx[s] : 0.0) + fax;
            fout = joint * sx;
            if (fout < 0.0) {
                d = -fout * sx; /* makes joint*sx -> 0 */
                apply_one(i, d, 0.0, 0.0, &s2, &n);
            }
            n_valid++;
        }
        if (proto_pc_joint_boundary_mode == 2 && n_valid > 0) {
            /* AD2: after clamp, equal-redistribute joint outward */
            tot_out = 0.0;
            for (i = 0; i < pc_attach_num; ++i) {
                int s;
                double sx, fax, joint;
                if (!pc_attach_valid[i])
                    continue;
                s = pc_attach_sphere_id[i];
                if (s < 0 || s >= sphere_num)
                    continue;
                sx = sphere_sx(s);
                fax = pc_attach_fax[i];
                joint = ((g_c2_fx && s < g_c2_n) ? g_c2_fx[s] : 0.0) + fax;
                tot_out += joint * sx;
            }
            {
                double f_each = tot_out / (double)n_valid;
                for (i = 0; i < pc_attach_num; ++i) {
                    int s;
                    double sx, fax, joint, desired, d;
                    if (!pc_attach_valid[i])
                        continue;
                    s = pc_attach_sphere_id[i];
                    if (s < 0 || s >= sphere_num)
                        continue;
                    sx = sphere_sx(s);
                    fax = pc_attach_fax[i];
                    joint = ((g_c2_fx && s < g_c2_n) ? g_c2_fx[s] : 0.0) + fax;
                    desired = f_each * sx;
                    d = desired - joint;
                    if (fabs(d) > 0.0)
                        apply_one(i, d, 0.0, 0.0, &s2, &n);
                }
            }
        }
    }

    g_n_applied = n;
    g_last_rms = (n > 0) ? sqrt(s2 / (double)n) : 0.0;
    return 0;
}

double pc_force_channel_rms(void)
{
    return g_last_rms;
}

int pc_force_channel_n_applied(void)
{
    return g_n_applied;
}

double pc_force_channel_diag_sum_fx(void)
{
    return g_sum_fx;
}

double pc_force_channel_diag_sum_abs_fx(void)
{
    return g_sum_abs_fx;
}

double pc_force_channel_diag_max_abs_fx(void)
{
    return g_max_abs_fx;
}

double pc_force_channel_diag_mean_ax_c2(void)
{
    return (g_n_applied > 0) ? (g_sum_ax_c2 / (double)g_n_applied) : 0.0;
}

double pc_force_channel_diag_sum_fout(void)
{
    return g_sum_fout;
}

double pc_force_channel_last_fx(int s)
{
    if (!g_c2_fx || s < 0 || s >= g_c2_n)
        return 0.0;
    return g_c2_fx[s];
}

double pc_force_channel_last_fy(int s)
{
    if (!g_c2_fy || s < 0 || s >= g_c2_n)
        return 0.0;
    return g_c2_fy[s];
}

/* ---- C4.0 hop1 force channel (AL1 diagnostic) ---- */
static int *g_c4_sph = 0;
static int *g_c4_att = 0;
static double *g_c4_x0 = 0;
static double *g_c4_xiface = 0;
static int g_c4_n = 0;
static int g_c4_n_app = 0;
static double g_c4_sum_fx = 0.0;

void pc_c4_hop1_clear(void)
{
    free(g_c4_sph); g_c4_sph = 0;
    free(g_c4_att); g_c4_att = 0;
    free(g_c4_x0); g_c4_x0 = 0;
    free(g_c4_xiface); g_c4_xiface = 0;
    g_c4_n = 0;
    g_c4_n_app = 0;
    g_c4_sum_fx = 0.0;
    proto_c4_hop1_force_enable = 0;
}

int pc_c4_hop1_n(void)
{
    return g_c4_n;
}

int pc_c4_hop1_n_applied(void)
{
    return g_c4_n_app;
}

double pc_c4_hop1_last_sum_fx(void)
{
    return g_c4_sum_fx;
}

int pc_c4_hop1_bind(const int *hop, const double *sx0, const double *sy0, int ns)
{
    int i, n = 0;
    pc_c4_hop1_clear();
    if (!hop || !sx0 || !sy0 || ns <= 0)
        return -1;
    for (i = 0; i < ns; ++i)
        if (hop[i] == 1)
            n++;
    if (n <= 0)
        return 0;
    g_c4_sph = (int *)malloc(sizeof(int) * (size_t)n);
    g_c4_att = (int *)malloc(sizeof(int) * (size_t)n);
    g_c4_x0 = (double *)malloc(sizeof(double) * (size_t)n);
    g_c4_xiface = (double *)malloc(sizeof(double) * (size_t)n);
    if (!g_c4_sph || !g_c4_att || !g_c4_x0 || !g_c4_xiface) {
        pc_c4_hop1_clear();
        return -1;
    }
    n = 0;
    for (i = 0; i < ns; ++i) {
        int a, best = -1, sa;
        double by, hy, best_d = 1.0e300, xi;
        if (hop[i] != 1)
            continue;
        hy = sy0[i];
        for (a = 0; a < pc_attach_num; ++a) {
            double d;
            if (!pc_attach_valid[a])
                continue;
            sa = pc_attach_sphere_id[a];
            if (sa < 0 || sa >= ns)
                continue;
            if (sx0[sa] * sx0[i] < 0.0)
                continue; /* same side */
            by = sy0[sa];
            d = (by - hy) * (by - hy);
            if (d < best_d) {
                best_d = d;
                best = a;
            }
        }
        if (best < 0) {
            /* fallback: nearest y any side */
            for (a = 0; a < pc_attach_num; ++a) {
                double d;
                if (!pc_attach_valid[a])
                    continue;
                sa = pc_attach_sphere_id[a];
                if (sa < 0 || sa >= ns)
                    continue;
                d = (sy0[sa] - hy) * (sy0[sa] - hy);
                if (d < best_d) {
                    best_d = d;
                    best = a;
                }
            }
        }
        if (best < 0)
            continue;
        sa = pc_attach_sphere_id[best];
        xi = (g_b0x && best < g_b0_cap) ? g_b0x[best] : sx0[sa];
        if (fabs(xi) < 1.0e-15)
            xi = sx0[sa];
        g_c4_sph[n] = i;
        g_c4_att[n] = best;
        g_c4_x0[n] = sx0[i];
        g_c4_xiface[n] = xi;
        n++;
    }
    g_c4_n = n;
    proto_c4_hop1_force_enable = (n > 0) ? 1 : 0;
    printf("[PhaseAL] C4 hop1 bind n=%d (force only, no x/v)\n", n);
    return 0;
}

int pc_c4_hop1_force_apply(void)
{
    int k;
    double kk;
    g_c4_n_app = 0;
    g_c4_sum_fx = 0.0;
    if (!proto_c4_hop1_force_enable || g_c4_n <= 0)
        return 0;
    if (!g_b0_ok || !g_b0x)
        return 0;
    kk = proto_pc_force_channel_k;
    if (kk == 0.0)
        return 0;
    for (k = 0; k < g_c4_n; ++k) {
        int s = g_c4_sph[k];
        int ia = g_c4_att[k];
        int a, b, c;
        double uBx, xn, eps, ut, fx, w0, w1, w2;
        if (s < 0 || s >= sphere_num)
            continue;
        if (ia < 0 || ia >= pc_attach_num || !pc_attach_valid[ia])
            continue;
        uBx = pc_attach_bx[ia] - g_b0x[ia];
        xn = g_c4_xiface[k];
        if (fabs(xn) < 1.0e-15)
            continue;
        eps = fabs(uBx / xn);
        ut = eps * g_c4_x0[k];
        fx = kk * ut;
        sphere_fx[s] += fx;
        a = pc_attach_n0[ia];
        b = pc_attach_n1[ia];
        c = pc_attach_n2[ia];
        w0 = pc_attach_w0[ia];
        w1 = pc_attach_w1[ia];
        w2 = pc_attach_w2[ia];
        node_fx[a] -= w0 * fx;
        node_fx[b] -= w1 * fx;
        node_fx[c] -= w2 * fx;
        g_c4_sum_fx += fx;
        g_c4_n_app++;
    }
    return 0;
}

/* ---- D3 symbiotic C4: hop1 force from paired PROXY FEM kinematics ---- */
int proto_d3_c4_hop1_force_enable = 0;

static int *g_d3_c4_sph = 0;
static int *g_d3_c4_proxy = 0;
static double *g_d3_c4_x0 = 0;
static double *g_d3_c4_xiface = 0;
static double *g_d3_c4_px0 = 0;
static int g_d3_c4_n = 0;
static int g_d3_c4_n_app = 0;
static double g_d3_c4_sum_fx = 0.0;

void d3_c4_hop1_clear(void)
{
    free(g_d3_c4_sph); g_d3_c4_sph = 0;
    free(g_d3_c4_proxy); g_d3_c4_proxy = 0;
    free(g_d3_c4_x0); g_d3_c4_x0 = 0;
    free(g_d3_c4_xiface); g_d3_c4_xiface = 0;
    free(g_d3_c4_px0); g_d3_c4_px0 = 0;
    g_d3_c4_n = 0;
    g_d3_c4_n_app = 0;
    g_d3_c4_sum_fx = 0.0;
    proto_d3_c4_hop1_force_enable = 0;
}

int d3_c4_hop1_n(void)
{
    return g_d3_c4_n;
}

int d3_c4_hop1_n_applied(void)
{
    return g_d3_c4_n_app;
}

double d3_c4_hop1_last_sum_fx(void)
{
    return g_d3_c4_sum_fx;
}

static int find_proxy_for_hop1(int i, const double *sx0, const double *sy0)
{
    int b, p, best = -1;
    double best_d = 1.0e300;

    for (b = 0; b < bond_num; ++b) {
        int a, c, p;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a == i && sphere_motion_mode[c] == MOTION_PROXY)
            p = c;
        else if (c == i && sphere_motion_mode[a] == MOTION_PROXY)
            p = a;
        else
            continue;
        return p;
    }
    for (p = 0; p < sphere_num; ++p) {
        double d;
        if (sphere_motion_mode[p] != MOTION_PROXY) continue;
        if (sx0[i] * sx0[p] < 0.0) continue;
        d = (sy0[p] - sy0[i]) * (sy0[p] - sy0[i]);
        if (d < best_d) {
            best_d = d;
            best = p;
        }
    }
    if (best < 0) {
        for (p = 0; p < sphere_num; ++p) {
            double d;
            if (sphere_motion_mode[p] != MOTION_PROXY) continue;
            d = (sy0[p] - sy0[i]) * (sy0[p] - sy0[i]);
            if (d < best_d) {
                best_d = d;
                best = p;
            }
        }
    }
    return best;
}

int d3_c4_hop1_bind(const int *hop, const double *sx0, const double *sy0, int ns)
{
    int i, n = 0;

    d3_c4_hop1_clear();
    if (!hop || !sx0 || !sy0 || ns <= 0)
        return -1;
    for (i = 0; i < ns; ++i)
        if (hop[i] == 1 && sphere_motion_mode[i] == MOTION_FREE)
            n++;
    if (n <= 0)
        return 0;
    g_d3_c4_sph = (int *)malloc(sizeof(int) * (size_t)n);
    g_d3_c4_proxy = (int *)malloc(sizeof(int) * (size_t)n);
    g_d3_c4_x0 = (double *)malloc(sizeof(double) * (size_t)n);
    g_d3_c4_xiface = (double *)malloc(sizeof(double) * (size_t)n);
    g_d3_c4_px0 = (double *)malloc(sizeof(double) * (size_t)n);
    if (!g_d3_c4_sph || !g_d3_c4_proxy || !g_d3_c4_x0 ||
        !g_d3_c4_xiface || !g_d3_c4_px0) {
        d3_c4_hop1_clear();
        return -1;
    }
    n = 0;
    for (i = 0; i < ns; ++i) {
        int p;
        double xi;
        if (hop[i] != 1 || sphere_motion_mode[i] != MOTION_FREE)
            continue;
        p = find_proxy_for_hop1(i, sx0, sy0);
        if (p < 0)
            continue;
        xi = sx0[p];
        if (fabs(xi) < 1.0e-15)
            xi = sx0[i];
        g_d3_c4_sph[n] = i;
        g_d3_c4_proxy[n] = p;
        g_d3_c4_x0[n] = sx0[i];
        g_d3_c4_xiface[n] = xi;
        g_d3_c4_px0[n] = sx0[p];
        n++;
    }
    g_d3_c4_n = n;
    proto_d3_c4_hop1_force_enable = (n > 0) ? 1 : 0;
    printf("[BR2_D3_P3] D3 C4 hop1 bind n=%d k=%.3e (proxy pair)\n",
           n, proto_pc_force_channel_k);
    return 0;
}

int d3_c4_hop1_force_apply(void)
{
    int k;
    double kk;

    g_d3_c4_n_app = 0;
    g_d3_c4_sum_fx = 0.0;
    if (!proto_d3_c4_hop1_force_enable || g_d3_c4_n <= 0)
        return 0;
    kk = proto_pc_force_channel_k;
    if (kk == 0.0)
        return 0;
    for (k = 0; k < g_d3_c4_n; ++k) {
        int s = g_d3_c4_sph[k];
        int p = g_d3_c4_proxy[k];
        int t, n1i, n2i, n3i, n4i;
        double uBx, xn, eps, ut, fx;
        double w1, w2, w3, w4;

        if (s < 0 || s >= sphere_num || p < 0 || p >= sphere_num)
            continue;
        uBx = sphere_x[p] - g_d3_c4_px0[k];
        xn = g_d3_c4_xiface[k];
        if (fabs(xn) < 1.0e-15)
            continue;
        eps = fabs(uBx / xn);
        ut = eps * g_d3_c4_x0[k];
        fx = kk * ut;
        sphere_fx[s] += fx;
        t = sphere_hostTet[p];
        if (t < 0 || t >= tet_num)
            continue;
        n1i = tet_node1[t];
        n2i = tet_node2[t];
        n3i = tet_node3[t];
        n4i = tet_node4[t];
        w1 = sphere_N1[p];
        w2 = sphere_N2[p];
        w3 = sphere_N3[p];
        w4 = sphere_N4[p];
        node_fx[n1i] -= w1 * fx;
        node_fx[n2i] -= w2 * fx;
        node_fx[n3i] -= w3 * fx;
        node_fx[n4i] -= w4 * fx;
        g_d3_c4_sum_fx += fx;
        g_d3_c4_n_app++;
    }
    return 0;
}
