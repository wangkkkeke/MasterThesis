/*
 * L1 particle generator — random dense, non-uniform radii, 2D disk.
 *
 * Classical BPM/PFC line: non-uniform sizes, dense packing, contacts emerge
 * from the packing itself. No lattice, no direction-dependent construction.
 * This file only generates particles; bonds are L2 and are NOT touched here.
 *
 * Method: frozen unit radii r_i ~ U[R_min,R_max] with one global scale s, so
 * R_i = s*r_i. Densification is an O'Hern frictionless soft-sphere jam:
 * linear contact springs, a circular wall spring, Velocity-Euler integration
 * with linear drag, and affine growth of s while kinetic energy is quenched.
 * A stage that cannot quench is given a velocity kick and retried before ds
 * is halved. After the soft jam, a hard-sphere projection shrinks s until
 * residual overlap is below sep_eps. Void filling remains an auxiliary step
 * after accepted growth; it is not the densification engine.
 * L1-V (cavity_aware): insert radii are sampled from U[R_min,R_max] and each
 * insert is followed by a short neighborhood relax before the next candidate.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_clip.h"
#include "puredem_patch.h"

static int rd_in_strip_or_patch(double x, double y, double cx, double cy,
                                double band_half)
{
#if defined(BR2_PUREDEM_ELLIPSE_PATCH) || defined(BR2_PUREDEM_FULLDISK)
    (void)band_half;
    return puredem_in_dem(x - cx, y - cy);
#else
    return (band_half <= 0.0 || fabs(x - cx) <= band_half + 1.0e-12) ? 1 : 0;
#endif
}

static int rd_in_cfg_patch(double x, double y, double cx, double cy,
                           const RandDensePackConfig *cfg)
{
    double band = (cfg && cfg->iface_band_half > 0.0) ? cfg->iface_band_half
                    : (cfg ? 0.25 * cfg->Rd : 0.0125);
    return rd_in_strip_or_patch(x, y, cx, cy, band);
}

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define RD_MAX_CAND 40000
#define RD_MAX_DRIFT 2000   /* largest pockets kept as drift targets */
/* O'Hern reduced units: kn = KN_FAC * m_ref / R_ref^2, dt = DT_FAC / omega. */
#define RD_MD_KN_FAC   1.0e4
#define RD_MD_DT_FAC   0.05
#define RD_MD_DAMP_FAC 1.0
#define RD_MD_OV_SOFT  1.0e-3   /* max inflated overlap / R_min_cur to accept */

/* Reproducible RNG, independent of libc rand() implementation. */
static unsigned int rd_state = 1u;

static void rd_seed(unsigned int s)
{
    rd_state = (s != 0u) ? s : 1u;
}

static double rd_u01(void)
{
    rd_state ^= (rd_state << 13);
    rd_state ^= (rd_state >> 17);
    rd_state ^= (rd_state << 5);
    return (double)(rd_state & 0x00FFFFFFu) / (double)0x01000000u;
}

static void rd_write_sphere(int i, double x, double y, double z,
                            double R, double mass)
{
    sphere_x[i] = x;
    sphere_y[i] = y;
    sphere_z[i] = z;
    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
    sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    sphere_radius[i] = R;
    sphere_mass[i] = mass;
    sphere_motion_mode[i] = MOTION_UNSET;
    sphere_region[i] = REGION_UNSET;
    sphere_hostTet[i] = HOST_INVALID;
    sphere_N1[i] = sphere_N2[i] = 0.0;
    sphere_N3[i] = sphere_N4[i] = 0.0;
}

/* Descending insertion sort; n is small (O(1e3)). */
static void rd_sort_desc(double *a, int n)
{
    int i, j;
    for (i = 1; i < n; ++i) {
        double v = a[i];
        for (j = i - 1; j >= 0 && a[j] < v; --j)
            a[j + 1] = a[j];
        a[j + 1] = v;
    }
}

static void rd_clamp_to_disk(int i, double cx, double cy, double Rd)
{
    double dx = sphere_x[i] - cx;
    double dy = sphere_y[i] - cy;
    double r = sqrt(dx * dx + dy * dy);
    double rlim = (Rd - sphere_radius[i]) * (1.0 - 1.0e-12);
    if (rlim < 0.0) rlim = 0.0;
    if (r <= rlim) return;
    if (r < 1.0e-300) {
        sphere_x[i] = cx + rlim;
        sphere_y[i] = cy;
        return;
    }
    sphere_x[i] = cx + dx * (rlim / r);
    sphere_y[i] = cy + dy * (rlim / r);
}

/* Uniform cell grid, allocated once per generator call. */
typedef struct RdGrid {
    int *head;
    int *next;
    double *ddx;
    double *ddy;
    double cell;
    double xlo, ylo;
    int nx, ny, ncell;
} RdGrid;

typedef struct RdCand {
    double x, y, r;
    int prio; /* 1 = cross-layer near-neighbor opportunity; 0 = normal */
} RdCand;

static int rd_cand_cmp(const void *a, const void *b)
{
    const RdCand *ca = (const RdCand *)a;
    const RdCand *cb = (const RdCand *)b;
    if (ca->prio != cb->prio) return (cb->prio > ca->prio) ? 1 : -1;
    if (ca->r < cb->r) return 1;
    if (ca->r > cb->r) return -1;
    return 0;
}

static double rd_mean_radius(int n)
{
    double s = 0.0;
    int i;
    if (n <= 0) return 0.0;
    for (i = 0; i < n; ++i) s += sphere_radius[i];
    return s / (double)n;
}

/* True near-neighbor test used for interface opportunity (not band membership). */
static int rd_nn_contact(double x, double y, double R, int j, double gap_tol)
{
    double dx = x - sphere_x[j];
    double dy = y - sphere_y[j];
    double d = sqrt(dx * dx + dy * dy);
    double sumR = R + sphere_radius[j];
    if (sumR <= 0.0) return 0;
    return (d <= sumR * (1.0 + gap_tol)) ? 1 : 0;
}

/*
 * Cavity can form a real cross-cut near-neighbor bridge: after placing R_new
 * at (x,y), it would contact at least one particle on each side of cut*Rd.
 * Must also lie in the interface depth band and DEM strip.
 */
static int rd_cross_cut_opportunity(double x, double y, double R_new, int n,
                                    double cx, double cy, double Rd,
                                    double cut_frac, double depth,
                                    double band_half, double gap_tol)
{
    double cut = cut_frac * Rd;
    double yabs = fabs(y - cy);
    int i, touch_lo = 0, touch_hi = 0;
    if (!rd_in_strip_or_patch(x, y, cx, cy, band_half)) return 0;
    if (fabs(yabs - cut) > depth + 1.0e-12) return 0;
    for (i = 0; i < n; ++i) {
        if (!rd_nn_contact(x, y, R_new, i, gap_tol)) continue;
        if (fabs(sphere_y[i] - cy) < cut) touch_lo = 1;
        else touch_hi = 1;
        if (touch_lo && touch_hi) return 1;
    }
    return 0;
}

/* Soft stop-bias sensors for one cut strip (both hemispheres). */
static void rd_iface_strip_stats(int n, double cx, double cy, double Rd,
                                 double cut_frac, double depth,
                                 double band_half, double gap_tol,
                                 double *phi_out, double *Z_out)
{
    double cut = cut_frac * Rd;
    double area = 0.0, box, Ly;
    int i, j, n_strip = 0;
    double zsum = 0.0;
    for (i = 0; i < n; ++i) {
        double yabs = fabs(sphere_y[i] - cy);
        if (!rd_in_strip_or_patch(sphere_x[i], sphere_y[i], cx, cy, band_half))
            continue;
        if (fabs(yabs - cut) > depth + 1.0e-12) continue;
        n_strip++;
        area += M_PI * sphere_radius[i] * sphere_radius[i];
    }
    Ly = 2.0 * (2.0 * depth);
    box = (band_half > 0.0 ? 2.0 * band_half : 2.0 * Rd) * Ly;
    *phi_out = (box > 0.0 && n_strip > 0) ? (area / box) : 0.0;
    if (n_strip <= 0) {
        *Z_out = 0.0;
        return;
    }
    for (i = 0; i < n; ++i) {
        double yabs = fabs(sphere_y[i] - cy);
        int z = 0;
        if (!rd_in_strip_or_patch(sphere_x[i], sphere_y[i], cx, cy, band_half))
            continue;
        if (fabs(yabs - cut) > depth + 1.0e-12) continue;
        for (j = 0; j < n; ++j) {
            double dx, dy, d, sumR;
            if (i == j) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR > 0.0 && d <= sumR * (1.0 + gap_tol)) z++;
        }
        zsum += (double)z;
    }
    *Z_out = zsum / (double)n_strip;
}

/* Read-only corridor topology probe for jam-stage audit (band-only particles). */
static void rd_jam_audit_probe(FILE *fp, const char *tag, int stage, double s,
                               int n, const RandDensePackConfig *cfg)
{
    const double cut_cm = 0.30, cut_mp = 0.80, gap_tol = 0.01;
    double band = (cfg->iface_band_half > 0.0) ? cfg->iface_band_half
                                               : (0.25 * cfg->Rd);
    double cx = cfg->cx, cy = cfg->cy, Rd = cfg->Rd;
    double Rmean = 0.0, depth;
    int i, j, n_band = 0, n_core = 0, n_mid = 0, n_pol = 0;
    int cm = 0, mp = 0;
    int iface_cm_n = 0, iface_cm_hit = 0, iface_mp_n = 0, iface_mp_hit = 0;
    double phi_cm = 0.0, Z_cm = 0.0, phi_mp = 0.0, Z_mp = 0.0;
    int *reg = NULL;

    if (!fp || n <= 0) return;
    reg = (int *)malloc(sizeof(int) * (size_t)n);
    if (!reg) return;

    for (i = 0; i < n; ++i) {
        double yf, xf;
        Rmean += sphere_radius[i];
        xf = fabs(sphere_x[i] - cx);
        if (!rd_in_strip_or_patch(sphere_x[i], sphere_y[i], cx, cy, band))
            continue;
        n_band++;
        yf = fabs(sphere_y[i] - cy) / Rd;
        if (yf >= cut_mp) {
            reg[i] = 2;
            n_pol++;
        } else if (yf < cut_cm) {
            reg[i] = 0;
            n_core++;
        } else {
            reg[i] = 1;
            n_mid++;
        }
    }
    Rmean = (n > 0) ? (Rmean / (double)n) : 0.0;
    depth = 2.0 * ((Rmean > 0.0) ? Rmean : 0.5 * (cfg->R_min + cfg->R_max));

    for (i = 0; i < n; ++i) {
        if (reg[i] < 0) continue;
        for (j = i + 1; j < n; ++j) {
            double dx, dy, d, sumR;
            if (reg[j] < 0) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR <= 0.0 || d > sumR * (1.0 + gap_tol)) continue;
            if ((reg[i] == 0 && reg[j] == 1) || (reg[i] == 1 && reg[j] == 0))
                cm++;
            if ((reg[i] == 1 && reg[j] == 2) || (reg[i] == 2 && reg[j] == 1))
                mp++;
        }
    }

    /* D3 IFACE contact: cores approaching CM cut; mids approaching MP cut */
    for (i = 0; i < n; ++i) {
        double yabs, hit;
        if (reg[i] != 0) continue;
        yabs = fabs(sphere_y[i] - cy);
        if (yabs < cut_cm * Rd - depth || yabs >= cut_cm * Rd) continue;
        iface_cm_n++;
        hit = 0;
        for (j = 0; j < n; ++j) {
            double dx, dy, d, sumR;
            if (reg[j] != 1) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR > 0.0 && d <= sumR * (1.0 + gap_tol)) {
                hit = 1;
                break;
            }
        }
        if (hit) iface_cm_hit++;
    }
    for (i = 0; i < n; ++i) {
        double yabs, hit;
        if (reg[i] != 1) continue;
        yabs = fabs(sphere_y[i] - cy);
        if (yabs < cut_mp * Rd - depth || yabs >= cut_mp * Rd) continue;
        iface_mp_n++;
        hit = 0;
        for (j = 0; j < n; ++j) {
            double dx, dy, d, sumR;
            if (reg[j] != 2) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR > 0.0 && d <= sumR * (1.0 + gap_tol)) {
                hit = 1;
                break;
            }
        }
        if (hit) iface_mp_hit++;
    }

    rd_iface_strip_stats(n, cx, cy, Rd, cut_cm, depth, band, gap_tol,
                         &phi_cm, &Z_cm);
    rd_iface_strip_stats(n, cx, cy, Rd, cut_mp, depth, band, gap_tol,
                         &phi_mp, &Z_mp);

    fprintf(fp,
            "%s,%d,%.8e,%d,%d,%d,%d,%d,%d,%d,%.6f,%.6f,%.6f,%.6f,%d,%d,"
            "%.6f,%.6f,%.6f,%.6f\n",
            tag, stage, s, n, n_band, n_core, n_mid, n_pol, cm, mp,
            (n_core > 0) ? ((double)cm / (double)n_core) : 0.0,
            (n_mid > 0) ? ((double)mp / (double)n_mid) : 0.0,
            (iface_cm_n > 0) ? ((double)iface_cm_hit / (double)iface_cm_n) : 0.0,
            (iface_mp_n > 0) ? ((double)iface_mp_hit / (double)iface_mp_n) : 0.0,
            iface_cm_n, iface_mp_n, Z_cm, phi_cm, Z_mp, phi_mp);
    fflush(fp);
    free(reg);
}

/* Read-only iface particle/pair dump at initial_placed / initial_relax. */
static void rd_jam_iface_snapshot(const char *audit_csv_path, const char *tag,
                                  int n, const RandDensePackConfig *cfg)
{
    const double cut_cm = 0.30, cut_mp = 0.80, gap_tol = 0.01;
    double band = (cfg->iface_band_half > 0.0) ? cfg->iface_band_half
                                               : (0.25 * cfg->Rd);
    double cx = cfg->cx, cy = cfg->cy, Rd = cfg->Rd;
    double Rmean = 0.0, depth;
    char dir[512], ppath[640], qpath[640];
    FILE *fp = NULL, *fq = NULL;
    int i, j, nkeep = 0;
    int *reg = NULL, *keep = NULL;
    const char *slash;

    if (!audit_csv_path || audit_csv_path[0] == '\0' || n <= 0) return;
    /* dirname of jam_stage_audit.csv */
    snprintf(dir, sizeof(dir), "%s", audit_csv_path);
    slash = strrchr(dir, '/');
#ifdef _WIN32
    {
        char *b = strrchr(dir, '\\');
        if (b && (!slash || b > slash)) slash = b;
    }
#endif
    if (slash) {
        dir[(int)(slash - dir)] = '\0';
    } else {
        snprintf(dir, sizeof(dir), ".");
    }
    snprintf(ppath, sizeof(ppath), "%s/jam_snap_%s_particles.csv", dir, tag);
    snprintf(qpath, sizeof(qpath), "%s/jam_snap_%s_pairs.csv", dir, tag);

    reg = (int *)malloc(sizeof(int) * (size_t)n);
    keep = (int *)calloc((size_t)n, sizeof(int));
    if (!reg || !keep) {
        free(reg);
        free(keep);
        return;
    }

    for (i = 0; i < n; ++i) Rmean += sphere_radius[i];
    Rmean = (n > 0) ? (Rmean / (double)n) : 0.0;
    depth = 2.0 * ((Rmean > 0.0) ? Rmean : 0.5 * (cfg->R_min + cfg->R_max));

    for (i = 0; i < n; ++i) {
        double yf, yabs, xf = fabs(sphere_x[i] - cx);
        if (!rd_in_strip_or_patch(sphere_x[i], sphere_y[i], cx, cy, band)) {
            reg[i] = -1;
            continue;
        }
        yf = fabs(sphere_y[i] - cy) / Rd;
        yabs = fabs(sphere_y[i] - cy);
        if (yf >= cut_mp) reg[i] = 2;
        else if (yf < cut_cm) reg[i] = 0;
        else reg[i] = 1;
        /* interface strip participation */
        if (fabs(yabs - cut_cm * Rd) <= depth + 1.0e-12 ||
            fabs(yabs - cut_mp * Rd) <= depth + 1.0e-12)
            keep[i] = 1;
    }

    /* Legal CM/MP near-neighbor pairs also mark endpoints. */
    for (i = 0; i < n; ++i) {
        if (reg[i] < 0) continue;
        for (j = i + 1; j < n; ++j) {
            double dx, dy, d, sumR;
            int is_cm, is_mp;
            if (reg[j] < 0) continue;
            is_cm = ((reg[i] == 0 && reg[j] == 1) || (reg[i] == 1 && reg[j] == 0));
            is_mp = ((reg[i] == 1 && reg[j] == 2) || (reg[i] == 2 && reg[j] == 1));
            if (!is_cm && !is_mp) continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR <= 0.0 || d > sumR * (1.0 + gap_tol)) continue;
            keep[i] = 1;
            keep[j] = 1;
        }
    }

    fp = fopen(ppath, "w");
    fq = fopen(qpath, "w");
    if (!fp || !fq) {
        if (fp) fclose(fp);
        if (fq) fclose(fq);
        free(reg);
        free(keep);
        return;
    }
    fprintf(fp, "id,x,y,R,region,motion\n");
    for (i = 0; i < n; ++i) {
        const char *rname;
        if (!keep[i]) continue;
        if (reg[i] == 0) rname = "core";
        else if (reg[i] == 1) rname = "mid";
        else if (reg[i] == 2) rname = "polar";
        else rname = "out";
        /* packing-time: motion not classified yet */
        fprintf(fp, "%d,%.16e,%.16e,%.16e,%s,UNSET\n",
                i, sphere_x[i], sphere_y[i], sphere_radius[i], rname);
        nkeep++;
    }
    fprintf(fq, "idA,idB,d/(RA+RB),gap_rel,pair_type\n");
    for (i = 0; i < n; ++i) {
        if (reg[i] < 0) continue;
        for (j = i + 1; j < n; ++j) {
            double dx, dy, d, sumR, ratio, gap;
            const char *ptype = NULL;
            if (reg[j] < 0) continue;
            if ((reg[i] == 0 && reg[j] == 1) || (reg[i] == 1 && reg[j] == 0))
                ptype = "CM";
            else if ((reg[i] == 1 && reg[j] == 2) || (reg[i] == 2 && reg[j] == 1))
                ptype = "MP";
            else
                continue;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            d = sqrt(dx * dx + dy * dy);
            sumR = sphere_radius[i] + sphere_radius[j];
            if (sumR <= 0.0) continue;
            ratio = d / sumR;
            if (ratio > 1.0 + gap_tol) continue;
            gap = ratio - 1.0;
            fprintf(fq, "%d,%d,%.16e,%.16e,%s\n", i, j, ratio, gap, ptype);
        }
    }
    fclose(fp);
    fclose(fq);
    printf("[L1] jam_snap %s particles=%d -> %s ; pairs -> %s\n",
           tag, nkeep, ppath, qpath);
    free(reg);
    free(keep);
}

static int rd_jam_audit_want_stage(int stage)
{
    if (stage <= 0) return 0;
    if (stage <= 5) return 1;
    if (stage == 10 || stage == 20 || stage == 40 || stage == 60 ||
        stage == 80 || stage == 100 || stage == 120 || stage == 150 ||
        stage == 200)
        return 1;
    return (stage % 20 == 0);
}

static int rd_grid_cell(const RdGrid *g, double x, double y)
{
    int cx = (int)((x - g->xlo) / g->cell);
    int cy = (int)((y - g->ylo) / g->cell);
    if (cx < 0) cx = 0;
    if (cy < 0) cy = 0;
    if (cx >= g->nx) cx = g->nx - 1;
    if (cy >= g->ny) cy = g->ny - 1;
    return cy * g->nx + cx;
}

/* Cell size must stay >= 2*R_max_cur so a 3x3 scan cannot miss a contact. */
static int rd_grid_ensure(RdGrid *g, double R_max_cur, double cx, double cy,
                          double Rd)
{
    double need = 2.0 * R_max_cur * (1.0 + 1.0e-9);
    int ncell;
    if (g->head && g->cell >= need) return 0;
    g->cell = need;
    g->nx = (int)ceil(2.0 * Rd / g->cell) + 3;
    g->ny = g->nx;
    ncell = g->nx * g->ny;
    free(g->head);
    g->head = (int *)malloc(sizeof(int) * (size_t)ncell);
    if (!g->head) return -1;
    g->ncell = ncell;
    g->xlo = cx - Rd - g->cell;
    g->ylo = cy - Rd - g->cell;
    return 0;
}

static void rd_grid_build(RdGrid *g, int n)
{
    int i, k;
    for (k = 0; k < g->ncell; ++k) g->head[k] = -1;
    for (i = 0; i < n; ++i) {
        k = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        g->next[i] = g->head[k];
        g->head[k] = i;
    }
}

/* Signed distance to the nearest particle surface; negative means inside. */
static double rd_nearest_surface(const RdGrid *g, double x, double y,
                                 double R_max_cur)
{
    int c = rd_grid_cell(g, x, y);
    int cx = c % g->nx;
    int cy = c / g->nx;
    double best = 1.0e300;
    int k;

    for (k = 0; k < g->nx; ++k) {
        int ix, iy;
        if (k > 0 && best <= (double)(k - 1) * g->cell - R_max_cur)
            break;
        for (iy = cy - k; iy <= cy + k; ++iy) {
            if (iy < 0 || iy >= g->ny) continue;
            for (ix = cx - k; ix <= cx + k; ++ix) {
                int j;
                if (ix < 0 || ix >= g->nx) continue;
                if (k > 0 && abs(ix - cx) != k && abs(iy - cy) != k) continue;
                for (j = g->head[iy * g->nx + ix]; j >= 0; j = g->next[j]) {
                    double dx = x - sphere_x[j];
                    double dy = y - sphere_y[j];
                    double d = sqrt(dx * dx + dy * dy) - sphere_radius[j];
                    if (d < best) best = d;
                }
            }
        }
    }
    return best;
}

/*
 * Read-only max inflated overlap (same contact rule as rd_relax_sweep).
 * Does not move particles.
 */
static double rd_max_overlap(RdGrid *g, int n, double seps)
{
    double max_ov = 0.0;
    int i;

    rd_grid_build(g, n);
    for (i = 0; i < n; ++i) {
        int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        int cxi = ci % g->nx;
        int cyi = ci / g->nx;
        int ox, oy;
        for (oy = -1; oy <= 1; ++oy) {
            int yy = cyi + oy;
            if (yy < 0 || yy >= g->ny) continue;
            for (ox = -1; ox <= 1; ++ox) {
                int xx = cxi + ox;
                int j;
                if (xx < 0 || xx >= g->nx) continue;
                for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                    double dx, dy, d, sumR, ov;
                    if (j <= i) continue;
                    dx = sphere_x[j] - sphere_x[i];
                    dy = sphere_y[j] - sphere_y[i];
                    d = sqrt(dx * dx + dy * dy);
                    sumR = (sphere_radius[i] + sphere_radius[j]) * (1.0 + seps);
                    if (d >= sumR) continue;
                    ov = sumR - d;
                    if (ov > max_ov) max_ov = ov;
                }
            }
        }
    }
    return max_ov;
}

/*
 * One relaxation sweep. Returns the largest overlap seen before the
 * displacement was applied.
 */
static double rd_relax_sweep(RdGrid *g, int n, double seps, double relax,
                             double cx, double cy, double Rd)
{
    double max_ov = 0.0;
    int i;

    rd_grid_build(g, n);
    for (i = 0; i < n; ++i) g->ddx[i] = g->ddy[i] = 0.0;

    for (i = 0; i < n; ++i) {
        int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        int cxi = ci % g->nx;
        int cyi = ci / g->nx;
        int ox, oy;
        for (oy = -1; oy <= 1; ++oy) {
            int yy = cyi + oy;
            if (yy < 0 || yy >= g->ny) continue;
            for (ox = -1; ox <= 1; ++ox) {
                int xx = cxi + ox;
                int j;
                if (xx < 0 || xx >= g->nx) continue;
                for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                    double dx, dy, d, sumR, ov, ux, uy, push;
                    if (j <= i) continue;
                    dx = sphere_x[j] - sphere_x[i];
                    dy = sphere_y[j] - sphere_y[i];
                    d = sqrt(dx * dx + dy * dy);
                    sumR = (sphere_radius[i] + sphere_radius[j]) * (1.0 + seps);
                    if (d >= sumR) continue;
                    ov = sumR - d;
                    if (ov > max_ov) max_ov = ov;
                    if (d < 1.0e-18) {
                        ux = 1.0; uy = 0.0;
                    } else {
                        ux = dx / d; uy = dy / d;
                    }
                    push = 0.5 * relax * ov;
                    g->ddx[i] -= ux * push;
                    g->ddy[i] -= uy * push;
                    g->ddx[j] += ux * push;
                    g->ddy[j] += uy * push;
                }
            }
        }
    }

    if (max_ov <= 0.0) return 0.0;

    for (i = 0; i < n; ++i) {
        sphere_x[i] += g->ddx[i];
        sphere_y[i] += g->ddy[i];
        rd_clamp_to_disk(i, cx, cy, Rd);
    }
    return max_ov;
}

/*
 * Like rd_relax_sweep, but only particles within rad of (x0,y0) are moved.
 * Neighbor forces still use the full local grid so contacts with the frozen
 * shell are respected.
 */
static double rd_relax_near(RdGrid *g, int n, double seps, double relax,
                            double cx, double cy, double Rd,
                            double x0, double y0, double rad)
{
    double max_ov = 0.0;
    double rad2 = rad * rad;
    int i;

    rd_grid_build(g, n);
    for (i = 0; i < n; ++i) g->ddx[i] = g->ddy[i] = 0.0;

    for (i = 0; i < n; ++i) {
        int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        int cxi = ci % g->nx;
        int cyi = ci / g->nx;
        int ox, oy;
        for (oy = -1; oy <= 1; ++oy) {
            int yy = cyi + oy;
            if (yy < 0 || yy >= g->ny) continue;
            for (ox = -1; ox <= 1; ++ox) {
                int xx = cxi + ox;
                int j;
                if (xx < 0 || xx >= g->nx) continue;
                for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                    double dx, dy, d, sumR, ov, ux, uy, push;
                    if (j <= i) continue;
                    dx = sphere_x[j] - sphere_x[i];
                    dy = sphere_y[j] - sphere_y[i];
                    d = sqrt(dx * dx + dy * dy);
                    sumR = (sphere_radius[i] + sphere_radius[j]) * (1.0 + seps);
                    if (d >= sumR) continue;
                    ov = sumR - d;
                    if (ov > max_ov) max_ov = ov;
                    if (d < 1.0e-18) {
                        ux = 1.0; uy = 0.0;
                    } else {
                        ux = dx / d; uy = dy / d;
                    }
                    push = 0.5 * relax * ov;
                    g->ddx[i] -= ux * push;
                    g->ddy[i] -= uy * push;
                    g->ddx[j] += ux * push;
                    g->ddy[j] += uy * push;
                }
            }
        }
    }

    if (max_ov <= 0.0) return 0.0;

    for (i = 0; i < n; ++i) {
        double dx0 = sphere_x[i] - x0;
        double dy0 = sphere_y[i] - y0;
        if (dx0 * dx0 + dy0 * dy0 > rad2) continue;
        sphere_x[i] += g->ddx[i];
        sphere_y[i] += g->ddy[i];
        rd_clamp_to_disk(i, cx, cy, Rd);
    }
    return max_ov;
}

static void rd_update_mass(int n, double rho, double th)
{
    int i;
    for (i = 0; i < n; ++i)
        sphere_mass[i] = rho * M_PI * sphere_radius[i] * sphere_radius[i] * th;
}

static void rd_md_scales(double s, double Rmin, double rho, double th,
                         double *kn, double *omega, double *dt, double *damp)
{
    double Rref = s * Rmin;
    double mref;
    if (Rref < 1.0e-18) Rref = 1.0e-18;
    mref = rho * M_PI * Rref * Rref * th;
    if (mref < 1.0e-18) mref = 1.0e-18;
    *kn = RD_MD_KN_FAC * mref / (Rref * Rref);
    *omega = sqrt(*kn / mref);
    *dt = RD_MD_DT_FAC / (*omega);
    *damp = RD_MD_DAMP_FAC * (*omega);
}

static void rd_zero_v(int n)
{
    int i;
    for (i = 0; i < n; ++i)
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
}

static void rd_kick(int n, double vamp)
{
    int i;
    for (i = 0; i < n; ++i) {
        sphere_vx[i] += vamp * (2.0 * rd_u01() - 1.0);
        sphere_vy[i] += vamp * (2.0 * rd_u01() - 1.0);
    }
}

static double rd_min_unit(const double *unit, int n);

/*
 * Linear repulsive contacts + circular wall. Overlap is measured against the
 * sep_eps-inflated radii so a quenched state is already on the hard-sphere
 * side of L1-4. Forces are stored in g->ddx/ddy. Overlaps larger than
 * 0.2*(Ri+Rj) are capped so a sudden growth step cannot explode.
 */
static double rd_md_forces(RdGrid *g, int n, double kn, double seps,
                           double cx, double cy, double Rd)
{
    double max_ov = 0.0;
    int i;

    rd_grid_build(g, n);
    for (i = 0; i < n; ++i) g->ddx[i] = g->ddy[i] = 0.0;

    for (i = 0; i < n; ++i) {
        int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
        int cxi = ci % g->nx;
        int cyi = ci / g->nx;
        int ox, oy;
        double dxw, dyw, rw, rlim, ovw, Fn;
        for (oy = -1; oy <= 1; ++oy) {
            int yy = cyi + oy;
            if (yy < 0 || yy >= g->ny) continue;
            for (ox = -1; ox <= 1; ++ox) {
                int xx = cxi + ox;
                int j;
                if (xx < 0 || xx >= g->nx) continue;
                for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                    double dx, dy, d, sumR, ov, ux, uy, F, cap;
                    if (j <= i) continue;
                    dx = sphere_x[j] - sphere_x[i];
                    dy = sphere_y[j] - sphere_y[i];
                    d = sqrt(dx * dx + dy * dy);
                    sumR = (sphere_radius[i] + sphere_radius[j]) * (1.0 + seps);
                    if (d >= sumR) continue;
                    ov = sumR - d;
                    if (ov > max_ov) max_ov = ov;
                    cap = 0.2 * sumR;
                    if (ov > cap) ov = cap;
                    if (d < 1.0e-18) {
                        ux = 1.0; uy = 0.0;
                    } else {
                        ux = dx / d; uy = dy / d;
                    }
                    F = kn * ov;
                    g->ddx[i] -= ux * F;
                    g->ddy[i] -= uy * F;
                    g->ddx[j] += ux * F;
                    g->ddy[j] += uy * F;
                }
            }
        }
        dxw = sphere_x[i] - cx;
        dyw = sphere_y[i] - cy;
        rw = sqrt(dxw * dxw + dyw * dyw);
        rlim = Rd - sphere_radius[i] * (1.0 + seps);
        if (rlim < 0.0) rlim = 0.0;
        if (rw > rlim && rw > 1.0e-18) {
            ovw = rw - rlim;
            if (ovw > max_ov) max_ov = ovw;
            if (ovw > 0.2 * sphere_radius[i]) ovw = 0.2 * sphere_radius[i];
            Fn = kn * ovw;
            g->ddx[i] -= Fn * dxw / rw;
            g->ddy[i] -= Fn * dyw / rw;
        }
    }
    return max_ov;
}

/*
 * Grow s from s_from to s_to over the first half of the block (if they
 * differ), then quench. Linear drag is reduced during growth so inertia can
 * rearrange the pack, then restored for the freeze. Returns the inflated
 * overlap after the last force evaluation.
 */
static double rd_md_quench(RdGrid *g, int n, const double *unit,
                           double s_from, double s_to, int n_steps,
                           double seps, double rho, double th,
                           double cx, double cy, double Rd,
                           double Rmin, double Rmax, int *iters_total)
{
    double kn, omega, dt, damp, max_ov = 1.0e300;
    double ov_tol, s_hi;
    int n_grow, step, i;

    if (n <= 0 || n_steps <= 0) return 0.0;
    s_hi = (s_to > s_from) ? s_to : s_from;
    if (rd_grid_ensure(g, s_hi * Rmax, cx, cy, Rd) != 0) return 1.0e300;
    rd_md_scales(s_hi, Rmin, rho, th, &kn, &omega, &dt, &damp);
    ov_tol = RD_MD_OV_SOFT * (s_to * Rmin);
    n_grow = 0;
    if (s_to > s_from * (1.0 + 1.0e-15)) {
        n_grow = n_steps / 2;
        if (n_grow < 1) n_grow = 1;
    }

    for (i = 0; i < n; ++i)
        sphere_radius[i] = s_from * unit[i];
    rd_update_mass(n, rho, th);

    for (step = 0; step < n_steps; ++step) {
        int growing = (step < n_grow);
        double den, damp_now;
        if (growing) {
            double s_cur = s_from + (s_to - s_from) *
                           (double)(step + 1) / (double)n_grow;
            for (i = 0; i < n; ++i)
                sphere_radius[i] = s_cur * unit[i];
            rd_update_mass(n, rho, th);
        } else if (step == n_grow) {
            for (i = 0; i < n; ++i)
                sphere_radius[i] = s_to * unit[i];
            rd_update_mass(n, rho, th);
        }
        max_ov = rd_md_forces(g, n, kn, seps, cx, cy, Rd);
        if (!growing && max_ov <= ov_tol) break;
        damp_now = growing ? (0.2 * damp) : damp;
        den = 1.0 + dt * damp_now;
        for (i = 0; i < n; ++i) {
            double m = sphere_mass[i];
            double ax, ay;
            if (m <= 0.0) continue;
            ax = g->ddx[i] / m;
            ay = g->ddy[i] / m;
            sphere_vx[i] = (sphere_vx[i] + dt * ax) / den;
            sphere_vy[i] = (sphere_vy[i] + dt * ay) / den;
            sphere_x[i] += dt * sphere_vx[i];
            sphere_y[i] += dt * sphere_vy[i];
        }
        if (iters_total) (*iters_total)++;
    }
    for (i = 0; i < n; ++i)
        sphere_radius[i] = s_to * unit[i];
    rd_update_mass(n, rho, th);
    max_ov = rd_md_forces(g, n, kn, seps, cx, cy, Rd);
    return max_ov;
}

/* Affine shrink + geometric push until inflated overlap is below sep_eps. */
static int rd_harden(RdGrid *g, int n, double *s, const double *unit,
                     double seps, double relax, double cx, double cy,
                     double Rd, int n_pass, int n_sweep, int *iters_total)
{
    int p, i;
    double unit_min = rd_min_unit(unit, n);
    if (n <= 0) return 0;
    for (p = 0; p < n_pass; ++p) {
        double ov = 0.0;
        double ov_tol = seps * ((*s) * unit_min);
        for (i = 0; i < n_sweep; ++i) {
            ov = rd_relax_sweep(g, n, seps, relax, cx, cy, Rd);
            if (iters_total) (*iters_total)++;
            if (ov <= ov_tol) return 0;
        }
        if (ov <= ov_tol) return 0;
        if (ov <= 0.0) return 0;
        {
            double back = ov / ((*s) * unit_min + ov);
            if (back > 0.05) back = 0.05;
            if (back < 1.0e-16) return -1;
            *s *= (1.0 - back);
        }
        for (i = 0; i < n; ++i) {
            sphere_radius[i] = (*s) * unit[i];
            rd_clamp_to_disk(i, cx, cy, Rd);
        }
    }
    return -1;
}

/*
 * Scan the disk for inscribed voids and fill those that can host a particle.
 * budget == 0 means measure only. r_void_max_out receives the largest void
 * radius seen before any insertion. If n_void_ge_out is non-NULL, it receives
 * the number of scan sites with r_void >= R_min_cur (pre-insert).
 * cavity_aware: sample unit R from U[Rmin,Rmax] (via R_min_cur/s..), insert
 * only if the cavity hosts it, then neighborhood-relax.
 * Returns the number of particles added.
 */
static int rd_void_fill(RdGrid *g, int *n, RdCand *cand, const double *unit_ro,
                        double *unit, double s, double R_min_cur,
                        double R_max_cur, double seps, double cx, double cy,
                        double Rd, int step_div, int budget, int cap,
                        int cavity_aware, int local_iters, double relax,
                        double *r_void_max_out, int *n_void_ge_out,
                        const RandDensePackConfig *cfg)
{
    double h, r_void_max = 0.0;
    int nside, ix, iy, n_cand = 0, inserted = 0, ci;
    const int n_try = 8;
    int iface_on = (cfg && cfg->iface_nlayers > 0) ? 1 : 0;
    int bias_cm = 1, bias_mp = 1;
    double Rmean = 0.0, depth = 0.0, gap_tol = 0.01;

    (void)unit_ro;
    if (step_div < 1) step_div = 1;
    if (local_iters <= 0) local_iters = 64;
    h = R_min_cur / (double)step_div;
    nside = (int)ceil(2.0 * Rd / h) + 1;

    if (rd_grid_ensure(g, R_max_cur, cx, cy, Rd) != 0) return 0;
    rd_grid_build(g, *n);

    for (iy = 0; iy < nside; ++iy) {
        double y = cy - Rd + (double)iy * h;
        for (ix = 0; ix < nside; ++ix) {
            double x = cx - Rd + (double)ix * h;
            double dx = x - cx, dy = y - cy;
            double r = sqrt(dx * dx + dy * dy);
            double d, r_void;
            if (r > Rd) continue;
            d = rd_nearest_surface(g, x, y, R_max_cur);
            if (d <= 0.0) continue;
            r_void = (Rd - r < d) ? (Rd - r) : d;
            if (r_void > r_void_max) r_void_max = r_void;
            if (r_void < R_min_cur) continue;
            if (n_cand >= RD_MAX_CAND) continue;
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r = r_void;
            cand[n_cand].prio = 0;
            n_cand++;
        }
    }

    if (r_void_max_out) *r_void_max_out = r_void_max;
    if (n_void_ge_out) *n_void_ge_out = n_cand;
    if (budget <= 0 || n_cand == 0) return 0;

    /* Soft interface bias: only cavities that can form a true cross-cut
     * near-neighbor bridge (not merely "in the band"). Caps stop bias only. */
    if (iface_on) {
        double cut_cm = (cfg->iface_cut_cm > 0.0) ? cfg->iface_cut_cm : 0.30;
        double cut_mp = (cfg->iface_cut_mp > 0.0) ? cfg->iface_cut_mp : 0.80;
        double band = cfg->iface_band_half;
        double phi_cm = 0.0, Z_cm = 0.0, phi_mp = 0.0, Z_mp = 0.0;
        Rmean = rd_mean_radius(*n);
        if (Rmean <= 0.0) Rmean = 0.5 * (R_min_cur + R_max_cur);
        depth = 2.0 * Rmean * (double)cfg->iface_nlayers;
        gap_tol = (cfg->iface_gap_tol_rel > 0.0) ? cfg->iface_gap_tol_rel : 0.01;
        rd_iface_strip_stats(*n, cx, cy, Rd, cut_cm, depth, band, gap_tol,
                             &phi_cm, &Z_cm);
        rd_iface_strip_stats(*n, cx, cy, Rd, cut_mp, depth, band, gap_tol,
                             &phi_mp, &Z_mp);
        if (cfg->iface_Z_cap > 0.0 && Z_cm >= cfg->iface_Z_cap) bias_cm = 0;
        if (cfg->iface_phi_cap > 0.0 && phi_cm >= cfg->iface_phi_cap) bias_cm = 0;
        if (cfg->iface_Z_cap > 0.0 && Z_mp >= cfg->iface_Z_cap) bias_mp = 0;
        if (cfg->iface_phi_cap > 0.0 && phi_mp >= cfg->iface_phi_cap) bias_mp = 0;
        for (ci = 0; ci < n_cand; ++ci) {
            double R_est = 0.5 * (R_min_cur + R_max_cur);
            if (R_est > cand[ci].r / (1.0 + 2.0 * seps))
                R_est = cand[ci].r / (1.0 + 2.0 * seps);
            if (R_est < R_min_cur) R_est = R_min_cur;
            if (R_est > R_max_cur) R_est = R_max_cur;
            cand[ci].prio = 0;
            if (bias_cm &&
                rd_cross_cut_opportunity(cand[ci].x, cand[ci].y, R_est, *n,
                                         cx, cy, Rd, cut_cm, depth, band,
                                         gap_tol))
                cand[ci].prio = 1;
            else if (bias_mp &&
                     rd_cross_cut_opportunity(cand[ci].x, cand[ci].y, R_est, *n,
                                              cx, cy, Rd, cut_mp, depth, band,
                                              gap_tol))
                cand[ci].prio = 1;
        }
    }

    qsort(cand, (size_t)n_cand, sizeof(RdCand), rd_cand_cmp);

    for (ci = 0; ci < n_cand && inserted < budget; ++ci) {
        double x = cand[ci].x, y = cand[ci].y;
        double dx = x - cx, dy = y - cy;
        double r = sqrt(dx * dx + dy * dy);
        double d, r_void, R_new, u_new;
        int ok = 0, t, li;

        if (*n >= cap) break;
        /* Re-measure against the current pack: earlier insertions count. */
        d = rd_nearest_surface(g, x, y, R_max_cur);
        if (d <= 0.0) continue;
        r_void = (Rd - r < d) ? (Rd - r) : d;

        if (cavity_aware) {
            double u_lo = R_min_cur / s;
            double u_hi = R_max_cur / s;
            for (t = 0; t < n_try; ++t) {
                u_new = u_lo + (u_hi - u_lo) * rd_u01();
                R_new = s * u_new;
                if (r_void >= R_new * (1.0 + 2.0 * seps)) {
                    ok = 1;
                    break;
                }
            }
            if (!ok) continue;
        } else {
            R_new = r_void / (1.0 + 2.0 * seps);
            if (R_new > R_max_cur) R_new = R_max_cur;
            if (R_new < R_min_cur) continue;
            u_new = R_new / s;
        }

        /* Priority cavities must still form a true cross-cut NN bridge. */
        if (iface_on && cand[ci].prio > 0) {
            double cut_cm = (cfg->iface_cut_cm > 0.0) ? cfg->iface_cut_cm : 0.30;
            double cut_mp = (cfg->iface_cut_mp > 0.0) ? cfg->iface_cut_mp : 0.80;
            double band = cfg->iface_band_half;
            Rmean = rd_mean_radius(*n);
            if (Rmean <= 0.0) Rmean = 0.5 * (R_min_cur + R_max_cur);
            depth = 2.0 * Rmean * (double)cfg->iface_nlayers;
            gap_tol = (cfg->iface_gap_tol_rel > 0.0) ? cfg->iface_gap_tol_rel : 0.01;
            if (!rd_cross_cut_opportunity(x, y, R_new, *n, cx, cy, Rd, cut_cm,
                                          depth, band, gap_tol) &&
                !rd_cross_cut_opportunity(x, y, R_new, *n, cx, cy, Rd, cut_mp,
                                          depth, band, gap_tol))
                continue;
        }

        rd_write_sphere(*n, x, y, 0.0, R_new, 1.0);
        unit[*n] = u_new;
        (*n)++;
        sphere_num = *n;
        inserted++;
        rd_grid_build(g, *n);

        if (cavity_aware) {
            double rad = 4.0 * R_max_cur;
            double ov_tol = 0.5 * seps * 2.0 * R_min_cur;
            for (li = 0; li < local_iters; ++li) {
                double ov = rd_relax_near(g, *n, seps, relax, cx, cy, Rd,
                                          x, y, rad);
                if (ov <= ov_tol) break;
            }
            rd_grid_build(g, *n);
        }
    }

    return inserted;
}

/* DELETE-only compaction that keeps unit[] aligned with the sphere SoA. */
static void rd_compact_keep(int i, int w, double *unit)
{
    if (w == i) return;
    sphere_x[w] = sphere_x[i];
    sphere_y[w] = sphere_y[i];
    sphere_z[w] = sphere_z[i];
    sphere_vx[w] = sphere_vx[i];
    sphere_vy[w] = sphere_vy[i];
    sphere_vz[w] = sphere_vz[i];
    sphere_ax[w] = sphere_ax[i];
    sphere_ay[w] = sphere_ay[i];
    sphere_az[w] = sphere_az[i];
    sphere_fx[w] = sphere_fx[i];
    sphere_fy[w] = sphere_fy[i];
    sphere_fz[w] = sphere_fz[i];
    sphere_radius[w] = sphere_radius[i];
    sphere_mass[w] = sphere_mass[i];
    sphere_motion_mode[w] = sphere_motion_mode[i];
    sphere_region[w] = sphere_region[i];
    sphere_hostTet[w] = sphere_hostTet[i];
    sphere_N1[w] = sphere_N1[i];
    sphere_N2[w] = sphere_N2[i];
    sphere_N3[w] = sphere_N3[i];
    sphere_N4[w] = sphere_N4[i];
    unit[w] = unit[i];
}

/*
 * Prune rattlers in place. Same rule as the driver-side check (geometric
 * contact count with tol_rel, repeated because a deletion exposes new
 * rattlers); the only difference is that it runs inside the expansion loop.
 */
static int rd_remove_rattlers(RdGrid *g, int *n, double *unit, int *Zbuf,
                              double tol_rel, int z_min, int max_pass,
                              double R_max_cur, double cx, double cy,
                              double Rd)
{
    int pass, total = 0;

    if (z_min <= 0 || max_pass <= 0) return 0;
    if (tol_rel < 0.0) tol_rel = 0.0;
    if (rd_grid_ensure(g, R_max_cur, cx, cy, Rd) != 0) return 0;

    for (pass = 0; pass < max_pass; ++pass) {
        int i, w, dropped;
        rd_grid_build(g, *n);
        for (i = 0; i < *n; ++i) Zbuf[i] = 0;
        for (i = 0; i < *n; ++i) {
            int ci = rd_grid_cell(g, sphere_x[i], sphere_y[i]);
            int cxi = ci % g->nx;
            int cyi = ci / g->nx;
            int ox, oy;
            for (oy = -1; oy <= 1; ++oy) {
                int yy = cyi + oy;
                if (yy < 0 || yy >= g->ny) continue;
                for (ox = -1; ox <= 1; ++ox) {
                    int xx = cxi + ox;
                    int j;
                    if (xx < 0 || xx >= g->nx) continue;
                    for (j = g->head[yy * g->nx + xx]; j >= 0; j = g->next[j]) {
                        double dx, dy, d, sumR;
                        if (j <= i) continue;
                        dx = sphere_x[i] - sphere_x[j];
                        dy = sphere_y[i] - sphere_y[j];
                        d = sqrt(dx * dx + dy * dy);
                        sumR = sphere_radius[i] + sphere_radius[j];
                        if (d <= sumR * (1.0 + tol_rel)) {
                            Zbuf[i]++;
                            Zbuf[j]++;
                        }
                    }
                }
            }
        }
        w = 0;
        for (i = 0; i < *n; ++i) {
            if (Zbuf[i] < z_min) continue;
            rd_compact_keep(i, w, unit);
            w++;
        }
        dropped = *n - w;
        *n = w;
        sphere_num = w;
        total += dropped;
        if (dropped == 0) break;
    }
    return total;
}

/*
 * Directed local rearrangement. Random jiggling moves particles isotropically,
 * so isolated pockets survive; here every particle steps toward the centre of
 * its nearest pocket, which merges small pockets into cavities large enough to
 * host an inserted particle. Overlaps created here are removed by the
 * relaxation sweeps that follow.
 */
static int rd_drift(RdGrid *g, int n, RdCand *cand, double R_min_cur,
                    double R_max_cur, double frac, double cx, double cy,
                    double Rd)
{
    double h = R_min_cur, thr = 0.5 * R_min_cur;
    double reach = 3.0 * R_max_cur, amp = frac * R_min_cur;
    int nside, ix, iy, n_cand = 0, use, i, moved = 0;

    if (rd_grid_ensure(g, R_max_cur, cx, cy, Rd) != 0) return 0;
    rd_grid_build(g, n);
    nside = (int)ceil(2.0 * Rd / h) + 1;

    for (iy = 0; iy < nside; ++iy) {
        double y = cy - Rd + (double)iy * h;
        for (ix = 0; ix < nside; ++ix) {
            double x = cx - Rd + (double)ix * h;
            double dx = x - cx, dy = y - cy;
            double r = sqrt(dx * dx + dy * dy);
            double d, r_void;
            if (r > Rd) continue;
            d = rd_nearest_surface(g, x, y, R_max_cur);
            if (d <= 0.0) continue;
            r_void = (Rd - r < d) ? (Rd - r) : d;
            if (r_void < thr) continue;
            if (n_cand >= RD_MAX_CAND) continue;
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r = r_void;
            n_cand++;
        }
    }
    if (n_cand == 0) return 0;

    qsort(cand, (size_t)n_cand, sizeof(RdCand), rd_cand_cmp);
    use = (n_cand < RD_MAX_DRIFT) ? n_cand : RD_MAX_DRIFT;

    for (i = 0; i < n; ++i) {
        double bx = 0.0, by = 0.0, bd = 1.0e300, step;
        int c;
        for (c = 0; c < use; ++c) {
            double dx = cand[c].x - sphere_x[i];
            double dy = cand[c].y - sphere_y[i];
            double d = sqrt(dx * dx + dy * dy);
            if (d < bd) { bd = d; bx = dx; by = dy; }
        }
        if (bd > reach || bd < 1.0e-18) continue;
        step = (amp < 0.5 * bd) ? amp : 0.5 * bd;
        sphere_x[i] += bx / bd * step;
        sphere_y[i] += by / bd * step;
        rd_clamp_to_disk(i, cx, cy, Rd);
        moved++;
    }
    return moved;
}

static void rd_shake(int n, double amp, double cx, double cy, double Rd)
{
    int i;
    for (i = 0; i < n; ++i) {
        sphere_x[i] += amp * (2.0 * rd_u01() - 1.0);
        sphere_y[i] += amp * (2.0 * rd_u01() - 1.0);
        rd_clamp_to_disk(i, cx, cy, Rd);
    }
}

static double rd_min_unit(const double *unit, int n);

/*
 * One heal sequence: fill voids -> prune rattlers -> settle.
 * Called after the start relaxation, after every accepted expansion and once
 * at exit, so a pruned hole is re-filled and re-expanded instead of surviving
 * to the end of the run.
 */
static void rd_heal(RdGrid *g, int *n, RdCand *cand, double *unit, int *Zbuf,
                    const RandDensePackConfig *cfg, double s, double seps,
                    double relax, int cap, int allow_prune, int *n_ins_total,
                    int *n_rem_total, double *unit_min, int *iters_total,
                    double *r_void_max)
{
    int budget = cap - *n;
    int left = cfg->max_insert - *n_ins_total;
    int i, ins = 0, rem = 0;
    double ov_tol;

    if (left < budget) budget = left;
    if (budget < 0) budget = 0;
    if (budget > 0) {
        int cav = (cfg->cavity_aware != 0) ? 1 : 0;
        int lit = cfg->cavity_local_iters;
        ins = rd_void_fill(g, n, cand, unit, unit, s,
                           s * cfg->R_min, s * cfg->R_max, seps,
                           cfg->cx, cfg->cy, cfg->Rd, cfg->void_step_div,
                           budget, cap, cav, lit, relax, r_void_max, NULL, cfg);
        *n_ins_total += ins;
    }

    /* Before jamming, a low contact count is the normal state rather than a
     * rattler, so pruning is only enabled once the step has been refined. */
    if (allow_prune) {
        rem = rd_remove_rattlers(g, n, unit, Zbuf, cfg->rattler_tol_rel,
                                 cfg->rattler_z_min, cfg->rattler_max_pass,
                                 s * cfg->R_max, cfg->cx, cfg->cy, cfg->Rd);
        *n_rem_total += rem;
    }

    *unit_min = rd_min_unit(unit, *n);
    ov_tol = 0.5 * seps * 2.0 * (s * (*unit_min));
    for (i = 0; i < cfg->iter_per_stage; ++i) {
        double ov = rd_relax_sweep(g, *n, seps, relax,
                                   cfg->cx, cfg->cy, cfg->Rd);
        (*iters_total)++;
        if (ov <= ov_tol) break;
    }
}

static double rd_min_unit(const double *unit, int n)
{
    double m = 1.0e300;
    int i;
    for (i = 0; i < n; ++i)
        if (unit[i] < m) m = unit[i];
    return m;
}

static double rd_min_gap_rel(int n)
{
    double min_gap = 1.0e300;
    int i, j;
    for (i = 0; i < n; ++i) {
        for (j = i + 1; j < n; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double d = sqrt(dx * dx + dy * dy);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap;
            if (sumR <= 0.0) continue;
            gap = d / sumR - 1.0;
            if (gap < min_gap) min_gap = gap;
        }
    }
    return (n >= 2) ? min_gap : 0.0;
}

int sphere_generate_disk_random_dense(const RandDensePackConfig *cfg,
                                      RandDensePackReport *rep)
{
    RdGrid grid;
    RdCand *cand = NULL;
    double ER2, Rmin, Rmax, seps, relax, s, ds, sumR2;
    double unit_min, ov_tol, r_void_max = 0.0;
    double *unit = NULL, *sx = NULL, *sy = NULL, *sunit = NULL;
    int *Zbuf = NULL;
    int N0, n, cap, sn, i, stage, settled, ok_start = 0;
    int n_recov = 0, stall_run = 0, shake_at_level = 0, drift_used = 0;
    int iters_total = 0, n_shake = 0, n_drift = 0;
    int n_ins_total = 0, n_rem_total = 0;
    FILE *jaud = NULL;

    if (!cfg || !rep) return -1;
    memset(rep, 0, sizeof(*rep));
    memset(&grid, 0, sizeof(grid));

    Rmin = cfg->R_min;
    Rmax = cfg->R_max;
    if (cfg->Rd <= 0.0 || Rmin <= 0.0 || Rmax < Rmin) return -1;
    if (cfg->rho <= 0.0 || cfg->thickness <= 0.0) return -1;
    if (cfg->phi_target <= 0.0 || cfg->phi_target >= 1.0) return -1;
    if (cfg->s_start <= 0.0 || cfg->ds_init <= 0.0 || cfg->ds_tol <= 0.0)
        return -1;
    if (cfg->max_stage <= 0 || cfg->iter_per_stage <= 0) return -1;
    if (cfg->max_recov < 0 || cfg->shake_per_level < 0) return -1;
    if (cfg->max_insert < 0 || cfg->void_step_div < 1) return -1;

    if (cfg->jam_audit_path[0] != '\0') {
        jaud = fopen(cfg->jam_audit_path, "w");
        if (jaud) {
            fprintf(jaud,
                    "tag,stage,s,n,n_band,n_core,n_mid,n_polar,cm,mp,"
                    "CM_Ncore,MP_Nmid,d3_cm_rate,d3_mp_rate,d3_cm_n,d3_mp_n,"
                    "Z_cm,phi_cm,Z_mp,phi_mp\n");
            fflush(jaud);
        } else {
            fprintf(stderr, "[L1] jam_audit open failed: %s\n",
                    cfg->jam_audit_path);
        }
    }

    /* E[R^2] for R ~ U[Rmin,Rmax] fixes the initial count. */
    if (Rmax - Rmin > 1.0e-18)
        ER2 = (Rmax * Rmax * Rmax - Rmin * Rmin * Rmin) /
              (3.0 * (Rmax - Rmin));
    else
        ER2 = Rmin * Rmin;

    N0 = (int)floor(cfg->phi_target * cfg->Rd * cfg->Rd / ER2 + 0.5);
    if (N0 < 2) {
        if (jaud) fclose(jaud);
        return -1;
    }
    cap = N0 + cfg->max_insert;
    if (cap > proto_cap_sphere) cap = proto_cap_sphere;
    if (N0 > cap) {
        fprintf(stderr, "[L1] N=%d exceeds sphere cap %d\n",
                N0, proto_cap_sphere);
        if (jaud) fclose(jaud);
        return -1;
    }

    unit = (double *)malloc(sizeof(double) * (size_t)cap);
    sunit = (double *)malloc(sizeof(double) * (size_t)cap);
    sx = (double *)malloc(sizeof(double) * (size_t)cap);
    sy = (double *)malloc(sizeof(double) * (size_t)cap);
    grid.next = (int *)malloc(sizeof(int) * (size_t)cap);
    grid.ddx = (double *)malloc(sizeof(double) * (size_t)cap);
    grid.ddy = (double *)malloc(sizeof(double) * (size_t)cap);
    cand = (RdCand *)malloc(sizeof(RdCand) * RD_MAX_CAND);
    Zbuf = (int *)malloc(sizeof(int) * (size_t)cap);
    if (!unit || !sunit || !sx || !sy || !grid.next || !grid.ddx ||
        !grid.ddy || !cand || !Zbuf) {
        if (jaud) fclose(jaud);
        free(unit); free(sunit); free(sx); free(sy);
        free(grid.next); free(grid.ddx); free(grid.ddy); free(cand);
        free(Zbuf);
        return -1;
    }

    rd_seed(cfg->seed);
    for (i = 0; i < N0; ++i)
        unit[i] = Rmin + (Rmax - Rmin) * rd_u01();
    rd_sort_desc(unit, N0);
    unit_min = unit[N0 - 1];

    seps = (cfg->sep_eps > 0.0) ? cfg->sep_eps : 1.0e-9;
    relax = (cfg->relax > 0.0) ? cfg->relax : 1.0;
    s = cfg->s_start;
    n = N0;

    /* Random insertion (largest first) at the starting scale.
     * Optional iface seeds first; illegal seeds discarded (no backfill). */
    {
        int n_done = 0;
        int n_seed_ok = 0, n_seed_try = 0, n_seed_drop = 0;
        if (cfg->iface_seed_enable > 0) {
            const double cut_cm = (cfg->iface_cut_cm > 0.0) ? cfg->iface_cut_cm
                                                           : 0.30;
            const double cut_mp = (cfg->iface_cut_mp > 0.0) ? cfg->iface_cut_mp
                                                           : 0.80;
            double band = (cfg->iface_band_half > 0.0) ? cfg->iface_band_half
                                                      : (0.25 * cfg->Rd);
            double Rbar = 0.5 * (Rmin + Rmax);
            int n_slot, n_seed_cap, hl, si;
            double cuts[2];
            if (Rbar <= 0.0) Rbar = unit_min;
            n_slot = (int)floor(band / Rbar);
            if (n_slot < 1) n_slot = 1;
            n_seed_cap = 4 * n_slot;
            {
                int lim = (int)floor(0.08 * (double)N0);
                if (lim < 1) lim = 1;
                if (n_seed_cap > lim) {
                    /* Shrink slots symmetrically; do not force-fill later. */
                    n_slot = lim / 4;
                    if (n_slot < 1) n_slot = 1;
                    n_seed_cap = 4 * n_slot;
                    if (n_seed_cap > lim) n_seed_cap = lim;
                }
            }
            cuts[0] = cut_cm;
            cuts[1] = cut_mp;
            /* For each cut × slot: place both sides (cross-cut pair), same σ. */
            for (hl = 0; hl < 2 && n_done < N0; ++hl) {
                double cut = cuts[hl];
                for (si = 0; si < n_slot && n_done < N0; ++si) {
                    double xi, y_cut;
                    int sigma, side;
                    /* Alternating hemisphere by slot; both sides share σ. */
                    sigma = (si % 2 == 0) ? +1 : -1;
                    xi = -band + ((double)si + 0.5) * (2.0 * Rbar)
                         + (2.0 * rd_u01() - 1.0) * (0.1 * Rbar);
                    y_cut = cut * cfg->Rd;
                    for (side = -1; side <= +1; side += 2) {
                        double R, rlim, sx, yi, yn;
                        int ok, j;
                        if (n_done >= N0) break;
                        n_seed_try++;
                        R = s * unit[n_done];
                        rlim = cfg->Rd - R;
                        if (rlim < 0.0) {
                            n_seed_drop++;
                            continue;
                        }
                        yn = rd_u01() * (0.25 * Rbar);
                        sx = cfg->cx + xi;
                        /* Nominal cross-cut contact (gap≈0) + outward normal jitter. */
                        yi = cfg->cy
                             + (double)sigma * (y_cut + (double)side * (R + yn));
                        ok = 1;
                        if (!rd_in_cfg_patch(sx, yi, cfg->cx, cfg->cy, cfg))
                            ok = 0;
                        for (j = 0; ok && j < n_done; ++j) {
                            double dx = sx - sphere_x[j];
                            double dy = yi - sphere_y[j];
                            double sumR = R + sphere_radius[j];
                            if (dx * dx + dy * dy < sumR * sumR)
                                ok = 0;
                        }
                        if (!ok) {
                            n_seed_drop++;
                            continue;
                        }
                        rd_write_sphere(n_done, sx, yi, 0.0, R, 1.0);
                        n_done++;
                        n_seed_ok++;
                    }
                }
            }
            printf("[L1] iface_seed: try=%d ok=%d drop=%d "
                   "cap=%d slot=%d band=%.4g Rbar=%.4g\n",
                   n_seed_try, n_seed_ok, n_seed_drop, n_seed_cap, n_slot,
                   band, Rbar);
            (void)n_seed_cap;
        }
        for (; n_done < N0; ++n_done) {
            double R = s * unit[n_done];
            double rlim = cfg->Rd - R;
            double x, y;
            if (rlim < 0.0) rlim = 0.0;
            do {
                x = (2.0 * rd_u01() - 1.0) * rlim;
                y = (2.0 * rd_u01() - 1.0) * rlim;
            } while (x * x + y * y > rlim * rlim);
            rd_write_sphere(n_done, cfg->cx + x, cfg->cy + y, 0.0, R, 1.0);
        }
    }
    sphere_num = n;
    if (jaud) {
        rd_jam_audit_probe(jaud, "initial_placed", 0, s, n, cfg);
        rd_jam_iface_snapshot(cfg->jam_audit_path, "initial_placed", n, cfg);
    }

    if (rd_grid_ensure(&grid, s * Rmax, cfg->cx, cfg->cy, cfg->Rd) != 0) {
        if (jaud) fclose(jaud);
        free(unit); free(sunit); free(sx); free(sy);
        free(grid.next); free(grid.ddx); free(grid.ddy); free(cand);
        free(Zbuf);
        return -1;
    }

    /* Residual overlap may consume at most half of the sep_eps inflation, so
     * the true separation stays positive by a wide margin vs the L1-4 check. */
    ov_tol = 0.5 * seps * 2.0 * (s * unit_min);
    {
        double ov0 = rd_max_overlap(&grid, n, seps);
        double ov_last = ov0;
        int n_sweep = 0;
        for (i = 0; i < cfg->iter_per_stage; ++i) {
            double ov = rd_relax_sweep(&grid, n, seps, relax,
                                       cfg->cx, cfg->cy, cfg->Rd);
            iters_total++;
            n_sweep++;
            ov_last = ov;
            if (ov <= ov_tol) { ok_start = 1; break; }
        }
        printf("[L1] initial_relax_meta: s=%.6f ov0=%.6e ov_last=%.6e "
               "ov_tol=%.6e sweeps=%d ok=%d\n",
               s, ov0, ov_last, ov_tol, n_sweep, ok_start);
    }
    if (!ok_start) {
        fprintf(stderr, "[L1] start scale s=%.6f not relaxable\n", s);
        if (jaud) fclose(jaud);
        free(unit); free(sunit); free(sx); free(sy);
        free(grid.next); free(grid.ddx); free(grid.ddy); free(grid.head);
        free(cand); free(Zbuf);
        return -1;
    }
    if (jaud) {
        rd_jam_audit_probe(jaud, "initial_relax", 0, s, n, cfg);
        rd_jam_iface_snapshot(cfg->jam_audit_path, "initial_relax", n, cfg);
    }

    rd_zero_v(n);
    rd_heal(&grid, &n, cand, unit, Zbuf, cfg, s, seps, relax, cap, 0,
            &n_ins_total, &n_rem_total, &unit_min, &iters_total, &r_void_max);
    if (jaud)
        rd_jam_audit_probe(jaud, "start_heal", 0, s, n, cfg);

    sn = n;
    for (i = 0; i < n; ++i) { sx[i] = sphere_x[i]; sy[i] = sphere_y[i]; }
    memcpy(sunit, unit, sizeof(double) * (size_t)n);

    /* O'Hern growth. Recovery is a velocity kick at fixed s, then a quench.
     * Only accepted expansions consume the stage budget. */
    ds = cfg->ds_init;
    stage = 0;
    n_recov = 0;
    while (stage < cfg->max_stage && n_recov < cfg->max_recov &&
           ds > cfg->ds_tol) {
        double s_try = s * (1.0 + ds);
        double ov, ov_soft;
        int converged = 0;
        int allow_prune = (stall_run >= cfg->prune_stall_gate);

        ov = rd_md_quench(&grid, n, unit, s, s_try, cfg->iter_per_stage,
                          seps, cfg->rho, cfg->thickness,
                          cfg->cx, cfg->cy, cfg->Rd, Rmin, Rmax,
                          &iters_total);
        ov_soft = RD_MD_OV_SOFT * (s_try * unit_min);
        if (ov <= ov_soft) converged = 1;

        if (converged) {
            s = s_try;
            rd_zero_v(n);
            rd_heal(&grid, &n, cand, unit, Zbuf, cfg, s, seps, relax, cap,
                    allow_prune, &n_ins_total, &n_rem_total, &unit_min,
                    &iters_total, &r_void_max);
            rd_zero_v(n);
            sn = n;
            for (i = 0; i < n; ++i) { sx[i] = sphere_x[i]; sy[i] = sphere_y[i]; }
            memcpy(sunit, unit, sizeof(double) * (size_t)n);
            shake_at_level = 0;
            drift_used = 0;
            stall_run = 0;
            stage++;
            rep->stages_used = stage;
            if (jaud && rd_jam_audit_want_stage(stage))
                rd_jam_audit_probe(jaud, "jam_stage", stage, s, n, cfg);
        } else {
            stall_run++;
            n_recov++;
            rep->recov_used = n_recov;
            n = sn;
            sphere_num = n;
            memcpy(unit, sunit, sizeof(double) * (size_t)n);
            unit_min = rd_min_unit(unit, n);
            for (i = 0; i < n; ++i) {
                sphere_x[i] = sx[i];
                sphere_y[i] = sy[i];
                sphere_radius[i] = s * unit[i];
            }
            rd_zero_v(n);
            if (!drift_used && cfg->drift_frac > 0.0) {
                if (rd_drift(&grid, n, cand, s * Rmin, s * Rmax,
                             cfg->drift_frac, cfg->cx, cfg->cy, cfg->Rd) > 0)
                    n_drift++;
                drift_used = 1;
            } else if (shake_at_level < cfg->shake_per_level) {
                double kn, omega, dtm, damp;
                rd_md_scales(s, Rmin, cfg->rho, cfg->thickness,
                             &kn, &omega, &dtm, &damp);
                rd_kick(n, cfg->shake_frac * s * Rmin * omega);
                n_shake++;
                shake_at_level++;
            } else {
                ds *= 0.5;
                shake_at_level = 0;
                drift_used = 0;
            }
            ov = rd_md_quench(&grid, n, unit, s, s, cfg->iter_per_stage,
                              seps, cfg->rho, cfg->thickness,
                              cfg->cx, cfg->cy, cfg->Rd, Rmin, Rmax,
                              &iters_total);
            ov_soft = RD_MD_OV_SOFT * (s * unit_min);
            settled = (ov <= ov_soft);
            if (settled) {
                rd_zero_v(n);
                sn = n;
                for (i = 0; i < n; ++i) {
                    sx[i] = sphere_x[i];
                    sy[i] = sphere_y[i];
                }
                memcpy(sunit, unit, sizeof(double) * (size_t)n);
            }
        }
    }

    /* Final heal at the accepted scale; pruning always runs here. */
    rd_heal(&grid, &n, cand, unit, Zbuf, cfg, s, seps, relax, cap, 1,
            &n_ins_total, &n_rem_total, &unit_min, &iters_total, &r_void_max);
    if (jaud)
        rd_jam_audit_probe(jaud, "pre_harden", stage, s, n, cfg);
    /* Project the soft jam onto a hard-sphere contact network. */
    if (rd_harden(&grid, n, &s, unit, seps, relax, cfg->cx, cfg->cy, cfg->Rd,
                  40, 200, &iters_total) != 0) {
        fprintf(stderr, "[L1] hard-sphere projection failed at s=%.6f\n", s);
        if (jaud) fclose(jaud);
        free(unit); free(sunit); free(sx); free(sy);
        free(grid.next); free(grid.ddx); free(grid.ddy); free(grid.head);
        free(cand); free(Zbuf);
        return -1;
    }
    rd_zero_v(n);
    if (jaud)
        rd_jam_audit_probe(jaud, "post_harden", stage, s, n, cfg);
    /* Measure the residual largest void at exit (no insertion). */
    {
        int n_void_ge = 0;
        int cav = (cfg->cavity_aware != 0) ? 1 : 0;
        int lit = cfg->cavity_local_iters;
        rd_void_fill(&grid, &n, cand, unit, unit, s, s * Rmin, s * Rmax, seps,
                     cfg->cx, cfg->cy, cfg->Rd, cfg->void_step_div, 0, cap,
                     cav, lit, relax, &r_void_max, &n_void_ge, cfg);
        rep->n_void_ge_Rmin_final = n_void_ge;
    }
    if (jaud)
        rd_jam_audit_probe(jaud, "exit_void_measure", stage, s, n, cfg);

    /* Mass from final radii (quasi-2D disc of given thickness). */
    sumR2 = 0.0;
    rep->R_min_actual = 1.0e300;
    rep->R_max_actual = -1.0e300;
    rep->R_mean = 0.0;
    for (i = 0; i < n; ++i) {
        double R = sphere_radius[i];
        sphere_mass[i] = cfg->rho * M_PI * R * R * cfg->thickness;
        sumR2 += R * R;
        rep->R_mean += R;
        if (R < rep->R_min_actual) rep->R_min_actual = R;
        if (R > rep->R_max_actual) rep->R_max_actual = R;
    }
    rep->R_mean /= (double)n;

    sphere_num = n;
    rep->n_spheres = n;
    rep->iters_used = iters_total;
    rep->n_inserted = n_ins_total;
    rep->n_rattler_gen = n_rem_total;
    rep->n_shake = n_shake;
    rep->n_drift = n_drift;
    rep->r_void_max_final = r_void_max;
    rep->converged = 1;
    rep->s_final = s;
    rep->phi_jammed = sumR2 / (cfg->Rd * cfg->Rd);
    rep->phi_achieved = rep->phi_jammed;
    rep->min_gap_rel = rd_min_gap_rel(n);

    printf("[L1] ohern md: N=%d (init %d + fill %d - prune %d) s=%.6f "
           "phi=%.4f R=[%.6g,%.6g] mean=%.6g min_gap_rel=%.3e "
           "r_void_max=%.6g n_void_ge_Rmin=%d iters=%d stages=%d "
           "recov=%d drifts=%d shakes=%d cav=%d\n",
           n, N0, rep->n_inserted, rep->n_rattler_gen,
           rep->s_final, rep->phi_jammed,
           rep->R_min_actual, rep->R_max_actual, rep->R_mean,
           rep->min_gap_rel, rep->r_void_max_final,
           rep->n_void_ge_Rmin_final,
           iters_total, rep->stages_used, rep->recov_used, n_drift, n_shake,
           (cfg->cavity_aware != 0) ? 1 : 0);

    if (jaud) {
        printf("[L1] jam_audit wrote %s\n", cfg->jam_audit_path);
        fclose(jaud);
    }

    free(unit); free(sunit); free(sx); free(sy);
    free(grid.next); free(grid.ddx); free(grid.ddy); free(grid.head);
    free(cand); free(Zbuf);
    return (sphere_num > 0) ? 0 : -1;
}
