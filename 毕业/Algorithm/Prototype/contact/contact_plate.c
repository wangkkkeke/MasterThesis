#include <math.h>

#include "proto_api.h"
#include "contact_plate.h"
#include "puredem_patch.h"

void plate_contact_reset(PlateContact *p)
{
    int k;
    p->cur_offset = 0.0;
    p->reaction_fem = 0.0;
    p->reaction_dem = 0.0;
    p->contacts_fem = 0;
    p->contacts_dem = 0;
    p->max_pen_fem = 0.0;
    p->max_pen_dem = 0.0;
    p->reaction_dem_xf = 0.0;
    p->dem_uncovered_load = 0.0;
    p->dem_map_n = 0;
    p->dem_map_bin_n = 0;
    for (k = 0; k < 16; ++k) {
        p->dem_map_bin_valid[k] = 0;
        p->dem_map_bin_x[k] = 0.0;
        p->dem_map_bin_fn_raw[k] = 0.0;
        p->dem_map_bin_fn_eff[k] = 0.0;
        p->dem_map_bin_xf_raw[k] = 0.0;
        p->dem_map_bin_xf_eff[k] = 0.0;
    }
}

void plate_contact_set_ramp(PlateContact *p, double u_max, double t_ramp)
{
    plate_motion_init_ramp(&p->motion, u_max, t_ramp);
    p->disp_max = u_max;
    p->t_ramp = t_ramp;
}

void plate_contact_set_parab_vel(PlateContact *p, double v_max, double t_ramp)
{
    plate_motion_init_parab_vel(&p->motion, v_max, t_ramp);
    p->disp_max = 0.0;
    p->t_ramp = t_ramp;
}

void plate_contact_set_arc(PlateContact *p, double R, double alpha_rad)
{
    p->geom = PLATE_GEOM_ARC;
    p->arc_R = R;
    p->arc_alpha = alpha_rad;
}

void plate_contact_set_convex_arc(PlateContact *p, double R, double alpha_rad)
{
    p->geom = PLATE_GEOM_CONVEX;
    p->arc_R = R;
    p->arc_alpha = alpha_rad;
}

static int plate_arc_in_sector(const PlateContact *p, double x, double y,
                               double Cy)
{
    double dy = y - Cy;
    double ang;
    if (p->normal_sign < 0) {
        if (dy <= 0.0) return 0;
        ang = atan2(fabs(x), dy);
    } else {
        if (dy >= 0.0) return 0;
        ang = atan2(fabs(x), -dy);
    }
    return (ang <= p->arc_alpha + 1.0e-15) ? 1 : 0;
}

/* Convex tip: contact on the specimen-facing hemisphere (opposite of concave). */
static int plate_convex_in_sector(const PlateContact *p, double x, double y,
                                  double Cy)
{
    double dy = y - Cy;
    double ang;
    if (p->normal_sign < 0) {
        /* Top cutter: lower hemisphere, y <= Cy */
        if (dy > 0.0) return 0;
        ang = atan2(fabs(x), -dy);
    } else {
        /* Bottom cutter: upper hemisphere, y >= Cy */
        if (dy < 0.0) return 0;
        ang = atan2(fabs(x), dy);
    }
    return (ang <= p->arc_alpha + 1.0e-15) ? 1 : 0;
}

void plate_contact_advance(PlateContact *p, double t)
{
    /* Prefer motion law. If driver only set legacy disp_max/t_ramp, sync once. */
    if (p->motion.mode == PLATE_MOTION_RAMP &&
        p->motion.u_max == 0.0 && p->motion.t_ramp == 0.0 &&
        (p->disp_max != 0.0 || p->t_ramp != 0.0)) {
        plate_motion_init_ramp(&p->motion, p->disp_max, p->t_ramp);
    }
    p->cur_offset = plate_motion_u(&p->motion, t);
}

double plate_contact_face_y(const PlateContact *p)
{
    return p->face_y0 + p->cur_offset;
}

double plate_contact_reaction_total(const PlateContact *p)
{
    return p->reaction_fem + p->reaction_dem;
}

double plate_contact_load_avg(const PlateContact *a, const PlateContact *b)
{
    double ra = fabs(plate_contact_reaction_total(a));
    double rb = fabs(plate_contact_reaction_total(b));
    return 0.5 * (ra + rb);
}

static void record_pair(PlateContactPairs *pairs, const PlateContact *p,
                        double x, double y, double z, int kind)
{
    if (!pairs || pairs->n >= PLATE_PAIR_CAP) return;
    pairs->x[pairs->n] = x;
    pairs->y[pairs->n] = y;
    pairs->z[pairs->n] = z;
    pairs->kind[pairs->n] = kind;
    pairs->plate[pairs->n] = p->body_id;
    pairs->n++;
}

void plate_contact_apply_to_fem(PlateContact *p, PlateContactPairs *pairs)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;
    double face_y, Cy, Rwall;

    if (p->geom == PLATE_GEOM_ARC) {
        Cy = plate_contact_arc_cy(p);
        Rwall = (p->arc_R > 0.0) ? p->arc_R : 1.0;
        for (i = 0; i < node_num; ++i) {
            double x = node_x[i], y = node_y[i], z = node_z[i];
            double d, pen, fn, ux, uy;
            if (x < p->x_lo || x > p->x_hi) continue;
            if (!plate_arc_in_sector(p, x, y, Cy)) continue;
            d = sqrt(x * x + (y - Cy) * (y - Cy));
            if (d < 1.0e-18) continue;
            pen = d - Rwall;
            if (pen <= -p->gap_tol) continue;
            fn = p->kn * (pen + p->gap_tol);
            ux = x / d;
            uy = (y - Cy) / d;
            node_fx[i] -= fn * ux;
            node_fy[i] -= fn * uy;
            reaction += fn;
            contacts++;
            if (pen > max_pen) max_pen = pen;
            record_pair(pairs, p, x, y, z, 0);
        }
        p->reaction_fem = reaction;
        p->contacts_fem = contacts;
        p->max_pen_fem = max_pen;
        return;
    }

    if (p->geom == PLATE_GEOM_CONVEX) {
        Cy = plate_contact_arc_cy(p);
        Rwall = (p->arc_R > 0.0) ? p->arc_R : 1.0;
        for (i = 0; i < node_num; ++i) {
            double x = node_x[i], y = node_y[i], z = node_z[i];
            double d, pen, fn, ux, uy;
            if (x < p->x_lo || x > p->x_hi) continue;
            if (!plate_convex_in_sector(p, x, y, Cy)) continue;
            d = sqrt(x * x + (y - Cy) * (y - Cy));
            if (d < 1.0e-18) continue;
            pen = Rwall - d;
            if (pen <= -p->gap_tol) continue;
            fn = p->kn * (pen + p->gap_tol);
            ux = x / d;
            uy = (y - Cy) / d;
            /* Push specimen away from cutter center (into the rock). */
            node_fx[i] += fn * ux;
            node_fy[i] += fn * uy;
            reaction += fn;
            contacts++;
            if (pen > max_pen) max_pen = pen;
            record_pair(pairs, p, x, y, z, 0);
        }
        p->reaction_fem = reaction;
        p->contacts_fem = contacts;
        p->max_pen_fem = max_pen;
        return;
    }

    face_y = plate_contact_face_y(p);
    for (i = 0; i < node_num; ++i) {
        double x = node_x[i], y = node_y[i], z = node_z[i];
        double pen, F;

        if (x < p->x_lo || x > p->x_hi) continue;

        if (p->normal_sign < 0) {
            pen = y - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - y;
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }

        node_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
        record_pair(pairs, p, x, y, z, 0);
    }

    p->reaction_fem = reaction;
    p->contacts_fem = contacts;
    p->max_pen_fem = max_pen;
}

#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
#define L3XBH_HULL_EPS 1.0e-4
#define L3XBH_NQ 101
#define L3XBH_BIN_CAP 16
#define L3XBC_MAP_K 3
#define L3XBC_DEM_MAP_CAP 64

static void plate_l3xbh_apply_dem(PlateContact *p, PlateContactPairs *pairs)
{
    int i, b, q, nbin;
    int best[L3XBH_BIN_CAP];
    double best_gap[L3XBH_BIN_CAP], Fn[L3XBH_BIN_CAP], Fn_raw[L3XBH_BIN_CAP];
    double Cy, Rwall, sp, span, width, alpha, a_band, xhalf, p0, dth;
    double reaction = 0.0, xf = 0.0, max_pen = 0.0;
    int contacts = 0;

    p->reaction_dem_xf = 0.0;
    p->dem_uncovered_load = 0.0;
    p->dem_map_n = 0;
    Cy = plate_contact_arc_cy(p);
    Rwall = (p->arc_R > 0.0) ? p->arc_R : 1.0;
    span = p->x_hi - p->x_lo;
    if (span <= 0.0) {
        p->reaction_dem = 0.0;
        p->contacts_dem = 0;
        p->max_pen_dem = 0.0;
        return;
    }
    sp = (proto_pack_spacing > 0.0) ? proto_pack_spacing : 0.004;
    nbin = (int)((span + sp - 1.0e-15) / sp);
    if (nbin < 1) nbin = 1;
    if (nbin > L3XBH_BIN_CAP) nbin = L3XBH_BIN_CAP;
    width = span / (double)nbin;
    alpha = p->arc_alpha;
    xhalf = (-p->x_lo > p->x_hi) ? -p->x_lo : p->x_hi;
    if (Rwall > xhalf && xhalf > 0.0) {
        a_band = asin(xhalf / Rwall);
        if (a_band < alpha) alpha = a_band;
    }
    for (b = 0; b < nbin; ++b) {
        best[b] = -1;
        best_gap[b] = 1.0e300;
        Fn[b] = 0.0;
        Fn_raw[b] = 0.0;
    }
    for (i = 0; i < sphere_num; ++i) {
        double x, y, R, gapc;
        int ib;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
        if (!puredem_in_dem(x, y)) continue;
#endif
        if (x < p->x_lo || x > p->x_hi) continue;
        if (!plate_arc_in_sector(p, x, y, Cy)) continue;
        gapc = Rwall - (sqrt(x * x + y * y) + R);
        if (gapc >= L3XBH_HULL_EPS) continue;
        ib = (int)floor((x - p->x_lo) / width);
        if (ib < 0) ib = 0;
        if (ib >= nbin) ib = nbin - 1;
        if (gapc < best_gap[ib]) {
            best_gap[ib] = gapc;
            best[ib] = i;
        }
    }
    if (alpha > 1.0e-15 && Rwall > 1.0e-18) {
        p0 = p->kn * fabs(p->cur_offset) / Rwall;
        dth = 2.0 * alpha / (double)(L3XBH_NQ - 1);
        for (q = 0; q < L3XBH_NQ; ++q) {
            double th, sh, xq;
            int ib;
            th = -alpha + (double)q * dth;
            sh = 1.0 - (th / alpha) * (th / alpha);
            sh = (sh > 0.0) ? sqrt(sh) : 0.0;
            xq = Rwall * sin(th);
            if (xq < p->x_lo || xq > p->x_hi) continue;
            ib = (int)floor((xq - p->x_lo) / width);
            if (ib < 0) ib = 0;
            if (ib >= nbin) ib = nbin - 1;
            Fn_raw[ib] += p0 * sh * Rwall * dth;
#ifndef BR2_BPM_L3XBC_MAP_M1
            if (best[ib] >= 0) Fn[ib] += p0 * sh * Rwall * dth;
#endif
        }
    }
#if defined(BR2_BPM_L3XBC) && defined(BR2_BPM_L3XBC_MAP_M1)
    /* M1+M2: local multi-sphere weighted transfer (no remote hard remap).
     * theta_max = 2*atan(Rmean/Rwall), g_max = 2*Rmean. */
    {
        double Rmean = 0.0, theta_max, g_max, th_char, g_char;
        int nR = 0, map_ids[L3XBC_DEM_MAP_CAP];
        double map_fn[L3XBC_DEM_MAP_CAP];
        int map_n = 0;
        double uncovered = 0.0;

        for (i = 0; i < sphere_num; ++i) {
            double x, y, R;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            x = sphere_x[i];
            y = sphere_y[i];
            R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
            if (!puredem_in_dem(x, y)) continue;
#endif
            if (x < p->x_lo || x > p->x_hi) continue;
            if (!plate_arc_in_sector(p, x, y, Cy)) continue;
            Rmean += R;
            nR++;
        }
        if (nR > 0) Rmean /= (double)nR;
        else Rmean = 0.002;
        if (Rmean < 1.0e-12) Rmean = 0.002;
        theta_max = 2.0 * atan2(Rmean, Rwall);
        g_max = 2.0 * Rmean;
        th_char = 0.5 * theta_max;
        g_char = 0.5 * Rmean;
        if (th_char < 1.0e-12) th_char = 1.0e-12;
        if (g_char < 1.0e-12) g_char = 1.0e-12;

        for (b = 0; b < nbin; ++b) {
            double xc, th_b, raw;
            int cand_id[L3XBC_MAP_K];
            double cand_w[L3XBC_MAP_K];
            int nc = 0, k, slot;
            double wsum = 0.0;
            xc = p->x_lo + ((double)b + 0.5) * width;
            if (xc > Rwall) xc = Rwall;
            if (xc < -Rwall) xc = -Rwall;
            th_b = asin(xc / Rwall);
            raw = Fn_raw[b];
            Fn[b] = 0.0;
            if (raw <= 1.0e-18) continue;

            for (i = 0; i < sphere_num; ++i) {
                double x, y, R, gapc, dy, th_i, dth, w;
                int worst;
                if (sphere_motion_mode[i] != MOTION_FREE) continue;
                x = sphere_x[i];
                y = sphere_y[i];
                R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
                if (!puredem_in_dem(x, y)) continue;
#endif
                if (x < p->x_lo || x > p->x_hi) continue;
                if (!plate_arc_in_sector(p, x, y, Cy)) continue;
                gapc = Rwall - (sqrt(x * x + y * y) + R);
                if (gapc > g_max) continue;
                dy = y - Cy;
                if (p->normal_sign < 0) {
                    if (dy <= 0.0) continue;
                    th_i = atan2(x, dy);
                } else {
                    if (dy >= 0.0) continue;
                    th_i = atan2(x, -dy);
                }
                dth = fabs(th_i - th_b);
                if (dth > theta_max) continue;
                w = exp(-dth / th_char) * exp(-(gapc > 0.0 ? gapc : 0.0) / g_char);
                if (w <= 1.0e-18) continue;
                if (nc < L3XBC_MAP_K) {
                    cand_id[nc] = i;
                    cand_w[nc] = w;
                    nc++;
                } else {
                    worst = 0;
                    for (k = 1; k < L3XBC_MAP_K; ++k)
                        if (cand_w[k] < cand_w[worst]) worst = k;
                    if (w > cand_w[worst]) {
                        cand_id[worst] = i;
                        cand_w[worst] = w;
                    }
                }
            }
            for (k = 0; k < nc; ++k) wsum += cand_w[k];
            if (nc < 1 || wsum <= 1.0e-18) {
                uncovered += raw;
                continue;
            }
            for (k = 0; k < nc; ++k) {
                double fpart = raw * (cand_w[k] / wsum);
                int id = cand_id[k];
                double x, y, z, R, d, pen, ux, uy;
                Fn[b] += fpart;
                x = sphere_x[id];
                y = sphere_y[id];
                z = sphere_z[id];
                R = sphere_radius[id];
                d = sqrt(x * x + (y - Cy) * (y - Cy));
                if (d < 1.0e-18) continue;
                ux = x / d;
                uy = (y - Cy) / d;
                sphere_fx[id] -= fpart * ux;
                sphere_fy[id] -= fpart * uy;
                reaction += fpart;
                xf += x * fpart;
                pen = (d + R) - Rwall;
                if (pen > max_pen) max_pen = pen;
                record_pair(pairs, p, x, y, z, 1);
                slot = -1;
                for (i = 0; i < map_n; ++i) {
                    if (map_ids[i] == id) {
                        slot = i;
                        break;
                    }
                }
                if (slot < 0 && map_n < L3XBC_DEM_MAP_CAP) {
                    slot = map_n++;
                    map_ids[slot] = id;
                    map_fn[slot] = 0.0;
                }
                if (slot >= 0) map_fn[slot] += fpart;
            }
        }
        contacts = map_n;
        p->dem_map_n = (map_n < 64) ? map_n : 64;
        for (i = 0; i < p->dem_map_n; ++i) {
            p->dem_map_id[i] = map_ids[i];
            p->dem_map_fn[i] = map_fn[i];
        }
        p->dem_uncovered_load = uncovered;
        p->dem_map_bin_n = nbin;
        for (b = 0; b < nbin; ++b) {
            double xc = p->x_lo + ((double)b + 0.5) * width;
            p->dem_map_bin_x[b] = xc;
            p->dem_map_bin_fn_raw[b] = Fn_raw[b];
            p->dem_map_bin_fn_eff[b] = Fn[b];
            p->dem_map_bin_xf_raw[b] = xc * Fn_raw[b];
            p->dem_map_bin_xf_eff[b] = xc * Fn[b];
            p->dem_map_bin_valid[b] = (Fn[b] > 1.0e-18) ? 1 : 0;
        }
        for (b = nbin; b < L3XBH_BIN_CAP; ++b) {
            p->dem_map_bin_valid[b] = 0;
            p->dem_map_bin_x[b] = 0.0;
            p->dem_map_bin_fn_raw[b] = 0.0;
            p->dem_map_bin_fn_eff[b] = 0.0;
            p->dem_map_bin_xf_raw[b] = 0.0;
            p->dem_map_bin_xf_eff[b] = 0.0;
        }
        p->reaction_dem = reaction;
        p->contacts_dem = contacts;
        p->max_pen_dem = max_pen;
        p->reaction_dem_xf = xf;
        return;
    }
#elif defined(BR2_BPM_L3XBC)
    /* M0: Missing-bin compensation to adjacent occupied bins. */
    for (b = 0; b < nbin; ++b) {
        int left = b - 1, right = b + 1;
        double miss = Fn_raw[b];
        if (best[b] >= 0 || miss <= 1.0e-18) continue;
        if (left >= 0 && right < nbin && best[left] >= 0 && best[right] >= 0) {
            double wl = (Fn_raw[left] > 1.0e-18) ? Fn_raw[left] : 1.0;
            double wr = (Fn_raw[right] > 1.0e-18) ? Fn_raw[right] : 1.0;
            double wsum = wl + wr;
            Fn[left] += miss * (wl / wsum);
            Fn[right] += miss * (wr / wsum);
        } else if (left >= 0 && best[left] >= 0) {
            Fn[left] += miss;
        } else if (right < nbin && best[right] >= 0) {
            Fn[right] += miss;
        }
    }
#endif
#ifndef BR2_BPM_L3XBC_MAP_M1
    p->dem_map_bin_n = nbin;
    for (b = 0; b < nbin; ++b) {
        double xc = p->x_lo + ((double)b + 0.5) * width;
        p->dem_map_bin_x[b] = xc;
        p->dem_map_bin_fn_raw[b] = Fn_raw[b];
        p->dem_map_bin_fn_eff[b] = Fn[b];
        p->dem_map_bin_xf_raw[b] = xc * Fn_raw[b];
        p->dem_map_bin_xf_eff[b] = xc * Fn[b];
        p->dem_map_bin_valid[b] = (best[b] >= 0 && Fn[b] > 1.0e-18) ? 1 : 0;
    }
    for (b = nbin; b < L3XBH_BIN_CAP; ++b) {
        p->dem_map_bin_valid[b] = 0;
        p->dem_map_bin_x[b] = 0.0;
        p->dem_map_bin_fn_raw[b] = 0.0;
        p->dem_map_bin_fn_eff[b] = 0.0;
        p->dem_map_bin_xf_raw[b] = 0.0;
        p->dem_map_bin_xf_eff[b] = 0.0;
    }
    for (b = 0; b < nbin; ++b) {
        double x, y, z, R, d, pen, ux, uy, fn;
        int id = best[b];
        if (id < 0) continue;
        fn = Fn[b];
        if (fn <= 1.0e-18) continue;
        x = sphere_x[id];
        y = sphere_y[id];
        z = sphere_z[id];
        R = sphere_radius[id];
        d = sqrt(x * x + (y - Cy) * (y - Cy));
        if (d < 1.0e-18) continue;
        ux = x / d;
        uy = (y - Cy) / d;
        sphere_fx[id] -= fn * ux;
        sphere_fy[id] -= fn * uy;
        reaction += fn;
        xf += x * fn;
        contacts++;
        pen = (d + R) - Rwall;
        if (pen > max_pen) max_pen = pen;
        record_pair(pairs, p, x, y, z, 1);
        if (p->dem_map_n < 64) {
            p->dem_map_id[p->dem_map_n] = id;
            p->dem_map_fn[p->dem_map_n] = fn;
            p->dem_map_n++;
        }
    }
    p->reaction_dem = reaction;
    p->contacts_dem = contacts;
    p->max_pen_dem = max_pen;
    p->reaction_dem_xf = xf;
#endif
}
#endif

void plate_contact_apply_to_dem(PlateContact *p, PlateContactPairs *pairs)
{
    int i;
    double reaction = 0.0;
    int contacts = 0;
    double max_pen = 0.0;
    double face_y, Cy, Rwall;

    p->reaction_dem_xf = 0.0;
    p->dem_map_n = 0;
    p->dem_map_bin_n = 0;
    if (p->geom == PLATE_GEOM_ARC) {
#if defined(BR2_BPM_L3XBH) || defined(BR2_BPM_L3XBC)
        plate_l3xbh_apply_dem(p, pairs);
        return;
#endif
        Cy = plate_contact_arc_cy(p);
        Rwall = (p->arc_R > 0.0) ? p->arc_R : 1.0;
        for (i = 0; i < sphere_num; ++i) {
            double x, y, z, R, d, pen, fn, ux, uy;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            x = sphere_x[i];
            y = sphere_y[i];
            z = sphere_z[i];
            R = sphere_radius[i];
            if (x < p->x_lo || x > p->x_hi) continue;
            if (!plate_arc_in_sector(p, x, y, Cy)) continue;
            d = sqrt(x * x + (y - Cy) * (y - Cy));
            if (d < 1.0e-18) continue;
            pen = (d + R) - Rwall;
            if (pen <= -p->gap_tol) continue;
            fn = p->kn * (pen + p->gap_tol);
            ux = x / d;
            uy = (y - Cy) / d;
            sphere_fx[i] -= fn * ux;
            sphere_fy[i] -= fn * uy;
            reaction += fn;
            contacts++;
            if (pen > max_pen) max_pen = pen;
            record_pair(pairs, p, x, y, z, 1);
        }
        p->reaction_dem = reaction;
        p->contacts_dem = contacts;
        p->max_pen_dem = max_pen;
        return;
    }

    if (p->geom == PLATE_GEOM_CONVEX) {
        Cy = plate_contact_arc_cy(p);
        Rwall = (p->arc_R > 0.0) ? p->arc_R : 1.0;
        for (i = 0; i < sphere_num; ++i) {
            double x, y, z, R, d, pen, fn, ux, uy;
            if (sphere_motion_mode[i] != MOTION_FREE) continue;
            x = sphere_x[i];
            y = sphere_y[i];
            z = sphere_z[i];
            R = sphere_radius[i];
            if (x < p->x_lo || x > p->x_hi) continue;
            if (!plate_convex_in_sector(p, x, y, Cy)) continue;
            d = sqrt(x * x + (y - Cy) * (y - Cy));
            if (d < 1.0e-18) continue;
            /* Sphere surface toward cutter center: d - R */
            pen = Rwall - (d - R);
            if (pen <= -p->gap_tol) continue;
            fn = p->kn * (pen + p->gap_tol);
            ux = x / d;
            uy = (y - Cy) / d;
            sphere_fx[i] += fn * ux;
            sphere_fy[i] += fn * uy;
            reaction += fn;
            contacts++;
            if (pen > max_pen) max_pen = pen;
            record_pair(pairs, p, x, y, z, 1);
        }
        p->reaction_dem = reaction;
        p->contacts_dem = contacts;
        p->max_pen_dem = max_pen;
        return;
    }

    face_y = plate_contact_face_y(p);
    for (i = 0; i < sphere_num; ++i) {
        double x, y, z, R, pen, F;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        z = sphere_z[i];
        R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
        if (!puredem_in_dem(x, y)) continue;
#endif
        if (x < p->x_lo || x > p->x_hi) continue;

        if (p->normal_sign < 0) {
            pen = (y + R) - face_y;
            if (pen <= -p->gap_tol) continue;
            F = -p->kn * (pen + p->gap_tol);
        } else {
            pen = face_y - (y - R);
            if (pen <= -p->gap_tol) continue;
            F = p->kn * (pen + p->gap_tol);
        }

        sphere_fy[i] += F;
        reaction += fabs(F);
        contacts++;
        if (pen > max_pen) max_pen = pen;
        record_pair(pairs, p, x, y, z, 1);
    }

    p->reaction_dem = reaction;
    p->contacts_dem = contacts;
    p->max_pen_dem = max_pen;
}
/* Flat-plate FREE contact test (same geometry as apply_to_dem flat path). */
static int plate_flat_dem_hit(const PlateContact *p, int i)
{
    double x, y, R, face_y, pen;
    if (!p || i < 0 || i >= sphere_num) return 0;
    if (sphere_motion_mode[i] != MOTION_FREE) return 0;
    if (p->geom != PLATE_GEOM_FLAT) return 0;
    x = sphere_x[i];
    y = sphere_y[i];
    R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
    if (!puredem_in_dem(x, y)) return 0;
#endif
    if (x < p->x_lo || x > p->x_hi) return 0;
    face_y = plate_contact_face_y(p);
    if (p->normal_sign < 0) {
        pen = (y + R) - face_y;
        if (pen <= -p->gap_tol) return 0;
    } else {
        pen = face_y - (y - R);
        if (pen <= -p->gap_tol) return 0;
    }
    return 1;
}

int plate_contact_count_dem(const PlateContact *p)
{
    int i, n = 0;
    if (!p) return 0;
    for (i = 0; i < sphere_num; ++i)
        if (plate_flat_dem_hit(p, i)) n++;
    return n;
}

int plate_contact_count_unique_dem(const PlateContact *a, const PlateContact *b)
{
    int i, n = 0;
    for (i = 0; i < sphere_num; ++i) {
        int hit = 0;
        if (a && plate_flat_dem_hit(a, i)) hit = 1;
        if (!hit && b && plate_flat_dem_hit(b, i)) hit = 1;
        if (hit) n++;
    }
    return n;
}

/* Accumulate flat-plate FREE contact overlap/force stats for one plate. */
static void plate_flat_dem_accum(const PlateContact *p, PlateDemContactStats *out)
{
    int i;
    if (!p || !out || p->geom != PLATE_GEOM_FLAT) return;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, R, face_y, pen, fn;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
        if (!puredem_in_dem(x, y)) continue;
#endif
        if (x < p->x_lo || x > p->x_hi) continue;
        face_y = plate_contact_face_y(p);
        if (p->normal_sign < 0)
            pen = (y + R) - face_y;
        else
            pen = face_y - (y - R);
        if (pen <= -p->gap_tol) continue;
        fn = p->kn * (pen + p->gap_tol);
        if (fn < 0.0) fn = -fn;
        out->contact_count++;
        out->sum_overlap += pen;
        if (pen > out->max_overlap) out->max_overlap = pen;
        out->sum_force += fn;
        if (fn > out->max_force) out->max_force = fn;
    }
}

void plate_contact_dem_stats_pair(const PlateContact *a, const PlateContact *b,
                                  PlateDemContactStats *out)
{
    if (!out) return;
    out->contact_count = 0;
    out->sum_overlap = 0.0;
    out->max_overlap = 0.0;
    out->sum_force = 0.0;
    out->max_force = 0.0;
    if (a) plate_flat_dem_accum(a, out);
    if (b) plate_flat_dem_accum(b, out);
}

double plate_contact_dem_reaction_band(const PlateContact *p, double cx,
                                       double x_half)
{
    int i;
    double reaction = 0.0;
    if (!p || p->geom != PLATE_GEOM_FLAT || x_half < 0.0) return 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double x, y, R, face_y, pen, fn;
        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        x = sphere_x[i];
        y = sphere_y[i];
        R = sphere_radius[i];
#ifdef BR2_PUREDEM_ELLIPSE_PATCH
        if (!puredem_in_dem(x, y)) continue;
#endif
        if (x < p->x_lo || x > p->x_hi) continue;
        if (fabs(x - cx) > x_half) continue;
        face_y = plate_contact_face_y(p);
        if (p->normal_sign < 0)
            pen = (y + R) - face_y;
        else
            pen = face_y - (y - R);
        if (pen <= -p->gap_tol) continue;
        fn = p->kn * (pen + p->gap_tol);
        if (fn < 0.0) fn = -fn;
        reaction += fn;
    }
    return reaction;
}

double plate_p_dem_band(const PlateContact *a, const PlateContact *b, double cx,
                        double x_half)
{
    double rt = a ? plate_contact_dem_reaction_band(a, cx, x_half) : 0.0;
    double rb = b ? plate_contact_dem_reaction_band(b, cx, x_half) : 0.0;
    return 0.5 * (rt + rb);
}
