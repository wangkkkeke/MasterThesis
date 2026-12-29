#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_clip.h"

int sphere_generate_in_box(const PackingBox *box, double R, double mass,
                           double spacing, int scheme)
{
    double sp, x, y, z;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    int count;

    if (!box || R <= 0.0 || mass <= 0.0) return -1;
    if (scheme != PACK_SCHEME_SC) {
        fprintf(stderr, "[Pack] scheme %d not implemented (SC only)\n", scheme);
        return -1;
    }

    sp = (spacing > 0.0) ? spacing : (2.0 * R);
    if (sp + 1.0e-18 < 2.0 * R) {
        fprintf(stderr, "[Pack] spacing %.6g < 2R=%.6g — would create overlap\n",
                sp, 2.0 * R);
        return -1;
    }

    xmin = box->xmin + R;
    xmax = box->xmax - R;
    ymin = box->ymin + R;
    ymax = box->ymax - R;
    zmin = box->zmin + R;
    zmax = box->zmax - R;

    /* Quasi-2D: thin slab → single z mid-plane */
    if ((zmax - zmin) < 0.5 * sp) {
        zmin = zmax = 0.5 * (box->zmin + box->zmax);
    }

    if (xmax < xmin - 1.0e-18 || ymax < ymin - 1.0e-18) {
        fprintf(stderr, "[Pack] packing box too small for R\n");
        return -1;
    }

    count = 0;
    for (x = xmin; x <= xmax + 1.0e-12; x += sp) {
        for (y = ymin; y <= ymax + 1.0e-12; y += sp) {
            if ((zmax - zmin) < 1.0e-18) {
                if (count >= proto_cap_sphere) {
                    sphere_num = count;
                    return -1;
                }
                z = zmin;
                sphere_x[count] = x;
                sphere_y[count] = y;
                sphere_z[count] = z;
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
            } else {
                for (z = zmin; z <= zmax + 1.0e-12; z += sp) {
                    if (count >= proto_cap_sphere) {
                        sphere_num = count;
                        return -1;
                    }
                    sphere_x[count] = x;
                    sphere_y[count] = y;
                    sphere_z[count] = z;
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
    }

    sphere_num = count;
    printf("[Pack] SC generate_in_box: n=%d R=%.6g sp=%.6g\n",
           sphere_num, R, sp);
    return (sphere_num > 0) ? 0 : -1;
}

static void pack_write_sphere(int i, double x, double y, double z,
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

int sphere_generate_disk_sc_ymid(double cx, double cy, double Rd,
                                 double R, double mass, double spacing)
{
    double sp, rmax, rmax2, x, y, z;
    int ix, iy, n_int, count;

    if (R <= 0.0 || mass <= 0.0 || Rd <= 0.0) return -1;
    sp = (spacing > 0.0) ? spacing : (2.0 * R);
    if (sp + 1.0e-18 < 2.0 * R) {
        fprintf(stderr, "[Pack] spacing %.6g < 2R=%.6g — would create overlap\n",
                sp, 2.0 * R);
        return -1;
    }
    rmax = Rd - R;
    if (rmax < 0.0) {
        fprintf(stderr, "[Pack] Rd < R, empty disk\n");
        return -1;
    }
    rmax2 = rmax * rmax;
    n_int = (int)floor(rmax / sp + 1.0e-12);
    z = 0.0;
    count = 0;
    for (ix = -n_int - 1; ix <= n_int + 1; ++ix) {
        x = cx + (double)ix * sp;
        for (iy = -n_int - 1; iy <= n_int; ++iy) {
            double dx, dy;
            y = cy + ((double)iy + 0.5) * sp;
            dx = x - cx;
            dy = y - cy;
            if (dx * dx + dy * dy > rmax2 + 1.0e-18)
                continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                return -1;
            }
            pack_write_sphere(count, x, y, z, R, mass);
            count++;
        }
    }
    sphere_num = count;
    printf("[Pack] SC disk y-mid: n=%d R=%.6g sp=%.6g rmax=%.6g\n",
           sphere_num, R, sp, rmax);
    return (sphere_num > 0) ? 0 : -1;
}

/* R9: DELETE only — never move/project/insert/resize */
int sphere_clip_to_geometry(const ProtoGeometryContext *g)
{
    int i, w;

    if (!g || !g->valid) return -1;

    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        int keep = 1;
        double x = sphere_x[i], y = sphere_y[i], z = sphere_z[i];
        double R = sphere_radius[i];

        if (g->shape == GEOM_SHAPE_DISK_2D) {
            double cx = g->center[0], cy = g->center[1];
            double dx = x - cx, dy = y - cy;
            double rmax = g->Rd - R;
            if (rmax < 0.0) {
                keep = 0;
            } else if (dx * dx + dy * dy > rmax * rmax + 1.0e-18) {
                keep = 0;
            }
            (void)z;
        } else {
            /* BOX: center must stay inset by R already; re-check pack AABB */
            if (x < g->pack_xmin + R - 1.0e-12 || x > g->pack_xmax - R + 1.0e-12 ||
                y < g->pack_ymin + R - 1.0e-12 || y > g->pack_ymax - R + 1.0e-12 ||
                z < g->pack_zmin + R - 1.0e-12 || z > g->pack_zmax - R + 1.0e-12)
                keep = 0;
        }

        if (!keep) continue;
        if (w != i) {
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
        }
        w++;
    }

    printf("[Clip] DELETE-only: n %d → %d (removed %d)\n",
           sphere_num, w, sphere_num - w);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

int sphere_clip_to_geometry_r_tol(const ProtoGeometryContext *g)
{
    int i, w;

    if (!g || !g->valid) return -1;

    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        int keep = 1;
        double x = sphere_x[i], y = sphere_y[i], z = sphere_z[i];
        double R = sphere_radius[i];
        double dist = 0.0;

        if (g->shape == GEOM_SHAPE_DISK_2D) {
            double dx = x - g->center[0], dy = y - g->center[1];
            double r = sqrt(dx * dx + dy * dy);
            dist = (r > g->Rd) ? (r - g->Rd) : 0.0;
            (void)z;
        } else {
            double dx = 0.0, dy = 0.0, dz = 0.0;
            if (x < g->pack_xmin) dx = g->pack_xmin - x;
            else if (x > g->pack_xmax) dx = x - g->pack_xmax;
            if (y < g->pack_ymin) dy = g->pack_ymin - y;
            else if (y > g->pack_ymax) dy = y - g->pack_ymax;
            if (z < g->pack_zmin) dz = g->pack_zmin - z;
            else if (z > g->pack_zmax) dz = z - g->pack_zmax;
            dist = sqrt(dx * dx + dy * dy + dz * dz);
        }

        if (dist > R + 1.0e-18)
            keep = 0;
        if (!keep) continue;
        if (w != i) {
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
        }
        w++;
    }

    printf("[Clip] R-tol DELETE-only: n %d → %d (removed %d)\n",
           sphere_num, w, sphere_num - w);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

/* Compact-copy shared by mask clip */
static void sphere_compact_keep(int i, int w)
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
}

int sphere_clip_to_mask(const GeometryMask *m, int keep_zone_bits)
{
    int i, w, z;

    if (!m || !m->valid) return -1;
    if (keep_zone_bits == 0) {
        fprintf(stderr, "[ClipMask] keep_zone_bits empty\n");
        return -1;
    }

    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        z = geometry_mask_classify(m, sphere_x[i], sphere_y[i], sphere_z[i]);
        if (z < 0 || z > 3) continue;
        if (((keep_zone_bits >> z) & 1) == 0) continue;
        sphere_compact_keep(i, w);
        w++;
    }

    printf("[ClipMask] DELETE-only zones keep_bits=0x%x: n %d → %d (removed %d)\n",
           keep_zone_bits, sphere_num, w, sphere_num - w);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

int sphere_clip_to_mask_r_tol(const GeometryMask *m, int keep_zone_bits)
{
    int i, w;

    if (!m || !m->valid) return -1;
    if (keep_zone_bits == 0) {
        fprintf(stderr, "[ClipMask] keep_zone_bits empty\n");
        return -1;
    }

    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        double x = sphere_x[i], y = sphere_y[i], z = sphere_z[i];
        double R = sphere_radius[i];
        double dist = 0.0, d;
        int zid;

        /* Fast path: center already in a keep zone. */
        zid = geometry_mask_classify(m, x, y, z);
        if (zid >= 0 && zid <= 3 && ((keep_zone_bits >> zid) & 1)) {
            sphere_compact_keep(i, w);
            w++;
            continue;
        }

        /* Distance to keep set ≈ max of constraint distances.
         * Keep zones DEM|INTERFACE => |band| <= half_width+iface_half,
         * intersected with disk/box domain. */
        {
            double abs_s = fabs(geometry_mask_band_coord(m, x, y));
            double keep_w = m->half_width + m->iface_half;
            d = (abs_s > keep_w) ? (abs_s - keep_w) : 0.0;
            if (d > dist) dist = d;
        }
        if (m->use_z_slab) {
            d = fabs(z - m->cz) - m->z_half;
            if (d < 0.0) d = 0.0;
            if (d > dist) dist = d;
        }
        if (m->use_box || m->kind == GEOM_MASK_BOX_STRIP) {
            double dx = 0.0, dy = 0.0, dz = 0.0;
            if (x < m->xmin) dx = m->xmin - x;
            else if (x > m->xmax) dx = x - m->xmax;
            if (y < m->ymin) dy = m->ymin - y;
            else if (y > m->ymax) dy = y - m->ymax;
            if (z < m->zmin) dz = m->zmin - z;
            else if (z > m->zmax) dz = z - m->zmax;
            d = sqrt(dx * dx + dy * dy + dz * dz);
            if (d > dist) dist = d;
        } else {
            double dx = x - m->cx, dy = y - m->cy;
            double r = sqrt(dx * dx + dy * dy);
            d = (r > m->Rd) ? (r - m->Rd) : 0.0;
            if (d > dist) dist = d;
        }

        if (dist > R + 1.0e-18)
            continue;
        sphere_compact_keep(i, w);
        w++;
    }

    printf("[ClipMask] R-tol DELETE-only keep_bits=0x%x: n %d → %d (removed %d)\n",
           keep_zone_bits, sphere_num, w, sphere_num - w);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

int sphere_pack_remove_rattlers(double tol_rel, int z_min_keep, int max_pass,
                                int *n_removed)
{
    int pass, i, j, w, n0, total = 0;
    int *Z = NULL;

    if (n_removed) *n_removed = 0;
    if (z_min_keep <= 0 || max_pass <= 0) return -1;
    if (tol_rel < 0.0) tol_rel = 0.0;
    if (sphere_num <= 0) return -1;

    Z = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!Z) return -1;

    n0 = sphere_num;
    for (pass = 0; pass < max_pass; ++pass) {
        int dropped;
        for (i = 0; i < sphere_num; ++i) Z[i] = 0;
        for (i = 0; i < sphere_num; ++i) {
            for (j = i + 1; j < sphere_num; ++j) {
                double dx = sphere_x[i] - sphere_x[j];
                double dy = sphere_y[i] - sphere_y[j];
                double dz = sphere_z[i] - sphere_z[j];
                double d = sqrt(dx * dx + dy * dy + dz * dz);
                double sumR = sphere_radius[i] + sphere_radius[j];
                if (d <= sumR * (1.0 + tol_rel)) {
                    Z[i]++;
                    Z[j]++;
                }
            }
        }
        w = 0;
        for (i = 0; i < sphere_num; ++i) {
            if (Z[i] < z_min_keep) continue;
            sphere_compact_keep(i, w);
            w++;
        }
        dropped = sphere_num - w;
        sphere_num = w;
        total += dropped;
        if (dropped == 0) break;
    }

    free(Z);
    if (n_removed) *n_removed = total;
    printf("[L1] rattler removal (tol=%.4f Z<%d): n %d -> %d (removed %d, "
           "passes<=%d)\n", tol_rel, z_min_keep, n0, sphere_num, total,
           max_pass);
    return (sphere_num > 0) ? 0 : -1;
}

int sphere_clip_abs_y_le(double y_lim)
{
    int i, w, n0;
    if (y_lim <= 0.0)
        return -1;
    n0 = sphere_num;
    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_y[i]) > y_lim + 1.0e-12)
            continue;
        sphere_compact_keep(i, w);
        w++;
    }
    printf("[Clip] AF12 polar-cap |y|<=%.8e: n %d → %d (removed %d)\n",
           y_lim, n0, w, n0 - w);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

int sphere_polar_hex_refill(double cx, double cy, double Rd, double R,
                            double mass, double spacing,
                            double y_polar, double x_half)
{
    int i, w, n0, n_removed, n_added, n_skip_ov, ix, k, s, sign;
    double sp, rmax, rmax2, dy, x, y, xoff, min_d2;
    int cap;

    if (R <= 0.0 || mass <= 0.0 || Rd <= 0.0 || spacing <= 0.0)
        return -1;
    if (y_polar <= 0.0 || x_half <= 0.0)
        return -1;
    sp = spacing;
    if (sp + 1.0e-18 < 2.0 * R) {
        fprintf(stderr, "[A-2] spacing %.6g < 2R=%.6g\n", sp, 2.0 * R);
        return -1;
    }
    rmax = Rd - R;
    if (rmax + 1.0e-18 < y_polar) {
        fprintf(stderr, "[A-2] y_polar=%.6g > rmax=%.6g\n", y_polar, rmax);
        return -1;
    }
    rmax2 = rmax * rmax;
    dy = sp * sqrt(3.0) * 0.5;
    min_d2 = (2.0 * R - 1.0e-12) * (2.0 * R - 1.0e-12);

    n0 = sphere_num;
    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        int in_band = (fabs(sphere_x[i] - cx) <= x_half + 1.0e-12);
        if (in_band && fabs(sphere_y[i] - cy) + 1.0e-12 >= y_polar)
            continue;
        sphere_compact_keep(i, w);
        w++;
    }
    n_removed = n0 - w;
    sphere_num = w;

    n_added = 0;
    n_skip_ov = 0;
    cap = (int)floor(rmax / (0.5 * sp) + 2.0);

    for (s = 0; s < 2; ++s) {
        sign = (s == 0) ? 1 : -1;
        for (k = 0; k < 64; ++k) {
            y = cy + (double)sign * (y_polar + (double)k * dy);
            if (fabs(y - cy) > rmax + 1.0e-12)
                break;
            xoff = ((k % 2) == 0) ? 0.0 : (0.5 * sp);
            for (ix = -cap; ix <= cap; ++ix) {
                int j, ov;
                double dx, dyc;
                x = cx + (double)ix * sp + xoff;
                if (fabs(x - cx) > x_half + 1.0e-12)
                    continue;
                dx = x - cx;
                dyc = y - cy;
                if (dx * dx + dyc * dyc > rmax2 + 1.0e-18)
                    continue;
                ov = 0;
                for (j = 0; j < sphere_num; ++j) {
                    double ddx = sphere_x[j] - x;
                    double ddy = sphere_y[j] - y;
                    if (ddx * ddx + ddy * ddy < min_d2) {
                        ov = 1;
                        break;
                    }
                }
                if (ov) {
                    n_skip_ov++;
                    continue;
                }
                if (sphere_num >= proto_cap_sphere) {
                    fprintf(stderr, "[A-2] sphere cap exceeded (%d)\n",
                            proto_cap_sphere);
                    return -1;
                }
                pack_write_sphere(sphere_num, x, y, 0.0, R, mass);
                sphere_num++;
                n_added++;
            }
        }
    }

    printf("[A-2] polar hex refill: y_polar=%.8e x_half=%.8e "
           "removed=%d added=%d skip_ov=%d n=%d\n",
           y_polar, x_half, n_removed, n_added, n_skip_ov, sphere_num);
    return (n_added > 0) ? 0 : -1;
}

int sphere_dem_band_hex_refill(double cx, double cy, double Rd, double R,
                               double mass, double spacing, double x_half)
{
    int i, w, n0, n_removed, n_added, n_skip_ov, ix, k, s, sign, cap;
    double sp, rmax, rmax2, dy, x, y, xoff, y_outer;

    if (R <= 0.0 || mass <= 0.0 || Rd <= 0.0 || spacing <= 0.0)
        return -1;
    if (x_half <= 0.0)
        return -1;
    sp = spacing;
    if (sp + 1.0e-18 < 2.0 * R) {
        fprintf(stderr, "[L1NET-C] spacing %.6g < 2R=%.6g\n", sp, 2.0 * R);
        return -1;
    }
    rmax = Rd - R;
    if (rmax < 0.0) {
        fprintf(stderr, "[L1NET-C] Rd < R, empty disk\n");
        return -1;
    }
    rmax2 = rmax * rmax;
    dy = sp * sqrt(3.0) * 0.5;
    y_outer = rmax;

    n0 = sphere_num;
    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(sphere_x[i] - cx) <= x_half + 1.0e-12)
            continue;
        sphere_compact_keep(i, w);
        w++;
    }
    n_removed = n0 - w;
    sphere_num = w;

    n_added = 0;
    n_skip_ov = 0;
    cap = (int)floor(rmax / (0.5 * sp) + 2.0);

    /* Polar-aligned: outermost rows at y = cy +/- (Rd-R), then inward. */
    for (s = 0; s < 2; ++s) {
        sign = (s == 0) ? 1 : -1;
        for (k = 0; k < 256; ++k) {
            y = cy + (double)sign * (y_outer - (double)k * dy);
            if (sign > 0 && y < cy - 1.0e-12)
                break;
            if (sign < 0 && y > cy + 1.0e-12)
                break;
            /* Midplane row once (from +side only). */
            if (sign < 0 && fabs(y - cy) <= 1.0e-12)
                break;
            xoff = ((k % 2) == 0) ? 0.0 : (0.5 * sp);
            for (ix = -cap; ix <= cap; ++ix) {
                int j, ov;
                double dx, dyc;
                x = cx + (double)ix * sp + xoff;
                if (fabs(x - cx) > x_half + 1.0e-12)
                    continue;
                dx = x - cx;
                dyc = y - cy;
                if (dx * dx + dyc * dyc > rmax2 + 1.0e-18)
                    continue;
                ov = 0;
                for (j = 0; j < sphere_num; ++j) {
                    double ddx = sphere_x[j] - x;
                    double ddy = sphere_y[j] - y;
                    double sumR = R + sphere_radius[j];
                    double min_d2 = (sumR - 1.0e-12) * (sumR - 1.0e-12);
                    if (ddx * ddx + ddy * ddy < min_d2) {
                        ov = 1;
                        break;
                    }
                }
                if (ov) {
                    n_skip_ov++;
                    continue;
                }
                if (sphere_num >= proto_cap_sphere) {
                    fprintf(stderr, "[L1NET-C] sphere cap exceeded (%d)\n",
                            proto_cap_sphere);
                    return -1;
                }
                pack_write_sphere(sphere_num, x, y, 0.0, R, mass);
                sphere_num++;
                n_added++;
            }
        }
    }

    printf("[L1NET-C] DEM-band hex refill (polar y=+/-%.8e): x_half=%.8e "
           "R=%.8e sp=%.8e removed=%d added=%d skip_ov=%d n=%d\n",
           y_outer, x_half, R, sp, n_removed, n_added, n_skip_ov, sphere_num);
    return (n_added > 0) ? 0 : -1;
}

int sphere_clip_polar_except_band(double y_lim, double x_half)
{
    int i, w, n0, n_keep_band = 0;
    if (y_lim <= 0.0 || x_half <= 0.0)
        return -1;
    n0 = sphere_num;
    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        int in_band = (fabs(sphere_x[i]) < x_half - 1.0e-12);
        if (!in_band && fabs(sphere_y[i]) > y_lim + 1.0e-12)
            continue;
        if (in_band && fabs(sphere_y[i]) > y_lim + 1.0e-12)
            n_keep_band++;
        sphere_compact_keep(i, w);
        w++;
    }
    printf("[Clip] polar except DEM band |x|<%.8e: n %d → %d "
           "(removed %d, kept_polar_band=%d)\n",
           x_half, n0, w, n0 - w, n_keep_band);
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

void sphere_mask_zone_census(const GeometryMask *m, int counts[4])
{
    int i, z;
    if (!counts) return;
    counts[0] = counts[1] = counts[2] = counts[3] = 0;
    if (!m || !m->valid) return;
    for (i = 0; i < sphere_num; ++i) {
        z = geometry_mask_classify(m, sphere_x[i], sphere_y[i], sphere_z[i]);
        if (z >= 0 && z <= 3) counts[z]++;
    }
}

static void pack_write_sphere_slot(int i, double x, double y, double z,
                                   double R, double rho, double thickness)
{
    sphere_x[i] = x;
    sphere_y[i] = y;
    sphere_z[i] = z;
    sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
    sphere_ax[i] = sphere_ay[i] = sphere_az[i] = 0.0;
    sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    sphere_radius[i] = R;
    sphere_mass[i] = rho * 3.14159265358979323846 * R * R * thickness;
    sphere_motion_mode[i] = MOTION_UNSET;
    sphere_region[i] = REGION_UNSET;
    sphere_hostTet[i] = HOST_INVALID;
    sphere_N1[i] = sphere_N2[i] = 0.0;
    sphere_N3[i] = sphere_N4[i] = 0.0;
}

static int pack_sphere_overlaps(double x, double y, double R)
{
    int i;

    for (i = 0; i < sphere_num; ++i) {
        double dx = x - sphere_x[i];
        double dy = y - sphere_y[i];
        double d = sqrt(dx * dx + dy * dy);
        if (d < R + sphere_radius[i] - 1.0e-12)
            return 1;
    }
    return 0;
}

int sphere_pack_insert_center_chain(const GeometryMask *mask, int keep_zone_bits,
                                    double cx, double cy, double Rd,
                                    double R, double rho, double thickness,
                                    int n_chain, double sep_factor,
                                    int *n_added, int *n_skipped)
{
    int k, i, w, n0, n_cleared = 0, added = 0, skipped = 0;
    double sep, z_mid, y_half, clear_x, clear_y;

    if (n_added) *n_added = 0;
    if (n_skipped) *n_skipped = 0;
    if (n_chain < 1 || R <= 0.0 || Rd <= 0.0 || rho <= 0.0 || thickness <= 0.0)
        return -1;
    if (sep_factor <= 0.0) sep_factor = 1.025;
    if (!mask || !mask->valid || keep_zone_bits == 0)
        return -1;

    n0 = sphere_num;
    sep = sep_factor * 2.0 * R;
    z_mid = 0.5 * thickness;
    y_half = 0.5 * (double)(n_chain - 1) * sep + R;
    clear_x = 2.05 * R;
    clear_y = y_half + R;

    /* Clear a narrow load-axis corridor so the forced chain can land. */
    w = 0;
    for (i = 0; i < sphere_num; ++i) {
        double dx = sphere_x[i] - cx;
        double dy = sphere_y[i] - cy;
        if (fabs(dx) <= clear_x && fabs(dy) <= clear_y) {
            n_cleared++;
            continue;
        }
        if (w != i)
            sphere_compact_keep(i, w);
        w++;
    }
    sphere_num = w;

    for (k = 0; k < n_chain; ++k) {
        double x = cx;
        double y = cy + ((double)k - 0.5 * (double)(n_chain - 1)) * sep;
        double dx = x - cx, dy = y - cy;
        double r = sqrt(dx * dx + dy * dy);
        int zid;

        if (r + R > Rd + 1.0e-12) {
            skipped++;
            printf("[CenterSeed] skip k=%d: outside disk r=%.6g\n", k, r);
            continue;
        }
        zid = geometry_mask_classify(mask, x, y, z_mid);
        if (zid < 0 || zid > 3 || ((keep_zone_bits >> zid) & 1) == 0) {
            skipped++;
            printf("[CenterSeed] skip k=%d: zone=%d xy=(%.6g,%.6g)\n",
                   k, zid, x, y);
            continue;
        }
        if (pack_sphere_overlaps(x, y, R)) {
            skipped++;
            printf("[CenterSeed] skip k=%d: overlap at y=%.6g\n", k, y);
            continue;
        }
        if (sphere_num >= proto_cap_sphere)
            return -1;
        pack_write_sphere_slot(sphere_num, x, y, z_mid, R, rho, thickness);
        sphere_num++;
        added++;
    }

    if (n_added) *n_added = added;
    if (n_skipped) *n_skipped = skipped;
    printf("[CenterSeed] chain=%d cleared=%d added=%d skipped=%d n %d -> %d "
           "sep=%.6g R=%.6g\n",
           n_chain, n_cleared, added, skipped, n0, sphere_num, sep, R);
    return (added > 0) ? 0 : -1;
}

typedef struct {
    double x, y, r_void, score;
} CenterVoidCand;

static int center_void_cmp(const void *a, const void *b)
{
    const CenterVoidCand *pa = (const CenterVoidCand *)a;
    const CenterVoidCand *pb = (const CenterVoidCand *)b;
    if (pa->score > pb->score) return -1;
    if (pa->score < pb->score) return 1;
    return 0;
}

static double pack_void_radius(double x, double y, double Rd, double cx, double cy)
{
    int i;
    double dx0 = x - cx, dy0 = y - cy;
    double r = sqrt(dx0 * dx0 + dy0 * dy0);
    double r_void = Rd - r;
    if (r_void < 0.0) return -1.0;
    for (i = 0; i < sphere_num; ++i) {
        double dx = x - sphere_x[i];
        double dy = y - sphere_y[i];
        double d = sqrt(dx * dx + dy * dy) - sphere_radius[i];
        if (d < r_void) r_void = d;
    }
    return r_void;
}

static void pack_local_soft_relax(const GeometryMask *mask, int keep_zone_bits,
                                  double cx, double cy, double Rd,
                                  double z_mid, int i_lo, int iters)
{
    int it, i, j;

    for (it = 0; it < iters; ++it) {
        /* Relax ALL spheres that interact with new ones (i >= i_lo). */
        for (i = 0; i < sphere_num; ++i) {
            int touch_new = (i >= i_lo);
            if (!touch_new) {
                for (j = i_lo; j < sphere_num; ++j) {
                    double dx = sphere_x[i] - sphere_x[j];
                    double dy = sphere_y[i] - sphere_y[j];
                    double d = sqrt(dx * dx + dy * dy);
                    double sumR = sphere_radius[i] + sphere_radius[j];
                    if (d < sumR + 2.0 * sphere_radius[j]) {
                        touch_new = 1;
                        break;
                    }
                }
            }
            if (!touch_new) continue;
            for (j = 0; j < sphere_num; ++j) {
                double dx, dy, d, sumR, ov, push;
                int zid;
                if (i == j) continue;
                dx = sphere_x[i] - sphere_x[j];
                dy = sphere_y[i] - sphere_y[j];
                d = sqrt(dx * dx + dy * dy);
                sumR = sphere_radius[i] + sphere_radius[j];
                if (d >= sumR - 1.0e-15) continue;
                if (d < 1.0e-18) {
                    dx = 1.0e-6;
                    dy = 0.0;
                    d = 1.0e-6;
                }
                ov = sumR - d;
                push = 0.50 * ov;
                sphere_x[i] += push * dx / d;
                sphere_y[i] += push * dy / d;
                {
                    double ddx = sphere_x[i] - cx;
                    double ddy = sphere_y[i] - cy;
                    double rr = sqrt(ddx * ddx + ddy * ddy);
                    double lim = Rd - sphere_radius[i];
                    if (lim < 0.0) lim = 0.0;
                    if (rr > lim && rr > 1.0e-18) {
                        sphere_x[i] = cx + ddx * lim / rr;
                        sphere_y[i] = cy + ddy * lim / rr;
                    }
                }
                zid = geometry_mask_classify(mask, sphere_x[i], sphere_y[i],
                                             z_mid);
                if (zid < 0 || zid > 3 || ((keep_zone_bits >> zid) & 1) == 0) {
                    sphere_x[i] = 0.5 * (sphere_x[i] + cx);
                    sphere_y[i] = 0.5 * (sphere_y[i] + cy);
                }
            }
        }
    }
}

static int pack_count_contacts(int i, double tol_rel)
{
    int j, n = 0;
    for (j = 0; j < sphere_num; ++j) {
        double dx, dy, d, sumR;
        if (i == j) continue;
        dx = sphere_x[i] - sphere_x[j];
        dy = sphere_y[i] - sphere_y[j];
        d = sqrt(dx * dx + dy * dy);
        sumR = sphere_radius[i] + sphere_radius[j];
        if (d <= sumR * (1.0 + tol_rel))
            n++;
    }
    return n;
}

int sphere_pack_insert_center_connective(const GeometryMask *mask,
                                         int keep_zone_bits,
                                         double cx, double cy, double Rd,
                                         double R, double rho, double thickness,
                                         int n_target, double y_half_over_Rd,
                                         int *n_added, int *n_contacts)
{
    CenterVoidCand *cand = NULL;
    int n_cand = 0, cap_cand = 0;
    int ix, iy, nside, k, n0, added = 0, contacts = 0, i_lo;
    double step, y_half, z_mid, R_use;
    const double seps = 0.01;

    if (n_added) *n_added = 0;
    if (n_contacts) *n_contacts = 0;
    if (n_target < 1 || R <= 0.0 || Rd <= 0.0 || rho <= 0.0 || thickness <= 0.0)
        return -1;
    if (!mask || !mask->valid || keep_zone_bits == 0)
        return -1;
    if (y_half_over_Rd <= 0.0) y_half_over_Rd = 0.20;

    n0 = sphere_num;
    z_mid = 0.5 * thickness;
    y_half = y_half_over_Rd * Rd;
    R_use = 0.70 * R;
    step = 0.40 * R;
    if (step < 1.0e-6) step = 1.0e-6;
    nside = (int)(y_half / step) + 2;

    /* Rank sites by void size even if too small for hard insert. */
    for (iy = -nside; iy <= nside; ++iy) {
        for (ix = -2; ix <= 2; ++ix) {
            double x = cx + (double)ix * (0.35 * R);
            double y = cy + (double)iy * step;
            double r_void, xf, score;
            int zid;

            if (fabs(y - cy) > y_half + 1.0e-12) continue;
            zid = geometry_mask_classify(mask, x, y, z_mid);
            if (zid < 0 || zid > 3 || ((keep_zone_bits >> zid) & 1) == 0)
                continue;
            r_void = pack_void_radius(x, y, Rd, cx, cy);
            if (r_void < 0.0) continue;
            xf = fabs(x - cx) / Rd;
            score = r_void / R - 4.0 * xf - 0.5 * (fabs(y - cy) / Rd);
            if (n_cand >= cap_cand) {
                int nc = (cap_cand < 64) ? 64 : (cap_cand * 2);
                CenterVoidCand *p = (CenterVoidCand *)realloc(
                        cand, sizeof(CenterVoidCand) * (size_t)nc);
                if (!p) {
                    free(cand);
                    return -1;
                }
                cand = p;
                cap_cand = nc;
            }
            cand[n_cand].x = x;
            cand[n_cand].y = y;
            cand[n_cand].r_void = r_void;
            cand[n_cand].score = score;
            n_cand++;
        }
    }

    if (n_cand < 1) {
        printf("[CenterConn] no sites in keep zone\n");
        free(cand);
        return -1;
    }
    qsort(cand, (size_t)n_cand, sizeof(CenterVoidCand), center_void_cmp);

    i_lo = sphere_num;
    for (k = 0; k < n_cand && added < n_target; ++k) {
        double x = cand[k].x, y = cand[k].y;
        double R_here = R_use;
        /* Soft-wedge: allow insert even with overlap; relax will open space. */
        if (cand[k].r_void > R_use * (1.0 + seps))
            R_here = R_use;
        else if (cand[k].r_void > 0.35 * R)
            R_here = 0.90 * cand[k].r_void;
        else
            R_here = 0.55 * R;
        if (sphere_num >= proto_cap_sphere) break;
        /* Skip if center lies deep inside an existing sphere core. */
        {
            int deep = 0, i;
            for (i = 0; i < sphere_num; ++i) {
                double dx = x - sphere_x[i];
                double dy = y - sphere_y[i];
                double d = sqrt(dx * dx + dy * dy);
                if (d < 0.35 * sphere_radius[i]) {
                    deep = 1;
                    break;
                }
            }
            if (deep) continue;
        }
        pack_write_sphere_slot(sphere_num, x, y, z_mid, R_here, rho, thickness);
        sphere_num++;
        added++;
    }
    free(cand);

    if (added < 1) {
        printf("[CenterConn] candidates=%d but none inserted\n", n_cand);
        return -1;
    }

    pack_local_soft_relax(mask, keep_zone_bits, cx, cy, Rd, z_mid, i_lo, 160);
    for (k = i_lo; k < sphere_num; ++k)
        contacts += pack_count_contacts(k, 0.02);

    if (n_added) *n_added = added;
    if (n_contacts) *n_contacts = contacts;
    printf("[CenterConn] soft-wedge target=%d added=%d contacts_new=%d "
           "n %d -> %d R_ref=%.6g\n",
           n_target, added, contacts, n0, sphere_num, R);
    return 0;
}

int particle_pack_verify(ParticlePackReport *rep, double eps)
{
    int i, j;
    int n_ov = 0;
    double min_d = 1.0e300;
    double min_lam = 1.0e300;

    if (!rep) return -1;
    memset(rep, 0, sizeof(*rep));
    rep->n_spheres = sphere_num;
    rep->min_dist = 0.0;
    rep->min_lambda = 1.0e300;
    if (eps < 0.0) eps = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double lam;
            if (d < min_d) min_d = d;
            if (sumR <= 0.0) continue;
            lam = d / sumR;
            if (lam < min_lam) min_lam = lam;
            if (d + eps < sumR) n_ov++;
        }
    }

    rep->overlap_pairs = n_ov;
    if (sphere_num >= 2) {
        rep->min_dist = min_d;
        rep->min_lambda = min_lam;
    } else {
        rep->min_dist = 0.0;
        rep->min_lambda = 0.0;
    }
    printf("[ParticleVerify] n=%d overlap_pairs=%d min_lambda=%.8f\n",
           rep->n_spheres, rep->overlap_pairs, rep->min_lambda);
    return 0;
}

int particle_pack_write_report(const ParticlePackReport *rep, const char *path)
{
    FILE *fp;
    if (!rep || !path) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "n_spheres,%d\n", rep->n_spheres);
    fprintf(fp, "overlap_pairs,%d\n", rep->overlap_pairs);
    fprintf(fp, "min_dist,%.16e\n", rep->min_dist);
    fprintf(fp, "min_lambda,%.16e\n", rep->min_lambda);
    fprintf(fp, "gate_overlap_zero,%s\n",
            (rep->overlap_pairs == 0) ? "PASS" : "FAIL");
    fclose(fp);
    return 0;
}
