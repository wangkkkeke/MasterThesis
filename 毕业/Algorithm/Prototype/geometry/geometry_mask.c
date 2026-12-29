#include <math.h>
#include <stdio.h>
#include <string.h>

#include "geometry_mask.h"
#include "proto_api.h"

const char *geometry_mask_zone_name(int zone)
{
    switch (zone) {
    case GEOM_ZONE_OUTSIDE:    return "OUTSIDE";
    case GEOM_ZONE_FAR_FEM:    return "FAR_FEM";
    case GEOM_ZONE_DEM:        return "DEM";
    case GEOM_ZONE_INTERFACE:  return "INTERFACE";
    default:                   return "UNKNOWN";
    }
}

double geometry_mask_band_coord(const GeometryMask *m, double x, double y)
{
    double dx, dy;
    if (!m) return 0.0;
    dx = x - m->cx;
    dy = y - m->cy;
    return m->axis_nx * dx + m->axis_ny * dy;
}

static int unit_n(double *nx, double *ny)
{
    double L = sqrt((*nx) * (*nx) + (*ny) * (*ny));
    if (L < 1.0e-18) {
        *nx = 1.0;
        *ny = 0.0;
        return 0;
    }
    *nx /= L;
    *ny /= L;
    return 0;
}

int geometry_mask_from_disk_context(const ProtoGeometryContext *g,
                                    const GeometryMaskConfig *cfg,
                                    GeometryMask *out)
{
    double nx, ny;

    if (!g || !g->valid || !cfg || !out) return -1;
    if (cfg->half_width <= 0.0) {
        fprintf(stderr, "[Mask] half_width must be > 0\n");
        return -1;
    }
    if (cfg->iface_half < 0.0) {
        fprintf(stderr, "[Mask] iface_half must be >= 0\n");
        return -1;
    }

    memset(out, 0, sizeof(*out));
    out->kind = (cfg->kind == GEOM_MASK_DISK_STRIP) ? GEOM_MASK_DISK_STRIP
                                                    : GEOM_MASK_DISK_STRIP;
    out->cx = g->center[0];
    out->cy = g->center[1];
    out->cz = g->center[2];
    out->Rd = g->Rd;
    if (out->Rd <= 0.0) {
        fprintf(stderr, "[Mask] Geometry Context Rd invalid\n");
        return -1;
    }

    nx = cfg->axis_nx;
    ny = cfg->axis_ny;
    unit_n(&nx, &ny);
    out->axis_nx = nx;
    out->axis_ny = ny;
    out->half_width = cfg->half_width;
    out->iface_half = cfg->iface_half;
    out->use_z_slab = cfg->use_z_slab ? 1 : 0;
    out->z_half = cfg->z_half;
    out->valid = 1;
    return 0;
}

int geometry_mask_brazilian_strip(const ProtoGeometryContext *g,
                                  double band_half,
                                  double iface_half,
                                  GeometryMask *out)
{
    GeometryMaskConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.kind = GEOM_MASK_DISK_STRIP;
    cfg.half_width = band_half;
    cfg.iface_half = (iface_half > 0.0) ? iface_half : 0.0;
    cfg.axis_nx = 1.0;
    cfg.axis_ny = 0.0;
    cfg.use_z_slab = 0;
    return geometry_mask_from_disk_context(g, &cfg, out);
}

int geometry_mask_box_strip(const ProtoGeometryContext *g,
                            double band_half,
                            double iface_half,
                            double axis_nx,
                            double axis_ny,
                            GeometryMask *out)
{
    double nx, ny;

    if (!g || !g->valid || !out) return -1;
    if (band_half <= 0.0) {
        fprintf(stderr, "[Mask] box_strip half_width must be > 0\n");
        return -1;
    }
    if (iface_half < 0.0) {
        fprintf(stderr, "[Mask] box_strip iface_half must be >= 0\n");
        return -1;
    }

    memset(out, 0, sizeof(*out));
    out->kind = GEOM_MASK_BOX_STRIP;
    out->use_box = 1;
    out->xmin = g->pack_xmin; out->xmax = g->pack_xmax;
    out->ymin = g->pack_ymin; out->ymax = g->pack_ymax;
    out->zmin = g->pack_zmin; out->zmax = g->pack_zmax;
    out->cx = g->center[0];
    out->cy = g->center[1];
    out->cz = g->center[2];
    out->Rd = 0.0;
    nx = axis_nx; ny = axis_ny;
    unit_n(&nx, &ny);
    out->axis_nx = nx;
    out->axis_ny = ny;
    out->half_width = band_half;
    out->iface_half = iface_half;
    out->use_z_slab = 0;
    out->valid = 1;
    return 0;
}

int geometry_mask_box_pocket(const ProtoGeometryContext *g,
                             double dem_xmin, double dem_xmax,
                             double dem_ymin, double dem_ymax,
                             double dem_zmin, double dem_zmax,
                             double iface_shell,
                             GeometryMask *out)
{
    if (!g || !g->valid || !out) return -1;
    if (dem_xmax <= dem_xmin || dem_ymax <= dem_ymin || dem_zmax <= dem_zmin) {
        fprintf(stderr, "[Mask] box_pocket DEM AABB invalid\n");
        return -1;
    }
    if (iface_shell < 0.0) {
        fprintf(stderr, "[Mask] box_pocket iface_shell must be >= 0\n");
        return -1;
    }

    memset(out, 0, sizeof(*out));
    out->kind = GEOM_MASK_BOX_POCKET;
    out->use_box = 1;
    out->xmin = g->pack_xmin; out->xmax = g->pack_xmax;
    out->ymin = g->pack_ymin; out->ymax = g->pack_ymax;
    out->zmin = g->pack_zmin; out->zmax = g->pack_zmax;
    out->cx = g->center[0];
    out->cy = g->center[1];
    out->cz = g->center[2];
    out->Rd = 0.0;
    out->dem_xmin = dem_xmin; out->dem_xmax = dem_xmax;
    out->dem_ymin = dem_ymin; out->dem_ymax = dem_ymax;
    out->dem_zmin = dem_zmin; out->dem_zmax = dem_zmax;
    out->iface_shell = iface_shell;
    out->iface_half = iface_shell;
    out->half_width = 0.0;
    out->use_z_slab = 0;
    out->valid = 1;
    return 0;
}

static int point_in_aabb(double x, double y, double z,
                         double xmin, double xmax,
                         double ymin, double ymax,
                         double zmin, double zmax)
{
    return (x >= xmin - 1.0e-15 && x <= xmax + 1.0e-15 &&
            y >= ymin - 1.0e-15 && y <= ymax + 1.0e-15 &&
            z >= zmin - 1.0e-15 && z <= zmax + 1.0e-15);
}

int geometry_mask_classify(const GeometryMask *m, double x, double y, double z)
{
    double abs_s, dem_w, iface_outer;

    if (!m || !m->valid) return GEOM_ZONE_OUTSIDE;

    if (m->use_z_slab) {
        if (fabs(z - m->cz) > m->z_half + 1.0e-15)
            return GEOM_ZONE_OUTSIDE;
    }

    if (m->use_box || m->kind == GEOM_MASK_BOX_STRIP ||
        m->kind == GEOM_MASK_BOX_POCKET) {
        if (x < m->xmin - 1.0e-15 || x > m->xmax + 1.0e-15 ||
            y < m->ymin - 1.0e-15 || y > m->ymax + 1.0e-15 ||
            z < m->zmin - 1.0e-15 || z > m->zmax + 1.0e-15)
            return GEOM_ZONE_OUTSIDE;
    } else {
        double dx = x - m->cx, dy = y - m->cy;
        double r2 = dx * dx + dy * dy;
        if (r2 > m->Rd * m->Rd + 1.0e-18)
            return GEOM_ZONE_OUTSIDE;
    }

    if (m->kind == GEOM_MASK_BOX_POCKET) {
        double sh = m->iface_shell;
        if (point_in_aabb(x, y, z,
                          m->dem_xmin, m->dem_xmax,
                          m->dem_ymin, m->dem_ymax,
                          m->dem_zmin, m->dem_zmax))
            return GEOM_ZONE_DEM;
        if (sh > 0.0 &&
            point_in_aabb(x, y, z,
                          m->dem_xmin - sh, m->dem_xmax + sh,
                          m->dem_ymin - sh, m->dem_ymax + sh,
                          m->dem_zmin - sh, m->dem_zmax + sh))
            return GEOM_ZONE_INTERFACE;
        return GEOM_ZONE_FAR_FEM;
    }

    abs_s = fabs(geometry_mask_band_coord(m, x, y));
    dem_w = m->half_width;
    iface_outer = dem_w + m->iface_half;

    if (abs_s <= dem_w + 1.0e-15)
        return GEOM_ZONE_DEM;
    if (m->iface_half > 0.0 && abs_s <= iface_outer + 1.0e-15)
        return GEOM_ZONE_INTERFACE;
    return GEOM_ZONE_FAR_FEM;
}

int geometry_mask_write_report(const GeometryMask *m,
                               const char *report_md_path,
                               const char *params_csv_path,
                               const char *sample_csv_path,
                               int n_sample_x,
                               int n_sample_y)
{
    FILE *fp;
    int ix, iy;
    int n_out = 0, n_far = 0, n_dem = 0, n_if = 0, n_tot = 0;
    double xmin, xmax, ymin, ymax, dx, dy;

    if (!m || !m->valid) return -1;
    if (n_sample_x < 2) n_sample_x = 2;
    if (n_sample_y < 2) n_sample_y = 2;

    xmin = m->cx - m->Rd;
    xmax = m->cx + m->Rd;
    ymin = m->cy - m->Rd;
    ymax = m->cy + m->Rd;
    dx = (xmax - xmin) / (double)(n_sample_x - 1);
    dy = (ymax - ymin) / (double)(n_sample_y - 1);

    if (params_csv_path) {
        fp = fopen(params_csv_path, "w");
        if (!fp) return -1;
        fprintf(fp, "key,value\n");
        fprintf(fp, "kind,%d\n", m->kind);
        fprintf(fp, "cx,%.16e\n", m->cx);
        fprintf(fp, "cy,%.16e\n", m->cy);
        fprintf(fp, "cz,%.16e\n", m->cz);
        fprintf(fp, "Rd,%.16e\n", m->Rd);
        fprintf(fp, "axis_nx,%.16e\n", m->axis_nx);
        fprintf(fp, "axis_ny,%.16e\n", m->axis_ny);
        fprintf(fp, "half_width,%.16e\n", m->half_width);
        fprintf(fp, "iface_half,%.16e\n", m->iface_half);
        fprintf(fp, "far_field_no_sphere_enforced,0\n");
        fprintf(fp, "note,Stage2_S0_mask_only_no_sphere_delete\n");
        fclose(fp);
    }

    if (sample_csv_path)
        fp = fopen(sample_csv_path, "w");
    else
        fp = NULL;
    if (fp)
        fprintf(fp, "x,y,z,band_s,zone,zone_name\n");

    for (iy = 0; iy < n_sample_y; ++iy) {
        for (ix = 0; ix < n_sample_x; ++ix) {
            double x = xmin + dx * (double)ix;
            double y = ymin + dy * (double)iy;
            double z = m->cz;
            int zone = geometry_mask_classify(m, x, y, z);
            double s = geometry_mask_band_coord(m, x, y);
            n_tot++;
            if (zone == GEOM_ZONE_OUTSIDE) n_out++;
            else if (zone == GEOM_ZONE_FAR_FEM) n_far++;
            else if (zone == GEOM_ZONE_DEM) n_dem++;
            else if (zone == GEOM_ZONE_INTERFACE) n_if++;
            if (fp)
                fprintf(fp, "%.8e,%.8e,%.8e,%.8e,%d,%s\n",
                        x, y, z, s, zone, geometry_mask_zone_name(zone));
        }
    }
    if (fp) fclose(fp);

    if (report_md_path) {
        fp = fopen(report_md_path, "w");
        if (!fp) return -1;
        fprintf(fp, "# ADR025 S0 — Geometry Mask\n\n");
        fprintf(fp, "**Stage:** 2 (Mask available; far-field no-sphere = Stage 2.5)\n\n");
        fprintf(fp, "## Instance\n\n");
        fprintf(fp, "| Item | Value |\n|------|------:|\n");
        fprintf(fp, "| kind | DISK_STRIP |\n");
        fprintf(fp, "| center | (%.6e, %.6e, %.6e) |\n", m->cx, m->cy, m->cz);
        fprintf(fp, "| Rd | %.6e |\n", m->Rd);
        fprintf(fp, "| band normal | (%.4f, %.4f) |\n", m->axis_nx, m->axis_ny);
        fprintf(fp, "| DEM half_width | %.6e |\n", m->half_width);
        fprintf(fp, "| INTERFACE half_shell | %.6e |\n", m->iface_half);
        fprintf(fp, "| far_field no-sphere enforced | **no** (Stage 2.5) |\n\n");

        fprintf(fp, "## Grid sample (%d × %d over disk AABB)\n\n",
                n_sample_x, n_sample_y);
        fprintf(fp, "| Zone | Count | Fraction |\n|------|------:|---------:|\n");
        fprintf(fp, "| OUTSIDE | %d | %.4f |\n", n_out, (double)n_out / n_tot);
        fprintf(fp, "| FAR_FEM | %d | %.4f |\n", n_far, (double)n_far / n_tot);
        fprintf(fp, "| DEM | %d | %.4f |\n", n_dem, (double)n_dem / n_tot);
        fprintf(fp, "| INTERFACE | %d | %.4f |\n", n_if, (double)n_if / n_tot);
        fprintf(fp, "| total samples | %d | 1 |\n\n", n_tot);

        fprintf(fp, "## Gates (S0)\n\n");
        fprintf(fp, "| Gate | Result |\n|------|--------|\n");
        fprintf(fp, "| mask.valid | PASS |\n");
        fprintf(fp, "| DEM cells > 0 | %s |\n", n_dem > 0 ? "PASS" : "FAIL");
        fprintf(fp, "| FAR_FEM cells > 0 | %s |\n", n_far > 0 ? "PASS" : "FAIL");
        fprintf(fp, "| Brazilian strip instance | defined |\n");
        fprintf(fp, "| sphere delete far field | **not this stage** |\n\n");

        fprintf(fp, "**S0 Stage-2: %s**\n",
                (n_dem > 0 && n_far > 0) ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[Mask] samples=%d OUT=%d FAR_FEM=%d DEM=%d IFACE=%d\n",
           n_tot, n_out, n_far, n_dem, n_if);
    return (n_dem > 0 && n_far > 0) ? 0 : 1;
}

int geometry_mask_excavate_dem_tets(const GeometryMask *m)
{
    int t, n_dead = 0, n_keep = 0;
    if (!m || !m->valid || !tet_region || tet_num <= 0)
        return -1;
    for (t = 0; t < tet_num; ++t) {
        int n1 = tet_node1[t], n2 = tet_node2[t];
        int n3 = tet_node3[t], n4 = tet_node4[t];
        double cx, cy, cz;
        int zone;
        cx = 0.25 * (node_x[n1] + node_x[n2] + node_x[n3] + node_x[n4]);
        cy = 0.25 * (node_y[n1] + node_y[n2] + node_y[n3] + node_y[n4]);
        cz = 0.25 * (node_z[n1] + node_z[n2] + node_z[n3] + node_z[n4]);
        zone = geometry_mask_classify(m, cx, cy, cz);
        if (zone == GEOM_ZONE_DEM) {
            tet_region[t] = REGION_DEM;
            n_dead++;
        } else {
            tet_region[t] = REGION_FEM;
            n_keep++;
        }
    }
    printf("[Mask] excavate DEM tets: dead=%d keep_FEM=%d (IFACE/FAR kept)\n",
           n_dead, n_keep);
    return n_dead;
}
