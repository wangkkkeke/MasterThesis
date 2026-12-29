#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "geometry_extractor.h"

static int phys_is_specimen(int phys, const int *ids, int n)
{
    int i;
    if (!ids || n <= 0) return 1; /* no filter → all tets count */
    for (i = 0; i < n; ++i) {
        if (ids[i] == phys) return 1;
    }
    return 0;
}

int geometry_extract_from_mesh(const GeometryExtractConfig *cfg,
                               ProtoGeometryContext *out)
{
    int i, t, n_nodes_mark;
    int *mark = NULL;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    int n_tet_use = 0;

    if (!cfg || !out) return -1;
    memset(out, 0, sizeof(*out));
    if (node_num <= 0 || tet_num <= 0) {
        fprintf(stderr, "[GeomExtract] empty mesh\n");
        return -1;
    }

    mark = (int *)calloc((size_t)node_num, sizeof(int));
    if (!mark) return -1;

    for (t = 0; t < tet_num; ++t) {
        int phys = -1;
        int n1, n2, n3, n4;
        if (cfg->tet_physical_id)
            phys = cfg->tet_physical_id[t];
        if (!phys_is_specimen(phys, cfg->specimen_phys_ids, cfg->n_specimen_phys))
            continue;
        n1 = tet_node1[t]; n2 = tet_node2[t];
        n3 = tet_node3[t]; n4 = tet_node4[t];
        if (n1 < 0 || n1 >= node_num || n2 < 0 || n2 >= node_num ||
            n3 < 0 || n3 >= node_num || n4 < 0 || n4 >= node_num)
            continue;
        mark[n1] = mark[n2] = mark[n3] = mark[n4] = 1;
        n_tet_use++;
    }

    n_nodes_mark = 0;
    xmin = xmax = ymin = ymax = zmin = zmax = 0.0;
    for (i = 0; i < node_num; ++i) {
        if (!mark[i]) continue;
        if (n_nodes_mark == 0) {
            xmin = xmax = node_x[i];
            ymin = ymax = node_y[i];
            zmin = zmax = node_z[i];
        } else {
            if (node_x[i] < xmin) xmin = node_x[i];
            if (node_x[i] > xmax) xmax = node_x[i];
            if (node_y[i] < ymin) ymin = node_y[i];
            if (node_y[i] > ymax) ymax = node_y[i];
            if (node_z[i] < zmin) zmin = node_z[i];
            if (node_z[i] > zmax) zmax = node_z[i];
        }
        n_nodes_mark++;
    }
    free(mark);

    if (n_nodes_mark <= 0 || n_tet_use <= 0) {
        fprintf(stderr, "[GeomExtract] no specimen nodes/tets\n");
        return -1;
    }

    out->xmin = xmin; out->xmax = xmax;
    out->ymin = ymin; out->ymax = ymax;
    out->zmin = zmin; out->zmax = zmax;
    out->n_specimen_nodes = n_nodes_mark;
    out->n_specimen_tets = n_tet_use;
    out->center[0] = 0.5 * (xmin + xmax);
    out->center[1] = 0.5 * (ymin + ymax);
    out->center[2] = 0.5 * (zmin + zmax);
    out->thickness = zmax - zmin;
    out->shape = cfg->shape;
    out->pack_xmin = xmin; out->pack_xmax = xmax;
    out->pack_ymin = ymin; out->pack_ymax = ymax;
    out->pack_zmin = zmin; out->pack_zmax = zmax;
    out->plate_x_lo = xmin;
    out->plate_x_hi = xmax;

    if (cfg->use_meta_Rd && cfg->meta_Rd > 0.0) {
        out->Rd = cfg->meta_Rd;
        out->center[0] = cfg->meta_cx;
        out->center[1] = cfg->meta_cy;
        out->center[2] = cfg->meta_cz;
        if (cfg->meta_thickness > 0.0)
            out->thickness = cfg->meta_thickness;
    } else if (out->shape == GEOM_SHAPE_DISK_2D) {
        /* half larger span as provisional Rd */
        double hx = 0.5 * (xmax - xmin);
        double hy = 0.5 * (ymax - ymin);
        out->Rd = (hx > hy) ? hx : hy;
    } else {
        out->Rd = 0.0;
    }

    out->plate_source = cfg->plate_source;
    if (cfg->plate_source == GEOM_PLATE_FROM_METADATA &&
        cfg->use_meta_Rd && cfg->meta_Rd > 0.0) {
        out->top_face_y0 = cfg->meta_cy + cfg->meta_Rd;
        out->bot_face_y0 = cfg->meta_cy - cfg->meta_Rd;
        out->plate_x_lo = cfg->meta_cx - cfg->meta_Rd;
        out->plate_x_hi = cfg->meta_cx + cfg->meta_Rd;
    } else if (cfg->plate_source == GEOM_PLATE_FROM_SPECIMEN_EXTENT) {
        out->top_face_y0 = ymax;
        out->bot_face_y0 = ymin;
    } else {
        /* mesh plate nodes not required for v1 disk: extent fallback */
        out->top_face_y0 = ymax;
        out->bot_face_y0 = ymin;
        out->plate_source = GEOM_PLATE_FROM_SPECIMEN_EXTENT;
    }

    /* Prefer analytic disk faces when metadata Rd present (Brazilian default) */
    if (cfg->use_meta_Rd && cfg->meta_Rd > 0.0) {
        out->top_face_y0 = cfg->meta_cy + cfg->meta_Rd;
        out->bot_face_y0 = cfg->meta_cy - cfg->meta_Rd;
        out->plate_source = GEOM_PLATE_FROM_METADATA;
        out->plate_x_lo = cfg->meta_cx - cfg->meta_Rd;
        out->plate_x_hi = cfg->meta_cx + cfg->meta_Rd;
    }

    out->valid = 1;
    printf("[GeomExtract] nodes=%d tets=%d AABB y=[%.6g,%.6g] Rd=%.6g "
           "plate_y=[%.6g,%.6g] src=%d\n",
           out->n_specimen_nodes, out->n_specimen_tets,
           out->ymin, out->ymax, out->Rd,
           out->bot_face_y0, out->top_face_y0, out->plate_source);
    return 0;
}

int geometry_packing_box(const ProtoGeometryContext *g, PackingBox *box)
{
    if (!g || !g->valid || !box) return -1;
    box->xmin = g->pack_xmin; box->xmax = g->pack_xmax;
    box->ymin = g->pack_ymin; box->ymax = g->pack_ymax;
    box->zmin = g->pack_zmin; box->zmax = g->pack_zmax;
    return 0;
}

int geometry_plate_faces(const ProtoGeometryContext *g, PlateFacePair *plates)
{
    if (!g || !g->valid || !plates) return -1;
    plates->top_face_y0 = g->top_face_y0;
    plates->bot_face_y0 = g->bot_face_y0;
    plates->x_lo = g->plate_x_lo;
    plates->x_hi = g->plate_x_hi;
    plates->source = g->plate_source;
    return 0;
}

int geometry_context_write_report(const ProtoGeometryContext *g, const char *path)
{
    FILE *fp;
    if (!g || !path) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "valid,%d\n", g->valid);
    fprintf(fp, "n_specimen_nodes,%d\n", g->n_specimen_nodes);
    fprintf(fp, "n_specimen_tets,%d\n", g->n_specimen_tets);
    fprintf(fp, "shape,%d\n", g->shape);
    fprintf(fp, "xmin,%.16e\n", g->xmin);
    fprintf(fp, "xmax,%.16e\n", g->xmax);
    fprintf(fp, "ymin,%.16e\n", g->ymin);
    fprintf(fp, "ymax,%.16e\n", g->ymax);
    fprintf(fp, "zmin,%.16e\n", g->zmin);
    fprintf(fp, "zmax,%.16e\n", g->zmax);
    fprintf(fp, "Rd,%.16e\n", g->Rd);
    fprintf(fp, "thickness,%.16e\n", g->thickness);
    fprintf(fp, "center_x,%.16e\n", g->center[0]);
    fprintf(fp, "center_y,%.16e\n", g->center[1]);
    fprintf(fp, "center_z,%.16e\n", g->center[2]);
    fprintf(fp, "pack_xmin,%.16e\n", g->pack_xmin);
    fprintf(fp, "pack_xmax,%.16e\n", g->pack_xmax);
    fprintf(fp, "pack_ymin,%.16e\n", g->pack_ymin);
    fprintf(fp, "pack_ymax,%.16e\n", g->pack_ymax);
    fprintf(fp, "top_face_y0,%.16e\n", g->top_face_y0);
    fprintf(fp, "bot_face_y0,%.16e\n", g->bot_face_y0);
    fprintf(fp, "plate_source,%d\n", g->plate_source);
    fprintf(fp, "note,geometry_only_no_sphere_metrics\n");
    fclose(fp);
    return 0;
}
