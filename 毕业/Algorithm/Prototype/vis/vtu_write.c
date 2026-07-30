#include "vtu_write.h"

#include <stdlib.h>
#include <string.h>

typedef struct LegacyCtx {
    FILE *fp;
    int n_points;
    int n_cells;
    int *conn;
    int n_conn;
    int c_conn;
    int *offs;
    int n_offs;
    int c_offs;
    int *types;
    int n_types;
    int c_types;
    int in_point_data;
    int in_cell_data;
} LegacyCtx;

static LegacyCtx g_ctx;

static int push_int(int **a, int *n, int *cap, int v)
{
    int ncap;
    int *p;
    if (*n >= *cap) {
        ncap = (*cap == 0) ? 256 : (*cap * 2);
        p = (int *)realloc(*a, (size_t)ncap * sizeof(int));
        if (!p) {
            return -1;
        }
        *a = p;
        *cap = ncap;
    }
    (*a)[(*n)++] = v;
    return 0;
}

FILE *vtu_begin(const char *path, int n_points, int n_cells)
{
    FILE *fp;
    if (!path) {
        return NULL;
    }
    fp = fopen(path, "w");
    if (!fp) {
        return NULL;
    }
    memset(&g_ctx, 0, sizeof(g_ctx));
    g_ctx.fp = fp;
    g_ctx.n_points = n_points;
    g_ctx.n_cells = n_cells;
    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Visualization Layer Export\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    return fp;
}

void vtu_points_begin(FILE *fp)
{
    fprintf(fp, "POINTS %d double\n", g_ctx.n_points);
}

void vtu_point3(FILE *fp, double x, double y, double z)
{
    fprintf(fp, "%.8e %.8e %.8e\n", x, y, z);
}

void vtu_points_end(FILE *fp)
{
    (void)fp;
}

void vtu_cells_begin(FILE *fp)
{
    (void)fp;
}

void vtu_conn_begin(FILE *fp)
{
    (void)fp;
}

void vtu_conn_i(FILE *fp, int id)
{
    (void)fp;
    push_int(&g_ctx.conn, &g_ctx.n_conn, &g_ctx.c_conn, id);
}

void vtu_conn_end(FILE *fp)
{
    (void)fp;
}

void vtu_offsets_begin(FILE *fp)
{
    (void)fp;
}

void vtu_offset_i(FILE *fp, int off)
{
    (void)fp;
    push_int(&g_ctx.offs, &g_ctx.n_offs, &g_ctx.c_offs, off);
}

void vtu_offsets_end(FILE *fp)
{
    (void)fp;
}

void vtu_types_begin(FILE *fp)
{
    (void)fp;
}

void vtu_type_i(FILE *fp, int t)
{
    (void)fp;
    push_int(&g_ctx.types, &g_ctx.n_types, &g_ctx.c_types, t);
}

void vtu_types_end(FILE *fp)
{
    (void)fp;
}

void vtu_cells_end(FILE *fp)
{
    int i, prev, len, j;
    fprintf(fp, "CELLS %d %d\n", g_ctx.n_cells, g_ctx.n_cells + g_ctx.n_conn);
    prev = 0;
    for (i = 0; i < g_ctx.n_cells; ++i) {
        len = g_ctx.offs[i] - prev;
        fprintf(fp, "%d", len);
        for (j = prev; j < g_ctx.offs[i]; ++j) {
            fprintf(fp, " %d", g_ctx.conn[j]);
        }
        fprintf(fp, "\n");
        prev = g_ctx.offs[i];
    }
    fprintf(fp, "CELL_TYPES %d\n", g_ctx.n_cells);
    for (i = 0; i < g_ctx.n_cells; ++i) {
        fprintf(fp, "%d\n", g_ctx.types[i]);
    }
}

void vtu_pointdata_begin(FILE *fp)
{
    g_ctx.in_point_data = 1;
    g_ctx.in_cell_data = 0;
    fprintf(fp, "POINT_DATA %d\n", g_ctx.n_points);
}

void vtu_pointdata_end(FILE *fp)
{
    (void)fp;
}

void vtu_celldata_begin(FILE *fp)
{
    g_ctx.in_point_data = 0;
    g_ctx.in_cell_data = 1;
    fprintf(fp, "CELL_DATA %d\n", g_ctx.n_cells);
}

void vtu_celldata_end(FILE *fp)
{
    (void)fp;
}

void vtu_array_f64_begin(FILE *fp, const char *name, int ncomp)
{
    if (ncomp == 3) {
        fprintf(fp, "VECTORS %s double\n", name);
    } else {
        fprintf(fp, "SCALARS %s double 1\n", name);
        fprintf(fp, "LOOKUP_TABLE default\n");
    }
}

void vtu_array_f64_end(FILE *fp)
{
    (void)fp;
}

void vtu_array_i32_begin(FILE *fp, const char *name, int ncomp)
{
    (void)ncomp;
    fprintf(fp, "SCALARS %s int 1\n", name);
    fprintf(fp, "LOOKUP_TABLE default\n");
}

void vtu_array_i32_end(FILE *fp)
{
    (void)fp;
}

void vtu_end(FILE *fp)
{
    if (!fp) {
        return;
    }
    free(g_ctx.conn);
    free(g_ctx.offs);
    free(g_ctx.types);
    memset(&g_ctx, 0, sizeof(g_ctx));
    fclose(fp);
}
