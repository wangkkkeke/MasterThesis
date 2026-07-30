#ifndef VIS_VTU_WRITE_H
#define VIS_VTU_WRITE_H

#include <stdio.h>

/* Minimal ASCII VTU helpers (Visualization-owned, not Solver). */

FILE *vtu_begin(const char *path, int n_points, int n_cells);
void vtu_points_begin(FILE *fp);
void vtu_point3(FILE *fp, double x, double y, double z);
void vtu_points_end(FILE *fp);

void vtu_cells_begin(FILE *fp);
void vtu_conn_begin(FILE *fp);
void vtu_conn_i(FILE *fp, int id);
void vtu_conn_end(FILE *fp);
void vtu_offsets_begin(FILE *fp);
void vtu_offset_i(FILE *fp, int off);
void vtu_offsets_end(FILE *fp);
void vtu_types_begin(FILE *fp);
void vtu_type_i(FILE *fp, int t);
void vtu_types_end(FILE *fp);
void vtu_cells_end(FILE *fp);

void vtu_pointdata_begin(FILE *fp);
void vtu_pointdata_end(FILE *fp);
void vtu_celldata_begin(FILE *fp);
void vtu_celldata_end(FILE *fp);

void vtu_array_f64_begin(FILE *fp, const char *name, int ncomp);
void vtu_array_f64_end(FILE *fp);
void vtu_array_i32_begin(FILE *fp, const char *name, int ncomp);
void vtu_array_i32_end(FILE *fp);

void vtu_end(FILE *fp);

#endif
