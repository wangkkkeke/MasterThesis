#include "vis_export.h"
#include "display_model.h"
#include "vtu_write.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"

#define VIS_MAX_FRAMES 64
#define VTK_TET 10
#define VTK_HEX 12
#define VTK_LINE 3
#define VTK_VERTEX 1

static char g_case[64];
static int g_ready;
static const double *g_nx0;
static const double *g_ny0;
static const double *g_nz0;
static double *g_sx0;
static double *g_sy0;
static double *g_sz0;
static int g_ns0;
static int g_frames[VIS_MAX_FRAMES];
static int g_nframes;

static void mkdir_p(const char *path)
{
#ifdef _WIN32
    char cmd[512];
    sprintf(cmd, "if not exist \"%s\" mkdir \"%s\"", path, path);
    system(cmd);
#else
    char cmd[512];
    snprintf(cmd, sizeof(cmd), "mkdir -p \"%s\"", path);
    system(cmd);
#endif
}

static void ensure_case_dirs(void)
{
    char base[256], sub[320];
#ifdef _WIN32
    sprintf(base, "Result\\%s", g_case);
#else
    snprintf(base, sizeof(base), "Result/%s", g_case);
#endif
    mkdir_p("Result");
    mkdir_p(base);
#ifdef _WIN32
    sprintf(sub, "%s\\mesh", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\physical", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\hybrid", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\debug", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\curve", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\log", base);
    mkdir_p(sub);
    sprintf(sub, "%s\\fig", base);
    mkdir_p(sub);
#else
    snprintf(sub, sizeof(sub), "%s/mesh", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/physical", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/hybrid", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/debug", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/curve", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/log", base);
    mkdir_p(sub);
    snprintf(sub, sizeof(sub), "%s/fig", base);
    mkdir_p(sub);
#endif
}

static void path_step(char *out, size_t n, int step, const char *view,
                      const char *prefix)
{
#ifdef _WIN32
    (void)n;
    sprintf(out, "Result/%s/%s/%s_%06d.vtk", g_case, view, prefix, step);
#else
    snprintf(out, n, "Result/%s/%s/%s_%06d.vtk", g_case, view, prefix, step);
#endif
}

static int bond_pair_type_dm(const DisplayModel *dm, int a, int b)
{
    int ma = dm->motion_mode[a];
    int mb = dm->motion_mode[b];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) {
        return 0;
    }
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) {
        return 1;
    }
    if (ma == MOTION_FREE && mb == MOTION_FREE) {
        return 2;
    }
    return -1;
}

static int write_pvd_series(const char *pvd_name, const char *rel_pattern)
{
    char path[256];
    FILE *fp;
    int k;
#ifdef _WIN32
    sprintf(path, "Result/%s/%s", g_case, pvd_name);
#else
    snprintf(path, sizeof(path), "Result/%s/%s", g_case, pvd_name);
#endif
    fp = fopen(path, "w");
    if (!fp) {
        return -1;
    }
    fprintf(fp, "<?xml version=\"1.0\"?>\n");
    fprintf(fp, "<VTKFile type=\"Collection\" version=\"0.1\">\n");
    fprintf(fp, "  <Collection>\n");
    for (k = 0; k < g_nframes; ++k) {
        char file[256];
#ifdef _WIN32
        sprintf(file, rel_pattern, g_frames[k]);
#else
        snprintf(file, sizeof(file), rel_pattern, g_frames[k]);
#endif
        fprintf(fp,
                "    <DataSet timestep=\"%d\" group=\"\" part=\"0\" "
                "file=\"%s\"/>\n",
                g_frames[k], file);
    }
    fprintf(fp, "  </Collection>\n");
    fprintf(fp, "</VTKFile>\n");
    fclose(fp);
    return 0;
}

static void rewrite_all_pvd(const VisualizationConfig *cfg)
{
    if (cfg->enable_mesh) {
        write_pvd_series("mesh_tet.pvd", "mesh/tet_%06d.vtk");
        write_pvd_series("mesh_sphere.pvd", "mesh/sphere_%06d.vtk");
        write_pvd_series("mesh_bond.pvd", "mesh/bond_%06d.vtk");
    }
    if (cfg->enable_physical) {
        write_pvd_series("physical.pvd", "physical/physical_%06d.vtk");
    }
    if (cfg->enable_hybrid) {
        write_pvd_series("hybrid.pvd", "hybrid/hybrid_%06d.vtk");
    }
    if (cfg->enable_debug) {
        write_pvd_series("debug_host.pvd", "debug/host_%06d.vtk");
        write_pvd_series("debug_ni.pvd", "debug/ni_%06d.vtk");
        write_pvd_series("debug_mapping.pvd", "debug/mapping_%06d.vtk");
    }
}

static int export_mesh_tet(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off;
    path_step(path, sizeof(path), step, "mesh", "tet");
    fp = vtu_begin(path, dm->n_node, dm->n_tet);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_node; ++i) {
        vtu_point3(fp, dm->nx[i], dm->ny[i], dm->nz[i]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_tet; ++i) {
        vtu_conn_i(fp, dm->tet_n1[i]);
        vtu_conn_i(fp, dm->tet_n2[i]);
        vtu_conn_i(fp, dm->tet_n3[i]);
        vtu_conn_i(fp, dm->tet_n4[i]);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < dm->n_tet; ++i) {
        off += 4;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < dm->n_tet; ++i) {
        vtu_type_i(fp, VTK_TET);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);

    vtu_pointdata_begin(fp);
    vtu_array_f64_begin(fp, "displacement", 3);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", dm->nux[i], dm->nuy[i], dm->nuz[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "u_mag", 1);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e\n", dm->nu_mag[i]);
    }
    vtu_array_f64_end(fp);
    vtu_pointdata_end(fp);

    vtu_celldata_begin(fp);
    vtu_array_i32_begin(fp, "tet_region", 1);
    for (i = 0; i < dm->n_tet; ++i) {
        fprintf(fp, "%d\n", dm->tet_region[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "tet_id", 1);
    for (i = 0; i < dm->n_tet; ++i) {
        fprintf(fp, "%d\n", i);
    }
    vtu_array_i32_end(fp);
    vtu_celldata_end(fp);
    vtu_end(fp);
    return 0;
}

static int export_mesh_sphere(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off;
    path_step(path, sizeof(path), step, "mesh", "sphere");
    fp = vtu_begin(path, dm->n_sphere, dm->n_sphere);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_point3(fp, dm->sx[i], dm->sy[i], dm->sz[i]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_conn_i(fp, i);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < dm->n_sphere; ++i) {
        off += 1;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_type_i(fp, VTK_VERTEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);

    vtu_pointdata_begin(fp);
    vtu_array_f64_begin(fp, "displacement", 3);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", dm->sux[i], dm->suy[i], dm->suz[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "u_mag", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->su_mag[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "radius", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->radius[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_i32_begin(fp, "motion_mode", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->motion_mode[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "hostTet", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->host_tet[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "sphere_id", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", i);
    }
    vtu_array_i32_end(fp);
    vtu_pointdata_end(fp);
    vtu_end(fp);
    return 0;
}

static int export_mesh_bond(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off;
    path_step(path, sizeof(path), step, "mesh", "bond");
    fp = vtu_begin(path, dm->n_sphere, dm->n_bond);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_point3(fp, dm->sx[i], dm->sy[i], dm->sz[i]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_bond; ++i) {
        vtu_conn_i(fp, dm->bond_a[i]);
        vtu_conn_i(fp, dm->bond_b[i]);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < dm->n_bond; ++i) {
        off += 2;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < dm->n_bond; ++i) {
        vtu_type_i(fp, VTK_LINE);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);

    vtu_celldata_begin(fp);
    vtu_array_i32_begin(fp, "bond_id", 1);
    for (i = 0; i < dm->n_bond; ++i) {
        fprintf(fp, "%d\n", i);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "bond_active", 1);
    for (i = 0; i < dm->n_bond; ++i) {
        fprintf(fp, "%d\n", (int)dm->bond_active[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "bond_pair_type", 1);
    for (i = 0; i < dm->n_bond; ++i) {
        fprintf(fp, "%d\n",
                bond_pair_type_dm(dm, dm->bond_a[i], dm->bond_b[i]));
    }
    vtu_array_i32_end(fp);
    vtu_array_f64_begin(fp, "bond_fn", 1);
    for (i = 0; i < dm->n_bond; ++i) {
        fprintf(fp, "%.8e\n", dm->bond_fn[i]);
    }
    vtu_array_f64_end(fp);
    vtu_celldata_end(fp);
    vtu_end(fp);
    return 0;
}

/* Physical V1: FEM tets + DEM free-particle Hex blocks (no surface recon). */
static int export_physical(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, n_fem = 0, n_free = 0, n_pts, n_cells, off, base;
    double h;

    for (i = 0; i < dm->n_tet; ++i) {
        if (dm->tet_region[i] == REGION_FEM) {
            n_fem++;
        }
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        if (dm->motion_mode[i] == MOTION_FREE) {
            n_free++;
        }
    }
    n_pts = dm->n_node + n_free * 8;
    n_cells = n_fem + n_free;
    h = 0.5 * (dm->pack_spacing > 0.0 ? dm->pack_spacing : 0.005);

    path_step(path, sizeof(path), step, "physical", "physical");
    fp = vtu_begin(path, n_pts, n_cells);
    if (!fp) {
        return -1;
    }

    vtu_points_begin(fp);
    for (i = 0; i < dm->n_node; ++i) {
        vtu_point3(fp, dm->nx[i], dm->ny[i], dm->nz[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        double cx, cy, cz;
        if (dm->motion_mode[i] != MOTION_FREE) {
            continue;
        }
        cx = dm->sx[i];
        cy = dm->sy[i];
        cz = dm->sz[i];
        /* VTK hex local order */
        vtu_point3(fp, cx - h, cy - h, cz - h);
        vtu_point3(fp, cx + h, cy - h, cz - h);
        vtu_point3(fp, cx + h, cy + h, cz - h);
        vtu_point3(fp, cx - h, cy + h, cz - h);
        vtu_point3(fp, cx - h, cy - h, cz + h);
        vtu_point3(fp, cx + h, cy - h, cz + h);
        vtu_point3(fp, cx + h, cy + h, cz + h);
        vtu_point3(fp, cx - h, cy + h, cz + h);
    }
    vtu_points_end(fp);

    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_tet; ++i) {
        if (dm->tet_region[i] != REGION_FEM) {
            continue;
        }
        vtu_conn_i(fp, dm->tet_n1[i]);
        vtu_conn_i(fp, dm->tet_n2[i]);
        vtu_conn_i(fp, dm->tet_n3[i]);
        vtu_conn_i(fp, dm->tet_n4[i]);
    }
    base = dm->n_node;
    for (i = 0; i < dm->n_sphere; ++i) {
        int b;
        if (dm->motion_mode[i] != MOTION_FREE) {
            continue;
        }
        b = base;
        vtu_conn_i(fp, b + 0);
        vtu_conn_i(fp, b + 1);
        vtu_conn_i(fp, b + 2);
        vtu_conn_i(fp, b + 3);
        vtu_conn_i(fp, b + 4);
        vtu_conn_i(fp, b + 5);
        vtu_conn_i(fp, b + 6);
        vtu_conn_i(fp, b + 7);
        base += 8;
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < n_fem; ++i) {
        off += 4;
        vtu_offset_i(fp, off);
    }
    for (i = 0; i < n_free; ++i) {
        off += 8;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < n_fem; ++i) {
        vtu_type_i(fp, VTK_TET);
    }
    for (i = 0; i < n_free; ++i) {
        vtu_type_i(fp, VTK_HEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);

    vtu_pointdata_begin(fp);
    vtu_array_f64_begin(fp, "displacement", 3);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", dm->nux[i], dm->nuy[i], dm->nuz[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        int k;
        if (dm->motion_mode[i] != MOTION_FREE) {
            continue;
        }
        for (k = 0; k < 8; ++k) {
            fprintf(fp, "%.8e %.8e %.8e\n",
                    dm->sux[i], dm->suy[i], dm->suz[i]);
        }
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "u_mag", 1);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e\n", dm->nu_mag[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        int k;
        if (dm->motion_mode[i] != MOTION_FREE) {
            continue;
        }
        for (k = 0; k < 8; ++k) {
            fprintf(fp, "%.8e\n", dm->su_mag[i]);
        }
    }
    vtu_array_f64_end(fp);
    vtu_pointdata_end(fp);

    vtu_celldata_begin(fp);
    vtu_array_i32_begin(fp, "region", 1);
    for (i = 0; i < n_fem; ++i) {
        fprintf(fp, "%d\n", REGION_FEM);
    }
    for (i = 0; i < n_free; ++i) {
        fprintf(fp, "%d\n", REGION_DEM);
    }
    vtu_array_i32_end(fp);
    vtu_celldata_end(fp);
    vtu_end(fp);
    return 0;
}

/* Hybrid: FEM tets + all spheres as vertices (bonds omitted by default). */
static int export_hybrid(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, n_pts, n_cells, off, n_fem = 0;

    for (i = 0; i < dm->n_tet; ++i) {
        if (dm->tet_region[i] == REGION_FEM) {
            n_fem++;
        }
    }
    n_pts = dm->n_node + dm->n_sphere;
    n_cells = n_fem + dm->n_sphere;

    path_step(path, sizeof(path), step, "hybrid", "hybrid");
    fp = vtu_begin(path, n_pts, n_cells);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_node; ++i) {
        vtu_point3(fp, dm->nx[i], dm->ny[i], dm->nz[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_point3(fp, dm->sx[i], dm->sy[i], dm->sz[i]);
    }
    vtu_points_end(fp);

    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_tet; ++i) {
        if (dm->tet_region[i] != REGION_FEM) {
            continue;
        }
        vtu_conn_i(fp, dm->tet_n1[i]);
        vtu_conn_i(fp, dm->tet_n2[i]);
        vtu_conn_i(fp, dm->tet_n3[i]);
        vtu_conn_i(fp, dm->tet_n4[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_conn_i(fp, dm->n_node + i);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < n_fem; ++i) {
        off += 4;
        vtu_offset_i(fp, off);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        off += 1;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < n_fem; ++i) {
        vtu_type_i(fp, VTK_TET);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_type_i(fp, VTK_VERTEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);

    vtu_pointdata_begin(fp);
    vtu_array_f64_begin(fp, "displacement", 3);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", dm->nux[i], dm->nuy[i], dm->nuz[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e %.8e %.8e\n", dm->sux[i], dm->suy[i], dm->suz[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "u_mag", 1);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "%.8e\n", dm->nu_mag[i]);
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->su_mag[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_i32_begin(fp, "entity", 1); /* 0=node 1=sphere */
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "0\n");
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "1\n");
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "motion_mode", 1);
    for (i = 0; i < dm->n_node; ++i) {
        fprintf(fp, "-1\n");
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->motion_mode[i]);
    }
    vtu_array_i32_end(fp);
    vtu_pointdata_end(fp);

    vtu_celldata_begin(fp);
    vtu_array_i32_begin(fp, "cell_kind", 1); /* 0=tet 1=sphere */
    for (i = 0; i < n_fem; ++i) {
        fprintf(fp, "0\n");
    }
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "1\n");
    }
    vtu_array_i32_end(fp);
    vtu_celldata_end(fp);
    vtu_end(fp);
    return 0;
}

static int export_debug_host(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off;
    path_step(path, sizeof(path), step, "debug", "host");
    fp = vtu_begin(path, dm->n_sphere, dm->n_sphere);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_point3(fp, dm->sx[i], dm->sy[i], dm->sz[i]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_conn_i(fp, i);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < dm->n_sphere; ++i) {
        off += 1;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_type_i(fp, VTK_VERTEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);
    vtu_pointdata_begin(fp);
    vtu_array_i32_begin(fp, "hostTet", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->host_tet[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "motion_mode", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->motion_mode[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "region", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->sphere_region[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "sphere_id", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", i);
    }
    vtu_array_i32_end(fp);
    vtu_pointdata_end(fp);
    vtu_end(fp);
    return 0;
}

static int export_debug_ni(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off;
    path_step(path, sizeof(path), step, "debug", "ni");
    fp = vtu_begin(path, dm->n_sphere, dm->n_sphere);
    if (!fp) {
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_point3(fp, dm->sx[i], dm->sy[i], dm->sz[i]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_conn_i(fp, i);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < dm->n_sphere; ++i) {
        off += 1;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < dm->n_sphere; ++i) {
        vtu_type_i(fp, VTK_VERTEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);
    vtu_pointdata_begin(fp);
    vtu_array_f64_begin(fp, "N1", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->N1[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "N2", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->N2[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "N3", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->N3[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_f64_begin(fp, "N4", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%.8e\n", dm->N4[i]);
    }
    vtu_array_f64_end(fp);
    vtu_array_i32_begin(fp, "hostTet", 1);
    for (i = 0; i < dm->n_sphere; ++i) {
        fprintf(fp, "%d\n", dm->host_tet[i]);
    }
    vtu_array_i32_end(fp);
    vtu_pointdata_end(fp);
    vtu_end(fp);
    return 0;
}

static int export_debug_mapping(const DisplayModel *dm, int step)
{
    char path[320];
    FILE *fp;
    int i, off, n_proxy = 0, *map = 0, p;

    for (i = 0; i < dm->n_sphere; ++i) {
        if (dm->motion_mode[i] == MOTION_PROXY) {
            n_proxy++;
        }
    }
    map = (int *)malloc(sizeof(int) * (size_t)(n_proxy > 0 ? n_proxy : 1));
    if (!map) {
        return -1;
    }
    p = 0;
    for (i = 0; i < dm->n_sphere; ++i) {
        if (dm->motion_mode[i] == MOTION_PROXY) {
            map[p++] = i;
        }
    }

    path_step(path, sizeof(path), step, "debug", "mapping");
    fp = vtu_begin(path, n_proxy, n_proxy);
    if (!fp) {
        free(map);
        return -1;
    }
    vtu_points_begin(fp);
    for (i = 0; i < n_proxy; ++i) {
        int s = map[i];
        vtu_point3(fp, dm->sx[s], dm->sy[s], dm->sz[s]);
    }
    vtu_points_end(fp);
    vtu_cells_begin(fp);
    vtu_conn_begin(fp);
    for (i = 0; i < n_proxy; ++i) {
        vtu_conn_i(fp, i);
    }
    vtu_conn_end(fp);
    vtu_offsets_begin(fp);
    off = 0;
    for (i = 0; i < n_proxy; ++i) {
        off += 1;
        vtu_offset_i(fp, off);
    }
    vtu_offsets_end(fp);
    vtu_types_begin(fp);
    for (i = 0; i < n_proxy; ++i) {
        vtu_type_i(fp, VTK_VERTEX);
    }
    vtu_types_end(fp);
    vtu_cells_end(fp);
    vtu_pointdata_begin(fp);
    vtu_array_i32_begin(fp, "proxy_id", 1);
    for (i = 0; i < n_proxy; ++i) {
        fprintf(fp, "%d\n", map[i]);
    }
    vtu_array_i32_end(fp);
    vtu_array_i32_begin(fp, "hostTet", 1);
    for (i = 0; i < n_proxy; ++i) {
        fprintf(fp, "%d\n", dm->host_tet[map[i]]);
    }
    vtu_array_i32_end(fp);
    vtu_array_f64_begin(fp, "force", 3);
    for (i = 0; i < n_proxy; ++i) {
        int s = map[i];
        fprintf(fp, "%.8e %.8e %.8e\n", dm->sfx[s], dm->sfy[s], dm->sfz[s]);
    }
    vtu_array_f64_end(fp);
    vtu_pointdata_end(fp);
    vtu_end(fp);
    free(map);
    return 0;
}

void vis_config_default(VisualizationConfig *cfg)
{
    if (!cfg) {
        return;
    }
    cfg->enable_mesh = 1;
    cfg->enable_physical = 1;
    cfg->enable_hybrid = 1;
    cfg->enable_debug = 0;
}

int vis_begin(const char *case_name,
              const double *node_x0,
              const double *node_y0,
              const double *node_z0)
{
    int i;
    if (!case_name || !case_name[0]) {
        return -1;
    }
    vis_end();
    strncpy(g_case, case_name, sizeof(g_case) - 1);
    g_case[sizeof(g_case) - 1] = '\0';
    g_nx0 = node_x0;
    g_ny0 = node_y0;
    g_nz0 = node_z0;
    g_nframes = 0;
    g_ns0 = sphere_num;
    if (g_ns0 > 0) {
        g_sx0 = (double *)malloc(sizeof(double) * (size_t)g_ns0);
        g_sy0 = (double *)malloc(sizeof(double) * (size_t)g_ns0);
        g_sz0 = (double *)malloc(sizeof(double) * (size_t)g_ns0);
        if (!g_sx0 || !g_sy0 || !g_sz0) {
            vis_end();
            return -1;
        }
        for (i = 0; i < g_ns0; ++i) {
            g_sx0[i] = sphere_x[i];
            g_sy0[i] = sphere_y[i];
            g_sz0[i] = sphere_z[i];
        }
    }
    g_ready = 1;
    printf("[VIS] begin case=%s spheres_ref=%d\n", g_case, g_ns0);
    return 0;
}

void vis_end(void)
{
    free(g_sx0);
    free(g_sy0);
    free(g_sz0);
    g_sx0 = g_sy0 = g_sz0 = NULL;
    g_ns0 = 0;
    g_nx0 = g_ny0 = g_nz0 = NULL;
    g_case[0] = '\0';
    g_nframes = 0;
    g_ready = 0;
}

int view_export(int step, const VisualizationConfig *cfg)
{
    VisualizationConfig local;
    DisplayModel dm;
    int rc = 0;
    int already = 0;
    int k;

    if (!g_ready) {
        fprintf(stderr, "[VIS] view_export before vis_begin\n");
        return -1;
    }
    if (!cfg) {
        vis_config_default(&local);
        cfg = &local;
    }

    ensure_case_dirs();
    dm_alloc(&dm);
    if (dm_snapshot(&dm, g_nx0, g_ny0, g_nz0, g_sx0, g_sy0, g_sz0) != 0) {
        return -1;
    }

    if (cfg->enable_mesh) {
        rc |= export_mesh_tet(&dm, step);
        rc |= export_mesh_sphere(&dm, step);
        rc |= export_mesh_bond(&dm, step);
    }
    if (cfg->enable_physical) {
        rc |= export_physical(&dm, step);
    }
    if (cfg->enable_hybrid) {
        rc |= export_hybrid(&dm, step);
    }
    if (cfg->enable_debug) {
        rc |= export_debug_host(&dm, step);
        rc |= export_debug_ni(&dm, step);
        rc |= export_debug_mapping(&dm, step);
    }

    for (k = 0; k < g_nframes; ++k) {
        if (g_frames[k] == step) {
            already = 1;
            break;
        }
    }
    if (!already && g_nframes < VIS_MAX_FRAMES) {
        g_frames[g_nframes++] = step;
    }
    rewrite_all_pvd(cfg);

    dm_free(&dm);
    printf("[VIS] step=%04d mesh=%d physical=%d hybrid=%d debug=%d\n",
           step, cfg->enable_mesh, cfg->enable_physical,
           cfg->enable_hybrid, cfg->enable_debug);
    return rc;
}
