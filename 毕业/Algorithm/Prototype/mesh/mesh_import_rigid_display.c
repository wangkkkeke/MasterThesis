#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "rigid_display.h"

#define LINE_BUF 512

void rigid_display_clear(RigidDisplayMesh *m)
{
    if (!m) return;
    free(m->x0); free(m->y0); free(m->z0); free(m->node_phys);
    free(m->tet_n1); free(m->tet_n2); free(m->tet_n3); free(m->tet_n4);
    free(m->tet_phys);
    memset(m, 0, sizeof(*m));
}

static int phys_wanted(int phys_id, const int *ids, int n)
{
    int i;
    for (i = 0; i < n; ++i)
        if (ids[i] == phys_id) return 1;
    return 0;
}

int mesh_import_rigid_display(const char *path,
                              const int *phys_ids, int n_ids,
                              RigidDisplayMesh *out)
{
    FILE *fp;
    char line[LINE_BUF];
    int n_gmsh_nodes = 0, max_gmsh_id = 0, i;
    int *node_map = NULL;
    int *used = NULL;
    long *raw_id = NULL;
    double *rx = NULL, *ry = NULL, *rz = NULL;
    int n_kept = 0;
    int cap_tet = 0;

    if (!out) return -1;
    memset(out, 0, sizeof(*out));

    fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "[RigidDisplay] cannot open '%s'\n", path);
        return -1;
    }

    /* Pass 1: count kept tets + load all nodes into temp */
    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "$Nodes", 6) == 0) {
            long pos;
            int k;
            long id;
            double x, y, z;
            if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
            n_gmsh_nodes = atoi(line);
            pos = ftell(fp);
            for (k = 0; k < n_gmsh_nodes; ++k) {
                if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
                if (sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z) != 4) {
                    fclose(fp); return -1;
                }
                if ((int)id > max_gmsh_id) max_gmsh_id = (int)id;
            }
            node_map = (int *)malloc(sizeof(int) * (size_t)(max_gmsh_id + 1));
            raw_id = (long *)malloc(sizeof(long) * (size_t)n_gmsh_nodes);
            rx = (double *)malloc(sizeof(double) * (size_t)n_gmsh_nodes);
            ry = (double *)malloc(sizeof(double) * (size_t)n_gmsh_nodes);
            rz = (double *)malloc(sizeof(double) * (size_t)n_gmsh_nodes);
            used = (int *)calloc((size_t)(max_gmsh_id + 1), sizeof(int));
            if (!node_map || !raw_id || !rx || !ry || !rz || !used) {
                fclose(fp); free(node_map); free(raw_id); free(rx); free(ry); free(rz); free(used);
                return -1;
            }
            for (i = 0; i <= max_gmsh_id; ++i) node_map[i] = -1;
            fseek(fp, pos, SEEK_SET);
            for (k = 0; k < n_gmsh_nodes; ++k) {
                fgets(line, sizeof(line), fp);
                sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z);
                raw_id[k] = id;
                rx[k] = x; ry[k] = y; rz[k] = z;
                node_map[id] = k; /* temp: index into rx */
            }
        } else if (strncmp(line, "$Elements", 9) == 0) {
            int n_elem;
            if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
            n_elem = atoi(line);
            cap_tet = n_elem;
            out->tet_n1 = (int *)malloc(sizeof(int) * (size_t)cap_tet);
            out->tet_n2 = (int *)malloc(sizeof(int) * (size_t)cap_tet);
            out->tet_n3 = (int *)malloc(sizeof(int) * (size_t)cap_tet);
            out->tet_n4 = (int *)malloc(sizeof(int) * (size_t)cap_tet);
            out->tet_phys = (int *)malloc(sizeof(int) * (size_t)cap_tet);
            if (!out->tet_n1 || !out->tet_n2 || !out->tet_n3 ||
                !out->tet_n4 || !out->tet_phys) {
                fclose(fp); return -1;
            }
            for (i = 0; i < n_elem; ++i) {
                int elm_type, n_tags, phys_id = -1, k;
                char *tok;
                long nid[4];
                if (!fgets(line, sizeof(line), fp)) break;
                tok = strtok(line, " \t\r\n"); if (!tok) continue;
                tok = strtok(NULL, " \t\r\n"); if (!tok) continue; elm_type = atoi(tok);
                tok = strtok(NULL, " \t\r\n"); if (!tok) continue; n_tags = atoi(tok);
                for (k = 0; k < n_tags; ++k) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) break;
                    if (k == 0) phys_id = atoi(tok);
                }
                if (elm_type != 4) continue;
                for (k = 0; k < 4; ++k) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) break;
                    nid[k] = atol(tok);
                }
                if (!phys_wanted(phys_id, phys_ids, n_ids)) continue;
                if (nid[0] < 0 || nid[0] > max_gmsh_id || node_map[nid[0]] < 0) continue;
                out->tet_n1[n_kept] = (int)nid[0];
                out->tet_n2[n_kept] = (int)nid[1];
                out->tet_n3[n_kept] = (int)nid[2];
                out->tet_n4[n_kept] = (int)nid[3];
                out->tet_phys[n_kept] = phys_id;
                used[nid[0]] = used[nid[1]] = used[nid[2]] = used[nid[3]] = 1;
                n_kept++;
            }
        }
    }
    fclose(fp);

    /* Compact nodes */
    {
        int n_new = 0;
        int *old2new = (int *)malloc(sizeof(int) * (size_t)(max_gmsh_id + 1));
        if (!old2new) { rigid_display_clear(out); free(node_map); free(raw_id); free(rx); free(ry); free(rz); free(used); return -1; }
        for (i = 0; i <= max_gmsh_id; ++i) old2new[i] = -1;
        for (i = 1; i <= max_gmsh_id; ++i) {
            int k;
            if (!used[i]) continue;
            k = node_map[i];
            if (k < 0) continue;
            old2new[i] = n_new++;
        }
        out->node_num = n_new;
        out->x0 = (double *)malloc(sizeof(double) * (size_t)n_new);
        out->y0 = (double *)malloc(sizeof(double) * (size_t)n_new);
        out->z0 = (double *)malloc(sizeof(double) * (size_t)n_new);
        out->node_phys = (int *)calloc((size_t)n_new, sizeof(int));
        if (!out->x0 || !out->y0 || !out->z0 || !out->node_phys) {
            free(old2new); rigid_display_clear(out);
            free(node_map); free(raw_id); free(rx); free(ry); free(rz); free(used);
            return -1;
        }
        for (i = 1; i <= max_gmsh_id; ++i) {
            int k, nn;
            if (old2new[i] < 0) continue;
            k = node_map[i];
            nn = old2new[i];
            out->x0[nn] = rx[k];
            out->y0[nn] = ry[k];
            out->z0[nn] = rz[k];
        }
        for (i = 0; i < n_kept; ++i) {
            int a = old2new[out->tet_n1[i]];
            int b = old2new[out->tet_n2[i]];
            int c = old2new[out->tet_n3[i]];
            int d = old2new[out->tet_n4[i]];
            out->tet_n1[i] = a;
            out->tet_n2[i] = b;
            out->tet_n3[i] = c;
            out->tet_n4[i] = d;
            if (a >= 0 && out->node_phys[a] == 0) out->node_phys[a] = out->tet_phys[i];
            if (b >= 0 && out->node_phys[b] == 0) out->node_phys[b] = out->tet_phys[i];
            if (c >= 0 && out->node_phys[c] == 0) out->node_phys[c] = out->tet_phys[i];
            if (d >= 0 && out->node_phys[d] == 0) out->node_phys[d] = out->tet_phys[i];
        }
        out->tet_num = n_kept;
        free(old2new);
    }

    free(node_map); free(raw_id); free(rx); free(ry); free(rz); free(used);
    printf("[RigidDisplay] '%s': plate_nodes=%d plate_tets=%d\n",
           path, out->node_num, out->tet_num);
    return (out->node_num > 0 && out->tet_num > 0) ? 0 : -1;
}

int vtk_write_rigid_plates(const char *path, const RigidDisplayMesh *m,
                           double (*offset_by_phys)(int phys_id, void *ctx),
                           void *ctx)
{
    FILE *fp;
    int i;
    if (!path || !m || m->node_num <= 0 || m->tet_num <= 0) return -1;
    fp = fopen(path, "w");
    if (!fp) return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "Rigid plates (display only)\n");
    fprintf(fp, "ASCII\n");
    fprintf(fp, "DATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS %d double\n", m->node_num);
    for (i = 0; i < m->node_num; ++i) {
        double oy = 0.0;
        if (offset_by_phys)
            oy = offset_by_phys(m->node_phys[i], ctx);
        fprintf(fp, "%.8e %.8e %.8e\n",
                m->x0[i], m->y0[i] + oy, m->z0[i]);
    }
    fprintf(fp, "CELLS %d %d\n", m->tet_num, m->tet_num * 5);
    for (i = 0; i < m->tet_num; ++i)
        fprintf(fp, "4 %d %d %d %d\n",
                m->tet_n1[i], m->tet_n2[i], m->tet_n3[i], m->tet_n4[i]);
    fprintf(fp, "CELL_TYPES %d\n", m->tet_num);
    for (i = 0; i < m->tet_num; ++i) fprintf(fp, "10\n");
    fprintf(fp, "CELL_DATA %d\n", m->tet_num);
    fprintf(fp, "SCALARS physical_id int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < m->tet_num; ++i) fprintf(fp, "%d\n", m->tet_phys[i]);
    fprintf(fp, "SCALARS body_rigid int 1\nLOOKUP_TABLE default\n");
    for (i = 0; i < m->tet_num; ++i) fprintf(fp, "1\n");
    fclose(fp);
    printf("[VTK] wrote %s (rigid plates)\n", path);
    return 0;
}
