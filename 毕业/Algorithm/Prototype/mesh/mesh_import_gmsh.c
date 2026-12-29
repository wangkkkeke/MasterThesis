#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"

#define LINE_BUF 512

static int is_fem_physical(int phys_id, const int *ids, int n)
{
    int i;
    for (i = 0; i < n; ++i) {
        if (ids[i] == phys_id) return 1;
    }
    return 0;
}

/* Mark unique pre-compact node index in flag array (0/1). */
static void mark_node(int *flag, int n_nodes, int nid)
{
    if (nid >= 0 && nid < n_nodes)
        flag[nid] = 1;
}

/* Gmsh elm_type for boundary: 1=line2, 2=tri3, 3=quad4; also 15=point */
static int n_nodes_for_type(int elm_type)
{
    if (elm_type == 1) return 2;
    if (elm_type == 2) return 3;
    if (elm_type == 3) return 4;
    if (elm_type == 15) return 1;
    return 0;
}

int mesh_import_gmsh_with_bc(const char *path,
                             const int *fem_volume_ids, int n_vol_ids,
                             int *out_tet_physical_id,
                             int fixed_surf_id,
                             int *out_fixed, int max_fixed, int *n_fixed,
                             int tip_surf_id,
                             int *out_tip, int max_tip, int *n_tip)
{
    FILE *fp;
    char line[LINE_BUF];
    int n_gmsh_nodes = 0;
    int *node_map = NULL;
    int max_gmsh_id = 0;
    int n_kept_tet = 0, n_skipped_tet = 0, n_skipped_other = 0;
    int i;
    int *flag_fixed = NULL;
    int *flag_tip = NULL;

    if (n_fixed) *n_fixed = 0;
    if (n_tip) *n_tip = 0;

    fp = fopen(path, "r");
    if (!fp) {
        fprintf(stderr, "[MeshImport] cannot open '%s'\n", path);
        return -1;
    }

    node_num = 0;
    tet_num = 0;

    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "$Nodes", 6) == 0) {
            long pos_count;
            if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
            n_gmsh_nodes = atoi(line);
            if (n_gmsh_nodes <= 0 || n_gmsh_nodes > proto_cap_node) {
                fprintf(stderr, "[MeshImport] node count %d invalid or exceeds cap=%d\n",
                        n_gmsh_nodes, proto_cap_node);
                fclose(fp);
                return -1;
            }
            pos_count = ftell(fp);
            {
                int k;
                long id;
                double x, y, z;
                for (k = 0; k < n_gmsh_nodes; ++k) {
                    if (!fgets(line, sizeof(line), fp)) { fclose(fp); return -1; }
                    if (sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z) != 4) {
                        fprintf(stderr, "[MeshImport] malformed node line: %s", line);
                        fclose(fp);
                        return -1;
                    }
                    if ((int)id > max_gmsh_id) max_gmsh_id = (int)id;
                }
            }
            node_map = (int *)malloc(sizeof(int) * (size_t)(max_gmsh_id + 1));
            if (!node_map) { fclose(fp); return -1; }
            for (i = 0; i <= max_gmsh_id; ++i) node_map[i] = -1;

            fseek(fp, pos_count, SEEK_SET);
            {
                int k;
                long id;
                double x, y, z;
                for (k = 0; k < n_gmsh_nodes; ++k) {
                    int nid;
                    if (!fgets(line, sizeof(line), fp)) {
                        fclose(fp); free(node_map); return -1;
                    }
                    sscanf(line, "%ld %lf %lf %lf", &id, &x, &y, &z);
                    nid = node_num++;
                    node_x[nid] = x; node_y[nid] = y; node_z[nid] = z;
                    node_vx[nid] = node_vy[nid] = node_vz[nid] = 0.0;
                    node_fx[nid] = node_fy[nid] = node_fz[nid] = 0.0;
                    node_mass[nid] = 0.0;
                    node_map[id] = nid;
                }
            }
            if (fixed_surf_id > 0) {
                flag_fixed = (int *)calloc((size_t)node_num, sizeof(int));
                if (!flag_fixed) {
                    fclose(fp); free(node_map); return -1;
                }
            }
            if (tip_surf_id > 0) {
                flag_tip = (int *)calloc((size_t)node_num, sizeof(int));
                if (!flag_tip) {
                    free(flag_fixed);
                    fclose(fp); free(node_map); return -1;
                }
            }
        } else if (strncmp(line, "$Elements", 9) == 0) {
            int n_elem;
            if (!fgets(line, sizeof(line), fp)) {
                free(flag_fixed); free(flag_tip);
                fclose(fp); free(node_map); return -1;
            }
            n_elem = atoi(line);
            for (i = 0; i < n_elem; ++i) {
                int elm_id, elm_type, n_tags, phys_id, k;
                char *p, *tok;
                long node_ids[8];
                int nn;

                if (!fgets(line, sizeof(line), fp)) {
                    fprintf(stderr, "[MeshImport] unexpected EOF in $Elements\n");
                    free(flag_fixed); free(flag_tip);
                    fclose(fp); free(node_map); return -1;
                }
                p = line;
                tok = strtok(p, " \t\r\n");
                if (!tok) continue;
                elm_id = atoi(tok);
                tok = strtok(NULL, " \t\r\n"); if (!tok) continue; elm_type = atoi(tok);
                tok = strtok(NULL, " \t\r\n"); if (!tok) continue; n_tags = atoi(tok);
                phys_id = -1;
                for (k = 0; k < n_tags; ++k) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) break;
                    if (k == 0) phys_id = atoi(tok);
                }
                (void)elm_id;

                nn = n_nodes_for_type(elm_type);
                if (nn > 0 && nn <= 8) {
                    /* Surface / edge group → BC node marks */
                    for (k = 0; k < nn; ++k) {
                        tok = strtok(NULL, " \t\r\n");
                        if (!tok) break;
                        node_ids[k] = atol(tok);
                    }
                    if (k == nn) {
                        for (k = 0; k < nn; ++k) {
                            long gid = node_ids[k];
                            int lid;
                            if (gid < 0 || gid > max_gmsh_id) continue;
                            lid = node_map[gid];
                            if (lid < 0) continue;
                            if (flag_fixed && phys_id == fixed_surf_id)
                                mark_node(flag_fixed, node_num, lid);
                            if (flag_tip && phys_id == tip_surf_id)
                                mark_node(flag_tip, node_num, lid);
                        }
                    }
                    n_skipped_other++;
                    continue;
                }

                if (elm_type != 4) {
                    n_skipped_other++;
                    continue;
                }
                for (k = 0; k < 4; ++k) {
                    tok = strtok(NULL, " \t\r\n");
                    if (!tok) {
                        fprintf(stderr, "[MeshImport] malformed tet element line\n");
                        free(flag_fixed); free(flag_tip);
                        fclose(fp); free(node_map); return -1;
                    }
                    node_ids[k] = atol(tok);
                }

                if (!is_fem_physical(phys_id, fem_volume_ids, n_vol_ids)) {
                    n_skipped_tet++;
                    continue;
                }
                if (tet_num >= proto_cap_tet) {
                    fprintf(stderr, "[MeshImport] tet cap=%d exceeded\n", proto_cap_tet);
                    free(flag_fixed); free(flag_tip);
                    fclose(fp); free(node_map); return -1;
                }
                for (k = 0; k < 4; ++k) {
                    if (node_ids[k] < 0 || node_ids[k] > max_gmsh_id ||
                        node_map[node_ids[k]] < 0) {
                        fprintf(stderr, "[MeshImport] tet references unknown node id %ld\n",
                                node_ids[k]);
                        free(flag_fixed); free(flag_tip);
                        fclose(fp); free(node_map); return -1;
                    }
                }
                tet_node1[tet_num] = node_map[node_ids[0]];
                tet_node2[tet_num] = node_map[node_ids[1]];
                tet_node3[tet_num] = node_map[node_ids[2]];
                tet_node4[tet_num] = node_map[node_ids[3]];
                tet_region[tet_num] = REGION_FEM;
                if (out_tet_physical_id) out_tet_physical_id[tet_num] = phys_id;
                tet_num++;
                n_kept_tet++;
            }
        }
    }
    fclose(fp);
    free(node_map);
    node_map = NULL;

    /* Compact nodes to FEM-referenced + BC-marked (keep BC if not already kept). */
    {
        int *used = NULL;
        int *old2new = NULL;
        int n_new = 0, e, a, b, c, d, k;
        used = (int *)calloc((size_t)node_num, sizeof(int));
        old2new = (int *)malloc(sizeof(int) * (size_t)node_num);
        if (!used || !old2new) {
            free(used); free(old2new);
            free(flag_fixed); free(flag_tip);
            fprintf(stderr, "[MeshImport] OOM during node compact\n");
            return -1;
        }
        for (e = 0; e < tet_num; ++e) {
            used[tet_node1[e]] = 1;
            used[tet_node2[e]] = 1;
            used[tet_node3[e]] = 1;
            used[tet_node4[e]] = 1;
        }
        /* End faces already subset of volume nodes for a solid box; still safe. */
        if (flag_fixed) {
            for (k = 0; k < node_num; ++k)
                if (flag_fixed[k]) used[k] = 1;
        }
        if (flag_tip) {
            for (k = 0; k < node_num; ++k)
                if (flag_tip[k]) used[k] = 1;
        }
        for (k = 0; k < node_num; ++k) {
            if (!used[k]) {
                old2new[k] = -1;
                continue;
            }
            if (n_new != k) {
                node_x[n_new] = node_x[k];
                node_y[n_new] = node_y[k];
                node_z[n_new] = node_z[k];
                node_vx[n_new] = node_vx[k];
                node_vy[n_new] = node_vy[k];
                node_vz[n_new] = node_vz[k];
                node_fx[n_new] = node_fx[k];
                node_fy[n_new] = node_fy[k];
                node_fz[n_new] = node_fz[k];
                node_mass[n_new] = node_mass[k];
            }
            old2new[k] = n_new++;
        }
        for (e = 0; e < tet_num; ++e) {
            a = old2new[tet_node1[e]];
            b = old2new[tet_node2[e]];
            c = old2new[tet_node3[e]];
            d = old2new[tet_node4[e]];
            if (a < 0 || b < 0 || c < 0 || d < 0) {
                free(used); free(old2new);
                free(flag_fixed); free(flag_tip);
                fprintf(stderr, "[MeshImport] compact remap failed on tet %d\n", e);
                return -1;
            }
            tet_node1[e] = a;
            tet_node2[e] = b;
            tet_node3[e] = c;
            tet_node4[e] = d;
        }
        /* Export BC node lists after remap */
        if (flag_fixed && out_fixed && n_fixed && max_fixed > 0) {
            int nf = 0;
            for (k = 0; k < node_num; ++k) {
                int nnid;
                if (!flag_fixed[k]) continue;
                nnid = old2new[k];
                if (nnid < 0) continue;
                if (nf >= max_fixed) {
                    fprintf(stderr, "[MeshImport] fixed BC capacity %d exceeded\n",
                            max_fixed);
                    free(used); free(old2new);
                    free(flag_fixed); free(flag_tip);
                    return -1;
                }
                out_fixed[nf++] = nnid;
            }
            *n_fixed = nf;
        }
        if (flag_tip && out_tip && n_tip && max_tip > 0) {
            int nt = 0;
            for (k = 0; k < node_num; ++k) {
                int nnid;
                if (!flag_tip[k]) continue;
                nnid = old2new[k];
                if (nnid < 0) continue;
                if (nt >= max_tip) {
                    fprintf(stderr, "[MeshImport] tip BC capacity %d exceeded\n",
                            max_tip);
                    free(used); free(old2new);
                    free(flag_fixed); free(flag_tip);
                    return -1;
                }
                out_tip[nt++] = nnid;
            }
            *n_tip = nt;
        }
        printf("[MeshImport] node compact: %d -> %d (dropped orphans)\n",
               node_num, n_new);
        node_num = n_new;
        free(used);
        free(old2new);
    }
    free(flag_fixed);
    free(flag_tip);

    printf("[MeshImport] '%s': nodes=%d tets(FEM kept)=%d tets(non-FEM skipped)=%d "
           "elements(non-tet skipped)=%d fixed=%d tip=%d\n",
           path, node_num, n_kept_tet, n_skipped_tet, n_skipped_other,
           (n_fixed ? *n_fixed : 0), (n_tip ? *n_tip : 0));

    if (node_num <= 0 || tet_num <= 0) {
        fprintf(stderr, "[MeshImport] empty mesh after import (node_num=%d tet_num=%d)\n",
                node_num, tet_num);
        return -1;
    }
    if (fixed_surf_id > 0 && n_fixed && *n_fixed <= 0) {
        fprintf(stderr, "[MeshImport] fixed surface id=%d produced 0 nodes\n",
                fixed_surf_id);
        return -1;
    }
    if (tip_surf_id > 0 && n_tip && *n_tip <= 0) {
        fprintf(stderr, "[MeshImport] tip surface id=%d produced 0 nodes\n",
                tip_surf_id);
        return -1;
    }
    return 0;
}

int mesh_import_gmsh(const char *path, const int *fem_physical_ids, int n_fem_ids,
                     int *out_tet_physical_id)
{
    return mesh_import_gmsh_with_bc(path, fem_physical_ids, n_fem_ids,
                                    out_tet_physical_id,
                                    0, NULL, 0, NULL,
                                    0, NULL, 0, NULL);
}
