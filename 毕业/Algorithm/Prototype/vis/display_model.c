#include "display_model.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"

static void *zalloc(size_t n, size_t sz)
{
    void *p = calloc(n, sz);
    return p;
}

int dm_alloc(DisplayModel *dm)
{
    if (!dm) {
        return -1;
    }
    memset(dm, 0, sizeof(*dm));
    return 0;
}

void dm_free(DisplayModel *dm)
{
    if (!dm) {
        return;
    }
    free(dm->nx); free(dm->ny); free(dm->nz);
    free(dm->sx); free(dm->sy); free(dm->sz);
    free(dm->nux); free(dm->nuy); free(dm->nuz);
    free(dm->sux); free(dm->suy); free(dm->suz);
    free(dm->nu_mag); free(dm->su_mag);
    free(dm->nvx); free(dm->nvy); free(dm->nvz);
    free(dm->svx); free(dm->svy); free(dm->svz);
    free(dm->sfx); free(dm->sfy); free(dm->sfz);
    free(dm->nfx); free(dm->nfy); free(dm->nfz);
    free(dm->tet_n1); free(dm->tet_n2); free(dm->tet_n3); free(dm->tet_n4);
    free(dm->tet_region);
    free(dm->motion_mode); free(dm->sphere_region); free(dm->host_tet);
    free(dm->N1); free(dm->N2); free(dm->N3); free(dm->N4);
    free(dm->radius);
    free(dm->bond_a); free(dm->bond_b); free(dm->bond_active);
    free(dm->bond_fn); free(dm->bond_fs); free(dm->bond_kn); free(dm->bond_L0);
    memset(dm, 0, sizeof(*dm));
}

int dm_snapshot(DisplayModel *dm,
                const double *node_x0,
                const double *node_y0,
                const double *node_z0,
                const double *sphere_x0,
                const double *sphere_y0,
                const double *sphere_z0)
{
    int i;

    if (!dm) {
        return -1;
    }
    dm_free(dm);

    dm->n_node = node_num;
    dm->n_tet = tet_num;
    dm->n_sphere = sphere_num;
    dm->n_bond = bond_num;
    dm->pack_spacing = proto_pack_spacing;

    if (dm->n_node > 0) {
        dm->nx = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->ny = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nz = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nux = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nuy = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nuz = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nu_mag = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nvx = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nvy = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nvz = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nfx = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nfy = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        dm->nfz = (double *)zalloc((size_t)dm->n_node, sizeof(double));
        if (!dm->nx || !dm->ny || !dm->nz || !dm->nux || !dm->nuy || !dm->nuz ||
            !dm->nu_mag || !dm->nvx || !dm->nvy || !dm->nvz ||
            !dm->nfx || !dm->nfy || !dm->nfz) {
            dm_free(dm);
            return -1;
        }
        for (i = 0; i < dm->n_node; ++i) {
            double ux, uy, uz;
            dm->nx[i] = node_x[i];
            dm->ny[i] = node_y[i];
            dm->nz[i] = node_z[i];
            ux = node_x0 ? (node_x[i] - node_x0[i]) : 0.0;
            uy = node_y0 ? (node_y[i] - node_y0[i]) : 0.0;
            uz = node_z0 ? (node_z[i] - node_z0[i]) : 0.0;
            dm->nux[i] = ux;
            dm->nuy[i] = uy;
            dm->nuz[i] = uz;
            dm->nu_mag[i] = sqrt(ux * ux + uy * uy + uz * uz);
            dm->nvx[i] = node_vx[i];
            dm->nvy[i] = node_vy[i];
            dm->nvz[i] = node_vz[i];
            dm->nfx[i] = node_fx[i];
            dm->nfy[i] = node_fy[i];
            dm->nfz[i] = node_fz[i];
        }
    }

    if (dm->n_tet > 0) {
        dm->tet_n1 = (int *)zalloc((size_t)dm->n_tet, sizeof(int));
        dm->tet_n2 = (int *)zalloc((size_t)dm->n_tet, sizeof(int));
        dm->tet_n3 = (int *)zalloc((size_t)dm->n_tet, sizeof(int));
        dm->tet_n4 = (int *)zalloc((size_t)dm->n_tet, sizeof(int));
        dm->tet_region = (int *)zalloc((size_t)dm->n_tet, sizeof(int));
        if (!dm->tet_n1 || !dm->tet_n2 || !dm->tet_n3 || !dm->tet_n4 ||
            !dm->tet_region) {
            dm_free(dm);
            return -1;
        }
        for (i = 0; i < dm->n_tet; ++i) {
            dm->tet_n1[i] = tet_node1[i];
            dm->tet_n2[i] = tet_node2[i];
            dm->tet_n3[i] = tet_node3[i];
            dm->tet_n4[i] = tet_node4[i];
            dm->tet_region[i] = tet_region[i];
        }
    }

    if (dm->n_sphere > 0) {
        dm->sx = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sy = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sz = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sux = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->suy = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->suz = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->su_mag = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->svx = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->svy = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->svz = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sfx = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sfy = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->sfz = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->motion_mode = (int *)zalloc((size_t)dm->n_sphere, sizeof(int));
        dm->sphere_region = (int *)zalloc((size_t)dm->n_sphere, sizeof(int));
        dm->host_tet = (int *)zalloc((size_t)dm->n_sphere, sizeof(int));
        dm->N1 = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->N2 = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->N3 = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->N4 = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        dm->radius = (double *)zalloc((size_t)dm->n_sphere, sizeof(double));
        if (!dm->sx || !dm->sy || !dm->sz || !dm->sux || !dm->suy || !dm->suz ||
            !dm->su_mag || !dm->svx || !dm->svy || !dm->svz ||
            !dm->sfx || !dm->sfy || !dm->sfz || !dm->motion_mode ||
            !dm->sphere_region || !dm->host_tet || !dm->N1 || !dm->N2 ||
            !dm->N3 || !dm->N4 || !dm->radius) {
            dm_free(dm);
            return -1;
        }
        for (i = 0; i < dm->n_sphere; ++i) {
            double ux, uy, uz;
            dm->sx[i] = sphere_x[i];
            dm->sy[i] = sphere_y[i];
            dm->sz[i] = sphere_z[i];
            ux = sphere_x0 ? (sphere_x[i] - sphere_x0[i]) : 0.0;
            uy = sphere_y0 ? (sphere_y[i] - sphere_y0[i]) : 0.0;
            uz = sphere_z0 ? (sphere_z[i] - sphere_z0[i]) : 0.0;
            dm->sux[i] = ux;
            dm->suy[i] = uy;
            dm->suz[i] = uz;
            dm->su_mag[i] = sqrt(ux * ux + uy * uy + uz * uz);
            dm->svx[i] = sphere_vx[i];
            dm->svy[i] = sphere_vy[i];
            dm->svz[i] = sphere_vz[i];
            dm->sfx[i] = sphere_fx[i];
            dm->sfy[i] = sphere_fy[i];
            dm->sfz[i] = sphere_fz[i];
            dm->motion_mode[i] = sphere_motion_mode[i];
            dm->sphere_region[i] = sphere_region[i];
            dm->host_tet[i] = sphere_hostTet[i];
            dm->N1[i] = sphere_N1[i];
            dm->N2[i] = sphere_N2[i];
            dm->N3[i] = sphere_N3[i];
            dm->N4[i] = sphere_N4[i];
            dm->radius[i] = sphere_radius[i];
        }
    }

    if (dm->n_bond > 0) {
        dm->bond_a = (int *)zalloc((size_t)dm->n_bond, sizeof(int));
        dm->bond_b = (int *)zalloc((size_t)dm->n_bond, sizeof(int));
        dm->bond_active = (char *)zalloc((size_t)dm->n_bond, sizeof(char));
        dm->bond_fn = (double *)zalloc((size_t)dm->n_bond, sizeof(double));
        dm->bond_fs = (double *)zalloc((size_t)dm->n_bond, sizeof(double));
        dm->bond_kn = (double *)zalloc((size_t)dm->n_bond, sizeof(double));
        dm->bond_L0 = (double *)zalloc((size_t)dm->n_bond, sizeof(double));
        if (!dm->bond_a || !dm->bond_b || !dm->bond_active || !dm->bond_fn ||
            !dm->bond_fs || !dm->bond_kn || !dm->bond_L0) {
            dm_free(dm);
            return -1;
        }
        for (i = 0; i < dm->n_bond; ++i) {
            dm->bond_a[i] = bond_sphereA[i];
            dm->bond_b[i] = bond_sphereB[i];
            dm->bond_active[i] = bond_active[i];
            dm->bond_fn[i] = bond_fn[i];
            dm->bond_fs[i] = bond_fs[i];
            dm->bond_kn[i] = bond_kn[i];
            dm->bond_L0[i] = bond_L0[i];
        }
    }

    return 0;
}
