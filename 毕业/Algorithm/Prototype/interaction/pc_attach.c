#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_soa.h"
#include "pc_projection_attach.h"

/*
 * ADR027 Phase 4.1 — PC Projection Attachment implementation.
 * Independent of bond_* / bond_check_break.
 */

int proto_pc_projection_enable = 0; /* product default OFF */

int pc_attach_num = 0;
static int pc_attach_cap = 0;

int *pc_attach_sphere_id = 0;
int *pc_attach_tet_id = 0;
int *pc_attach_local_face = 0;
int *pc_attach_face_id = 0;
int *pc_attach_n0 = 0;
int *pc_attach_n1 = 0;
int *pc_attach_n2 = 0;
double *pc_attach_w0 = 0;
double *pc_attach_w1 = 0;
double *pc_attach_w2 = 0;
double *pc_attach_L0 = 0;
double *pc_attach_k = 0;
double *pc_attach_c = 0;
int *pc_attach_fail_mode = 0;
int *pc_attach_valid = 0;
double *pc_attach_bx = 0;
double *pc_attach_by = 0;
double *pc_attach_bz = 0;
double *pc_attach_fax = 0;
double *pc_attach_fay = 0;
double *pc_attach_faz = 0;

static void free_all(void)
{
    free(pc_attach_sphere_id); pc_attach_sphere_id = 0;
    free(pc_attach_tet_id); pc_attach_tet_id = 0;
    free(pc_attach_local_face); pc_attach_local_face = 0;
    free(pc_attach_face_id); pc_attach_face_id = 0;
    free(pc_attach_n0); pc_attach_n0 = 0;
    free(pc_attach_n1); pc_attach_n1 = 0;
    free(pc_attach_n2); pc_attach_n2 = 0;
    free(pc_attach_w0); pc_attach_w0 = 0;
    free(pc_attach_w1); pc_attach_w1 = 0;
    free(pc_attach_w2); pc_attach_w2 = 0;
    free(pc_attach_L0); pc_attach_L0 = 0;
    free(pc_attach_k); pc_attach_k = 0;
    free(pc_attach_c); pc_attach_c = 0;
    free(pc_attach_fail_mode); pc_attach_fail_mode = 0;
    free(pc_attach_valid); pc_attach_valid = 0;
    free(pc_attach_bx); pc_attach_bx = 0;
    free(pc_attach_by); pc_attach_by = 0;
    free(pc_attach_bz); pc_attach_bz = 0;
    free(pc_attach_fax); pc_attach_fax = 0;
    free(pc_attach_fay); pc_attach_fay = 0;
    free(pc_attach_faz); pc_attach_faz = 0;
    pc_attach_cap = 0;
    pc_attach_num = 0;
}

int pc_attach_init(int max_attach)
{
    if (max_attach <= 0)
        return -1;
    free_all();
    pc_attach_cap = max_attach;
#define A(T, name) name = (T *)calloc((size_t)max_attach, sizeof(T)); if (!name) { free_all(); return -1; }
    A(int, pc_attach_sphere_id);
    A(int, pc_attach_tet_id);
    A(int, pc_attach_local_face);
    A(int, pc_attach_face_id);
    A(int, pc_attach_n0);
    A(int, pc_attach_n1);
    A(int, pc_attach_n2);
    A(double, pc_attach_w0);
    A(double, pc_attach_w1);
    A(double, pc_attach_w2);
    A(double, pc_attach_L0);
    A(double, pc_attach_k);
    A(double, pc_attach_c);
    A(int, pc_attach_fail_mode);
    A(int, pc_attach_valid);
    A(double, pc_attach_bx);
    A(double, pc_attach_by);
    A(double, pc_attach_bz);
    A(double, pc_attach_fax);
    A(double, pc_attach_fay);
    A(double, pc_attach_faz);
#undef A
    pc_attach_num = 0;
    return 0;
}

void pc_attach_shutdown(void)
{
    free_all();
}

int pc_attach_clear(void)
{
    int i;
    if (pc_attach_cap <= 0)
        return -1;
    pc_attach_num = 0;
    for (i = 0; i < pc_attach_cap; ++i)
        pc_attach_valid[i] = 0;
    return 0;
}

int pc_attach_count(void)
{
    return pc_attach_num;
}

static double tri_area2(double ax, double ay, double az,
                        double bx, double by, double bz,
                        double cx, double cy, double cz)
{
    double ux = bx - ax, uy = by - ay, uz = bz - az;
    double vx = cx - ax, vy = cy - ay, vz = cz - az;
    double nx = uy * vz - uz * vy;
    double ny = uz * vx - ux * vz;
    double nz = ux * vy - uy * vx;
    return sqrt(nx * nx + ny * ny + nz * nz);
}

/* Project P onto triangle plane; area coords relative to (A,B,C). */
static int project_area_coords(double px, double py, double pz,
                               double ax, double ay, double az,
                               double bx, double by, double bz,
                               double cx, double cy, double cz,
                               double *w0, double *w1, double *w2,
                               double *qx, double *qy, double *qz)
{
    double ux = bx - ax, uy = by - ay, uz = bz - az;
    double vx = cx - ax, vy = cy - ay, vz = cz - az;
    double nx = uy * vz - uz * vy;
    double ny = uz * vx - ux * vz;
    double nz = ux * vy - uy * vx;
    double n2 = nx * nx + ny * ny + nz * nz;
    double apx, apy, apz, t;
    double area_abc, area_pbc, area_pca, area_pab;
    double wx, wy, wz;

    if (n2 < 1.0e-30)
        return -1;

    apx = px - ax; apy = py - ay; apz = pz - az;
    t = (nx * apx + ny * apy + nz * apz) / n2;
    wx = px - t * nx;
    wy = py - t * ny;
    wz = pz - t * nz;

    area_abc = tri_area2(ax, ay, az, bx, by, bz, cx, cy, cz);
    if (area_abc < 1.0e-30)
        return -1;
    area_pbc = tri_area2(wx, wy, wz, bx, by, bz, cx, cy, cz);
    area_pca = tri_area2(wx, wy, wz, cx, cy, cz, ax, ay, az);
    area_pab = tri_area2(wx, wy, wz, ax, ay, az, bx, by, bz);

    *w0 = area_pbc / area_abc;
    *w1 = area_pca / area_abc;
    *w2 = area_pab / area_abc;
    *qx = wx; *qy = wy; *qz = wz;

    /* Interior (allow tiny numerical slack) */
    if (*w0 < -1.0e-8 || *w1 < -1.0e-8 || *w2 < -1.0e-8)
        return -1;
    if (fabs(*w0 + *w1 + *w2 - 1.0) > 1.0e-6)
        return -1;
    return 0;
}

static void mapping_one(int i, double *bx, double *by, double *bz)
{
    int a = pc_attach_n0[i], b = pc_attach_n1[i], c = pc_attach_n2[i];
    double w0 = pc_attach_w0[i], w1 = pc_attach_w1[i], w2 = pc_attach_w2[i];
    *bx = w0 * node_x[a] + w1 * node_x[b] + w2 * node_x[c];
    *by = w0 * node_y[a] + w1 * node_y[b] + w2 * node_y[c];
    *bz = w0 * node_z[a] + w1 * node_z[b] + w2 * node_z[c];
}

int pc_attach_project_build(int sphere_id,
                            int n0, int n1, int n2,
                            int tet_id, int local_face, int face_id,
                            double stiffness_k, double damping_c)
{
    double w0, w1, w2, qx, qy, qz;
    double dx, dy, dz, L0;
    int i;

    if (pc_attach_cap <= 0 || pc_attach_num >= pc_attach_cap)
        return -1;
    if (sphere_id < 0 || sphere_id >= sphere_num)
        return -1;
    if (n0 < 0 || n1 < 0 || n2 < 0 || n0 >= node_num || n1 >= node_num || n2 >= node_num)
        return -1;
    if (n0 == n1 || n1 == n2 || n0 == n2)
        return -1;
    if (stiffness_k <= 0.0)
        return -1;

    if (project_area_coords(sphere_x[sphere_id], sphere_y[sphere_id], sphere_z[sphere_id],
                            node_x[n0], node_y[n0], node_z[n0],
                            node_x[n1], node_y[n1], node_z[n1],
                            node_x[n2], node_y[n2], node_z[n2],
                            &w0, &w1, &w2, &qx, &qy, &qz) != 0)
        return -1;

    dx = sphere_x[sphere_id] - qx;
    dy = sphere_y[sphere_id] - qy;
    dz = sphere_z[sphere_id] - qz;
    L0 = sqrt(dx * dx + dy * dy + dz * dz);

    i = pc_attach_num++;
    pc_attach_sphere_id[i] = sphere_id;
    pc_attach_tet_id[i] = tet_id;
    pc_attach_local_face[i] = local_face;
    pc_attach_face_id[i] = face_id;
    pc_attach_n0[i] = n0;
    pc_attach_n1[i] = n1;
    pc_attach_n2[i] = n2;
    pc_attach_w0[i] = w0;
    pc_attach_w1[i] = w1;
    pc_attach_w2[i] = w2;
    pc_attach_L0[i] = L0;
    pc_attach_k[i] = stiffness_k;
    pc_attach_c[i] = damping_c;
    pc_attach_fail_mode[i] = PC_ATTACH_FAIL_NEVER;
    pc_attach_valid[i] = 1;
    pc_attach_bx[i] = qx;
    pc_attach_by[i] = qy;
    pc_attach_bz[i] = qz;
    pc_attach_fax[i] = pc_attach_fay[i] = pc_attach_faz[i] = 0.0;
    return i;
}

int pc_attach_project_nearest(int sphere_id,
                              const int *face_n0,
                              const int *face_n1,
                              const int *face_n2,
                              int nface,
                              double stiffness_k, double damping_c)
{
    int f, best = -1;
    double best_d2 = 1.0e300;
    double w0, w1, w2, qx, qy, qz;

    if (!face_n0 || !face_n1 || !face_n2 || nface <= 0)
        return -1;
    if (sphere_id < 0 || sphere_id >= sphere_num)
        return -1;

    for (f = 0; f < nface; ++f) {
        int n0 = face_n0[f], n1 = face_n1[f], n2 = face_n2[f];
        double dx, dy, dz, d2;
        if (project_area_coords(sphere_x[sphere_id], sphere_y[sphere_id], sphere_z[sphere_id],
                                node_x[n0], node_y[n0], node_z[n0],
                                node_x[n1], node_y[n1], node_z[n1],
                                node_x[n2], node_y[n2], node_z[n2],
                                &w0, &w1, &w2, &qx, &qy, &qz) != 0)
            continue;
        dx = sphere_x[sphere_id] - qx;
        dy = sphere_y[sphere_id] - qy;
        dz = sphere_z[sphere_id] - qz;
        d2 = dx * dx + dy * dy + dz * dz;
        if (d2 < best_d2) {
            best_d2 = d2;
            best = f;
        }
    }
    if (best < 0)
        return -1;
    return pc_attach_project_build(sphere_id,
                                   face_n0[best], face_n1[best], face_n2[best],
                                   -1, -1, best,
                                   stiffness_k, damping_c);
}

int pc_attach_mapping_update(void)
{
    int i;
    for (i = 0; i < pc_attach_num; ++i) {
        if (!pc_attach_valid[i])
            continue;
        mapping_one(i, &pc_attach_bx[i], &pc_attach_by[i], &pc_attach_bz[i]);
    }
    return 0;
}

int pc_attach_apply_force(void)
{
    int i;
    for (i = 0; i < pc_attach_num; ++i) {
        int s, a, b, c;
        double bx, by, bz, bvx, bvy, bvz;
        double dx, dy, dz, dvx, dvy, dvz;
        double fx, fy, fz;
        double w0, w1, w2, k, c_damp;
        double L, L0, stretch;

        if (!pc_attach_valid[i])
            continue;
        /* NEVER: never deactivate here; OPTIONAL reserved (no-op) */
        if (pc_attach_fail_mode[i] != PC_ATTACH_FAIL_NEVER &&
            pc_attach_fail_mode[i] != PC_ATTACH_FAIL_OPTIONAL)
            continue;

        s = pc_attach_sphere_id[i];
        a = pc_attach_n0[i];
        b = pc_attach_n1[i];
        c = pc_attach_n2[i];
        w0 = pc_attach_w0[i];
        w1 = pc_attach_w1[i];
        w2 = pc_attach_w2[i];
        k = pc_attach_k[i];
        c_damp = pc_attach_c[i];

        mapping_one(i, &bx, &by, &bz);
        pc_attach_bx[i] = bx;
        pc_attach_by[i] = by;
        pc_attach_bz[i] = bz;

        bvx = w0 * node_vx[a] + w1 * node_vx[b] + w2 * node_vx[c];
        bvy = w0 * node_vy[a] + w1 * node_vy[b] + w2 * node_vy[c];
        bvz = w0 * node_vz[a] + w1 * node_vz[b] + w2 * node_vz[c];

        dx = sphere_x[s] - bx;
        dy = sphere_y[s] - by;
        dz = sphere_z[s] - bz;
        L = sqrt(dx * dx + dy * dy + dz * dz);
        L0 = pc_attach_L0[i];
        /* spring on vector (xA-xB); rest length L0 → force ~ -k*(L-L0) along n
         * Contract also allows F=-k(xA-xB); use stretch form for clear L0 use. */
        if (L > 1.0e-14) {
            stretch = (L - L0);
            fx = -k * stretch * (dx / L);
            fy = -k * stretch * (dy / L);
            fz = -k * stretch * (dz / L);
        } else {
            fx = fy = fz = 0.0;
        }

        dvx = sphere_vx[s] - bvx;
        dvy = sphere_vy[s] - bvy;
        dvz = sphere_vz[s] - bvz;
        fx -= c_damp * dvx;
        fy -= c_damp * dvy;
        fz -= c_damp * dvz;

        sphere_fx[s] += fx;
        sphere_fy[s] += fy;
        sphere_fz[s] += fz;

        /* Reaction on FEM nodes: -F distributed by area weights */
        node_fx[a] -= w0 * fx;
        node_fy[a] -= w0 * fy;
        node_fz[a] -= w0 * fz;
        node_fx[b] -= w1 * fx;
        node_fy[b] -= w1 * fy;
        node_fz[b] -= w1 * fz;
        node_fx[c] -= w2 * fx;
        node_fy[c] -= w2 * fy;
        node_fz[c] -= w2 * fz;

        pc_attach_fax[i] = fx;
        pc_attach_fay[i] = fy;
        pc_attach_faz[i] = fz;

        /* Explicit: NEVER path does not touch bond_active / bond_check_break */
        (void)pc_attach_fail_mode[i];
    }
    return 0;
}

int pc_attach_verify_never_broken(void)
{
    int i, n_never = 0;
    for (i = 0; i < pc_attach_num; ++i) {
        if (pc_attach_fail_mode[i] != PC_ATTACH_FAIL_NEVER)
            continue;
        n_never++;
        if (!pc_attach_valid[i])
            return -1;
    }
    return (n_never > 0) ? 0 : -1;
}

int pc_attach_get(int i, PcProjectionAttach *out)
{
    if (!out || i < 0 || i >= pc_attach_num)
        return -1;
    out->sphere_id = pc_attach_sphere_id[i];
    out->tet_id = pc_attach_tet_id[i];
    out->local_face = pc_attach_local_face[i];
    out->face_id = pc_attach_face_id[i];
    out->n0 = pc_attach_n0[i];
    out->n1 = pc_attach_n1[i];
    out->n2 = pc_attach_n2[i];
    out->w[0] = pc_attach_w0[i];
    out->w[1] = pc_attach_w1[i];
    out->w[2] = pc_attach_w2[i];
    out->L0 = pc_attach_L0[i];
    out->stiffness_k = pc_attach_k[i];
    out->damping_c = pc_attach_c[i];
    out->fail_mode = pc_attach_fail_mode[i];
    out->valid = pc_attach_valid[i];
    return 0;
}
