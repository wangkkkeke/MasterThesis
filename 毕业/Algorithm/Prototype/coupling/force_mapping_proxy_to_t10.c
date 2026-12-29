#include <stdio.h>

#include "proto_api.h"
#include "fem_t10.h"
#include "force_mapping_proxy_to_t10.h"

/*
 * Independent of T4 mapping path.
 * FEM kinematics / force return on all 10 tet nodes:
 *   N_a(L) from fem_t10_shape_N; Fi += N_i * Reaction.
 * sphere_N1..N4 store barycentric L1..L4 (same SOA fields as T4).
 */

static void L_from_sphere(int s, double L[4])
{
    L[0] = sphere_N1[s];
    L[1] = sphere_N2[s];
    L[2] = sphere_N3[s];
    L[3] = sphere_N4[s];
}

int fem_t10_refresh_proxy_barycentric(void)
{
    int s, e, n_found = 0, n_proxy = 0;
    int ntet = fem_t10_ntet();

    if (ntet <= 0) return -1;

    for (s = 0; s < sphere_num; ++s) {
        int found = 0;
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        n_proxy++;
        sphere_hostTet[s] = -1;
        sphere_N1[s] = sphere_N2[s] = sphere_N3[s] = sphere_N4[s] = 0.0;

        for (e = 0; e < ntet; ++e) {
            int nid[10];
            double n1, n2, n3, n4;
            if (fem_t10_tet_nodes(e, nid) != 0) continue;
            if (!point_in_tet(sphere_x[s], sphere_y[s], sphere_z[s],
                              node_x[nid[0]], node_y[nid[0]], node_z[nid[0]],
                              node_x[nid[1]], node_y[nid[1]], node_z[nid[1]],
                              node_x[nid[2]], node_y[nid[2]], node_z[nid[2]],
                              node_x[nid[3]], node_y[nid[3]], node_z[nid[3]]))
                continue;
            barycentric(sphere_x[s], sphere_y[s], sphere_z[s],
                        node_x[nid[0]], node_y[nid[0]], node_z[nid[0]],
                        node_x[nid[1]], node_y[nid[1]], node_z[nid[1]],
                        node_x[nid[2]], node_y[nid[2]], node_z[nid[2]],
                        node_x[nid[3]], node_y[nid[3]], node_z[nid[3]],
                        &n1, &n2, &n3, &n4);
            sphere_hostTet[s] = e;
            sphere_N1[s] = n1;
            sphere_N2[s] = n2;
            sphere_N3[s] = n3;
            sphere_N4[s] = n4;
            found = 1;
            n_found++;
            break;
        }
        if (!found)
            fprintf(stderr, "[T10Map] refresh: proxy %d has no host\n", s);
    }
    printf("[T10Map] refresh_proxy_barycentric: found=%d / proxy=%d ntet=%d\n",
           n_found, n_proxy, ntet);
    return (n_found == n_proxy) ? 0 : -1;
}

void proxy_update_t10(void)
{
    int s;

    for (s = 0; s < sphere_num; ++s) {
        int t, a, nid[10];
        double L[4], N[10];
        double px, py, pz, vx, vy, vz, ax, ay, az;

        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) {
            fprintf(stderr, "[T10Map] proxy_update: invalid hostTet for %d\n", s);
            continue;
        }
        L_from_sphere(s, L);
        fem_t10_shape_N(L, N);

        px = py = pz = 0.0;
        vx = vy = vz = 0.0;
        ax = ay = az = 0.0;
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            double w = N[a];
            px += w * node_x[p];
            py += w * node_y[p];
            pz += w * node_z[p];
            vx += w * node_vx[p];
            vy += w * node_vy[p];
            vz += w * node_vz[p];
            ax += w * node_ax[p];
            ay += w * node_ay[p];
            az += w * node_az[p];
        }
        sphere_x[s] = px;
        sphere_y[s] = py;
        sphere_z[s] = pz;
        sphere_vx[s] = vx;
        sphere_vy[s] = vy;
        sphere_vz[s] = vz;
        sphere_ax[s] = ax;
        sphere_ay[s] = ay;
        sphere_az[s] = az;
    }
}

void force_mapping_proxy_to_t10(void)
{
    int s;

    for (s = 0; s < sphere_num; ++s) {
        int t, a, nid[10];
        double L[4], N[10];
        double rx, ry, rz;

        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || fem_t10_tet_nodes(t, nid) != 0) {
            fprintf(stderr, "[T10Map] mapping: invalid hostTet for %d\n", s);
            continue;
        }
        L_from_sphere(s, L);
        fem_t10_shape_N(L, N);

        rx = sphere_fx[s];
        ry = sphere_fy[s];
        rz = sphere_fz[s];
        for (a = 0; a < 10; ++a) {
            int p = nid[a];
            double w = N[a];
            node_fx[p] += w * rx;
            node_fy[p] += w * ry;
            node_fz[p] += w * rz;
        }
    }
}
