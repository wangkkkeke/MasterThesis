#include <math.h>
#include <stdio.h>

#include "proto_api.h"

/*
 * Finalize bonds: set bond_active from motion modes ONCE at create time.
 * Runtime bond_compute_force must NOT branch on Proxy/Free (Freeze ①).
 *
 * ACTIVE: not (both PROXY)
 * INACTIVE: both PROXY (topology kept)
 *
 * Rest length L0 = initial center distance.
 */
int bond_create(void)
{
    int b;
    int a, c;
    int mode_a, mode_b;
    double dx, dy, dz, dist;

    for (b = 0; b < bond_num; ++b) {
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        if (a < 0 || c < 0 || a >= sphere_num || c >= sphere_num) {
            fprintf(stderr, "[Bond] bond_create: invalid sphere id at %d\n", b);
            return -1;
        }

        mode_a = sphere_motion_mode[a];
        mode_b = sphere_motion_mode[c];

        if (mode_a == MOTION_PROXY && mode_b == MOTION_PROXY) {
            bond_active[b] = BOND_INACTIVE;
        } else {
            bond_active[b] = BOND_ACTIVE;
        }

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        dist = sqrt(dx * dx + dy * dy + dz * dz);
        bond_L0[b] = dist;
        bond_rx0[b] = dx;
        bond_ry0[b] = dy;
        bond_rz0[b] = dz;
        bond_fn[b] = 0.0;
        bond_fs[b] = 0.0;
        bond_ft[b] = 0.0; /* set by driver; 0 => no break */
        bond_break_step[b] = -1;
        bond_break_force[b] = 0.0;
        if (bond_break_mode) bond_break_mode[b] = BOND_BREAK_MODE_NONE;
        if (bond_c) bond_c[b] = 0.0;
        if (bond_phi) bond_phi[b] = 0.0;
        /* PARALLEL_MIN / MC section fields (safe zero for SPRING path) */
        if (bond_Rb) {
            bond_Rb[b] = 0.0;
            bond_A[b] = 0.0;
            bond_I[b] = 0.0;
            bond_J[b] = 0.0;
            bond_pb_kn[b] = 0.0;
            bond_pb_ks[b] = 0.0;
            bond_usx[b] = 0.0;
            bond_usy[b] = 0.0;
            bond_usz[b] = 0.0;
            bond_thbx[b] = 0.0;
            bond_thby[b] = 0.0;
            bond_thbz[b] = 0.0;
            bond_tht[b] = 0.0;
            bond_mb[b] = 0.0;
            bond_mt[b] = 0.0;
            bond_sig_c[b] = 0.0;
            bond_tau_c[b] = 0.0;
            bond_beta[b] = 1.0;
        }
    }
    printf("[Bond] create done: bonds=%d\n", bond_num);
    return 0;
}
