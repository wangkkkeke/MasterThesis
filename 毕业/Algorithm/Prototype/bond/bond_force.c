#include <math.h>
#include <stdio.h>

#include "proto_api.h"

/*
 * Bond force (elastic):
 *   Normal:  Fn = kn * (L - L0), along current unit bond.
 *   Shear:   when ks>0, use rest A−C vector (rx0,ry0,rz0) from bond_create:
 *            u = r_cur - r0
 *            u_s = u - (u·n) n
 *            F_s = -ks * u_s
 *   ks==0 recovers Case01 axial-only path (BTD/EBC baseline).
 */
int proto_aj_c01_down_comp_zero = 0;
int *proto_aj_c01_down_mark = NULL;
int proto_aj_n_skip = 0;
int proto_aj2_c12_ten_zero = 0;
int *proto_aj2_c12_in_mark = NULL;
int proto_aj2_c12_ten_skip_break = 0;

void bond_compute_force(void)
{
    int b;
    int a, c;
    double dx, dy, dz, L, stretch;
    double nx, ny, nz;
    double fn;
    double fx, fy, fz;
    double ux, uy, uz, un, usx, usy, usz, ks, fs_mag;
    const double eps = 1.0e-30;

    proto_aj_n_skip = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
            continue;
        }

        a = bond_sphereA[b];
        c = bond_sphereB[b];

        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps) {
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
            continue;
        }

        nx = dx / L;
        ny = dy / L;
        nz = dz / L;

        stretch = L - bond_L0[b];
        fn = bond_kn[b] * stretch;
        bond_fn[b] = fn;

        fx = -fn * nx;
        fy = -fn * ny;
        fz = -fn * nz;

        ks = bond_ks[b];
        if (ks > 0.0) {
            ux = dx - bond_rx0[b];
            uy = dy - bond_ry0[b];
            uz = dz - bond_rz0[b];
            un = ux * nx + uy * ny + uz * nz;
            usx = ux - un * nx;
            usy = uy - un * ny;
            usz = uz - un * nz;
            fx += -ks * usx;
            fy += -ks * usy;
            fz += -ks * usz;
            fs_mag = sqrt(usx * usx + usy * usy + usz * usz) * ks;
            bond_fs[b] = fs_mag;
        } else {
            bond_fs[b] = 0.0;
        }

        /* AJ1: keep bond_fn, do not transmit down-oblique C01 compression */
        if (proto_aj_c01_down_comp_zero && proto_aj_c01_down_mark &&
            proto_aj_c01_down_mark[b] && fn < 0.0) {
            proto_aj_n_skip++;
            continue;
        }
        /* AJ2: keep bond_fn, do not transmit marked C12 horiz tensile */
        if (proto_aj2_c12_ten_zero && proto_aj2_c12_in_mark &&
            proto_aj2_c12_in_mark[b] && fn > 0.0) {
            proto_aj_n_skip++;
            continue;
        }

        sphere_fx[a] += fx;
        sphere_fy[a] += fy;
        sphere_fz[a] += fz;

        sphere_fx[c] -= fx;
        sphere_fy[c] -= fy;
        sphere_fz[c] -= fz;
    }
}
