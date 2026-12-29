#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "bond_pb.h"

/*
 * PARALLEL_MIN v0.1 force law:
 *   Fn = pb_kn * A * un
 *   Fs = -pb_ks * A * us   (us includes omega x r at contact)
 *   Mb = -pb_kn * I * theta_b
 *   Mt = -pb_ks * J * theta_t
 * Contact at mid-point; rA = -0.5*L*n, rB = +0.5*L*n (n = (xA-xB)/L).
 */

static void cross(double ax, double ay, double az,
                  double bx, double by, double bz,
                  double *cx, double *cy, double *cz)
{
    *cx = ay * bz - az * by;
    *cy = az * bx - ax * bz;
    *cz = ax * by - ay * bx;
}

void bond_compute_force_parallel(void)
{
    int b;
    const double eps = 1.0e-30;
    double dt = proto_dt;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double un, Fn;
        double rAx, rAy, rAz, rBx, rBy, rBz;
        double wAx, wAy, wAz, wBx, wBy, wBz;
        double tAx, tAy, tAz, tBx, tBy, tBz;
        double vrx, vry, vrz, vn, vsx, vsy, vsz;
        double usn;
        double wrx, wry, wrz, wtn;
        double thbx, thby, thbz, tht;
        double Mbx, Mby, Mbz, Mt, Mb_mag;
        double Fs_x, Fs_y, Fs_z, fx, fy, fz;
        double mx, my, mz;
        double A, Isec, Jsec, pb_kn, pb_ks;

        if (bond_active[b] != BOND_ACTIVE) {
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
            bond_mb[b] = 0.0;
            bond_mt[b] = 0.0;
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
            bond_mb[b] = 0.0;
            bond_mt[b] = 0.0;
            continue;
        }
        nx = dx / L;
        ny = dy / L;
        nz = dz / L;

        A = bond_A[b];
        Isec = bond_I[b];
        Jsec = bond_J[b];
        pb_kn = bond_pb_kn[b];
        pb_ks = bond_pb_ks[b];
        if (A <= 0.0 || Isec <= 0.0 || Jsec <= 0.0) {
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
            continue;
        }

        un = L - bond_L0[b];
        Fn = pb_kn * A * un;
        if (!proto_pb_enable_fn) Fn = 0.0;
        bond_fn[b] = Fn;

        /* mid-point arms */
        rAx = -0.5 * L * nx;
        rAy = -0.5 * L * ny;
        rAz = -0.5 * L * nz;
        rBx = 0.5 * L * nx;
        rBy = 0.5 * L * ny;
        rBz = 0.5 * L * nz;

        wAx = sphere_wx ? sphere_wx[a] : 0.0;
        wAy = sphere_wy ? sphere_wy[a] : 0.0;
        wAz = sphere_wz ? sphere_wz[a] : 0.0;
        wBx = sphere_wx ? sphere_wx[c] : 0.0;
        wBy = sphere_wy ? sphere_wy[c] : 0.0;
        wBz = sphere_wz ? sphere_wz[c] : 0.0;

        cross(wAx, wAy, wAz, rAx, rAy, rAz, &tAx, &tAy, &tAz);
        cross(wBx, wBy, wBz, rBx, rBy, rBz, &tBx, &tBy, &tBz);

        vrx = (sphere_vx[a] + tAx) - (sphere_vx[c] + tBx);
        vry = (sphere_vy[a] + tAy) - (sphere_vy[c] + tBy);
        vrz = (sphere_vz[a] + tAz) - (sphere_vz[c] + tBz);
        vn = vrx * nx + vry * ny + vrz * nz;
        vsx = vrx - vn * nx;
        vsy = vry - vn * ny;
        vsz = vrz - vn * nz;

        if (dt > 0.0) {
            bond_usx[b] += vsx * dt;
            bond_usy[b] += vsy * dt;
            bond_usz[b] += vsz * dt;
        }
        /* keep us in contact plane */
        usn = bond_usx[b] * nx + bond_usy[b] * ny + bond_usz[b] * nz;
        bond_usx[b] -= usn * nx;
        bond_usy[b] -= usn * ny;
        bond_usz[b] -= usn * nz;

        Fs_x = -pb_ks * A * bond_usx[b];
        Fs_y = -pb_ks * A * bond_usy[b];
        Fs_z = -pb_ks * A * bond_usz[b];
        if (!proto_pb_enable_fs) {
            Fs_x = Fs_y = Fs_z = 0.0;
        }
        bond_fs[b] = sqrt(Fs_x * Fs_x + Fs_y * Fs_y + Fs_z * Fs_z);

        wrx = wAx - wBx;
        wry = wAy - wBy;
        wrz = wAz - wBz;
        wtn = wrx * nx + wry * ny + wrz * nz;
        if (dt > 0.0) {
            bond_tht[b] += wtn * dt;
            bond_thbx[b] += (wrx - wtn * nx) * dt;
            bond_thby[b] += (wry - wtn * ny) * dt;
            bond_thbz[b] += (wrz - wtn * nz) * dt;
        }
        /* project bending angle off n */
        {
            double tn = bond_thbx[b] * nx + bond_thby[b] * ny + bond_thbz[b] * nz;
            bond_thbx[b] -= tn * nx;
            bond_thby[b] -= tn * ny;
            bond_thbz[b] -= tn * nz;
        }
        thbx = bond_thbx[b];
        thby = bond_thby[b];
        thbz = bond_thbz[b];
        tht = bond_tht[b];

        Mbx = -proto_pb_bending_scale * pb_kn * Isec * thbx;
        Mby = -proto_pb_bending_scale * pb_kn * Isec * thby;
        Mbz = -proto_pb_bending_scale * pb_kn * Isec * thbz;
        Mt = -pb_ks * Jsec * tht;
        if (!proto_pb_enable_mb) {
            Mbx = Mby = Mbz = 0.0;
        }
        if (!proto_pb_enable_mt) {
            Mt = 0.0;
        }
        Mb_mag = sqrt(Mbx * Mbx + Mby * Mby + Mbz * Mbz);
        bond_mb[b] = Mb_mag;
        bond_mt[b] = Mt;

        fx = -Fn * nx + Fs_x;
        fy = -Fn * ny + Fs_y;
        fz = -Fn * nz + Fs_z;

        sphere_fx[a] += fx;
        sphere_fy[a] += fy;
        sphere_fz[a] += fz;
        sphere_fx[c] -= fx;
        sphere_fy[c] -= fy;
        sphere_fz[c] -= fz;

        /* M on A: rA x F + Mb + Mt*n ; on B: opposite moments + rB x (-F) */
        cross(rAx, rAy, rAz, fx, fy, fz, &mx, &my, &mz);
        mx += Mbx + Mt * nx;
        my += Mby + Mt * ny;
        mz += Mbz + Mt * nz;
        if (sphere_tx) {
            sphere_tx[a] += mx;
            sphere_ty[a] += my;
            sphere_tz[a] += mz;
        }
        cross(rBx, rBy, rBz, -fx, -fy, -fz, &mx, &my, &mz);
        mx += -Mbx - Mt * nx;
        my += -Mby - Mt * ny;
        mz += -Mbz - Mt * nz;
        if (sphere_tx) {
            sphere_tx[c] += mx;
            sphere_ty[c] += my;
            sphere_tz[c] += mz;
        }
    }
}
