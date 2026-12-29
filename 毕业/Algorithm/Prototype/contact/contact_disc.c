#include <math.h>
#include <string.h>

#include "proto_api.h"
#include "contact_disc.h"

void disc_contact_reset_stats(DiscContact *d)
{
    if (!d) return;
    d->reaction = 0.0;
    d->Fn = 0.0;
    d->Fr = 0.0;
    d->Fs = 0.0;
    d->contacts = 0;
    d->max_pen = 0.0;
}

/*
 * Signed distance to finite cylinder (axis z, radius R_d, half-height h=W_c/2).
 * Positive outside. Gradient approx for force normal (outward from solid).
 */
static double cyl_sdf(double dx, double dy, double dz,
                      double R_d, double h,
                      double *nx, double *ny, double *nz)
{
    double rho = sqrt(dx * dx + dy * dy);
    double dr = rho - R_d;
    double da = fabs(dz) - h;
    double ax = (dz >= 0.0) ? 1.0 : -1.0;

    if (dr > 0.0 && da > 0.0) {
        /* outside corner */
        double len = sqrt(dr * dr + da * da);
        if (len < 1.0e-18) {
            *nx = 0.0; *ny = 1.0; *nz = 0.0;
            return 0.0;
        }
        if (rho > 1.0e-18) {
            *nx = (dr / len) * (dx / rho);
            *ny = (dr / len) * (dy / rho);
        } else {
            *nx = 0.0; *ny = 1.0;
        }
        *nz = (da / len) * ax;
        return len;
    }
    if (dr > da) {
        /* radial side dominates */
        if (rho > 1.0e-18) {
            *nx = dx / rho;
            *ny = dy / rho;
        } else {
            *nx = 0.0; *ny = 1.0;
        }
        *nz = 0.0;
        return dr;
    }
    /* axial cap dominates */
    *nx = 0.0;
    *ny = 0.0;
    *nz = ax;
    return da;
}

void disc_contact_apply_to_dem(DiscContact *d)
{
    int i;
    double h, kn, tol;
    double reaction = 0.0, Fn = 0.0, Fr = 0.0, Fs = 0.0, max_pen = 0.0;
    int contacts = 0;

    if (!d || d->R_d <= 0.0 || d->W_c <= 0.0) return;
    disc_contact_reset_stats(d);
    h = 0.5 * d->W_c;
    kn = d->kn;
    tol = d->gap_tol;
    if (kn <= 0.0) return;

    for (i = 0; i < sphere_num; ++i) {
        double dx, dy, dz, Rs, sdf, pen, f;
        double nx, ny, nz;

        if (sphere_motion_mode[i] != MOTION_FREE) continue;
        Rs = sphere_radius[i];
        if (Rs <= 0.0) continue;

        dx = sphere_x[i] - d->cx;
        dy = sphere_y[i] - d->cy;
        dz = sphere_z[i] - d->cz;

        sdf = cyl_sdf(dx, dy, dz, d->R_d, h, &nx, &ny, &nz);
        /* contact when sphere overlaps solid: sdf < Rs (+ gap_tol) */
        pen = Rs - sdf;
        if (pen <= -tol) continue;

        f = kn * (pen + tol);
        /* force on sphere: push outward along +n (away from disc solid) */
        sphere_fx[i] += f * nx;
        sphere_fy[i] += f * ny;
        sphere_fz[i] += f * nz;
        /* reaction on disc = -force on sphere */
        Fr -= f * nx; /* +x component on disc */
        Fn -= f * ny;
        Fs -= f * nz;

        reaction += fabs(f);
        contacts++;
        if (pen > max_pen) max_pen = pen;
    }

    d->reaction = reaction;
    d->Fn = Fn;
    d->Fr = Fr;
    d->Fs = Fs;
    d->contacts = contacts;
    d->max_pen = max_pen;
    (void)d->theta; /* pose tracked by caller; cylinder contact axisymmetric */
}
