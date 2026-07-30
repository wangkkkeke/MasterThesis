#include <stdio.h>

#include "proto_api.h"

/*
 * Regular lattice packing over node bounding box.
 * Uses proto_sphere_radius and proto_pack_spacing (default 2*R).
 * Does not set motion_mode (UNSET until classify).
 */
int sphere_generate_regular(void)
{
    double xmin, ymin, zmin, xmax, ymax, zmax;
    double sp, r, m;
    double x, y, z;
    int i;
    int count;

    if (node_num <= 0) {
        fprintf(stderr, "[Sphere] generate_regular: no nodes\n");
        return -1;
    }

    r = proto_sphere_radius;
    m = proto_sphere_mass;
    sp = proto_pack_spacing;
    if (sp <= 0.0) {
        sp = 2.0 * r;
        proto_pack_spacing = sp;
    }
    if (r <= 0.0) {
        fprintf(stderr, "[Sphere] generate_regular: invalid radius\n");
        return -1;
    }

    xmin = xmax = node_x[0];
    ymin = ymax = node_y[0];
    zmin = zmax = node_z[0];
    for (i = 1; i < node_num; ++i) {
        if (node_x[i] < xmin) xmin = node_x[i];
        if (node_x[i] > xmax) xmax = node_x[i];
        if (node_y[i] < ymin) ymin = node_y[i];
        if (node_y[i] > ymax) ymax = node_y[i];
        if (node_z[i] < zmin) zmin = node_z[i];
        if (node_z[i] > zmax) zmax = node_z[i];
    }

    xmin += r; ymin += r; zmin += r;
    xmax -= r; ymax -= r; zmax -= r;
    if (xmax < xmin || ymax < ymin || zmax < zmin) {
        fprintf(stderr, "[Sphere] generate_regular: bbox too small for radius\n");
        return -1;
    }

    count = 0;
    for (x = xmin; x <= xmax + 1.0e-12; x += sp) {
        for (y = ymin; y <= ymax + 1.0e-12; y += sp) {
            for (z = zmin; z <= zmax + 1.0e-12; z += sp) {
                if (count >= proto_cap_sphere) {
                    fprintf(stderr, "[Sphere] generate_regular: overflow cap=%d\n",
                            proto_cap_sphere);
                    sphere_num = count;
                    return -1;
                }
                sphere_x[count] = x;
                sphere_y[count] = y;
                sphere_z[count] = z;
                sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
                sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
                sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
                sphere_radius[count] = r;
                sphere_mass[count] = m;
                sphere_motion_mode[count] = MOTION_UNSET;
                sphere_region[count] = REGION_UNSET;
                sphere_hostTet[count] = HOST_INVALID;
                sphere_N1[count] = sphere_N2[count] = 0.0;
                sphere_N3[count] = sphere_N4[count] = 0.0;
                count++;
            }
        }
    }

    sphere_num = count;
    printf("[Sphere] generate_regular: n=%d R=%.4f spacing=%.4f\n",
           sphere_num, r, sp);
    return 0;
}

/*
 * Phase-2 G1 — structured (SC) fill of an axis-aligned DEM region.
 * Centers: xmin+R + i*dx, i=0..nx-1 (same y/z), dx=(L-2R)/(n-1).
 * Sets REGION_DEM, MOTION_FREE, hostTet=HOST_INVALID. No bonds / no solver.
 */
int sphere_generate_structured_box(double xmin, double ymin, double zmin,
                                   double xmax, double ymax, double zmax,
                                   double radius, double mass,
                                   int nx, int ny, int nz)
{
    double dx, dy, dz;
    double x, y, z;
    int i, j, k, count, expect;

    if (radius <= 0.0 || mass <= 0.0) {
        fprintf(stderr, "[Sphere] structured_box: invalid R/mass\n");
        return -1;
    }
    if (nx < 1 || ny < 1 || nz < 1) {
        fprintf(stderr, "[Sphere] structured_box: nx/ny/nz must be >= 1\n");
        return -1;
    }
    if (xmax - xmin < 2.0 * radius ||
        ymax - ymin < 2.0 * radius ||
        zmax - zmin < 2.0 * radius) {
        fprintf(stderr, "[Sphere] structured_box: box too small for R\n");
        return -1;
    }

    expect = nx * ny * nz;
    if (expect > proto_cap_sphere) {
        fprintf(stderr, "[Sphere] structured_box: need %d > cap %d\n",
                expect, proto_cap_sphere);
        return -1;
    }

    dx = (nx > 1) ? (xmax - xmin - 2.0 * radius) / (double)(nx - 1) : 0.0;
    dy = (ny > 1) ? (ymax - ymin - 2.0 * radius) / (double)(ny - 1) : 0.0;
    dz = (nz > 1) ? (zmax - zmin - 2.0 * radius) / (double)(nz - 1) : 0.0;

    count = 0;
    for (i = 0; i < nx; ++i) {
        x = xmin + radius + (double)i * dx;
        for (j = 0; j < ny; ++j) {
            y = ymin + radius + (double)j * dy;
            for (k = 0; k < nz; ++k) {
                z = zmin + radius + (double)k * dz;
                sphere_x[count] = x;
                sphere_y[count] = y;
                sphere_z[count] = z;
                sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
                sphere_ax[count] = sphere_ay[count] = sphere_az[count] = 0.0;
                sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
                sphere_radius[count] = radius;
                sphere_mass[count] = mass;
                sphere_motion_mode[count] = MOTION_FREE;
                sphere_region[count] = REGION_DEM;
                sphere_hostTet[count] = HOST_INVALID;
                sphere_N1[count] = sphere_N2[count] = 0.0;
                sphere_N3[count] = sphere_N4[count] = 0.0;
                count++;
            }
        }
    }

    sphere_num = count;
    printf("[Sphere] structured_box: n=%d (%dx%dx%d) R=%.6g host=HOST_INVALID\n",
           sphere_num, nx, ny, nz, radius);
    return 0;
}
