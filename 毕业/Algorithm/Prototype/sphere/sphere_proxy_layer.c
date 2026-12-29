#include <math.h>
#include <stdio.h>

#include "proto_api.h"
#include "sphere_proxy_layer.h"

int sphere_apply_proxy_layer_from_mask(const GeometryMask *m, double shell_w,
                                       int *out_n_proxy, int *out_n_free,
                                       int *out_proxy_without_host)
{
    int i;
    int n_proxy = 0, n_free = 0, n_bad = 0;
    double dem_w, shell, thresh;

    if (!m || !m->valid || sphere_num <= 0) return -1;

    /* BOX_POCKET: INTERFACE zone = Proxy; DEM core = FREE. No band |s|. */
    if (m->kind == GEOM_MASK_BOX_POCKET) {
        for (i = 0; i < sphere_num; ++i) {
            int zone = geometry_mask_classify(m, sphere_x[i], sphere_y[i],
                                             sphere_z[i]);
            int host_ok = (sphere_hostTet[i] >= 0 && sphere_hostTet[i] < tet_num);
            int want_proxy = (zone == GEOM_ZONE_INTERFACE);

            if (want_proxy && host_ok) {
                sphere_motion_mode[i] = MOTION_PROXY;
                sphere_region[i] = REGION_FEM;
                n_proxy++;
            } else if (want_proxy && !host_ok) {
                sphere_motion_mode[i] = MOTION_FREE;
                sphere_region[i] = REGION_DEM;
                n_free++;
                n_bad++;
            } else {
                sphere_motion_mode[i] = MOTION_FREE;
                sphere_region[i] = REGION_DEM;
                n_free++;
            }
        }
        printf("[ProxyLayer] BOX_POCKET shell=%.6g -> proxy=%d free=%d "
               "proxy_no_host=%d\n",
               m->iface_shell, n_proxy, n_free, n_bad);
        if (out_n_proxy) *out_n_proxy = n_proxy;
        if (out_n_free) *out_n_free = n_free;
        if (out_proxy_without_host) *out_proxy_without_host = n_bad;
        return 0;
    }

    dem_w = m->half_width;
    if (shell_w <= 0.0)
        shell = 0.5 * dem_w;
    else
        shell = shell_w;
    if (shell > dem_w) shell = dem_w;
    thresh = dem_w - shell;
    if (thresh < 0.0) thresh = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        int zone = geometry_mask_classify(m, sphere_x[i], sphere_y[i], sphere_z[i]);
        double abs_s = fabs(geometry_mask_band_coord(m, sphere_x[i], sphere_y[i]));
        int want_proxy = 0;
        int host_ok = (sphere_hostTet[i] >= 0 && sphere_hostTet[i] < tet_num);

        if (zone == GEOM_ZONE_INTERFACE)
            want_proxy = 1;
        else if (zone == GEOM_ZONE_DEM && abs_s + 1.0e-15 >= thresh)
            want_proxy = 1;
        else
            want_proxy = 0;

        if (want_proxy && host_ok) {
            sphere_motion_mode[i] = MOTION_PROXY;
            sphere_region[i] = REGION_FEM;
            n_proxy++;
        } else if (want_proxy && !host_ok) {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            n_free++;
            n_bad++;
        } else {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            n_free++;
        }
    }

    printf("[ProxyLayer] shell=%.6g thresh| s|=%.6g -> proxy=%d free=%d "
           "proxy_no_host=%d\n",
           shell, thresh, n_proxy, n_free, n_bad);

    if (out_n_proxy) *out_n_proxy = n_proxy;
    if (out_n_free) *out_n_free = n_free;
    if (out_proxy_without_host) *out_proxy_without_host = n_bad;
    return 0;
}

int sphere_apply_strategy_a_from_mask(const GeometryMask *m, double shell_w,
                                      int *out_n_proxy, int *out_n_free,
                                      int *out_proxy_without_host)
{
    int i;
    int n_proxy = 0, n_free = 0, n_bad = 0;
    double dem_w, shell, thresh;

    if (!m || !m->valid || sphere_num <= 0) return -1;
    if (m->kind == GEOM_MASK_BOX_POCKET)
        return sphere_apply_proxy_layer_from_mask(m, shell_w, out_n_proxy,
                                                  out_n_free,
                                                  out_proxy_without_host);

    dem_w = m->half_width;
    if (shell_w <= 0.0)
        shell = 0.5 * dem_w;
    else
        shell = shell_w;
    if (shell > dem_w) shell = dem_w;
    thresh = dem_w - shell;
    if (thresh < 0.0) thresh = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        int zone = geometry_mask_classify(m, sphere_x[i], sphere_y[i],
                                         sphere_z[i]);
        double abs_s = fabs(geometry_mask_band_coord(m, sphere_x[i],
                                                     sphere_y[i]));
        int host_ok = (sphere_hostTet[i] >= 0 && sphere_hostTet[i] < tet_num);
        int want_free = (zone == GEOM_ZONE_DEM && abs_s + 1.0e-15 < thresh);

        if (want_free) {
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            n_free++;
        } else if (host_ok) {
            sphere_motion_mode[i] = MOTION_PROXY;
            sphere_region[i] = REGION_FEM;
            n_proxy++;
        } else {
            /* Would-be Proxy without host: keep FREE but count as defect */
            sphere_motion_mode[i] = MOTION_FREE;
            sphere_region[i] = REGION_DEM;
            n_free++;
            n_bad++;
        }
    }

    printf("[StrategyA] shell=%.6g FREE|s|<%.6g -> proxy=%d free=%d "
           "proxy_no_host=%d\n",
           shell, thresh, n_proxy, n_free, n_bad);

    if (out_n_proxy) *out_n_proxy = n_proxy;
    if (out_n_free) *out_n_free = n_free;
    if (out_proxy_without_host) *out_proxy_without_host = n_bad;
    return 0;
}
