#ifndef GEOMETRY_MASK_H
#define GEOMETRY_MASK_H

/*
 * ADR025 S0 — Geometry Mask (domain partition metadata).
 * Does not delete spheres; does not open far-field no-sphere enforcement
 * (that is Stage 2.5). Shapes are generic; Brazilian strip is one instance.
 */

#include "geometry_extractor.h"

/* Zone ids — stable for CSV / VTK arrays */
#define GEOM_ZONE_OUTSIDE      0  /* exterior of specimen */
#define GEOM_ZONE_FAR_FEM      1  /* continuum only (no DEM intended) */
#define GEOM_ZONE_DEM          2  /* local DEM subdomain interior */
#define GEOM_ZONE_INTERFACE    3  /* Proxy Layer corridor (thickness ≥ 0) */

#define GEOM_MASK_DISK_STRIP   0  /* disk + vertical/oblique band */
#define GEOM_MASK_BOX_STRIP    1  /* AABB specimen + band (cantilever strip) */
#define GEOM_MASK_BOX_POCKET   2  /* AABB specimen + closed 3D DEM AABB + shell */

typedef struct GeometryMask {
    int valid;
    int kind;                 /* GEOM_MASK_* */

    /* Specimen disk (2D quasi) — from Geometry Context or explicit */
    double cx, cy, cz;
    double Rd;

    /* AABB specimen for BOX_STRIP / BOX_POCKET (centers inside closed AABB) */
    double xmin, xmax, ymin, ymax, zmin, zmax;
    int use_box;

    /* Band: | n_x*(x-cx) + n_y*(y-cy) | ≤ half_width  → DEM core */
    double axis_nx, axis_ny;  /* unit normal in xy; Brazilian default (1,0) */
    double half_width;        /* DEM half-width */

    /* Interface half-shell outside DEM: half_width < |s| ≤ half_width+iface_half
     * Set iface_half=0 → no INTERFACE zone (only FAR + DEM). */
    double iface_half;

    /* BOX_POCKET: DEM closed AABB (+ iface_shell outward) */
    double dem_xmin, dem_xmax, dem_ymin, dem_ymax, dem_zmin, dem_zmax;
    double iface_shell;

    /* Optional z slab (if thick < 0 unused) */
    double z_half;
    int use_z_slab;
} GeometryMask;

typedef struct GeometryMaskConfig {
    int kind;
    double half_width;        /* required for strip */
    double iface_half;        /* ≥ 0 */
    /* Band normal (default 1,0 if both 0) */
    double axis_nx, axis_ny;
    int use_z_slab;
    double z_half;
} GeometryMaskConfig;

/* Build mask for disk specimen from Geometry Context + strip params.
 * Returns 0 ok, -1 fail. */
int geometry_mask_from_disk_context(const ProtoGeometryContext *g,
                                    const GeometryMaskConfig *cfg,
                                    GeometryMask *out);

/* Brazilian default instance: vertical strip (n=(1,0)), iface_half default 0. */
int geometry_mask_brazilian_strip(const ProtoGeometryContext *g,
                                  double band_half,
                                  double iface_half,
                                  GeometryMask *out);

/* AABB specimen (from Geometry Context pack bounds) + band.
 * axis (nx,ny) defaults to (1,0) if zero length → strip along x midspan. */
int geometry_mask_box_strip(const ProtoGeometryContext *g,
                            double band_half,
                            double iface_half,
                            double axis_nx,
                            double axis_ny,
                            GeometryMask *out);

/* Closed 3D DEM AABB inside specimen AABB; iface_shell expands DEM→INTERFACE.
 * Specimen bounds from Geometry Context pack_* . */
int geometry_mask_box_pocket(const ProtoGeometryContext *g,
                             double dem_xmin, double dem_xmax,
                             double dem_ymin, double dem_ymax,
                             double dem_zmin, double dem_zmax,
                             double iface_shell,
                             GeometryMask *out);

/* Classify a point. Returns GEOM_ZONE_*. */
int geometry_mask_classify(const GeometryMask *m, double x, double y, double z);

const char *geometry_mask_zone_name(int zone);

/* Strategy A: set tet_region=REGION_DEM for tet centroids in GEOM_ZONE_DEM
 * (FREE strip). FAR/INTERFACE stay REGION_FEM. Returns n_excavated. */
int geometry_mask_excavate_dem_tets(const GeometryMask *m);

/* Signed band coordinate s = n·(r-c) in xy. */
double geometry_mask_band_coord(const GeometryMask *m, double x, double y);

/* Sample AABB (or disk box) on a grid; write CSV zone counts + samples.
 * paths may be NULL. Returns 0 ok. */
int geometry_mask_write_report(const GeometryMask *m,
                               const char *report_md_path,
                               const char *params_csv_path,
                               const char *sample_csv_path,
                               int n_sample_x,
                               int n_sample_y);

#endif /* GEOMETRY_MASK_H */
