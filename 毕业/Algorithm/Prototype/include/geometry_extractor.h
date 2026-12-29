#ifndef GEOMETRY_EXTRACTOR_H
#define GEOMETRY_EXTRACTOR_H

/*
 * ADR024 — Geometry Extractor (does not create CAD; extracts Context from mesh).
 * Does not know spheres / overlap / bonds.
 */

#define GEOM_SHAPE_DISK_2D   0
#define GEOM_SHAPE_BOX       1
#define GEOM_SHAPE_MESH_VOL  2

#define GEOM_PLATE_FROM_MESH_NODES     0
#define GEOM_PLATE_FROM_SPECIMEN_EXTENT 1
#define GEOM_PLATE_FROM_METADATA       2

typedef struct GeometryExtractConfig {
    const int *specimen_phys_ids; /* tets used for domain AABB */
    int n_specimen_phys;
    const int *tet_physical_id;   /* length >= tet_num; may be NULL → all kept tets */
    int shape;                    /* GEOM_SHAPE_* */
    int plate_source;             /* GEOM_PLATE_* */
    /* Metadata fallback / disk */
    double meta_cx, meta_cy, meta_cz;
    double meta_Rd;
    double meta_thickness;
    int use_meta_Rd;              /* 1: fill Rd/center from meta if needed */
} GeometryExtractConfig;

typedef struct ProtoGeometryContext {
    /* Specimen AABB (nodes owned by specimen tets) */
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double center[3];
    double Rd;
    double thickness;
    int shape;
    int n_specimen_nodes;
    int n_specimen_tets;
    /* Packing box (usually = specimen AABB) */
    double pack_xmin, pack_xmax;
    double pack_ymin, pack_ymax;
    double pack_zmin, pack_zmax;
    /* Plate faces (specimen-facing), geometric gap left to caller */
    double top_face_y0;
    double bot_face_y0;
    double plate_x_lo, plate_x_hi;
    int plate_source;
    int valid;
} ProtoGeometryContext;

typedef struct PackingBox {
    double xmin, xmax, ymin, ymax, zmin, zmax;
} PackingBox;

typedef struct PlateFacePair {
    double top_face_y0;
    double bot_face_y0;
    double x_lo, x_hi;
    int source;
} PlateFacePair;

/* Build Geometry Context from current mesh SoA. Returns 0 ok, -1 fail. */
int geometry_extract_from_mesh(const GeometryExtractConfig *cfg,
                               ProtoGeometryContext *out);

int geometry_packing_box(const ProtoGeometryContext *g, PackingBox *box);
int geometry_plate_faces(const ProtoGeometryContext *g, PlateFacePair *plates);

/* Write geometry-only report (no sphere metrics). */
int geometry_context_write_report(const ProtoGeometryContext *g, const char *path);

#endif /* GEOMETRY_EXTRACTOR_H */
