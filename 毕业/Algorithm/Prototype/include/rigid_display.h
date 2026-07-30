#ifndef RIGID_DISPLAY_H
#define RIGID_DISPLAY_H

/*
 * Display-only import of Rigid Plate tets (e.g. Gmsh phys 4/5).
 * Does NOT enter FEM solve / symbiotic coupling / node_num.
 */

typedef struct {
    int node_num;
    int tet_num;
    double *x0, *y0, *z0;     /* reference coordinates */
    int *node_phys;           /* 4 or 5 (from first owning tet) */
    int *tet_n1, *tet_n2, *tet_n3, *tet_n4;
    int *tet_phys;
} RigidDisplayMesh;

void rigid_display_clear(RigidDisplayMesh *m);

/* Import only listed physical volume ids as display mesh. */
int mesh_import_rigid_display(const char *path,
                              const int *phys_ids, int n_ids,
                              RigidDisplayMesh *out);

/*
 * Write Plate_step VTK. offset_by_phys(phys_id) returns rigid y-offset
 * (typically TopPlate phys5 → top.cur_offset, Bottom phys4 → bot.cur_offset).
 */
int vtk_write_rigid_plates(const char *path, const RigidDisplayMesh *m,
                           double (*offset_by_phys)(int phys_id, void *ctx),
                           void *ctx);

#endif /* RIGID_DISPLAY_H */
