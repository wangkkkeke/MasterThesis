#ifndef BR2_FRACTURE_SIMULATE_H
#define BR2_FRACTURE_SIMULATE_H

/* BR2_F fracture pipeline — callable for G-MIG-1 M4f dual-path regression. */

typedef struct {
    int steps_end;
    int first_break_step;
    int first_break_id;
    int broken_end;
    int event_count;
    int bond_num;
    int *break_step;
    double *break_force;
    int *bond_active;
} Br2FractureStats;

void br2_fracture_stats_free(Br2FractureStats *st);

/*
 * Run BR2_F fracture observation pipeline.
 * out_dir: NULL => default Result/BR2_F (or NoBC per ENABLE_BOUNDARY_COMPLETION)
 * emit_via_result: proto_bond_emit_via_result for coupling bond force path
 * skip_vtk: 1 => skip VTK I/O (physics unchanged)
 * stats_out: optional bond break snapshot (caller must free via br2_fracture_stats_free)
 * Returns 0 if simulation completed (same convention as proto_br2_f driver).
 */
int br2_fracture_simulate(const char *out_dir,
                          int emit_via_result,
                          int skip_vtk,
                          Br2FractureStats *stats_out);

#endif /* BR2_FRACTURE_SIMULATE_H */
