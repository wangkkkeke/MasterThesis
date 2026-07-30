#include <stdio.h>

#include "proto_api.h"
#include "coupling_step.h"

/* Default LAG until validation gate flips callers to SYNC. */
static int g_coupling_time_mode = COUPLING_TIME_LAG;

void coupling_set_time_mode(int mode)
{
    if (mode != COUPLING_TIME_LAG && mode != COUPLING_TIME_SYNC) {
        fprintf(stderr, "[Coupling] invalid time mode %d; keep %d\n",
                mode, g_coupling_time_mode);
        return;
    }
    g_coupling_time_mode = mode;
}

int coupling_get_time_mode(void)
{
    return g_coupling_time_mode;
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static void apply_bond_force(void)
{
    if (proto_bond_emit_via_result) {
        bond_emit_force_via_result();
    } else {
        bond_compute_force();
    }
}

void coupling_step(const CouplingWallOps *wall,
                   CouplingDampFn damp_fn,
                   double damp_alpha)
{
    if (g_coupling_time_mode == COUPLING_TIME_SYNC) {
        /* K1 / v2: Bond^n -> Map^n -> FEM consume^n */
        if (wall && wall->advance) {
            wall->advance();
        }
        sphere_clear_force();
        proxy_update();
        apply_bond_force();
        if (damp_fn) {
            damp_fn(damp_alpha);
        }
        if (wall && wall->apply_dem) {
            wall->apply_dem();
        }
        clear_node_force();
        force_mapping_proxy_to_tet();
        if (wall && wall->apply_fem) {
            wall->apply_fem();
        }
        fem_step();
        dem_step();
        return;
    }

    /* K0 / v1 lag: FEM consumes F_map^{n-1}, then produce F_map^n for next */
    if (wall && wall->advance) {
        wall->advance();
    }
    if (wall && wall->apply_fem) {
        wall->apply_fem();
    }
    fem_step();
    clear_node_force();
    force_mapping_proxy_to_tet();
    sphere_clear_force();
    proxy_update();
    apply_bond_force();
    if (damp_fn) {
        damp_fn(damp_alpha);
    }
    if (wall && wall->apply_dem) {
        wall->apply_dem();
    }
    dem_step();
}
