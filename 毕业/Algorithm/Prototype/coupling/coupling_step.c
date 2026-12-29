#include <stdio.h>

#include "proto_api.h"
#include "coupling_step.h"
#include "interaction_pp_law.h"
#include "pc_projection_attach.h"
#include "pc_force_channel.h"

/*
 * ADR027 Phase 5.1 — gated PC Projection Attachment in SYNC coupling_step.
 * Default proto_pc_projection_enable=0 → zero product change.
 * Phase O: optional force channel after attach spring (enable default 0).
 * LAG + enable: warn once, skip PC (P5.0 contract).
 */

/* Default LAG until validation gate flips callers to SYNC. */
static int g_coupling_time_mode = COUPLING_TIME_LAG;
static int g_pc_lag_warned = 0;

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

/* ADR027 Phase 3: Law dispatch (default Bond-led ≡ historical bond-only) */
static void apply_pp_forces(void)
{
    pp_apply_interaction_law();
}

/* P5.0/5.1: PC only on SYNC when enable!=0 */
static int pc_attach_allowed_now(void)
{
    if (!proto_pc_projection_enable)
        return 0;
    if (g_coupling_time_mode != COUPLING_TIME_SYNC) {
        if (!g_pc_lag_warned) {
            fprintf(stderr,
                    "[Coupling] PC attach requires COUPLING_TIME_SYNC; "
                    "skip while LAG (enable=%d)\n",
                    proto_pc_projection_enable);
            g_pc_lag_warned = 1;
        }
        return 0;
    }
    return 1;
}

static void apply_pc_mapping_if_enabled(void)
{
    if (!pc_attach_allowed_now())
        return;
    pc_attach_mapping_update();
}

static void apply_pc_force_if_enabled(void)
{
    if (!pc_attach_allowed_now())
        return;
    pc_attach_apply_force();
    /* Phase O C2: additional force channel (default off) */
    if (proto_pc_force_channel_enable)
        pc_force_channel_apply();
    if (proto_c4_hop1_force_enable)
        pc_c4_hop1_force_apply();
}

void coupling_step(const CouplingWallOps *wall,
                   CouplingDampFn damp_fn,
                   double damp_alpha)
{
    /* DEM-only对照: plate + DEM forces/integration; no FEM/proxy/mapping. */
    if (proto_coupling_dem_only) {
        if (wall && wall->advance) {
            wall->advance();
        }
        sphere_clear_force();
        apply_pp_forces();
        if (damp_fn) {
            damp_fn(damp_alpha);
        }
        if (wall && wall->apply_dem) {
            wall->apply_dem();
        }
        dem_step();
        return;
    }

    if (g_coupling_time_mode == COUPLING_TIME_SYNC) {
        if (wall && wall->advance) {
            wall->advance();
        }
        sphere_clear_force();
        proxy_update();
        apply_pc_mapping_if_enabled(); /* P5.1: after proxy_update */
        apply_pp_forces();
        if (damp_fn) {
            damp_fn(damp_alpha);
        }
        if (wall && wall->apply_dem) {
            wall->apply_dem();
        }
        clear_node_force();
        force_mapping_proxy_to_tet();
        apply_pc_force_if_enabled(); /* P5.1: after proxy→node map */
        if (proto_d3_c4_hop1_force_enable)
            d3_c4_hop1_force_apply();
        if (wall && wall->apply_fem) {
            wall->apply_fem();
        }
        fem_step();
        dem_step();
        return;
    }

    /* LAG: PC skipped even if enable (see pc_attach_allowed_now) */
    if (proto_pc_projection_enable)
        (void)pc_attach_allowed_now();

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
    apply_pp_forces();
    if (damp_fn) {
        damp_fn(damp_alpha);
    }
    if (wall && wall->apply_dem) {
        wall->apply_dem();
    }
    dem_step();
}
