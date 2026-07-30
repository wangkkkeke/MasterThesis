#include <math.h>
#include <stddef.h>

#include "proto_api.h"
#include "entity_ref.h"
#include "interaction_result.h"
#include "interaction_assembly.h"
#include "bond_result_emit.h"

/*
 * G-MIG-1 adapter — dual InteractionForceRecord emit per ADR022 / C3-B.
 * Force math mirrors bond_force.c; deposit via frozen interaction_assembly_apply.
 */
int bond_pack_force_result(InteractionResult *ir)
{
    int b;
    int a, c;
    double dx, dy, dz, L, stretch;
    double nx, ny, nz;
    double fn;
    double fx, fy, fz;
    EntityRef ea, eb;
    const double eps = 1.0e-30;

    if (!ir) return -1;

    interaction_result_clear(ir);
    ea.type = ENTITY_SPHERE;
    eb.type = ENTITY_SPHERE;

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) {
            bond_fn[b] = 0.0;
            bond_fs[b] = 0.0;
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
            continue;
        }

        nx = dx / L;
        ny = dy / L;
        nz = dz / L;

        stretch = L - bond_L0[b];
        fn = bond_kn[b] * stretch;
        bond_fn[b] = fn;
        bond_fs[b] = 0.0;

        fx = -fn * nx;
        fy = -fn * ny;
        fz = -fn * nz;

        ea.id = c;
        eb.id = a;
        if (interaction_result_append(ir, ea, eb, nx, ny, nz, stretch,
                                      fx, fy, fz, 1) != 0)
            return -1;

        ea.id = a;
        eb.id = c;
        if (interaction_result_append(ir, ea, eb, nx, ny, nz, stretch,
                                      -fx, -fy, -fz, 1) != 0)
            return -1;
    }
    return ir->n;
}

int bond_emit_force_via_result(void)
{
    static InteractionResult s_ir;
    static int s_ir_ready = 0;

    if (!s_ir_ready) {
        if (interaction_result_init(&s_ir, INTERACTION_RESULT_CAP) != 0)
            return -1;
        s_ir_ready = 1;
    }

    if (bond_pack_force_result(&s_ir) < 0)
        return -1;
    return interaction_assembly_apply(&s_ir, NULL);
}
