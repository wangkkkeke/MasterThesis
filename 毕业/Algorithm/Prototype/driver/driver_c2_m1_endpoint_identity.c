/*
 * C2 Step 1 — M1 Endpoint Identity Audit (minimal, no BR2 loop).
 *
 * Injects fixed InteractionResult force budget into Proxy ENTITY_SPHERE
 * endpoints via interaction_assembly_apply; verifies sphere_f capture
 * and leakage. Does not run Contact, Discovery, mapping, or FEM step.
 *
 * Output: Result/C2_M1_Endpoint_Identity/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "entity_ref.h"
#include "interaction_result.h"
#include "interaction_assembly.h"

#define MSH_PATH    "gmsh/brazilian/disk_br15.msh"
#define OUT_DIR     "Result/C2_M1_Endpoint_Identity"
#define RD          0.050
#define SPACING     0.005
#define R_SPHERE    (0.5 * SPACING)
#define F_BUDGET    1000.0
#define TOL_REL     1.0e-12

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C2_M1_Endpoint_Identity mkdir Result\\C2_M1_Endpoint_Identity");
#else
    system("mkdir -p " OUT_DIR);
#endif
}

static void clear_sphere_force(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static int gen_global_spheres(double rd, double r, double sp, double mass)
{
    int N = (int)(rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (rd - r) * (rd - r);

    sphere_num = 0;
    for (ix = -N; ix <= N; ++ix) {
        double x = (double)ix * sp;
        for (iy = -N; iy <= N; ++iy) {
            double y = (double)iy * sp;
            if (x * x + y * y > margin2 + 1.0e-18) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                return -1;
            }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = 0.0;
            sphere_vx[count] = sphere_vy[count] = sphere_vz[count] = 0.0;
            sphere_fx[count] = sphere_fy[count] = sphere_fz[count] = 0.0;
            sphere_radius[count] = r;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static double vec_mag(double x, double y, double z)
{
    return sqrt(x * x + y * y + z * z);
}

static double sum_proxy_force_mag_except(const int *except, int n_except)
{
    int i, j;
    double s = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        for (j = 0; j < n_except; ++j)
            if (i == except[j]) break;
        if (j < n_except) continue;
        s += vec_mag(sphere_fx[i], sphere_fy[i], sphere_fz[i]);
    }
    return s;
}

static double sum_target_force_y(const int *targets, int n_tgt)
{
    int j;
    double s = 0.0;
    for (j = 0; j < n_tgt; ++j) {
        int sid = targets[j];
        s += sphere_fy[sid];
    }
    return s;
}

static int pick_proxy_targets(int *out, int max_out)
{
    int i, n = 0;
    for (i = 0; i < sphere_num && n < max_out; ++i) {
        if (sphere_motion_mode[i] == MOTION_PROXY && sphere_hostTet[i] >= 0)
            out[n++] = i;
    }
    return n;
}

static int run_case(FILE *fp, const char *case_id,
                    InteractionResult *ir,
                    const int *targets, int n_tgt,
                    double f_budget_y)
{
    EntityRef ea, eb;
    int j;
    double f_inj, f_cap, leakage;
    int entity_match = 1;
    int pass;

    interaction_result_clear(ir);
    clear_sphere_force();

    ea.type = ENTITY_BOUNDARY;
    ea.id = 0;

    if (n_tgt == 1) {
        eb.type = ENTITY_SPHERE;
        eb.id = targets[0];
        if (interaction_result_append(ir, ea, eb,
                                      0.0, 1.0, 0.0, 0.0,
                                      0.0, f_budget_y, 0.0, 1) != 0)
            return -1;
    } else {
        double part = f_budget_y / (double)n_tgt;
        for (j = 0; j < n_tgt; ++j) {
            eb.type = ENTITY_SPHERE;
            eb.id = targets[j];
            if (interaction_result_append(ir, ea, eb,
                                          0.0, 1.0, 0.0, 0.0,
                                          0.0, part, 0.0, 1) != 0)
                return -1;
        }
    }

    f_inj = 0.0;
    for (j = 0; j < ir->n; ++j)
        f_inj += ir->fy[j];

    if (interaction_assembly_apply(ir, NULL) != 0)
        return -1;

    for (j = 0; j < ir->n; ++j) {
        if (ir->entity_b_type[j] != (int)ENTITY_SPHERE)
            entity_match = 0;
        if (ir->entity_b_id[j] != targets[j])
            entity_match = 0;
    }

    f_cap = sum_target_force_y(targets, n_tgt);
    leakage = sum_proxy_force_mag_except(targets, n_tgt);

    pass = (fabs(f_cap - f_budget_y) <= TOL_REL * (fabs(f_budget_y) + 1.0))
        && (leakage <= TOL_REL * (fabs(f_budget_y) + 1.0))
        && entity_match;

    fprintf(fp, "%s,%d,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
            case_id, n_tgt, f_budget_y, f_inj, f_cap, leakage,
            entity_match, pass);

    printf("[C2-M1] %s: budget=%.1f cap=%.6f leak=%.3e match=%d %s\n",
           case_id, f_budget_y, f_cap, leakage, entity_match,
           pass ? "PASS" : "FAIL");
    return pass ? 0 : 1;
}

int main(void)
{
    InteractionResult ir;
    int targets[8];
    int n_proxy, n_tgt;
    FILE *fp;
    int n_fail = 0;

    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, NULL) != 0) {
        fprintf(stderr, "[C2-M1] mesh import failed\n");
        prototype_finalize();
        return 1;
    }

    if (gen_global_spheres(RD, R_SPHERE, SPACING, 1.0) != 0
        || sphere_find_host_tet() != 0) {
        fprintf(stderr, "[C2-M1] sphere setup failed\n");
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    n_proxy = 0;
    {
        int i;
        for (i = 0; i < sphere_num; ++i)
            if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
    }
    printf("[C2-M1] mesh nodes=%d tets=%d spheres=%d proxy=%d\n",
           node_num, tet_num, sphere_num, n_proxy);

    if (interaction_result_init(&ir, 64) != 0) {
        prototype_finalize();
        return 1;
    }

    fp = fopen(OUT_DIR "/m1_identity_summary.csv", "w");
    if (!fp) {
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    fprintf(fp, "case_id,n_targets,f_budget_y,f_injected_y,f_captured_y,"
            "leakage_proxy_mag,entity_match,pass\n");

    n_tgt = pick_proxy_targets(targets, 1);
    if (n_tgt < 1) {
        fprintf(stderr, "[C2-M1] no proxy targets\n");
        fclose(fp);
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    if (run_case(fp, "single_proxy", &ir, targets, 1, F_BUDGET) != 0)
        n_fail++;

    n_tgt = pick_proxy_targets(targets, 3);
    if (n_tgt >= 3) {
        if (run_case(fp, "triple_proxy_budget", &ir, targets, 3, F_BUDGET) != 0)
            n_fail++;
    }

    /* Free sphere control: same assembly path, different motion class */
    {
        int free_id = -1;
        int i;
        for (i = 0; i < sphere_num; ++i) {
            if (sphere_motion_mode[i] == MOTION_FREE) {
                free_id = i;
                break;
            }
        }
        if (free_id >= 0) {
            int tfree[1];
            tfree[0] = free_id;
            if (run_case(fp, "free_sphere_control", &ir, tfree, 1, F_BUDGET) != 0)
                n_fail++;
        }
    }

    fclose(fp);

    {
        FILE *fm = fopen(OUT_DIR "/m1_run_meta.csv", "w");
        if (fm) {
            fprintf(fm, "metric,value\n");
            fprintf(fm, "force_budget_invariance,F_total=%.1f N (fixed per case)\n", F_BUDGET);
            fprintf(fm, "primary_reference,R1 deferred to M3\n");
            fprintf(fm, "path,InteractionResult->Assembly->sphere_f only\n");
            fprintf(fm, "n_fail,%d\n", n_fail);
            fclose(fm);
        }
    }

    interaction_result_free(&ir);
    prototype_finalize();

    printf("[C2-M1] done -> " OUT_DIR " fail_cases=%d\n", n_fail);
    return n_fail ? 1 : 0;
}
