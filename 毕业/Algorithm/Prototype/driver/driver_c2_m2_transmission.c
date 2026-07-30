/*
 * C2 Step 2 — M2 Transmission Audit (minimal, no BR2 loop).
 *
 * InteractionResult -> Assembly -> sphere_f -> force_mapping_proxy_to_tet -> node_f
 * Measures force conservation, host validity, and sample path trace.
 *
 * Does NOT modify mapping, Contact, Discovery, or C1 artifacts.
 * Output: Result/C2_M2_Transmission/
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
#define OUT_DIR     "Result/C2_M2_Transmission"
#define RD          0.050
#define SPACING     0.005
#define R_SPHERE    (0.5 * SPACING)
#define F_BUDGET    1000.0
#define TOL_REL     1.0e-9
#define N_SAMPLE    5

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\C2_M2_Transmission mkdir Result\\C2_M2_Transmission");
#else
    system("mkdir -p " OUT_DIR);
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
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

static void sum_proxy_force(double *sx, double *sy, double *sz)
{
    int i;
    *sx = *sy = *sz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        *sx += sphere_fx[i];
        *sy += sphere_fy[i];
        *sz += sphere_fz[i];
    }
}

static void sum_node_force(double *nx, double *ny, double *nz)
{
    int i;
    *nx = *ny = *nz = 0.0;
    for (i = 0; i < node_num; ++i) {
        *nx += node_fx[i];
        *ny += node_fy[i];
        *nz += node_fz[i];
    }
}

static int inject_proxy_budget_y(InteractionResult *ir, double f_budget)
{
    EntityRef ea, eb;
    int i, n_proxy = 0;
    double part;

    interaction_result_clear(ir);
    ea.type = ENTITY_BOUNDARY;
    ea.id = 0;

    for (i = 0; i < sphere_num; ++i)
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
    if (n_proxy <= 0) return -1;

    part = f_budget / (double)n_proxy;
    for (i = 0; i < sphere_num; ++i) {
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        eb.type = ENTITY_SPHERE;
        eb.id = i;
        if (interaction_result_append(ir, ea, eb,
                                      0.0, 1.0, 0.0, 0.0,
                                      0.0, part, 0.0, 1) != 0)
            return -1;
    }
    return n_proxy;
}

static void audit_host_validity(FILE *fp, int *n_proxy, int *n_invalid,
                                double *max_werr, double *mean_werr)
{
    int i, n = 0, n_bad = 0;
    double err, sum_err = 0.0;
    double wmax = 0.0;

    for (i = 0; i < sphere_num; ++i) {
        double wsum;
        if (sphere_motion_mode[i] != MOTION_PROXY) continue;
        n++;
        wsum = sphere_N1[i] + sphere_N2[i] + sphere_N3[i] + sphere_N4[i];
        if (sphere_hostTet[i] < 0 || sphere_hostTet[i] >= tet_num) {
            n_bad++;
            fprintf(fp, "%d,invalid_host,%d,-1,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, sphere_hostTet[i], sphere_N1[i], sphere_N2[i],
                    sphere_N3[i], sphere_N4[i], wsum);
            continue;
        }
        err = fabs(wsum - 1.0);
        sum_err += err;
        if (err > wmax) wmax = err;
        if (err > 1.0e-6)
            fprintf(fp, "%d,weight_warn,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e\n",
                    i, sphere_hostTet[i], 0,
                    sphere_N1[i], sphere_N2[i], sphere_N3[i], sphere_N4[i], wsum);
    }
    *n_proxy = n;
    *n_invalid = n_bad;
    *max_werr = wmax;
    *mean_werr = (n > 0) ? (sum_err / (double)n) : 0.0;
}

static void write_path_trace(FILE *fp, int sid)
{
    int t, n1i, n2i, n3i, n4i;
    double fx, fy, fz;
    double n1, n2, n3, n4;

    if (sid < 0 || sid >= sphere_num) return;
    if (sphere_motion_mode[sid] != MOTION_PROXY) return;
    t = sphere_hostTet[sid];
    if (t < 0 || t >= tet_num) {
        fprintf(fp, "%d,invalid,,,,,,,,,\n", sid);
        return;
    }
    n1i = tet_node1[t];
    n2i = tet_node2[t];
    n3i = tet_node3[t];
    n4i = tet_node4[t];
    n1 = sphere_N1[sid];
    n2 = sphere_N2[sid];
    n3 = sphere_N3[sid];
    n4 = sphere_N4[sid];
    fx = sphere_fx[sid];
    fy = sphere_fy[sid];
    fz = sphere_fz[sid];
    fprintf(fp,
            "%d,%d,%d,%d,%d,%d,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
            "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e\n",
            sid, t, n1i, n2i, n3i, n4i,
            n1, n2, n3, n4, n1 + n2 + n3 + n4,
            fx, fy, fz,
            n1 * fx, n1 * fy, n1 * fz,
            n2 * fx, n2 * fy, n2 * fz);
}

int main(void)
{
    InteractionResult ir;
    int n_proxy_inj, n_proxy_all, n_invalid;
    double max_werr, mean_werr;
    double px, py, pz, nx, ny, nz;
    double err_x, err_y, err_z, err_mag;
    double host_valid_rate;
    int pass_m2a, pass_m2b, pass_m2c;
    FILE *fp;
    int i, n_sample;

    ensure_dirs();

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0)
        return 1;
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, NULL) != 0
        || gen_global_spheres(RD, R_SPHERE, SPACING, 1.0) != 0
        || sphere_find_host_tet() != 0) {
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    if (interaction_result_init(&ir, 512) != 0) {
        prototype_finalize();
        return 1;
    }

    clear_sphere_force();
    clear_node_force();

    n_proxy_inj = inject_proxy_budget_y(&ir, F_BUDGET);
    if (n_proxy_inj <= 0
        || interaction_assembly_apply(&ir, NULL) != 0) {
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }

    sum_proxy_force(&px, &py, &pz);

    fp = fopen(OUT_DIR "/host_validity.csv", "w");
    if (!fp) {
        interaction_result_free(&ir);
        prototype_finalize();
        return 1;
    }
    fprintf(fp, "sphere_id,flag,host_tet,_,n1,n2,n3,n4,weight_sum\n");
    audit_host_validity(fp, &n_proxy_all, &n_invalid, &max_werr, &mean_werr);
    fclose(fp);

    host_valid_rate = (n_proxy_all > 0)
        ? (double)(n_proxy_all - n_invalid) / (double)n_proxy_all : 0.0;

    clear_node_force();
    force_mapping_proxy_to_tet();
    sum_node_force(&nx, &ny, &nz);

    err_x = nx - px;
    err_y = ny - py;
    err_z = nz - pz;
    err_mag = sqrt(err_x * err_x + err_y * err_y + err_z * err_z);

    pass_m2a = (fabs(err_y) <= TOL_REL * (fabs(py) + 1.0))
        && (fabs(err_x) <= TOL_REL * (fabs(px) + 1.0))
        && (fabs(err_z) <= TOL_REL * (fabs(pz) + 1.0));
    pass_m2b = (n_invalid == 0) && (max_werr < 1.0e-6);
    pass_m2c = 1;

    fp = fopen(OUT_DIR "/m2_summary.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "F_budget_y,%.16e\n", F_BUDGET);
        fprintf(fp, "n_proxy_injected,%d\n", n_proxy_inj);
        fprintf(fp, "sum_proxy_fx,%.16e\n", px);
        fprintf(fp, "sum_proxy_fy,%.16e\n", py);
        fprintf(fp, "sum_proxy_fz,%.16e\n", pz);
        fprintf(fp, "sum_node_fx_after_mapping,%.16e\n", nx);
        fprintf(fp, "sum_node_fy_after_mapping,%.16e\n", ny);
        fprintf(fp, "sum_node_fz_after_mapping,%.16e\n", nz);
        fprintf(fp, "conservation_err_x,%.16e\n", err_x);
        fprintf(fp, "conservation_err_y,%.16e\n", err_y);
        fprintf(fp, "conservation_err_z,%.16e\n", err_z);
        fprintf(fp, "conservation_err_mag,%.16e\n", err_mag);
        fprintf(fp, "host_valid_rate,%.16e\n", host_valid_rate);
        fprintf(fp, "invalid_host_count,%d\n", n_invalid);
        fprintf(fp, "weight_sum_error_max,%.16e\n", max_werr);
        fprintf(fp, "weight_sum_error_mean,%.16e\n", mean_werr);
        fprintf(fp, "M2a_pass,%d\n", pass_m2a);
        fprintf(fp, "M2b_pass,%d\n", pass_m2b);
        fprintf(fp, "M2c_pass,%d\n", pass_m2c);
        fprintf(fp, "M2_overall_pass,%d\n", pass_m2a && pass_m2b && pass_m2c);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/path_trace_sample.csv", "w");
    if (fp) {
        fprintf(fp, "sphere_id,host_tet,n1,n2,n3,n4,"
                "w1,w2,w3,w4,w_sum,fx,fy,fz,"
                "n1_fx,n1_fy,n1_fz,n2_fx,n2_fy,n2_fz\n");
        n_sample = 0;
        for (i = 0; i < sphere_num && n_sample < N_SAMPLE; ++i) {
            if (sphere_motion_mode[i] != MOTION_PROXY) continue;
            if (sphere_hostTet[i] < 0) continue;
            write_path_trace(fp, i);
            n_sample++;
        }
        fclose(fp);
        if (n_sample < 1) pass_m2c = 0;
    }

    printf("[C2-M2] proxy_sum=(%.6e, %.6e, %.6e)\n", px, py, pz);
    printf("[C2-M2] node_sum  =(%.6e, %.6e, %.6e)\n", nx, ny, nz);
    printf("[C2-M2] err_mag=%.3e host_valid=%.4f w_err_max=%.3e\n",
           err_mag, host_valid_rate, max_werr);
    printf("[C2-M2] M2a=%s M2b=%s M2c=%s overall=%s\n",
           pass_m2a ? "PASS" : "FAIL",
           pass_m2b ? "PASS" : "FAIL",
           pass_m2c ? "PASS" : "FAIL",
           (pass_m2a && pass_m2b && pass_m2c) ? "PASS" : "FAIL");

    interaction_result_free(&ir);
    prototype_finalize();
    printf("[C2-M2] done -> " OUT_DIR "\n");
    return (pass_m2a && pass_m2b && pass_m2c) ? 0 : 1;
}
