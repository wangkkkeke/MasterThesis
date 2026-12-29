/*
 * B5-E E1-PACK — packing generator swap only (exploratory)
 *
 * Unique variable: SC structured_box → sphere_generate_rect_random_dense
 * Same DEM box as E1 PureDEM indent. No indentation loop, no Bond, no FEM,
 * no InterfaceBond. Does not set MultiFracS kn/ks/Ft.
 *
 * Output: Result/B5E_E1_rdense_pack/{vtk,log}
 * NOT formal PASS.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_rect_dense.h"
#include "vtk_detail.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* Same box as driver_b5e_e1_puredem_indent (W=H=8*Rc, Rc=0.01) */
#define W_BLOCK     0.080
#define H_BLOCK     0.080
#define CX          0.0
#define CY          (-0.5 * H_BLOCK)  /* -0.04; top at y=0 */
#define R_MIN       0.0016           /* existing rect-dense band; not retuned */
#define R_MAX       0.0024
#define RHO         2000.0
#define THICKNESS   0.004            /* matches E1 SPACING scale */
#define PHI_TARGET  0.84
#define SEED        20260827u

#define OUT_ROOT    "Result/B5E_E1_rdense_pack"

/* SC baseline from spheres_000000 diagnosis (read-only reference) */
#define SC_N        441
#define SC_R        0.002
#define SC_NN       0.0038
#define SC_PHI2     0.8659014751456867
#define SC_Z_MEAN   3.8095238095238093
#define SC_TYPE     "SC_square_lattice_NZ1"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\B5E_E1_rdense_pack mkdir Result\\B5E_E1_rdense_pack");
    system("if not exist Result\\B5E_E1_rdense_pack\\vtk mkdir Result\\B5E_E1_rdense_pack\\vtk");
    system("if not exist Result\\B5E_E1_rdense_pack\\log mkdir Result\\B5E_E1_rdense_pack\\log");
#else
    system("mkdir -p " OUT_ROOT "/vtk " OUT_ROOT "/log");
#endif
}

static void fill_cfg(RectDensePackConfig *cfg)
{
    memset(cfg, 0, sizeof(*cfg));
    cfg->cx = CX;
    cfg->cy = CY;
    cfg->half_w = 0.5 * W_BLOCK;
    cfg->half_h = 0.5 * H_BLOCK;
    cfg->R_min = R_MIN;
    cfg->R_max = R_MAX;
    cfg->rho = RHO;
    cfg->thickness = THICKNESS;
    cfg->phi_target = PHI_TARGET;
    cfg->seed = SEED;
    cfg->sep_eps = 1.0e-9;
    cfg->s_start = 0.85;
    cfg->ds_init = 0.02;
    cfg->ds_tol = 1.0e-4;
    cfg->max_stage = 200;
    cfg->max_recov = 600;
    cfg->iter_per_stage = 2000;
    cfg->shake_frac = 0.08;
    cfg->shake_per_level = 4;
    cfg->max_insert = 400;
    cfg->void_step_div = 4;
    cfg->drift_frac = 0.25;
}

static void geom_metrics(double *Rmean, double *Rmin, double *Rmax,
                         double *nn_mean, double *nn_min, double *nn_max,
                         double *nn_stdev, double *phi2, double *Zmean,
                         int *Zmin, int *Zmax, int *n_axis_nn,
                         int *n_diag_nn)
{
    int i, j, *deg;
    double sumR = 0.0, sumR2 = 0.0, area;
    double nn_sum = 0.0, nn_sum2 = 0.0;
    int n_nn = 0;
    int axis = 0, diag = 0;

    *Rmin = 1.0e300;
    *Rmax = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double R = sphere_radius[i];
        sumR += R;
        sumR2 += R * R;
        if (R < *Rmin) *Rmin = R;
        if (R > *Rmax) *Rmax = R;
    }
    *Rmean = (sphere_num > 0) ? sumR / (double)sphere_num : 0.0;
    area = W_BLOCK * H_BLOCK;
    *phi2 = (area > 0.0) ? (M_PI * sumR2 / area) : 0.0;

    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    *nn_min = 1.0e300;
    *nn_max = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        double best = 1.0e300;
        for (j = 0; j < sphere_num; ++j) {
            double dx, dy, d, lim;
            if (i == j) continue;
            dx = sphere_x[j] - sphere_x[i];
            dy = sphere_y[j] - sphere_y[i];
            d = sqrt(dx * dx + dy * dy);
            if (d < best) best = d;
            lim = 1.05 * (sphere_radius[i] + sphere_radius[j]);
            if (d <= lim) {
                double ax = fabs(dx), ay = fabs(dy);
                deg[i]++;
                if (i < j) {
                    if (ax < 1.0e-9 || ay < 1.0e-9) axis++;
                    else if (fabs(ax - ay) < 0.15 * (ax + ay + 1e-30)) diag++;
                }
            }
        }
        if (best < *nn_min) *nn_min = best;
        if (best > *nn_max && best < 1.0e299) *nn_max = best;
        if (best < 1.0e299) {
            nn_sum += best;
            nn_sum2 += best * best;
            n_nn++;
        }
    }
    *nn_mean = (n_nn > 0) ? nn_sum / (double)n_nn : 0.0;
    *nn_stdev = 0.0;
    if (n_nn > 1) {
        double v = nn_sum2 / (double)n_nn - (*nn_mean) * (*nn_mean);
        *nn_stdev = (v > 0.0) ? sqrt(v) : 0.0;
    }
    *Zmin = 1000000;
    *Zmax = 0;
    {
        double zs = 0.0;
        for (i = 0; i < sphere_num; ++i) {
            zs += (double)deg[i];
            if (deg[i] < *Zmin) *Zmin = deg[i];
            if (deg[i] > *Zmax) *Zmax = deg[i];
        }
        *Zmean = (sphere_num > 0) ? zs / (double)sphere_num : 0.0;
    }
    *n_axis_nn = axis;
    *n_diag_nn = diag;
    free(deg);
}

int main(void)
{
    RectDensePackConfig cfg;
    RectDensePackReport rep;
    FILE *fp;
    char path[512];
    double Rmean, Rmin, Rmax, nn_mean, nn_min, nn_max, nn_stdev, phi2, Zmean;
    int Zmin, Zmax, n_axis, n_diag;
    int rc;

    ensure_dirs();
    /* Capacity: denser than SC 441; allow up to ~2000 */
    if (prototype_initialize(8, 4, 2500, 8) != 0)
        return 1;
    node_num = 0;
    tet_num = 0;
    bond_num = 0;
    sphere_num = 0;

    fill_cfg(&cfg);
    printf("[E1-PACK] rect_random_dense box W=%.4f H=%.4f cx=%.4f cy=%.4f "
           "R=[%.4f,%.4f] phi_target=%.2f seed=%u\n",
           W_BLOCK, H_BLOCK, CX, CY, R_MIN, R_MAX, PHI_TARGET, SEED);

    rc = sphere_generate_rect_random_dense(&cfg, &rep);
    if (rc != 0) {
        fprintf(stderr, "[E1-PACK] pack failed rc=%d\n", rc);
        prototype_finalize();
        return 2;
    }

    /* Explicit: MultiFracS materials untouched */
    /* bond_num remains 0; kn/ks/Ft arrays unused */

    geom_metrics(&Rmean, &Rmin, &Rmax, &nn_mean, &nn_min, &nn_max, &nn_stdev,
                 &phi2, &Zmean, &Zmin, &Zmax, &n_axis, &n_diag);

    snprintf(path, sizeof(path), "%s/vtk/spheres_000000.vtk", OUT_ROOT);
    if (vtk_write_spheres(path) != 0) {
        fprintf(stderr, "[E1-PACK] vtk write failed\n");
        prototype_finalize();
        return 3;
    }

    snprintf(path, sizeof(path), "%s/log/pack_metrics.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (!fp) {
        prototype_finalize();
        return 4;
    }

    fprintf(fp, "case,B5E_E1_rdense_pack\n");
    fprintf(fp, "identity,exploratory packing swap only\n");
    fprintf(fp, "formal_pass,FORBIDDEN\n");
    fprintf(fp, "unique_variable,SC_structured_box -> rect_random_dense\n");
    fprintf(fp, "box_W,%.8e\n", W_BLOCK);
    fprintf(fp, "box_H,%.8e\n", H_BLOCK);
    fprintf(fp, "box_cx,%.8e\n", CX);
    fprintf(fp, "box_cy,%.8e\n", CY);
    fprintf(fp, "R_min_cfg,%.8e\n", R_MIN);
    fprintf(fp, "R_max_cfg,%.8e\n", R_MAX);
    fprintf(fp, "phi_target,%.8e\n", PHI_TARGET);
    fprintf(fp, "seed,%u\n", SEED);
    fprintf(fp, "\n");

    fprintf(fp, "==== GEOMETRIC_GENERATION_METRICS (this round ONLY) ====\n");
    fprintf(fp, "note,initial geometry after O'Hern packer; no MultiFracS "
            "force/Bond/indent\n");
    fprintf(fp, "generator,sphere_generate_rect_random_dense\n");
    fprintf(fp, "generator_internal_MD,uses packer-local kn/dt/damp for "
            "jamming ONLY; does NOT set proto bond kn/ks/Ft\n");
    fprintf(fp, "N,%d\n", sphere_num);
    fprintf(fp, "R_mean,%.8e\n", Rmean);
    fprintf(fp, "R_min,%.8e\n", Rmin);
    fprintf(fp, "R_max,%.8e\n", Rmax);
    fprintf(fp, "R_polydisperse,%s\n",
            (Rmax - Rmin) > 1.0e-12 ? "YES" : "NO");
    fprintf(fp, "nn_mean,%.8e\n", nn_mean);
    fprintf(fp, "nn_min,%.8e\n", nn_min);
    fprintf(fp, "nn_max,%.8e\n", nn_max);
    fprintf(fp, "nn_stdev,%.8e\n", nn_stdev);
    fprintf(fp, "phi_2D_area,%.8e\n", phi2);
    fprintf(fp, "phi_jammed_report,%.8e\n", rep.phi_jammed);
    fprintf(fp, "phi_achieved_report,%.8e\n", rep.phi_achieved);
    fprintf(fp, "phi_interior_report,%.8e\n", rep.phi_interior);
    fprintf(fp, "s_final,%.8e\n", rep.s_final);
    fprintf(fp, "Z_mean_alpha105,%.8e\n", Zmean);
    fprintf(fp, "Z_min,%d\n", Zmin);
    fprintf(fp, "Z_max,%d\n", Zmax);
    fprintf(fp, "n_contact_pairs_axis_aligned,%d\n", n_axis);
    fprintf(fp, "n_contact_pairs_near_diagonal,%d\n", n_diag);
    fprintf(fp, "lattice_fingerprint,%s\n",
            (nn_stdev < 1.0e-9 && n_diag == 0 && n_axis > 0)
                ? "ordered_axis_SC_like"
                : "disordered_random_dense");
    fprintf(fp, "pack_converged,%d\n", rep.converged);
    fprintf(fp, "n_inserted,%d\n", rep.n_inserted);
    fprintf(fp, "overlap_hard_max_geom,%.8e\n", rep.overlap_max);
    fprintf(fp, "n_overlap_pairs_geom,%d\n", rep.n_overlap_pairs);
    fprintf(fp, "\n");

    fprintf(fp, "==== MECHANICAL_STATE_METRICS (NOT EVALUATED this round) ====\n");
    fprintf(fp, "status,SKIPPED\n");
    fprintf(fp, "reason,E1-PACK geometry-only; no indent loop, no Bond force, "
            "no equilibrium under MultiFracS kn/ks/Ft\n");
    fprintf(fp, "MultiFracS_kn,NOT_SET\n");
    fprintf(fp, "MultiFracS_ks,NOT_SET\n");
    fprintf(fp, "MultiFracS_Ft,NOT_SET\n");
    fprintf(fp, "bond_num,%d\n", bond_num);
    fprintf(fp, "indent_steps,0\n");
    fprintf(fp, "F_peak,N/A\n");
    fprintf(fp, "n_broken,N/A\n");
    fprintf(fp, "\n");

    fprintf(fp, "==== COMPARE_VS_SC_BASELINE (E1 spheres_000000) ====\n");
    fprintf(fp, "SC_type,%s\n", SC_TYPE);
    fprintf(fp, "SC_N,%d\n", SC_N);
    fprintf(fp, "SC_R,%.8e\n", SC_R);
    fprintf(fp, "SC_nn,%.8e\n", SC_NN);
    fprintf(fp, "SC_phi_2D,%.8e\n", SC_PHI2);
    fprintf(fp, "SC_Z_mean,%.8e\n", SC_Z_MEAN);
    fprintf(fp, "delta_N,%d\n", sphere_num - SC_N);
    fprintf(fp, "delta_R_mean,%.8e\n", Rmean - SC_R);
    fprintf(fp, "delta_nn_mean,%.8e\n", nn_mean - SC_NN);
    fprintf(fp, "delta_phi_2D,%.8e\n", phi2 - SC_PHI2);
    fprintf(fp, "delta_Z_mean,%.8e\n", Zmean - SC_Z_MEAN);
    fprintf(fp, "SC_nn_stdev,0 (single lattice spacing)\n");
    fprintf(fp, "rdense_nn_stdev,%.8e\n", nn_stdev);
    fprintf(fp, "SC_polydisperse,NO\n");
    fprintf(fp, "rdense_polydisperse,%s\n",
            (Rmax - Rmin) > 1.0e-12 ? "YES" : "NO");
    fprintf(fp, "\n");

    fprintf(fp, "verdict,exploratory_pack_ok\n");
    fprintf(fp, "NOT_FORMAL_PASS,1\n");
    fclose(fp);

    snprintf(path, sizeof(path), "%s/log/verdict.txt", OUT_ROOT);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "exploratory_pack_ok\n");
        fprintf(fp, "NOT_FORMAL_PASS\n");
        fprintf(fp, "geometry_only\n");
        fclose(fp);
    }

    printf("[E1-PACK] N=%d Rmean=%.5f phi2=%.4f Zmean=%.3f nn_stdev=%.3e "
           "→ %s (NOT formal PASS)\n",
           sphere_num, Rmean, phi2, Zmean, nn_stdev, OUT_ROOT);

    prototype_finalize();
    return 0;
}
