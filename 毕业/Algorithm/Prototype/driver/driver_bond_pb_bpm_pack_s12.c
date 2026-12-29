/*
 * BPM_PACKED Step 1–2 only: freeze geometry + 3D box dense packing.
 * Outputs packing report with REQUIRED solid fraction / porosity.
 * No bonds, no QS, no Bond Law change, no SC/T10/V2/BR2.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "sphere_pack_box_dense.h"

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- Frozen BPM_PACKED Phase-1 geometry (Step 1) ---- */
#define OUT_DIR      "Result/Bond_PB_BPM_Packed"
#define L_BEAM       1.0
#define W_BEAM       0.01
#define H_BEAM       0.01
#define R_SPH        0.0008   /* ~6 diameters across W; SC 2x2 used 0.0025 */
#define RHO_MAT      2000.0
/* Packing-only tune knobs (Bond Law / Neighbor untouched). */
#define PHI_TARGET   0.30
#define PACK_SEED    20260825u
#define PACK_MAX_STAGE     1
#define PACK_ITER_PER_STG  40
#define PACK_DR_FRAC       0.010
#define PACK_PUSH_FRAC     0.55
#define PACK_R_START_FRAC  1.0
/* Neighbor/Builder frozen for later steps (not used here): */
#define GAP_TOL      1.0e-9
#define RCUT_SEARCH  (2.2 * R_SPH)  /* CONTACT prefilter only */

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static void write_geom_freeze(void)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/geom_freeze.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "BPM_PACKED Phase-1 geometry freeze (Step 1)\n");
    fprintf(fp, "L=%.6g  W=%.6g  H=%.6g\n", L_BEAM, W_BEAM, H_BEAM);
    fprintf(fp, "R=%.6g  (W/(2R)=%.2f diameters across width)\n",
            R_SPH, W_BEAM / (2.0 * R_SPH));
    fprintf(fp, "phi_target=%.4f  seed=%u  rho=%.6g\n",
            PHI_TARGET, PACK_SEED, RHO_MAT);
    fprintf(fp, "Later Neighbor (not run): CONTACT gap_tol=%.3e  "
                "rcut_search=%.6g\n",
            GAP_TOL, RCUT_SEARCH);
    fprintf(fp, "Bond Law: PARALLEL_MIN v0.1 frozen (not invoked this step)\n");
    fprintf(fp, "DISTANCE / SC / T10 / V2 / BR2: not used\n");
    fclose(fp);
}

static void write_pack_report(const BoxDensePackReport *r)
{
    char path[512];
    FILE *fp;
    snprintf(path, sizeof(path), "%s/report/packing_s12.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "BPM_PACKED Step 1-2 packing report\n");
    fprintf(fp, "API: sphere_generate_box_random_dense\n\n");
    fprintf(fp, "N=%d\n", r->n_spheres);
    fprintf(fp, "converged=%d\n", r->converged);
    fprintf(fp, "stages_used=%d  iters_used=%d\n",
            r->stages_used, r->iters_used);
    fprintf(fp, "R_actual=%.16e  (=R_achieved)\n", r->R);
    fprintf(fp, "R_target=%.16e\n", r->R_target);
    fprintf(fp, "R_achieved=%.16e\n", r->R_achieved);
    fprintf(fp, "V_box=%.16e\n", r->V_box);
    fprintf(fp, "V_solid=%.16e  (from R_actual)\n", r->V_solid);
    fprintf(fp, "phi_solid=%.16e   REQUIRED (gate metric)\n", r->phi_solid);
    fprintf(fp, "porosity=%.16e\n", r->porosity);
    fprintf(fp, "phi_nominal=%.16e  (N*V(R_target)/V_box; NOT gate)\n",
            r->phi_nominal);
    fprintf(fp, "phi_target=%.16e  (N selection)\n", r->phi_target);
    fprintf(fp, "overlap_pairs=%d\n", r->overlap_pairs);
    fprintf(fp, "min_lambda=%.16e\n", r->min_lambda);
    fprintf(fp, "min_dist=%.16e\n", r->min_dist);
    fprintf(fp, "min_gap_rel=%.16e\n", r->min_gap_rel);
    fprintf(fp, "\nGate (packing only; Z/orientation after bonds):\n");
    fprintf(fp, "  overlap_pairs==0 : %s\n",
            (r->overlap_pairs == 0) ? "PASS" : "FAIL");
    fprintf(fp, "  phi_solid>0 (actual R): %s  (phi=%.6f)\n",
            (r->phi_solid > 0.0) ? "PASS" : "FAIL", r->phi_solid);
    fprintf(fp, "  R_actual==R_target (for bond-ready): %s\n",
            (r->converged && r->overlap_pairs == 0) ? "PASS" : "FAIL");
    fprintf(fp, "  phi_nominal (ref only): %.6f\n", r->phi_nominal);
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/packing_s12.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "N,%d\n", r->n_spheres);
    fprintf(fp, "converged,%d\n", r->converged);
    fprintf(fp, "phi_solid,%.16e\n", r->phi_solid);
    fprintf(fp, "phi_nominal,%.16e\n", r->phi_nominal);
    fprintf(fp, "porosity,%.16e\n", r->porosity);
    fprintf(fp, "phi_target,%.16e\n", r->phi_target);
    fprintf(fp, "overlap_pairs,%d\n", r->overlap_pairs);
    fprintf(fp, "min_lambda,%.16e\n", r->min_lambda);
    fprintf(fp, "V_box,%.16e\n", r->V_box);
    fprintf(fp, "V_solid,%.16e\n", r->V_solid);
    fprintf(fp, "R_actual,%.16e\n", r->R);
    fprintf(fp, "R_target,%.16e\n", r->R_target);
    fprintf(fp, "R_achieved,%.16e\n", r->R_achieved);
    fclose(fp);
}

int main(void)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport rep;
    int need_s, rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    write_geom_freeze();

    memset(&cfg, 0, sizeof(cfg));
    cfg.xmin = 0.0;
    cfg.xmax = L_BEAM;
    cfg.ymin = -0.5 * W_BEAM;
    cfg.ymax = 0.5 * W_BEAM;
    cfg.zmin = -0.5 * H_BEAM;
    cfg.zmax = 0.5 * H_BEAM;
    cfg.R = R_SPH;
    cfg.rho = RHO_MAT;
    cfg.phi_target = PHI_TARGET;
    cfg.seed = PACK_SEED;
    cfg.sep_eps = 1.0e-6;
    cfg.R_start_frac = PACK_R_START_FRAC;
    cfg.dR_frac = PACK_DR_FRAC;
    cfg.max_stage = PACK_MAX_STAGE;
    cfg.iter_per_stage = PACK_ITER_PER_STG;
    cfg.push_frac = PACK_PUSH_FRAC;

    need_s = (int)floor(PHI_TARGET * L_BEAM * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             64;
    if (need_s < 4096) need_s = 4096;
    if (prototype_initialize(16, 16, need_s, 4) != 0) return 1;

    printf("[BPM_S12] pack-only; R=%.6g phi_target=%.3f\n", R_SPH, PHI_TARGET);
    rc = sphere_generate_box_random_dense(&cfg, &rep);
    if (rc != 0) {
        printf("[BPM_S12] packing failed rc=%d\n", rc);
        prototype_finalize();
        return 2;
    }

    write_pack_report(&rep);
    printf("[BPM_S12] N=%d phi_solid=%.4f phi_nom=%.4f overlap=%d "
           "R=%.6g R_tgt=%.6g min_lam=%.4f conv=%d\n",
           rep.n_spheres, rep.phi_solid, rep.phi_nominal, rep.overlap_pairs,
           rep.R, rep.R_target, rep.min_lambda, rep.converged);
    printf("[BPM_S12] wrote %s/report/packing_s12.txt\n", OUT_DIR);

    prototype_finalize();
    /* Bond-ready packing gate: overlap=0 AND R_actual==R_target (phi honest).
     * phi_nominal is reference only. Z/orientation gated after bonding. */
    return (rep.overlap_pairs == 0 && rep.converged &&
            rep.phi_solid > 0.0)
               ? 0
               : 3;
}
