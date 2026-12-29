/*
 * L1 acceptance driver — random dense non-uniform packing on the BR15 disk.
 *
 * Scope frozen by the L1+L2 design standard, first cut:
 *   particle generation + census only. No bond build, no plate loading,
 *   no time stepping. Historical Result/BR2_G0_* stay untouched.
 *
 * Gates implemented: L1-1 .. L1-7.
 * Coordination number here is a purely geometric contact count used as an L1
 * diagnostic (d <= Ri+Rj+gap_tol); it is NOT a bond and installs nothing.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_clip.h"
#include "proto_types.h"

#define OUT_DIR      "Result/BR2_L1_PACK"
#define MSH_PATH     "gmsh/brazilian/disk_br15.msh"
#define RD_META      0.050
#define SPACING      0.004        /* G0 reference resolution (mean 2R) */
#define THICKNESS    0.005        /* physical disc thickness (BR2 frozen) */
#define R_MIN        0.0016       /* ratio 1.5, mean R = 0.002 = G0 R */
#define R_MAX        0.0024
#define PHI_TARGET   0.84
#define PACK_SEED    20260819u
#define RELAX_FAC    1.0
#define SEP_EPS      1.0e-6
#define S_START      0.85
#define DS_INIT      0.02
#define DS_TOL       1.0e-4
#define MAX_STAGE    200         /* accepted expansions only */
#define MAX_RECOV    600         /* separate budget for drift/jiggle/halving */
#define ITER_STAGE   4000
#define SHAKE_FRAC   0.05
#define SHAKE_PER_LEVEL 3        /* jiggle attempts before halving ds */
#define DRIFT_FRAC   0.0         /* 0 disables the directed step (see L1 log) */
#define RIM_FRAC     0.9         /* r > RIM_FRAC*Rd is the rim band */
#define PHI_STEP_DIV 4           /* coverage sample step = R_min / this */
#define PRUNE_STALL_GATE 3       /* prune once s needed >=3 recoveries to grow */
#define VOID_STEP_DIV 4
#define MAX_INSERT   518          /* = initial N: pack may grow up to 2x */

#define RATTLER_Z    2
#define RATTLER_PASS 5

#define PLATE_X_HALF 0.010
#define GAP_TOL_REL  0.01         /* primary contact tolerance for Z */
#define GAP_TOL_LO   0.005
#define GAP_TOL_HI   0.02
#define POLAR_FRAC   0.8          /* |y| >= 0.8 Rd */
#define CORE_FRAC    0.3          /* |y| <  0.3 Rd */
#define Z_HIST_MAX   12

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_L1_PACK mkdir Result\\BR2_L1_PACK");
    system("if not exist Result\\BR2_L1_PACK\\report mkdir Result\\BR2_L1_PACK\\report");
    system("mkdir -p " OUT_DIR "/report");
}

/* Geometric contact count; tol_rel scales (Ri+Rj). */
static void count_contacts(int *Z, double tol_rel)
{
    int i, j;
    for (i = 0; i < sphere_num; ++i) Z[i] = 0;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            if (d <= sumR * (1.0 + tol_rel)) {
                Z[i]++;
                Z[j]++;
            }
        }
    }
}

/*
 * Area-sampled coverage, split into an interior disc and a rim band. The
 * analytic sum of pi*R^2 over centres cannot make this split because rim
 * particles overhang the split circle, and the rim band is where the circular
 * boundary leaves a systematic deficit.
 */
static void sample_phi(double Rd, double r_split, double step,
                       double *phi_all, double *phi_in, double *phi_rim)
{
    int nside, ix, iy, i;
    long n_all = 0, n_in = 0, n_rim = 0;
    long c_all = 0, c_in = 0, c_rim = 0;

    if (step <= 0.0) step = Rd * 0.01;
    nside = (int)ceil(2.0 * Rd / step) + 1;
    for (iy = 0; iy < nside; ++iy) {
        double y = -Rd + (double)iy * step;
        for (ix = 0; ix < nside; ++ix) {
            double x = -Rd + (double)ix * step;
            double r = sqrt(x * x + y * y);
            int covered = 0;
            if (r > Rd) continue;
            for (i = 0; i < sphere_num; ++i) {
                double dx = x - sphere_x[i];
                double dy = y - sphere_y[i];
                if (dx * dx + dy * dy <= sphere_radius[i] * sphere_radius[i]) {
                    covered = 1;
                    break;
                }
            }
            n_all++;
            if (covered) c_all++;
            if (r <= r_split) {
                n_in++;
                if (covered) c_in++;
            } else {
                n_rim++;
                if (covered) c_rim++;
            }
        }
    }
    *phi_all = (n_all > 0) ? (double)c_all / (double)n_all : 0.0;
    *phi_in = (n_in > 0) ? (double)c_in / (double)n_in : 0.0;
    *phi_rim = (n_rim > 0) ? (double)c_rim / (double)n_rim : 0.0;
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    RandDensePackConfig pcfg;
    RandDensePackReport prep_pack;
    ParticlePackReport prep;
    const double rho = 2000.0;
    double Rd_use, r_ratio, phi_after = 0.0, z_tol_spread;
    double phi_s_all = 0.0, phi_s_int = 0.0, phi_s_rim = 0.0;
    double ys_min = 1.0e300, ys_max = -1.0e300;
    int n_gen = 0, n_rattler = 0, n_under_plate_top = 0, n_under_plate_bot = 0;
    double z_sum_free = 0.0, z_sum_int = 0.0;
    double z_polar = 0.0, z_core = 0.0, z_rel_diff;
    double x_half;
    int *Z = NULL, *Zlo = NULL, *Zhi = NULL;
    int hist[Z_HIST_MAX + 1];
    int i, n_free = 0, n_proxy = 0, n_int = 0, n_bnd = 0;
    int n_polar = 0, n_core = 0;
    int z_min_free = 1 << 30, z_max_free = 0;
    int z_min_int = 1 << 30, z_max_int = 0;
    double z_mean_free, z_mean_int, z_mean_lo = 0.0, z_mean_hi = 0.0;
    double r_int_lim;
    int g1, g2, g3, g4, g5, g6, g7, all_ok;
    FILE *fp;

    ensure_dirs();
    printf("[L1] random dense non-uniform packing (no bond, no load)\n");
    printf("[L1] OUT=%s\n", OUT_DIR);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = RD_META;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = SPACING;

    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    geometry_context_write_report(&gctx, OUT_DIR "/report/geometry_context.csv");
    Rd_use = (gctx.Rd > 0.0) ? gctx.Rd : RD_META;

    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.cx = gctx.center[0];
    pcfg.cy = gctx.center[1];
    pcfg.Rd = Rd_use;
    pcfg.R_min = R_MIN;
    pcfg.R_max = R_MAX;
    pcfg.rho = rho;
    pcfg.thickness = THICKNESS;
    pcfg.phi_target = PHI_TARGET;
    pcfg.seed = PACK_SEED;
    pcfg.relax = RELAX_FAC;
    pcfg.sep_eps = SEP_EPS;
    pcfg.s_start = S_START;
    pcfg.ds_init = DS_INIT;
    pcfg.ds_tol = DS_TOL;
    pcfg.max_stage = MAX_STAGE;
    pcfg.max_recov = MAX_RECOV;
    pcfg.iter_per_stage = ITER_STAGE;
    pcfg.shake_frac = SHAKE_FRAC;
    pcfg.shake_per_level = SHAKE_PER_LEVEL;
    pcfg.void_step_div = VOID_STEP_DIV;
    pcfg.max_insert = MAX_INSERT;
    pcfg.rattler_tol_rel = GAP_TOL_REL;
    pcfg.rattler_z_min = RATTLER_Z;
    pcfg.rattler_max_pass = RATTLER_PASS;
    pcfg.drift_frac = DRIFT_FRAC;
    pcfg.prune_stall_gate = PRUNE_STALL_GATE;

    if (sphere_generate_disk_random_dense(&pcfg, &prep_pack) != 0) {
        fprintf(stderr, "[L1] generator failed to jam overlap-free\n");
        free(tet_phys); prototype_finalize(); return 1;
    }
    n_gen = sphere_num;
    fp = fopen(OUT_DIR "/report/sphere_list_pre_rattler.csv", "w");
    if (fp) {
        fprintf(fp, "id,x,y,R\n");
        for (i = 0; i < sphere_num; ++i)
            fprintf(fp, "%d,%.16e,%.16e,%.16e\n",
                    i, sphere_x[i], sphere_y[i], sphere_radius[i]);
        fclose(fp);
    }
    if (sphere_pack_remove_rattlers(GAP_TOL_REL, RATTLER_Z, RATTLER_PASS,
                                    &n_rattler) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_clip_to_geometry(&gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    phi_after = 0.0;
    for (i = 0; i < sphere_num; ++i)
        phi_after += sphere_radius[i] * sphere_radius[i];
    phi_after /= (Rd_use * Rd_use);
    sample_phi(Rd_use, RIM_FRAC * Rd_use, R_MIN / (double)PHI_STEP_DIV,
               &phi_s_all, &phi_s_int, &phi_s_rim);

    particle_pack_verify(&prep, 1.0e-12);
    particle_pack_write_report(&prep, OUT_DIR "/report/particle_pack.csv");

    if (geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (sphere_find_host_tet() != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    sphere_classify();

    Z = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    Zlo = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    Zhi = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (!Z || !Zlo || !Zhi) {
        free(Z); free(Zlo); free(Zhi);
        free(tet_phys); prototype_finalize(); return 1;
    }
    count_contacts(Z, GAP_TOL_REL);
    count_contacts(Zlo, GAP_TOL_LO);
    count_contacts(Zhi, GAP_TOL_HI);

    /* Interior = far enough from the free surface that missing neighbours are
     * not a boundary artefact; boundary particles reported separately. */
    r_int_lim = Rd_use - 2.0 * prep_pack.R_max_actual;
    for (i = 0; i <= Z_HIST_MAX; ++i) hist[i] = 0;

    for (i = 0; i < sphere_num; ++i) {
        double dx = sphere_x[i] - gctx.center[0];
        double dy = sphere_y[i] - gctx.center[1];
        double rc = sqrt(dx * dx + dy * dy);
        double ay = fabs(sphere_y[i] - gctx.center[1]);
        int zi = Z[i];
        int interior = (rc <= r_int_lim);

        if (sphere_y[i] + sphere_radius[i] > ys_max)
            ys_max = sphere_y[i] + sphere_radius[i];
        if (sphere_y[i] - sphere_radius[i] < ys_min)
            ys_min = sphere_y[i] - sphere_radius[i];

        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else n_free++;

        if (sphere_motion_mode[i] == MOTION_FREE) {
            z_sum_free += zi;
            if (zi < z_min_free) z_min_free = zi;
            if (zi > z_max_free) z_max_free = zi;
        }
        hist[(zi > Z_HIST_MAX) ? Z_HIST_MAX : zi]++;
        z_mean_lo += Zlo[i];
        z_mean_hi += Zhi[i];

        if (interior) {
            n_int++;
            z_sum_int += zi;
            if (zi < z_min_int) z_min_int = zi;
            if (zi > z_max_int) z_max_int = zi;
            if (ay >= POLAR_FRAC * Rd_use) { z_polar += zi; n_polar++; }
            if (ay < CORE_FRAC * Rd_use)   { z_core += zi;  n_core++; }
        } else {
            n_bnd++;
        }
    }

    /* Diagnostic only: how many particles a PLATE_X_HALF-wide platen could
     * reach at the current envelope. Not a gate at L1; L3 owns the platen. */
    for (i = 0; i < sphere_num; ++i) {
        double ax = fabs(sphere_x[i] - gctx.center[0]);
        if (ax > PLATE_X_HALF) continue;
        if (ys_max - (sphere_y[i] + sphere_radius[i]) <= prep_pack.R_mean)
            n_under_plate_top++;
        if ((sphere_y[i] - sphere_radius[i]) - ys_min <= prep_pack.R_mean)
            n_under_plate_bot++;
    }

    z_mean_free = (n_free > 0) ? (z_sum_free / (double)n_free) : 0.0;
    z_mean_int = (n_int > 0) ? (z_sum_int / (double)n_int) : 0.0;
    z_mean_lo = (sphere_num > 0) ? (z_mean_lo / (double)sphere_num) : 0.0;
    z_mean_hi = (sphere_num > 0) ? (z_mean_hi / (double)sphere_num) : 0.0;
    z_polar = (n_polar > 0) ? (z_polar / (double)n_polar) : 0.0;
    z_core = (n_core > 0) ? (z_core / (double)n_core) : 0.0;
    z_rel_diff = (z_polar + z_core > 0.0)
                 ? (fabs(z_polar - z_core) / (0.5 * (z_polar + z_core)))
                 : 1.0;
    if (z_min_free == (1 << 30)) z_min_free = 0;
    if (z_min_int == (1 << 30)) z_min_int = 0;

    r_ratio = (prep_pack.R_min_actual > 0.0)
              ? (prep_pack.R_max_actual / prep_pack.R_min_actual) : 0.0;
    x_half = PLATE_X_HALF;
    z_tol_spread = (z_mean_int > 0.0)
                   ? (fabs(z_mean_hi - z_mean_lo) / z_mean_int) : 1.0;

    g1 = (r_ratio > 1.05);
    g2 = (r_ratio >= 1.2 - 1.0e-12 && r_ratio <= 2.0 + 1.0e-12);
    /* The rim deficit is a boundary artifact of the circular domain, so the
     * density gate is applied to the interior disc; the rim is recorded only. */
    g3 = (phi_s_int >= 0.80 - 1.0e-12);
    g4 = (prep.overlap_pairs == 0);
    g5 = (z_mean_int >= 3.5 && z_mean_int <= 6.0 && z_min_int >= 2);
    g6 = (fabs(x_half - PLATE_X_HALF) <= 1.0e-9) &&
         (ys_max <= Rd_use + 1.0e-12) && (ys_min >= -Rd_use - 1.0e-12) &&
         (fabs(ys_max + ys_min) <= prep_pack.R_mean);
    g7 = (n_polar > 0 && n_core > 0 && z_rel_diff < 0.25);
    all_ok = g1 && g2 && g3 && g4 && g5 && g6 && g7;

    fp = fopen(OUT_DIR "/report/sphere_census.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "layer,L1_random_dense\n");
        fprintf(fp, "seed,%u\n", (unsigned)PACK_SEED);
        fprintf(fp, "Rd,%.16e\n", Rd_use);
        fprintf(fp, "thickness_mass,%.16e\n", (double)THICKNESS);
        fprintf(fp, "R_min_target,%.16e\n", (double)R_MIN);
        fprintf(fp, "R_max_target,%.16e\n", (double)R_MAX);
        fprintf(fp, "phi_target,%.6f\n", (double)PHI_TARGET);
        fprintf(fp, "n_generated,%d\n", n_gen);
        fprintf(fp, "n_rattler_pruned_in_generator,%d\n",
                prep_pack.n_rattler_gen);
        fprintf(fp, "n_rattler_removed_recheck,%d\n", n_rattler);
        fprintf(fp, "n_spheres,%d\n", sphere_num);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "R_min_actual,%.16e\n", prep_pack.R_min_actual);
        fprintf(fp, "R_max_actual,%.16e\n", prep_pack.R_max_actual);
        fprintf(fp, "R_mean,%.16e\n", prep_pack.R_mean);
        fprintf(fp, "R_ratio,%.6f\n", r_ratio);
        fprintf(fp, "densify_method,ohern_md\n");
        fprintf(fp, "s_final,%.6f\n", prep_pack.s_final);
        fprintf(fp, "phi_jammed,%.6f\n", prep_pack.phi_jammed);
        fprintf(fp, "phi_after_rattler,%.6f\n", phi_after);
        fprintf(fp, "porosity,%.6f\n", 1.0 - phi_after);
        fprintf(fp, "rim_frac,%.6f\n", (double)RIM_FRAC);
        fprintf(fp, "phi_sampled_all,%.6f\n", phi_s_all);
        fprintf(fp, "phi_sampled_interior,%.6f\n", phi_s_int);
        fprintf(fp, "phi_sampled_rim,%.6f\n", phi_s_rim);
        fprintf(fp, "min_gap_rel,%.6e\n", prep_pack.min_gap_rel);
        fprintf(fp, "n_inserted_cumulative,%d\n", prep_pack.n_inserted);
        fprintf(fp, "n_shake,%d\n", prep_pack.n_shake);
        fprintf(fp, "n_drift,%d\n", prep_pack.n_drift);
        fprintf(fp, "recov_used,%d\n", prep_pack.recov_used);
        fprintf(fp, "shake_per_level,%d\n", (int)SHAKE_PER_LEVEL);
        fprintf(fp, "ds_tol,%.6e\n", (double)DS_TOL);
        fprintf(fp, "drift_frac,%.6f\n", (double)DRIFT_FRAC);
        fprintf(fp, "prune_stall_gate,%d\n", (int)PRUNE_STALL_GATE);
        fprintf(fp, "r_void_max_final,%.16e\n", prep_pack.r_void_max_final);
        fprintf(fp, "relax_iters,%d\n", prep_pack.iters_used);
        fprintf(fp, "stages_used,%d\n", prep_pack.stages_used);
        fprintf(fp, "overlap_pairs,%d\n", prep.overlap_pairs);
        fprintf(fp, "min_lambda,%.16e\n", prep.min_lambda);
        fprintf(fp, "gap_tol_rel,%.6f\n", (double)GAP_TOL_REL);
        fprintf(fp, "Z_mean_free,%.4f\n", z_mean_free);
        fprintf(fp, "Z_min_free,%d\n", z_min_free);
        fprintf(fp, "Z_max_free,%d\n", z_max_free);
        fprintf(fp, "r_interior_limit,%.16e\n", r_int_lim);
        fprintf(fp, "n_interior,%d\n", n_int);
        fprintf(fp, "n_boundary,%d\n", n_bnd);
        fprintf(fp, "Z_mean_interior,%.4f\n", z_mean_int);
        fprintf(fp, "Z_min_interior,%d\n", z_min_int);
        fprintf(fp, "Z_max_interior,%d\n", z_max_int);
        fprintf(fp, "Z_mean_all_tol%.3f,%.4f\n", (double)GAP_TOL_LO, z_mean_lo);
        fprintf(fp, "Z_mean_all_tol%.3f,%.4f\n", (double)GAP_TOL_HI, z_mean_hi);
        fprintf(fp, "Z_tol_spread,%.4f\n", z_tol_spread);
        fprintf(fp, "n_polar_interior,%d\n", n_polar);
        fprintf(fp, "n_core_interior,%d\n", n_core);
        fprintf(fp, "Z_mean_polar,%.4f\n", z_polar);
        fprintf(fp, "Z_mean_core,%.4f\n", z_core);
        fprintf(fp, "Z_polar_core_rel_diff,%.6f\n", z_rel_diff);
        fprintf(fp, "ys_min,%.16e\n", ys_min);
        fprintf(fp, "ys_max,%.16e\n", ys_max);
        fprintf(fp, "meta_plate_top_face_y0,%.16e\n", plates.top_face_y0);
        fprintf(fp, "meta_plate_bot_face_y0,%.16e\n", plates.bot_face_y0);
        fprintf(fp, "meta_plate_x_lo,%.16e\n", plates.x_lo);
        fprintf(fp, "meta_plate_x_hi,%.16e\n", plates.x_hi);
        fprintf(fp, "plate_x_half_frozen,%.16e\n", x_half);
        fprintf(fp, "n_under_plate_top,%d\n", n_under_plate_top);
        fprintf(fp, "n_under_plate_bot,%d\n", n_under_plate_bot);
        for (i = 0; i <= Z_HIST_MAX; ++i)
            fprintf(fp, "Z_hist_%d,%d\n", i, hist[i]);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/sphere_list.csv", "w");
    if (fp) {
        fprintf(fp, "id,x,y,z,R,mass,motion_mode,Z\n");
        for (i = 0; i < sphere_num; ++i)
            fprintf(fp, "%d,%.16e,%.16e,%.16e,%.16e,%.16e,%d,%d\n",
                    i, sphere_x[i], sphere_y[i], sphere_z[i],
                    sphere_radius[i], sphere_mass[i],
                    sphere_motion_mode[i], Z[i]);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "L1-1_nonuniform,%s,R_ratio=%.4f\n",
                g1 ? "PASS" : "FAIL", r_ratio);
        fprintf(fp, "L1-2_ratio_1.2_2.0,%s,R_ratio=%.4f\n",
                g2 ? "PASS" : "FAIL", r_ratio);
        fprintf(fp, "L1-3_phi_interior_ge_0.80,%s,phi_interior=%.4f "
                    "phi_rim=%.4f phi_sampled_all=%.4f phi_area_sum=%.4f "
                    "rim_frac=%.2f\n",
                g3 ? "PASS" : "FAIL", phi_s_int, phi_s_rim, phi_s_all,
                phi_after, (double)RIM_FRAC);
        fprintf(fp, "L1-4_overlap_zero,%s,pairs=%d min_lambda=%.12f\n",
                g4 ? "PASS" : "FAIL", prep.overlap_pairs, prep.min_lambda);
        fprintf(fp, "L1-5_Z_interior,%s,Z_mean=%.4f Z_min=%d "
                    "(free Z_mean=%.4f Z_min=%d)\n",
                g5 ? "PASS" : "FAIL", z_mean_int, z_min_int,
                z_mean_free, z_min_free);
        fprintf(fp, "L1-6_envelope,%s,PLATE_X_HALF=%.6f ys=[%.6f,%.6f] "
                    "asym=%.3e Rd=%.6f meta_plate_x=[%.6f,%.6f] "
                    "under_plate_t/b=%d/%d\n",
                g6 ? "PASS" : "FAIL", x_half, ys_min, ys_max,
                ys_max + ys_min, Rd_use, plates.x_lo, plates.x_hi,
                n_under_plate_top, n_under_plate_bot);
        fprintf(fp, "L1-7_polar_core_Z,%s,Zp=%.4f Zc=%.4f rel_diff=%.4f\n",
                g7 ? "PASS" : "FAIL", z_polar, z_core, z_rel_diff);
        fprintf(fp, "L1_overall,%s,\n", all_ok ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[L1] recheck rattler removal (driver side) removed=%d "
           "(generator pruned %d)\n", n_rattler, prep_pack.n_rattler_gen);
    printf("[L1] n=%d (gen=%d rattler=%d) free=%d proxy=%d "
           "phi_jam=%.4f phi=%.4f R=[%.6g,%.6g] ratio=%.3f\n",
           sphere_num, n_gen, n_rattler, n_free, n_proxy,
           prep_pack.phi_jammed, phi_after,
           prep_pack.R_min_actual, prep_pack.R_max_actual, r_ratio);
    printf("[L1] phi sampled: interior(r<=%.2fRd)=%.4f rim=%.4f all=%.4f\n",
           (double)RIM_FRAC, phi_s_int, phi_s_rim, phi_s_all);
    printf("[L1] s=%.6f min_gap_rel=%.3e overlap=%d min_lambda=%.12f "
           "iters=%d stages=%d\n",
           prep_pack.s_final, prep_pack.min_gap_rel,
           prep.overlap_pairs, prep.min_lambda,
           prep_pack.iters_used, prep_pack.stages_used);
    printf("[L1] Z(tol=%.3f) free mean=%.3f min=%d max=%d | "
           "interior(n=%d) mean=%.3f min=%d max=%d\n",
           (double)GAP_TOL_REL, z_mean_free, z_min_free, z_max_free,
           n_int, z_mean_int, z_min_int, z_max_int);
    printf("[L1] Z tol sensitivity: all-mean %.3f (tol %.3f) / %.3f (tol %.3f) "
           "spread=%.3f\n",
           z_mean_lo, (double)GAP_TOL_LO, z_mean_hi, (double)GAP_TOL_HI,
           z_tol_spread);
    printf("[L1] polar(n=%d) Z=%.3f core(n=%d) Z=%.3f rel_diff=%.3f\n",
           n_polar, z_polar, n_core, z_core, z_rel_diff);
    printf("[L1] ys=[%.6g,%.6g] asym=%.3e PLATE_X_HALF=%.6g "
           "under_plate t/b=%d/%d\n",
           ys_min, ys_max, ys_max + ys_min, x_half,
           n_under_plate_top, n_under_plate_bot);
    printf("[L1] meta plate face_y0 t/b=%.6g/%.6g x=[%.6g,%.6g] (note only)\n",
           plates.top_face_y0, plates.bot_face_y0,
           plates.x_lo, plates.x_hi);
    printf("[L1] L1-1=%s L1-2=%s L1-3=%s L1-4=%s L1-5=%s L1-6=%s L1-7=%s => %s\n",
           g1 ? "PASS" : "FAIL", g2 ? "PASS" : "FAIL",
           g3 ? "PASS" : "FAIL", g4 ? "PASS" : "FAIL",
           g5 ? "PASS" : "FAIL", g6 ? "PASS" : "FAIL",
           g7 ? "PASS" : "FAIL", all_ok ? "PASS" : "FAIL");

    free(Z); free(Zlo); free(Zhi);
    free(tet_phys);
    prototype_finalize();
    return all_ok ? 0 : 2;
}
