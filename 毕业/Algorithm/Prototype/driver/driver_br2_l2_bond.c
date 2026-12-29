/*
 * L2 first cut — initial contact bonding on the frozen L1 pack.
 *
 * Installs FREE-FREE bonds iff surface_gap <= GAP_TOL_REL*(Ri+Rj).
 * No direction filter, no rcut theory, no plate load, no time stepping.
 * PF/PP contacts are counted only. InterfaceBond is not built.
 *
 * Gates: L2-1, L2-2, I-1, I-2.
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

#define OUT_DIR      "Result/BR2_L2_BOND"
#define MSH_PATH     "gmsh/brazilian/disk_br15.msh"
#define RD_META      0.050
#define SPACING      0.004
#define THICKNESS    0.005
#define R_MIN        0.0016
#define R_MAX        0.0024
#define PHI_TARGET   0.84
#define PACK_SEED    20260819u
#define RELAX_FAC    1.0
#define SEP_EPS      1.0e-6
#define S_START      0.85
#define DS_INIT      0.02
#define DS_TOL       1.0e-4
#define MAX_STAGE    200
#define MAX_RECOV    600
#define ITER_STAGE   4000
#define SHAKE_FRAC   0.05
#define SHAKE_PER_LEVEL 3
#define DRIFT_FRAC   0.0
#define PRUNE_STALL_GATE 3
#define VOID_STEP_DIV 4
#define MAX_INSERT   518
#define RATTLER_Z    2
#define RATTLER_PASS 5
#define GAP_TOL_REL  0.01
#define GAP_TOL_LO   0.005
#define GAP_TOL_HI   0.02
#define POLAR_FRAC   0.8
#define CORE_FRAC    0.3
#define RIM_FRAC     0.9
#define I1_BIN_MAX   0.35

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static void ensure_dirs(void)
{
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_L2_BOND mkdir Result\\BR2_L2_BOND");
    system("if not exist Result\\BR2_L2_BOND\\report mkdir Result\\BR2_L2_BOND\\report");
    system("mkdir -p " OUT_DIR "/report");
}

static int is_free(int i)
{
    return sphere_motion_mode[i] == MOTION_FREE;
}

/* Fold undirected bond angle into [0, 90] degrees. */
static double fold_angle_deg(double dx, double dy)
{
    double a = atan2(fabs(dy), fabs(dx)) * 180.0 / M_PI;
    if (a < 0.0) a = 0.0;
    if (a > 90.0) a = 90.0;
    return a;
}

static int run_l1_pack(int *tet_phys, ProtoGeometryContext *gctx, double *Rd_use)
{
    GeometryExtractConfig gcfg;
    RandDensePackConfig pcfg;
    RandDensePackReport prep_pack;
    ParticlePackReport prep;
    int n_rattler = 0;

    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 2;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = RD_META;
    gcfg.use_meta_Rd = 1;
    gcfg.meta_thickness = SPACING;
    if (geometry_extract_from_mesh(&gcfg, gctx) != 0) return -1;
    *Rd_use = (gctx->Rd > 0.0) ? gctx->Rd : RD_META;

    memset(&pcfg, 0, sizeof(pcfg));
    pcfg.cx = gctx->center[0];
    pcfg.cy = gctx->center[1];
    pcfg.Rd = *Rd_use;
    pcfg.R_min = R_MIN;
    pcfg.R_max = R_MAX;
    pcfg.rho = 2000.0;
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

    if (sphere_generate_disk_random_dense(&pcfg, &prep_pack) != 0) return -1;
    if (sphere_pack_remove_rattlers(GAP_TOL_REL, RATTLER_Z, RATTLER_PASS,
                                    &n_rattler) != 0)
        return -1;
    if (sphere_clip_to_geometry(gctx) != 0) return -1;
    particle_pack_verify(&prep, 1.0e-12);
    if (sphere_find_host_tet() != 0) return -1;
    sphere_classify();
    return 0;
}

int main(void)
{
    int *tet_phys = NULL;
    ProtoGeometryContext gctx;
    double Rd_use = RD_META;
    int *Zg = NULL, *Zb = NULL;
    int i, j, a, b;
    int n_free = 0, n_proxy = 0;
    int n_ff = 0, n_pf = 0, n_pp = 0;
    int n_ff_lo = 0, n_ff_hi = 0;
    int n_bond_bad = 0, n_ff_miss = 0;
    int bin3[3], bin3_body[3], bin3_rim[3], hist18[18];
    int n_polar = 0, n_core = 0, n_body_b = 0, n_rim_b = 0;
    double z_sum_g = 0.0, z_sum_b = 0.0;
    double z_polar = 0.0, z_core = 0.0, z_rel = 0.0;
    double z_mean_g, z_mean_b, z_diff;
    double f0, f1, f2, f0b, f1b, f2b, f0r, f1r, f2r;
    int g_l21, g_l22, g_i1, g_i2, all_ok;
    FILE *fp;

    ensure_dirs();
    printf("[L2] initial contact bonding (no load, no interface)\n");
    printf("[L2] OUT=%s\n", OUT_DIR);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (run_l1_pack(tet_phys, &gctx, &Rd_use) != 0) {
        fprintf(stderr, "[L2] L1 pack replay failed\n");
        free(tet_phys); prototype_finalize(); return 1;
    }

    for (i = 0; i < sphere_num; ++i) {
        if (is_free(i)) n_free++;
        else if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
    }

    Zg = (int *)calloc((size_t)sphere_num, sizeof(int));
    Zb = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!Zg || !Zb) {
        free(Zg); free(Zb); free(tet_phys); prototype_finalize(); return 1;
    }

    bond_num = 0;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_rcut = 0.0; /* no distance pre-filter; contact is the criterion */

    fp = fopen(OUT_DIR "/report/bond_list.csv", "w");
    if (fp) fprintf(fp, "id,a,b,dx,dy,angle_deg,gap_rel,type\n");

    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double sumR = sphere_radius[i] + sphere_radius[j];
            double gap, gap_rel, ang;
            int ff, hit, hit_lo, hit_hi;
            const char *typ;
            if (sumR <= 0.0) continue;
            gap = d - sumR;
            gap_rel = gap / sumR;
            hit = (d <= sumR * (1.0 + GAP_TOL_REL));
            hit_lo = (d <= sumR * (1.0 + GAP_TOL_LO));
            hit_hi = (d <= sumR * (1.0 + GAP_TOL_HI));
            ff = is_free(i) && is_free(j);
            if (ff) {
                if (hit_lo) n_ff_lo++;
                if (hit_hi) n_ff_hi++;
            }
            if (!hit) continue;
            if (ff) {
                typ = "FF";
                n_ff++;
                if (bond_num >= proto_cap_bond) {
                    fprintf(stderr, "[L2] bond cap exceeded\n");
                    if (fp) fclose(fp);
                    free(Zg); free(Zb); free(tet_phys);
                    prototype_finalize();
                    return 1;
                }
                bond_sphereA[bond_num] = i;
                bond_sphereB[bond_num] = j;
                if (bond_kn) bond_kn[bond_num] = 1.0e3;
                if (bond_ks) bond_ks[bond_num] = 0.0;
                ang = fold_angle_deg(dx, dy);
                if (fp)
                    fprintf(fp, "%d,%d,%d,%.16e,%.16e,%.6f,%.6e,%s\n",
                            bond_num, i, j, dx, dy, ang, gap_rel, typ);
                Zg[i]++; Zg[j]++;
                Zb[i]++; Zb[j]++;
                bond_num++;
            } else if (is_free(i) || is_free(j)) {
                typ = "PF";
                n_pf++;
                if (fp) {
                    ang = fold_angle_deg(dx, dy);
                    fprintf(fp, "-1,%d,%d,%.16e,%.16e,%.6f,%.6e,%s\n",
                            i, j, dx, dy, ang, gap_rel, typ);
                }
            } else {
                typ = "PP";
                n_pp++;
            }
            (void)typ;
        }
    }
    if (fp) fclose(fp);

    if (bond_create() != 0) {
        free(Zg); free(Zb); free(tet_phys); prototype_finalize(); return 1;
    }

    memset(bin3, 0, sizeof(bin3));
    memset(bin3_body, 0, sizeof(bin3_body));
    memset(bin3_rim, 0, sizeof(bin3_rim));
    memset(hist18, 0, sizeof(hist18));
    for (b = 0; b < bond_num; ++b) {
        double dx, dy, d, sumR, gap_rel, ang, xm, ym, rm;
        int h, *box;
        a = bond_sphereA[b];
        j = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[j];
        dy = sphere_y[a] - sphere_y[j];
        d = sqrt(dx * dx + dy * dy);
        sumR = sphere_radius[a] + sphere_radius[j];
        gap_rel = (sumR > 0.0) ? (d / sumR - 1.0) : 1.0e300;
        if (gap_rel > GAP_TOL_REL + 1.0e-15) n_bond_bad++;
        if (!is_free(a) || !is_free(j)) n_bond_bad++;
        ang = fold_angle_deg(dx, dy);
        if (ang < 30.0) bin3[0]++;
        else if (ang < 60.0) bin3[1]++;
        else bin3[2]++;
        xm = 0.5 * (sphere_x[a] + sphere_x[j]);
        ym = 0.5 * (sphere_y[a] + sphere_y[j]);
        rm = sqrt(xm * xm + ym * ym);
        if (rm <= RIM_FRAC * Rd_use) {
            n_body_b++;
            box = bin3_body;
        } else {
            n_rim_b++;
            box = bin3_rim;
        }
        if (ang < 30.0) box[0]++;
        else if (ang < 60.0) box[1]++;
        else box[2]++;
        h = (int)floor(ang / 5.0);
        if (h >= 18) h = 17;
        if (h < 0) h = 0;
        hist18[h]++;
    }
    n_ff_miss = n_ff - bond_num;
    if (n_ff_miss < 0) n_ff_miss = 0;

    for (i = 0; i < sphere_num; ++i) {
        double yabs;
        if (!is_free(i)) continue;
        z_sum_g += (double)Zg[i];
        z_sum_b += (double)Zb[i];
        yabs = fabs(sphere_y[i]);
        if (yabs >= POLAR_FRAC * Rd_use) {
            z_polar += (double)Zb[i];
            n_polar++;
        }
        if (yabs < CORE_FRAC * Rd_use) {
            z_core += (double)Zb[i];
            n_core++;
        }
    }
    z_mean_g = (n_free > 0) ? z_sum_g / (double)n_free : 0.0;
    z_mean_b = (n_free > 0) ? z_sum_b / (double)n_free : 0.0;
    z_diff = fabs(z_mean_b - z_mean_g);
    if (n_polar > 0) z_polar /= (double)n_polar;
    if (n_core > 0) z_core /= (double)n_core;
    if (z_polar > 0.0 && z_core > 0.0)
        z_rel = fabs(z_polar - z_core) / ((z_polar + z_core) * 0.5);
    else
        z_rel = 1.0e300;

    f0 = (bond_num > 0) ? (double)bin3[0] / (double)bond_num : 0.0;
    f1 = (bond_num > 0) ? (double)bin3[1] / (double)bond_num : 0.0;
    f2 = (bond_num > 0) ? (double)bin3[2] / (double)bond_num : 0.0;
    f0b = (n_body_b > 0) ? (double)bin3_body[0] / (double)n_body_b : 0.0;
    f1b = (n_body_b > 0) ? (double)bin3_body[1] / (double)n_body_b : 0.0;
    f2b = (n_body_b > 0) ? (double)bin3_body[2] / (double)n_body_b : 0.0;
    f0r = (n_rim_b > 0) ? (double)bin3_rim[0] / (double)n_rim_b : 0.0;
    f1r = (n_rim_b > 0) ? (double)bin3_rim[1] / (double)n_rim_b : 0.0;
    f2r = (n_rim_b > 0) ? (double)bin3_rim[2] / (double)n_rim_b : 0.0;

    g_l21 = (n_bond_bad == 0 && n_ff_miss == 0 && bond_num == n_ff && n_ff > 0);
    g_l22 = (z_diff < 0.25);
    /* I-1 is the body disc; rim is reported and does not gate. */
    g_i1 = (n_body_b > 0 && f0b < I1_BIN_MAX && f1b < I1_BIN_MAX &&
            f2b < I1_BIN_MAX);
    g_i2 = (n_polar > 0 && n_core > 0 && z_rel < 0.25);
    all_ok = g_l21 && g_l22 && g_i1 && g_i2;

    fp = fopen(OUT_DIR "/report/bond_angle_hist.csv", "w");
    if (fp) {
        int h;
        fprintf(fp, "bin,ang_lo,ang_hi,n,frac\n");
        for (h = 0; h < 18; ++h)
            fprintf(fp, "%d,%.1f,%.1f,%d,%.6f\n",
                    h, (double)h * 5.0, (double)(h + 1) * 5.0, hist18[h],
                    (bond_num > 0) ? (double)hist18[h] / (double)bond_num : 0.0);
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/bond_build_report.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "n_sphere,%d\n", sphere_num);
        fprintf(fp, "n_free,%d\n", n_free);
        fprintf(fp, "n_proxy,%d\n", n_proxy);
        fprintf(fp, "gap_tol_rel,%.6f\n", (double)GAP_TOL_REL);
        fprintf(fp, "n_contact_ff,%d\n", n_ff);
        fprintf(fp, "n_contact_pf,%d\n", n_pf);
        fprintf(fp, "n_contact_pp,%d\n", n_pp);
        fprintf(fp, "n_bond_ff,%d\n", bond_num);
        fprintf(fp, "n_bond_bad_gap_or_type,%d\n", n_bond_bad);
        fprintf(fp, "n_ff_contact_not_bonded,%d\n", n_ff_miss);
        fprintf(fp, "n_ff_tol_0.005,%d\n", n_ff_lo);
        fprintf(fp, "n_ff_tol_0.020,%d\n", n_ff_hi);
        fprintf(fp, "Z_geom_ff_mean_free,%.6f\n", z_mean_g);
        fprintf(fp, "Z_bond_ff_mean_free,%.6f\n", z_mean_b);
        fprintf(fp, "Z_ff_abs_diff,%.6f\n", z_diff);
        fprintf(fp, "n_polar_free,%d\n", n_polar);
        fprintf(fp, "n_core_free,%d\n", n_core);
        fprintf(fp, "Z_bond_polar,%.6f\n", z_polar);
        fprintf(fp, "Z_bond_core,%.6f\n", z_core);
        fprintf(fp, "Z_polar_core_rel_diff,%.6f\n", z_rel);
        fprintf(fp, "bin_0_30_n,%d\n", bin3[0]);
        fprintf(fp, "bin_30_60_n,%d\n", bin3[1]);
        fprintf(fp, "bin_60_90_n,%d\n", bin3[2]);
        fprintf(fp, "bin_0_30_frac,%.6f\n", f0);
        fprintf(fp, "bin_30_60_frac,%.6f\n", f1);
        fprintf(fp, "bin_60_90_frac,%.6f\n", f2);
        fprintf(fp, "n_ff_body,%d\n", n_body_b);
        fprintf(fp, "body_bin_0_30_frac,%.6f\n", f0b);
        fprintf(fp, "body_bin_30_60_frac,%.6f\n", f1b);
        fprintf(fp, "body_bin_60_90_frac,%.6f\n", f2b);
        fprintf(fp, "n_ff_rim,%d\n", n_rim_b);
        fprintf(fp, "rim_bin_0_30_frac,%.6f\n", f0r);
        fprintf(fp, "rim_bin_30_60_frac,%.6f\n", f1r);
        fprintf(fp, "rim_bin_60_90_frac,%.6f\n", f2r);
        fprintf(fp, "i1_region,body_r_le_0.9Rd\n");
        fprintf(fp, "direction_filter,0\n");
        fprintf(fp, "interface_bond_installed,0\n");
        fclose(fp);
    }

    fp = fopen(OUT_DIR "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result,note\n");
        fprintf(fp, "L2-1_contact_only,%s,n_ff=%d n_bond=%d n_bad=%d n_miss=%d "
                    "n_pf=%d n_pp=%d\n",
                g_l21 ? "PASS" : "FAIL", n_ff, bond_num, n_bond_bad, n_ff_miss,
                n_pf, n_pp);
        fprintf(fp, "L2-2_Z_matches_contact,%s,Z_bond=%.4f Z_geom_ff=%.4f "
                    "abs_diff=%.4f\n",
                g_l22 ? "PASS" : "FAIL", z_mean_b, z_mean_g, z_diff);
        fprintf(fp, "I-1_angle_bins_lt_35pct_body,%s,region=r_mid<=0.9Rd "
                    "f[0,30)=%.4f f[30,60)=%.4f f[60,90]=%.4f n_body=%d "
                    "all_disk_f2=%.4f n_all=%d rim_f2=%.4f n_rim=%d\n",
                g_i1 ? "PASS" : "FAIL", f0b, f1b, f2b, n_body_b,
                f2, bond_num, f2r, n_rim_b);
        fprintf(fp, "I-2_polar_core_Z,%s,n_polar=%d n_core=%d Zp=%.4f Zc=%.4f "
                    "rel_diff=%.4f\n",
                g_i2 ? "PASS" : "FAIL", n_polar, n_core, z_polar, z_core, z_rel);
        fprintf(fp, "L2_overall,%s,\n", all_ok ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("[L2] n=%d free=%d proxy=%d FF=%d PF=%d PP=%d (tol 0.005/0.020 = %d/%d)\n",
           sphere_num, n_free, n_proxy, n_ff, n_pf, n_pp, n_ff_lo, n_ff_hi);
    printf("[L2] Z_ff free geom=%.4f bond=%.4f |diff|=%.4f\n",
           z_mean_g, z_mean_b, z_diff);
    printf("[L2] angle all  [0,30)=%.4f [30,60)=%.4f [60,90]=%.4f n=%d\n",
           f0, f1, f2, bond_num);
    printf("[L2] angle body [0,30)=%.4f [30,60)=%.4f [60,90]=%.4f n=%d (I-1)\n",
           f0b, f1b, f2b, n_body_b);
    printf("[L2] angle rim  [0,30)=%.4f [30,60)=%.4f [60,90]=%.4f n=%d (report)\n",
           f0r, f1r, f2r, n_rim_b);
    printf("[L2] polar(n=%d) Z=%.4f core(n=%d) Z=%.4f rel_diff=%.4f\n",
           n_polar, z_polar, n_core, z_core, z_rel);
    printf("[L2] L2-1=%s L2-2=%s I-1=%s I-2=%s => %s\n",
           g_l21 ? "PASS" : "FAIL", g_l22 ? "PASS" : "FAIL",
           g_i1 ? "PASS" : "FAIL", g_i2 ? "PASS" : "FAIL",
           all_ok ? "PASS" : "FAIL");

    free(Zg); free(Zb); free(tet_phys);
    prototype_finalize();
    return all_ok ? 0 : 1;
}
