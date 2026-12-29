/*
 * Irazu51 pure DEM Brazilian 鈥?B0 / S5 reference (no FEM, no Proxy).
 *
 * Align strip L (BR2_D3_STRIP_FRAC_IRAZU51_L): Rd/t/R, MAT, U_LOAD, A6 polar,
 * SPRING_CENTER. Full-disk gsettle (protocol: Pure DEM = full disk).
 * S5 primary (VERIF_S5): P_dem = 0.5*(|R_top.dem|+|R_bot.dem|)
 *   epsilon = |P_dem_pure - P_dem_strip| / P_dem_strip  (frozen denom)
 * Soft/crack = INFO only; do not fail S5 on post-peak.
 * OUT: Result/BR2_IRAZU_PUREDEM/ + Result/S5_IRAZU51_L/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#ifndef isfinite
#ifdef _MSC_VER
#define isfinite(x) _finite(x)
#endif
#endif

#include "proto_api.h"
#include "mesh_import.h"
#include "geometry_extractor.h"
#include "sphere_pack_cyl_gsettle.h"
#include "body_types.h"
#include "contact_plate.h"
#include "vtk_detail.h"
#include "br2_3d_irazu_spec.h"
#include "candidate_pair.h"
#include "interaction_build.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define OUT_DIR   "Result/BR2_IRAZU_PUREDEM"
#define S5_OUT    "Result/S5_IRAZU51_L"
#define STRIP_PDEM_CSV \
    "Result/BR2_D3_STRIP_FRAC_IRAZU51_L/report/p_dem_peak.csv"
#define U_LOAD    2.5e-4
#define T_RAMP    3.0e-3
#define DT_LOAD   2.0e-8
#define STEPS     250000
#define SAMPLE_EVERY 200
#define PRINT_EVERY  10000
#define VTK_EVERY    10000
#define VTK_MAX_FRAMES 40
#define POSTPEAK_FRAC 0.80
#define PEAK_HOLD_STEPS 500
#define Y_FB_TOL  0.40
#define PLATE_H_DISP 0.002
#define S5_TOL    0.20

/* A8-equivalent soft for Pure (no FEM): same damage law as Strip L. */
#define DAMAGE_ALPHA  0.98
#define E_FLOOR_FRAC  0.02
#define KN_FLOOR_FRAC 0.02
#define FT_FLOOR_FRAC 0.02

static double *g_ft0_a8 = NULL;
static double *g_kn0_a8 = NULL;
static double *g_ks0_a8 = NULL;

static void broken_y_extent_pure(double *ymin, double *ymax, int *n_out)
{
    int b, n = 0;
    double ylo = 1e300, yhi = -1e300;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double y;
        if (bond_active[b] != BOND_BROKEN) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        y = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (y < ylo) ylo = y;
        if (y > yhi) yhi = y;
        n++;
    }
    *ymin = (n > 0) ? ylo : 0.0;
    *ymax = (n > 0) ? yhi : 0.0;
    if (n_out) *n_out = n;
}

static double crack_damage_pure(int n_brk, int n_bond_tot, double y_ext_over_R)
{
    double db = 0.0, dy = y_ext_over_R;
    if (n_bond_tot > 0) db = (double)n_brk / (double)n_bond_tot;
    if (dy < 0.0) dy = 0.0;
    if (dy > 1.0) dy = 1.0;
    if (db < 0.0) db = 0.0;
    if (db > 1.0) db = 1.0;
    return (db > dy) ? db : dy;
}

static double damage_scale_pure(double d, double floor_frac)
{
    double s = 1.0 - DAMAGE_ALPHA * d;
    if (s < floor_frac) s = floor_frac;
    return s;
}

static void apply_plate_kn_damage_pure(PlateContact *top, PlateContact *bot,
                                       double kn0, double d)
{
    double kn = kn0 * damage_scale_pure(d, KN_FLOOR_FRAC);
    top->kn = kn;
    bot->kn = kn;
}

static void apply_ff_stiffness_damage_pure(double E_eff, double nu)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double Ri, Rj, Rb, L0, A, kn, ks;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        Ri = sphere_radius[a];
        Rj = sphere_radius[c];
        Rb = (Ri < Rj) ? Ri : Rj;
        L0 = bond_L0[b];
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E_eff * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
    }
}

static void apply_ff_capacity_damage_pure(double d)
{
    double s = damage_scale_pure(d, FT_FLOOR_FRAC);
    int b;
    if (!g_ft0_a8) return;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_ft[b] = g_ft0_a8[b] * s;
    }
}

static int snapshot_a8_capacity(void)
{
    int b;
    free(g_ft0_a8);
    free(g_kn0_a8);
    free(g_ks0_a8);
    g_ft0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_kn0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    g_ks0_a8 = (double *)malloc(sizeof(double) * (size_t)bond_num);
    if (!g_ft0_a8 || !g_kn0_a8 || !g_ks0_a8) return -1;
    for (b = 0; b < bond_num; ++b) {
        g_ft0_a8[b] = bond_ft[b];
        g_kn0_a8[b] = bond_kn[b];
        g_ks0_a8[b] = bond_ks[b];
    }
    return 0;
}


static const int FEM_SPECIMEN_IDS[1] = {1};
static PlateContact *g_top, *g_bot;

static double plate_p_dem(const PlateContact *a, const PlateContact *b)
{
    return 0.5 * (fabs(a->reaction_dem) + fabs(b->reaction_dem));
}

static int read_csv_metric(const char *path, const char *key, double *out)
{
    FILE *fp;
    char line[512], k[128];
    double v;
    *out = 0.0;
    fp = fopen(path, "r");
    if (!fp) return 0;
    while (fgets(line, sizeof(line), fp)) {
        if (sscanf(line, "%127[^,],%lf", k, &v) != 2) continue;
        if (strcmp(k, key) == 0) {
            *out = v;
            fclose(fp);
            return 1;
        }
    }
    fclose(fp);
    return 0;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_IRAZU_PUREDEM mkdir Result\\BR2_IRAZU_PUREDEM");
    system("if not exist Result\\BR2_IRAZU_PUREDEM\\report mkdir Result\\BR2_IRAZU_PUREDEM\\report");
    system("if not exist Result\\BR2_IRAZU_PUREDEM\\curve mkdir Result\\BR2_IRAZU_PUREDEM\\curve");
    system("if not exist Result\\BR2_IRAZU_PUREDEM\\vtk mkdir Result\\BR2_IRAZU_PUREDEM\\vtk");
    system("if not exist Result\\S5_IRAZU51_L mkdir Result\\S5_IRAZU51_L");
    system("if not exist Result\\S5_IRAZU51_L\\report mkdir Result\\S5_IRAZU51_L\\report");
#else
    system("mkdir -p " OUT_DIR "/report " OUT_DIR "/curve " OUT_DIR "/vtk");
    system("mkdir -p " S5_OUT "/report");
#endif
}

static void body_registry(ProtoBody *out, int *n_out)
{
    ProtoBody *b;
    *n_out = 3;
    b = &out[0];
    b->id = 0; b->type = BODY_SPECIMEN; b->name = "Specimen";
    b->n_phys = 1; b->phys_ids[0] = 1;
    b->tet_count = 0; b->allow_sphere = 1; b->allow_bond = 1;
    b = &out[1];
    b->id = 1; b->type = BODY_RIGID; b->name = "TopPlate";
    b->n_phys = 1; b->phys_ids[0] = 5;
    b->tet_count = 0; b->allow_sphere = 0; b->allow_bond = 0;
    b = &out[2];
    b->id = 2; b->type = BODY_RIGID; b->name = "BottomPlate";
    b->n_phys = 1; b->phys_ids[0] = 4;
    b->tet_count = 0; b->allow_sphere = 0; b->allow_bond = 0;
}

static void set_all_free(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_hostTet[i] = HOST_INVALID;
    }
}

static void dem_damp(double a)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_vx[i] *= a;
        sphere_vy[i] *= a;
        sphere_vz[i] *= a;
    }
}

static void pure_dem_step(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
    sphere_clear_force();
    bond_compute_force();
    dem_damp(0.98);
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
    dem_step();
}

static int count_broken(void)
{
    int b, n = 0;
    for (b = 0; b < bond_num; ++b)
        if (bond_active[b] == BOND_BROKEN) n++;
    return n;
}

static int install_ff_bonds(double R)
{
    CandidateList cands;
    int i, j, n_ff = 0;
    double gap_tol = 0.05 * R;

    proto_sphere_radius = R;
    proto_bond_rcut = 2.2 * R;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = gap_tol;
    bond_num = 0;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx, dy, dz, d, sumR, gap;
            dx = sphere_x[i] - sphere_x[j];
            dy = sphere_y[i] - sphere_y[j];
            dz = sphere_z[i] - sphere_z[j];
            d = sqrt(dx * dx + dy * dy + dz * dz);
            sumR = sphere_radius[i] + sphere_radius[j];
            gap = d - sumR;
            if (gap > gap_tol) continue;
            if (candidate_list_push(&cands, i, j, d, gap,
                                    CAND_SRC_CONTACT) != 0) {
                candidate_list_free(&cands);
                return -1;
            }
            n_ff++;
        }
    }
    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    candidate_list_free(&cands);
    printf("[PUREDEM] FF_cand=%d bond_num=%d\n", n_ff, bond_num);
    return (bond_num > 0) ? 0 : -1;
}

/* Match strip L / A6 polar Ft; larger U_LOAD for full-disk soft. */
static void calibrate_L_and_ft(double E, double nu, double ft, double Rd)
{
    int b;
    proto_bond_mech_law = BOND_MECH_SPRING_CENTER;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double Ri = sphere_radius[a], Rj = sphere_radius[c];
        double Rb = (Ri < Rj) ? Ri : Rj;
        double L0 = bond_L0[b], A, kn, ks, yf, ft_use;
        if (L0 <= 0.0 || Rb <= 0.0) continue;
        A = M_PI * Rb * Rb;
        kn = E * A / L0;
        ks = kn / (2.0 * (1.0 + nu));
        bond_kn[b] = kn;
        bond_ks[b] = ks;
        yf = fabs(0.5 * (sphere_y[a] + sphere_y[c])) / (Rd > 0.0 ? Rd : 1.0);
        if (yf >= 0.70)
            ft_use = 20.0 * ft;
        else if (yf >= 0.40)
            ft_use = 3.0 * ft;
        else
            ft_use = ft;
        bond_ft[b] = ft_use * A;
    }
}

int main(void)
{
    int *tet_phys = NULL;
    GeometryExtractConfig gcfg;
    ProtoGeometryContext gctx;
    PlateFacePair plates;
    CylGSettleConfig scfg;
    CylGSettleReport srep;
    ProtoBody bodies[PROTO_MAX_BODY];
    PlateContact top, bottom;
    double *sx0 = NULL, *sy0 = NULL, *sz0 = NULL;
    double Rd = BR2_IRAZU_R_M, t = BR2_IRAZU_T_M, R = BR2_IRAZU_SPHERE_R;
    double P, disp, P_peak = 0.0, disp_peak = 0.0, sigma_t_peak = 0.0;
    double P_dem = 0.0, P_dem_peak = 0.0;
    double P_dem_band = 0.0, P_dem_band_peak = 0.0;
    int peak_step_band = -1;
    double dmg = 0.0, E_eff = BR2_MAT_E, kn0 = 0.0, kn_eff = 0.0;
    double y_ext_max = 0.0;
    int n_bond_tot = 0;
    double P_end = 0.0, disp_end = 0.0, soft_ratio = 1.0;
    double y_fb = 0.0;
    double peak_strip_dem = 0.0, rel_err = -1.0;
    int n_body = 0, step, i, n_brk = 0, n_new;
    int fb_id = -1, fb_step = -1, peak_step = -1, soft_step = -1;
    int peak_step_dem = -1;
    int last_step = 0, got_soft = 0;
    int pass_pack, pass_fb, pass_center, pass_soft, pass_s5 = 0, have_ref = 0;
    int s5_export_only = 0, diag_overlap = 0, pack_equiv = 0, pack_3f = 0, pack_3g = 0;
    int pack_to_peak = 0, diag_band = 0, diag_a8p = 0;
    int pack_probe = 0;
    int vtk_steps[VTK_MAX_FRAMES], n_vtk = 0;
    int max_sph = 131072, max_tet = 262144, max_bond = 1048576;
    FILE *fp, *curve, *pdem = NULL, *olap = NULL;
    char path[512];
    const char *s5env, *olenv, *peenv, *p3env, *p3genv;
    double R_bond;
    /* Strip Diag3 freeze refs for 3F packing alignment only. */
    const double strip_R_used_ref = 6.81867e-4;
    const double strip_phi_ref = 0.2840;

    ensure_dirs();
    setvbuf(stdout, NULL, _IONBF, 0);
    s5env = getenv("BR2_S5_EXPORT_ONLY");
    s5_export_only = (s5env && s5env[0] == '1') ? 1 : 0;
    olenv = getenv("BR2_DIAG_OVERLAP");
    diag_overlap = (olenv && olenv[0] == '1') ? 1 : 0;
    peenv = getenv("BR2_PACK_EQUIV");
    pack_equiv = (peenv && peenv[0] == '1') ? 1 : 0;
    p3env = getenv("BR2_DIAG_3F");
    pack_3f = (p3env && p3env[0] == '1') ? 1 : 0;
    p3genv = getenv("BR2_DIAG_3G");
    pack_3g = (p3genv && p3genv[0] == '1') ? 1 : 0;
    if (pack_3g) {
        pack_3f = 0;
        pack_equiv = 0;
    } else if (pack_3f)
        pack_equiv = 0; /* 3F supersedes 3E when both set */
    pack_probe = (pack_equiv || pack_3f || pack_3g) ? 1 : 0;
    {
        const char *ptp = getenv("BR2_PACK_TO_PEAK");
        pack_to_peak = (ptp && ptp[0] == '1') ? 1 : 0;
    }
    {
        const char *db = getenv("BR2_DIAG_BAND");
        diag_band = (db && db[0] == '1') ? 1 : 0;
    }
    if (diag_band) {
        /* Band probe implies 3G packing + to-peak + hist. */
        pack_3g = 1;
        pack_3f = 0;
        pack_equiv = 0;
        pack_probe = 1;
        pack_to_peak = 1;
    }
    {
        const char *a8 = getenv("BR2_DIAG_A8P");
        diag_a8p = (a8 && a8[0] == '1') ? 1 : 0;
    }
    if (diag_a8p) {
        /* Equivalent A8 soft on Pure: 3G pack + to-peak; out S5_DIAG_A8P. */
        pack_3g = 1;
        pack_3f = 0;
        pack_equiv = 0;
        pack_probe = 1;
        pack_to_peak = 1;
        diag_band = 0;
    }
    if (pack_probe && pack_to_peak)
        s5_export_only = 1; /* stop after P_dem peak hold */
    if (pack_probe)
        diag_overlap = 1; /* reuse hist path */
    printf("[IRAZU_PUREDEM] full-disk pure DEM | track=L | no FEM/Proxy\n");
    printf("[IRAZU_PUREDEM] align strip L: U=%.2e R=%.4e E=%.3e ft=%.3e\n",
           U_LOAD, R, BR2_MAT_E, BR2_MAT_FT);
    if (s5_export_only)
        printf("[IRAZU_PUREDEM] BR2_S5_EXPORT_ONLY=1 -- stop after P_dem peak hold\n");
    if (diag_a8p)
        printf("[IRAZU_PUREDEM] BR2_DIAG_A8P=1 -- 3G pack + A8-equiv soft "
               "(plate kn+FF); TO_PEAK; out->S5_DIAG_A8P; no frozen S5 overwrite\n");
    if (diag_band)
        printf("[IRAZU_PUREDEM] BR2_DIAG_BAND=1 -- P_dem vs P_dem(|x|<0.25Rd); "
               "3G pack; TO_PEAK; out->S5_DIAG_4B\n");
    if (pack_3g)
        printf("[IRAZU_PUREDEM] BR2_DIAG_3G=1 -- mid phi~0.47 at Strip R; "
               "ov=0; hist->S5_DIAG_3G; %s\n",
               pack_to_peak ? "TO_PEAK S5-compare" : "stop@13%U");
    else if (pack_3f)
        printf("[IRAZU_PUREDEM] BR2_DIAG_3F=1 -- align R_used+phi to Strip; "
               "ov=0; hist->S5_DIAG_3F; stop@13%%U; no S5 overwrite\n");
    else if (pack_equiv)
        printf("[IRAZU_PUREDEM] BR2_PACK_EQUIV=1 -- Strip-like hard_shrink_zero; "
               "seed=Strip; hist->S5_DIAG_3E; stop@13%%U; no S5 overwrite\n");
    else if (diag_overlap)
        printf("[IRAZU_PUREDEM] BR2_DIAG_OVERLAP=1 -- overlap hist; stop after "
               "13%%U & FB+2k\n");
#ifdef _WIN32
    system("if not exist Result\\S5_DIAG_2B mkdir Result\\S5_DIAG_2B");
    system("if not exist Result\\S5_DIAG_3E mkdir Result\\S5_DIAG_3E");
    system("if not exist Result\\S5_DIAG_3F mkdir Result\\S5_DIAG_3F");
    system("if not exist Result\\S5_DIAG_3G mkdir Result\\S5_DIAG_3G");
    system("if not exist Result\\S5_DIAG_A8P mkdir Result\\S5_DIAG_A8P");
    system("if not exist Result\\S5_DIAG_4B mkdir Result\\S5_DIAG_4B");
#else
    system("mkdir -p Result/S5_DIAG_2B Result/S5_DIAG_3E Result/S5_DIAG_3F "
           "Result/S5_DIAG_3G Result/S5_DIAG_A8P Result/S5_DIAG_4B");
#endif

    if (prototype_initialize(65536, max_tet, max_sph, max_bond) != 0) return 1;
    tet_phys = (int *)malloc(sizeof(int) * (size_t)max_tet);
    if (!tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(BR2_IRAZU_MSH_PATH, FEM_SPECIMEN_IDS, 1, tet_phys) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    memset(&gcfg, 0, sizeof(gcfg));
    gcfg.specimen_phys_ids = FEM_SPECIMEN_IDS;
    gcfg.n_specimen_phys = 1;
    gcfg.tet_physical_id = tet_phys;
    gcfg.shape = GEOM_SHAPE_DISK_2D;
    gcfg.plate_source = GEOM_PLATE_FROM_METADATA;
    gcfg.meta_Rd = Rd; gcfg.use_meta_Rd = 1; gcfg.meta_thickness = t;
    if (geometry_extract_from_mesh(&gcfg, &gctx) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }

    memset(&scfg, 0, sizeof(scfg));
    scfg.cx = 0; scfg.cy = 0; scfg.Rd = Rd; scfg.zmin = 0; scfg.zmax = t;
    scfg.R = R; scfg.rho = BR2_MAT_RHO; scfg.phi_target = 0.58;
    /* Baseline Pure uses seed+17; probes lock Strip seed. */
    scfg.seed = pack_probe ? BR2_IRAZU_PACK_SEED : (BR2_IRAZU_PACK_SEED + 17u);
    scfg.g = 9.81; scfg.damp = 0.985; scfg.max_steps = 10000; scfg.ke_tol = 5e-4;
    scfg.hard_shrink_zero = pack_probe ? 1 : 0;
    scfg.R_target = 0.0;
    if (pack_3f) {
        /* Place at Strip R_used with Strip phi (avoid post-shrink isolation). */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = strip_phi_ref;
        scfg.R_target = 0.0;
        printf("[DIAG_3F] place R=%.6g phi_target=%.4f (Strip refs); "
               "hard_shrink_zero; keep fabric near-contact\n",
               scfg.R, scfg.phi_target);
    } else if (pack_3g) {
        /* Mid density between 3E(~0.57) and 3F(~0.28); R locked to Strip.
         * Optional BR2_PHI_PLACE overrides (A8P fine-tune). */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = 0.47;
        {
            const char *ph = getenv("BR2_PHI_PLACE");
            if (ph && ph[0]) {
                double pv = atof(ph);
                if (pv > 0.15 && pv < 0.70)
                    scfg.phi_target = pv;
            }
        }
        scfg.R_target = 0.0;
        printf("[DIAG_3G] place R=%.6g phi_target=%.4f (mid%s); "
               "hard_shrink_zero\n",
               scfg.R, scfg.phi_target, diag_a8p ? "+A8P" : "");
    }
    if (sphere_generate_disk_gravity_settle(&scfg, &srep) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    if (pack_probe) {
        const char *mode = pack_3g ? "BR2_DIAG_3G"
                                   : (pack_3f ? "BR2_DIAG_3F" : "BR2_PACK_EQUIV");
        const char *pstate = pack_3g ? "Result/S5_DIAG_3G/pack_state.csv"
                                     : (pack_3f ? "Result/S5_DIAG_3F/pack_state.csv"
                                                : "Result/S5_DIAG_3E/pack_state.csv");
        printf("[%s] n=%d R_used=%.6g phi=%.4f overlap=%d "
               "min_gap_rel=%.3e settled=%d seed=%u\n",
               pack_3g ? "DIAG_3G" : (pack_3f ? "DIAG_3F" : "PACK_EQUIV"),
               srep.n_spheres, srep.R_used,
               srep.phi_solid, srep.overlap_pairs, srep.min_gap_rel,
               srep.settled, scfg.seed);
        fp = fopen(pstate, "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "mode,%s\n", mode);
            fprintf(fp, "hard_shrink_zero,1\n");
            fprintf(fp, "R_target,%.8e\n", scfg.R_target);
            fprintf(fp, "phi_place,%.8e\n", scfg.phi_target);
            fprintf(fp, "seed,%u\n", scfg.seed);
            fprintf(fp, "n_spheres,%d\n", srep.n_spheres);
            fprintf(fp, "R_nom,%.8e\n", R);
            fprintf(fp, "R_used,%.8e\n", srep.R_used);
            fprintf(fp, "phi_3d,%.8e\n", srep.phi_solid);
            fprintf(fp, "overlap_pairs,%d\n", srep.overlap_pairs);
            fprintf(fp, "min_gap_rel,%.8e\n", srep.min_gap_rel);
            fprintf(fp, "settled,%d\n", srep.settled);
            fprintf(fp, "strip_R_used_ref,%.8e\n", strip_R_used_ref);
            fprintf(fp, "strip_phi_ref,%.8e\n", strip_phi_ref);
            fclose(fp);
            fp = NULL;
        }
    }
    if (geometry_plate_faces(&gctx, &plates) != 0) {
        free(tet_phys); prototype_finalize(); return 1;
    }
    set_all_free();

    sx0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sy0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    sz0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!sx0 || !sy0 || !sz0) {
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    for (i = 0; i < sphere_num; ++i) {
        sx0[i] = sphere_x[i]; sy0[i] = sphere_y[i]; sz0[i] = sphere_z[i];
    }
    vtk_set_sphere_ref(sx0, sy0, sz0, NULL);

    /* Bond gap uses actual R after shrink; plate kn stays E*(2*R_nom). */
    R_bond = (sphere_num > 0 && sphere_radius[0] > 0.0) ? sphere_radius[0] : R;
    if (install_ff_bonds(R_bond) != 0 || bond_create() != 0) {
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    calibrate_L_and_ft(BR2_MAT_E, BR2_MAT_NU, BR2_MAT_FT, Rd);
    n_bond_tot = bond_num;
    if (diag_a8p && snapshot_a8_capacity() != 0) {
        free(sx0); free(sy0); free(sz0); free(tet_phys);
        prototype_finalize(); return 1;
    }
    printf("[PUREDEM] n_sph=%d n_bond=%d polar_ft=A6_20x3x U=%.2e R_bond=%.6g%s\n",
           sphere_num, bond_num, U_LOAD, R_bond,
           diag_a8p ? " A8P=ON" : "");

    body_registry(bodies, &n_body);
    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = plates.top_face_y0;
    kn0 = BR2_MAT_E * (2.0 * R);
    top.kn = kn0;
    top.x_lo = plates.x_lo; top.x_hi = plates.x_hi;
    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = plates.bot_face_y0;
    bottom.kn = kn0;
    bottom.x_lo = plates.x_lo; bottom.x_hi = plates.x_hi;
    g_top = &top; g_bot = &bottom;
    plate_contact_set_ramp(&top, -U_LOAD, T_RAMP);
    plate_contact_set_ramp(&bottom, +U_LOAD, T_RAMP);

    proto_dt = DT_LOAD;
    proto_time = 0.0;

    snprintf(path, sizeof(path), "%s/curve/pd_hist.csv", OUT_DIR);
    curve = fopen(path, "w");
    if (curve)
        fprintf(curve, "step,time,disp,load,n_broken,sigma_t\n");
    snprintf(path, sizeof(path), "%s/curve/p_dem_hist.csv", OUT_DIR);
    pdem = fopen(path, "w");
    if (pdem)
        fprintf(pdem,
                "step,time,disp,P_dem,P_total,R_top_dem,R_bot_dem,n_broken\n");
    if (diag_overlap) {
        const char *ohist = "Result/S5_DIAG_2B/puredem_overlap_hist.csv";
        if (diag_a8p)
            ohist = "Result/S5_DIAG_A8P/puredem_a8p_hist.csv";
        else if (diag_band)
            ohist = "Result/S5_DIAG_4B/puredem_band_hist.csv";
        else if (pack_3g)
            ohist = "Result/S5_DIAG_3G/puredem_3g_hist.csv";
        else if (pack_3f)
            ohist = "Result/S5_DIAG_3F/puredem_3f_hist.csv";
        else if (pack_equiv)
            ohist = "Result/S5_DIAG_3E/puredem_equiv_hist.csv";
        olap = fopen(ohist, "w");
        if (olap) {
            if (diag_a8p)
                fprintf(olap,
                        "step,time,disp,P_dem,n_broken,damage,E_eff,kn_eff,y_ext_over_Rd\n");
            else if (diag_band)
                fprintf(olap,
                        "step,time,disp,P_dem,P_dem_band,contact_count,contact_count_band,"
                        "sum_overlap,mean_overlap,n_broken\n");
            else
                fprintf(olap,
                        "step,time,disp,P_dem,contact_count,sum_overlap,mean_overlap,"
                        "max_overlap,mean_contact_force,max_contact_force,"
                        "P_over_N,P_over_sum_delta,n_broken\n");
        }
    }

    {
        char vpath[512];
        if (!s5_export_only && !pack_probe) {
            vtk_timeline_write(OUT_DIR, 0, 1);
            snprintf(vpath, sizeof(vpath), "%s/vtk/Plates_step_%06d.vtk",
                     OUT_DIR, 0);
            vtk_write_plates_flat(vpath,
                                  plate_contact_face_y(&top),
                                  plate_contact_face_y(&bottom),
                                  top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                                  top.cur_offset, bottom.cur_offset);
            vtk_steps[n_vtk++] = 0;
        }
    }

    for (step = 0; step <= STEPS; ++step) {
        double sigma_t, ylo, yhi, yext;
        int n_end = 0;
        if (diag_a8p) {
            E_eff = BR2_MAT_E * damage_scale_pure(dmg, E_FLOOR_FRAC);
            apply_plate_kn_damage_pure(&top, &bottom, kn0, dmg);
            kn_eff = top.kn;
            apply_ff_stiffness_damage_pure(E_eff, BR2_MAT_NU);
            apply_ff_capacity_damage_pure(dmg);
        }
        pure_dem_step();
        n_new = bond_check_break(step);
        if (n_new < 0) n_new = 0;
        proto_time += proto_dt;
        last_step = step;

        P = plate_contact_load_avg(&top, &bottom);
        P_dem = plate_p_dem(&top, &bottom);
        disp = fabs(top.cur_offset);
        n_brk = count_broken();
        sigma_t = 2.0 * P / (M_PI * (2.0 * Rd) * t);
        P_end = P;
        disp_end = disp;

        if (diag_a8p) {
            broken_y_extent_pure(&ylo, &yhi, &n_end);
            yext = (n_end > 0)
                       ? ((fabs(ylo) > fabs(yhi)) ? fabs(ylo) : fabs(yhi))
                       : 0.0;
            if (yext > y_ext_max) y_ext_max = yext;
            dmg = crack_damage_pure(n_brk, n_bond_tot, y_ext_max / Rd);
        }

        if (P > P_peak && !got_soft) {
            P_peak = P;
            disp_peak = disp;
            sigma_t_peak = sigma_t;
            peak_step = step;
        }
        if (P_dem > P_dem_peak) {
            P_dem_peak = P_dem;
            peak_step_dem = step;
        }
        if (diag_band) {
            P_dem_band = plate_p_dem_band(&top, &bottom, 0.0, 0.25 * Rd);
            if (P_dem_band > P_dem_band_peak) {
                P_dem_band_peak = P_dem_band;
                peak_step_band = step;
            }
        }

        if (fb_id < 0 && n_new > 0) {
            for (i = 0; i < bond_num; ++i) {
                if (bond_active[i] != BOND_BROKEN) continue;
                if (bond_break_step[i] != step) continue;
                fb_id = i;
                fb_step = step;
                y_fb = 0.5 * (sphere_y[bond_sphereA[i]] +
                              sphere_y[bond_sphereB[i]]);
                printf("[PUREDEM] first_break id=%d step=%d y/Rd=%.3f P=%.3e "
                       "P_dem=%.3e\n",
                       fb_id, fb_step, y_fb / Rd, P, P_dem);
                break;
            }
        }

        if (!got_soft && fb_id >= 0 && peak_step >= 0 &&
            step >= peak_step + PEAK_HOLD_STEPS &&
            P_peak > 0.0 && P <= POSTPEAK_FRAC * P_peak) {
            got_soft = 1;
            soft_step = step;
            printf("[PUREDEM] postpeak soft step=%d P=%.3e P_peak=%.3e "
                   "ratio=%.3f d=%.3f (INFO%s)\n",
                   soft_step, P, P_peak, P / P_peak, dmg,
                   diag_a8p ? " A8P" : " only");
        }

        if (!s5_export_only && !pack_probe && !diag_overlap &&
            ((step > 0 && step % VTK_EVERY == 0) ||
             (got_soft && soft_step == step))) {
            if (n_vtk < VTK_MAX_FRAMES &&
                (n_vtk == 0 || vtk_steps[n_vtk - 1] != step)) {
                char vpath[512];
                vtk_timeline_write(OUT_DIR, step, 1);
                snprintf(vpath, sizeof(vpath), "%s/vtk/Plates_step_%06d.vtk",
                         OUT_DIR, step);
                vtk_write_plates_flat(vpath,
                                      plate_contact_face_y(&top),
                                      plate_contact_face_y(&bottom),
                                      top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                                      top.cur_offset, bottom.cur_offset);
                vtk_steps[n_vtk++] = step;
            }
        }

        if (step % SAMPLE_EVERY == 0 || step == STEPS || n_new > 0 || got_soft ||
            (diag_overlap && (step % 50 == 0))) {
            if (curve)
                fprintf(curve, "%d,%.8e,%.8e,%.8e,%d,%.8e\n",
                        step, proto_time, disp, P, n_brk, sigma_t);
            if (pdem)
                fprintf(pdem, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                        step, proto_time, disp, P_dem, P,
                        top.reaction_dem, bottom.reaction_dem, n_brk);
            if (olap) {
                PlateDemContactStats st;
                double mean_ov = 0.0, mean_fn = 0.0, p_n = 0.0, p_sum = 0.0;
                double P_band = 0.0;
                int n_band = 0;
                if (diag_a8p) {
                    fprintf(olap,
                            "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e\n",
                            step, proto_time, disp, P_dem, n_brk, dmg, E_eff,
                            kn_eff, (Rd > 0.0) ? (y_ext_max / Rd) : 0.0);
                }
                plate_contact_dem_stats_pair(&top, &bottom, &st);
                if (st.contact_count > 0) {
                    mean_ov = st.sum_overlap / (double)st.contact_count;
                    mean_fn = st.sum_force / (double)st.contact_count;
                    p_n = P_dem / (double)st.contact_count;
                }
                if (st.sum_overlap > 0.0)
                    p_sum = P_dem / st.sum_overlap;
                if (diag_a8p) {
                    /* row already written */
                } else if (diag_band) {
                    double bh = 0.25 * Rd;
                    P_band = plate_p_dem_band(&top, &bottom, 0.0, bh);
                    /* recount contacts in band via force>0 proxy: reuse stats filter */
                    {
                        int ii;
                        for (ii = 0; ii < sphere_num; ++ii) {
                            double x = sphere_x[ii], y = sphere_y[ii], R = sphere_radius[ii];
                            double fy0, pen;
                            if (sphere_motion_mode[ii] != MOTION_FREE) continue;
                            if (fabs(x) > bh) continue;
                            fy0 = plate_contact_face_y(&top);
                            pen = (y + R) - fy0;
                            if (pen > -top.gap_tol) n_band++;
                            fy0 = plate_contact_face_y(&bottom);
                            pen = fy0 - (y - R);
                            if (pen > -bottom.gap_tol) n_band++;
                        }
                    }
                    fprintf(olap,
                            "%d,%.8e,%.8e,%.8e,%.8e,%d,%d,%.8e,%.8e,%d\n",
                            step, proto_time, disp, P_dem, P_band,
                            st.contact_count, n_band, st.sum_overlap, mean_ov,
                            n_brk);
                } else {
                    fprintf(olap,
                            "%d,%.8e,%.8e,%.8e,%d,%.8e,%.8e,%.8e,%.8e,%.8e,"
                            "%.8e,%.8e,%d\n",
                            step, proto_time, disp, P_dem, st.contact_count,
                            st.sum_overlap, mean_ov, st.max_overlap, mean_fn,
                            st.max_force, p_n, p_sum, n_brk);
                }
            }
            if (step % PRINT_EVERY == 0)
                printf("[PUREDEM] step=%d disp=%.3e P_dem=%.3e brk=%d\n",
                       step, disp, P_dem, n_brk);
        }

        if (diag_a8p && got_soft) {
            printf("[PUREDEM] A8P soft stop step=%d P_dem_peak=%.3e d=%.3e\n",
                   step, P_dem_peak, dmg);
            break;
        }
        if (s5_export_only && peak_step_dem >= 0 &&
            step >= peak_step_dem + PEAK_HOLD_STEPS &&
            disp >= 0.999 * U_LOAD) {
            printf("[PUREDEM] S5 export stop step=%d P_dem_peak=%.3e\n",
                   step, P_dem_peak);
            break;
        }
        if (pack_probe && !pack_to_peak && disp >= 0.13 * U_LOAD) {
            printf("[PUREDEM] PACK_PROBE stop step=%d disp=%.3e P_dem=%.3e "
                   "(13%%U probe)\n",
                   step, disp, P_dem);
            break;
        }
        if (!pack_probe && diag_overlap && fb_id >= 0 &&
            step >= fb_step + 2000 && disp >= 0.13 * U_LOAD) {
            printf("[PUREDEM] DIAG_OVERLAP stop step=%d disp=%.3e "
                   "fb=%d P_dem=%.3e\n",
                   step, disp, fb_step, P_dem);
            break;
        }
        if (got_soft && !s5_export_only && !diag_overlap)
            break;
    }
    if (curve) fclose(curve);
    if (pdem) fclose(pdem);
    if (olap) fclose(olap);

    if (!s5_export_only && !pack_probe && n_vtk > 0 &&
        vtk_steps[n_vtk - 1] != last_step && n_vtk < VTK_MAX_FRAMES) {
        char vpath[512];
        vtk_timeline_write(OUT_DIR, last_step, 1);
        snprintf(vpath, sizeof(vpath), "%s/vtk/Plates_step_%06d.vtk",
                 OUT_DIR, last_step);
        vtk_write_plates_flat(vpath,
                              plate_contact_face_y(&top),
                              plate_contact_face_y(&bottom),
                              top.x_lo, top.x_hi, 0.0, t, PLATE_H_DISP,
                              top.cur_offset, bottom.cur_offset);
        vtk_steps[n_vtk++] = last_step;
    }

    soft_ratio = (P_peak > 0.0) ? (P_end / P_peak) : 1.0;
    n_brk = count_broken();

    pass_pack = (sphere_num > 1000 && bond_num > 1000);
    pass_fb = (fb_id >= 0 && n_brk >= 1);
    pass_center = pass_fb && (fabs(y_fb) / Rd < Y_FB_TOL);
    pass_soft = got_soft && (soft_ratio <= POSTPEAK_FRAC + 1.0e-9);

    have_ref = read_csv_metric(STRIP_PDEM_CSV, "peak_load_dem", &peak_strip_dem);
    if (have_ref && peak_strip_dem > 0.0 && P_dem_peak > 0.0) {
        rel_err = fabs(P_dem_peak - peak_strip_dem) / peak_strip_dem;
        pass_s5 = (rel_err <= S5_TOL) ? 1 : 0;
    }

    if (!pack_probe) {
        fp = fopen(OUT_DIR "/report/p_dem_peak.csv", "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "S5_primary_metric,P_dem_plate_FREE\n");
            fprintf(fp, "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
            fprintf(fp, "morphology,full_disk_pure_DEM\n");
            fprintf(fp, "peak_load_dem,%.8e\n", P_dem_peak);
            fprintf(fp, "peak_step_dem,%d\n", peak_step_dem);
            fprintf(fp, "peak_load_total,%.8e\n", P_peak);
            fprintf(fp, "peak_step_total,%d\n", peak_step);
            fprintf(fp, "U_LOAD,%.8e\n", U_LOAD);
            fprintf(fp, "n_spheres,%d\n", sphere_num);
            fprintf(fp, "n_bond,%d\n", bond_num);
            fprintf(fp, "first_break_step,%d\n", fb_step);
            fprintf(fp, "n_broken_end,%d\n", n_brk);
            fprintf(fp, "last_step,%d\n", last_step);
            fclose(fp);
        }

        fp = fopen(OUT_DIR "/report/puredem_metrics.csv", "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "track,SPRING_CENTER\n");
            fprintf(fp, "morphology,full_disk_pure_DEM\n");
            fprintf(fp, "P_dem_peak,%.8e\n", P_dem_peak);
            fprintf(fp, "peak_step_dem,%d\n", peak_step_dem);
            fprintf(fp, "P_peak,%.8e\n", P_peak);
            fprintf(fp, "disp_peak,%.8e\n", disp_peak);
            fprintf(fp, "sigma_t_peak,%.8e\n", sigma_t_peak);
            fprintf(fp, "peak_step,%d\n", peak_step);
            fprintf(fp, "P_end,%.8e\n", P_end);
            fprintf(fp, "disp_end,%.8e\n", disp_end);
            fprintf(fp, "soft_ratio,%.8e\n", soft_ratio);
            fprintf(fp, "soft_step,%d\n", soft_step);
            fprintf(fp, "first_break_id,%d\n", fb_id);
            fprintf(fp, "first_break_step,%d\n", fb_step);
            fprintf(fp, "first_break_y_over_R,%.8e\n", y_fb / Rd);
            fprintf(fp, "n_broken_end,%d\n", n_brk);
            fprintf(fp, "n_spheres,%d\n", sphere_num);
            fprintf(fp, "n_bond,%d\n", bond_num);
            fprintf(fp, "U_LOAD,%.8e\n", U_LOAD);
            fprintf(fp, "P_ana,%.8e\n", (double)BR2_IRAZU_P_ANA);
            fprintf(fp, "last_step,%d\n", last_step);
            fprintf(fp, "vtk_frames,%d\n", n_vtk);
            fprintf(fp, "align_note,A6_polar_20x3x_U2.5e-4_S5\n");
            fclose(fp);
        }
    } else {
        const char *pm = diag_a8p ? "Result/S5_DIAG_A8P/probe_metrics.csv"
                                 : (pack_3g ? "Result/S5_DIAG_3G/probe_metrics.csv"
                                 : (pack_3f ? "Result/S5_DIAG_3F/probe_metrics.csv"
                                            : "Result/S5_DIAG_3E/probe_metrics.csv"));
        fp = fopen(pm, "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "mode,%s\n",
                    pack_3g ? "BR2_DIAG_3G"
                            : (pack_3f ? "BR2_DIAG_3F" : "BR2_PACK_EQUIV"));
            fprintf(fp, "pack_to_peak,%d\n", pack_to_peak);
            fprintf(fp, "P_dem_peak,%.8e\n", P_dem_peak);
            fprintf(fp, "peak_step_dem,%d\n", peak_step_dem);
            fprintf(fp, "last_step,%d\n", last_step);
            fprintf(fp, "disp_end,%.8e\n", disp_end);
            fprintf(fp, "n_spheres,%d\n", sphere_num);
            fprintf(fp, "n_bond,%d\n", bond_num);
            fprintf(fp, "first_break_step,%d\n", fb_step);
            fprintf(fp, "n_broken_end,%d\n", n_brk);
            fclose(fp);
        }
        if (pack_to_peak && pack_3g) {
            fp = fopen("Result/S5_DIAG_3G/s5_compare.csv", "w");
            if (fp) {
                fprintf(fp, "metric,value\n");
                fprintf(fp, "mode,BR2_DIAG_3G_TO_PEAK\n");
                fprintf(fp, "note,probe_only_does_not_overwrite_frozen_S5\n");
                fprintf(fp, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
                fprintf(fp, "peak_P_dem_pure_3G,%.8e\n", P_dem_peak);
                fprintf(fp, "peak_step_dem_pure,%d\n", peak_step_dem);
                fprintf(fp, "S5_relative_error,%.8e\n",
                        have_ref ? rel_err : -1.0);
                fprintf(fp, "tol,%.4f\n", S5_TOL);
                fprintf(fp, "S5_le_20pct,%s\n",
                        !have_ref ? "OPEN_NO_REF"
                                  : (pass_s5 ? "PASS" : "FAIL"));
                fprintf(fp, "phi_place,0.47\n");
                fprintf(fp, "R_used_place,strip_R_used_ref\n");
                fclose(fp);
            }
            printf("[DIAG_3G] S5 probe |P_pure-P_strip|/P_strip=%.4f%% -> %s\n",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? "OPEN" : (pass_s5 ? "PASS" : "FAIL"));
        }
        if (diag_a8p) {
            fp = fopen("Result/S5_DIAG_A8P/s5_compare.csv", "w");
            if (fp) {
                fprintf(fp, "metric,value\n");
                fprintf(fp, "mode,BR2_DIAG_A8P\n");
                fprintf(fp, "note,probe_only_does_not_overwrite_frozen_S5\n");
                fprintf(fp, "pack,3G_phi_place_overrideable\n");
                fprintf(fp, "phi_place,%.8e\n", scfg.phi_target);
                fprintf(fp, "soft,A8_equiv_plate_kn_FF_no_FEM\n");
                fprintf(fp, "DAMAGE_ALPHA,%.4f\n", DAMAGE_ALPHA);
                fprintf(fp, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
                fprintf(fp, "peak_P_dem_pure_A8P,%.8e\n", P_dem_peak);
                fprintf(fp, "peak_step_dem_pure,%d\n", peak_step_dem);
                fprintf(fp, "S5_relative_error,%.8e\n",
                        have_ref ? rel_err : -1.0);
                fprintf(fp, "tol,%.4f\n", S5_TOL);
                fprintf(fp, "S5_le_20pct,%s\n",
                        !have_ref ? "OPEN_NO_REF"
                                  : (pass_s5 ? "PASS" : "FAIL"));
                fprintf(fp, "damage_end,%.8e\n", dmg);
                fprintf(fp, "E_eff_end,%.8e\n", E_eff);
                fprintf(fp, "kn_eff_end,%.8e\n", kn_eff);
                fprintf(fp, "y_ext_max_over_Rd,%.8e\n",
                        (Rd > 0.0) ? (y_ext_max / Rd) : 0.0);
                fprintf(fp, "soft_step,%d\n", soft_step);
                fprintf(fp, "n_broken_end,%d\n", n_brk);
                fclose(fp);
            }
            printf("[DIAG_A8P] S5 |P_pure-P_strip|/P_strip=%.4f%% -> %s "
                   "(P_pure=%.3e P_strip=%.3e d_end=%.3f)\n",
                   (have_ref ? rel_err : -1.0) * 100.0,
                   !have_ref ? "OPEN" : (pass_s5 ? "PASS" : "FAIL"),
                   P_dem_peak, peak_strip_dem, dmg);
        }
        if (diag_band) {
            double rel_b = -1.0;
            int pass_b = 0;
            fp = fopen("Result/S5_DIAG_4B/band_compare.csv", "w");
            if (have_ref && peak_strip_dem > 0.0 && P_dem_band_peak > 0.0) {
                rel_b = fabs(P_dem_band_peak - peak_strip_dem) / peak_strip_dem;
                pass_b = (rel_b <= S5_TOL) ? 1 : 0;
            }
            if (fp) {
                fprintf(fp, "metric,value\n");
                fprintf(fp, "mode,BR2_DIAG_BAND\n");
                fprintf(fp, "band_half_over_Rd,0.25\n");
                fprintf(fp, "peak_P_dem_full,%.8e\n", P_dem_peak);
                fprintf(fp, "peak_P_dem_band,%.8e\n", P_dem_band_peak);
                fprintf(fp, "peak_step_band,%d\n", peak_step_band);
                fprintf(fp, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
                fprintf(fp, "rel_err_band_vs_strip,%.8e\n", rel_b);
                fprintf(fp, "band_le_20pct,%s\n",
                        !have_ref ? "OPEN_NO_REF" : (pass_b ? "PASS" : "FAIL"));
                fprintf(fp, "note,diagnostic_not_frozen_S5_gate\n");
                fclose(fp);
            }
            printf("[DIAG_BAND] P_full_peak=%.3e P_band_peak=%.3e strip=%.3e "
                   "|band-strip|/strip=%.2f%% -> %s\n",
                   P_dem_peak, P_dem_band_peak, peak_strip_dem,
                   rel_b * 100.0,
                   !have_ref ? "OPEN" : (pass_b ? "PASS" : "FAIL"));
        }
    }

    if (!pack_probe) {
        fp = fopen(S5_OUT "/report/s5_compare.csv", "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "S5_primary_metric,P_dem_plate_FREE\n");
            fprintf(fp,
                    "definition,0.5*(|R_top.reaction_dem|+|R_bot.reaction_dem|)\n");
            fprintf(fp, "denominator,P_dem_strip_frozen\n");
            fprintf(fp, "strip_source,%s\n", STRIP_PDEM_CSV);
            fprintf(fp, "dem_source,%s/report/p_dem_peak.csv\n", OUT_DIR);
            fprintf(fp, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
            fprintf(fp, "peak_P_dem_pure,%.8e\n", P_dem_peak);
            fprintf(fp, "peak_step_dem_pure,%d\n", peak_step_dem);
            fprintf(fp, "S5_relative_error,%.8e\n", have_ref ? rel_err : -1.0);
            fprintf(fp, "tol,%.4f\n", S5_TOL);
            fprintf(fp, "S5_le_20pct,%s\n",
                    !have_ref ? "OPEN_NO_REF" : (pass_s5 ? "PASS" : "FAIL"));
            fprintf(fp, "first_break_step_pure_INFO,%d\n", fb_step);
            fprintf(fp, "n_broken_end_pure_INFO,%d\n", n_brk);
            fprintf(fp, "soft_ratio_pure_INFO,%.8e\n", soft_ratio);
            fprintf(fp, "post_peak_NOT_S5_GATE,INFO\n");
            fclose(fp);
        }
        fp = fopen(OUT_DIR "/report/s5_compare.csv", "w");
        if (fp) {
            fprintf(fp, "metric,value\n");
            fprintf(fp, "peak_P_dem_pure,%.8e\n", P_dem_peak);
            fprintf(fp, "peak_P_dem_strip,%.8e\n", peak_strip_dem);
            fprintf(fp, "rel_err_P_dem,%.8e\n", have_ref ? rel_err : -1.0);
            fprintf(fp, "tol,%.4f\n", S5_TOL);
            fprintf(fp, "S5_primary,%s\n",
                    !have_ref ? "OPEN_NO_REF" : (pass_s5 ? "PASS" : "FAIL"));
            fclose(fp);
        }

        fp = fopen(OUT_DIR "/report/puredem_gates.csv", "w");
        if (fp) {
            fprintf(fp, "gate,result,note\n");
            fprintf(fp, "pack,%s,n_sph=%d n_bond=%d\n",
                    pass_pack ? "PASS" : "FAIL", sphere_num, bond_num);
            fprintf(fp, "first_break,%s,id=%d n_broken=%d INFO\n",
                    pass_fb ? "PASS" : "FAIL", fb_id, n_brk);
            fprintf(fp, "center_origin,%s,|y|/Rd=%.3f INFO\n",
                    pass_center ? "PASS" : "FAIL", fabs(y_fb) / Rd);
            fprintf(fp, "post_peak,%s,ratio=%.3f thr=%.2f INFO_not_S5\n",
                    pass_soft ? "PASS" : "FAIL", soft_ratio, POSTPEAK_FRAC);
            fprintf(fp, "S5_le_20pct,%s,rel=%.6e denom=P_dem_strip\n",
                    !have_ref ? "OPEN_NO_REF" : (pass_s5 ? "PASS" : "FAIL"),
                    have_ref ? rel_err : -1.0);
            fprintf(fp, "OVERALL,%s,S5_primary_only\n",
                    (pass_pack && have_ref && pass_s5) ? "PASS" :
                    (pass_pack && !have_ref) ? "PASS_RUN_S5_OPEN" : "FAIL");
            fclose(fp);
        }
    } else {
        printf("[IRAZU_PUREDEM] pack probe -- skip S5 gate overwrite\n");
    }

    printf("[IRAZU_PUREDEM] P_dem_peak=%.6e step=%d | P_total_peak=%.6e INFO\n",
           P_dem_peak, peak_step_dem, P_peak);
    if (pack_probe)
        printf("[IRAZU_PUREDEM] %s done (compare 5/10/13%%U hist only)\n",
               pack_3g ? "DIAG_3G" : (pack_3f ? "DIAG_3F" : "PACK_EQUIV"));
    else if (have_ref)
        printf("[IRAZU_PUREDEM] S5 |P_dem_pure-P_dem_strip|/P_dem_strip="
               "%.4f%% -> %s (tol 20%%)\n",
               rel_err * 100.0, pass_s5 ? "PASS" : "FAIL");
    else
        printf("[IRAZU_PUREDEM] S5 OPEN -- missing %s\n", STRIP_PDEM_CSV);

    free(sx0); free(sy0); free(sz0);
    free(g_ft0_a8); free(g_kn0_a8); free(g_ks0_a8);
    g_ft0_a8 = g_kn0_a8 = g_ks0_a8 = NULL;
    free(tet_phys);
    prototype_finalize();
    if (pack_probe)
        return pass_pack ? 0 : 1;
    return (pass_pack && have_ref && pass_s5) ? 0 : 1;
}

