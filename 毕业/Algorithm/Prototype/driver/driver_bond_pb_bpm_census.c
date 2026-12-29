/*
 * BPM_PACKED Steps 3–5: CONTACT → Builder 1:1 → PARALLEL_MIN census.
 * No QS, no Bond Law change, no SC/T10/V2/BR2.
 * Gate: overlap=0, Z, orientation not ortho-monopoly, candidate≈bond.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "proto_types.h"
#include "bond_pb.h"
#include "sphere_pack_box_dense.h"
#include "candidate_pair.h"
#include "interaction_build.h"
#include "interaction_pp_law.h"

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

#define OUT_DIR      "Result/Bond_PB_BPM_Packed"
#define L_BEAM       1.0
#define W_BEAM       0.01
#define H_BEAM       0.01
#define R_SPH        0.0008
#define RHO_MAT      2000.0
#define E_MAT        6.0e10
#define NU_MAT       0.20
#define PHI_TARGET   0.50   /* candidate sample: phi≈0.50, Z≈3.65 */
#define PACK_SEED    20260825u
#define GAP_TOL      1.0e-9
#define RCUT_SEARCH_FAC  2.2
#define PACK_COMPRESS_CYC  220
#define PACK_ITER          50
#define PACK_PUSH          0.55
#define PACK_R0_FRAC       0.42
#define PACK_DR_FRAC       0.008
#define NDIR         6
/* Stage A hard gates (literature-aligned; no Z>=4/6) */
#define ORTHO_MAX      0.92
#define DIAG_MIN       0.05
#define CAND_BOND_REL  0.02
#define FLOATER_NF     3       /* P&C: contacts < Nf => floater */
#define FLOATER_MAX    0.15    /* max fraction with Z < Nf */
#define CC_COVER_MIN   0.95    /* largest connected component / N */

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static int dir_class(double nx, double ny, double nz)
{
    double ax = fabs(nx), ay = fabs(ny), az = fabs(nz);
    if (ax >= ay && ax >= az) {
        if (ay > 0.3 || az > 0.3) return 3;
        return 0;
    }
    if (ay >= ax && ay >= az) {
        if (ax > 0.3 || az > 0.3) return 4;
        return 1;
    }
    if (ax > 0.3 || ay > 0.3) return 5;
    return 2;
}

static const char *dir_name(int d)
{
    static const char *nm[NDIR] = {
        "axial_x", "lateral_y", "vertical_z",
        "diag_x", "diag_y", "diag_z"
    };
    if (d < 0 || d >= NDIR) return "other";
    return nm[d];
}

typedef struct {
    int n_sph;
    int n_cand;
    int n_bond;
    int overlap_pairs;
    double phi_solid;
    double phi_nominal;
    double porosity;
    double Z_mean, Z_min, Z_max;
    double min_lambda;
    int dir_cnt[NDIR];
    double frac_ortho;
    double frac_diag;
    int n_floater;           /* Z < FLOATER_NF (all particles) */
    double frac_floater;
    int n_interior;
    int n_floater_int;       /* interior only (P&C: away from boundary) */
    double frac_floater_int;
    int cc_largest;          /* nodes in largest bond CC */
    double cc_cover;         /* cc_largest / N */
    int gate_overlap;
    int gate_bond;           /* CONTACT + n_bond>0 */
    int gate_cand_bond;
    int gate_floater;
    int gate_cc;
    int gate_orient;
    int stage_A_pass;
} CensusOut;

static int count_pack_overlap(double R, double sep_eps, double *min_lam_out)
{
    int i, j, nov = 0;
    double min_lam = 1e300;
    double lim = (1.0 + sep_eps) * 2.0 * R;
    for (i = 0; i < sphere_num; ++i) {
        for (j = i + 1; j < sphere_num; ++j) {
            double dx = sphere_x[i] - sphere_x[j];
            double dy = sphere_y[i] - sphere_y[j];
            double dz = sphere_z[i] - sphere_z[j];
            double d = sqrt(dx * dx + dy * dy + dz * dz);
            double lam = d / (2.0 * R + 1e-30);
            if (lam < min_lam) min_lam = lam;
            if (d + 1e-12 < lim) nov++;
        }
    }
    if (min_lam_out) *min_lam_out = (sphere_num >= 2) ? min_lam : 0.0;
    return nov;
}

/* Build undirected CSR from active bonds; return 0 ok. */
static int build_bond_csr(int **off_out, int **adj_out, int *deg_inout)
{
    int b, i, e, n = sphere_num;
    int *off, *adj, *deg = deg_inout;
    long nedge = 0;
    for (i = 0; i < n; ++i) deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        deg[bond_sphereA[b]]++;
        deg[bond_sphereB[b]]++;
        nedge += 2;
    }
    off = (int *)malloc(sizeof(int) * (size_t)(n + 1));
    adj = (int *)malloc(sizeof(int) * (size_t)(nedge > 0 ? nedge : 1));
    if (!off || !adj) {
        free(off);
        free(adj);
        return -1;
    }
    off[0] = 0;
    for (i = 0; i < n; ++i) off[i + 1] = off[i] + deg[i];
    for (i = 0; i < n; ++i) deg[i] = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, pa, pc;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        pa = off[a] + deg[a]++;
        pc = off[c] + deg[c]++;
        adj[pa] = c;
        adj[pc] = a;
    }
    /* restore deg from off */
    for (i = 0; i < n; ++i) deg[i] = off[i + 1] - off[i];
    *off_out = off;
    *adj_out = adj;
    (void)e;
    return 0;
}

static void coord_dir_network(CensusOut *o)
{
    int i, b, d, *deg, *off = 0, *adj = 0, *seen = 0, *stack = 0;
    double zsum = 0.0;
    o->Z_min = 1e9;
    o->Z_max = 0.0;
    o->n_floater = 0;
    o->n_interior = 0;
    o->n_floater_int = 0;
    o->cc_largest = 0;
    o->cc_cover = 0.0;
    for (d = 0; d < NDIR; ++d) o->dir_cnt[d] = 0;
    deg = (int *)calloc((size_t)sphere_num, sizeof(int));
    if (!deg) return;

    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz) + 1e-30;
        nx = dx / L;
        ny = dy / L;
        nz = dz / L;
        o->dir_cnt[dir_class(nx, ny, nz)]++;
    }

    if (build_bond_csr(&off, &adj, deg) != 0) {
        free(deg);
        return;
    }

    for (i = 0; i < sphere_num; ++i) {
        int bdry;
        double Rloc = sphere_radius[i];
        if ((double)deg[i] < o->Z_min) o->Z_min = (double)deg[i];
        if ((double)deg[i] > o->Z_max) o->Z_max = (double)deg[i];
        zsum += (double)deg[i];
        if (deg[i] < FLOATER_NF) o->n_floater++;
        bdry = (sphere_x[i] < 2.0 * Rloc) ||
               (sphere_x[i] > L_BEAM - 2.0 * Rloc) ||
               (sphere_y[i] < -0.5 * W_BEAM + 2.0 * Rloc) ||
               (sphere_y[i] > 0.5 * W_BEAM - 2.0 * Rloc) ||
               (sphere_z[i] < -0.5 * H_BEAM + 2.0 * Rloc) ||
               (sphere_z[i] > 0.5 * H_BEAM - 2.0 * Rloc);
        if (!bdry) {
            o->n_interior++;
            if (deg[i] < FLOATER_NF) o->n_floater_int++;
        }
    }
    o->Z_mean = (sphere_num > 0) ? zsum / (double)sphere_num : 0.0;
    o->frac_floater =
        (sphere_num > 0) ? (double)o->n_floater / (double)sphere_num : 0.0;
    o->frac_floater_int = (o->n_interior > 0)
                              ? (double)o->n_floater_int / (double)o->n_interior
                              : 1.0;

    {
        int n_orth = o->dir_cnt[0] + o->dir_cnt[1] + o->dir_cnt[2];
        int n_diag = o->dir_cnt[3] + o->dir_cnt[4] + o->dir_cnt[5];
        double nb = (double)(o->n_bond > 0 ? o->n_bond : 1);
        o->frac_ortho = n_orth / nb;
        o->frac_diag = n_diag / nb;
    }

    /* Largest connected component (DFS) */
    seen = (int *)calloc((size_t)sphere_num, sizeof(int));
    stack = (int *)malloc(sizeof(int) * (size_t)sphere_num);
    if (seen && stack) {
        for (i = 0; i < sphere_num; ++i) {
            int sp, sz;
            if (seen[i]) continue;
            sp = 0;
            sz = 0;
            stack[sp++] = i;
            seen[i] = 1;
            while (sp > 0) {
                int u = stack[--sp];
                int k;
                sz++;
                for (k = off[u]; k < off[u + 1]; ++k) {
                    int v = adj[k];
                    if (!seen[v]) {
                        seen[v] = 1;
                        stack[sp++] = v;
                    }
                }
            }
            if (sz > o->cc_largest) o->cc_largest = sz;
        }
        o->cc_cover = (sphere_num > 0)
                          ? (double)o->cc_largest / (double)sphere_num
                          : 0.0;
    }
    free(seen);
    free(stack);
    free(off);
    free(adj);
    free(deg);
}

static void write_reports(const CensusOut *o)
{
    char path[512];
    FILE *fp;
    int d;

    snprintf(path, sizeof(path), "%s/report/census_s35.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "BPM_PACKED Stage A census (CONTACT -> 1:1 -> PARALLEL_MIN)\n");
        fprintf(fp, "Gates: lit-aligned; no Z>=4/6 hard gate; no QS this round\n");
        fprintf(fp, "Bond Law PARALLEL_MIN v0.1 frozen; no SC/T10/V2/BR2\n\n");
        fprintf(fp, "N=%d\n", o->n_sph);
        fprintf(fp, "phi_solid=%.16e   (REPORT only)\n", o->phi_solid);
        fprintf(fp, "phi_nominal=%.16e  (ref only)\n", o->phi_nominal);
        fprintf(fp, "porosity=%.16e\n", o->porosity);
        fprintf(fp, "overlap_pairs=%d\n", o->overlap_pairs);
        fprintf(fp, "min_lambda=%.16e   (REPORT only)\n", o->min_lambda);
        fprintf(fp, "n_candidate=%d\n", o->n_cand);
        fprintf(fp, "n_bond=%d\n", o->n_bond);
        fprintf(fp, "Z_mean=%.6f  Z_min=%.0f  Z_max=%.0f   (REPORT only)\n",
                o->Z_mean, o->Z_min, o->Z_max);
        fprintf(fp, "floater_Nf=%d  n_floater=%d  frac_floater=%.6f  (all, report)\n",
                FLOATER_NF, o->n_floater, o->frac_floater);
        fprintf(fp, "interior_n=%d  n_floater_int=%d  frac_floater_int=%.6f  (gate)\n",
                o->n_interior, o->n_floater_int, o->frac_floater_int);
        fprintf(fp, "cc_largest=%d  cc_cover=%.6f\n", o->cc_largest,
                o->cc_cover);
        fprintf(fp, "frac_ortho=%.6f  frac_diag=%.6f\n",
                o->frac_ortho, o->frac_diag);
        fprintf(fp, "\nDirection histogram:\n");
        for (d = 0; d < NDIR; ++d)
            fprintf(fp, "  %-12s %6d  %.4f\n", dir_name(d), o->dir_cnt[d],
                    o->dir_cnt[d] / (double)(o->n_bond > 0 ? o->n_bond : 1));
        fprintf(fp, "\nStage A hard gates:\n");
        fprintf(fp, "  overlap==0              : %s\n",
                o->gate_overlap ? "PASS" : "FAIL");
        fprintf(fp, "  CONTACT n_bond>0        : %s  (bond=%d)\n",
                o->gate_bond ? "PASS" : "FAIL", o->n_bond);
        fprintf(fp, "  candidate≈bond          : %s  (cand=%d bond=%d)\n",
                o->gate_cand_bond ? "PASS" : "FAIL", o->n_cand, o->n_bond);
        fprintf(fp, "  floater_int<=%.2f       : %s  (int_frac=%.4f all=%.4f)\n",
                FLOATER_MAX, o->gate_floater ? "PASS" : "FAIL",
                o->frac_floater_int, o->frac_floater);
        fprintf(fp, "  cc_cover>=%.2f          : %s  (cover=%.4f)\n",
                CC_COVER_MIN, o->gate_cc ? "PASS" : "FAIL", o->cc_cover);
        fprintf(fp, "  orient anti-SC          : %s  (ortho=%.3f diag=%.3f)\n",
                o->gate_orient ? "PASS" : "FAIL", o->frac_ortho,
                o->frac_diag);
        fprintf(fp, "\nStage A overall: %s\n",
                o->stage_A_pass ? "PASS" : "FAIL");
        fprintf(fp, "Stage B (macro elastic): NOT RUN this round\n");
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/census_s35.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "N,%d\n", o->n_sph);
        fprintf(fp, "phi_solid,%.16e\n", o->phi_solid);
        fprintf(fp, "phi_nominal,%.16e\n", o->phi_nominal);
        fprintf(fp, "porosity,%.16e\n", o->porosity);
        fprintf(fp, "overlap_pairs,%d\n", o->overlap_pairs);
        fprintf(fp, "min_lambda,%.16e\n", o->min_lambda);
        fprintf(fp, "n_candidate,%d\n", o->n_cand);
        fprintf(fp, "n_bond,%d\n", o->n_bond);
        fprintf(fp, "Z_mean,%.16e\n", o->Z_mean);
        fprintf(fp, "Z_min,%.16e\n", o->Z_min);
        fprintf(fp, "Z_max,%.16e\n", o->Z_max);
        fprintf(fp, "frac_floater,%.16e\n", o->frac_floater);
        fprintf(fp, "frac_floater_int,%.16e\n", o->frac_floater_int);
        fprintf(fp, "n_interior,%d\n", o->n_interior);
        fprintf(fp, "cc_cover,%.16e\n", o->cc_cover);
        fprintf(fp, "frac_ortho,%.16e\n", o->frac_ortho);
        fprintf(fp, "frac_diag,%.16e\n", o->frac_diag);
        fprintf(fp, "gate_overlap,%d\n", o->gate_overlap);
        fprintf(fp, "gate_bond,%d\n", o->gate_bond);
        fprintf(fp, "gate_cand_bond,%d\n", o->gate_cand_bond);
        fprintf(fp, "gate_floater,%d\n", o->gate_floater);
        fprintf(fp, "gate_cc,%d\n", o->gate_cc);
        fprintf(fp, "gate_orient,%d\n", o->gate_orient);
        fprintf(fp, "stage_A_pass,%d\n", o->stage_A_pass);
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/dir_hist_bpm.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp, "dir,count,frac\n");
        for (d = 0; d < NDIR; ++d)
            fprintf(fp, "%s,%d,%.16e\n", dir_name(d), o->dir_cnt[d],
                    o->dir_cnt[d] / (double)(o->n_bond > 0 ? o->n_bond : 1));
        fclose(fp);
    }
}

int main(void)
{
    BoxDensePackConfig cfg;
    BoxDensePackReport prep;
    CensusOut o;
    CandidateList cands;
    int need_s, need_b, rc, b, i;
    double mass, vol;
    int all_pass;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    memset(&o, 0, sizeof(o));
    memset(&cfg, 0, sizeof(cfg));
    memset(&prep, 0, sizeof(prep));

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
    cfg.sep_eps = 0.0; /* allow true contact; gap_tol=1e-9 can match */
    cfg.R_start_frac = PACK_R0_FRAC;
    cfg.dR_frac = PACK_DR_FRAC;
    cfg.max_stage = PACK_COMPRESS_CYC;
    cfg.iter_per_stage = PACK_ITER;
    cfg.push_frac = PACK_PUSH;

    need_s = (int)floor(PHI_TARGET * L_BEAM * W_BEAM * H_BEAM /
                        ((4.0 / 3.0) * M_PI * R_SPH * R_SPH * R_SPH) + 0.5) +
             128;
    if (need_s < 4096) need_s = 4096;
    need_b = need_s * 16;
    if (need_b < 65536) need_b = 65536;

    if (prototype_initialize(16, 16, need_s, need_b) != 0) return 1;

    printf("[BPM_S35] packing then CONTACT census; R=%.6g phi_target=%.3f\n",
           R_SPH, PHI_TARGET);
    rc = sphere_generate_box_random_dense(&cfg, &prep);
    if (rc != 0 || prep.overlap_pairs != 0 || prep.phi_solid <= 0.0) {
        printf("[BPM_S35] packing gate fail rc=%d overlap=%d phi=%.4f conv=%d\n",
               rc, prep.overlap_pairs, prep.phi_solid, prep.converged);
        prototype_finalize();
        return 2;
    }

    o.n_sph = sphere_num;
    o.phi_solid = prep.phi_solid;
    o.phi_nominal = prep.phi_nominal;
    o.porosity = prep.porosity;
    o.overlap_pairs = count_pack_overlap(prep.R, 0.0, &o.min_lambda);

    mass = RHO_MAT * (4.0 / 3.0) * M_PI * prep.R * prep.R * prep.R;
    for (i = 0; i < sphere_num; ++i) {
        sphere_mass[i] = mass;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * prep.R * prep.R;
        }
    }

    /* CONTACT Neighbor → capture n_cand → Builder 1:1 → bond_create */
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = GAP_TOL;
    proto_bond_rcut = RCUT_SEARCH_FAC * prep.R;
    proto_sphere_radius = prep.R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_pb_enable_fn = proto_pb_enable_fs = 1;
    proto_pb_enable_mb = proto_pb_enable_mt = 1;
    proto_pb_bending_scale = 1.0;
    bond_num = 0;

    if (candidate_list_init(&cands, proto_cap_bond) != 0) {
        printf("[BPM_S35] candidate_list_init failed\n");
        prototype_finalize();
        return 3;
    }
    printf("[BPM_S35] CONTACT search (O(N^2), N=%d) ...\n", sphere_num);
    if (neighbor_search_all_pairs(&cands) != 0) {
        candidate_list_free(&cands);
        prototype_finalize();
        return 4;
    }
    o.n_cand = cands.n;
    printf("[BPM_S35] n_candidate=%d\n", o.n_cand);

    if (interaction_build_bonds_from_candidates(
            &cands, BUILD_POLICY_LEGACY_BOND_1TO1) != 0) {
        candidate_list_free(&cands);
        prototype_finalize();
        return 5;
    }
    candidate_list_free(&cands);

    if (bond_create() != 0) {
        prototype_finalize();
        return 6;
    }
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) {
        prototype_finalize();
        return 7;
    }
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }

    o.n_bond = bond_num;
    coord_dir_network(&o);

    /* Recompute phi from actual spheres (REPORT only) */
    vol = 0.0;
    for (i = 0; i < sphere_num; ++i)
        vol += (4.0 / 3.0) * M_PI * sphere_radius[i] * sphere_radius[i] *
               sphere_radius[i];
    o.phi_solid = vol / (L_BEAM * W_BEAM * H_BEAM + 1e-30);
    o.porosity = 1.0 - o.phi_solid;

    /* Stage A hard gates — no Z>=4/6, no phi hard gate */
    o.gate_overlap = (o.overlap_pairs == 0);
    o.gate_bond = (o.n_bond > 0) &&
                  (proto_bond_policy == BOND_POLICY_CONTACT);
    o.gate_cand_bond =
        (o.n_bond > 0) && (o.n_cand > 0) &&
        (fabs((double)o.n_cand - (double)o.n_bond) /
             (double)o.n_cand <= CAND_BOND_REL);
    o.gate_floater = (o.frac_floater_int <= FLOATER_MAX);
    o.gate_cc = (o.cc_cover >= CC_COVER_MIN);
    o.gate_orient = (o.n_bond > 0) && (o.frac_ortho <= ORTHO_MAX) &&
                    (o.frac_diag >= DIAG_MIN);
    o.stage_A_pass = o.gate_overlap && o.gate_bond && o.gate_cand_bond &&
                     o.gate_floater && o.gate_cc && o.gate_orient;

    write_reports(&o);

    printf("[BPM_S35] N=%d phi=%.4f(report) overlap=%d cand=%d bond=%d "
           "Z=%.3f(report) floater=%.3f cc=%.3f ortho=%.3f diag=%.3f\n",
           o.n_sph, o.phi_solid, o.overlap_pairs, o.n_cand, o.n_bond,
           o.Z_mean, o.frac_floater_int, o.cc_cover, o.frac_ortho, o.frac_diag);
    printf("[BPM_S35] StageA: overlap=%d bond=%d cand~bond=%d floater=%d "
           "cc=%d orient=%d => %s\n",
           o.gate_overlap, o.gate_bond, o.gate_cand_bond, o.gate_floater,
           o.gate_cc, o.gate_orient, o.stage_A_pass ? "PASS" : "FAIL");
    printf("[BPM_S35] wrote %s/report/census_s35.txt\n", OUT_DIR);

    all_pass = o.stage_A_pass;
    prototype_finalize();
    return all_pass ? 0 : 3;
}
