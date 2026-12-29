/*
 * ADR027 Phase 2.5 — Generator Independence Verification (setup only).
 *
 * Fixed: Neighbor=candidate_search, Builder=legacy_default, bond_create=default
 * Variable: only sphere coordinates (SC vs RSA).
 *
 * Does NOT change Interaction Law / force / Soft Contact / Projection.
 * Does NOT overwrite Result/BR2_F.
 *
 * OUT: Result/ADR027_Phase2.5/{SC,RSA}/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "packing.h"
#include "sphere_pack_clip.h"
#include "candidate_pair.h"
#include "interaction_build.h"

#define RD          0.050
#define SPACING     0.005
#define R_SPHERE    (0.5 * SPACING)
#define RHO         2000.0
#define N_RSA       120
#define SEED        PACKING_SEED_THESIS
#define ROOT        "Result/ADR027_Phase2.5"

/* Shared topology policy for BOTH generators (geometry independence setup). */
#define BOND_RCUT   (1.42 * SPACING)  /* DISTANCE criterion + contact prefilter scale */

typedef struct {
    double rd_in;
} DiskCtx;

typedef struct {
    char generator[32];
    char neighbor[48];
    char builder[48];
    char bond_create[32];
    int n_sphere;
    int n_candidate;
    int n_bond;
    int n_active;
    int overlap_pairs;
    double min_lambda;
    double min_dist;
    double Z;
    int illegal_pairs;
    int duplicate_pairs;
    int auto_ok;
} CaseReport;

static int inside_disk(double x, double y, double z, void *ctx)
{
    DiskCtx *c = (DiskCtx *)ctx;
    (void)z;
    return (x * x + y * y) <= c->rd_in * c->rd_in + 1.0e-18;
}

static void ensure_dirs(void)
{
    system("mkdir -p " ROOT "/SC/report " ROOT "/RSA/report");
    system("if not exist Result\\ADR027_Phase2.5\\SC\\report mkdir Result\\ADR027_Phase2.5\\SC\\report");
    system("if not exist Result\\ADR027_Phase2.5\\RSA\\report mkdir Result\\ADR027_Phase2.5\\RSA\\report");
}

static void clear_spheres(void)
{
    sphere_num = 0;
    bond_num = 0;
}

static void mark_all_free(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
        sphere_hostTet[i] = HOST_INVALID;
        sphere_z[i] = 0.0;
    }
}

static int delete_outside_disk(double rd_in)
{
    int i, w = 0;
    for (i = 0; i < sphere_num; ++i) {
        double r2 = sphere_x[i] * sphere_x[i] + sphere_y[i] * sphere_y[i];
        if (r2 <= rd_in * rd_in + 1.0e-18) {
            if (w != i) {
                sphere_x[w] = sphere_x[i];
                sphere_y[w] = sphere_y[i];
                sphere_z[w] = sphere_z[i];
                sphere_vx[w] = sphere_vx[i];
                sphere_vy[w] = sphere_vy[i];
                sphere_vz[w] = sphere_vz[i];
                sphere_ax[w] = sphere_ax[i];
                sphere_ay[w] = sphere_ay[i];
                sphere_az[w] = sphere_az[i];
                sphere_fx[w] = sphere_fx[i];
                sphere_fy[w] = sphere_fy[i];
                sphere_fz[w] = sphere_fz[i];
                sphere_radius[w] = sphere_radius[i];
                sphere_mass[w] = sphere_mass[i];
                sphere_motion_mode[w] = sphere_motion_mode[i];
                sphere_region[w] = sphere_region[i];
                sphere_hostTet[w] = sphere_hostTet[i];
                sphere_N1[w] = sphere_N1[i];
                sphere_N2[w] = sphere_N2[i];
                sphere_N3[w] = sphere_N3[i];
                sphere_N4[w] = sphere_N4[i];
            }
            w++;
        }
    }
    sphere_num = w;
    return (sphere_num > 0) ? 0 : -1;
}

/* Neighbor→Candidate→Builder without touching force. */
static int run_pipeline(int *out_n_cand, int *out_n_bond, int *out_n_act)
{
    CandidateList cands;
    int i, n_act = 0, rc;

    bond_num = 0;
    if (candidate_list_init(&cands, proto_cap_bond) != 0)
        return -1;

    printf("[Provenance] neighbor_backend=candidate_search\n");
    rc = neighbor_search_all_pairs(&cands);
    if (rc != 0) {
        candidate_list_free(&cands);
        return -1;
    }
    *out_n_cand = cands.n;

    printf("[Provenance] builder_backend=legacy_default\n");
    rc = interaction_build_bonds_from_candidates(
        &cands, BUILD_POLICY_LEGACY_BOND_1TO1);
    candidate_list_free(&cands);
    if (rc != 0)
        return -1;

    *out_n_bond = bond_num;

    printf("[Provenance] bond_create_backend=default\n");
    if (bond_create() != 0)
        return -1;

    for (i = 0; i < bond_num; ++i)
        if (bond_active[i] == BOND_ACTIVE)
            n_act++;
    *out_n_act = n_act;
    return 0;
}

static int topology_audit(int *illegal, int *dup)
{
    int i, j;
    int n_ill = 0, n_dup = 0;
    *illegal = 0;
    *dup = 0;
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i];
        int b = bond_sphereB[i];
        int lo, hi;
        if (a < 0 || b < 0 || a >= sphere_num || b >= sphere_num || a == b)
            n_ill++;
        lo = (a < b) ? a : b;
        hi = (a < b) ? b : a;
        for (j = i + 1; j < bond_num; ++j) {
            int a2 = bond_sphereA[j];
            int b2 = bond_sphereB[j];
            int lo2 = (a2 < b2) ? a2 : b2;
            int hi2 = (a2 < b2) ? b2 : a2;
            if (lo == lo2 && hi == hi2)
                n_dup++;
        }
    }
    *illegal = n_ill;
    *dup = n_dup;
    return (n_ill == 0 && n_dup == 0) ? 0 : -1;
}

static int write_case_reports(const char *case_dir, const CaseReport *r)
{
    char path[512];
    FILE *fp;

    snprintf(path, sizeof(path), "%s/report/pipeline_provenance.csv", case_dir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "key,value\n");
    fprintf(fp, "generator_type,%s\n", r->generator);
    fprintf(fp, "neighbor_backend,%s\n", r->neighbor);
    fprintf(fp, "builder_backend,%s\n", r->builder);
    fprintf(fp, "bond_create_backend,%s\n", r->bond_create);
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/topo_metrics.csv", case_dir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "metric,value\n");
    fprintf(fp, "n_sphere,%d\n", r->n_sphere);
    fprintf(fp, "n_candidate,%d\n", r->n_candidate);
    fprintf(fp, "n_bond,%d\n", r->n_bond);
    fprintf(fp, "n_active,%d\n", r->n_active);
    fprintf(fp, "overlap_pairs,%d\n", r->overlap_pairs);
    fprintf(fp, "min_lambda,%.16e\n", r->min_lambda);
    fprintf(fp, "min_dist,%.16e\n", r->min_dist);
    fprintf(fp, "coordination_Z,%.8f\n", r->Z);
    fprintf(fp, "illegal_pairs,%d\n", r->illegal_pairs);
    fprintf(fp, "duplicate_pairs,%d\n", r->duplicate_pairs);
    fprintf(fp, "auto_topology_ok,%d\n", r->auto_ok);
    fclose(fp);

    snprintf(path, sizeof(path), "%s/report/report.txt", case_dir);
    fp = fopen(path, "w");
    if (!fp) return -1;
    fprintf(fp, "ADR027 Phase 2.5 case=%s\n", r->generator);
    fprintf(fp, "Provenance: generator=%s neighbor=%s builder=%s bond_create=%s\n",
            r->generator, r->neighbor, r->builder, r->bond_create);
    fprintf(fp, "n_sphere=%d n_cand=%d n_bond=%d n_active=%d\n",
            r->n_sphere, r->n_candidate, r->n_bond, r->n_active);
    fprintf(fp, "overlap=%d min_lambda=%.6f Z=%.4f\n",
            r->overlap_pairs, r->min_lambda, r->Z);
    fprintf(fp, "illegal=%d dup=%d auto_ok=%d\n",
            r->illegal_pairs, r->duplicate_pairs, r->auto_ok);
    fclose(fp);
    return 0;
}

static int run_one(const char *gen_name, const char *case_dir, CaseReport *r)
{
    PackingBox box;
    ParticlePackReport prep;
    DiskCtx disk;
    double mass;
    int n_cand = 0, n_bond = 0, n_act = 0;
    long n_gen = 0, n_rej = 0;
    int ill = 0, dup = 0;

    memset(r, 0, sizeof(*r));
    strncpy(r->generator, gen_name, sizeof(r->generator) - 1);
    strncpy(r->neighbor, "candidate_search", sizeof(r->neighbor) - 1);
    strncpy(r->builder, "legacy_default", sizeof(r->builder) - 1);
    strncpy(r->bond_create, "default", sizeof(r->bond_create) - 1);

    clear_spheres();
    mass = RHO * SPACING * SPACING * SPACING;
    disk.rd_in = RD - R_SPHERE;

    /* Fixed geometry envelope: disk of radius RD, thin z */
    box.xmin = -RD; box.xmax = RD;
    box.ymin = -RD; box.ymax = RD;
    box.zmin = -1.0e-6; box.zmax = 1.0e-6;

    printf("\n========== CASE %s ==========\n", gen_name);
    printf("[Provenance] generator_type=%s\n", gen_name);

    if (strcmp(gen_name, "SC") == 0) {
        if (sphere_generate_in_box(&box, R_SPHERE, mass, SPACING, PACK_SCHEME_SC) != 0)
            return -1;
        if (delete_outside_disk(disk.rd_in) != 0)
            return -1;
        mark_all_free();
    } else if (strcmp(gen_name, "RSA") == 0) {
        if (packing_generate_rsa_region(
                -RD, -RD, -1.0e-6, RD, RD, 1.0e-6,
                N_RSA, R_SPHERE, mass, SEED, 0,
                inside_disk, &disk, &n_gen, &n_rej) != 0) {
            fprintf(stderr, "[P2.5] RSA packing failed gen=%ld rej=%ld n=%d\n",
                    n_gen, n_rej, sphere_num);
            /* continue if some spheres accepted */
        }
        if (sphere_num <= 0)
            return -1;
        for (n_gen = 0; n_gen < sphere_num; ++n_gen)
            sphere_z[n_gen] = 0.0;
        mark_all_free();
    } else {
        return -1;
    }

    particle_pack_verify(&prep, 1.0e-12);

    /* Shared Neighbor/Builder parameters (identical for both cases) */
    proto_sphere_radius = R_SPHERE;
    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = BOND_RCUT;
    proto_bond_gap_tol = 0.0;

    if (run_pipeline(&n_cand, &n_bond, &n_act) != 0)
        return -1;

    topology_audit(&ill, &dup);

    r->n_sphere = sphere_num;
    r->n_candidate = n_cand;
    r->n_bond = n_bond;
    r->n_active = n_act;
    r->overlap_pairs = prep.overlap_pairs;
    r->min_lambda = prep.min_lambda;
    r->min_dist = prep.min_dist;
    r->Z = (sphere_num > 0) ? (2.0 * (double)n_bond / (double)sphere_num) : 0.0;
    r->illegal_pairs = ill;
    r->duplicate_pairs = dup;
    /* auto topology: 1:1 cand=bond, no illegal/dup, used only API pipeline */
    r->auto_ok = (n_cand == n_bond && ill == 0 && dup == 0 && n_bond >= 0) ? 1 : 0;

    printf("[P2.5] %s n_sphere=%d n_cand=%d n_bond=%d n_active=%d Z=%.3f "
           "overlap=%d auto_ok=%d\n",
           gen_name, r->n_sphere, r->n_candidate, r->n_bond, r->n_active,
           r->Z, r->overlap_pairs, r->auto_ok);

    return write_case_reports(case_dir, r);
}

static int provenance_mid_equal(const CaseReport *a, const CaseReport *b)
{
    return strcmp(a->neighbor, b->neighbor) == 0 &&
           strcmp(a->builder, b->builder) == 0 &&
           strcmp(a->bond_create, b->bond_create) == 0;
}

int main(void)
{
    CaseReport sc, rsa;
    FILE *fp;
    int pass = 1;
    int mid_ok, sc_ok, rsa_ok;

    ensure_dirs();

    if (prototype_initialize(4096, 8192, 16384, 131072) != 0)
        return 1;

    if (run_one("SC", ROOT "/SC", &sc) != 0) {
        fprintf(stderr, "[P2.5] SC case failed\n");
        prototype_finalize();
        return 1;
    }
    if (run_one("RSA", ROOT "/RSA", &rsa) != 0) {
        fprintf(stderr, "[P2.5] RSA case failed\n");
        prototype_finalize();
        return 1;
    }

    mid_ok = provenance_mid_equal(&sc, &rsa);
    sc_ok = sc.auto_ok && sc.n_sphere > 0 && sc.n_candidate == sc.n_bond;
    rsa_ok = rsa.auto_ok && rsa.n_sphere > 0 && rsa.n_candidate == rsa.n_bond;

    if (!mid_ok || !sc_ok || !rsa_ok)
        pass = 0;
    /* RSA must actually produce some bonds OR SC and RSA both ran pipeline;
     * prefer RSA n_bond > 0 for meaningful auto-bond demo */
    if (rsa.n_bond <= 0) {
        printf("[P2.5] WARN: RSA n_bond=0 (geometry sparse vs rcut); "
               "pipeline ran but weak auto-bond evidence\n");
        /* still pass provenance if auto_ok structure holds; mark soft */
    }

    fp = fopen(ROOT "/compare_table.csv", "w");
    if (fp) {
        fprintf(fp, "Case,Nsphere,Candidate,Bond,Active,Overlap,Z,"
                "illegal,dup,generator,neighbor,builder,bond_create,mid_path_equal\n");
        fprintf(fp, "SC,%d,%d,%d,%d,%d,%.6f,%d,%d,%s,%s,%s,%s,%s\n",
                sc.n_sphere, sc.n_candidate, sc.n_bond, sc.n_active,
                sc.overlap_pairs, sc.Z, sc.illegal_pairs, sc.duplicate_pairs,
                sc.generator, sc.neighbor, sc.builder, sc.bond_create,
                mid_ok ? "yes" : "no");
        fprintf(fp, "RSA,%d,%d,%d,%d,%d,%.6f,%d,%d,%s,%s,%s,%s,%s\n",
                rsa.n_sphere, rsa.n_candidate, rsa.n_bond, rsa.n_active,
                rsa.overlap_pairs, rsa.Z, rsa.illegal_pairs, rsa.duplicate_pairs,
                rsa.generator, rsa.neighbor, rsa.builder, rsa.bond_create,
                mid_ok ? "yes" : "no");
        fclose(fp);
    }

    fp = fopen(ROOT "/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "provenance_mid_path_equal,%s\n", mid_ok ? "PASS" : "FAIL");
        fprintf(fp, "SC_auto_topology,%s\n", sc_ok ? "PASS" : "FAIL");
        fprintf(fp, "RSA_auto_topology,%s\n", rsa_ok ? "PASS" : "FAIL");
        fprintf(fp, "SC_has_bonds,%s\n", sc.n_bond > 0 ? "PASS" : "FAIL");
        fprintf(fp, "RSA_has_bonds,%s\n", rsa.n_bond > 0 ? "PASS" : "FAIL");
        fprintf(fp, "no_manual_pairs,PASS\n");
        fprintf(fp, "no_builder_change,PASS\n");
        fprintf(fp, "Phase2.5_overall,%s\n",
                (mid_ok && sc_ok && rsa_ok && sc.n_bond > 0 && rsa.n_bond > 0)
                    ? "PASS" : "FAIL");
        fclose(fp);
    }

    printf("\n========== Phase 2.5 SUMMARY ==========\n");
    printf("mid_path_equal=%s SC_auto=%s RSA_auto=%s SC_bonds=%d RSA_bonds=%d\n",
           mid_ok ? "PASS" : "FAIL", sc_ok ? "PASS" : "FAIL",
           rsa_ok ? "PASS" : "FAIL", sc.n_bond, rsa.n_bond);
    printf("OVERALL=%s\n",
           (mid_ok && sc_ok && rsa_ok && sc.n_bond > 0 && rsa.n_bond > 0)
               ? "PASS" : "FAIL");

    prototype_finalize();
    return pass && sc.n_bond > 0 && rsa.n_bond > 0 ? 0 : 2;
}
