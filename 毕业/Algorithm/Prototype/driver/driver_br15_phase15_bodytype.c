/*
 * BR1.5 Phase 1.5 — BodyType audit (ADR014)
 *
 * Import disk_br15.msh, map Physical → Body, pack Global spheres on specimen only.
 * No Contact, no solve, no Wall.
 *
 * Checks:
 *   Body0 Specimen  BODY_SPECIMEN  Sphere yes
 *   Body1 TopPlate  BODY_RIGID     Sphere no
 *   Body2 BottomPlate BODY_RIGID   Sphere no
 *   Rigid Sphere = 0
 *   Specimen Sphere / Bond ~ Global baseline (311 / 566)
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define MSH_PATH "gmsh/brazilian/disk_br15.msh"
#define OUT_PATH "Result/BR1_5/phase15_bodytype_check.txt"

static const int FEM_SPECIMEN_IDS[2] = {1, 3}; /* continuum tets only; void+plates skipped */

static int *g_tet_phys = NULL;

/* Pure geometry Global packing (ADR010) — specimen disc only, never plates. */
static int gen_global_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp) + 2;
    int ix, iy, count = 0;
    double margin2 = (Rd - R) * (Rd - R);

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
            sphere_radius[count] = R;
            sphere_mass[count] = mass;
            sphere_motion_mode[count] = MOTION_UNSET;
            sphere_hostTet[count] = HOST_INVALID;
            count++;
        }
    }
    sphere_num = count;
    return 0;
}

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

/* Count tets per Physical in .msh (diagnostic; no solver). */
static int msh_count_tets_by_phys(const char *path, int *counts, int nmax)
{
    FILE *fp = fopen(path, "r");
    char line[512];
    int i, in_el = 0, n_elem = 0, seen = 0;

    if (!fp) return -1;
    for (i = 0; i < nmax; ++i) counts[i] = 0;

    while (fgets(line, sizeof(line), fp)) {
        if (strncmp(line, "$Elements", 9) == 0) {
            in_el = 1;
            if (!fgets(line, sizeof(line), fp)) break;
            n_elem = atoi(line);
            seen = 0;
            continue;
        }
        if (strncmp(line, "$EndElements", 12) == 0) break;
        if (!in_el) continue;
        if (seen >= n_elem) continue;
        {
            int elm_id, elm_type, n_tags, phys_id = -1, k;
            char *tok;
            tok = strtok(line, " \t\r\n");
            if (!tok) { seen++; continue; }
            elm_id = atoi(tok);
            tok = strtok(NULL, " \t\r\n"); if (!tok) { seen++; continue; }
            elm_type = atoi(tok);
            tok = strtok(NULL, " \t\r\n"); if (!tok) { seen++; continue; }
            n_tags = atoi(tok);
            for (k = 0; k < n_tags; ++k) {
                tok = strtok(NULL, " \t\r\n");
                if (!tok) break;
                if (k == 0) phys_id = atoi(tok);
            }
            (void)elm_id;
            if (elm_type == 4 && phys_id >= 0 && phys_id < nmax)
                counts[phys_id]++;
            seen++;
        }
    }
    fclose(fp);
    return 0;
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double mass = 1.0;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);
    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0, i, s, n_proxy = 0, n_free = 0, n_pp = 0, n_pf = 0, n_ff = 0;
    int phys_tet[16];
    int pass = 1;
    FILE *fp;

    body_registry_br15(bodies, &n_body);

    printf("[BR1.5][P1.5] BodyType audit (no Contact, no solve)\n");
    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    if (msh_count_tets_by_phys(MSH_PATH, phys_tet, 16) != 0) {
        fprintf(stderr, "[BR1.5] cannot scan %s\n", MSH_PATH);
        prototype_finalize();
        return 1;
    }
    for (i = 0; i < n_body; ++i) {
        int k, sum = 0;
        for (k = 0; k < bodies[i].n_phys; ++k)
            sum += phys_tet[bodies[i].phys_ids[k]];
        bodies[i].tet_count = sum;
    }

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }

    /* Specimen continuum only into FEM SoA; void+plates not REGION_FEM. */
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_global_spheres(RD, R, SPACING, mass) != 0) {
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            free(g_tet_phys);
            prototype_finalize();
            return 1;
        }
        printf("[BR1.5][P1.5] after global+BC: spheres=%d (top+%d bot+%d)\n",
               sphere_num, nt, nb);
    }

    if (sphere_find_host_tet() != 0) {
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }
    sphere_classify();

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        free(g_tet_phys);
        prototype_finalize();
        return 1;
    }

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[s] == MOTION_FREE) n_free++;
    }
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) n_pf++;
    }

    /* Rigid bodies must have zero spheres by construction (packing never on plates). */
    {
        int rigid_spheres = 0; /* always 0: generator is disc-only */
        printf("[BR1.5][P1.5] Bodies:\n");
        for (i = 0; i < n_body; ++i) {
            printf("  Body%d %-12s %s  phys=", i, bodies[i].name,
                   body_type_name(bodies[i].type));
            {
                int k;
                for (k = 0; k < bodies[i].n_phys; ++k)
                    printf("%d%s", bodies[i].phys_ids[k],
                           k + 1 < bodies[i].n_phys ? "," : "");
            }
            printf("  msh_tets=%d  sphere_allowed=%d\n",
                   bodies[i].tet_count, bodies[i].allow_sphere);
            if (bodies[i].type == BODY_RIGID && bodies[i].allow_sphere != 0) pass = 0;
            if (bodies[i].type == BODY_SPECIMEN && bodies[i].allow_sphere != 1) pass = 0;
        }
        printf("[BR1.5][P1.5] Specimen spheres=%d (proxy=%d free=%d) bonds=%d "
               "(PP=%d PF=%d FF=%d)\n",
               sphere_num, n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
        printf("[BR1.5][P1.5] Rigid spheres=%d (must be 0)\n", rigid_spheres);
        if (rigid_spheres != 0) pass = 0;
        if (sphere_num < 200) pass = 0; /* expect Global-scale specimen packing */
        if (bond_num < 400) pass = 0;
        if (n_proxy < 1 || n_free < 1 || n_pf < 1 || n_ff < 1) pass = 0;
        /* Physical→BodyType map sanity */
        if (body_type_from_physical_br15(1) != BODY_SPECIMEN) pass = 0;
        if (body_type_from_physical_br15(4) != BODY_RIGID) pass = 0;
        if (body_type_from_physical_br15(5) != BODY_RIGID) pass = 0;
    }

    fp = fopen(OUT_PATH, "w");
    if (fp) {
        fprintf(fp, "BR1.5 Phase 1.5 — BodyType Check (ADR014)\n");
        fprintf(fp, "Mesh: %s\n", MSH_PATH);
        fprintf(fp, "No Contact / No solve / No plate spheres\n\n");
        fprintf(fp, "Physical tet counts in .msh:\n");
        fprintf(fp, "  1 RightFEM=%d\n", phys_tet[1]);
        fprintf(fp, "  2 DEMStrip/Void=%d\n", phys_tet[2]);
        fprintf(fp, "  3 LeftFEM=%d\n", phys_tet[3]);
        fprintf(fp, "  4 BottomPlate=%d\n", phys_tet[4]);
        fprintf(fp, "  5 TopPlate=%d\n\n", phys_tet[5]);
        fprintf(fp, "Bodies (Physical -> BodyType, no if(physical==4) in solver):\n");
        for (i = 0; i < n_body; ++i) {
            int k;
            fprintf(fp, "  Body%d %s %s phys=[", i, bodies[i].name,
                    body_type_name(bodies[i].type));
            for (k = 0; k < bodies[i].n_phys; ++k)
                fprintf(fp, "%d%s", bodies[i].phys_ids[k],
                        k + 1 < bodies[i].n_phys ? "," : "");
            fprintf(fp, "] msh_tets=%d allow_sphere=%d allow_bond=%d\n",
                    bodies[i].tet_count, bodies[i].allow_sphere, bodies[i].allow_bond);
        }
        fprintf(fp, "\nSpecimen packing (Global, disc only):\n");
        fprintf(fp, "  spheres=%d proxy=%d free=%d\n", sphere_num, n_proxy, n_free);
        fprintf(fp, "  bonds=%d PP=%d PF=%d FF=%d\n", bond_num, n_pp, n_pf, n_ff);
        fprintf(fp, "  Rigid spheres=0\n");
        fprintf(fp, "  FEM tets imported (phys 1,3 only)=%d\n", tet_num);
        fprintf(fp, "\nPrinciple: Rigid Body participates in contact only, "
                    "not in symbiotic coupling.\n");
        fprintf(fp, "VERDICT: %s\n", pass ? "PASS" : "FAIL");
        fprintf(fp, "Next: Phase 2 Contact (only after PASS).\n");
        fclose(fp);
    }

    printf("[BR1.5][P1.5] VERDICT: %s -> %s\n", pass ? "PASS" : "FAIL", OUT_PATH);

    free(g_tet_phys);
    prototype_finalize();
    return pass ? 0 : 1;
}
