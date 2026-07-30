/*
 * Phase-2 G5-1 — RegionTet::inside() verification
 *
 * Only validates PackingRegionFn for one tet.
 * No Solver, no Host, no Particle generation, no Packing run.
 *
 * Cases: inside / outside / face / edge / vertex (closed, unified tol).
 * Result/G5-1/log/report.txt
 */
#include <stdio.h>
#include <stdlib.h>

#include "proto_api.h"
#include "region.h"

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\G5-1 mkdir Result\\G5-1");
    system("if not exist Result\\G5-1\\log mkdir Result\\G5-1\\log");
#else
    system("mkdir -p Result/G5-1/log");
#endif
}

static int expect_in(const char *name, RegionTet *t,
                     double x, double y, double z, int want, FILE *rep)
{
    int got = region_tet_inside(x, y, z, t);
    int ok = (got == want);
    fprintf(rep, "  %-18s (%.4f,%.4f,%.4f) expect=%s got=%s  %s\n",
            name, x, y, z,
            want ? "IN" : "OUT",
            got ? "IN" : "OUT",
            ok ? "PASS" : "FAIL");
    return ok;
}

int main(void)
{
    RegionTet tet;
    PackingRegionFn fn;
    FILE *rep, *lock;
    int ok = 1;
    int n_pass = 0, n_fail = 0;

    printf("[G5-1] RegionTet::inside() — Generic Region API (Tet)\n");
    ensure_dirs();

    /* Unit tet: (0,0,0)(1,0,0)(0,1,0)(0,0,1) */
    tet.x1 = 0.0; tet.y1 = 0.0; tet.z1 = 0.0;
    tet.x2 = 1.0; tet.y2 = 0.0; tet.z2 = 0.0;
    tet.x3 = 0.0; tet.y3 = 1.0; tet.z3 = 0.0;
    tet.x4 = 0.0; tet.y4 = 0.0; tet.z4 = 1.0;

    /* API shape check: callable as PackingRegionFn */
    fn = region_tet_inside;
    (void)fn;

    rep = fopen("Result/G5-1/log/report.txt", "w");
    if (!rep) {
        return 1;
    }

    fprintf(rep, "Phase-2 G5-1 — RegionTet::inside()\n");
    fprintf(rep, "Tet: (0,0,0)(1,0,0)(0,1,0)(0,0,1)\n");
    fprintf(rep, "Tolerance: same as point_in_tet (closed set)\n");
    fprintf(rep, "No Solver / Host / Packing / Particles.\n\n");
    fprintf(rep, "Checks:\n");

#define RUN(name, x, y, z, want) do { \
    if (expect_in(name, &tet, x, y, z, want, rep)) n_pass++; \
    else { n_fail++; ok = 0; } \
} while (0)

    /* Interior */
    RUN("centroid",     0.25, 0.25, 0.25, 1);
    RUN("near_vertex1", 0.05, 0.05, 0.05, 1);

    /* Exterior */
    RUN("outside_x",    2.00, 0.00, 0.00, 0);
    RUN("outside_neg", -0.10, 0.10, 0.10, 0);
    RUN("outside_sum",  0.50, 0.50, 0.50, 0); /* x+y+z=1.5 > 1 */

    /* Vertices — closed => IN */
    RUN("vertex_1",     0.00, 0.00, 0.00, 1);
    RUN("vertex_2",     1.00, 0.00, 0.00, 1);
    RUN("vertex_3",     0.00, 1.00, 0.00, 1);
    RUN("vertex_4",     0.00, 0.00, 1.00, 1);

    /* Edges — midpoints of edges => IN */
    RUN("edge_12",      0.50, 0.00, 0.00, 1);
    RUN("edge_13",      0.00, 0.50, 0.00, 1);
    RUN("edge_14",      0.00, 0.00, 0.50, 1);
    RUN("edge_23",      0.50, 0.50, 0.00, 1);

    /* Faces — face centroids (barycentric on face) => IN */
    /* Face 123 (z=0): (1/3,1/3,0) */
    RUN("face_123",     1.0/3.0, 1.0/3.0, 0.0, 1);
    /* Face 124 (y=0): (1/3,0,1/3) */
    RUN("face_124",     1.0/3.0, 0.0, 1.0/3.0, 1);
    /* Face 134 (x=0): (0,1/3,1/3) */
    RUN("face_134",     0.0, 1.0/3.0, 1.0/3.0, 1);
    /* Face 234 (x+y+z=1): (1/3,1/3,1/3) */
    RUN("face_234",     1.0/3.0, 1.0/3.0, 1.0/3.0, 1);

#undef RUN

    fprintf(rep, "\nSUMMARY: pass=%d fail=%d -> %s\n",
            n_pass, n_fail, ok ? "PASS" : "FAIL");
    fprintf(rep, "API: region_tet_inside fits PackingRegionFn.\n");
    if (ok) {
        fprintf(rep, "Next: G5-2 Inactive Tet Region\n");
    }
    fclose(rep);

    if (ok) {
        lock = fopen("Result/G5-1/log/VERIFICATION_LOCKED.txt", "w");
        if (lock) {
            fprintf(lock,
                    "Prototype Phase-2 G5-1 PASS\n"
                    "RegionTet::inside verified (IN/OUT/face/edge/vertex).\n"
                    "Packing Generator unchanged.\n"
                    "Next: G5-2 Inactive Tet Region\n");
            fclose(lock);
        }
    }

    printf("[G5-1] pass=%d fail=%d -> %s\n",
           n_pass, n_fail, ok ? "PASS" : "FAIL");
    printf("[G5-1] Result/G5-1/log/report.txt\n");
    return ok ? 0 : 1;
}
