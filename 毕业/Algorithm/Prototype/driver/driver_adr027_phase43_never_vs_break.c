/*
 * ADR027 Phase 4.3 — Interface NEVER vs domain PP breakable contrast.
 *
 * Same scene holds:
 *   (A) PC Projection Attachment: sphere0 ↔ FEM face, fail_mode=NEVER
 *   (B) PP Bond: sphere1–sphere2, finite bond_ft → bond_check_break
 *
 * Narrative gates:
 *   - PP bond breaks under tension via bond_check_break
 *   - PC attach stays valid; NEVER; not stored in bond_*
 *   - bond_check_break does not invalidate pc_attach
 *
 * NOT BR2. Does not change product Bond-led / Proxy defaults.
 * OUT: Result/ADR027_Phase4.3/
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "pc_projection_attach.h"

#define OUT "Result/ADR027_Phase4.3"
#define K_ATTACH 1.0e4
#define K_BOND   1.0e3
#define FT_BOND  50.0
#define L0_BOND  1.0
#define R_SPHERE 0.06

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ADR027_Phase4.3 mkdir Result\\ADR027_Phase4.3");
    system("if not exist Result\\ADR027_Phase4.3\\report mkdir Result\\ADR027_Phase4.3\\report");
    system("if not exist Result\\ADR027_Phase4.3\\vtk mkdir Result\\ADR027_Phase4.3\\vtk");
#else
    system("mkdir -p " OUT "/report " OUT "/vtk");
#endif
}

static void clear_sphere_f(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
}

static void clear_node_f(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static int write_vtk(const char *path, int frame, int bond_state)
{
    FILE *fp;
    int i;
    /* points: 3 nodes + 3 spheres + 1 anchor = 7 */
    fp = fopen(path, "w");
    if (!fp)
        return -1;

    fprintf(fp, "# vtk DataFile Version 3.0\n");
    fprintf(fp, "ADR027 Phase4.3 contrast frame %d\n", frame);
    fprintf(fp, "ASCII\nDATASET UNSTRUCTURED_GRID\n");
    fprintf(fp, "POINTS 7 double\n");
    for (i = 0; i < 3; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", node_x[i], node_y[i], node_z[i]);
    for (i = 0; i < 3; ++i)
        fprintf(fp, "%.8e %.8e %.8e\n", sphere_x[i], sphere_y[i], sphere_z[i]);
    fprintf(fp, "%.8e %.8e %.8e\n",
            pc_attach_num > 0 ? pc_attach_bx[0] : 0.0,
            pc_attach_num > 0 ? pc_attach_by[0] : 0.0,
            pc_attach_num > 0 ? pc_attach_bz[0] : 0.0);

    /* cells: face, 3 sphere verts, anchor, PC line(0-B), PP line(1-2) = 7 */
    fprintf(fp, "CELLS 7 20\n");
    fprintf(fp, "3 0 1 2\n");     /* FEM face */
    fprintf(fp, "1 3\n");         /* sphere0 interface */
    fprintf(fp, "1 4\n");         /* sphere1 PP */
    fprintf(fp, "1 5\n");         /* sphere2 PP */
    fprintf(fp, "1 6\n");         /* anchor B */
    fprintf(fp, "2 3 6\n");       /* PC attach */
    fprintf(fp, "2 4 5\n");       /* PP bond */
    fprintf(fp, "CELL_TYPES 7\n");
    fprintf(fp, "5\n1\n1\n1\n1\n3\n3\n");

    fprintf(fp, "CELL_DATA 7\n");
    fprintf(fp, "SCALARS cell_role int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "1\n");  /* face */
    fprintf(fp, "2\n");  /* s0 */
    fprintf(fp, "5\n");  /* s1 domain */
    fprintf(fp, "5\n");  /* s2 domain */
    fprintf(fp, "3\n");  /* B */
    fprintf(fp, "4\n");  /* PC attach NEVER */
    fprintf(fp, "6\n");  /* PP bond (may break) */

    fprintf(fp, "SCALARS pp_bond_state int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "0\n0\n0\n0\n0\n0\n%d\n", bond_state);

    fprintf(fp, "SCALARS pc_valid int 1\nLOOKUP_TABLE default\n");
    fprintf(fp, "0\n0\n0\n0\n0\n%d\n0\n",
            (pc_attach_num > 0 && pc_attach_valid[0]) ? 1 : 0);

    fclose(fp);
    return 0;
}

static int setup(void)
{
    int i;
    if (prototype_initialize(16, 8, 16, 16) != 0)
        return -1;
    if (pc_attach_init(4) != 0)
        return -1;

    /* FEM triangle */
    node_num = 3;
    node_x[0] = 0.0; node_y[0] = 0.0; node_z[0] = 0.0;
    node_x[1] = 1.0; node_y[1] = 0.0; node_z[1] = 0.0;
    node_x[2] = 0.0; node_y[2] = 1.0; node_z[2] = 0.0;
    for (i = 0; i < 3; ++i) {
        node_vx[i] = node_vy[i] = node_vz[i] = 0.0;
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
        node_mass[i] = 1.0;
    }
    tet_num = 0;

    /* sphere0: interface DEM above face centroid */
    /* sphere1–2: domain PP pair along +x, away from face */
    sphere_num = 3;
    sphere_x[0] = 1.0 / 3.0; sphere_y[0] = 1.0 / 3.0; sphere_z[0] = 0.18;
    sphere_x[1] = 2.0;       sphere_y[1] = 0.0;       sphere_z[1] = 0.5;
    sphere_x[2] = 2.0 + L0_BOND; sphere_y[2] = 0.0;  sphere_z[2] = 0.5;
    for (i = 0; i < 3; ++i) {
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
        sphere_radius[i] = R_SPHERE;
        sphere_mass[i] = 1.0;
        sphere_motion_mode[i] = MOTION_FREE;
        sphere_region[i] = REGION_DEM;
        sphere_hostTet[i] = HOST_INVALID;
    }

    /* Domain PP bond (manual row; not via PC attach) */
    bond_num = 1;
    bond_sphereA[0] = 1;
    bond_sphereB[0] = 2;
    bond_active[0] = BOND_ACTIVE;
    bond_kn[0] = K_BOND;
    bond_ks[0] = 0.0;
    bond_L0[0] = L0_BOND;
    bond_rx0[0] = L0_BOND; bond_ry0[0] = 0.0; bond_rz0[0] = 0.0;
    bond_fn[0] = bond_fs[0] = 0.0;
    bond_ft[0] = FT_BOND;
    bond_break_step[0] = -1;
    bond_break_force[0] = 0.0;

    proto_pc_projection_enable = 1;
    /* leave proto_pp_interaction_law at default Bond-led */
    return 0;
}

int main(void)
{
    FILE *fp;
    int idx;
    int n_break = 0;
    int pass_pc = 0, pass_pp_break = 0, pass_pc_survives = 0;
    int pass_paths = 0, pass_all = 0;
    int bond_state_before, bond_state_after;
    double fn_before = 0.0, attach_fz = 0.0;

    ensure_dirs();
    if (setup() != 0) {
        fprintf(stderr, "[P4.3] setup fail\n");
        return 1;
    }

    /* ---- PC Projection Attachment (NEVER) ---- */
    idx = pc_attach_project_build(0, 0, 1, 2, -1, -1, 0, K_ATTACH, 0.0);
    pass_pc = (idx >= 0 &&
               pc_attach_fail_mode[0] == PC_ATTACH_FAIL_NEVER &&
               pc_attach_valid[0] == 1 &&
               pc_attach_num == 1);

    write_vtk(OUT "/vtk/frame_0000_initial.vtk", 0, BOND_ACTIVE);

    /* Stretch interface sphere — attach force, still NEVER */
    sphere_z[0] += 0.08;
    clear_sphere_f();
    clear_node_f();
    pc_attach_apply_force();
    attach_fz = sphere_fz[0];
    write_vtk(OUT "/vtk/frame_0001_pc_loaded.vtk", 1, BOND_ACTIVE);

    /* Stretch PP pair until Fn > Ft: delta L = 0.1 → Fn = kn*0.1 = 100 > 50 */
    sphere_x[2] += 0.10;
    clear_sphere_f();
    bond_compute_force();
    fn_before = bond_fn[0];
    bond_state_before = bond_active[0];
    write_vtk(OUT "/vtk/frame_0002_pp_tension.vtk", 2, bond_state_before);

    n_break = bond_check_break(1);
    bond_state_after = bond_active[0];
    pass_pp_break = (n_break == 1 &&
                     bond_state_before == BOND_ACTIVE &&
                     bond_state_after == BOND_BROKEN &&
                     fn_before > FT_BOND &&
                     bond_break_step[0] == 1);

    /* PC must survive break path unchanged */
    pass_pc_survives = (pc_attach_valid[0] == 1 &&
                        pc_attach_fail_mode[0] == PC_ATTACH_FAIL_NEVER &&
                        pc_attach_verify_never_broken() == 0 &&
                        fabs(attach_fz) > 1e-8);

    /* Second break call: no new PP breaks; PC still intact */
    clear_sphere_f();
    bond_compute_force(); /* BROKEN → zero force */
    {
        int n2 = bond_check_break(2);
        if (n2 != 0)
            pass_pp_break = 0;
    }

    /* Path separation: PC not in bond table as attach; bond_num still 1 (broken row) */
    pass_paths = (bond_num == 1 &&
                  pc_attach_num == 1 &&
                  bond_sphereA[0] == 1 && bond_sphereB[0] == 2 &&
                  pc_attach_sphere_id[0] == 0);

    /* Keep loading PC after PP broke — still NEVER */
    sphere_z[0] += 0.02;
    clear_sphere_f();
    clear_node_f();
    pc_attach_apply_force();
    if (!(pc_attach_valid[0] == 1 && fabs(sphere_fz[0]) > 1e-8))
        pass_pc_survives = 0;

    write_vtk(OUT "/vtk/frame_0003_after_break.vtk", 3, bond_state_after);
    write_vtk(OUT "/vtk/frame_0004_pc_still_alive.vtk", 4, bond_state_after);

    pass_all = pass_pc && pass_pp_break && pass_pc_survives && pass_paths;

    fp = fopen(OUT "/report/gates.csv", "w");
    if (fp) {
        fprintf(fp, "gate,result\n");
        fprintf(fp, "PC_attach_NEVER_built,%s\n", pass_pc ? "PASS" : "FAIL");
        fprintf(fp, "PP_bond_breaks_via_bond_check_break,%s\n",
                pass_pp_break ? "PASS" : "FAIL");
        fprintf(fp, "PC_survives_break_path,%s\n",
                pass_pc_survives ? "PASS" : "FAIL");
        fprintf(fp, "Storage_paths_separated,%s\n", pass_paths ? "PASS" : "FAIL");
        fprintf(fp, "Phase4.3_overall,%s\n", pass_all ? "PASS" : "FAIL");
        fclose(fp);
    }
    fp = fopen(OUT "/report/metrics.csv", "w");
    if (fp) {
        fprintf(fp, "metric,value\n");
        fprintf(fp, "pc_attach_num,%d\n", pc_attach_num);
        fprintf(fp, "pc_fail_mode,%d\n", pc_attach_fail_mode[0]);
        fprintf(fp, "pc_valid,%d\n", pc_attach_valid[0]);
        fprintf(fp, "pc_attach_fz,%.8e\n", attach_fz);
        fprintf(fp, "bond_num,%d\n", bond_num);
        fprintf(fp, "bond_fn_before_break,%.8e\n", fn_before);
        fprintf(fp, "bond_ft,%.8e\n", FT_BOND);
        fprintf(fp, "n_break_step1,%d\n", n_break);
        fprintf(fp, "bond_active_after,%d\n", bond_state_after);
        fprintf(fp, "bond_break_step,%d\n", bond_break_step[0]);
        fprintf(fp, "BOND_BROKEN_enum,%d\n", BOND_BROKEN);
        fprintf(fp, "PC_ATTACH_FAIL_NEVER,%d\n", PC_ATTACH_FAIL_NEVER);
        fclose(fp);
    }
    fp = fopen(OUT "/report/report.txt", "w");
    if (fp) {
        fprintf(fp, "ADR027 Phase 4.3 — NEVER vs PP-break contrast\n");
        fprintf(fp, "Interface: pc_attach fail_mode=NEVER (not bond_ft)\n");
        fprintf(fp, "Domain:    PP bond with Ft=%.1f broke when Fn=%.1f\n",
                FT_BOND, fn_before);
        fprintf(fp, "n_break=%d bond_active: %d -> %d\n",
                n_break, bond_state_before, bond_state_after);
        fprintf(fp, "PC valid after break=%d attach_fz=%.4e\n",
                pc_attach_valid[0], attach_fz);
        fprintf(fp, "Overall: %s\n", pass_all ? "PASS" : "FAIL");
        fprintf(fp, "VTK: %s/vtk/\n", OUT);
        fclose(fp);
    }
    fp = fopen(OUT "/vtk/README.txt", "w");
    if (fp) {
        fprintf(fp, "cell_role: 1=FEM face, 2=interface sphere, 3=anchor B,\n");
        fprintf(fp, "  4=PC attach(NEVER), 5=domain spheres, 6=PP bond line\n");
        fprintf(fp, "pp_bond_state on cell 6: 1=ACTIVE, 2=BROKEN\n");
        fclose(fp);
    }

    printf("[P4.3] pc=%s pp_break=%s pc_survive=%s paths=%s | %s\n",
           pass_pc ? "PASS" : "FAIL",
           pass_pp_break ? "PASS" : "FAIL",
           pass_pc_survives ? "PASS" : "FAIL",
           pass_paths ? "PASS" : "FAIL",
           pass_all ? "PASS" : "FAIL");

    pc_attach_shutdown();
    prototype_finalize();
    return pass_all ? 0 : 2;
}
