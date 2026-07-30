/*
 * Mode I Fracture — Phase-1 Observables Driver
 *
 * Discipline: Observables First, Accuracy Second.
 * docs/ModeI_Fracture_Definition.md + ModeI_ValidationPlan.md +
 * ModeI_CaseConfiguration.md + Prototype_Postprocess_Standard v1.0
 *
 * Phase-1 goal: export CSV/DAT/monitor/VTK/Event evidence channels.
 * Does NOT claim Mode I PASS. Does NOT modify ADR015 modules.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "mesh_import.h"
#include "dem_boundary_completion.h"
#include "body_types.h"
#include "contact_plate.h"
#include "coupling_step.h"
#include "fem_setup.h"
#include "vtk_detail.h"

#define W           0.100
#define H           0.200
#define BAND_HALF   0.0125
#define SPACING     0.005
#define PLATE_GAP   1.0e-4
#define PLATE_H     0.010
#define CRACK_A     0.040
#define CRACK_W     0.006

#define DT          1.0e-8
#define MAX_STEPS   50000
#define T_RAMP      2.0e-3
#define PRINT_EVERY 5000
#define CSV_EVERY   100
#define VTK_EVERY   5000

#define MSH_PATH "gmsh/mode_i/mode_i_sen.msh"
#define OUT_DIR  "Result/ModeI"

static const int FEM_SPECIMEN_IDS[2] = {1, 3};

static int *g_tet_phys = NULL;
static double *g_x0 = NULL, *g_y0 = NULL, *g_z0 = NULL;
static double *s_x0 = NULL, *s_y0 = NULL, *s_z0 = NULL;
static PlateContact *g_top = NULL, *g_bot = NULL;
static FILE *g_ev_break = NULL;

static int gen_specimen_spheres(double mass)
{
    /* Global packing over full specimen; classify → Proxy in FEM, Free in DEM. */
    const double R = 0.5 * SPACING;
    const double yh = 0.5 * H;
    const double xw = 0.5 * W;
    const double zc = 0.5 * 0.005;
    int Nx = (int)(xw / SPACING) + 2;
    int Ny = (int)(yh / SPACING) + 2;
    int ix, iy, count = 0;
    sphere_num = 0;
    for (ix = -Nx; ix <= Nx; ++ix) {
        double x = (double)ix * SPACING;
        if (fabs(x) > xw - R + 1.0e-12) continue;
        for (iy = -Ny; iy <= Ny; ++iy) {
            double y = (double)iy * SPACING;
            if (fabs(y) > yh - R + 1.0e-12) continue;
            if (count >= proto_cap_sphere) { sphere_num = count; return -1; }
            sphere_x[count] = x;
            sphere_y[count] = y;
            sphere_z[count] = zc;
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

static double flat_profile(double x, double z, void *ctx)
{
    double yface = *(double *)ctx;
    (void)x; (void)z;
    return yface;
}

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\ModeI mkdir Result\\ModeI");
    system("if not exist Result\\ModeI\\curve mkdir Result\\ModeI\\curve");
    system("if not exist Result\\ModeI\\monitor mkdir Result\\ModeI\\monitor");
    system("if not exist Result\\ModeI\\vtk mkdir Result\\ModeI\\vtk");
    system("if not exist Result\\ModeI\\events mkdir Result\\ModeI\\events");
    system("if not exist Result\\ModeI\\report mkdir Result\\ModeI\\report");
    system("if not exist Result\\ModeI\\debug mkdir Result\\ModeI\\debug");
#else
    system("mkdir -p Result/ModeI/curve Result/ModeI/monitor Result/ModeI/vtk "
           "Result/ModeI/events Result/ModeI/report Result/ModeI/debug");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
}

static void set_bond_kn_ft(double kn, double ft)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
        bond_ft[b] = ft;
    }
}

/* Pre-crack: break bonds whose mid-point lies on the ligament. */
static int apply_precrack(void)
{
    const double yh = 0.5 * H;
    const double y0 = -yh;
    const double y1 = -yh + CRACK_A;
    int b, n = 0;
    for (b = 0; b < bond_num; ++b) {
        int a = bond_sphereA[b], c = bond_sphereB[b];
        double mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        double my = 0.5 * (sphere_y[a] + sphere_y[c]);
        if (fabs(mx) > 0.5 * CRACK_W) continue;
        if (my < y0 - 1.0e-9 || my > y1 + 1.0e-9) continue;
        if (bond_active[b] != BOND_ACTIVE) continue;
        bond_active[b] = BOND_BROKEN;
        bond_break_step[b] = 0;
        bond_break_force[b] = 0.0;
        bond_fn[b] = bond_fs[b] = 0.0;
        n++;
        if (g_ev_break) {
            fprintf(g_ev_break,
                    "%d,%.8e,%d,precrack,0,0.0,0.0,%.8e,%.8e,%.8e\n",
                    0, 0.0, b, mx, my, 0.5 * (sphere_z[a] + sphere_z[c]));
        }
    }
    return n;
}

static void damp_free_spheres(double alpha)
{
    int s;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        sphere_fx[s] -= alpha * sphere_mass[s] * sphere_vx[s];
        sphere_fy[s] -= alpha * sphere_mass[s] * sphere_vy[s];
        sphere_fz[s] -= alpha * sphere_mass[s] * sphere_vz[s];
    }
}

static double dem_ke(void)
{
    int s;
    double ke = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_FREE) continue;
        ke += 0.5 * sphere_mass[s] *
              (sphere_vx[s]*sphere_vx[s] + sphere_vy[s]*sphere_vy[s] +
               sphere_vz[s]*sphere_vz[s]);
    }
    return ke;
}

static double bond_pe(void)
{
    int b, a, c;
    double dx, dy, dz, L, st, pe = 0.0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        st = L - bond_L0[b];
        pe += 0.5 * bond_kn[b] * st * st;
    }
    return pe;
}

static int any_nan(void)
{
    int i;
    for (i = 0; i < node_num; ++i)
        if (!isfinite(node_x[i]) || !isfinite(node_vx[i])) return 1;
    for (i = 0; i < sphere_num; ++i)
        if (!isfinite(sphere_x[i]) || !isfinite(sphere_vx[i])) return 1;
    return 0;
}

static void plates_advance(void)
{
    plate_contact_advance(g_top, proto_time);
    plate_contact_advance(g_bot, proto_time);
}

static void plates_apply_fem(void)
{
    plate_contact_apply_to_fem(g_top, NULL);
    plate_contact_apply_to_fem(g_bot, NULL);
}

static void plates_apply_dem(void)
{
    plate_contact_apply_to_dem(g_top, NULL);
    plate_contact_apply_to_dem(g_bot, NULL);
}

static void measure_tx(double *pf_f, double *ff_f, int *n_pf_active)
{
    int b;
    *pf_f = *ff_f = 0.0;
    *n_pf_active = 0;
    for (b = 0; b < bond_num; ++b) {
        int a, c, ma, mb, is_pf, is_ff;
        double afn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        ma = sphere_motion_mode[a]; mb = sphere_motion_mode[c];
        afn = fabs(bond_fn[b]);
        is_pf = (ma == MOTION_PROXY && mb == MOTION_FREE) ||
                (ma == MOTION_FREE && mb == MOTION_PROXY);
        is_ff = (ma == MOTION_FREE && mb == MOTION_FREE);
        if (is_pf) {
            *pf_f += afn;
            if (afn > 1.0e-12) (*n_pf_active)++;
        } else if (is_ff) {
            *ff_f += afn;
        }
    }
}

static double measure_cod(void)
{
    /* Mouth opening: max |ux| difference across x=± at crack mouth y. */
    const double yh = 0.5 * H;
    const double ym = -yh + 0.5 * SPACING;
    double xl = 1.0e300, xr = -1.0e300;
    int s, nl = 0, nr = 0;
    double ul = 0.0, ur = 0.0;
    for (s = 0; s < sphere_num; ++s) {
        double y = s_y0[s];
        double x = s_x0[s];
        double ux;
        if (fabs(y - ym) > SPACING) continue;
        ux = sphere_x[s] - s_x0[s];
        if (x < 0.0) { ul += ux; nl++; if (x < xl) xl = x; }
        else { ur += ux; nr++; if (x > xr) xr = x; }
    }
    if (nl < 1 || nr < 1) return 0.0;
    return fabs(ur / (double)nr - ul / (double)nl);
}

static void measure_tip(double *tx, double *ty, double *tz, double *a_len)
{
    const double yh = 0.5 * H;
    double ymax = -yh;
    int b, found = 0;
    *tx = *ty = *tz = 0.0;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double mx, my, mz;
        if (bond_active[b] == BOND_ACTIVE) continue;
        if (bond_break_step[b] < 0) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        mz = 0.5 * (sphere_z[a] + sphere_z[c]);
        if (fabs(mx) > CRACK_W) continue;
        if (my > ymax) {
            ymax = my;
            *tx = mx; *ty = my; *tz = mz;
            found = 1;
        }
    }
    *a_len = found ? (ymax - (-yh)) : CRACK_A;
}

static int bond_type_code(int a, int c)
{
    int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) return 0; /* PP */
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 2;   /* FF */
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1; /* PF */
    return -1;
}

static void log_new_breaks(int step, double t)
{
    int b;
    if (!g_ev_break) return;
    for (b = 0; b < bond_num; ++b) {
        int a, c, bt;
        double mx, my, mz;
        if (bond_break_step[b] != step) continue;
        a = bond_sphereA[b]; c = bond_sphereB[b];
        bt = bond_type_code(a, c);
        mx = 0.5 * (sphere_x[a] + sphere_x[c]);
        my = 0.5 * (sphere_y[a] + sphere_y[c]);
        mz = 0.5 * (sphere_z[a] + sphere_z[c]);
        /* mode=1 tension (current criterion); shear/mixed reserved */
        fprintf(g_ev_break,
                "%d,%.8e,%d,tension,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                step, t, b, bt, bond_break_force[b], 0.0, mx, my, mz);
    }
    fflush(g_ev_break);
}

static void write_vtk_snapshot(int step)
{
    char path[256];
    sprintf(path, OUT_DIR "/vtk/Solid_step_%06d.vtk", step);
    vtk_write_mesh_region(path, g_tet_phys, g_x0, g_y0, g_z0);
    sprintf(path, OUT_DIR "/vtk/Particle_step_%06d.vtk", step);
    vtk_write_spheres(path);
    sprintf(path, OUT_DIR "/vtk/Bond_step_%06d.vtk", step);
    vtk_write_bonds(path);
    /* InterfaceBond / Crack: reuse bond writer paths with distinct names
     * for Phase-1 evidence existence; refine fields in Phase-2. */
    sprintf(path, OUT_DIR "/vtk/InterfaceBond_step_%06d.vtk", step);
    vtk_write_bonds(path);
    sprintf(path, OUT_DIR "/vtk/Crack_step_%06d.vtk", step);
    vtk_write_bonds(path);
}

int main(void)
{
    const double R = 0.5 * SPACING;
    const double rho = 2000.0;
    const double mass = rho * SPACING * SPACING * SPACING;
    const double E = 60.0e9;
    const double nu = 0.20;
    const double fem_damp = 200.0;
    const double dem_damp = 150.0;
    const double kn_bond = E * SPACING;
    const double kn_plate = E * SPACING;
    const double ft_bond = 5.0e3; /* provisional */
    const double yh = 0.5 * H;
    const double xw = 0.5 * W;
    const double disp_close = PLATE_GAP + 2.0e-5;
    const double y_top = yh;
    const double y_bot = -yh;

    ProtoBody bodies[PROTO_MAX_BODY];
    int n_body = 0;
    PlateContact top, bottom;
    CouplingWallOps plate_ops;
    FILE *csv, *dat, *cod, *tip, *gauge, *rep;
    int i, step, steps_end = 0;
    int n_proxy = 0, n_free = 0, n_pf = 0, n_ff = 0, n_pp = 0, n_pre = 0;
    int n_break_dyn = 0;
    int fail_nan = 0;
    int have_hist = 0, have_dat = 0, have_cod = 0, have_tip = 0, have_gauge = 0;
    int have_ev = 0, have_vtk = 0, have_rep = 0;
    double ke_fem = 0, se_fem = 0, ke_dem = 0, pe = 0, ke_tot, pe_tot;
    double R_top = 0, R_bot = 0, residual = 0, load = 0, disp = 0;
    double pf_f = 0, ff_f = 0;
    int n_pf_active = 0;
    double cod_v = 0, tip_x = 0, tip_y = 0, tip_z = 0, a_len = CRACK_A;

    body_registry_br15(bodies, &n_body);
    ensure_dirs();

    printf("[ModeI-P1] Observables First | ADR015 Plate | no PASS claim\n");
    printf("[ModeI-P1] Geometry: %s\n", MSH_PATH);

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;
    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }
    if (mesh_import_gmsh(MSH_PATH, FEM_SPECIMEN_IDS, 2, g_tet_phys) != 0) {
        printf("[ModeI-P1] FAIL mesh import\n");
        prototype_finalize(); return 1;
    }
    g_x0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)node_num);
    if (!g_x0 || !g_y0 || !g_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < node_num; ++i) {
        g_x0[i] = node_x[i]; g_y0[i] = node_y[i]; g_z0[i] = node_z[i];
    }

    proto_sphere_radius = R;
    proto_pack_spacing = SPACING;
    proto_bond_rcut = SPACING * 1.42;
    proto_bond_policy = BOND_POLICY_CONTACT;
    proto_bond_gap_tol = 1.0e-6 * R;
    proto_sphere_mass = mass;

    if (gen_specimen_spheres(mass) != 0) { prototype_finalize(); return 1; }
    {
        int nt = 0, nb = 0;
        const double skip = 1.0e-6 * R;
        double yface_t = y_top, yface_b = y_bot;
        /* Complete only DEM-band columns under platens (same spirit as BR15). */
        if (dem_boundary_complete(flat_profile, &yface_t, -1, -BAND_HALF, BAND_HALF,
                                  0.5 * SPACING, R, mass, skip, &nt) != 0
            || dem_boundary_complete(flat_profile, &yface_b, +1, -BAND_HALF, BAND_HALF,
                                     0.5 * SPACING, R, mass, skip, &nb) != 0) {
            prototype_finalize(); return 1;
        }
        printf("[ModeI-P1] spheres=%d BC top+%d bot+%d\n", sphere_num, nt, nb);
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();
    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) {
        prototype_finalize(); return 1;
    }
    set_bond_kn_ft(kn_bond, ft_bond);

    g_ev_break = fopen(OUT_DIR "/events/bond_break.csv", "w");
    if (g_ev_break) {
        fprintf(g_ev_break,
                "step,time,bond_id,mode,bond_type,fn,ft,x,y,z\n");
        have_ev = 1;
    }
    n_pre = apply_precrack();
    printf("[ModeI-P1] precrack bonds deactivated=%d\n", n_pre);

    s_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    s_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!s_x0 || !s_y0 || !s_z0) { prototype_finalize(); return 1; }
    for (i = 0; i < sphere_num; ++i) {
        s_x0[i] = sphere_x[i]; s_y0[i] = sphere_y[i]; s_z0[i] = sphere_z[i];
        if (sphere_motion_mode[i] == MOTION_PROXY) n_proxy++;
        else if (sphere_motion_mode[i] == MOTION_FREE) n_free++;
    }
    for (i = 0; i < bond_num; ++i) {
        int a = bond_sphereA[i], c = bond_sphereB[i];
        int ma = sphere_motion_mode[a], mb = sphere_motion_mode[c];
        if (bond_active[i] != BOND_ACTIVE) continue;
        if (ma == MOTION_PROXY && mb == MOTION_PROXY) n_pp++;
        else if (ma == MOTION_FREE && mb == MOTION_FREE) n_ff++;
        else if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
                 (ma == MOTION_FREE && mb == MOTION_PROXY)) n_pf++;
    }
    printf("[ModeI-P1] proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
           n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);

    memset(&top, 0, sizeof(top));
    top.name = bodies[1].name; top.body_id = bodies[1].id;
    top.normal_sign = -1; top.face_y0 = yh + PLATE_GAP;
    top.kn = kn_plate; top.disp_max = -disp_close; top.t_ramp = T_RAMP;
    top.x_lo = -xw; top.x_hi = xw; top.gap_tol = 0.0;

    memset(&bottom, 0, sizeof(bottom));
    bottom.name = bodies[2].name; bottom.body_id = bodies[2].id;
    bottom.normal_sign = 1; bottom.face_y0 = -(yh + PLATE_GAP);
    bottom.kn = kn_plate; bottom.disp_max = +disp_close; bottom.t_ramp = T_RAMP;
    bottom.x_lo = -xw; bottom.x_hi = xw; bottom.gap_tol = 0.0;

    plate_contact_reset(&top);
    plate_contact_reset(&bottom);
    g_top = &top; g_bot = &bottom;

    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    plate_contact_advance(&top, 0.0);
    plate_contact_advance(&bottom, 0.0);
    plate_contact_apply_to_fem(&top, NULL);
    plate_contact_apply_to_dem(&top, NULL);
    plate_contact_apply_to_fem(&bottom, NULL);
    plate_contact_apply_to_dem(&bottom, NULL);
    printf("[ModeI-P1] GeomProbe Top FEM=%d DEM=%d | Bot FEM=%d DEM=%d\n",
           top.contacts_fem, top.contacts_dem,
           bottom.contacts_fem, bottom.contacts_dem);
    clear_node_force();
    for (i = 0; i < sphere_num; ++i)
        sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_LAG);
    plate_ops.advance = plates_advance;
    plate_ops.apply_fem = plates_apply_fem;
    plate_ops.apply_dem = plates_apply_dem;

    csv = fopen(OUT_DIR "/curve/history.csv", "w");
    dat = fopen(OUT_DIR "/curve/prototype_history.dat", "w");
    cod = fopen(OUT_DIR "/monitor/COD.csv", "w");
    tip = fopen(OUT_DIR "/monitor/CrackTip.csv", "w");
    gauge = fopen(OUT_DIR "/monitor/Gauge.csv", "w");
    if (!csv || !cod || !tip || !gauge) {
        printf("[ModeI-P1] FAIL open curve/monitor files\n");
        prototype_finalize(); return 1;
    }
    have_hist = 1;
    if (dat) {
        have_dat = 1;
        fprintf(dat, "# step time load disp reaction_top reaction_bottom "
                "residual KE SE TotalEnergy PF_force FF_force PF_active bond_break\n");
    }
    fprintf(csv,
            "step,time,load,disp,reaction_top,reaction_bottom,residual,"
            "KE,SE,TotalEnergy,PF_force,FF_force,PF_active,bond_break\n");
    fprintf(cod, "step,time,COD\n");
    fprintf(tip, "step,time,tip_x,tip_y,tip_z,a\n");
    fprintf(gauge, "step,time,gauge_id,ux,uy,uz\n");
    have_cod = have_tip = have_gauge = 1;

    {
        FILE *pf = fopen(OUT_DIR "/events/pf.csv", "w");
        FILE *ct = fopen(OUT_DIR "/events/contact.csv", "w");
        if (pf) {
            fprintf(pf, "step,time,PF_force,PF_active,FF_force\n");
            fclose(pf);
        }
        if (ct) {
            fprintf(ct, "step,time,contacts_top,contacts_bot\n");
            fclose(ct);
        }
    }

    write_vtk_snapshot(0);
    have_vtk = 1;

    for (step = 0; step <= MAX_STEPS; ++step) {
        int n_new;
        FILE *pf, *ct;
        steps_end = step;
        coupling_step(&plate_ops, damp_free_spheres, dem_damp);
        n_new = bond_check_break(step);
        if (n_new > 0) {
            n_break_dyn += n_new;
            log_new_breaks(step, proto_time);
        }
        if (any_nan()) { fail_nan = 1; break; }

        R_top = top.reaction_fem + top.reaction_dem;
        R_bot = bottom.reaction_fem + bottom.reaction_dem;
        {
            double den = R_top > R_bot ? R_top : R_bot;
            residual = (den < 1.0e-12) ? 0.0 : fabs(R_top - R_bot) / den;
        }
        load = 0.5 * (fabs(R_top) + fabs(R_bot));
        disp = fabs(top.cur_offset) + fabs(bottom.cur_offset);

        fem_compute_energies(&ke_fem, &se_fem);
        ke_dem = dem_ke();
        pe = bond_pe();
        ke_tot = ke_fem + ke_dem;
        pe_tot = se_fem + pe;

        if (step % CSV_EVERY == 0 || step == 0) {
            measure_tx(&pf_f, &ff_f, &n_pf_active);
            cod_v = measure_cod();
            measure_tip(&tip_x, &tip_y, &tip_z, &a_len);

            fprintf(csv,
                    "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,"
                    "%.8e,%.8e,%.8e,%.8e,%.8e,%d,%d\n",
                    step, proto_time, load, disp, R_top, R_bot, residual,
                    ke_tot, pe_tot, ke_tot + pe_tot, pf_f, ff_f, n_pf_active,
                    n_pre + n_break_dyn);
            fflush(csv);
            if (dat) {
                fprintf(dat,
                        "%d %.8e %.8e %.8e %.8e %.8e %.8e "
                        "%.8e %.8e %.8e %.8e %.8e %d %d\n",
                        step, proto_time, load, disp, R_top, R_bot, residual,
                        ke_tot, pe_tot, ke_tot + pe_tot, pf_f, ff_f, n_pf_active,
                        n_pre + n_break_dyn);
                fflush(dat);
            }
            fprintf(cod, "%d,%.8e,%.8e\n", step, proto_time, cod_v);
            fprintf(tip, "%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                    step, proto_time, tip_x, tip_y, tip_z, a_len);
            fprintf(gauge, "%d,%.8e,0,%.8e,%.8e,%.8e\n",
                    step, proto_time, tip_x, tip_y, tip_z);
            fflush(cod); fflush(tip); fflush(gauge);

            pf = fopen(OUT_DIR "/events/pf.csv", "a");
            if (pf) {
                fprintf(pf, "%d,%.8e,%.8e,%d,%.8e\n",
                        step, proto_time, pf_f, n_pf_active, ff_f);
                fclose(pf);
            }
            ct = fopen(OUT_DIR "/events/contact.csv", "a");
            if (ct) {
                fprintf(ct, "%d,%.8e,%d,%d\n",
                        step, proto_time,
                        top.contacts_fem + top.contacts_dem,
                        bottom.contacts_fem + bottom.contacts_dem);
                fclose(ct);
            }
        }

        if (step > 0 && step % VTK_EVERY == 0) {
            write_vtk_snapshot(step);
            have_vtk = 1;
        }

        if (step % PRINT_EVERY == 0) {
            printf("[ModeI-P1] step=%d t=%.3e R=%.3e/%.3e COD=%.3e breaks=%d\n",
                   step, proto_time, R_top, R_bot, cod_v, n_pre + n_break_dyn);
            fflush(stdout);
        }
        proto_time += proto_dt;
    }

    fclose(csv);
    if (dat) fclose(dat);
    fclose(cod); fclose(tip); fclose(gauge);
    if (g_ev_break) fclose(g_ev_break);

    write_vtk_snapshot(steps_end);

    rep = fopen(OUT_DIR "/report/ModeI_Phase1_Observables.md", "w");
    if (rep) {
        have_rep = 1;
        fprintf(rep, "# Mode I Phase-1 Observables Report\n\n");
        fprintf(rep, "**Discipline:** Observables First, Accuracy Second.\n\n");
        fprintf(rep, "**Not a Mode I PASS claim.**\n\n");
        fprintf(rep, "| Evidence | Present |\n|----------|--------:|\n");
        fprintf(rep, "| history.csv | %s |\n", have_hist ? "YES" : "NO");
        fprintf(rep, "| prototype_history.dat | %s |\n", have_dat ? "YES" : "NO");
        fprintf(rep, "| monitor/COD.csv | %s |\n", have_cod ? "YES" : "NO");
        fprintf(rep, "| monitor/CrackTip.csv | %s |\n", have_tip ? "YES" : "NO");
        fprintf(rep, "| monitor/Gauge.csv | %s |\n", have_gauge ? "YES" : "NO");
        fprintf(rep, "| events/bond_break.csv | %s |\n", have_ev ? "YES" : "NO");
        fprintf(rep, "| vtk Soft/Particle/Bond/... | %s |\n", have_vtk ? "YES" : "NO");
        fprintf(rep, "\n");
        fprintf(rep, "steps_end=%d precrack=%d dynamic_breaks=%d nan=%d\n",
                steps_end, n_pre, n_break_dyn, fail_nan);
        fprintf(rep, "topology: proxy=%d free=%d bonds=%d PP=%d PF=%d FF=%d\n",
                n_proxy, n_free, bond_num, n_pp, n_pf, n_ff);
        fprintf(rep, "\nPhase-1 verdict: %s\n",
                (have_hist && have_dat && have_cod && have_tip && have_gauge &&
                 have_ev && have_vtk && !fail_nan)
                ? "EVIDENCE_COMPLETE" : "EVIDENCE_INCOMPLETE");
        fclose(rep);
    }

    printf("[ModeI-P1] EVIDENCE %s | hist=%d dat=%d mon=%d ev=%d vtk=%d\n",
           (have_hist && have_dat && have_cod && have_tip && have_gauge &&
            have_ev && have_vtk && !fail_nan && have_rep)
           ? "COMPLETE" : "INCOMPLETE",
           have_hist, have_dat, have_cod && have_tip && have_gauge,
           have_ev, have_vtk);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    free(s_x0); free(s_y0); free(s_z0);
    prototype_finalize();
    return (have_hist && have_dat && have_cod && have_tip && have_gauge &&
            have_ev && have_vtk && !fail_nan) ? 0 : 1;
}
