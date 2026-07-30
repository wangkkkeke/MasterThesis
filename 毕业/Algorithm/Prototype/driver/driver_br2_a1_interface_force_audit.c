/*
 * BR2-A.1 — Interface Force Audit (OBSERVE ONLY)
 *
 * BR1.3 + coupling_step SYNC. No solver/param changes.
 * See BR2_A1_InterfaceForceAudit.md
 * Result/BR2_A1/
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
#include "fem_setup.h"
#include "mesh_import.h"
#include "contact_wall.h"
#include "dem_boundary_completion.h"
#include "coupling_step.h"

#define RD          0.050
#define SPACING     0.005
#define BAND_HALF   0.0125
#define SPH_BUFFER  (2.0 * SPACING)
#define SPH_X_HALF  (BAND_HALF + SPH_BUFFER)
#define THETA_C_DEG 25.0

#define DT           1.0e-8
#define MAX_STEPS    600000
#define T_RAMP       4.0e-3
#define LOG_EVERY    10000
#define PRINT_EVERY  50000
#define N_PF_MIN     4
#define ETA_SMALL    0.05
#define PF_BAL_PASS  1.0e-8
#define PF_BAL_FAIL  1.0e-6

static const int FEM_PHYSICAL_IDS[2] = {1, 3};

static double *g_x0, *g_y0, *g_z0;
static int *g_tet_phys;
static WallContact *g_top;
static WallContact *g_bot;
static double g_R;

typedef struct {
    int n_pf, n_ff, n_pp;
    double gap_min, gap_mean, gap_max;
    int gap_lt_tol, gap_lt_11r;
    double Fp_x, Fp_y, Fp_z;
    double Ff_x, Ff_y, Ff_z;
    double F_proxy_mag, F_free_mag;
    double pf_balance_error;
    double F_map;
    double wall;
    double eta;
} PfAudit;

static void ensure_dirs(void)
{
#ifdef _WIN32
    system("if not exist Result mkdir Result");
    system("if not exist Result\\BR2_A1 mkdir Result\\BR2_A1");
    system("if not exist Result\\BR2_A1\\curve mkdir Result\\BR2_A1\\curve");
    system("if not exist Result\\BR2_A1\\topology mkdir Result\\BR2_A1\\topology");
    system("if not exist Result\\BR2_A1\\geometry mkdir Result\\BR2_A1\\geometry");
    system("if not exist Result\\BR2_A1\\log mkdir Result\\BR2_A1\\log");
#else
    system("mkdir -p Result/BR2_A1/curve Result/BR2_A1/topology "
           "Result/BR2_A1/geometry Result/BR2_A1/log");
#endif
}

static void clear_node_force(void)
{
    int i;
    for (i = 0; i < node_num; ++i) {
        node_fx[i] = node_fy[i] = node_fz[i] = 0.0;
    }
}

static int uf_find(int *parent, int i)
{
    while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; }
    return i;
}

static void uf_union(int *parent, int *size, int a, int b)
{
    int ra = uf_find(parent, a), rb = uf_find(parent, b);
    if (ra == rb) return;
    if (size[ra] < size[rb]) { int t = ra; ra = rb; rb = t; }
    parent[rb] = ra;
    size[ra] += size[rb];
}

static int gen_strip_spheres(double Rd, double R, double sp, double mass)
{
    int N = (int)(Rd / sp);
    int Nx = (int)(SPH_X_HALF / sp) + 1;
    int dimx = 2 * Nx + 1, dimy = 2 * N + 1;
    int total = dimx * dimy;
    double margin2 = (Rd - R) * (Rd - R);
    int *included, *parent, *csize;
    int ix, iy, idx, count = 0;
    int best_root = -1, best_size = 0;

    included = (int *)calloc((size_t)total, sizeof(int));
    parent = (int *)malloc(sizeof(int) * (size_t)total);
    csize = (int *)malloc(sizeof(int) * (size_t)total);
    if (!included || !parent || !csize) {
        free(included); free(parent); free(csize);
        return -1;
    }

    for (ix = 0; ix < dimx; ++ix) {
        double x = (double)(ix - Nx) * sp;
        for (iy = 0; iy < dimy; ++iy) {
            double y = (double)(iy - N) * sp;
            idx = ix * dimy + iy;
            included[idx] = (fabs(x) <= SPH_X_HALF + 1.0e-9 && x * x + y * y <= margin2) ? 1 : 0;
            parent[idx] = idx;
            csize[idx] = 1;
        }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx]) continue;
            if (ix + 1 < dimx) {
                int idx2 = (ix + 1) * dimy + iy;
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
            if (iy + 1 < dimy) {
                int idx2 = ix * dimy + (iy + 1);
                if (included[idx2]) uf_union(parent, csize, idx, idx2);
            }
        }
    }
    for (idx = 0; idx < total; ++idx) {
        int r;
        if (!included[idx]) continue;
        r = uf_find(parent, idx);
        if (csize[r] > best_size) { best_size = csize[r]; best_root = r; }
    }
    for (ix = 0; ix < dimx; ++ix) {
        for (iy = 0; iy < dimy; ++iy) {
            idx = ix * dimy + iy;
            if (!included[idx] || uf_find(parent, idx) != best_root) continue;
            if (count >= proto_cap_sphere) {
                sphere_num = count;
                free(included); free(parent); free(csize);
                return -1;
            }
            sphere_x[count] = (double)(ix - Nx) * sp;
            sphere_y[count] = (double)(iy - N) * sp;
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
    free(included); free(parent); free(csize);
    return 0;
}

static void set_bond_kn_all(double kn)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_kn[b] = kn;
        bond_ks[b] = 0.0;
    }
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

static double disc_profile(double x, double z, void *ctx)
{
    double sign = *(double *)ctx;
    double val = RD * RD - x * x;
    (void)z;
    if (val < 0.0) val = 0.0;
    return sign * sqrt(val);
}

static int bond_type(int ma, int mb)
{
    if (ma == MOTION_PROXY && mb == MOTION_PROXY) return 0; /* PP */
    if (ma == MOTION_FREE && mb == MOTION_FREE) return 2;   /* FF */
    if ((ma == MOTION_PROXY && mb == MOTION_FREE) ||
        (ma == MOTION_FREE && mb == MOTION_PROXY)) return 1; /* PF */
    return -1;
}

static void bond_force_on_a(int b, double *fx, double *fy, double *fz)
{
    int a, c;
    double dx, dy, dz, L, stretch, nx, ny, nz, fn;
    const double eps = 1.0e-30;

    *fx = *fy = *fz = 0.0;
    if (bond_active[b] != BOND_ACTIVE) return;

    a = bond_sphereA[b];
    c = bond_sphereB[b];
    dx = sphere_x[a] - sphere_x[c];
    dy = sphere_y[a] - sphere_y[c];
    dz = sphere_z[a] - sphere_z[c];
    L = sqrt(dx * dx + dy * dy + dz * dz);
    if (L < eps) return;

    nx = dx / L; ny = dy / L; nz = dz / L;
    stretch = L - bond_L0[b];
    fn = bond_kn[b] * stretch;
    *fx = -fn * nx;
    *fy = -fn * ny;
    *fz = -fn * nz;
}

static void audit_pf_bonds(PfAudit *out)
{
    int b, a, c, ma, mb, typ;
    double fx, fy, fz;
    double sum_gap = 0.0;
    int ngap = 0;
    double gap_tol = proto_bond_gap_tol;
    double r11 = 1.1 * g_R;

    memset(out, 0, sizeof(*out));
    out->gap_min = 1.0e300;

    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        typ = bond_type(ma, mb);

        if (typ == 0) out->n_pp++;
        else if (typ == 2) out->n_ff++;
        else if (typ == 1) {
            double dx, dy, dz, L, gap_surf, cx, cy, cz, fmag;
            int pid, fid;

            out->n_pf++;
            bond_force_on_a(b, &fx, &fy, &fz);

            if (ma == MOTION_PROXY) {
                pid = a; fid = c;
                out->Fp_x += fx; out->Fp_y += fy; out->Fp_z += fz;
                out->Ff_x -= fx; out->Ff_y -= fy; out->Ff_z -= fz;
            } else {
                pid = c; fid = a;
                out->Ff_x += fx; out->Ff_y += fy; out->Ff_z += fz;
                out->Fp_x -= fx; out->Fp_y -= fy; out->Fp_z -= fz;
            }

            dx = sphere_x[a] - sphere_x[c];
            dy = sphere_y[a] - sphere_y[c];
            dz = sphere_z[a] - sphere_z[c];
            L = sqrt(dx * dx + dy * dy + dz * dz);
            gap_surf = L - sphere_radius[a] - sphere_radius[c];
            if (gap_surf < out->gap_min) out->gap_min = gap_surf;
            if (gap_surf > out->gap_max) out->gap_max = gap_surf;
            sum_gap += gap_surf;
            ngap++;
            if (gap_surf < gap_tol) out->gap_lt_tol++;
            if (gap_surf < r11) out->gap_lt_11r++;

            (void)pid; (void)fid;
            cx = 0.5 * (sphere_x[a] + sphere_x[c]);
            cy = 0.5 * (sphere_y[a] + sphere_y[c]);
            cz = 0.5 * (sphere_z[a] + sphere_z[c]);
            fmag = sqrt(fx * fx + fy * fy + fz * fz);
            (void)cx; (void)cy; (void)cz; (void)fmag;
        }
    }

    if (ngap > 0) out->gap_mean = sum_gap / (double)ngap;
    else { out->gap_min = 0.0; out->gap_max = 0.0; out->gap_mean = 0.0; }

    out->F_proxy_mag = sqrt(out->Fp_x * out->Fp_x + out->Fp_y * out->Fp_y + out->Fp_z * out->Fp_z);
    out->F_free_mag = sqrt(out->Ff_x * out->Ff_x + out->Ff_y * out->Ff_y + out->Ff_z * out->Ff_z);

    {
        double rx = out->Fp_x + out->Ff_x;
        double ry = out->Fp_y + out->Ff_y;
        double rz = out->Fp_z + out->Ff_z;
        double rsum = sqrt(rx * rx + ry * ry + rz * rz);
        out->pf_balance_error = rsum / (out->F_proxy_mag + 1.0e-30);
    }
}

static void write_pf_spatial(int step, const char *path)
{
    int b, a, c, ma, mb;
    double fx, fy, fz, fmag, gap_surf, cx, cy, cz;
    int pid, fid;
    FILE *fp = fopen(path, "w");
    if (!fp) return;

    fprintf(fp, "bond_id,proxy_id,free_id,cx,cy,cz,force_mag,gap\n");
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        ma = sphere_motion_mode[a];
        mb = sphere_motion_mode[c];
        if (bond_type(ma, mb) != 1) continue;

        if (ma == MOTION_PROXY) { pid = a; fid = c; }
        else { pid = c; fid = a; }

        bond_force_on_a(b, &fx, &fy, &fz);
        if (ma == MOTION_FREE) { fx = -fx; fy = -fy; fz = -fz; }

        fmag = sqrt(fx * fx + fy * fy + fz * fz);
        cx = 0.5 * (sphere_x[a] + sphere_x[c]);
        cy = 0.5 * (sphere_y[a] + sphere_y[c]);
        cz = 0.5 * (sphere_z[a] + sphere_z[c]);
        gap_surf = sqrt((sphere_x[a]-sphere_x[c])*(sphere_x[a]-sphere_x[c]) +
                        (sphere_y[a]-sphere_y[c])*(sphere_y[a]-sphere_y[c]) +
                        (sphere_z[a]-sphere_z[c])*(sphere_z[a]-sphere_z[c]))
                   - sphere_radius[a] - sphere_radius[c];

        fprintf(fp, "%d,%d,%d,%.8e,%.8e,%.8e,%.8e,%.8e\n",
                b, pid, fid, cx, cy, cz, fmag, gap_surf);
    }
    fclose(fp);
    (void)step;
}

static double sum_mapped_force_mag(void)
{
    int s, t, n1i, n2i, n3i, n4i;
    double n1, n2, n3, n4, fx, fy, fz, mag;
    double total = 0.0;

    for (s = 0; s < sphere_num; ++s) {
        if (sphere_motion_mode[s] != MOTION_PROXY) continue;
        t = sphere_hostTet[s];
        if (t < 0 || t >= tet_num) continue;
        n1i = tet_node1[t]; n2i = tet_node2[t];
        n3i = tet_node3[t]; n4i = tet_node4[t];
        n1 = sphere_N1[s]; n2 = sphere_N2[s];
        n3 = sphere_N3[s]; n4 = sphere_N4[s];
        fx = sphere_fx[s]; fy = sphere_fy[s]; fz = sphere_fz[s];
        mag = sqrt((n1*fx)*(n1*fx) + (n1*fy)*(n1*fy) + (n1*fz)*(n1*fz));
        mag += sqrt((n2*fx)*(n2*fx) + (n2*fy)*(n2*fy) + (n2*fz)*(n2*fz));
        mag += sqrt((n3*fx)*(n3*fx) + (n3*fy)*(n3*fy) + (n3*fz)*(n3*fz));
        mag += sqrt((n4*fx)*(n4*fx) + (n4*fy)*(n4*fy) + (n4*fz)*(n4*fz));
        total += mag;
    }
    return total;
}

static void classify_case(const PfAudit *pf, const char **case_out, const char **q1, const char **q2)
{
    if (pf->n_pf < N_PF_MIN) {
        *case_out = "A";
        *q1 = "NO";
        *q2 = "N/A";
        return;
    }
    *q1 = "YES";
    if (pf->pf_balance_error >= PF_BAL_FAIL) {
        *case_out = "C";
        *q2 = "FAIL";
        return;
    }
    *q2 = (pf->pf_balance_error < PF_BAL_PASS) ? "PASS" : "WARN";
    if (pf->eta < ETA_SMALL) *case_out = "B";
    else *case_out = "D";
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
    const double kn_wall = E * SPACING;
    const double sign_pos = 1.0, sign_neg = -1.0;
    const double x_half = RD * sin(THETA_C_DEG * 3.14159265358979323846 / 180.0);

    WallContact top, bottom;
    CouplingWallOps wall_ops;
    int i, step, fail_loadpath = 0;
    int spatial_snaps = 0;
    PfAudit last_plat = {0};
    int n_plat = 0;
    FILE *csv_if, *csv_topo, *csv_gap, *rep;
    const char *case_id = "?";
    const char *q1 = "?", *q2 = "?";

    printf("[BR2-A.1] Interface Force Audit (OBSERVE ONLY, SYNC)\n");
    ensure_dirs();
    g_R = R;

    if (prototype_initialize(16384, 32768, 32768, 262144) != 0) return 1;

    g_tet_phys = (int *)malloc(sizeof(int) * 32768);
    if (!g_tet_phys) { prototype_finalize(); return 1; }

    if (mesh_import_gmsh("gmsh/brazilian/disk_br1.msh", FEM_PHYSICAL_IDS, 2, g_tet_phys) != 0) {
        prototype_finalize();
        return 1;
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

    if (gen_strip_spheres(RD, R, SPACING, mass) != 0) { prototype_finalize(); return 1; }
    {
        int n_added_top = 0, n_added_bot = 0;
        const double skip_gap_tol = 1.0e-6 * R;
        if (dem_boundary_complete(disc_profile, (void *)&sign_pos, -1, -x_half, x_half,
                                   0.5 * SPACING, R, mass, skip_gap_tol, &n_added_top) != 0
            || dem_boundary_complete(disc_profile, (void *)&sign_neg, +1, -x_half, x_half,
                                      0.5 * SPACING, R, mass, skip_gap_tol, &n_added_bot) != 0) {
            prototype_finalize();
            return 1;
        }
    }
    if (sphere_find_host_tet() != 0) { prototype_finalize(); return 1; }
    sphere_classify();

    bond_num = 0;
    if (bond_search_neighbor() != 0 || bond_create() != 0) { prototype_finalize(); return 1; }
    set_bond_kn_all(kn_bond);

    memset(&top, 0, sizeof(top));
    top.id = "Top";
    top.normal_sign = -1;
    top.profile = disc_profile;
    top.profile_ctx = (void *)&sign_pos;
    top.kn = kn_wall;
    top.disp_max = -1.0e-5;
    top.t_ramp = T_RAMP;
    top.x_lo = -x_half; top.x_hi = x_half;

    memset(&bottom, 0, sizeof(bottom));
    bottom.id = "Bottom";
    bottom.normal_sign = 1;
    bottom.profile = disc_profile;
    bottom.profile_ctx = (void *)&sign_neg;
    bottom.kn = kn_wall;
    bottom.disp_max = 0.0;
    bottom.t_ramp = T_RAMP;
    bottom.x_lo = -x_half; bottom.x_hi = x_half;

    wall_contact_reset(&top);
    wall_contact_reset(&bottom);
    top.gap_tol = bottom.gap_tol = 2.0 * SPACING;
    wall_contact_advance(&top, 0.0);
    wall_contact_advance(&bottom, 0.0);
    wall_contact_apply_to_fem(&top);
    wall_contact_apply_to_dem(&top);
    wall_contact_apply_to_fem(&bottom);
    wall_contact_apply_to_dem(&bottom);
    if (top.contacts_fem < 1 || top.contacts_dem < 1 ||
        bottom.contacts_fem < 1 || bottom.contacts_dem < 1) {
        fail_loadpath = 1;
    }
    clear_node_force();
    for (i = 0; i < sphere_num; ++i) sphere_fx[i] = sphere_fy[i] = sphere_fz[i] = 0.0;
    top.gap_tol = bottom.gap_tol = 0.0;

    fem_set_material(E, nu, rho);
    fem_set_damping(fem_damp);
    if (fem_setup_from_current_mesh() != 0) { prototype_finalize(); return 1; }

    proto_dt = DT;
    proto_time = 0.0;
    coupling_set_time_mode(COUPLING_TIME_SYNC);
    g_top = &top;
    g_bot = &bottom;
    wall_ops.advance = NULL;
    wall_ops.apply_fem = NULL;
    wall_ops.apply_dem = NULL;

    csv_if = fopen("Result/BR2_A1/curve/interface_force.csv", "w");
    csv_topo = fopen("Result/BR2_A1/topology/pf_bond_stat.csv", "w");
    csv_gap = fopen("Result/BR2_A1/geometry/pf_gap.csv", "w");
    if (!csv_if || !csv_topo || !csv_gap) { prototype_finalize(); return 1; }

    fprintf(csv_if, "step,time,wall,F_proxy_bond,F_free_bond,F_map,"
                     "PF_force_balance_error,PF_force_transfer_ratio,N_PF\n");
    fprintf(csv_topo, "step,N_PF,N_FF,N_PP\n");
    fprintf(csv_gap, "step,PF_gap_min,PF_gap_mean,PF_gap_max,gap_lt_tol,gap_lt_11R\n");

    /* t=0 static topology */
    {
        PfAudit pf0;
        audit_pf_bonds(&pf0);
        fprintf(csv_topo, "0,%d,%d,%d\n", pf0.n_pf, pf0.n_ff, pf0.n_pp);
        printf("[BR2-A.1] t=0 N_PF=%d N_FF=%d N_PP=%d\n", pf0.n_pf, pf0.n_ff, pf0.n_pp);
        write_pf_spatial(0, "Result/BR2_A1/geometry/pf_spatial_step00000.csv");
    }

    for (step = 0; step <= (fail_loadpath ? -1 : MAX_STEPS); ++step) {
        PfAudit pf;
        double wall;

        wall_contact_advance(g_top, proto_time);
        wall_contact_advance(g_bot, proto_time);

        sphere_clear_force();
        proxy_update();
        bond_compute_force();
        audit_pf_bonds(&pf);

        damp_free_spheres(dem_damp);
        wall_contact_apply_to_dem(g_top);
        wall_contact_apply_to_dem(g_bot);

        clear_node_force();
        force_mapping_proxy_to_tet();
        pf.F_map = sum_mapped_force_mag();

        wall_contact_apply_to_fem(g_top);
        wall_contact_apply_to_fem(g_bot);
        fem_step();
        dem_step();

        wall = g_top->reaction_fem + g_top->reaction_dem +
               g_bot->reaction_fem + g_bot->reaction_dem;
        pf.wall = wall;
        pf.eta = pf.F_free_mag / (wall + 1.0e-30);

        if (proto_time >= T_RAMP) {
            last_plat = pf;
            n_plat++;
        }

        if (step % LOG_EVERY == 0 || step == MAX_STEPS) {
            fprintf(csv_if, "%d,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%.8e,%d\n",
                    step, proto_time, pf.wall, pf.F_proxy_mag, pf.F_free_mag,
                    pf.F_map, pf.pf_balance_error, pf.eta, pf.n_pf);
            fprintf(csv_topo, "%d,%d,%d,%d\n", step, pf.n_pf, pf.n_ff, pf.n_pp);
            fprintf(csv_gap, "%d,%.8e,%.8e,%.8e,%d,%d\n",
                    step, pf.gap_min, pf.gap_mean, pf.gap_max,
                    pf.gap_lt_tol, pf.gap_lt_11r);
        }

        if (proto_time >= T_RAMP && spatial_snaps < 3 &&
            (spatial_snaps == 0 || step % (LOG_EVERY * 2) == 0)) {
            char path[128];
            sprintf(path, "Result/BR2_A1/geometry/pf_spatial_step%05d.csv", step);
            write_pf_spatial(step, path);
            spatial_snaps++;
        }

        if (step % PRINT_EVERY == 0) {
            printf("[BR2-A.1] step=%d N_PF=%d bal=%.3e eta=%.4f wall=%.3e\n",
                   step, pf.n_pf, pf.pf_balance_error, pf.eta, pf.wall);
        }

        proto_time += proto_dt;
    }

    fclose(csv_if);
    fclose(csv_topo);
    fclose(csv_gap);

    classify_case(&last_plat, &case_id, &q1, &q2);

    rep = fopen("Result/BR2_A1/log/report.txt", "w");
    if (rep) {
        fprintf(rep, "BR2-A.1 Interface Force Audit (OBSERVE ONLY)\n\n");
        fprintf(rep, "Config: BR1.3 SYNC, no solver changes\n");
        fprintf(rep, "N_PF_MIN=%d  ETA_SMALL=%.2f  PF_BAL_PASS=%.1e\n\n",
                N_PF_MIN, ETA_SMALL, PF_BAL_PASS);

        fprintf(rep, "Q1 PF network exists?     %s  (N_PF=%d at platform)\n",
                q1, last_plat.n_pf);
        fprintf(rep, "Q2 PF mechanics balance? %s  (error=%.6e)\n",
                q2, last_plat.pf_balance_error);
        fprintf(rep, "Q3 PF macro transfer?    eta=%.6f  (|F_free_PF|/|F_wall|)\n",
                last_plat.eta);
        fprintf(rep, "Q4 Failure class:        Case %s\n\n", case_id);

        fprintf(rep, "Platform-end snapshot:\n");
        fprintf(rep, "  N_PF=%d N_FF=%d N_PP=%d\n",
                last_plat.n_pf, last_plat.n_ff, last_plat.n_pp);
        fprintf(rep, "  F_proxy=%.6e F_free=%.6e F_map=%.6e wall=%.6e\n",
                last_plat.F_proxy_mag, last_plat.F_free_mag,
                last_plat.F_map, last_plat.wall);
        fprintf(rep, "  gap min/mean/max = %.4e / %.4e / %.4e\n",
                last_plat.gap_min, last_plat.gap_mean, last_plat.gap_max);
        fprintf(rep, "  gap_lt_tol=%d gap_lt_11R=%d\n",
                last_plat.gap_lt_tol, last_plat.gap_lt_11r);
        fprintf(rep, "  platform steps logged: %d\n\n", n_plat);

        fprintf(rep, "Case guide:\n");
        fprintf(rep, "  A = N_PF too small (topology)\n");
        fprintf(rep, "  B = topology OK, balance OK, eta small (layout/stiffness)\n");
        fprintf(rep, "  C = PF balance FAIL (bond force path)\n");
        fprintf(rep, "  D = topology+transfer OK -> eligible for BR2-B\n\n");

        if (fail_loadpath)
            fprintf(rep, "NOTE: Load path pre-check failed at t=0.\n");

        fprintf(rep, "Spatial: Result/BR2_A1/geometry/pf_spatial_step*.csv\n");
        fclose(rep);
    }

    printf("[BR2-A.1] Case %s | Q1=%s Q2=%s eta=%.4f N_PF=%d -> Result/BR2_A1/\n",
           case_id, q1, q2, last_plat.eta, last_plat.n_pf);

    free(g_tet_phys); free(g_x0); free(g_y0); free(g_z0);
    prototype_finalize();
    return 0;
}
