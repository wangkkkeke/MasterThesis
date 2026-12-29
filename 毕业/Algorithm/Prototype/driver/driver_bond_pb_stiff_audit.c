/*
 * PARALLEL_MIN v0.1 macroscopic stiffness audit (no Bond Law code change).
 * Cases: sp=0.005 (2x2), sp=0.0025 (4x4). No 6x6, no T10/V2/BR2.
 *
 * Kinematic probes (impose small field -> set bond us/thb in driver ->
 * one force eval with dt=0):
 *   axial  -> EA_dem
 *   shear  -> GA_dem
 *   bend   -> EI_dem
 * Compare to continuum EA, GA, EI; report EI_dem/EI vs sp.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "proto_api.h"
#include "bond_pb.h"
#include "interaction_pp_law.h"

#ifdef _WIN32
#include <direct.h>
#define MKDIR(p) _mkdir(p)
#else
#include <sys/stat.h>
#define MKDIR(p) mkdir(p, 0755)
#endif

#define OUT_DIR  "Result/Bond_PB_Stiff_Audit"
#define L_BEAM   1.0
#define W_BEAM   0.01
#define H_BEAM   0.01
#define E_MAT    6.0e10
#define NU_MAT   0.20
#define RHO_MAT  2000.0

#define DU_AX    1.0e-7
#define DU_SH    1.0e-7
#define KAPPA    1.0e-5

static double g_sp, g_R;
static int g_nx, g_ny, g_nz;
static double *g_x0, *g_y0, *g_z0;

typedef struct {
    double sp;
    int nx, ny, nz, n_sph, n_bond;
    double Rb_mean, A_mean, I_mean, J_mean;
    double pb_kn_mean, pb_ks_mean;
    double kn_eff_mean, ks_eff_mean;
    double EA_c, GA_c, EI_c;
    double EA_dem, GA_dem, EI_dem;
    double EA_r, GA_r, EI_r;
    char tag[32];
} AuditRow;

static void ensure_dirs(void)
{
    MKDIR("Result");
    MKDIR(OUT_DIR);
    MKDIR(OUT_DIR "/report");
}

static double mass_rho(void)
{
    return RHO_MAT * (4.0 / 3.0) * 3.14159265358979323846 * g_R * g_R * g_R;
}

static void free_x0(void)
{
    free(g_x0); g_x0 = 0;
    free(g_y0); g_y0 = 0;
    free(g_z0); g_z0 = 0;
}

static int capture_x0(void)
{
    int i;
    free_x0();
    g_x0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_y0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    g_z0 = (double *)malloc(sizeof(double) * (size_t)sphere_num);
    if (!g_x0 || !g_y0 || !g_z0) return -1;
    for (i = 0; i < sphere_num; ++i) {
        g_x0[i] = sphere_x[i];
        g_y0[i] = sphere_y[i];
        g_z0[i] = sphere_z[i];
    }
    return 0;
}

static void restore_x0(void)
{
    int i;
    for (i = 0; i < sphere_num; ++i) {
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i];
        sphere_vx[i] = sphere_vy[i] = sphere_vz[i] = 0.0;
        if (sphere_wx)
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
    }
}

static void clear_bond_state(void)
{
    int b;
    for (b = 0; b < bond_num; ++b) {
        bond_usx[b] = bond_usy[b] = bond_usz[b] = 0.0;
        bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        bond_tht[b] = 0.0;
    }
}

/* Driver-only: set us from relative center displacement (tangential),
 * thb from relative particle rotation (wy) for bending probe. */
static void set_bond_state_from_field(const double *uy_rot /* may be NULL */,
                                     const double *uz_rot)
{
    int b;
    const double eps = 1e-30;
    for (b = 0; b < bond_num; ++b) {
        int a, c;
        double dx, dy, dz, L, nx, ny, nz;
        double ux, uy, uz, un, usx, usy, usz;
        double wy_a, wy_c, wrx, wry, wrz, wtn;
        if (bond_active[b] != BOND_ACTIVE) continue;
        a = bond_sphereA[b];
        c = bond_sphereB[b];
        dx = sphere_x[a] - sphere_x[c];
        dy = sphere_y[a] - sphere_y[c];
        dz = sphere_z[a] - sphere_z[c];
        L = sqrt(dx * dx + dy * dy + dz * dz);
        if (L < eps) continue;
        nx = dx / L; ny = dy / L; nz = dz / L;

        ux = (sphere_x[a] - g_x0[a]) - (sphere_x[c] - g_x0[c]);
        uy = (sphere_y[a] - g_y0[a]) - (sphere_y[c] - g_y0[c]);
        uz = (sphere_z[a] - g_z0[a]) - (sphere_z[c] - g_z0[c]);
        un = ux * nx + uy * ny + uz * nz;
        usx = ux - un * nx;
        usy = uy - un * ny;
        usz = uz - un * nz;
        bond_usx[b] = usx;
        bond_usy[b] = usy;
        bond_usz[b] = usz;

        if (uy_rot && uz_rot) {
            /* relative rotation vector approx (0, wy, 0) difference */
            wy_a = uy_rot[a];
            wy_c = uy_rot[c];
            wrx = 0.0;
            wry = wy_a - wy_c;
            wrz = 0.0;
            (void)uz_rot;
            wtn = wrx * nx + wry * ny + wrz * nz;
            bond_tht[b] = wtn;
            bond_thbx[b] = wrx - wtn * nx;
            bond_thby[b] = wry - wtn * ny;
            bond_thbz[b] = wrz - wtn * nz;
        } else {
            bond_tht[b] = 0.0;
            bond_thbx[b] = bond_thby[b] = bond_thbz[b] = 0.0;
        }
    }
}

static void sum_tip_force(double xmax, double *Fx, double *Fy, double *Fz)
{
    int i;
    *Fx = *Fy = *Fz = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        *Fx += sphere_fx[i];
        *Fy += sphere_fy[i];
        *Fz += sphere_fz[i];
    }
}

static void sum_tip_moment_y(double xmax, double x_ref, double *My)
{
    int i;
    double mz;
    *My = 0.0;
    for (i = 0; i < sphere_num; ++i) {
        if (fabs(g_x0[i] - xmax) > 1e-9) continue;
        /* M_y about section center: -(z)*Fx + (x-xref)*Fz  + ty */
        mz = 0.0;
        *My += -(sphere_z[i]) * sphere_fx[i]
             + (g_x0[i] - x_ref) * sphere_fz[i];
        if (sphere_ty) *My += sphere_ty[i];
        (void)mz;
    }
}

static int setup_pack(double sp, int ny, int nz)
{
    int i, b, nx;
    double mass, xmin, xmax, ymin, ymax, zmin, zmax;

    g_sp = sp;
    g_R = 0.5 * sp;
    g_ny = ny;
    g_nz = nz;
    nx = (int)(L_BEAM / sp + 0.5);
    if (nx < 2) nx = 2;
    g_nx = nx;

    mass = mass_rho();
    xmin = 0.0; xmax = L_BEAM;
    ymin = -0.5 * W_BEAM; ymax = 0.5 * W_BEAM;
    zmin = -0.5 * H_BEAM; zmax = 0.5 * H_BEAM;

    sphere_num = 0;
    bond_num = 0;
    if (sphere_generate_structured_box(xmin, ymin, zmin, xmax, ymax, zmax,
                                       g_R, mass, nx, ny, nz) != 0)
        return -1;

    for (i = 0; i < sphere_num; ++i) {
        sphere_motion_mode[i] = MOTION_FREE;
        if (sphere_wx) {
            sphere_wx[i] = sphere_wy[i] = sphere_wz[i] = 0.0;
            sphere_tx[i] = sphere_ty[i] = sphere_tz[i] = 0.0;
            sphere_inertia[i] = 0.4 * mass * g_R * g_R;
        }
    }
    if (capture_x0() != 0) return -2;

    proto_bond_policy = BOND_POLICY_DISTANCE;
    proto_bond_rcut = sp * 1.01;
    proto_sphere_radius = g_R;
    proto_bond_mech_law = BOND_MECH_PARALLEL_MIN;
    proto_pp_interaction_law = PP_LAW_BOND_LED;
    proto_dt = 0.0;

    if (bond_search_neighbor() != 0 || bond_create() != 0) return -3;
    if (bond_pb_calibrate_all(E_MAT, NU_MAT) != 0) return -4;
    for (b = 0; b < bond_num; ++b) {
        bond_sig_c[b] = 0.0;
        bond_tau_c[b] = 0.0;
    }
    return 0;
}

static void calib_stats(AuditRow *row)
{
    int b, n = 0;
    double sR = 0, sA = 0, sI = 0, sJ = 0, skn = 0, sks = 0, ske = 0, sfe = 0;
    for (b = 0; b < bond_num; ++b) {
        if (bond_active[b] != BOND_ACTIVE) continue;
        n++;
        sR += bond_Rb[b];
        sA += bond_A[b];
        sI += bond_I[b];
        sJ += bond_J[b];
        skn += bond_pb_kn[b];
        sks += bond_pb_ks[b];
        ske += bond_kn[b];
        sfe += bond_ks[b];
    }
    row->n_bond = n;
    if (n <= 0) return;
    row->Rb_mean = sR / n;
    row->A_mean = sA / n;
    row->I_mean = sI / n;
    row->J_mean = sJ / n;
    row->pb_kn_mean = skn / n;
    row->pb_ks_mean = sks / n;
    row->kn_eff_mean = ske / n;
    row->ks_eff_mean = sfe / n;
}

static double probe_EA(void)
{
    int i;
    double xmax = g_x0[0], Fx, Fy, Fz;
    for (i = 1; i < sphere_num; ++i)
        if (g_x0[i] > xmax) xmax = g_x0[i];

    restore_x0();
    clear_bond_state();
    {
        double xmin = g_x0[0];
        for (i = 1; i < sphere_num; ++i)
            if (g_x0[i] < xmin) xmin = g_x0[i];
        for (i = 0; i < sphere_num; ++i) {
            double s = (g_x0[i] - xmin) / L_BEAM;
            if (s < 0.0) s = 0.0;
            if (s > 1.0) s = 1.0;
            sphere_x[i] = g_x0[i] + s * DU_AX;
            sphere_y[i] = g_y0[i];
            sphere_z[i] = g_z0[i];
        }
    }
    set_bond_state_from_field(NULL, NULL);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_force(xmax, &Fx, &Fy, &Fz);
    /* force on tip from bonds resists extension -> Fx on tip negative if du>0;
     * N = -Fx_tip */
    return (-Fx) * L_BEAM / DU_AX;
}

static double probe_GA(void)
{
    int i;
    double xmax, xmin, Fx, Fy, Fz;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    restore_x0();
    clear_bond_state();
    for (i = 0; i < sphere_num; ++i) {
        double s = (g_x0[i] - xmin) / L_BEAM;
        if (s < 0.0) s = 0.0;
        if (s > 1.0) s = 1.0;
        sphere_x[i] = g_x0[i];
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] + s * DU_SH;
    }
    set_bond_state_from_field(NULL, NULL);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_force(xmax, &Fx, &Fy, &Fz);
    return (-Fz) * L_BEAM / DU_SH;
}

static double probe_EI(void)
{
    int i;
    double xmax, xmin, My, x_ref;
    double *wy;
    xmin = xmax = g_x0[0];
    for (i = 1; i < sphere_num; ++i) {
        if (g_x0[i] > xmax) xmax = g_x0[i];
        if (g_x0[i] < xmin) xmin = g_x0[i];
    }
    x_ref = xmax;
    wy = (double *)calloc((size_t)sphere_num, sizeof(double));
    if (!wy) return 0.0;

    restore_x0();
    clear_bond_state();
    /* pure bending approx: kappa constant, u_z = -kappa * x^2 / 2,
     * rotation wy = kappa * x (small-angle about y) */
    for (i = 0; i < sphere_num; ++i) {
        double x = g_x0[i] - xmin;
        double z0 = g_z0[i];
        sphere_x[i] = g_x0[i] - KAPPA * x * z0; /* plane sections */
        sphere_y[i] = g_y0[i];
        sphere_z[i] = g_z0[i] - 0.5 * KAPPA * x * x;
        wy[i] = KAPPA * x;
    }
    set_bond_state_from_field(wy, wy);
    sphere_clear_force();
    proto_dt = 0.0;
    bond_compute_force_parallel();
    sum_tip_moment_y(xmax, x_ref, &My);
    free(wy);
    /* M = EI * kappa  => EI = M/kappa; sign: positive kappa -> negative My often */
    return fabs(My) / KAPPA;
}

static int run_audit(double sp, int ny, int nz, AuditRow *row)
{
    int need_s, need_b, rc;
    memset(row, 0, sizeof(*row));
    row->sp = sp;
    row->ny = ny;
    row->nz = nz;
    snprintf(row->tag, sizeof(row->tag), "sec%dx%d", ny, nz);

    need_s = ((int)(L_BEAM / sp + 0.5)) * ny * nz + 64;
    need_b = need_s * 4 + 256;
    if (prototype_initialize(16, 16, need_s, need_b) != 0) return -1;
    rc = setup_pack(sp, ny, nz);
    if (rc != 0) {
        printf("[Stiff] setup fail rc=%d\n", rc);
        prototype_finalize();
        free_x0();
        return rc;
    }
    row->nx = g_nx;
    row->n_sph = sphere_num;
    calib_stats(row);

    row->EA_c = E_MAT * W_BEAM * H_BEAM;
    row->GA_c = E_MAT / (2.0 * (1.0 + NU_MAT)) * W_BEAM * H_BEAM;
    row->EI_c = E_MAT * (W_BEAM * H_BEAM * H_BEAM * H_BEAM / 12.0);

    row->EA_dem = probe_EA();
    row->GA_dem = probe_GA();
    row->EI_dem = probe_EI();
    row->EA_r = row->EA_dem / (row->EA_c + 1e-30);
    row->GA_r = row->GA_dem / (row->GA_c + 1e-30);
    row->EI_r = row->EI_dem / (row->EI_c + 1e-30);

    printf("[Stiff] %s sp=%.4g n=%d bonds=%d\n",
           row->tag, sp, row->n_sph, row->n_bond);
    printf("[Stiff]   pb_kn=%.4e pb_ks=%.4e Rb=%.4e A=%.4e I=%.4e J=%.4e\n",
           row->pb_kn_mean, row->pb_ks_mean, row->Rb_mean, row->A_mean,
           row->I_mean, row->J_mean);
    printf("[Stiff]   kn_eff=%.4e (=pb_kn*A)  ks_eff=%.4e\n",
           row->kn_eff_mean, row->ks_eff_mean);
    printf("[Stiff]   EA_dem/EA=%.4e  GA_dem/GA=%.4e  EI_dem/EI=%.4e\n",
           row->EA_r, row->GA_r, row->EI_r);

    prototype_finalize();
    free_x0();
    return 0;
}

static void write_reports(const AuditRow *a, const AuditRow *b)
{
    char path[512];
    FILE *fp;
    const AuditRow *rows[2];
    int i;

    rows[0] = a;
    rows[1] = b;

    snprintf(path, sizeof(path), "%s/report/stiff_audit.csv", OUT_DIR);
    fp = fopen(path, "w");
    if (fp) {
        fprintf(fp,
                "tag,sp,nx,ny,nz,n_sph,n_bond,"
                "Rb_mean,A_mean,I_mean,J_mean,pb_kn,pb_ks,kn_eff,ks_eff,"
                "EA_c,GA_c,EI_c,EA_dem,GA_dem,EI_dem,"
                "EA_dem_over_EA,GA_dem_over_GA,EI_dem_over_EI\n");
        for (i = 0; i < 2; ++i) {
            const AuditRow *r = rows[i];
            fprintf(fp,
                    "%s,%.16e,%d,%d,%d,%d,%d,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e,%.16e,%.16e,%.16e,"
                    "%.16e,%.16e,%.16e\n",
                    r->tag, r->sp, r->nx, r->ny, r->nz, r->n_sph, r->n_bond,
                    r->Rb_mean, r->A_mean, r->I_mean, r->J_mean,
                    r->pb_kn_mean, r->pb_ks_mean, r->kn_eff_mean, r->ks_eff_mean,
                    r->EA_c, r->GA_c, r->EI_c, r->EA_dem, r->GA_dem, r->EI_dem,
                    r->EA_r, r->GA_r, r->EI_r);
        }
        fclose(fp);
    }

    snprintf(path, sizeof(path), "%s/report/stiff_audit.txt", OUT_DIR);
    fp = fopen(path, "w");
    if (!fp) return;
    fprintf(fp, "PARALLEL_MIN v0.1 macroscopic stiffness audit\n");
    fprintf(fp, "Method: kinematic probe + driver-set us/thb + one force eval (dt=0)\n");
    fprintf(fp, "No Bond Law code change. No 6x6. No T10/V2/BR2.\n");
    fprintf(fp, "Continuum: EA=EWH, GA=EWH/(2(1+nu)), EI=EWH^3/12\n");
    fprintf(fp, "Project calib: pb_kn=E/L0, pb_ks=pb_kn/(2(1+nu)), Rb=min(Ri,Rj)\n\n");

    for (i = 0; i < 2; ++i) {
        const AuditRow *r = rows[i];
        fprintf(fp, "==== %s sp=%.6g section=%dx%d n_sph=%d ====\n",
                r->tag, r->sp, r->ny, r->nz, r->n_sph);
        fprintf(fp, "  Rb=%.6e  A=%.6e  I=%.6e  J=%.6e\n",
                r->Rb_mean, r->A_mean, r->I_mean, r->J_mean);
        fprintf(fp, "  pb_kn=%.6e  pb_ks=%.6e  kn_eff=pb_kn*A=%.6e\n",
                r->pb_kn_mean, r->pb_ks_mean, r->kn_eff_mean);
        fprintf(fp, "  scale check: pb_kn ~ E/sp = %.6e (expect)\n",
                E_MAT / r->sp);
        fprintf(fp, "  scale check: A ~ pi*(sp/2)^2 = %.6e\n",
                3.14159265358979323846 * (0.5 * r->sp) * (0.5 * r->sp));
        fprintf(fp, "  scale check: kn_eff ~ E*sp*pi/4 = %.6e\n",
                E_MAT * r->sp * 3.14159265358979323846 / 4.0);
        fprintf(fp, "  EA_c=%.6e  EA_dem=%.6e  ratio=%.6e\n",
                r->EA_c, r->EA_dem, r->EA_r);
        fprintf(fp, "  GA_c=%.6e  GA_dem=%.6e  ratio=%.6e\n",
                r->GA_c, r->GA_dem, r->GA_r);
        fprintf(fp, "  EI_c=%.6e  EI_dem=%.6e  ratio=%.6e\n\n",
                r->EI_c, r->EI_dem, r->EI_r);
    }

    fprintf(fp, "EI_dem/EI vs sp:\n");
    fprintf(fp, "  sp=%.6g  EI_dem/EI=%.6e\n", a->sp, a->EI_r);
    fprintf(fp, "  sp=%.6g  EI_dem/EI=%.6e\n", b->sp, b->EI_r);
    fprintf(fp, "  ratio_(4x4/2x2)=%.6e\n", b->EI_r / (a->EI_r + 1e-30));
    fprintf(fp, "\nScale objectivity notes:\n");
    fprintf(fp, "  pb_kn=E/L0 ~ 1/sp; A~sp^2; kn_eff=pb_kn*A ~ E*sp (like spring kn).\n");
    fprintf(fp, "  I~Rb^4~sp^4; Mb stiffness pb_kn*I ~ (E/sp)*sp^4 = E*sp^3.\n");
    fprintf(fp, "  Continuum EI fixed; if DEM bending dominated by pb_kn*I path,\n");
    fprintf(fp, "  EI_dem may shrink as sp decreases (non-objective vs continuum).\n");
    fprintf(fp, "  Chord axial path (kn_eff on outer rows) scales ~E*sp; number of\n");
    fprintf(fp, "  chords rises with section refinement — competition of mechanisms.\n");
    fclose(fp);
}

int main(void)
{
    AuditRow r22, r44;
    int rc;

    setvbuf(stdout, NULL, _IONBF, 0);
    ensure_dirs();
    printf("[Stiff] PARALLEL_MIN macro stiffness audit 2x2 & 4x4\n");
    printf("[Stiff] probes are kinematic (seconds), not cantilever QS\n");

    rc = run_audit(0.005, 2, 2, &r22);
    if (rc != 0) return 2;
    rc = run_audit(0.0025, 4, 4, &r44);
    if (rc != 0) return 3;

    write_reports(&r22, &r44);
    printf("[Stiff] DONE EI_dem/EI: 2x2=%.4e  4x4=%.4e  (4x4/2x2)=%.4e\n",
           r22.EI_r, r44.EI_r, r44.EI_r / (r22.EI_r + 1e-30));
    printf("[Stiff] out=%s/report/stiff_audit.txt\n", OUT_DIR);
    return 0;
}
