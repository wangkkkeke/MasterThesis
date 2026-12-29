#ifndef BR2_3D_IRAZU_SPEC_H
#define BR2_3D_IRAZU_SPEC_H

/*
 * 3D Brazilian — Irazu geometry + dual material tracks (experimental).
 *
 * Geometry: Irazu 3D Verification Manual §3 Brazilian disc.
 * Materials: MAT_IRAZU (default) or -DBR2_MAT_GRANITE (adaptive verify).
 * Packing: 3D random dense; N has no hard upper cap; density judged in VTK;
 *          report phi / porosity / Z as soft diagnostics.
 * Bonds (later stages): FF material + PF InterfaceBond; PP no material bonds.
 *
 * Does not replace frozen BR15 (Rd=0.05) baselines.
 */

/* --- Geometry (Irazu) --- */
#define BR2_IRAZU_D_M              0.051
#define BR2_IRAZU_R_M              0.0255
#define BR2_IRAZU_T_M              0.026
#define BR2_IRAZU_PLATEN_FLAT_M    0.003   /* ~3 mm flat contact */
#define BR2_IRAZU_V_PLATEN_MPS     0.05    /* opposing platen speed */

#define BR2_IRAZU_MSH_PATH         "gmsh/brazilian/disk_irazu51.msh"
/* Planar DEM-void cut (x=+-0.25*Rd): use after visual confirm of strip preview */
#define BR2_IRAZU_MSH_STRIP_PATH   "gmsh/brazilian/disk_irazu51_strip.msh"

/* --- Packing (3D RCP-oriented; override R at compile time) --- */
#ifndef BR2_IRAZU_SPHERE_R
/* Default probe grain: d=1.5 mm (Irazu h_nom). Override at compile time. */
#define BR2_IRAZU_SPHERE_R         0.00075
#endif
#ifndef BR2_IRAZU_PHI_TARGET
#define BR2_IRAZU_PHI_TARGET       0.64
#endif
/* Soft floor for CSV note only — VTK remains the density judge */
#define BR2_IRAZU_PHI_SOFT_MIN     0.60
#ifndef BR2_IRAZU_PACK_SEED
#define BR2_IRAZU_PACK_SEED        20260903u
#endif

/* --- Materials (dual track) --- */
#if defined(BR2_MAT_GRANITE)
#define BR2_MAT_NAME               "MAT_GRANITE"
#define BR2_MAT_RHO                2650.0
#define BR2_MAT_E                  5.0e10
#define BR2_MAT_NU                 0.25
#define BR2_MAT_FT                 5.0e6
#define BR2_MAT_C                  40.0e6
#define BR2_MAT_FRICTION_DEG       35.0
#else
/* Default: Irazu Table 2 Flowstone specimen */
#ifndef BR2_MAT_IRAZU
#define BR2_MAT_IRAZU              1
#endif
#define BR2_MAT_NAME               "MAT_IRAZU"
#define BR2_MAT_RHO                1704.0
#define BR2_MAT_E                  15.0e9
#define BR2_MAT_NU                 0.24
#define BR2_MAT_FT                 1.5e6
#define BR2_MAT_C                  20.0e6
#define BR2_MAT_FRICTION           0.42
#endif

/* Analytic peak load under line-load approx: P_ana = pi * R * t * ft */
#define BR2_IRAZU_P_ANA \
    (3.14159265358979323846 * BR2_IRAZU_R_M * BR2_IRAZU_T_M * BR2_MAT_FT)

#endif /* BR2_3D_IRAZU_SPEC_H */
