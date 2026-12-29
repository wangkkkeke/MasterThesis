#ifndef PUREDEM_PATCH_H
#define PUREDEM_PATCH_H

#include <math.h>

/*
 * PUREDEM domain predicates (compile-time).
 *
 * BR2_PUREDEM_ELLIPSE_PATCH:
 *   DEM FREE ellipse: (x/(ax*Rd))^2 + (y/(ay*Rd))^2 <= 1
 *
 *   V2 optional stems (BR2_PUREDEM_POLAR_STEMS):
 *     |x| <= STEM_HALF AND STEM_Y0 <= |y| <= STEM_Y1  -> also FREE
 *
 *   V3 polar transition (BR2_PUREDEM_POLAR_TRANSITION):
 *     DEM FREE = ellipse only
 *     PROXY collar: |x|<=TRANS_HALF AND ay*Rd <= |y| <= ay*Rd+TRANS_H
 *     Plate at arc_R=Rd via FEM/Proxy (no DEM FREE at y~0.9-1.0Rd)
 *
 * else legacy strip: |x| <= BAND_HALF.
 *
 * Shared entry points:
 *   puredem_in_dem / puredem_in_patch  -> FREE reclass + packing
 *   puredem_in_transition              -> forced PROXY buffer (V3)
 *   puredem_in_plate_window            -> plate x/y gate (V3)
 *   puredem_plate_x_half               -> plate x window
 */
#ifndef PUREDEM_PATCH_RD
#define PUREDEM_PATCH_RD 0.05
#endif

#ifdef BR2_PUREDEM_ELLIPSE_PATCH
#ifndef PATCH_AX_RD
#define PATCH_AX_RD 0.50
#endif
#ifndef PATCH_AY_RD
#define PATCH_AY_RD 0.75
#endif

static inline double puredem_patch_ax(void)
{
    return PATCH_AX_RD * PUREDEM_PATCH_RD;
}

static inline double puredem_patch_ay(void)
{
    return PATCH_AY_RD * PUREDEM_PATCH_RD;
}

static inline int puredem_in_ellipse(double x, double y)
{
    double nx = x / puredem_patch_ax();
    double ny = y / puredem_patch_ay();
    return (nx * nx + ny * ny <= 1.0 + 1.0e-12) ? 1 : 0;
}

#ifdef BR2_PUREDEM_POLAR_STEMS
#ifndef STEM_HALF_RD
#define STEM_HALF_RD 0.25
#endif
#ifndef STEM_Y0_RD
#define STEM_Y0_RD 0.75
#endif
#ifndef STEM_Y1_RD
#define STEM_Y1_RD 0.98
#endif

static inline double puredem_stem_half(void)
{
    return STEM_HALF_RD * PUREDEM_PATCH_RD;
}

static inline int puredem_in_stem(double x, double y)
{
    double ax = fabs(x);
    double ay = fabs(y);
    double y0 = STEM_Y0_RD * PUREDEM_PATCH_RD;
    double y1 = STEM_Y1_RD * PUREDEM_PATCH_RD;
    return (ax <= puredem_stem_half() + 1.0e-12 &&
            ay >= y0 - 1.0e-12 &&
            ay <= y1 + 1.0e-12)
               ? 1
               : 0;
}
#endif /* BR2_PUREDEM_POLAR_STEMS */

#ifdef BR2_PUREDEM_POLAR_TRANSITION
#ifndef TRANS_HALF_RD
#define TRANS_HALF_RD 0.50
#endif
#ifndef TRANS_H_RD
#define TRANS_H_RD 0.075
#endif

static inline double puredem_trans_half(void)
{
    return TRANS_HALF_RD * PUREDEM_PATCH_RD;
}

static inline double puredem_trans_h(void)
{
    return TRANS_H_RD * PUREDEM_PATCH_RD;
}
#endif /* BR2_PUREDEM_POLAR_TRANSITION */

/* Plate x-window: cover ellipse waist / stem / transition half-width. */
static inline double puredem_plate_x_half(void)
{
    double ax = puredem_patch_ax();
#ifdef BR2_PUREDEM_POLAR_TRANSITION
    {
        double tw = puredem_trans_half();
        return (tw > ax) ? tw : ax;
    }
#elif defined(BR2_PUREDEM_POLAR_STEMS)
    {
        double sh = puredem_stem_half();
        return (sh > ax) ? sh : ax;
    }
#else
    return ax;
#endif
}

#ifdef BR2_PUREDEM_POLAR_TRANSITION
/* Outside ellipse, inside polar collar of thickness TRANS_H. */
static inline int puredem_in_transition(double x, double y)
{
    double ay0 = puredem_patch_ay();
    double ay1 = ay0 + puredem_trans_h();
    double ax = fabs(x);
    double ay = fabs(y);
    if (puredem_in_ellipse(x, y))
        return 0;
    return (ax <= puredem_trans_half() + 1.0e-12 &&
            ay >= ay0 - 1.0e-12 &&
            ay <= ay1 + 1.0e-12)
               ? 1
               : 0;
}

/* Plate candidate window: transition + polar above ay (FEM/Proxy path). */
static inline int puredem_in_plate_window(double x, double y)
{
    double ay0 = puredem_patch_ay();
    return (fabs(y) >= ay0 - 1.0e-12 &&
            fabs(x) <= puredem_plate_x_half() + 1.0e-12)
               ? 1
               : 0;
}
#else  /* !POLAR_TRANSITION */
static inline int puredem_in_transition(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}

static inline int puredem_in_plate_window(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}
#endif /* BR2_PUREDEM_POLAR_TRANSITION */

/* DEM FREE domain (= packing + reclass want_free). */
static inline int puredem_in_dem(double x, double y)
{
    if (puredem_in_ellipse(x, y))
        return 1;
#if defined(BR2_PUREDEM_POLAR_STEMS) && !defined(BR2_PUREDEM_POLAR_TRANSITION)
    if (puredem_in_stem(x, y))
        return 1;
#endif
    return 0;
}

/* Backward-compatible alias used by packing / plate DEM gate / reclass. */
static inline int puredem_in_patch(double x, double y)
{
    return puredem_in_dem(x, y);
}

#else /* legacy strip OR full-disk control */

#ifdef BR2_PUREDEM_FULLDISK
/*
 * Full-disk FREE DEM control: packing/reclass = entire disk.
 * Plate loading window stays PUREDEM_PLATE_X_HALF (default = band035
 * BAND_HALF=0.0175) so Hertz arc / M1 map stay spatially identical to
 * corridor M1 — only DEM domain expands.
 */
#ifndef PUREDEM_PLATE_X_HALF
#define PUREDEM_PLATE_X_HALF 0.0175
#endif

static inline int puredem_in_dem(double x, double y)
{
    double rd = PUREDEM_PATCH_RD;
    return (x * x + y * y <= rd * rd + 1.0e-12) ? 1 : 0;
}

static inline int puredem_in_patch(double x, double y)
{
    return puredem_in_dem(x, y);
}

static inline int puredem_in_transition(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}

static inline int puredem_in_plate_window(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}

static inline double puredem_plate_x_half(void)
{
    return (double)PUREDEM_PLATE_X_HALF;
}

#else /* vertical strip */

#ifndef PUREDEM_PATCH_BAND_HALF
#define PUREDEM_PATCH_BAND_HALF 0.0125
#endif

static inline int puredem_in_dem(double x, double y)
{
    (void)y;
    return (x >= -PUREDEM_PATCH_BAND_HALF - 1.0e-12 &&
            x <= PUREDEM_PATCH_BAND_HALF + 1.0e-12)
               ? 1
               : 0;
}

static inline int puredem_in_patch(double x, double y)
{
    return puredem_in_dem(x, y);
}

static inline int puredem_in_transition(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}

static inline int puredem_in_plate_window(double x, double y)
{
    (void)x;
    (void)y;
    return 0;
}

static inline double puredem_plate_x_half(void)
{
    return PUREDEM_PATCH_BAND_HALF;
}

#endif /* BR2_PUREDEM_FULLDISK */
#endif /* BR2_PUREDEM_ELLIPSE_PATCH */

#endif /* PUREDEM_PATCH_H */
