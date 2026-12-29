#include <math.h>

#include "plate_motion.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

void plate_motion_init_ramp(PlateMotionLaw *law, double u_max, double t_ramp)
{
    law->mode = PLATE_MOTION_RAMP;
    law->u_max = u_max;
    law->t_ramp = t_ramp;
    law->v = 0.0;
}

void plate_motion_init_velocity(PlateMotionLaw *law, double v)
{
    law->mode = PLATE_MOTION_VELOCITY;
    law->u_max = 0.0;
    law->t_ramp = 0.0;
    law->v = v;
}

void plate_motion_init_smooth(PlateMotionLaw *law, double u_max, double t_ramp)
{
    law->mode = PLATE_MOTION_SMOOTH;
    law->u_max = u_max;
    law->t_ramp = t_ramp;
    law->v = 0.0;
}

void plate_motion_init_sin(PlateMotionLaw *law, double u_max, double t_ramp)
{
    law->mode = PLATE_MOTION_SIN;
    law->u_max = u_max;
    law->t_ramp = t_ramp;
    law->v = 0.0;
}

void plate_motion_init_parab_vel(PlateMotionLaw *law, double v_max, double t_ramp)
{
    law->mode = PLATE_MOTION_PARAB_VEL;
    law->u_max = 0.0;
    law->t_ramp = t_ramp;
    law->v = v_max;
}

double plate_motion_u(const PlateMotionLaw *law, double t)
{
    double xi, T;
    if (!law) return 0.0;
    if (t < 0.0) t = 0.0;

    switch (law->mode) {
    case PLATE_MOTION_VELOCITY:
        return law->v * t;

    case PLATE_MOTION_PARAB_VEL:
        T = law->t_ramp;
        if (T <= 0.0) return law->v * t;
        if (t < T) return 0.5 * law->v * t * t / T;
        return law->v * (t - 0.5 * T);

    case PLATE_MOTION_SMOOTH:
        T = law->t_ramp;
        if (T <= 0.0) return law->u_max;
        xi = t / T;
        if (xi >= 1.0) return law->u_max;
        return law->u_max * (3.0 * xi * xi - 2.0 * xi * xi * xi);

    case PLATE_MOTION_SIN:
        T = law->t_ramp;
        if (T <= 0.0) return law->u_max;
        xi = t / T;
        if (xi >= 1.0) return law->u_max;
        return law->u_max * sin(0.5 * M_PI * xi);

    case PLATE_MOTION_RAMP:
    default:
        T = law->t_ramp;
        if (T <= 0.0) return law->u_max;
        if (t < T) return law->u_max * (t / T);
        return law->u_max;
    }
}
