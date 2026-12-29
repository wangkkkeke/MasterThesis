#ifndef PLATE_MOTION_H
#define PLATE_MOTION_H

/*
 * Rigid platen motion law (loading history).
 * Contact module consumes face position only; it does not own the law.
 *
 * Physical loading remains displacement-controlled rigid platen:
 *   face_y(t) = face_y0 + plate_motion_u(law, t)
 * Reaction is measured from penalty contact, never prescribed.
 */

typedef enum {
    PLATE_MOTION_RAMP = 0,      /* u = u_max * (t/T) , t>=T → u_max */
    PLATE_MOTION_VELOCITY = 1,  /* u = v * t  (Irazu-style constant speed) */
    PLATE_MOTION_SMOOTH = 2,    /* u = u_max * (3ξ² - 2ξ³), ξ=t/T */
    PLATE_MOTION_SIN = 3,       /* u = u_max * sin(π/2 * min(t/T,1)) */
    /* Parabolic accel then constant |v|: L2 Brazilian loading baseline.
     * t < T: u = 0.5*v*t²/T ; t >= T: u = v*(t - 0.5*T). Continues (no hold). */
    PLATE_MOTION_PARAB_VEL = 4
} PlateMotionMode;

typedef struct {
    int mode;
    double u_max;   /* signed target / amplitude */
    double t_ramp;  /* characteristic time T (>0 for ramp/smooth/sin/parab) */
    double v;       /* signed velocity for VELOCITY / PARAB_VEL */
} PlateMotionLaw;

void plate_motion_init_ramp(PlateMotionLaw *law, double u_max, double t_ramp);
void plate_motion_init_velocity(PlateMotionLaw *law, double v);
void plate_motion_init_smooth(PlateMotionLaw *law, double u_max, double t_ramp);
void plate_motion_init_sin(PlateMotionLaw *law, double u_max, double t_ramp);
void plate_motion_init_parab_vel(PlateMotionLaw *law, double v_max, double t_ramp);

/* Evaluate plate displacement offset u(t). */
double plate_motion_u(const PlateMotionLaw *law, double t);

#endif /* PLATE_MOTION_H */
