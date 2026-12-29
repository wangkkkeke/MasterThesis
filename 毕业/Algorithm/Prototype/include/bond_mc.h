#ifndef BOND_MC_H
#define BOND_MC_H

/*
 * BOND_MECH_SPRING_MC — CS elastic force + Mohr–Coulomb bond fracture.
 * Force path unchanged (bond_force.c). Fracture only.
 *
 *   A_b = pi * min(Ri,Rj)^2
 *   sigma_n = Fn / A_b   (tension > 0)
 *   tau_b   = |Fs| / A_b
 *   tau_max = c - sigma_n * tan(phi)
 *   break if (sigma_n > ft) OR (tau_b > tau_max)
 *
 * bond_ft on MC path = tensile STRESS [Pa], NOT CS force Ft [N].
 * c, phi are verification/calibration inputs — not macro-locked materials.
 */

/* Fill Rb and A_b for one bond from sphere radii. Returns 0/-1. */
int bond_mc_fill_area(int b);

/* Fill A_b for all bonds. */
int bond_mc_fill_area_all(void);

/* Set verification-only or calibrated MC strength on all ACTIVE bonds.
 * ft,c in Pa; phi in degrees. */
void bond_mc_set_strength_all(double ft_pa, double c_pa, double phi_deg);

int bond_check_break_mc(int step);

#endif /* BOND_MC_H */
