#ifndef PACKING_FIG_H
#define PACKING_FIG_H

/*
 * Shared G4 thesis XY-projection figure:
 * equal-aspect plot square; title + N / R / Seed stamped on canvas.
 */
int packing_write_fig_svg(const char *path, const char *title,
                          double xmin, double xmax, double ymin, double ymax,
                          double radius_m, unsigned seed);

#endif
