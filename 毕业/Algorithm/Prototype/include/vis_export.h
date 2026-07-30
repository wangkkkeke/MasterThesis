#ifndef VIS_EXPORT_H
#define VIS_EXPORT_H

/*
 * Visualization Layer V1 — public API
 * See VISUALIZATION_ARCHITECTURE.md
 *
 * Solver → DisplayModel → Views → VTK/PVD
 * Does not modify Solver / Generator / FPBDM.
 */

#ifdef __cplusplus
extern "C" {
#endif

typedef struct VisualizationConfig {
    int enable_mesh;       /* default 1 */
    int enable_physical;   /* default 1 */
    int enable_hybrid;     /* default 1 */
    int enable_debug;      /* default 0 */
} VisualizationConfig;

/* Call once after mesh/packing ready, before time loop.
 * Captures sphere rest positions; node refs are borrowed pointers. */
int vis_begin(const char *case_name,
              const double *node_x0,
              const double *node_y0,
              const double *node_z0);

/* Snapshot Solver → DisplayModel → export enabled Views under
 * Result/<case>/stepXXXX/{mesh,physical,hybrid,debug}/
 * Rewrites Result/<case>/*.pvd series. */
int view_export(int step, const VisualizationConfig *cfg);

void vis_end(void);

/* Defaults: mesh+physical+hybrid on, debug off */
void vis_config_default(VisualizationConfig *cfg);

#ifdef __cplusplus
}
#endif

#endif /* VIS_EXPORT_H */
