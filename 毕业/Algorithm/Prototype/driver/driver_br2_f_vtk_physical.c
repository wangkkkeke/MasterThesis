/*
 * Prototype v1 Physical Acceptance Test — BR2_F Legacy vs Emit VTK.
 *
 * Does NOT overwrite frozen Result/BR2_F/.
 * Only variable: proto_bond_emit_via_result (0 vs 1).
 *
 * Output:
 *   Result/BR2_F_Legacy/
 *   Result/BR2_F_Emit/
 *   Result/BR2_F_Physical_Acceptance/compare_manifest.txt
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "br2_fracture_simulate.h"

#define ROOT_DIR   "Result/BR2_F_Physical_Acceptance"
#define LEGACY_DIR "Result/BR2_F_Legacy"
#define EMIT_DIR   "Result/BR2_F_Emit"
#define FROZEN_DIR "Result/BR2_F"

static void ensure_dirs(void)
{
    system("mkdir -p " ROOT_DIR " " LEGACY_DIR " " EMIT_DIR);
}

static void write_manifest(const Br2FractureStats *leg, const Br2FractureStats *emi,
                           int rc_leg, int rc_emi)
{
    FILE *fp = fopen(ROOT_DIR "/compare_manifest.txt", "w");
    time_t now = time(NULL);

    if (!fp) return;
    fprintf(fp, "Prototype v1 Physical Acceptance Test\n");
    fprintf(fp, "BR2_F Legacy vs Emit VTK comparison\n");
    fprintf(fp, "Generated: %s", ctime(&now));
    fprintf(fp, "\n");
    fprintf(fp, "PURPOSE\n");
    fprintf(fp, "  Numerical gate: M4a-M4f PASS (already closed)\n");
    fprintf(fp, "  This test: physical / visual acceptance via VTK\n");
    fprintf(fp, "\n");
    fprintf(fp, "FROZEN BASELINE (do not modify)\n");
    fprintf(fp, "  %s/\n", FROZEN_DIR);
    fprintf(fp, "\n");
    fprintf(fp, "Legacy\n");
    fprintf(fp, "  emit = 0\n");
    fprintf(fp, "  out  = %s/\n", LEGACY_DIR);
    fprintf(fp, "  sim_rc = %d\n", rc_leg);
    if (leg) {
        fprintf(fp, "  first_break_step = %d\n", leg->first_break_step);
        fprintf(fp, "  broken_end = %d\n", leg->broken_end);
        fprintf(fp, "  event_count = %d\n", leg->event_count);
        fprintf(fp, "  steps_end = %d\n", leg->steps_end);
    }
    fprintf(fp, "\n");
    fprintf(fp, "Emit\n");
    fprintf(fp, "  emit = 1\n");
    fprintf(fp, "  out  = %s/\n", EMIT_DIR);
    fprintf(fp, "  sim_rc = %d\n", rc_emi);
    if (emi) {
        fprintf(fp, "  first_break_step = %d\n", emi->first_break_step);
        fprintf(fp, "  broken_end = %d\n", emi->broken_end);
        fprintf(fp, "  event_count = %d\n", emi->event_count);
        fprintf(fp, "  steps_end = %d\n", emi->steps_end);
    }
    fprintf(fp, "\n");
    fprintf(fp, "SHARED (identical both runs)\n");
    fprintf(fp, "  Mesh              = gmsh/brazilian/disk_br15.msh\n");
    fprintf(fp, "  BoundaryCompletion = ON (ENABLE_BOUNDARY_COMPLETION=1)\n");
    fprintf(fp, "  dt                = 1.0e-8\n");
    fprintf(fp, "  MAX_STEPS         = 600000\n");
    fprintf(fp, "  U_MAX             = 5.0e-4\n");
    fprintf(fp, "  FT_BREAK          = 5.0e1 (FF/PF)\n");
    fprintf(fp, "  VTK_EVERY         = 50000\n");
    fprintf(fp, "  SAMPLE_EVERY      = 2000\n");
    fprintf(fp, "  Bond schema       = legacy BondState\n");
    fprintf(fp, "  Result schema     = unchanged (ADR020 v1)\n");
    fprintf(fp, "  Assembly          = unchanged (entity_b deposit)\n");
    fprintf(fp, "  break criterion   = bond_check_break (unchanged)\n");
    fprintf(fp, "\n");
    fprintf(fp, "SOLE VARIABLE\n");
    fprintf(fp, "  Force Emit Path = Legacy bond_compute_force\n");
    fprintf(fp, "                  vs Emit bond_result_emit + assembly\n");
    fprintf(fp, "\n");
    fprintf(fp, "VTK CHECK ORDER (ParaView)\n");
    fprintf(fp, "  1. Crack_step_*.vtk     — path / initiation / bias\n");
    fprintf(fp, "  2. Crack (BrokenBond)   — count + spatial match\n");
    fprintf(fp, "  3. Bond_step_*.vtk      — field coloring\n");
    fprintf(fp, "  4. stress_step_*.vtk    — sigma_xx / sigma_yy hotspots\n");
    fprintf(fp, "  5. Solid / Particle     — displacement continuity\n");
    fprintf(fp, "\n");
    fprintf(fp, "Evidence doc: docs/BR2_F_VTK_Physical_Comparison.md\n");
    fclose(fp);
}

int main(void)
{
    Br2FractureStats leg = {0}, emi = {0};
    int rc_leg, rc_emi;

    ensure_dirs();
    write_manifest(NULL, NULL, -1, -1);

    printf("[PAT] Prototype v1 Physical Acceptance — BR2_F VTK\n");
    printf("[PAT] Frozen baseline untouched: %s/\n", FROZEN_DIR);
    printf("[PAT] Legacy run (emit=0, VTK ON) -> %s\n", LEGACY_DIR);
    fflush(stdout);

    rc_leg = br2_fracture_simulate(LEGACY_DIR, 0, 0, &leg);

    printf("[PAT] Emit run (emit=1, VTK ON) -> %s\n", EMIT_DIR);
    fflush(stdout);

    rc_emi = br2_fracture_simulate(EMIT_DIR, 1, 0, &emi);

    write_manifest(&leg, &emi, rc_leg, rc_emi);

    printf("[PAT] first_break legacy=%d emit=%d\n",
           leg.first_break_step, emi.first_break_step);
    printf("[PAT] broken legacy=%d emit=%d events=%d/%d\n",
           leg.broken_end, emi.broken_end, leg.event_count, emi.event_count);
    printf("[PAT] manifest -> %s/compare_manifest.txt\n", ROOT_DIR);
    printf("[PAT] ParaView: compare Crack/Bond/stress under Legacy vs Emit\n");
    printf("[PAT] Record findings in docs/BR2_F_VTK_Physical_Comparison.md\n");

    br2_fracture_stats_free(&leg);
    br2_fracture_stats_free(&emi);

    if (rc_leg != 0 || rc_emi != 0) {
        printf("[PAT] SIM incomplete (rc_leg=%d rc_emi=%d) — VTK may still be usable\n",
               rc_leg, rc_emi);
        return 1;
    }
    if (leg.first_break_step != emi.first_break_step
        || leg.broken_end != emi.broken_end
        || leg.event_count != emi.event_count) {
        printf("[PAT] NUMERIC MISMATCH vs M4f expectation — investigate before VTK PASS\n");
        return 1;
    }
    printf("[PAT] Dual run complete — numeric gates match; await VTK visual PASS\n");
    return 0;
}
