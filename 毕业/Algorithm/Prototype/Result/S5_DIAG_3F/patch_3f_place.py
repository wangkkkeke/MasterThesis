from pathlib import Path

p = Path(r"d:\WK\毕业\Algorithm\Prototype\driver\driver_br2_irazu_puredem.c")
t = p.read_text(encoding="utf-8")
idx = t.find("    if (pack_3f) {")
idx2 = t.find("    if (sphere_generate_disk_gravity_settle", idx)
if idx < 0 or idx2 < 0:
    raise SystemExit(f"markers not found idx={idx} idx2={idx2}")
new = """    if (pack_3f) {
        /* Place at Strip R_used with Strip phi (avoid post-shrink isolation). */
        scfg.R = strip_R_used_ref;
        scfg.phi_target = strip_phi_ref;
        scfg.R_target = 0.0;
        printf(\"[DIAG_3F] place R=%.6g phi_target=%.4f (Strip refs); \"
               \"hard_shrink_zero; keep fabric near-contact\\n\",
               scfg.R, scfg.phi_target);
    }
"""
p.write_text(t[:idx] + new + t[idx2:], encoding="utf-8", newline="\n")
print("patched", idx, idx2)
