# -*- coding: utf-8 -*-
from pathlib import Path
import hashlib

root = Path(__file__).resolve().parent
src = root / "case04A_two_particle_bond_break_orf1_short.inp"
text = src.read_text(encoding="utf-8")

# FemDem_关键词输入格式.md §2.1 DEM symbol row:
# itype,rho0,v,-3,dx,kn,-6,kt,mu,-9,zeta,sig_t,cfl,tau_s,-14,...
old_mp = (
    "3,2500.0,1.0,-3,0.002,1000000.0,-6,1000000.0,0.0,-9,0.0,"
    "100000.0,0.2,100000.0,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,"
    "-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
)
new_mp = (
    "3,2500.0,1.0,-3,0.002,1000000.0,-6,1000000.0,0.0,-9,0.0,"
    "10000.0,0.2,100000.0,-14,-15,-16,-17,-18,-19,-20,-21,-22,-23,-24,-25,"
    "-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36,-37,-38,-39,"
)
assert old_mp in text

cols = old_mp.rstrip(",").split(",")
names = [
    "itype",
    "rho0",
    "v",
    "-3",
    "dx",
    "kn",
    "-6",
    "kt",
    "mu",
    "-9",
    "zeta",
    "sig_t",
    "cfl",
    "tau_s",
]
for i, n in enumerate(names):
    print(i, n, "=", cols[i])
assert cols[11] == "100000.0"
assert cols[13] == "100000.0"
new_cols = new_mp.rstrip(",").split(",")
assert new_cols[11] == "10000.0"
assert new_cols[13] == "100000.0"
assert all(new_cols[i] == cols[i] for i in range(len(cols)) if i != 11)

header = """// DRAFT blackbox test — NOT a formal validation case.
// Case 4A-S1: single-factor sig_t sensitivity (1e5 -> 1e4 Pa)
// Base: case04A_two_particle_bond_break_orf1_short.inp
// ONLY MaterialParticle sig_t changed (keyword doc: after zeta, before cfl).
// tau_s kept 1e5. kn/kt/v/geometry/speeds/orf/nstep unchanged.
// Do NOT treat kn*pi*r/2 as verified constitutive formula (dimensional mismatch).
"""
idx = text.index("*NODE")
body = text[idx:].replace(old_mp, new_mp, 1)
out = root / "case04A_two_particle_bond_break_sigT1e4_orf1.inp"
out.write_text(header + body, encoding="utf-8", newline="\n")


def strip_comments(t: str) -> str:
    return "\n".join(
        L for L in t.splitlines() if (not L.startswith("//")) and L.strip() != ""
    )


la = strip_comments(src.read_text(encoding="utf-8")).splitlines()
lb = strip_comments(out.read_text(encoding="utf-8")).splitlines()
diffs = [(i + 1, x, y) for i, (x, y) in enumerate(zip(la, lb)) if x != y]
print("LEN", len(la), len(lb), "n_diff_lines", len(diffs))
for i, x, y in diffs:
    print("LINE", i)
    print("  OLD", x)
    print("  NEW", y)

print("src_sha1", hashlib.sha1(src.read_bytes()).hexdigest())
print("wrote", out.name)
mp_new = [L for L in out.read_text(encoding="utf-8").splitlines() if L.startswith("3,2500")][0]
parts = mp_new.rstrip(",").split(",")
print(
    "sig_t",
    parts[11],
    "tau_s",
    parts[13],
    "kn",
    parts[5],
    "v",
    parts[2],
    "zeta",
    parts[10],
)
