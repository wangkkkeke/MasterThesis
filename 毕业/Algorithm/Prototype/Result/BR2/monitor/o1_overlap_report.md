# O1 Overlap Audit — D:\WK\毕业\Algorithm\Prototype\Result\BR2\vtk

Definition: overlap if d < Ri+Rj (eps=1e-9).
near = 1 <= d/(Ri+Rj) < 1.02 (point-contact neighbourhood).
Bands: |y| within 2*spacing of RD (top/bottom).

## step=0  file=Particle_step_000000.vtk
- spheres=311  overlaps=18 (top=9 bot=9 mid=0)
- near(<1.02)=578  min d/(Ri+Rj)=0.039392
- worst pairs:
  - (80,303) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (98,294) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (194,309) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (212,300) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (99,304) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (117,295) zone=top ratio=0.297959 modes=1/1 overlap=True
  - (175,308) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (193,299) zone=top ratio=0.297959 modes=1/1 overlap=True

## step=250000  file=Particle_step_250000.vtk
- spheres=311  overlaps=18 (top=9 bot=9 mid=0)
- near(<1.02)=578  min d/(Ri+Rj)=0.039392
- worst pairs:
  - (80,303) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (98,294) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (194,309) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (212,300) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (99,304) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (117,295) zone=top ratio=0.297959 modes=1/1 overlap=True
  - (175,308) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (193,299) zone=top ratio=0.297959 modes=1/1 overlap=True

## step=455000  file=Particle_step_455000.vtk
- spheres=311  overlaps=265 (top=11 bot=12 mid=242)
- near(<1.02)=578  min d/(Ri+Rj)=0.039392
- worst pairs:
  - (98,294) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (194,309) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (80,303) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (212,300) zone=top ratio=0.039392 modes=0/0 overlap=True
  - (99,304) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (175,308) zone=bottom ratio=0.297959 modes=1/1 overlap=True
  - (193,299) zone=top ratio=0.297959 modes=1/1 overlap=True
  - (117,295) zone=top ratio=0.297959 modes=1/1 overlap=True

## Verdict hint
- Step 0 already has geometric overlaps → **not explained by bond/plate softness alone**; check packing / boundary completion / glyph.
- Overlaps **increase after load** → then discuss penalty / kn / dt.

