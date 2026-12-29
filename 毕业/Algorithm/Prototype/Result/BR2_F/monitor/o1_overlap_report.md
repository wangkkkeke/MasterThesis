# O1 Overlap Audit — D:\WK\毕业\Algorithm\Prototype\Result\BR2_F\vtk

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
- spheres=311  overlaps=97 (top=19 bot=17 mid=61)
- near(<1.02)=510  min d/(Ri+Rj)=0.039392
- worst pairs:
  - (194,309) zone=bottom ratio=0.039392 modes=0/0 overlap=True
  - (212,300) zone=top ratio=0.039393 modes=0/0 overlap=True
  - (80,303) zone=bottom ratio=0.039393 modes=0/0 overlap=True
  - (98,294) zone=top ratio=0.039393 modes=0/0 overlap=True
  - (118,305) zone=bottom ratio=0.097074 modes=1/1 overlap=True
  - (156,307) zone=bottom ratio=0.158010 modes=1/1 overlap=True
  - (117,295) zone=top ratio=0.297955 modes=1/1 overlap=True
  - (99,304) zone=bottom ratio=0.297962 modes=1/1 overlap=True

## step=455000  file=Particle_step_455000.vtk
- spheres=311  overlaps=127 (top=27 bot=26 mid=74)
- near(<1.02)=518  min d/(Ri+Rj)=0.039395
- worst pairs:
  - (194,309) zone=bottom ratio=0.039395 modes=0/0 overlap=True
  - (212,300) zone=top ratio=0.039395 modes=0/0 overlap=True
  - (80,303) zone=bottom ratio=0.039396 modes=0/0 overlap=True
  - (98,294) zone=top ratio=0.039396 modes=0/0 overlap=True
  - (119,305) zone=bottom ratio=0.221169 modes=1/1 overlap=True
  - (157,307) zone=bottom ratio=0.235731 modes=1/1 overlap=True
  - (152,173) zone=top ratio=0.273199 modes=1/1 overlap=True
  - (172,191) zone=mid ratio=0.282077 modes=1/1 overlap=True

## Verdict hint
- Step 0 already has geometric overlaps → **not explained by bond/plate softness alone**; check packing / boundary completion / glyph.
- Overlaps **increase after load** → then discuss penalty / kn / dt.

