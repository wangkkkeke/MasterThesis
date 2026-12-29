INFORMAL TRIAL INP (BPM phaseopt on B1 continuum)
================================================
Files:
  TRIAL_B1_BCC_phaseopt.inp
  TRIAL_B1_FCC_phaseopt.inp
  B1_fulldisk_flat_pw975.geo   (reference copy only; mesh already embedded in INP)

Unchanged from B1:
  FEM specimen + plate mesh, materials, MaterialParticle (v=2.2,...), BC, monitors, FullContact

Changed:
  *ParticleElement only -> BCC/FCC phaseopt regular kernels

NOT formal R0-R3. Do not place into Brazil_boundary_matrix formal case folders.
Do not start solve unless explicitly authorized.
