R1 VTK layout
=============
A_Strip_FEM_Mesh[_end].vtk     <-- FEM specimen continuum
A_Strip_Plates[_start|_end].vtk <-- Top/Bottom loading plates
A_Strip_DEM_Particle_*.vtk     <-- local DEM strip spheres
A_Strip_DEM_Bond_*.vtk
B_PureDEM_Particle_end.vtk
B_PureDEM_Bond_end.vtk
B_PureDEM_Plates_end.vtk       <-- plates (same mesh phys 4/5)
B_ImportMesh_context_only.vtk  <-- specimen mesh context only

ParaView (strip symbiotic):
  1) A_Strip_FEM_Mesh
  2) A_Strip_Plates_*
  3) A_Strip_DEM_Particle_* (color by motion_mode)
Without (2) you will NOT see loading plates.
