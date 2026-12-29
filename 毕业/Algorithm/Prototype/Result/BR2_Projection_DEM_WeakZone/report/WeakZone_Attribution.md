# DEM Weak-Zone Attribution (mirror)

Canonical: `docs\ADR027_BR2_Projection_DEM_WeakZone_Attribution_Result.md`

- packing_scheme: SC
- packing_randomness_weak_zone: REJECTED
- packing_note: PACK=SC deterministic; interior void slots=0; rim empty slots=clip/clip-induced only
- DEM_strip_edge_clip_weak_zone: SUPPORT
- load_end_free_surface_weak_zone: SUPPORT
- disk_geometry_clip_present: YES
- first_break_on_structural_clip_zone: YES
- first_break_on_interior_void: NO
- primary_attribution: DEM_strip_boundary_clip_+_load_end_free_surface
- secondary: NOT_packing_random_SC
