# Geometry Extractor Interface Specification

**Status:** Frozen with ADR024 Accepted (2026-08-04) — interface design only; no code yet  
**Date:** 2026-08-04  
**Path:** `Prototype/docs/Geometry_Extractor_Interface.md`  
**Former name:** “Geometry Builder” — **renamed** (Extractor does not create geometry; Gmsh does).  
**Does not authorize code** — interface + ownership only.

---

## 1. Purpose

From **mesh / physical groups**, produce a **Geometry Context**: packing domain + plate faces.

- Geometry never built by Prototype CAD.  
- Sphere never constructed here.  
- Contact mechanics never redefined here.

**Companion:** ADR024 (rules R1–R9).  
**Out of scope:** Bond, Proxy, Contact law, BC enhancement, overlap metrics.

---

## 2. Stack

```text
Gmsh (.msh) + Physical Groups
        │
        ▼
Mesh Reader
        │
        ▼
Geometry Extractor  ← THIS SPEC
        │
        ▼
Geometry Context   (immutable for one setup)
        │
        ├──────────────────────┐
        ▼                      ▼
Sphere Generator         Plate Placement (faces only)
        │
        ▼
Sphere Clip (DELETE only) → FREEZE → ADR011 …
```

---

## 3. Extractor inputs

| Input | Description |
|-------|-------------|
| Nodes / tets | Post-import SoA |
| `tet_physical_id[]` | Per kept tet |
| Physical map config | Specimen FEM ids, void ids, plate ids |
| Optional case metadata | `Rd`, thickness, center until surface inference |
| Flags | Whether plate nodes exist in global node arrays |

**Packing AABB:** specimen-associated geometry only (exclude plate node clouds from pack box).

---

## 4. Geometry Context outputs (Extractor only)

Suggested names: `ProtoGeometryContext` / extractor functions.

### 4.1 Specimen domain

| Field | Meaning |
|-------|---------|
| `xmin…zmax` | Specimen AABB |
| `center[3]` | Optional |
| `Rd` | If shape = disk |
| `shape` | `DISK_2D` \| `BOX` \| `MESH_VOLUME` (later) |
| `thickness` | Quasi-2D |

### 4.2 Packing box

| Field | Meaning |
|-------|---------|
| `pack_xmin…pack_zmax` | Input domain for Generator |

### 4.3 Plate faces

| Field | Meaning |
|-------|---------|
| `top_face_y0` / `bot_face_y0` | Specimen-facing planes |
| `x_lo, x_hi` | Optional corridor |
| `source` | `FROM_MESH_PLATE_NODES` \| `FROM_SPECIMEN_EXTENT` \| `FROM_METADATA` |

Default (ADR024): geometric gap = 0; no preload penetration.

### 4.4 Extractor report (geometry hygiene only)

| Metric | Requirement |
|--------|-------------|
| `n_specimen_nodes` for AABB | > 0 |
| domain extent positive | yes |
| `plate_source` | non-null when plates required |
| **Forbidden in this report** | `overlap_pairs`, `min_lambda`, `n_spheres` |

---

## 5. Particle layer reports (not Extractor)

Owned by **Generator + Clip verification**:

| Metric | Gate (ADR024) |
|--------|----------------|
| `n_spheres` | logged |
| `overlap_pairs` | **0** |
| `min_lambda` | ≥ 1 − ε |
| packing scheme id | SC / … |

---

## 6. API shape (design only)

```text
/* Geometry side */
int geometry_extract_from_mesh(const GeometryExtractConfig *cfg,
                               ProtoGeometryContext *out);
int geometry_packing_box(const ProtoGeometryContext *g, PackingBox *box);
int geometry_plate_faces(const ProtoGeometryContext *g, PlateFacePair *plates);

/* Particle side — consumes Context; never writes Context */
int sphere_generate_in_box(const PackingBox *box, double R, double spacing,
                           int scheme);
int sphere_clip_to_geometry(const ProtoGeometryContext *g); /* DELETE only */
```

### 6.1 Clip semantics (ADR024 R9)

```text
Sphere Clip shall only remove particles.
It shall never: move | project | insert | resize particles.
Not Boolean CAD. Not contact projection.
```

Clip predicates (phased): disk analytic → AABB prism → point-in-specimen-tet later.

---

## 7. Scheme plug-in (ADR024 R8)

Same Context + Clip; Generator swaps **scheme** only, e.g.:

```text
SC | RSA | dense | hexagonal | …
```

This interface does not prefer one future scheme.

---

## 8. Mapping from today

| Current | Owner |
|---------|--------|
| `mesh_import_gmsh` | Mesh Reader |
| Driver `RD` / plate macros | Extractor Context + case config |
| `gen_global_spheres` | Generator + Clip |
| `sphere_generate_regular` | Generator seed (must specimen-filter AABB) |
| `dem_boundary_completion` | Out of default (ADR024 R3/R7) |
| overlap checks | Particle verification only |

---

## 9. Verification placement (not in Extractor)

```text
Build: Extractor → Generator → Clip → FREEZE → Classify → Bond → Plate faces
Solve: time integration (ADR016 loading stack unchanged by this doc)

Verify (after build / after short run as needed):
  Particle: overlap = 0
  Loading Acceptance (default promote only): reaction/contact path — plan owned by
  verification docs, not Geometry Context
```

Failure of loading without BC ⇒ diagnose plate–specimen contact path; **do not** default BC.

---

## 10. Checklist when implement ordered

1. Extractor + Context (no sphere fields).  
2. Generator + Clip R9.  
3. Particle overlap gate.  
4. Plates from Context, gap 0.  
5. Default BC off.  
6. Loading Acceptance as **verification**, new Result root; keep `BR2_F`.

---

## 11. One-line summary

> **Geometry Extractor only produces a Geometry Context from mesh physical groups; packing metrics belong to the particle layer; plates seat at zero gap from that context.**
