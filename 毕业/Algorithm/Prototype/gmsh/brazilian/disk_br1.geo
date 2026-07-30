// Brazilian Disc BR1 -- specimen geometry ONLY, three volumes:
// LeftFEM | DEMStrip | RightFEM, IDENTICAL to BR0's disk.geo.
//
// BR1 v1~v3 tried modeling the loading platens as REAL FEM volumes
// (independent boxes glued/bonded to the strip, or later glued to the
// lobes + bonded to the strip via a wide contact arc). Both attempts made
// the reaction force decay towards zero over long runs -- not a
// convergence/parameter problem, but a modeling error: InterfaceBond (and
// shared-node "glue") express INTERNAL material continuity, not an
// external tool's contact with the specimen. See RN-010 in
// docs/RegressionNotes.md and WALL_CONTACT_DESIGN.md /
// BRAZILIAN_CONTACT_DESIGN.md for the resolution.
//
// Platens are now Rigid Analytical Walls (contact/contact_wall.[ch]),
// configured entirely inside the driver (driver_br1_static_elastic.c) --
// they have no Tet/Sphere/Proxy/Bond of their own and therefore do not
// appear in this .geo file at all. This file is kept separate from
// disk.geo (rather than reusing it directly) only so BR1's mesh size /
// future specimen-only tweaks don't retroactively change BR0's frozen
// mesh; the geometry definition itself is intentionally identical.
SetFactory("Built-in");

Rd = 0.050;     // disc radius (m)
band = 0.0125;  // DEM strip half-width (m)
t = 0.005;      // out-of-plane thickness, quasi-2D single layer (m)
lc = 0.005;     // target element size (m), matches BR0/B2/B1R spacing

y_int = Sqrt(Rd*Rd - band*band);

// Center + boundary points
Point(1) = {0, 0, 0, lc};          // O
Point(2) = { band,  y_int, 0, lc}; // A (top-right chord intersection)
Point(3) = { band, -y_int, 0, lc}; // B (bottom-right chord intersection)
Point(4) = {-band,  y_int, 0, lc}; // C (top-left chord intersection)
Point(5) = {-band, -y_int, 0, lc}; // D (bottom-left chord intersection)
Point(6) = { Rd, 0, 0, lc};        // E (rightmost)
Point(7) = {-Rd, 0, 0, lc};        // F (leftmost)

// Chords (shared edges between strip and lobes)
Line(3) = {2, 3}; // A -> B (right chord)
Line(6) = {4, 5}; // C -> D (left chord)

// Right lobe arcs
Circle(1) = {2, 1, 6}; // A -> E
Circle(2) = {6, 1, 3}; // E -> B
Line Loop(1) = {1, 2, -3};
Plane Surface(1) = {1}; // RightFEM (2D)

// Left lobe arcs
Circle(4) = {4, 1, 7}; // C -> F
Circle(5) = {7, 1, 5}; // F -> D
Line Loop(2) = {4, 5, -6};
Plane Surface(2) = {2}; // LeftFEM (2D)

// Strip caps (top/bottom, following the disc boundary)
Circle(7) = {2, 1, 4}; // A -> C (top cap)
Circle(8) = {5, 1, 3}; // D -> B (bottom cap)
Line Loop(3) = {7, 6, 8, -3};
Plane Surface(3) = {3}; // DEMStrip (2D)

// Extrude each surface into a thin volume (single layer, matches
// Prototype's quasi-2D driver convention, e.g. P4.2/BR0 sphere driver).
outR[] = Extrude {0, 0, t} { Surface{1}; };
outL[] = Extrude {0, 0, t} { Surface{2}; };
outS[] = Extrude {0, 0, t} { Surface{3}; };

// Region IDs consumed by Prototype's mesh importer (BR0-2/BR1):
//   1 = RightFEM, 2 = DEMStrip, 3 = LeftFEM
Physical Volume("RightFEM", 1) = {outR[1]};
Physical Volume("DEMStrip", 2) = {outS[1]};
Physical Volume("LeftFEM", 3) = {outL[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh 3;
