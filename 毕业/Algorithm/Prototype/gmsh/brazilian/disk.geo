// Brazilian Disc BR0-1 -- pure geometry, no mechanics.
// Three volumes: LeftFEM | DEMStrip | RightFEM, sharing the disc boundary.
// DEM strip is a REGION here, not a set of spheres -- the Sphere
// Generator (already frozen in Prototype) fills it with particles later
// (BR0-2/3), Gmsh only ever produces the Tet mesh.
SetFactory("Built-in");

Rd = 0.050;     // disc radius (m)
band = 0.0125;  // DEM strip half-width (m)
t = 0.005;      // out-of-plane thickness, quasi-2D single layer (m)
lc = 0.005;     // target element size (m), matches Prototype B2/B1R spacing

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

// Region IDs consumed by Prototype's mesh importer (BR0-2):
//   1 = RightFEM, 2 = DEMStrip, 3 = LeftFEM
Physical Volume("RightFEM", 1) = {outR[1]};
Physical Volume("DEMStrip", 2) = {outS[1]};
Physical Volume("LeftFEM", 3) = {outL[1]};

Mesh.CharacteristicLengthMax = lc;
Mesh 3;
