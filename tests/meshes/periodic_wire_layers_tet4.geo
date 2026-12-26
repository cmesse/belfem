// Gmsh 4.15.2: gmsh -3 -format msh2 periodic_wire_layers_tet4.geo
// A round wire, r <= 1, through a box of air over one period L along z. The eight layers are
// identical, so a problem shifted by whole layers has the shifted solution.
L  = 4 ;
lc = 2 ;
lw = 1 ;
R  = 1 ;
Point(1) = { -4, -4, 0, lc }; Point(2) = { 4, -4, 0, lc }; Point(3) = { 4, 4, 0, lc }; Point(4) = { -4, 4, 0, lc };
Point(5) = { 0, 0, 0, lw }; Point(6) = { R, 0, 0, lw }; Point(7) = { 0, R, 0, lw }; Point(8) = { -R, 0, 0, lw }; Point(9) = { 0, -R, 0, lw };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 1 };
Circle(5) = { 6, 5, 7 }; Circle(6) = { 7, 5, 8 }; Circle(7) = { 8, 5, 9 }; Circle(8) = { 9, 5, 6 };
Curve Loop(1) = { 5, 6, 7, 8 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 1, 2, 3, 4, -5, -6, -7, -8 }; Plane Surface(2) = { 2 };
a[] = Extrude { 0, 0, L } { Surface{ 1 }; Layers{ 8 }; };
b[] = Extrude { 0, 0, L } { Surface{ 2 }; Layers{ 8 }; };
Printf( "volumes: wire %g, air %g; caps at z = L: wire %g, air %g", a[ 1 ], b[ 1 ], a[ 0 ], b[ 0 ] );
