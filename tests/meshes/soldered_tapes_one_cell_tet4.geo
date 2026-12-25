// Gmsh 4.15.2: gmsh -3 -format msh2 soldered_tapes_one_cell_tet4.geo
// As periodic_soldered_tapes_tet4, one element long: the long edges have both ends on the caps.
L = 1 ; lc = 3 ; lt = 1 ;
Point(1) = { -4, -3, 0, lc }; Point(2) = { 4, -3, 0, lc }; Point(3) = { 4, 4, 0, lc }; Point(4) = { -4, 4, 0, lc };
Point(5) = { -1, 0, 0, lt };  Point(6) = { 1, 0, 0, lt };  Point(7) = { 1, 1, 0, lt }; Point(8) = { -1, 1, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 1 };
Line(5) = { 5, 6 }; Line(6) = { 6, 7 }; Line(7) = { 7, 8 }; Line(8) = { 8, 5 };
Curve Loop(1) = { 1, 2, 3, 4 }; Curve Loop(2) = { 5, 6, 7, 8 };
Plane Surface(1) = { 1, 2 }; Plane Surface(2) = { 2 };
a[] = Extrude { 0, 0, L } { Surface{ 1 }; };
b[] = Extrude { 0, 0, L } { Surface{ 2 }; };
Periodic Surface { a[ 0 ] } = { 1 } Translate { 0, 0, L };
Periodic Surface { b[ 0 ] } = { 2 } Translate { 0, 0, L };
Printf( "volumes %g %g, caps %g %g, tapes %g %g", a[ 1 ], b[ 1 ], a[ 0 ], b[ 0 ], b[ 2 ], b[ 4 ] );
