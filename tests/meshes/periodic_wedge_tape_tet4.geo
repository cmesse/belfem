// Gmsh 4.15.2: gmsh -3 -format msh2 periodic_wedge_tape_tet4.geo
// A quarter of a round tape, r <= R on z = 0, over a rotational period of 90 degrees: the corner
// of the tape is on the axis.
H = 2 ; R = 2 ; W = 4 ; lc = 2 ; lt = 1 ;
Point(1) = { 0, 0, -H, lc };
Point(2) = { 0, 0, 0, lt };
Point(3) = { 0, 0, H, lc };
Point(4) = { R, 0, 0, lt };
Point(5) = { W, 0, -H, lc };
Point(6) = { W, 0, 0, lc };
Point(7) = { W, 0, H, lc };
Line(1) = { 1, 5 }; Line(2) = { 5, 6 }; Line(3) = { 6, 4 }; Line(4) = { 4, 2 }; Line(5) = { 2, 1 };
Line(6) = { 6, 7 }; Line(7) = { 7, 3 }; Line(8) = { 3, 2 };
Curve Loop(1) = { 1, 2, 3, 4, 5 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 6, 7, 8, -4, -3 }; Plane Surface(2) = { 2 };
a[] = Extrude { { 0, 0, 1 }, { 0, 0, 0 }, Pi/2 } { Surface{ 1 }; };
b[] = Extrude { { 0, 0, 1 }, { 0, 0, 0 }, Pi/2 } { Surface{ 2 }; };
Periodic Surface { a[ 0 ] } = { 1 } Rotate { { 0, 0, 1 }, { 0, 0, 0 }, Pi/2 };
Periodic Surface { b[ 0 ] } = { 2 } Rotate { { 0, 0, 1 }, { 0, 0, 0 }, Pi/2 };
