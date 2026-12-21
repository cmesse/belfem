// Gmsh 4.15.2: gmsh -3 -format msh2 periodic_tape_tet4.geo
// A tape, |x| <= 1 on y = 0, between two half boxes, over one period L along z. The test turns
// the cross section along z itself, so the node coordinates are those of the straight box.
L  = 4 ;
lc = 2 ;
lt = 1 ;
Point(1) = { -4, -3, 0, lc };
Point(2) = {  4, -3, 0, lc };
Point(3) = {  4,  0, 0, lc };
Point(4) = {  4,  3, 0, lc };
Point(5) = { -4,  3, 0, lc };
Point(6) = { -4,  0, 0, lc };
Point(7) = { -1,  0, 0, lt };
Point(8) = {  1,  0, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 5 };
Line(5) = { 5, 6 }; Line(6) = { 6, 1 }; Line(7) = { 6, 7 }; Line(8) = { 7, 8 }; Line(9) = { 8, 3 };
Curve Loop(1) = { 1, 2, -9, -8, -7, 6 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 3, 4, 5, 7, 8, 9 };    Plane Surface(2) = { 2 };

a[] = Extrude { 0, 0, L } { Surface{ 1 }; };
b[] = Extrude { 0, 0, L } { Surface{ 2 }; };
Periodic Surface { a[ 0 ] } = { 1 } Translate { 0, 0, L };
Periodic Surface { b[ 0 ] } = { 2 } Translate { 0, 0, L };
Printf( "volumes %g %g, caps %g %g, tape %g", a[ 1 ], b[ 1 ], a[ 0 ], b[ 0 ], a[ 5 ] );
