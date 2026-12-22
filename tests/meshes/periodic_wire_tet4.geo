// Gmsh 4.15.2: gmsh -3 -format msh2 periodic_wire_tet4.geo
// A square wire, |x| <= 1 and |y| <= 1, through a box of air, over one period L along z.
L  = 4 ;
lc = 2 ;
lw = 1 ;
Point(1) = { -4, -3, 0, lc };
Point(2) = {  4, -3, 0, lc };
Point(3) = {  4,  3, 0, lc };
Point(4) = { -4,  3, 0, lc };
Point(5) = { -1, -1, 0, lw };
Point(6) = {  1, -1, 0, lw };
Point(7) = {  1,  1, 0, lw };
Point(8) = { -1,  1, 0, lw };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 1 };
Line(5) = { 5, 6 }; Line(6) = { 6, 7 }; Line(7) = { 7, 8 }; Line(8) = { 8, 5 };
Curve Loop(1) = { 5, 6, 7, 8 };    Plane Surface(1) = { 1 };
Curve Loop(2) = { 1, 2, 3, 4 };    Plane Surface(2) = { 2, 1 };

a[] = Extrude { 0, 0, L } { Surface{ 1 }; };
b[] = Extrude { 0, 0, L } { Surface{ 2 }; };
Periodic Surface { a[ 0 ] } = { 1 } Translate { 0, 0, L };
Periodic Surface { b[ 0 ] } = { 2 } Translate { 0, 0, L };
Printf( "volumes: wire %g, air %g; caps at z = L: wire %g, air %g", a[ 1 ], b[ 1 ], a[ 0 ], b[ 0 ] );
