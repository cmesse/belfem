// Generate the fixture with gmsh -2 -format msh2 half_tape_and_conductor_tri3.geo
// The tape starts on the plane x = 0; surface 3 is a conductor in the air below it.
lc = 2 ;
lt = 0.5 ;
Point(1) = { 0, -3, 0, lc }; Point(2) = { 4, -3, 0, lc }; Point(3) = { 4, 0, 0, lc };
Point(4) = { 4,  3, 0, lc }; Point(5) = { 0,  3, 0, lc };
Point(7) = { 0,  0, 0, lt }; Point(8) = { 1,  0, 0, lt };
Point(11) = { 1.5, -2, 0, lt }; Point(12) = { 2.5, -2, 0, lt };
Point(13) = { 2.5, -1, 0, lt }; Point(14) = { 1.5, -1, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 5 };
Line(5) = { 5, 7 }; Line(6) = { 7, 1 }; Line(8) = { 7, 8 }; Line(9) = { 8, 3 };
Line(11) = { 11, 12 }; Line(12) = { 12, 13 }; Line(13) = { 13, 14 }; Line(14) = { 14, 11 };
Curve Loop(1) = { 1, 2, -9, -8, 6 }; Curve Loop(3) = { 11, 12, 13, 14 };
Plane Surface(1) = { 1, 3 };
Curve Loop(2) = { 3, 4, 5, 8, 9 };   Plane Surface(2) = { 2 };
Plane Surface(3) = { 3 };
