// Generate the fixture with gmsh -2 -format msh2 three_tapes_one_open_tri3.geo
// Tape 8 starts on the plane x = 0, tapes 10 and 18 touch no boundary.
lc = 2 ;
lt = 0.5 ;
Point(1) = { 0, -3, 0, lc }; Point(2) = { 4, -3, 0, lc }; Point(3) = { 4, 0, 0, lc };
Point(4) = { 4,  3, 0, lc }; Point(5) = { 0,  3, 0, lc };
Point(7) = { 0,  0, 0, lt }; Point(8) = { 1,  0, 0, lt };
Point(11) = { 0, -1.5, 0, lc }; Point(12) = { 1.5, -1.5, 0, lt };
Point(13) = { 3, -1.5, 0, lt }; Point(14) = { 4, -1.5, 0, lc };
Point(15) = { 0,  1.5, 0, lc }; Point(16) = { 1.5,  1.5, 0, lt };
Point(17) = { 3,  1.5, 0, lt }; Point(18) = { 4,  1.5, 0, lc };
Line(1) = { 1, 2 }; Line(2) = { 2, 14 }; Line(12) = { 14, 3 }; Line(3) = { 3, 18 }; Line(19) = { 18, 4 };
Line(4) = { 4, 5 }; Line(5) = { 5, 15 }; Line(20) = { 15, 7 }; Line(6) = { 7, 11 }; Line(13) = { 11, 1 };
Line(8) = { 7, 8 }; Line(9) = { 8, 3 };
Line(14) = { 11, 12 }; Line(10) = { 12, 13 }; Line(15) = { 13, 14 };
Line(16) = { 15, 16 }; Line(18) = { 16, 17 }; Line(17) = { 17, 18 };
Curve Loop(1) = { 1, 2, -15, -10, -14, 13 };      Plane Surface(1) = { 1 };
Curve Loop(2) = { 8, 9, 3, -17, -18, -16, 20 };   Plane Surface(2) = { 2 };
Curve Loop(3) = { 14, 10, 15, 12, -9, -8, 6 };    Plane Surface(3) = { 3 };
Curve Loop(4) = { 16, 18, 17, 19, 4, 5 };         Plane Surface(4) = { 4 };
