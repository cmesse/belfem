// Gmsh 4.15.2: gmsh -3 -format msh2 half_tape_tet4.geo
// Half a tape, 0 <= x <= 1 on y = 0, over the length L along z. The plane x = 0 cuts it in the middle.
L = 4 ; lc = 2 ; lt = 0.5 ;
Point(1) = { 0, -3, 0, lc }; Point(2) = { 4, -3, 0, lc }; Point(3) = { 4, 0, 0, lc };
Point(4) = { 4,  3, 0, lc }; Point(5) = { 0,  3, 0, lc };
Point(7) = { 0,  0, 0, lt }; Point(8) = { 1,  0, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 5 };
Line(5) = { 5, 7 }; Line(6) = { 7, 1 }; Line(8) = { 7, 8 }; Line(9) = { 8, 3 };
Curve Loop(1) = { 1, 2, -9, -8, 6 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 3, 4, 5, 8, 9 };   Plane Surface(2) = { 2 };
Extrude { 0, 0, L } { Surface{ 1, 2 }; Layers{ 4 }; }
