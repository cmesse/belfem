// Gmsh 4.15.2: gmsh -3 -format msh2 split_tape_tet4.geo
// A tape, |x| <= 1 on y = 0, made of two surfaces that meet at x = 0, over the length L along z.
L = 4 ; lc = 2 ; lt = 0.5 ;
Point(1) = { -4, -3, 0, lc }; Point(2) = { 4, -3, 0, lc }; Point(3) = { 4, 0, 0, lc };
Point(4) = {  4,  3, 0, lc }; Point(5) = { -4, 3, 0, lc }; Point(6) = { -4, 0, 0, lc };
Point(7) = { -1,  0, 0, lt }; Point(8) = { 0,  0, 0, lt }; Point(9) = { 1, 0, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 5 }; Line(5) = { 5, 6 };
Line(6) = { 6, 1 }; Line(7) = { 6, 7 }; Line(8) = { 7, 8 }; Line(9) = { 8, 9 }; Line(10) = { 9, 3 };
Curve Loop(1) = { 1, 2, -10, -9, -8, -7, 6 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 3, 4, 5, 7, 8, 9, 10 };     Plane Surface(2) = { 2 };
Extrude { 0, 0, L } { Surface{ 1, 2 }; Layers{ 4 }; }
