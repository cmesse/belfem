// Generate the fixture with gmsh -2 -format msh2 three_tapes_tri3.geo
lc = 2 ;
lt = 0.5 ;
Point(1) = { -4, -4, 0, lc }; Point(2) = {  4, -4, 0, lc }; Point(3) = {  4,  4, 0, lc }; Point(4) = { -4,  4, 0, lc };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 1 };
Point(5) = { -1, -1, 0, lt }; Point(6) = { 1, -1, 0, lt }; Line(5) = { 5, 6 };
Point(7) = { -1, 0, 0, lt }; Point(8) = { 1, 0, 0, lt }; Line(6) = { 7, 8 };
Point(9) = { -1, 1, 0, lt }; Point(10) = { 1, 1, 0, lt }; Line(7) = { 9, 10 };
Line(8) = { 5, 7 }; Line(9) = { 6, 8 };
Curve Loop(1) = { 5, 9, -6, -8 }; Plane Surface(1) = { 1 };
Line(10) = { 7, 9 }; Line(11) = { 8, 10 };
Curve Loop(2) = { 6, 11, -7, -10 }; Plane Surface(2) = { 2 };
Curve Loop(3) = { 1:4 }; Curve Loop(4) = { 5, 9, 11, -7, -10, -8 }; Plane Surface(3) = { 3, 4 };
