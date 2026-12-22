// Gmsh 4.15.2: gmsh -3 -format msh2 tape_between_leads_tet4.geo
// [mm] The surface y = 0 between the two leads is the tape. The leads fill the height.
L = 1 ; H = 1 ; W = 1 ; A = 2 ; lc = 0.5 ;
Point(1) = { -A, -H, 0, 1 };  Point(2) = { -W, -H, 0, lc }; Point(3) = { W, -H, 0, lc }; Point(4) = { A, -H, 0, 1 };
Point(5) = { -W, 0, 0, lc };  Point(6) = { W, 0, 0, lc };
Point(7) = { -A, H, 0, 1 };   Point(8) = { -W, H, 0, lc };  Point(9) = { W, H, 0, lc };  Point(10) = { A, H, 0, 1 };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 };
Line(4) = { 2, 5 }; Line(5) = { 5, 8 }; Line(6) = { 3, 6 }; Line(7) = { 6, 9 };
Line(8) = { 5, 6 }; Line(9) = { 7, 8 }; Line(10) = { 8, 9 }; Line(11) = { 9, 10 };
Line(12) = { 1, 7 }; Line(13) = { 4, 10 };
Curve Loop(1) = { 1, 4, 5, -9, -12 };  Plane Surface(1) = { 1 };  // air, left
Curve Loop(2) = { 3, 13, -11, -7, -6 }; Plane Surface(2) = { 2 }; // air, right
Curve Loop(3) = { 2, 6, -8, -4 };      Plane Surface(3) = { 3 };  // lower lead
Curve Loop(4) = { 8, 7, -10, -5 };     Plane Surface(4) = { 4 };  // upper lead
Extrude { 0, 0, L } { Surface{ 1, 2, 3, 4 }; Layers{ 3 }; }
