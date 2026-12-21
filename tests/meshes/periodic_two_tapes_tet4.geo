// Gmsh 4.15.2: gmsh -3 -format msh2 periodic_two_tapes_tet4.geo
// Two tapes, |x| <= 1 on y = -1 and y = 1. The cross section makes half a turn over one period L
// along z, so each tape continues in the other one.
L = 6 ; lc = 3 ; lt = 1 ;
Point(1) = { -4, -4, 0, lc }; Point(2) = { 4, -4, 0, lc }; Point(3) = { 4, -1, 0, lc }; Point(4) = { 4, 1, 0, lc };
Point(5) = { 4, 4, 0, lc }; Point(6) = { -4, 4, 0, lc }; Point(7) = { -4, 1, 0, lc }; Point(8) = { -4, -1, 0, lc };
Point(9) = { -1, -1, 0, lt }; Point(10) = { 1, -1, 0, lt }; Point(11) = { -1, 1, 0, lt }; Point(12) = { 1, 1, 0, lt };
Line(1) = { 1, 2 }; Line(2) = { 2, 3 }; Line(3) = { 3, 4 }; Line(4) = { 4, 5 }; Line(5) = { 5, 6 }; Line(6) = { 6, 7 }; Line(7) = { 7, 8 }; Line(8) = { 8, 1 };
Line(9) = { 8, 9 }; Line(10) = { 9, 10 }; Line(11) = { 10, 3 }; Line(12) = { 7, 11 }; Line(13) = { 11, 12 }; Line(14) = { 12, 4 };
Curve Loop(1) = { 1, 2, -11, -10, -9, 8 }; Plane Surface(1) = { 1 };
Curve Loop(2) = { 9, 10, 11, 3, -14, -13, -12, 7 }; Plane Surface(2) = { 2 };
Curve Loop(3) = { 12, 13, 14, 4, 5, 6 }; Plane Surface(3) = { 3 };
For k In { 1 : 3 }
  s = k ;
  For h In { 0 : 1 }
    o[] = Extrude { { 0, 0, L/2 }, { 0, 0, 1 }, { 0, 0, 0 }, Pi/2 } { Surface{ s }; };
    vol[ 2*(k-1)+h ] = o[ 1 ];
    If ( k == 1 ) tapeA[ h ] = o[ 5 ]; EndIf
    If ( k == 3 ) tapeB[ h ] = o[ 3 ]; EndIf
    s = o[ 0 ];
  EndFor
  top[ k ] = s ;
EndFor
Periodic Surface { top[ 3 ] } = { 1 } Translate { 0, 0, L };
Periodic Surface { top[ 2 ] } = { 2 } Translate { 0, 0, L };
Periodic Surface { top[ 1 ] } = { 3 } Translate { 0, 0, L };
Printf( "tapes %g %g and %g %g, caps 1 3 and %g %g", tapeA[0], tapeA[1], tapeB[0], tapeB[1], top[1], top[3] );
