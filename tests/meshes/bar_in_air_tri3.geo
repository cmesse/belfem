// a 2 mm square bar in a 20 mm square of air [mm]
SetFactory("Built-in");
Point(1) = {-1, -1, 0, 0.5}; Point(2) = {1, -1, 0, 0.5}; Point(3) = {1, 1, 0, 0.5}; Point(4) = {-1, 1, 0, 0.5};
Point(5) = {-10, -10, 0, 3}; Point(6) = {10, -10, 0, 3}; Point(7) = {10, 10, 0, 3}; Point(8) = {-10, 10, 0, 3};
Line(1) = {1, 2}; Line(2) = {2, 3}; Line(3) = {3, 4}; Line(4) = {4, 1};
Line(5) = {5, 6}; Line(6) = {6, 7}; Line(7) = {7, 8}; Line(8) = {8, 5};
Curve Loop(1) = {1:4}; Curve Loop(2) = {5:8};
Plane Surface(1) = {1}; Plane Surface(2) = {2, 1};
Physical Surface(1) = {1}; Physical Surface(2) = {2};
For i In {1:8}
    Physical Curve(i) = {i};
EndFor
