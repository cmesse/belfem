// Generate the fixture with gmsh -3 -format msh2 block_in_air_tet4.geo
// A block of 6 x 6 x 2 mm in a box of air; surfaces 7 to 12 are the outer boundary.
SetFactory("OpenCASCADE");
Box(1) = { -3, -3, -1, 6, 6, 2 };
Box(2) = { -40, -40, -40, 80, 80, 80 };
BooleanFragments{ Volume{2}; Delete; }{ Volume{1}; Delete; }
MeshSize{ PointsOf{ Volume{2}; } } = 30 ;
MeshSize{ PointsOf{ Volume{1}; } } = 1.5 ;
