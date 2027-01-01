// Schaefer & Turek (1996): channel 2.2 x 0.41, cylinder of diameter 0.1 centred at (0.2, 0.2).
// gmsh -2 cylinder.geo -o cylinder.msh
// :exact_geometry puts the high-order nodes of "cylinder" on the circle.
H = 0.41; L = 2.2; xc = 0.2; yc = 0.2; R = 0.05;
nq = 4; nr = 4; nx = 14;      // elements per quarter circle, across the ring, along the channel
Point(1) = {xc, yc, 0};
Point(2) = {0, 0, 0}; Point(3) = {H, 0, 0}; Point(4) = {H, H, 0}; Point(5) = {0, H, 0};
For k In {0:3}
  p() = Point{2+k};
  t = Atan2(p(1) - yc, p(0) - xc);
  Point(6+k) = {xc + R*Cos(t), yc + R*Sin(t), 0};
EndFor
For k In {0:3}
  Circle(1+k) = {6+k, 1, 6+(k+1)%4};
  Line(5+k) = {2+k, 2+(k+1)%4};
  Line(9+k) = {6+k, 2+k};
EndFor
Point(10) = {L, 0, 0}; Point(11) = {L, H, 0};
Line(13) = {3, 10}; Line(14) = {4, 11}; Line(15) = {10, 11};
Transfinite Curve {1:8, 15} = nq+1;
Transfinite Curve {9:12} = nr+1 Using Progression 1.35;
Transfinite Curve {13, 14} = nx+1 Using Progression 1.05;
For k In {0:3}
  Curve Loop(1+k) = {9+k, 5+k, -(9+(k+1)%4), -(1+k)};
  Plane Surface(1+k) = {1+k};
EndFor
Curve Loop(5) = {13, 15, -14, -6};
Plane Surface(5) = {5};
Transfinite Surface {1:5};
Recombine Surface {1:5};
Physical Curve("cylinder") = {1:4};
Physical Curve("wall") = {5, 7, 13, 14};
Physical Curve("inflow") = {8};
Physical Curve("outlet") = {15};
Physical Surface("domain") = {1:5};
