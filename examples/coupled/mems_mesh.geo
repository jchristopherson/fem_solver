// Mesh for examples/coupled/mems_actuator.f90.
//
// Regenerate the mesh from this folder with
//
//   gmsh -3 "mems_mesh.geo" -o mems_actuator.msh
//
// The geometry and its named groups come from the model file. Every body is
// meshed on its own, so no nodes are shared where the bodies touch; the
// analysis program bonds them.
Merge "Thermally Actuated MEMS.geo";

// The model file groups all three device bodies together. The analysis also
// needs the actuator alone, because only the actuator carries current.
Physical Volume("Actuator") = {5};

// All sizes are in millimeters. The device layer is only 0.127 mm thick and
// its actuator beams are 0.127 mm wide, so it needs small cells. The handle
// layer is a thick block that mostly conducts heat, so large cells suffice.
device_size = 0.2;
handle_size = 1.2;

Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeExtendFromBoundary = 0;

// Each Constant field applies one size inside the volumes it lists and the
// very large VOut everywhere else, so the Min field picks the right one.
Field[1] = Constant;
Field[1].VolumesList = {1, 2, 5};
Field[1].VIn = device_size;
Field[1].VOut = 1e22;
Field[2] = Constant;
Field[2].VolumesList = {4};
Field[2].VIn = handle_size;
Field[2].VOut = 1e22;
// The two small handle blocks carry the moving parts.
Field[3] = Constant;
Field[3].VolumesList = {3, 6};
Field[3].VIn = 0.4;
Field[3].VOut = 1e22;
// The small blocks overlap the actuator and the flexures by strips that are
// only 0.254 mm wide. A bond is only as good as the number of nodes inside
// it: a single line of nodes would act as a hinge. These boxes place several
// rows of nodes across each strip.
strip[] = {-4.699, -3.683, 3.429, 4.445};
For i In {0:3}
    Field[4 + i] = Box;
    Field[4 + i].XMin = strip[i];
    Field[4 + i].XMax = strip[i] + 0.254;
    Field[4 + i].YMin = -0.254;
    Field[4 + i].YMax = 0.254;
    Field[4 + i].ZMin = 0;
    Field[4 + i].ZMax = 0.127;
    Field[4 + i].VIn = 0.1;
    Field[4 + i].VOut = 1e22;
    Field[4 + i].Thickness = 0.1;
EndFor
Field[8] = Min;
Field[8].FieldsList = {1:7};
Background Field = 8;

// Second-order tetrahedra bend correctly. First-order ones are far too
// stiff in bending and would badly underestimate the motion.
Mesh.ElementOrder = 2;
Mesh.HighOrderOptimize = 2;
Mesh.Optimize = 1;
// Remove nearly flat tetrahedra, which spoil the accuracy of a solution.
Mesh.OptimizeNetgen = 1;

// The library reads ASCII files in version 4.1 of the Gmsh format.
Mesh.MshFileVersion = 4.1;
Mesh.Binary = 0;
