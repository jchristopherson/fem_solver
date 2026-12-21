#!/usr/bin/env python3
"""Generate the 3D cantilever bracket mesh used by solid_bracket.f90."""

import argparse
from pathlib import Path

import gmsh


def main():
    """Create the mesh or let Gmsh report a geometry or meshing error."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=Path(__file__).with_name("solid_bracket.msh"),
        help="ASCII MSH 4.1 output path",
    )
    parser.add_argument(
        "--size",
        type=float,
        default=0.012,
        help="approximate far-field element size in meters",
    )
    args = parser.parse_args()
    if not 0.0 < args.size < float("inf"):
        parser.error("--size must be finite and positive")

    gmsh.initialize()
    try:
        gmsh.model.add("solid_bracket")
        # All dimensions are meters, matching the Fortran material and load
        # data. Cut a cylindrical through-hole from the rectangular solid.
        box = gmsh.model.occ.addBox(0, 0, 0, 0.24, 0.08, 0.02)
        hole = gmsh.model.occ.addCylinder(0.09, 0.04, 0, 0, 0, 0.02, 0.012)
        volumes, _ = gmsh.model.occ.cut([(3, box)], [(3, hole)])
        gmsh.model.occ.synchronize()
        if len(volumes) != 1 or volumes[0][0] != 3:
            raise RuntimeError("Expected one bracket volume")

        # OpenCASCADE assigns entity tags during the cut, so find the two end
        # faces geometrically rather than depending on particular tag numbers.
        # Gmsh bounding boxes have a small tolerance around the CAD geometry.
        faces = gmsh.model.getBoundary(volumes, oriented=False)
        clamp, load, bore = [], [], []
        for dim, tag in faces:
            xmin, _, _, xmax, _, _ = gmsh.model.getBoundingBox(dim, tag)
            if abs(xmin) < 1e-6 and abs(xmax) < 1e-6:
                clamp.append(tag)
            elif abs(xmin - 0.24) < 1e-6 and abs(xmax - 0.24) < 1e-6:
                load.append(tag)
            elif gmsh.model.getType(dim, tag) == "Cylinder":
                bore.append(tag)
        if len(clamp) != 1 or len(load) != 1 or len(bore) != 1:
            raise RuntimeError("Could not identify bracket boundary surfaces")

        # Saving physical groups includes the solid elements and the two
        # boundary face meshes. The solver uses their names to select supports
        # and loads, independently of Gmsh's element and node numbering.
        for dim, tags, name in (
            (3, [volumes[0][1]], "solid"),
            (2, clamp, "clamp"),
            (2, load, "load"),
        ):
            group = gmsh.model.addPhysicalGroup(dim, tags)
            gmsh.model.setPhysicalName(dim, group, name)

        # Use smaller elements close to the bore to improve the description
        # of its stress gradient. --size scales both near- and far-field sizes
        # for mesh-refinement studies; it is not a guaranteed edge length.
        distance = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(distance, "SurfacesList", bore)
        threshold = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(threshold, "InField", distance)
        gmsh.model.mesh.field.setNumber(threshold, "SizeMin", 0.55 * args.size)
        gmsh.model.mesh.field.setNumber(threshold, "SizeMax", args.size)
        gmsh.model.mesh.field.setNumber(threshold, "DistMin", 0.005)
        gmsh.model.mesh.field.setNumber(threshold, "DistMax", 0.035)
        gmsh.model.mesh.field.setAsBackgroundMesh(threshold)
        gmsh.option.setNumber("Mesh.MeshSizeMax", args.size)
        # Quadratic tetrahedra represent bending and the curved bore better
        # than linear tetrahedra. The library reader requires ASCII MSH 4.1.
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.MshFileVersion", 4.1)
        gmsh.option.setNumber("Mesh.Binary", 0)
        gmsh.model.mesh.generate(3)
        gmsh.write(str(args.output))
    finally:
        gmsh.finalize()


if __name__ == "__main__":
    main()
