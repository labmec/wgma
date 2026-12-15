"""
Mesh of a hollow rectangular waveguide with PEC walls (cross-section).
Used in the regression tests of modal_2d (analytical TE/TM modes).

Regions: "air" (2D, physical id 1) and "bound" (1D, physical id 10).
Lengths in microns, no scaling.

Usage: python rect_wg.py [-nopopup]
"""
import os
import sys
import gmsh
from utils.gmsh import generate_physical_ids

a = 2.0  # width (x)
b = 1.3  # height (y)
el_size = 0.1

gmsh.initialize()
gmsh.option.set_number("Geometry.Tolerance", 10**-14)
gmsh.model.add("rect_wg")
gmsh.logger.start()

rect = gmsh.model.occ.add_rectangle(0, 0, 0, a, b)
gmsh.model.occ.synchronize()
gmsh.model.mesh.set_size(gmsh.model.get_entities(0), el_size)

bnd = [t for _, t in gmsh.model.get_boundary(
    [(2, rect)], combined=True, oriented=False, recursive=False)]

domain_physical_ids = [{}, {"bound": 10}, {"air": 1}]
domain_regions = {"air": [rect], "bound": bnd}
generate_physical_ids(domain_physical_ids, domain_regions)

gmsh.model.mesh.generate(2)

if __name__ == "__main__":
    abspath = os.path.abspath(__file__)
    os.chdir(os.path.dirname(abspath))
    gmsh.write("rect_wg.msh")
    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()
gmsh.finalize()
