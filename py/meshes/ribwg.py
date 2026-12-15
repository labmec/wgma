"""
Mesh of a rib waveguide, Python version of examples/meshes/ribWG.geo.

For the nomenclature used here, check

Modal analysis of rib waveguide through finite element and
mode matching methods
Stefano Selleri and Jiri Petracek

The geometry is built in microns and the mesh is saved in meters
(Mesh.ScalingFactor), as in ribWG.geo. Physical names and identifiers are
the same as in ribWG.geo, so the generated .msh is a drop-in replacement.

Usage: python ribwg.py [-nopopup]
"""
import os
import sys
import gmsh
from utils.gmsh import generate_physical_ids

# all lengths in microns
H = 0.5  # rib height
s_t = 1.5  # substrate thickness
W = 3  # rib width
S = 0.5  # board height (not substrate)
bound_x = 3.5  # half-width of the (non-pml) domain
bound_y = 2  # height of the air region
d_pml = 1.15  # pml width

el_rib = 0.08  # element size at the rib corners
el_size = 0.3  # element size elsewhere

# scaling for the saved mesh (microns -> meters)
mesh_scale = 1e-6

gmsh.initialize()
gmsh.option.set_number("Geometry.Tolerance", 10**-14)
gmsh.option.set_number("Geometry.MatchMeshTolerance", 10**-14)
gmsh.model.add("ribwg")
gmsh.logger.start()
occ = gmsh.model.occ

# y coordinates of the horizontal interfaces
y_sub = -(S + s_t)  # bottom of substrate
y_board = -S  # substrate/board interface

# rib (core) on top of the board (core)
rib = occ.add_rectangle(-W/2, 0, 0, W, H)
board = occ.add_rectangle(-bound_x, y_board, 0, 2*bound_x, S)
air_box = occ.add_rectangle(-bound_x, 0, 0, 2*bound_x, bound_y)
substrate = occ.add_rectangle(-bound_x, y_sub, 0, 2*bound_x, s_t)

"""
  pmls: one strip per layer in x, plus strips in y and corners
"""
xp0, xm0 = bound_x, -bound_x - d_pml
yp0, ym0 = bound_y, y_sub - d_pml
pml_rects = {
    "pml_substrate_xp": (xp0, y_sub, d_pml, s_t),
    "pml_substrate_xm": (xm0, y_sub, d_pml, s_t),
    "pml_core_xp": (xp0, y_board, d_pml, S),
    "pml_core_xm": (xm0, y_board, d_pml, S),
    "pml_air_xp": (xp0, 0, d_pml, bound_y),
    "pml_air_xm": (xm0, 0, d_pml, bound_y),
    "pml_yp": (-bound_x, yp0, 2*bound_x, d_pml),
    "pml_ym": (-bound_x, ym0, 2*bound_x, d_pml),
    "pml_xmyp": (xm0, yp0, d_pml, d_pml),
    "pml_xmym": (xm0, ym0, d_pml, d_pml),
    "pml_xpyp": (xp0, yp0, d_pml, d_pml),
    "pml_xpym": (xp0, ym0, d_pml, d_pml),
}
pml_tags = {name: occ.add_rectangle(x, y, 0, w, h)
            for name, (x, y, w, h) in pml_rects.items()}

# points at the bottom of the board, below the rib corners
# (just for getting more points where the fields are more concentrated)
ref_pts = [occ.add_point(-W/2, y_board, 0), occ.add_point(W/2, y_board, 0)]

# fragment everything so that all interfaces are conforming
objs = [(2, rib), (2, board), (2, air_box), (2, substrate)]
objs += [(2, t) for t in pml_tags.values()]
tools = [(0, p) for p in ref_pts]
_, frag_map = occ.fragment(objs, tools)
occ.synchronize()


def new_tags(i):
    return [t for _, t in frag_map[i]]


rib_new = new_tags(0)
board_new = new_tags(1)
air_new = [t for t in new_tags(2) if t not in rib_new]
substrate_new = new_tags(3)
pml_new = {name: new_tags(4 + i) for i, name in enumerate(pml_tags)}
ref_pts_new = sum([new_tags(4 + len(pml_tags) + i)
                   for i in range(len(ref_pts))], [])


def point_at(x, y, tol=1e-8):
    found = gmsh.model.get_entities_in_bounding_box(
        x - tol, y - tol, -tol, x + tol, y + tol, tol, 0)
    assert len(found) == 1, "point ({}, {}) not found".format(x, y)
    return found[0][1]


# bottom corners of the rib (singularities)
corner_pts = [point_at(-W/2, 0), point_at(W/2, 0)]
rib_pts = corner_pts + [point_at(-W/2, H), point_at(W/2, H)]

"""
  element sizes (prescribed at the points, as in ribWG.geo)
"""
all_points = gmsh.model.get_entities(0)
gmsh.model.mesh.set_size(all_points, el_size)
gmsh.model.mesh.set_size([(0, p) for p in rib_pts + ref_pts_new], el_rib)

all_bnds = [t for _, t in gmsh.model.get_boundary(
    gmsh.model.get_entities(2), combined=True, oriented=False,
    recursive=False)]

"""
  physical regions (same names and ids as ribWG.geo)
"""
domain_physical_ids_2d = {"air": 1, "core": 2, "substrate": 3}
domain_regions = {"air": air_new,
                  "core": rib_new + board_new,
                  "substrate": substrate_new}
for i, name in enumerate(pml_tags):
    domain_physical_ids_2d[name] = 4 + i
    domain_regions[name] = pml_new[name]

domain_physical_ids_1d = {"bound": 30}
domain_regions["bound"] = all_bnds

domain_physical_ids_0d = {"corner": 20}
domain_regions["corner"] = corner_pts

domain_physical_ids = [domain_physical_ids_0d,
                       domain_physical_ids_1d, domain_physical_ids_2d]
generate_physical_ids(domain_physical_ids, domain_regions)

gmsh.option.set_number("Mesh.ScalingFactor", mesh_scale)
gmsh.model.mesh.generate(2)

if __name__ == "__main__":
    abspath = os.path.abspath(__file__)
    dname = os.path.dirname(abspath)
    os.chdir(dname)
    filename = "ribWG"
    gmsh.write(filename+".msh")

    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()
gmsh.finalize()