"""
Mesh of an exposed core fiber (ECF)

For the nomenclature used here, check

Exposed-core fiber multimode interference sensor
Jonas H. Osório, William M. Guimarães, Lu Peng,
Marcos A.R. Franco, Stephen C. Warren-Smith,
Heike Ebendorff-Heidepriem,
Cristiano M.B. Cordeiro

The geometry is built in microns and the mesh is saved in meters
(Mesh.ScalingFactor). Physical names and identifiers are
the same as in ecf.geo, so the generated .msh is a drop-in replacement.

Besides ecf.msh, the file ecf_arcdata.csv is written, containing the
data of all circumference arcs (in meters), as expected by the option
"curved_els" of the modal_2d executable.

Usage: python ecf.py [-nopopup]
"""
from math import sqrt, atan2, cos, sin, pi
import os
import sys
import csv
import gmsh
from utils.gmsh import CircleData, generate_physical_ids

# all lengths in microns
d_core = 28  # core diameter
d_clad = 25  # hole diameter
w_gold = 50e-3  # width of the gold layer
r_clad = 100  # outer radius of the fiber
d_pml = 50  # pml width

el_gold = 0.0125  # element size in the gold layer
el_in = 3  # element size in the holes and near the core
el_out = 10  # element size at the outer radius of the fiber
el_bound = 30  # element size at the domain boundary

add_gold = False  # whether to add the gold layer in the exposed hole
factor = 1  # all element sizes are divided by this factor

# scaling for the saved mesh (microns, use 1e-6 for meters)
mesh_scale = 1e-6

if not add_gold:
    el_gold = el_in
el_gold /= factor
el_in /= factor
el_out /= factor
el_bound /= factor

d_bound = 1.5 * r_clad  # half-width of the (non-pml) domain
r_hole = d_clad / 2
r_core = d_core / 2

gmsh.initialize()
gmsh.option.set_number("Geometry.Tolerance", 10**-14)
gmsh.option.set_number("Geometry.MatchMeshTolerance", 10**-14)
gmsh.model.add("ecf")
gmsh.logger.start()
occ = gmsh.model.occ

"""
  holes: the first one (ic = 0) is the exposed one,
  the remaining 5 are obtained by rotating it by multiples of pi/3
"""
xc_first_hole = 1.05 * r_hole + r_core
holes = []
for ic in range(6):
    theta = ic * pi / 3
    h = CircleData()
    h.xc = cos(theta) * xc_first_hole
    h.yc = sin(theta) * xc_first_hole
    h.zc = 0
    h.radius = r_hole
    holes.append(h)

"""
  the exposed region is delimited by the two lines passing through the origin
  that are tangent to the first hole:
  y = +- alpha x, with alpha^2 = r^2 / (xc^2 - r^2)
  tangency points at x = (xc^2 - r^2)/xc
"""
xc = xc_first_hole
alpha = r_hole / sqrt(abs(xc * xc - r_hole * r_hole))
x_line_in = (xc * xc - r_hole * r_hole) / xc
# far point of the tangent lines (outside the fiber)
x_line_far = 2 * r_clad

# fiber (glass) region: disk minus holes minus exposed channel
fiber_disk = occ.add_disk(0, 0, 0, r_clad, r_clad)
hole_disks = [occ.add_disk(h.xc, h.yc, h.zc, h.radius, h.radius) for h in holes]
# region between tangent lines (closed by the chord inside the first hole)
pts = [occ.add_point(x_line_in, alpha * x_line_in, 0),
       occ.add_point(x_line_far, alpha * x_line_far, 0),
       occ.add_point(x_line_far, -alpha * x_line_far, 0),
       occ.add_point(x_line_in, -alpha * x_line_in, 0)]
lines = [occ.add_line(pts[i], pts[(i + 1) % 4]) for i in range(4)]
channel_wedge = occ.add_plane_surface([occ.add_curve_loop(lines)])

tools = [(2, t) for t in hole_disks] + [(2, channel_wedge)]
fiber_dt, _ = occ.cut([(2, fiber_disk)], tools,
                      removeObject=True, removeTool=True)

gold_dt = []
if add_gold:
    # thin layer of the first hole, between the two tangency points
    h = holes[0]
    outer = occ.add_disk(h.xc, h.yc, 0, h.radius, h.radius)
    inner = occ.add_disk(h.xc, h.yc, 0, h.radius - w_gold, h.radius - w_gold)
    ring, _ = occ.cut([(2, outer)], [(2, inner)])
    # angular sector of the hole (seen from its center) facing the fiber
    phi1 = atan2(alpha * x_line_in - h.yc, x_line_in - h.xc)
    phi2 = atan2(-alpha * x_line_in - h.yc, x_line_in - h.xc)
    rr = 2 * h.radius
    sec_pts = [occ.add_point(h.xc, h.yc, 0),
               occ.add_point(h.xc + rr * cos(phi1), h.yc + rr * sin(phi1), 0),
               occ.add_point(h.xc - rr, h.yc, 0),
               occ.add_point(h.xc + rr * cos(phi2), h.yc + rr * sin(phi2), 0)]
    sec_lines = [occ.add_line(sec_pts[i], sec_pts[(i + 1) % 4])
                 for i in range(4)]
    sector = occ.add_plane_surface([occ.add_curve_loop(sec_lines)])
    gold_dt, _ = occ.intersect(ring, [(2, sector)])

# computational domain (air) and pmls
box = occ.add_rectangle(-d_bound, -d_bound, 0, 2 * d_bound, 2 * d_bound)
pml_rects = {
    "pml_xp": (d_bound, -d_bound, d_pml, 2 * d_bound),
    "pml_xm": (-d_bound - d_pml, -d_bound, d_pml, 2 * d_bound),
    "pml_yp": (-d_bound, d_bound, 2 * d_bound, d_pml),
    "pml_ym": (-d_bound, -d_bound - d_pml, 2 * d_bound, d_pml),
    "pml_xmyp": (-d_bound - d_pml, d_bound, d_pml, d_pml),
    "pml_xmym": (-d_bound - d_pml, -d_bound - d_pml, d_pml, d_pml),
    "pml_xpyp": (d_bound, d_bound, d_pml, d_pml),
    "pml_xpym": (d_bound, -d_bound - d_pml, d_pml, d_pml),
}
pml_tags = {name: occ.add_rectangle(x, y, 0, w, hh)
            for name, (x, y, w, hh) in pml_rects.items()}

# fragment everything so that all interfaces are conforming
objs = [(2, box)] + [(2, t) for t in pml_tags.values()]
frag_tools = fiber_dt + gold_dt
_, frag_map = occ.fragment(objs, frag_tools)
occ.synchronize()

# the input entities are, in order: box, pmls, fiber, gold
n_pml = len(pml_tags)
box_parts = [t for _, t in frag_map[0]]
pml_new = {name: [t for _, t in frag_map[1 + i]]
           for i, name in enumerate(pml_tags)}
fiber_new = sum([[t for _, t in frag_map[1 + n_pml + i]]
                 for i in range(len(fiber_dt))], [])
gold_new = sum([[t for _, t in frag_map[1 + n_pml + len(fiber_dt) + i]]
                for i in range(len(gold_dt))], [])
air = [t for t in box_parts if t not in fiber_new and t not in gold_new]

"""
  now we identify the curves. a curve lies on a given circle
  if a few of its points are at distance r from the circle's center
"""


def curve_on_circle(tag, xc, yc, r, tol=1e-6):
    pmin, pmax = gmsh.model.get_parametrization_bounds(1, tag)
    for f in (0.1, 0.5, 0.9):
        u = pmin[0] + f * (pmax[0] - pmin[0])
        x, y, _ = gmsh.model.get_value(1, tag, [u])
        if abs(sqrt((x - xc)**2 + (y - yc)**2) - r) > tol * max(1, r):
            return False
    return True


def boundary_curves(surfs):
    return [t for _, t in gmsh.model.get_boundary(
        [(2, s) for s in surfs], combined=False, oriented=False)]


fiber_curves = set(boundary_curves(fiber_new))
gold_curves = set(boundary_curves(gold_new)) if add_gold else set()
all_curves = [t for _, t in gmsh.model.get_entities(1)]

# arcs of the five closed holes
circ_holes = []
for h in holes[1:]:
    circ_holes.append([t for t in fiber_curves
                       if curve_on_circle(t, h.xc, h.yc, h.radius)])
# arc of the exposed hole bounding the fiber
circ_clad_1 = [t for t in fiber_curves
               if curve_on_circle(t, holes[0].xc, holes[0].yc, r_hole)]
# outer circumference of the fiber
circ_clad_2 = [t for t in fiber_curves if curve_on_circle(t, 0, 0, r_clad)]
# inner arc of the gold layer
circ_gold = [t for t in gold_curves
             if curve_on_circle(t, holes[0].xc, holes[0].yc, r_hole - w_gold)]

all_bnds = [t for _, t in gmsh.model.get_boundary(
    gmsh.model.get_entities(2), combined=True, oriented=False,
    recursive=False)]

for name, c in [("circ_clad_1", circ_clad_1), ("circ_clad_2", circ_clad_2)] + \
        [("circ_"+str(i+1), c) for i, c in enumerate(circ_holes)]:
    assert len(c) > 0, "could not find curves of "+name
if add_gold:
    assert len(circ_gold) > 0, "could not find curves of circ_gold"

"""
  element sizes (prescribed at the points, as in ecf.geo)
"""


def points_of(curves):
    return set(t for _, t in gmsh.model.get_boundary(
        [(1, c) for c in curves], combined=False, oriented=False))


all_points = [t for _, t in gmsh.model.get_entities(0)]
gmsh.model.mesh.set_size([(0, p) for p in all_points], el_bound)
gmsh.model.mesh.set_size([(0, p) for p in points_of(circ_clad_2)], el_out)
in_curves = circ_clad_1 + sum(circ_holes, [])
gmsh.model.mesh.set_size([(0, p) for p in points_of(in_curves)], el_in)
# tangency points
tang_pts = points_of(circ_clad_1)
gmsh.model.mesh.set_size([(0, p) for p in tang_pts], el_gold)
if add_gold:
    gmsh.model.mesh.set_size([(0, p) for p in points_of(circ_gold)], el_gold)

"""
  physical regions (same names and ids as ecf.geo)
"""
domain_physical_ids_2d = {"air": 1, "core": 2}
domain_regions = {"air": air, "core": fiber_new}
if add_gold:
    domain_physical_ids_2d["gold"] = 3
    domain_regions["gold"] = gold_new
for i, name in enumerate(pml_tags):
    domain_physical_ids_2d[name] = 10 + i
    domain_regions[name] = pml_new[name]

domain_physical_ids_1d = {"circ_clad_1": 21}
domain_regions["circ_clad_1"] = circ_clad_1
for i, c in enumerate(circ_holes):
    name = "circ_"+str(i+1)
    domain_physical_ids_1d[name] = 22 + i
    domain_regions[name] = c
domain_physical_ids_1d["circ_clad_2"] = 27
domain_regions["circ_clad_2"] = circ_clad_2
if add_gold:
    domain_physical_ids_1d["circ_gold"] = 28
    domain_regions["circ_gold"] = circ_gold
domain_physical_ids_1d["bound"] = 50
domain_regions["bound"] = all_bnds

domain_physical_ids = [{}, domain_physical_ids_1d, domain_physical_ids_2d]
generate_physical_ids(domain_physical_ids, domain_regions)

# arc data for exact geometric representation (wgma::gmeshtools::ArcData)
all_arcs = []
for i, h in enumerate(holes):
    h.matid = 21 + i  # 21: exposed hole (circ_clad_1), 22-26: circ_1...circ_5
    all_arcs.append(h)
outer = CircleData()
outer.radius = r_clad
outer.matid = 27
all_arcs.append(outer)
if add_gold:
    g = CircleData()
    g.xc, g.yc, g.zc = holes[0].xc, holes[0].yc, 0
    g.radius = r_hole - w_gold
    g.matid = 28
    all_arcs.append(g)

gmsh.option.set_number("Mesh.ScalingFactor", mesh_scale)
gmsh.model.mesh.generate(2)

if __name__ == "__main__":
    abspath = os.path.abspath(__file__)
    dname = os.path.dirname(abspath)
    os.chdir(dname)
    filename = "ecf"
    with open(filename+'_arcdata.csv', 'w', encoding='UTF8') as f:
        writer = csv.writer(f)
        header = ["xc(m)", "yc(m)", "zc(m)", "radius(m)", "matid"]
        writer.writerow(header)
        for arc in all_arcs:
            row = [arc.xc * mesh_scale, arc.yc * mesh_scale,
                   arc.zc * mesh_scale, arc.radius * mesh_scale, arc.matid]
            writer.writerow(row)

    gmsh.write(filename+".msh")

    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()
gmsh.finalize()