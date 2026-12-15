"""
Unit cell of the simplest "metasurface": a homogeneous dielectric slab
between air (top, input port) and a substrate (bottom, output port).
Used in the regression tests of meta_surf_2d: at normal incidence,
reflection and transmission are given by the Airy formulas.

Naming conventions are the same as in cross_ag.py:
- volumes: "air", "slab", "sub"
- ports: "air_port_in" (top), "sub_port_out" (bottom)
- periodic boundaries: "bound_periodic_{xm,xp,ym,yp}" and
  "bound_port_{in,out}_periodic_{xm,xp,ym,yp}"

Lengths in microns, no scaling.

Usage: python slab_metasurface.py [-nopopup]
"""
import os
import sys
import gmsh
from utils.gmsh import (
    BoxData,
    create_box,
    apply_boolean_operation,
    remap_tags,
    get_boundary_in_dir,
    generate_physical_ids)

w_domain = 0.4  # period in x and y (smaller than wl/n_sub: no diffraction)
h_sub = 0.3  # substrate thickness
h_slab = 0.2  # slab thickness
h_air = 0.3  # air thickness
el_size = 0.1

gmsh.initialize()
gmsh.option.set_number("Geometry.Tolerance", 10**-14)
gmsh.option.set_number("Geometry.MatchMeshTolerance", 10**-14)
gmsh.model.add("slab_metasurface")
gmsh.logger.start()

sub = BoxData(-w_domain/2, -w_domain/2, 0, w_domain, w_domain, h_sub)
create_box(sub)
slab = BoxData(-w_domain/2, -w_domain/2, h_sub, w_domain, w_domain, h_slab)
create_box(slab)
air = BoxData(-w_domain/2, -w_domain/2, h_sub+h_slab,
              w_domain, w_domain, h_air)
create_box(air)

# conforming interfaces
objs = [(3, t) for t in sub.tag + slab.tag]
tools = [(3, t) for t in air.tag]
frag_map = apply_boolean_operation(objs, tools, "fragment", True)
remap_tags([sub, slab, air], frag_map)
gmsh.model.occ.remove_all_duplicates()
gmsh.model.occ.synchronize()

vol_domains = gmsh.model.get_entities(3)
# ports
air_port_in = get_boundary_in_dir(vol_domains, 'zp')
sub_port_out = get_boundary_in_dir(vol_domains, 'zm')
port_bnds = {}
for port, surfs in [("in", air_port_in), ("out", sub_port_out)]:
    for d in ['xm', 'xp', 'ym', 'yp']:
        port_bnds["bound_port_"+port+"_periodic_"+d] = \
            get_boundary_in_dir([(2, t) for t in surfs], d)
# lateral (periodic) boundaries
lat_bnds = {"bound_periodic_"+d: get_boundary_in_dir(vol_domains, d)
            for d in ['xm', 'xp', 'ym', 'yp']}

# periodicity (dependent: xp, yp; independent: xm, ym)
for dep, indep, (dx, dy) in [("xp", "xm", (w_domain, 0)),
                             ("yp", "ym", (0, w_domain))]:
    affine = [1.0 if i == j else 0 for i in range(4) for j in range(4)]
    affine[3] = dx
    affine[7] = dy
    gmsh.model.mesh.set_periodic(2, lat_bnds["bound_periodic_"+dep],
                                 lat_bnds["bound_periodic_"+indep], affine)

gmsh.model.mesh.set_size(gmsh.model.get_entities(0), el_size)

domain_physical_ids_3d = {"air": 1, "slab": 2, "sub": 3}
domain_physical_ids_2d = {"air_port_in": 10, "sub_port_out": 11,
                          "bound_periodic_xm": 12, "bound_periodic_xp": 13,
                          "bound_periodic_ym": 14, "bound_periodic_yp": 15}
domain_physical_ids_1d = {name: 20 + i
                          for i, name in enumerate(sorted(port_bnds))}
domain_physical_ids = [{}, domain_physical_ids_1d,
                       domain_physical_ids_2d, domain_physical_ids_3d]
domain_regions = {"air": air.tag, "slab": slab.tag, "sub": sub.tag,
                  "air_port_in": air_port_in, "sub_port_out": sub_port_out}
domain_regions.update(lat_bnds)
domain_regions.update(port_bnds)
generate_physical_ids(domain_physical_ids, domain_regions)

gmsh.model.mesh.generate(3)

if __name__ == "__main__":
    abspath = os.path.abspath(__file__)
    os.chdir(os.path.dirname(abspath))
    gmsh.write("slab_metasurface.msh")
    if "-nopopup" not in sys.argv:
        gmsh.fltk.run()
gmsh.finalize()
