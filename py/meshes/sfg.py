import gmsh
import numpy as np
import csv
import sys

from utils.gmsh import (
    add_cylindrical_regions,
    add_sphere_regions,
    add_torus_regions,
    apply_boolean_operation,
    create_box,
    create_cyl,
    BoxData,
    CylinderData,
    fuse_domains,
    generate_physical_ids,
    remap_tags,
    split_region_dir,
    SphereData,
    TorusData
)


#############################################
#                  BEGIN                    #
#############################################

def sfg_mesh(period, h_sub, h_air, h_nlin, r1, r2, x_cyl, y_cyl,
             el_air, el_sub, el_nlin, use_sym, is_bot, filename):
    """
    Creates a mesh representing the unit cell of a metasurface consisting
    of GaAlAs layer with two carved cylinders over a glass substrate



    Parameters
    ----------
    period: width of the domain in the xy plane
    h_sub: height of glass layer
    h_air: height of air layer
    h_nlin: height of non linear material
    r1: radius of first cylinder
    r2: radius of second cylinder
    el_air: element size in air
    el_sub: element size in substrate
    el_nlin: element size in non-lin region
    is_bvot: whether to inject from the bottom of the domain
    use_sym: whether to cut the domain in half due to symmetry
    filename: filename (without .msh suffix)
    """    
    gmsh.initialize()
    gmsh.option.set_number("Geometry.Tolerance", 10**-16)
    gmsh.option.set_number("Geometry.MatchMeshTolerance", 10**-16)

    gmsh.model.add("sfg")

    # We can log all messages for further processing with:
    gmsh.logger.start()

    # glass
    z_glass = 0
    sub = BoxData(-period/2, -period/2, z_glass, period, period, h_sub)
    create_box(sub)
    # AlGaAs
    z_nlin = z_glass + h_sub
    nlin = BoxData(-period/2, -period/2, z_nlin, period, period, h_nlin)
    create_box(nlin)
    z_air = z_nlin + h_nlin
    # air
    air = BoxData(-period/2, -period/2, z_air, period, period, h_air)
    create_box(air)

    # cyl 1
    c1 = CylinderData(r1,x_cyl[0], y_cyl[0], z_nlin, 0,0, h_nlin)
    create_cyl(c1)
    # cyl 2
    c2 = CylinderData(r2,x_cyl[1], y_cyl[1], z_nlin, 0,0, h_nlin)
    create_cyl(c2)

    # now we cut the cross from the silver
    objs = []
    [objs.append((3, t)) for t in nlin.tag]
    tools = []
    [tools.append((3, t)) for t in c1.tag+c2.tag]
    nlin_map = apply_boolean_operation(objs, tools, "cut", False)
    remap_tags([nlin], nlin_map)

    airtags = fuse_domains([(3, t) for t in c1.tag + c2.tag], [(3, t) for t in air.tag])
    airtags = [t for _, t in airtags]

    gmsh.model.occ.remove_all_duplicates()
    gmsh.model.occ.synchronize()
    
    # we dont need the box data anymore, so
    air = airtags
    sub = sub.tag
    nlin = nlin.tag
    
    def get_boundary_in_dir(dt, dirsign):
        dirmap = {'xp': 'x', 'xm': 'x',
                  'yp': 'y', 'ym': 'y',
                  'zp': 'z', 'zm': 'z'}
        direction = dirmap[dirsign]
        sign = '+' if 'p' in dirsign else '-'
        reg_m, reg_p = split_region_dir(dt, direction)
        vol = reg_p if sign == '+' else reg_m
        bnd = gmsh.model.get_boundary(vol, combined=True, oriented=False)
        reg_m, reg_p = split_region_dir(bnd, direction, True)
        res = {}
        res = reg_p if sign == '+' else reg_m
        res = [t for _, t in res]
        return res
    # now we define modal analysis domains
    dim = 3
    vol_domains = gmsh.model.get_entities(dim)
    sub_bot_ma = get_boundary_in_dir(vol_domains, 'zm')
    air_top_ma = get_boundary_in_dir(vol_domains, 'zp')

    # and get their boundaries
    xp_bnd_port_air = get_boundary_in_dir([(2, t) for t in air_top_ma], 'xp')
    xm_bnd_port_air = get_boundary_in_dir([(2, t) for t in air_top_ma], 'xm')
    yp_bnd_port_air = get_boundary_in_dir([(2, t) for t in air_top_ma], 'yp')
    ym_bnd_port_air = get_boundary_in_dir([(2, t) for t in air_top_ma], 'ym')

    xp_bnd_port_sub = get_boundary_in_dir([(2, t) for t in sub_bot_ma], 'xp')
    xm_bnd_port_sub = get_boundary_in_dir([(2, t) for t in sub_bot_ma], 'xm')
    yp_bnd_port_sub = get_boundary_in_dir([(2, t) for t in sub_bot_ma], 'yp')
    ym_bnd_port_sub = get_boundary_in_dir([(2, t) for t in sub_bot_ma], 'ym')

    # finally, we set periodic BCs

    xm_bnd = get_boundary_in_dir(vol_domains, 'xm')
    xp_bnd = get_boundary_in_dir(vol_domains, 'xp')
    ym_bnd = get_boundary_in_dir(vol_domains, 'ym')
    yp_bnd = get_boundary_in_dir(vol_domains, 'yp')

    affine = [1.0 if i == j else 0 for i in range(4) for j in range(4)]
    pos = {"dx": 3, "dy": 7, "dz": 11}
    val = {"dx": 0, "dy": 0, "dz": 0}

    dim = 2

    val['dx'] = period
    val['dy'] = 0
    val['dz'] = 0
    affine[pos["dx"]] = val["dx"]
    affine[pos["dy"]] = val["dy"]
    affine[pos["dz"]] = val["dz"]

    gmsh.model.mesh.set_periodic(dim, xp_bnd, xm_bnd, affine)
    val['dx'] = 0
    val['dy'] = period
    val['dz'] = 0
    affine[pos["dx"]] = val["dx"]
    affine[pos["dy"]] = val["dy"]
    affine[pos["dz"]] = val["dz"]

    gmsh.model.mesh.set_periodic(dim, yp_bnd, ym_bnd, affine)
    
    
    # set element size per region
    field_ct = 1
    gmsh.model.mesh.field.add("Constant", field_ct)
    gmsh.model.mesh.field.set_numbers(
        field_ct, "VolumesList", air)
    gmsh.model.mesh.field.set_number(
        field_ct, "VIn", el_air)
    field_ct += 1

    gmsh.model.mesh.field.add("Constant", field_ct)
    gmsh.model.mesh.field.set_numbers(
        field_ct, "VolumesList", sub)
    gmsh.model.mesh.field.set_number(
        field_ct, "VIn", el_sub)
    field_ct += 1
    
    gmsh.model.mesh.field.add("Constant", field_ct)
    gmsh.model.mesh.field.set_numbers(
        field_ct, "VolumesList", nlin)
    gmsh.model.mesh.field.set_number(
        field_ct, "VIn", el_nlin)
    field_ct += 1
    
    gmsh.model.mesh.field.add("Min", field_ct)
    gmsh.model.mesh.field.setNumbers(field_ct, "FieldsList",
                                     [1, 2, 3])

    gmsh.model.mesh.field.setAsBackgroundMesh(field_ct)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)

    xm_bnd_port_in = xm_bnd_port_out = []
    xp_bnd_port_in = xp_bnd_port_out = []
    ym_bnd_port_in = ym_bnd_port_out = []
    yp_bnd_port_in = yp_bnd_port_out = []
    
    domain_physical_ids_3d = {
        "AlGaAs": 1,
        "air": 2,
        "sub": 3,
    }

    domain_physical_ids_2d = {
        "bound_periodic_xm": 12,
        "bound_periodic_xp": 13,
        "bound_periodic_ym": 14,
        "bound_periodic_yp": 15
    }

    domain_physical_ids_1d = {
        "bound_port_in_periodic_xm": 20,
        "bound_port_in_periodic_xp": 21,
        "bound_port_in_periodic_ym": 22,
        "bound_port_in_periodic_yp": 23,
        "bound_port_out_periodic_xm": 24,
        "bound_port_out_periodic_xp": 25,
        "bound_port_out_periodic_ym": 26,
        "bound_port_out_periodic_yp": 27,
    }

    domain_physical_ids_0d = {
    }

    if is_bot:
        domain_physical_ids_2d["sub_port_in"] =  10
        domain_physical_ids_2d["air_port_out"] =  11
        xm_bnd_port_in = xm_bnd_port_sub
        xp_bnd_port_in = xp_bnd_port_sub
        ym_bnd_port_in = ym_bnd_port_sub
        yp_bnd_port_in = yp_bnd_port_sub
        xm_bnd_port_out = xm_bnd_port_air
        xp_bnd_port_out = xp_bnd_port_air
        ym_bnd_port_out = ym_bnd_port_air
        yp_bnd_port_out = yp_bnd_port_air
    else:
        domain_physical_ids_2d["air_port_in"] =  10
        domain_physical_ids_2d["sub_port_out"] =  11
        xm_bnd_port_in = xm_bnd_port_air
        xp_bnd_port_in = xp_bnd_port_air
        ym_bnd_port_in = ym_bnd_port_air
        yp_bnd_port_in = yp_bnd_port_air
        xm_bnd_port_out = xm_bnd_port_sub
        xp_bnd_port_out = xp_bnd_port_sub
        ym_bnd_port_out = ym_bnd_port_sub
        yp_bnd_port_out = yp_bnd_port_sub
    
    domain_physical_ids = [domain_physical_ids_0d,
                           domain_physical_ids_1d,
                           domain_physical_ids_2d,
                           domain_physical_ids_3d]
    domain_regions = {
        "AlGaAs": nlin,
        "air": air,
        "sub": sub,
        "bound_periodic_xm": xm_bnd,
        "bound_periodic_xp": xp_bnd,
        "bound_periodic_ym": ym_bnd,
        "bound_periodic_yp": yp_bnd,
        "bound_port_in_periodic_xm": xm_bnd_port_in,
        "bound_port_in_periodic_xp": xp_bnd_port_in,
        "bound_port_in_periodic_ym": ym_bnd_port_in,
        "bound_port_in_periodic_yp": yp_bnd_port_in,
        "bound_port_out_periodic_xm": xm_bnd_port_out,
        "bound_port_out_periodic_xp": xp_bnd_port_out,
        "bound_port_out_periodic_ym": ym_bnd_port_out,
        "bound_port_out_periodic_yp": yp_bnd_port_out,
    }

    if is_bot:
        domain_regions["sub_port_in"] = sub_bot_ma
        domain_regions["air_port_out"] = air_top_ma
    else:
        domain_regions["air_port_in"] = air_top_ma
        domain_regions["sub_port_out"] = sub_bot_ma


    # now we get the cylindrical surfaces
    # c1 = CylinderData(r1,x_cyl[0], y_cyl[0], z_nlin, 0,0, h_nlin)
    all_surfs = gmsh.model.get_entities(2)
    all_cyls = [t for _,t in all_surfs if gmsh.model.get_type(2, t) == "Cylinder"]
    assert len(all_cyls) == 2
    mc = [gmsh.model.occ.getCenterOfMass(2,t) for t in all_cyls]
    dist = np.linalg.norm(np.asarray([x_cyl[0],y_cyl[0],z_nlin+h_nlin/2])-list(mc[0]))
    if dist < r1*0.01:
        c1.surftag = [all_cyls[0]]
        c2.surftag = [all_cyls[1]]
    else:
        c1.surftag = [all_cyls[1]]
        c2.surftag = [all_cyls[0]]
    add_cylindrical_regions([c1, c2], domain_physical_ids, domain_regions)
    generate_physical_ids(domain_physical_ids, domain_regions)

    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.optimize("Netgen")

    gmsh.write(filename+".msh")



        
    with open(filename+'_cyldata.csv', 'w', encoding='UTF8') as f:
        writer = csv.writer(f)
        header = ["xc(um)", "yc(um)", "zc(um)", "xaxis(um)",
                  "yaxis(um)", "zaxis(um)", "radius(um)", "matid"]
        writer.writerow(header)
        for cyl in [c1,c2]:
            row = [*cyl.xc, *cyl.axis, cyl.radius, cyl.matid]
            writer.writerow(row)
    if '-nopopup' not in sys.argv:
        gmsh.fltk.run()
    gmsh.finalize()



el_air = 150/1000
el_sub = 100/1000
el_nlin = 50/1000
    
nel = 4
min_wavelength = 720/1000

el_air = min_wavelength/nel
el_sub = min_wavelength/(1.45*nel)
el_nlin = min_wavelength/(4*nel)



period = 800/1000
h_sub = 500/1000
h_air = 500/1000
h_nlin= 236.3167252/1000
r1= 159.8679195/1000
r2= 131.2047994/1000

# #new data to fit experimental results
# r1 = 180/1000
# r2 = 150/1000
# h_nlin = 230/1000

h_air = h_air-h_nlin
s  = period/4.0
x_cyl = np.array([period/2, period/2]) - period/2
y_cyl = np.array([period/2.0 + s*np.sin(120.0*np.pi/180.0),
                  period/2.0 + s*np.sin(240.0*np.pi/180.0)]) - period/2


use_sym = False

filename = "../../build/examples/meshes/sfg_opt_bot"
is_bot = True
sfg_mesh(period, h_sub, h_air, h_nlin, r1, r2, x_cyl, y_cyl,
         el_air, el_sub, el_nlin, use_sym, is_bot, filename)

filename = "../../build/examples/meshes/sfg_opt_top"
is_bot = False
sfg_mesh(period, h_sub, h_air, h_nlin, r1, r2, x_cyl, y_cyl,
         el_air, el_sub, el_nlin, use_sym, is_bot, filename)