# wgma regression tests

The tests run the executables with a `.json` input and compare their outputs
with analytical values (computed by `reference_values.py`).

| test | executable | case | checks |
|---|---|---|---|
| `test_modal_2d` | `modal_2d` | hollow rectangular waveguide, PEC walls (`data/modal_2d_rect_wg.json`) | 7 TE/TM effective indices, with 1 and 4 threads |
| `test_modal_2d` | `modal_2d` | step-index fiber (`data/modal_2d_stepfiber.json`) | HE11 (both polarisations), curved elements + cylindrical PML |
| `test_meta_surf_2d` | `meta_surf_2d` | dielectric slab between air and substrate (`data/meta_surf_2d_slab.json`) | reflectance (Airy) and R + T = 1 at two wavelengths, direct and iterative solvers |

## Running

```
cmake -DWGMA_BUILD_TESTS=ON ...
make
ctest --output-on-failure
```

Each run writes `<name>.json` and `<name>.log` (output of the executable)
in the test build directory, and the results in `res_test/`.

## Regenerating meshes and reference values

From `py/` (meshes need `utils.gmsh`):

```
python ../tests/rect_wg.py -nopopup           # -> rect_wg.msh
python ../tests/slab_metasurface.py -nopopup  # -> slab_metasurface.msh
python ../tests/reference_values.py           # needs scipy
```

`stepfiber.msh` and `stepfiber_arcdata.csv` are taken from `examples/meshes`.

## Tolerances

Tolerances were chosen before running the actual executables
(`1e-5` for the rectangular waveguide, `1e-4` for the fiber, `2e-3` for the
slab). After the first run on a known-good version, tighten them to a few
times the observed error, so that the tests also catch small regressions.
