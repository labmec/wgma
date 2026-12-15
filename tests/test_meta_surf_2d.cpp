/**
   test_meta_surf_2d.cpp

   Regression test for the meta_surf_2d executable: a homogeneous dielectric
   slab (n = 2, thickness 0.2) between air (input port) and a substrate
   (n = 1.5, output port), under normal incidence.

   Reference values from the Airy formulas (see reference_values.py).
   The test runs with both the direct and the iterative (GMRES) solvers,
   with two wavelengths, so warm starts are also exercised.
***/
#include "test_utils.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <algorithm>
#include <cmath>
#include <map>

#ifndef META_SURF_2D_EXE
#error "META_SURF_2D_EXE must be defined with the path of the meta_surf_2d executable"
#endif

using namespace wgma_test;
using Catch::Matchers::WithinAbs;

TEST_CASE("meta_surf_2d: dielectric slab, normal incidence",
          "[meta_surf_2d]") {
  // wavelength -> reflectance (lossless: T = 1 - R)
  const std::map<double, double> ref_R = {{1.0, 0.10493951624456231},
                                          {1.1, 0.1428135625945592}};
  constexpr double tol{6e-6};

  const bool direct = GENERATE(true, false);
  const std::string name =
      std::string("slab_") + (direct ? "direct" : "iterative");
  INFO("solver: " << (direct ? "direct" : "iterative"));

  auto data = ReadJson("data/meta_surf_2d_slab.json");
  const std::string prefix = "res_test/" + name;
  data["prefix"] = prefix;
  data["direct_solver"] = direct;
  const std::string jsonfile = name + ".json";
  WriteJson(data, jsonfile);
  // meta_surf_2d appends to this file
  RemoveIfExists(prefix + "_reflection.csv");

  const int ret = RunExecutable(META_SURF_2D_EXE, jsonfile, name + ".log");
  INFO("meta_surf_2d output in " << name << ".log");
  REQUIRE(ret == 0);

  const auto res = ReadReflectionCsv(prefix + "_reflection.csv");
  REQUIRE(res.size() == ref_R.size());
  const double solver_tol = data["solver_tol"];
  for (const auto &sp : res) {
    INFO("wl " << sp.wl << " s11 " << sp.s11 << " s21 " << sp.s21);
    const auto it = std::find_if(ref_R.begin(), ref_R.end(), [&sp](const auto &r) {
      return std::abs(r.first - sp.wl) < 1e-9;
    });
    REQUIRE(it != ref_R.end());
    const double R = std::norm(sp.s11);
    const double T = std::norm(sp.s21);
    CHECK_THAT(R, WithinAbs(it->second, tol));
    // energy conservation (lossless materials)
    CHECK_THAT(R + T, WithinAbs(1.0, tol));
    if (!direct) {
      CHECK(sp.residual <= solver_tol);
    }
  }
}
