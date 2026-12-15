/**
   test_modal_2d.cpp

   Regression tests for the modal_2d executable, compared against
   analytical solutions (see reference_values.py):

   - hollow rectangular waveguide with PEC walls (TE/TM modes):
     Dirichlet boundary conditions, straight geometry.
     Run with 1 and 4 threads, results must agree.
   - step-index fiber (HE11 mode): curved elements and cylindrical PML.
***/
#include "test_utils.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>

#include <array>
#include <map>

#ifndef MODAL_2D_EXE
#error "MODAL_2D_EXE must be defined with the path of the modal_2d executable"
#endif

using namespace wgma_test;
using Catch::Matchers::WithinAbs;

namespace {
//! Runs modal_2d with the json data and returns the computed eff. indices
std::vector<NeffEntry> RunModal2D(json data, const std::string &name) {
  const std::string prefix = "res_test/" + name;
  data["prefix"] = prefix;
  const std::string jsonfile = name + ".json";
  WriteJson(data, jsonfile);
  // these files are appended by modal_2d
  RemoveIfExists(prefix + "_neff.csv");
  RemoveIfExists(prefix + "_eigenvalues.csv");

  const int ret = RunExecutable(MODAL_2D_EXE, jsonfile, name + ".log");
  INFO("modal_2d output in " << name << ".log");
  REQUIRE(ret == 0);
  return ReadNeffCsv(prefix + "_neff.csv");
}

//! Sorts by decreasing real part
void SortNeff(std::vector<NeffEntry> &res) {
  std::sort(res.begin(), res.end(), [](const auto &a, const auto &b) {
    return a.neff.real() > b.neff.real();
  });
}
} // namespace

TEST_CASE("modal_2d: rectangular waveguide (PEC)", "[modal_2d]") {
  // a = 2, b = 1.3, wl = 1: neff = sqrt(1 - (m wl/2a)^2 - (n wl/2b)^2)
  constexpr std::array<double, 7> ref_neff = {
      0.9682458365518543, // TE10
      0.9230769230769231, // TE01
      0.8885780809344556, // TE11
      0.8885780809344556, // TM11
      0.8660254037844386, // TE20
      0.7759323462243083, // TE21
      0.7759323462243083  // TM21
  };
  constexpr double tol{1e-8};

  const int nthreads = GENERATE(1, 4);
  auto data = ReadJson("data/modal_2d_rect_wg.json");
  data["n_threads"] = nthreads;
  const std::string name = "rect_wg_nt" + std::to_string(nthreads);
  INFO("n_threads = " << nthreads);

  auto res = RunModal2D(data, name);
  REQUIRE(res.size() == ref_neff.size());
  SortNeff(res);
  for (int i = 0; i < ref_neff.size(); i++) {
    INFO("mode " << i << " neff = " << res[i].neff);
    CHECK_THAT(res[i].neff.real(), WithinAbs(ref_neff[i], tol));
    CHECK_THAT(res[i].neff.imag(), WithinAbs(0, tol));
  }
}

TEST_CASE("modal_2d: step-index fiber (HE11)", "[modal_2d]") {
  // a = 8, n_core = 1.4457, n_clad = 1.4378, wl = 1.55
  constexpr double ref_he11{1.4443994454069193};
  constexpr double tol{1e-5};

  const auto data = ReadJson("data/modal_2d_stepfiber.json");
  auto res = RunModal2D(data, "stepfiber");
  REQUIRE(res.size() >= 2);
  SortNeff(res);
  // HE11 is doubly degenerate: the two modes with largest neff
  for (int i = 0; i < 2; i++) {
    INFO("mode " << i << " neff = " << res[i].neff);
    CHECK_THAT(res[i].neff.real(), WithinAbs(ref_he11, tol));
    CHECK_THAT(res[i].neff.imag(), WithinAbs(0, tol));
  }
}
