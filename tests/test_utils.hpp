/**
   test_utils.hpp

   Helpers for the wgma regression tests: the tests run the executables
   (modal_2d, meta_surf_2d) with a .json input and check their output files.
***/
#ifndef _WGMA_TEST_UTILS_HPP_
#define _WGMA_TEST_UTILS_HPP_

#include <nlohmann/json.hpp>

#include <algorithm>
#include <complex>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace wgma_test {

using json = nlohmann::json;
using cplx = std::complex<double>;

inline json ReadJson(const std::string &filename) {
  std::ifstream f(filename);
  if (!f.good()) {
    throw std::runtime_error("could not open " + filename);
  }
  return json::parse(f);
}

inline void WriteJson(const json &data, const std::string &filename) {
  std::ofstream f(filename);
  f << data.dump(2);
}

//! Runs exe with the given .json file, redirecting the output to logfile
inline int RunExecutable(const std::string &exe, const std::string &jsonfile,
                         const std::string &logfile) {
  const std::string cmd =
      "\"" + exe + "\" \"" + jsonfile + "\" > \"" + logfile + "\" 2>&1";
  return std::system(cmd.c_str());
}

//! Removes a file if it exists (outputs that the executables append to)
inline void RemoveIfExists(const std::string &filename) {
  std::error_code ec;
  std::filesystem::remove(filename, ec);
}

inline std::vector<std::string> SplitLine(const std::string &line,
                                          const char sep = ',') {
  std::vector<std::string> tokens;
  std::stringstream ss(line);
  std::string tok;
  while (std::getline(ss, tok, sep)) {
    tokens.push_back(tok);
  }
  return tokens;
}

//! Parses complex numbers written as "a+bj" or "a-bj"
inline cplx ParseComplex(std::string s) {
  s.erase(std::remove_if(s.begin(), s.end(), ::isspace), s.end());
  if (!s.empty() && s.back() == 'j') {
    s.pop_back();
  } else {
    return {std::stod(s), 0};
  }
  // sign of the imaginary part: last +/- not at the beginning and not
  // part of an exponent
  for (auto i = s.size() - 1; i > 0; i--) {
    if ((s[i] == '+' || s[i] == '-') && s[i - 1] != 'e' && s[i - 1] != 'E') {
      return {std::stod(s.substr(0, i)), std::stod(s.substr(i))};
    }
  }
  throw std::runtime_error("could not parse complex number " + s);
}

//! One line of <prefix>_neff.csv (modal_2d)
struct NeffEntry {
  double wl;
  int mode;
  cplx neff;
};

inline std::vector<NeffEntry> ReadNeffCsv(const std::string &filename) {
  std::ifstream f(filename);
  if (!f.good()) {
    throw std::runtime_error("could not open " + filename);
  }
  std::vector<NeffEntry> res;
  std::string line;
  std::getline(f, line); // header
  while (std::getline(f, line)) {
    if (line.empty()) {
      continue;
    }
    const auto tk = SplitLine(line);
    if (tk.size() != 4) {
      throw std::runtime_error("invalid line in " + filename + ": " + line);
    }
    res.push_back({std::stod(tk[0]), std::stoi(tk[1]),
                   cplx(std::stod(tk[2]), std::stod(tk[3]))});
  }
  return res;
}

//! One line of <prefix>_reflection.csv (meta_surf_2d), single source mode
struct SParams {
  double wl;
  cplx s11;
  cplx s21;
  double residual;
};

inline std::vector<SParams> ReadReflectionCsv(const std::string &filename) {
  std::ifstream f(filename);
  if (!f.good()) {
    throw std::runtime_error("could not open " + filename);
  }
  std::vector<SParams> res;
  std::string line;
  while (std::getline(f, line)) {
    if (line.empty()) {
      continue;
    }
    // wl, s11, s21, residual
    const auto tk = SplitLine(line);
    if (tk.size() != 4) {
      throw std::runtime_error("invalid line in " + filename + ": " + line);
    }
    res.push_back({std::stod(tk[0]), ParseComplex(tk[1]), ParseComplex(tk[2]),
                   std::stod(tk[3])});
  }
  return res;
}

} // namespace wgma_test

#endif
