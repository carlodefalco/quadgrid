// Are the plateau wiggles of the wet-wet run with height_from_grid (depth =
// grid mass / M_i, no blend) caused by the particle quadrature of the mass?
//
// Reads one csv snapshot of the run, recomputes the projected depth with the
// real library
//   hv_i = sum_p N_i(x_p) Mp / (rho * M_i),  hp = sum_i N_i(x_p) hv_i
// (1) with the actual positions (must reproduce the csv hp: sanity check),
// (2) with the positions of the columns inside [xa, xb] replaced by a
//     uniform spacing between the first and the last of those columns
//     (same particles, same order, same masses).
// If the wiggles disappear in (2), they come from the irregular spacing read
// by the quadrature.
//
// Layout of the run (dambreak wet-wet, hx = 1, hy = 2, p = 2, r = 1):
//   350 left columns (labels col*20 + row), 70 right columns
//   (labels 7000 + col*20 + row), 20 rows; global column index 0..419.
//
// Build (from quadgrid/test_Splines):
//   g++ -std=c++20 -O3 -I../include -I../tutorial/json/single_include/nlohmann \
//       test_quadrature_wiggles.cpp ../src/particles.cpp -o test_quadrature_wiggles
// Run:
//   ./test_quadrature_wiggles <csv> <xa> <xb>

#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "particles.h"
#include "quadgrid_cpp.h"

int
main (int argc, char *argv[])
{
  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  if (argc < 4) {
    std::cerr << "usage: " << argv[0] << " <csv> <xa> <xb>\n";
    return 1;
  }
  const std::string fname = argv[1];
  const double xa = std::atof (argv[2]), xb = std::atof (argv[3]);

  const idx_t nL = 350, nR = 70, nrow = 20, ncol = nL + nR;
  const double rho = 1000.0, hm = 2.5394;  // Stoker intermediate depth

  // ---- read csv: x, y, Mp, hp, label
  std::ifstream is (fname);
  std::string line;
  std::getline (is, line);
  std::vector<std::string> hdr;
  {
    std::stringstream ss (line);
    std::string tok;
    while (std::getline (ss, tok, ',')) {
      tok.erase (std::remove_if (tok.begin (), tok.end (),
                                 [] (char c) { return c == '"' || c == ' '; }), tok.end ());
      hdr.push_back (tok);
    }
  }
  auto col_of = [&] (const std::string & n) {
    return std::find (hdr.begin (), hdr.end (), n) - hdr.begin ();
  };
  const auto ix = col_of ("x"), iy = col_of ("y"), iM = col_of ("Mp"),
    ih = col_of ("hp"), il = col_of ("label");

  const idx_t np = ncol * nrow;
  std::vector<double> x (np), y (np), Mp (np), hcsv (np);
  idx_t nread = 0;
  while (std::getline (is, line)) {
    std::stringstream ss (line);
    std::string tok;
    std::vector<double> v;
    while (std::getline (ss, tok, ',')) v.push_back (std::atof (tok.c_str ()));
    const idx_t l = static_cast<idx_t> (v[il]);
    x[l] = v[ix]; y[l] = v[iy]; Mp[l] = v[iM]; hcsv[l] = v[ih];
    ++nread;
  }
  if (nread != np) { std::cerr << "read " << nread << " particles, expected " << np << "\n"; return 1; }

  // global column index -> first label of the column
  auto first_label = [&] (idx_t c) { return c < nL ? c * nrow : nL * nrow + (c - nL) * nrow; };

  // ---- grid as in the run
  nlohmann::json j;
  j["nx"] = 70; j["ny"] = 5; j["hx"] = 1.0; j["hy"] = 2.0;
  j["px"] = 2;  j["py"] = 2; j["rx"] = 1;   j["ry"] = 1;
  quadgrid_t<std::vector<double>> grid (j);

  auto projected_depth = [&] (const std::vector<double> & xx) {
    particles_t p (np, {"label"}, {"Mp", "hp"}, grid, xx, y);
    p.dprops["Mp"] = Mp;
    p.build_mass ();
    std::map<std::string, std::vector<double>> vars{
      {"hv", std::vector<double> (grid.num_global_nodes (), 0.0)}};
    p.p2g (vars, {"Mp"}, {"hv"}, true);
    for (auto & v : vars["hv"]) v /= rho;
    p.g2p (vars, {"hv"}, {"hp"});
    return p.dprops["hp"];
  };

  // ---- (1) actual positions
  const auto h_act = projected_depth (x);
  double maxdiff = 0.0;
  for (idx_t l = 0; l < np; ++l) maxdiff = std::max (maxdiff, std::abs (h_act[l] - hcsv[l]));

  // ---- (2) regularized positions inside [xa, xb]
  const idx_t row_mid = nrow / 2;
  idx_t ca = -1, cb = -1;
  for (idx_t c = 0; c < ncol; ++c) {
    const double xc = x[first_label (c) + row_mid];
    if (xc >= xa && ca < 0) ca = c;
    if (xc <= xb) cb = c;
  }
  std::vector<double> xreg = x;
  const double x0c = x[first_label (ca) + row_mid], x1c = x[first_label (cb) + row_mid];
  for (idx_t c = ca; c <= cb; ++c)
    for (idx_t k = 0; k < nrow; ++k)
      xreg[first_label (c) + k] = x0c + (x1c - x0c) * double (c - ca) / double (cb - ca);
  const auto h_reg = projected_depth (xreg);

  std::cout << std::setprecision (4) << std::fixed
            << fname << "\n  sanity: max |hp(recomputed, actual x) - hp(csv)| = "
            << std::scientific << maxdiff << std::fixed << "\n"
            << "  regularized columns " << ca << " .. " << cb << " (x " << x0c << " .. " << x1c
            << "), uniform spacing " << (x1c - x0c) / (cb - ca) << "\n\n"
            << "  col     x_act    spacing   hp_act   hp_act-hm | x_reg    hp_reg   hp_reg-hm\n";
  double ma = 0, mr = 0, sa = 0, sr = 0; idx_t n = 0;
  for (idx_t c = ca; c <= cb; ++c) {
    const idx_t l = first_label (c) + row_mid;
    const double sp = c < cb ? x[first_label (c + 1) + row_mid] - x[l] : 0.0;
    std::cout << "  " << std::setw (3) << c << "  " << std::setw (8) << x[l] << "  " << std::setw (7) << sp
              << "  " << std::setw (7) << h_act[l] << "  " << std::setw (+8) << h_act[l] - hm
              << "  | " << std::setw (7) << xreg[l] << "  " << std::setw (7) << h_reg[l]
              << "  " << std::setw (8) << h_reg[l] - hm << "\n";
    // statistics away from the window ends (2 m), where the regularized
    // spacing meets the actual one
    if (x[l] > x0c + 2.0 && x[l] < x1c - 2.0) {
      ma = std::max (ma, std::abs (h_act[l] - hm)); mr = std::max (mr, std::abs (h_reg[l] - hm));
      sa += (h_act[l] - hm) * (h_act[l] - hm); sr += (h_reg[l] - hm) * (h_reg[l] - hm); ++n;
    }
  }
  std::cout << "\n  inner window (2 m from the ends): max|hp-hm| actual " << ma << " regularized " << mr
            << " | rms actual " << std::sqrt (sa / n) << " regularized " << std::sqrt (sr / n) << "\n";
  return 0;
}
