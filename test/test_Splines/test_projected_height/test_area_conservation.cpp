// Total particle area after one depth reconstruction, on the initial state of
// the wet-wet dam break (h = 5 for x < 35, h = 1 for x > 35, same Vp for all
// particles, as in sim_wet_wet_gr2_ppcx10_2), with the version of
// optim_par_corr_7.cpp:
//   height_from_grid_area: hv_i = sum N_i Vp / sum N_i Ap, hp = sum_i N_i hv_i,
//                          Ap = Vp / hp            (expected: area decreases)
// The reconstruction is applied repeatedly (n_rep times, particles at rest)
// to show the cumulative effect.
//
// Build (from quadgrid/test_Splines):
//   g++ -std=c++20 -O3 -I../include -I../tutorial/json/single_include/nlohmann \
//       test_area_conservation.cpp ../src/particles.cpp -o test_area_conservation
// Run:
//   ./test_area_conservation [p r n_rep]

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>

#include "particles.h"
#include "quadgrid_cpp.h"

int
main (int argc, char *argv[])
{
  using idx_t = quadgrid_t<std::vector<double>>::idx_t;

  const int p     = argc > 2 ? std::atoi (argv[1]) : 2;
  const int r     = argc > 2 ? std::atoi (argv[2]) : 1;
  const int n_rep = argc > 3 ? std::atoi (argv[3]) : 100;

  const double hx = 0.5, hy = 0.5, hL = 5.0, hR = 1.0, x0 = 35.0;
  const idx_t nx = 140, ny = 20;
  const double DX1 = 0.05, DX2 = 0.25, DY = 0.25;
  const idx_t ncolL = 700, ncolR = 140, nrow = 40;

  nlohmann::json j;
  j["nx"] = nx; j["ny"] = ny; j["hx"] = hx; j["hy"] = hy;
  j["px"] = p;  j["py"] = p;  j["rx"] = r;  j["ry"] = r;
  quadgrid_t<std::vector<double>> grid (j);

  std::vector<double> x, y, Ap0;
  for (idx_t c = 0; c < ncolL; ++c)
    for (idx_t k = 0; k < nrow; ++k) {
      x.push_back (DX1 / 2 + c * DX1); y.push_back (DY / 2 + k * DY);
      Ap0.push_back (DX1 * DY);
    }
  for (idx_t c = 0; c < ncolR; ++c)
    for (idx_t k = 0; k < nrow; ++k) {
      x.push_back (x0 + DX2 / 2 + c * DX2); y.push_back (DY / 2 + k * DY);
      Ap0.push_back (DX2 * DY);
    }
  const idx_t np = x.size ();
  const double Vp = hL * DX1 * DY;  // = hR * DX2 * DY

  particles_t ptcls (np, {"label"}, {"Vp", "Ap", "hp"}, grid, x, y);
  ptcls.dprops["Vp"].assign (np, Vp);

  const idx_t nn = grid.num_global_nodes ();
  std::map<std::string, std::vector<double>> vars{
    {"Vv", std::vector<double> (nn)}, {"Av", std::vector<double> (nn)},
    {"hv", std::vector<double> (nn)}};

  auto & Ap = ptcls.dprops["Ap"];
  auto & hp = ptcls.dprops["hp"];
  auto total = [&] () { return std::accumulate (Ap.begin (), Ap.end (), 0.0); };

  auto zero = [&] () { for (auto & v : vars) v.second.assign (nn, 0.0); };

  auto area_version = [&] () {          // height_from_grid_area
    zero ();
    ptcls.p2g (vars, {"Vp", "Ap"}, {"Vv", "Av"});
    for (idx_t i = 0; i < nn; ++i)
      vars["hv"][i] = vars["Av"][i] > 1e-10 ? vars["Vv"][i] / vars["Av"][i] : 0.0;
    hp.assign (np, 0.0);
    ptcls.g2p (vars, {"hv"}, {"hp"});
    for (idx_t ip = 0; ip < np; ++ip) Ap[ip] = Vp / hp[ip];
  };

  std::cout << std::setprecision (10) << std::fixed
            << "p = " << p << ", r = " << r << ", domain area = " << nx * hx * ny * hy << "\n";
  Ap = Ap0;
  std::cout << "\nheight_from_grid_area\n  initial total area   " << total () << "\n";
  area_version ();
  std::cout << "  after 1 application  " << total () << "\n";
  for (int k = 1; k < n_rep; ++k) area_version ();
  std::cout << "  after " << n_rep << " applications " << total () << "\n";
  return 0;
}
