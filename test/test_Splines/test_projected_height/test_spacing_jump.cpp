// Uniform depth h with a jump in particle spacing (factor 5) compensated by a
// jump in particle mass, as in a plateau obtained from equal initial spacing
// with different depths. Is the depth reconstructed with height_from_grid
// (grid mass / M_i) flat, for any position of the jump relative to the knots?
// Particle domains tile the x axis (each particle at the centre of its domain).
//
// Build (from quadgrid/test_Splines):
//   g++ -std=c++20 -O3 -I../include -I../tutorial/json/single_include/nlohmann \
//       test_spacing_jump.cpp ../src/particles.cpp -o test_spacing_jump
// Run:
//   ./test_spacing_jump

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "particles.h"
#include "quadgrid_cpp.h"

int
main ()
{
  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  const double rho = 1000.0, h = 2.539, dy = 0.5;
  const double sL = 0.197, sR = sL / 5.0;  // spacing left / right of the jump

  nlohmann::json j;
  j["nx"] = 70; j["ny"] = 5; j["hx"] = 1.0; j["hy"] = 2.0;
  j["px"] = 2;  j["py"] = 2; j["rx"] = 1;   j["ry"] = 1;
  quadgrid_t<std::vector<double>> grid (j);

  std::cout << std::setprecision (5) << std::fixed
            << "jump position | max |hp/h - 1| within 3 m of the jump | same, equal spacing sL everywhere\n";
  for (int k = 0; k <= 10; ++k) {
    const double xj = 40.0 + 0.1 * k;  // position of the jump inside cell [40, 41]
    double dev[2];
    for (int equal = 0; equal < 2; ++equal) {
      std::vector<double> x, y, M;
      const double sr = equal ? sL : sR;
      for (double xc = xj - sL / 2; xc > 0.0; xc -= sL)
        for (int r = 0; r < 20; ++r) { x.push_back (xc); y.push_back (dy / 2 + r * dy); M.push_back (rho * h * sL * dy); }
      for (double xc = xj + sr / 2; xc < 70.0; xc += sr)
        for (int r = 0; r < 20; ++r) { x.push_back (xc); y.push_back (dy / 2 + r * dy); M.push_back (rho * h * sr * dy); }
      const idx_t np = x.size ();
      particles_t p (np, {"label"}, {"Mp", "hp"}, grid, x, y);
      p.dprops["Mp"] = M;
      p.build_mass ();
      std::map<std::string, std::vector<double>> vars{
        {"hv", std::vector<double> (grid.num_global_nodes (), 0.0)}};
      p.p2g (vars, {"Mp"}, {"hv"}, true);
      for (auto & v : vars["hv"]) v /= rho;
      p.g2p (vars, {"hv"}, {"hp"});
      double m = 0.0;
      for (idx_t ip = 0; ip < np; ++ip)
        if (std::abs (x[ip] - xj) < 3.0 && y[ip] > 4.0 && y[ip] < 6.0)
          m = std::max (m, std::abs (p.dprops["hp"][ip] / h - 1.0));
      dev[equal] = m;
    }
    std::cout << "   " << std::setw (6) << xj << "     | " << std::setw (9) << dev[0]
              << "                              | " << std::setw (9) << dev[1] << "\n";
  }
  return 0;
}
