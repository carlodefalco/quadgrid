// Depth reconstructed from the grid mass (optim_par_corr_7.cpp) near the
// walls y = 0 and y = Ly, for a uniform state h = h0 at rest:
//   hv_i = sum_p N_i(x_p) Mp / (rho * M_i),   hp = sum_i N_i(x_p) hv_i
// With the exact integral, hv_i = h0 for every dof. With particle
// quadrature (midpoint rule, 2 particles per cell in y as in the run
// sim_wet_wet_gr2_ppcx10_2) the boundary dofs get a systematic error.
//
// Build (from quadgrid/test_Splines):
//   g++ -std=c++20 -O3 -I../include -I../tutorial/json/single_include/nlohmann \
//       test_wall_height.cpp ../src/particles.cpp -o test_wall_height
// Run:
//   ./test_wall_height [p r ppc_y]

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "particles.h"
#include "quadgrid_cpp.h"

int
main (int argc, char *argv[])
{
  using idx_t = quadgrid_t<std::vector<double>>::idx_t;

  const int p    = argc > 2 ? std::atoi (argv[1]) : 2;
  const int r    = argc > 2 ? std::atoi (argv[2]) : 1;
  const int ppcy = argc > 3 ? std::atoi (argv[3]) : 2;

  const double hx = 0.5, hy = 0.5, rho = 1000.0, h0 = 5.0;
  const idx_t nx = 140, ny = 20;
  const int ppcx = 10;
  const double DX = hx / ppcx, DY = hy / ppcy;

  nlohmann::json j;
  j["nx"] = nx; j["ny"] = ny; j["hx"] = hx; j["hy"] = hy;
  j["px"] = p;  j["py"] = p;  j["rx"] = r;  j["ry"] = r;
  quadgrid_t<std::vector<double>> grid (j);

  // uniform particles over the whole domain, label = col * nrow + row
  const idx_t ncol = nx * ppcx, nrow = ny * ppcy;
  std::vector<double> x, y;
  for (idx_t c = 0; c < ncol; ++c)
    for (idx_t k = 0; k < nrow; ++k) {
      x.push_back (DX / 2 + c * DX);
      y.push_back (DY / 2 + k * DY);
    }
  const idx_t np = x.size ();

  particles_t ptcls (np, {"label"}, {"Mp", "hp"}, grid, x, y);
  for (idx_t ip = 0; ip < np; ++ip)
    ptcls.dp ("Mp", ip) = rho * h0 * DX * DY;
  ptcls.build_mass ();

  std::map<std::string, std::vector<double>> vars{
    {"hv", std::vector<double> (grid.num_global_nodes (), 0.0)}};

  // same steps as height_from_grid in optim_par_corr_7.cpp
  ptcls.p2g (vars, {"Mp"}, {"hv"}, true);
  for (auto & v : vars["hv"]) v /= rho;
  ptcls.g2p (vars, {"hv"}, {"hp"});

  const idx_t ndy = grid.num_dof_y ();
  const idx_t jx = grid.num_dof_x () / 2;  // a dof column far from x walls
  const auto & ky = grid.knot_vector_y ();

  std::cout << std::setprecision (5) << std::fixed;
  std::cout << "p = " << p << ", r = " << r << ", particles per cell in y = " << ppcy
            << ", h0 = " << h0 << "\n\nDof rows in y (bottom wall, then top wall)\n"
            << "  row  support          M_i       hv_i      hv_i/h0 - 1\n";
  auto print_dof = [&] (idx_t k) {
    const idx_t gi = quadgrid_t<std::vector<double>>::sub2gind (k, jx, ndy);
    std::cout << std::setw (5) << k << "  [" << std::setw (5) << ky[k] << ", "
              << std::setw (6) << ky[k + grid.py () + 1] << "]  "
              << std::setw (8) << ptcls.M[gi] << "  " << std::setw (8) << vars["hv"][gi]
              << "  " << std::setw (9) << vars["hv"][gi] / h0 - 1.0 << "\n";
  };
  for (idx_t k = 0; k < 5; ++k) print_dof (k);
  std::cout << "  ...\n";
  for (idx_t k = ndy - 5; k < ndy; ++k) print_dof (k);

  std::cout << "\nParticle rows (column " << ncol / 2 << ")\n"
            << "  row    y         hp        hp/h0 - 1\n";
  const idx_t c = ncol / 2;
  auto print_row = [&] (idx_t k) {
    const idx_t ip = c * nrow + k;
    std::cout << std::setw (5) << k << "  " << std::setw (7) << ptcls.y[ip] << "  "
              << std::setw (8) << ptcls.dp ("hp", ip) << "  "
              << std::setw (9) << ptcls.dp ("hp", ip) / h0 - 1.0 << "\n";
  };
  for (idx_t k = 0; k < 6; ++k) print_row (k);
  std::cout << "  ...\n";
  for (idx_t k = nrow - 6; k < nrow; ++k) print_row (k);
  return 0;
}
