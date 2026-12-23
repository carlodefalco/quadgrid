#include <json.hpp>
#include <quadgrid_cpp.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

/// Check the partition of unity of the spline basis and the
/// property that follows from it by differentiation:
///
///   sum_i N_i (x) = 1,   sum_i grad N_i (x) = 0
///
/// for every point x of every cell. In each cell only the
/// nodes_per_cell functions returned by shp/shg are nonzero,
/// so the sums run over those.
///
/// Points are sampled in [x0, x0 + hx) x [y0, y0 + hy), consistently
/// with init_particle_mesh, which assigns a particle at x = x0 + hx
/// to the next cell. The left and bottom edges are included.

struct config_t {
  int px, py, rx, ry;
};

int
main () {

  using grid_t = quadgrid_t<std::vector<double>>;
  using idx_t = grid_t::idx_t;

  constexpr idx_t nx = 6, ny = 5;
  constexpr double hx = 0.3, hy = 0.2;
  constexpr int points_per_cell = 50;
  constexpr double tol = 1.e-12;

  const std::vector<config_t> configs = {
    {1, 1, 0, 0}, {2, 2, 1, 1}, {2, 2, 0, 0},
    {3, 3, 2, 2}, {3, 3, 1, 1}, {3, 2, 2, 1}
  };

  std::mt19937 gen (42);
  std::uniform_real_distribution<double> unif (0.0, 1.0);

  bool all_passed = true;
  std::cout << std::scientific << std::setprecision (3);
  std::cout << "grid: nx = " << nx << ", ny = " << ny
            << ", hx = " << hx << ", hy = " << hy << "\n"
            << "errors: |sum N_i - 1|, |sum dN_i/dx| * hx, |sum dN_i/dy| * hy\n"
            << "max|dN/d.|*h shows that the single gradients are not trivially zero\n\n";

  for (auto const & cf : configs) {

    nlohmann::json j = {{"nx", nx}, {"ny", ny}, {"hx", hx}, {"hy", hy},
                        {"px", cf.px}, {"py", cf.py}, {"rx", cf.rx}, {"ry", cf.ry}};
    grid_t qg (j);

    double err_shp = 0.0, err_gx = 0.0, err_gy = 0.0;
    double max_gx = 0.0, max_gy = 0.0;

    for (idx_t c = 0; c < qg.num_cols (); ++c)
      for (idx_t r = 0; r < qg.num_rows (); ++r) {

        auto const & cell = qg[qg.sub2gind (r, c)];
        const double x0 = c * hx, y0 = r * hy;

        for (int ipt = 0; ipt < points_per_cell; ++ipt) {

          // first three points lie on the bottom-left corner,
          // the left edge and the bottom edge of the cell
          const double xi  = (ipt == 0 || ipt == 1) ? 0.0 : unif (gen);
          const double eta = (ipt == 0 || ipt == 2) ? 0.0 : unif (gen);
          const double xx = x0 + xi * hx, yy = y0 + eta * hy;

          double sum_shp = 0.0, sum_gx = 0.0, sum_gy = 0.0;
          for (idx_t inode = 0; inode < qg.nodes_per_cell (); ++inode) {
            const double gx = cell.shg (xx, yy, 0, inode);
            const double gy = cell.shg (xx, yy, 1, inode);
            sum_shp += cell.shp (xx, yy, inode);
            sum_gx += gx;
            sum_gy += gy;
            max_gx = std::max (max_gx, std::abs (gx) * hx);
            max_gy = std::max (max_gy, std::abs (gy) * hy);
          }

          err_shp = std::max (err_shp, std::abs (sum_shp - 1.0));
          err_gx = std::max (err_gx, std::abs (sum_gx) * hx);
          err_gy = std::max (err_gy, std::abs (sum_gy) * hy);
        }
      }

    const bool passed = err_shp < tol && err_gx < tol && err_gy < tol;
    all_passed = all_passed && passed;

    std::cout << "px = " << cf.px << " py = " << cf.py
              << " rx = " << cf.rx << " ry = " << cf.ry
              << " | sum N: " << err_shp
              << " sum dN/dx: " << err_gx
              << " sum dN/dy: " << err_gy
              << " | max|dN/dx|*hx: " << max_gx
              << " max|dN/dy|*hy: " << max_gy
              << " | " << (passed ? "PASS" : "FAIL") << "\n";
  }

  std::cout << "\n" << (all_passed ? "ALL PASSED" : "SOME FAILED")
            << " (tol = " << tol << ")\n";
  return all_passed ? 0 : 1;
}
