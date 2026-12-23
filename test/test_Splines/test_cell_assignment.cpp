#include <json.hpp>
#include <particles.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <vector>

/// Test of the particle -> cell assignment for particles on or very
/// close to a knot (cell edge).
///
/// The problem being tested:
///   the basis functions use half-open intervals [t_c, t_{c+1}), so a
///   point exactly on the knot t_c belongs to cell c. The knots are
///   computed as c * h (Init_knot_vector). The cell of a particle used
///   to be computed as floor (x / h) only: when h is not exactly
///   representable in binary (0.3, 0.1, ...) rounding in x / h can give
///   c - 1 for a point on t_c, or c for a point a few ulps below t_c.
///   The particle is then evaluated with the functions of the wrong
///   cell. Values are still right (the missing function is 0 there),
///   but for regularity r = 0 the missing function has a nonzero
///   derivative at the knot, so the gradients are wrong
///   (e.g. sum_g grad N_g != 0).
///   init_particle_mesh and ptcl_to_grd_update_t now correct the
///   floor guess by comparing x with the knots.
///
/// Particles: for every interior knot in x (and in y), the knot itself
/// and the points up to 4 ulps below and above it (std::nextafter);
/// the other coordinate is random inside the domain. Points exactly on
/// the right / top domain boundary are not used (see test_p2gd_g2pd.cpp).
///
/// Checks, for each particle:
///   (a) assignment: the cell (r, c) stored in ptcl_to_grd satisfies
///       t_c <= x < t_{c+1} and s_r <= y < s_{r+1}, where t and s are
///       read from the grid's knot vectors (the values onebasisfun
///       compares with);
///   (b) the same mapping is produced by update_ptcl_to_grd, which
///       uses the functor ptcl_to_grd_update_t;
///   (c) consequences: g2p of the constant field 1 gives 1 (partition
///       of unity) and g2pd of the same field gives a zero gradient.
///       (c) fails for r = 0 if (a) fails; for r >= 1 a wrong cell
///       does not change these results (see the discussion in the
///       comments of test_shg.cpp), but (a) still detects it.

using grid_t = quadgrid_t<std::vector<double>>;
using idx_t = grid_t::idx_t;
using vars_t = std::map<std::string, std::vector<double>>;

//! Degree and regularity in each direction.
struct config_t {
  int px, py, rx, ry;
};

//! Results for one configuration.
struct result_t {
  idx_t wrong_cell = 0;     // (a) particles assigned to a cell that does not contain them
  idx_t wrong_update = 0;   // (b) particles where update_ptcl_to_grd differs
  double err_value = 0.0;   // (c) max |g2p (1) - 1|
  double err_grad = 0.0;    // (c) max |g2pd (1)| * h
};


//! @brief Knot at the left (or bottom) edge of cell c.

//! cell2span (c, p, r) is the index of the last copy of break c in the
//! open knot vector, i.e. the knot where the span of cell c starts.
//! It also works for c = number of cells (end of the domain).
double
cell_knot (std::vector<double> const & knots, idx_t c, idx_t p, idx_t r) {
  return knots[grid_t::cell2span (c, p, r)];
}


result_t
run_test (grid_t const & qg, std::vector<double> const & xs,
          std::vector<double> const & ys) {

  const idx_t np = xs.size ();
  const idx_t ndof = qg.num_global_nodes ();

  // the constructor calls init_particle_mesh (the corrected one)
  particles_t p (np, {}, {"one_p", "dx", "dy"}, qg, xs, ys);

  result_t res;

  // ---- (a) assignment consistent with the knots ----
  for (idx_t ip = 0; ip < np; ++ip) {
    const idx_t c = qg.gind2col (p.ptcl_to_grd[ip]);
    const idx_t r = qg.gind2row (p.ptcl_to_grd[ip]);
    const bool in_x = cell_knot (qg.knot_vector_x (), c, qg.px (), qg.rx ()) <= xs[ip]
      && xs[ip] < cell_knot (qg.knot_vector_x (), c + 1, qg.px (), qg.rx ());
    const bool in_y = cell_knot (qg.knot_vector_y (), r, qg.py (), qg.ry ()) <= ys[ip]
      && ys[ip] < cell_knot (qg.knot_vector_y (), r + 1, qg.py (), qg.ry ());
    if (! (in_x && in_y))
      ++res.wrong_cell;
  }

  // ---- (b) update_ptcl_to_grd gives the same mapping ----
  const std::vector<idx_t> from_init = p.ptcl_to_grd;
  p.ptcl_to_grd.assign (np, -1);
  p.update_ptcl_to_grd ();
  for (idx_t ip = 0; ip < np; ++ip)
    if (p.ptcl_to_grd[ip] != from_init[ip])
      ++res.wrong_update;
  // restore the mapping of init_particle_mesh for the checks below
  p.ptcl_to_grd = from_init;

  // ---- (c) partition of unity and zero gradient of a constant ----
  vars_t vars;
  vars["one"].assign (ndof, 1.0);
  // outputs are accumulated (+=) by g2p / g2pd: they start from 0
  // because the constructor initialises all properties to 0
  p.g2p (vars, {"one"}, {"one_p"});
  p.g2pd (vars, {"one"}, {"dx"}, {"dy"});
  for (idx_t ip = 0; ip < np; ++ip) {
    res.err_value = std::max (res.err_value, std::abs (p.dp ("one_p", ip) - 1.0));
    // gradients scale as 1/h: multiplied by h, as in the other tests
    res.err_grad = std::max ({res.err_grad,
                              std::abs (p.dp ("dx", ip)) * qg.hx (),
                              std::abs (p.dp ("dy", ip)) * qg.hy ()});
  }

  return res;
}


int
main () {

  // h not exactly representable in binary in both directions, and
  // enough cells to reach knots where floor (x / h) fails: with
  // h = 0.3 the first one is c = 31, with h = 0.1 it is c = 43
  constexpr idx_t nx = 40, ny = 50;
  constexpr double hx = 0.3, hy = 0.1;
  constexpr double Lx = nx * hx, Ly = ny * hy;
  constexpr int ulps = 4;
  constexpr double tol = 1.e-12;

  // p = 1 (r = 0 is the maximum regularity) and r = 0 with p = 2 are
  // the cases where a wrong cell changes the gradients; maximum
  // regularity with p = 2, 3 checks that nothing else changes
  const std::vector<config_t> configs = {
    {1, 1, 0, 0}, {2, 2, 0, 0}, {2, 2, 1, 1}, {3, 3, 2, 2}
  };

  std::mt19937 gen (42);
  std::uniform_real_distribution<double> unif (0.0, 1.0);

  // ---- particles around the knots ----
  // knots computed as c * h, the same expression as Init_knot_vector
  std::vector<double> xs, ys;
  auto add_around = [&] (double knot, bool in_x) {
    // start "ulps" representable numbers below the knot and walk up
    double v = knot;
    for (int s = 0; s < ulps; ++s)
      v = std::nextafter (v, -1.e300);
    for (int s = -ulps; s <= ulps; ++s, v = std::nextafter (v, 1.e300)) {
      xs.push_back (in_x ? v : unif (gen) * Lx);
      ys.push_back (in_x ? unif (gen) * Ly : v);
    }
  };
  for (idx_t c = 1; c < nx; ++c)
    add_around (c * hx, true);
  for (idx_t r = 1; r < ny; ++r)
    add_around (r * hy, false);
  // left and bottom domain boundary (knot 0, only from the inside)
  xs.push_back (0.0); ys.push_back (unif (gen) * Ly);
  xs.push_back (unif (gen) * Lx); ys.push_back (0.0);

  bool all_passed = true;
  std::cout << std::scientific << std::setprecision (3);
  std::cout << "grid: nx = " << nx << ", ny = " << ny
            << ", hx = " << hx << ", hy = " << hy
            << " | " << xs.size () << " particles on / around knots (+-"
            << ulps << " ulps)\n"
            << "(a) particles in a cell that does not contain them\n"
            << "(b) particles where update_ptcl_to_grd differs from init_particle_mesh\n"
            << "(c) max |g2p (1) - 1| and max |g2pd (1)| * h  (tol = " << tol << ")\n\n";

  for (auto const & cf : configs) {

    nlohmann::json j = {{"nx", nx}, {"ny", ny}, {"hx", hx}, {"hy", hy},
                        {"px", cf.px}, {"py", cf.py}, {"rx", cf.rx}, {"ry", cf.ry}};
    grid_t qg (j);

    const result_t res = run_test (qg, xs, ys);
    const bool passed = res.wrong_cell == 0 && res.wrong_update == 0
      && res.err_value < tol && res.err_grad < tol;
    all_passed = all_passed && passed;

    std::cout << "px = " << cf.px << " py = " << cf.py
              << " rx = " << cf.rx << " ry = " << cf.ry
              << " | (a) " << res.wrong_cell
              << " | (b) " << res.wrong_update
              << " | (c) value " << res.err_value
              << " gradient " << res.err_grad
              << " | " << (passed ? "PASS" : "FAIL") << "\n";
  }

  std::cout << "\n" << (all_passed ? "ALL PASSED" : "SOME FAILED") << "\n";
  return all_passed ? 0 : 1;
}
