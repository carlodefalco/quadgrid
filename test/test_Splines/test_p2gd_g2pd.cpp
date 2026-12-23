#include <json.hpp>
#include <particles.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <string>
#include <vector>

/// Correctness tests for particles_t::g2pd and particles_t::p2gd
/// with the spline basis.
///
/// Notation used in the comments:
///   N_g        basis function with global index g
///   w_g        coefficient of a grid field, w (x) = sum_g w_g N_g (x)
///   A_p        area of particle p (the `area` argument of p2gd)
///   sx_p, sy_p the two particle quantities that p2gd multiplies by
///              dN_g/dx and dN_g/dy (pxvarnames and pyvarnames)
///
/// What the two methods compute (see include/particles_imp.h):
///   g2pd:  (dx_p, dy_p) = sum_g w_g grad N_g (x_p)
///          i.e. the gradient of the grid field at the particles
///   p2gd:  F_g = sum_p (dN_g/dx (x_p) sx_p + dN_g/dy (x_p) sy_p) A_p
///          i.e. the internal forces on the grid when (sx, sy) is
///          a row of the stress tensor
///   NB: both ADD to their output, so outputs are zeroed before
///   every call, as the main program does.
///
/// TEST 1 (g2pd on known fields)
///   - constant field (w_g = 1 for all g): gradient must be 0;
///   - linear fields u = x and v = y, built with the Greville
///     coefficients (exact for B-splines, see test_shg.cpp), passed
///     in the SAME call as in the main program: the four outputs
///     (du/dx, du/dy, dv/dx, dv/dy) must form the identity matrix.
///     This checks the loop over variables and the order of the
///     pxvarnames / pyvarnames lists.
///
/// TEST 2 (p2gd: internal forces sum to zero)
///   Since sum_g grad N_g (x) = 0 at every point, for any particle
///   data sum_g F_g = 0 (action and reaction). Checked for both
///   force components, computed in one call as in the main program.
///
/// TEST 3 (p2gd is the transpose of g2pd: discrete virtual power)
///   For any grid velocity (wx, wy) and any particle stress s:
///     sum_g (wx_g Fx_g + wy_g Fy_g)                       (grid side)
///       = sum_p A_p (s11 dwx/dx + s12 dwx/dy
///                    + s21 dwy/dx + s22 dwy/dy)           (particle side)
///   where F comes from p2gd and the gradients from g2pd. This holds
///   only if p2gd uses exactly the same functions, cells and global
///   indices as g2pd. Random, non-symmetric s (s12 != s21) is used so
///   that a transposition between the two name lists is detected.
///   Together with test 1 (which validates g2pd on its own) this
///   validates p2gd completely, since a linear map is determined by
///   its transpose.
///
/// Every test is run on two sets of particles:
///   - "random": positions uniformly distributed over the domain;
///   - "edges":  positions exactly on cell corners and cell edges,
///               including the left and bottom domain boundary, plus
///               points just inside the right and top boundary. These
///               are the special cases: there the basis functions of
///               two cells meet and, for r = 0, the gradient jumps.
///               A particle on an edge belongs to the right / upper
///               cell (floor in init_particle_mesh) and the half-open
///               intervals of the basis functions agree with that.
///   Points exactly at x = nx * hx or y = ny * hy are NOT used: floor
///   would give a cell index nx (or ny), which does not exist.

using grid_t = quadgrid_t<std::vector<double>>;
using idx_t = grid_t::idx_t;
using vars_t = std::map<std::string, std::vector<double>>;

//! Degree and regularity in each direction.
struct config_t {
  int px, py, rx, ry;
};

//! Maximum errors of the three tests for one set of particles.
struct result_t {
  double err_const = 0.0;   // test 1: max |grad of constant field| * h
  double err_linear = 0.0;  // test 1: max |gradient - identity|
  double err_sum = 0.0;     // test 2: |sum_g F_g| / reference scale
  double err_dual = 0.0;    // test 3: |grid side - particle side| / reference scale
};


//! @brief Greville abscissa of the j-th B-spline of degree p
//! (same function as in test_shg.cpp).

//! xi*_j = (t_{j+1} + ... + t_{j+p}) / p, with t the knot vector.
//! With these coefficients sum_j xi*_j B_j (x) = x exactly.
double
greville (std::vector<double> const & knots, idx_t j, idx_t p) {
  double sum = 0.0;
  for (idx_t k = j + 1; k <= j + p; ++k)
    sum += knots[k];
  return sum / p;
}


//! @brief Run tests 1, 2 and 3 on the particles at positions (xs, ys).
result_t
run_tests (grid_t const & qg, std::vector<double> const & xs,
           std::vector<double> const & ys, std::mt19937 & gen) {

  const idx_t np = xs.size ();
  const idx_t ndof = qg.num_global_nodes ();
  const double hx = qg.hx (), hy = qg.hy ();

  // particle properties used by the tests: all created (and set to 0)
  // by the constructor, which also calls init_particle_mesh
  particles_t p (np, {},
                 {"c_dx", "c_dy",                     // test 1, constant field
                  "u_dx", "u_dy", "v_dx", "v_dy",     // test 1, linear fields
                  "s11", "s12", "s21", "s22", "A",    // tests 2 and 3, inputs
                  "wx_dx", "wx_dy", "wy_dx", "wy_dy"},// test 3, g2pd outputs
                 qg, xs, ys);

  // grid variables: one coefficient per global basis function, so the
  // size is num_global_nodes () and NOT (nx + 1) * (ny + 1), which is
  // smaller for p >= 2 and would make p2gd / g2pd go out of bounds
  vars_t vars;
  for (auto const & name : {"c", "u", "v", "Fx", "Fy", "wx", "wy"})
    vars[name].assign (ndof, 0.0);

  result_t res;

  // ------------------------------------------------------------------
  // TEST 1: g2pd on a constant field and on the linear fields x and y
  // ------------------------------------------------------------------

  // constant field: all coefficients equal to 1
  vars["c"].assign (ndof, 1.0);

  // linear fields: Greville coefficients, computed from the global
  // index g alone (numbering g = iy + num_dof_y * jx, as in sub2gind)
  for (idx_t g = 0; g < ndof; ++g) {
    const idx_t jx = g / qg.num_dof_y ();
    const idx_t iy = g % qg.num_dof_y ();
    vars["u"][g] = greville (qg.knot_vector_x (), jx, qg.px ());  // u = x
    vars["v"][g] = greville (qg.knot_vector_y (), iy, qg.py ());  // v = y
  }

  // initializer_list overload, as in the main program; two fields in
  // the same call, with the same layout as
  //   g2pd (vars, {"vvx","vvy"}, {"vpx_dx","vpy_dx"}, {"vpx_dy","vpy_dy"})
  p.g2pd (vars, {"c"}, {"c_dx"}, {"c_dy"});
  p.g2pd (vars, {"u", "v"}, {"u_dx", "v_dx"}, {"u_dy", "v_dy"});

  for (idx_t ip = 0; ip < np; ++ip) {
    // gradients scale as 1/h: multiplying by h gives an error
    // independent of the cell size (see test_shg.cpp)
    res.err_const = std::max ({res.err_const,
                               std::abs (p.dp ("c_dx", ip)) * hx,
                               std::abs (p.dp ("c_dy", ip)) * hy});

    // expected: du/dx = 1, du/dy = 0, dv/dx = 0, dv/dy = 1
    res.err_linear = std::max ({res.err_linear,
                                std::abs (p.dp ("u_dx", ip) - 1.0),
                                std::abs (p.dp ("u_dy", ip)),
                                std::abs (p.dp ("v_dx", ip)),
                                std::abs (p.dp ("v_dy", ip) - 1.0)});
  }

  // ------------------------------------------------------------------
  // Random data for tests 2 and 3
  // ------------------------------------------------------------------

  std::uniform_real_distribution<double> unif_sym (-1.0, 1.0);
  std::uniform_real_distribution<double> unif_area (0.1, 1.0);

  // random, non-symmetric stress (s12 != s21) and positive areas
  // of the order of a cell area
  for (idx_t ip = 0; ip < np; ++ip) {
    for (auto const & name : {"s11", "s12", "s21", "s22"})
      p.dp (name, ip) = unif_sym (gen);
    p.dp ("A", ip) = unif_area (gen) * hx * hy;
  }

  // random grid velocity field for test 3
  for (idx_t g = 0; g < ndof; ++g) {
    vars["wx"][g] = unif_sym (gen);
    vars["wy"][g] = unif_sym (gen);
  }

  // ------------------------------------------------------------------
  // TEST 2: internal forces from p2gd sum to zero
  // ------------------------------------------------------------------

  // same layout as the main program:
  //   p2gd (vars, {"F_11","F_21"}, {"F_12","F_22"}, "Vp", {"F_int_vx","F_int_vy"})
  // i.e. Fx_g = sum_p (dN_g/dx s11 + dN_g/dy s12) A_p
  //      Fy_g = sum_p (dN_g/dx s21 + dN_g/dy s22) A_p
  // (std::vector<std::string> overload here, to exercise both overloads)
  using names_t = std::vector<std::string>;
  vars["Fx"].assign (ndof, 0.0);
  vars["Fy"].assign (ndof, 0.0);
  p.p2gd (vars, names_t {"s11", "s21"}, names_t {"s12", "s22"},
          "A", names_t {"Fx", "Fy"});

  double sum_fx = 0.0, sum_fy = 0.0;
  for (idx_t g = 0; g < ndof; ++g) {
    sum_fx += vars["Fx"][g];
    sum_fy += vars["Fy"][g];
  }

  // reference scale: size of the single contributions that cancel,
  // |grad N| ~ 1/h times |s| times A, summed over the particles.
  // Dividing by it turns the sum into a relative error.
  double scale_sum = 0.0;
  for (idx_t ip = 0; ip < np; ++ip)
    scale_sum += p.dp ("A", ip)
      * (std::abs (p.dp ("s11", ip)) + std::abs (p.dp ("s12", ip))
         + std::abs (p.dp ("s21", ip)) + std::abs (p.dp ("s22", ip)))
      * (1.0 / hx + 1.0 / hy);

  res.err_sum = std::max (std::abs (sum_fx), std::abs (sum_fy)) / scale_sum;

  // ------------------------------------------------------------------
  // TEST 3: duality between p2gd and g2pd (discrete virtual power)
  // ------------------------------------------------------------------

  // gradient of the random grid velocity at the particles
  for (auto const & name : {"wx_dx", "wx_dy", "wy_dx", "wy_dy"})
    p.dprops.at (name).assign (np, 0.0);
  p.g2pd (vars, names_t {"wx", "wy"}, names_t {"wx_dx", "wy_dx"},
          names_t {"wx_dy", "wy_dy"});

  // grid side: power of the nodal forces F (from test 2) on the
  // nodal velocities w
  double grid_side = 0.0, scale_grid = 0.0;
  for (idx_t g = 0; g < ndof; ++g) {
    grid_side += vars["wx"][g] * vars["Fx"][g] + vars["wy"][g] * vars["Fy"][g];
    scale_grid += std::abs (vars["wx"][g] * vars["Fx"][g])
      + std::abs (vars["wy"][g] * vars["Fy"][g]);
  }

  // particle side: power of the particle stresses on the velocity
  // gradient, s : grad w, weighted with the particle areas
  double particle_side = 0.0, scale_particle = 0.0;
  for (idx_t ip = 0; ip < np; ++ip) {
    const double terms[4] = {p.dp ("s11", ip) * p.dp ("wx_dx", ip),
                             p.dp ("s12", ip) * p.dp ("wx_dy", ip),
                             p.dp ("s21", ip) * p.dp ("wy_dx", ip),
                             p.dp ("s22", ip) * p.dp ("wy_dy", ip)};
    for (double t : terms) {
      particle_side += p.dp ("A", ip) * t;
      scale_particle += p.dp ("A", ip) * std::abs (t);
    }
  }

  // relative error: the two sides are sums of terms with both signs,
  // so they are compared with the size of those terms
  res.err_dual = std::abs (grid_side - particle_side)
    / std::max (scale_grid, scale_particle);

  return res;
}


int
main () {

  // non-square, non-unit cells (as in test_shg.cpp)
  constexpr idx_t nx = 6, ny = 5;
  constexpr double hx = 0.3, hy = 0.2;
  constexpr double Lx = nx * hx, Ly = ny * hy;
  constexpr int num_random = 500;

  // only rounding errors are expected in all tests
  constexpr double tol = 1.e-12;

  // same configurations as the other tests: degrees 1, 2, 3, maximum
  // and reduced regularity, different degrees in x and y
  const std::vector<config_t> configs = {
    {1, 1, 0, 0}, {2, 2, 1, 1}, {2, 2, 0, 0},
    {3, 3, 2, 2}, {3, 3, 1, 1}, {3, 2, 2, 1}
  };

  // fixed seed: the test is reproducible
  std::mt19937 gen (42);
  std::uniform_real_distribution<double> unif (0.0, 1.0);

  // ---- particle set "random": uniform over the domain ----
  std::vector<double> xs_rand (num_random), ys_rand (num_random);
  for (int ip = 0; ip < num_random; ++ip) {
    xs_rand[ip] = unif (gen) * Lx;
    ys_rand[ip] = unif (gen) * Ly;
  }

  // ---- particle set "edges": special positions ----
  // knot coordinates are computed as c * hx, the same expression used
  // for the knots in Init_knot_vector, so they match exactly
  std::vector<double> xs_edge, ys_edge;
  for (idx_t c = 0; c < nx; ++c)
    for (idx_t r = 0; r < ny; ++r) {
      // bottom-left corner of the cell (a knot in both directions)
      xs_edge.push_back (c * hx);
      ys_edge.push_back (r * hy);
      // a point on the left edge and one on the bottom edge
      xs_edge.push_back (c * hx);
      ys_edge.push_back ((r + unif (gen)) * hy);
      xs_edge.push_back ((c + unif (gen)) * hx);
      ys_edge.push_back (r * hy);
    }
  // points just inside the right and top boundary of the domain
  // (exactly on it would give a non-existent cell, see above)
  const double eps_x = 1.e-9 * hx, eps_y = 1.e-9 * hy;
  for (int k = 0; k < 10; ++k) {
    xs_edge.push_back (Lx - eps_x);
    ys_edge.push_back (unif (gen) * Ly);
    xs_edge.push_back (unif (gen) * Lx);
    ys_edge.push_back (Ly - eps_y);
  }
  xs_edge.push_back (Lx - eps_x);  // top-right corner
  ys_edge.push_back (Ly - eps_y);

  bool all_passed = true;
  std::cout << std::scientific << std::setprecision (3);
  std::cout << "grid: nx = " << nx << ", ny = " << ny
            << ", hx = " << hx << ", hy = " << hy
            << " | particles: " << xs_rand.size () << " random, "
            << xs_edge.size () << " on edges / corners / boundary\n\n"
            << "test 1: g2pd, max |grad const| * h and max |grad (x, y) - identity|\n"
            << "test 2: p2gd, |sum_g F_g| relative to the single contributions\n"
            << "test 3: p2gd vs g2pd, |grid power - particle power| (relative)\n"
            << "tol = " << tol << "\n\n";

  for (auto const & cf : configs) {

    nlohmann::json j = {{"nx", nx}, {"ny", ny}, {"hx", hx}, {"hy", hy},
                        {"px", cf.px}, {"py", cf.py}, {"rx", cf.rx}, {"ry", cf.ry}};
    grid_t qg (j);

    std::cout << "px = " << cf.px << " py = " << cf.py
              << " rx = " << cf.rx << " ry = " << cf.ry << "\n";

    // the same tests on the two particle sets
    for (auto const & set : {std::make_pair ("random", 0), std::make_pair ("edges ", 1)}) {

      const result_t res = (set.second == 0)
        ? run_tests (qg, xs_rand, ys_rand, gen)
        : run_tests (qg, xs_edge, ys_edge, gen);

      const bool passed_1 = res.err_const < tol && res.err_linear < tol;
      const bool passed_2 = res.err_sum < tol;
      const bool passed_3 = res.err_dual < tol;
      all_passed = all_passed && passed_1 && passed_2 && passed_3;

      std::cout << "  " << set.first
                << " | test 1: const " << res.err_const
                << " linear " << res.err_linear
                << (passed_1 ? " PASS" : " FAIL")
                << " | test 2: " << res.err_sum
                << (passed_2 ? " PASS" : " FAIL")
                << " | test 3: " << res.err_dual
                << (passed_3 ? " PASS" : " FAIL") << "\n";
    }
  }

  std::cout << "\n" << (all_passed ? "ALL PASSED" : "SOME FAILED") << "\n";
  return all_passed ? 0 : 1;
}
