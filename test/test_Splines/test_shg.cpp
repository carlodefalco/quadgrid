#include <json.hpp>
#include <quadgrid_cpp.h>

#include <cmath>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

/// Correctness tests for the basis function gradients (shg) of the
/// spline quadgrid_t. Complements test_basis_gradient.cpp, which only
/// checks sum_i grad N_i = 0 and therefore cannot detect a wrong sign,
/// swapped directions, a wrong 1/h factor or gradients attached to
/// the wrong function.
///
/// TEST 1 (shg vs shp, local consistency inside a cell)
///   For every cell, every local index inode and many points, compare
///   shg (x, y, idir, inode) with the centred finite difference of
///   shp (., ., inode). This checks that, for the same inode, shg is
///   really the derivative of the function that shp evaluates.
///   gt is never called here.
///
/// TEST 2 (reproduction of linear fields, checks shg together with gt)
///   B-splines reproduce degree-1 polynomials exactly when the
///   coefficients are the Greville abscissae (see greville below):
///
///     sum_g xg_g N_g (x, y) = x   =>  d/dx = 1, d/dy = 0
///     sum_g yg_g N_g (x, y) = y   =>  d/dx = 0, d/dy = 1
///
///   The coefficient of local function inode is taken from the global
///   index g = cell.gt (inode), exactly as p2g / p2gd / g2p / g2pd do.
///   If gt maps inode to the wrong global function, the coefficient
///   does not belong to the function evaluated by shp / shg and the
///   identities fail. Both fields (x and y) are needed: an error that
///   swaps two functions with the same column index is invisible to
///   the x field and only shows up in the y field (and vice versa).
///
/// TEST 3 (continuity across cell edges)
///   Take a field u = sum_g c_g N_g with random coefficients c_g and
///   compare u and grad u on the two sides of every interior cell edge.
///   B-splines of regularity r are C^r across knots, so:
///     - u is continuous everywhere (r >= 0);
///     - the tangential derivative (d/dy across a vertical edge,
///       d/dx across a horizontal one) is continuous too, since it is
///       the derivative of u along the edge, where u is continuous;
///     - the normal derivative (d/dx across a vertical edge, d/dy
///       across a horizontal one) is continuous only if r >= 1 in
///       that direction. For r = 0 it jumps by design: the jump is
///       printed as a sanity value (it shows that the test can see a
///       discontinuity) and is not counted as a failure.
///   shp / shg evaluate the global B-spline through its whole local
///   knot vector, so tests 1 and 2 already exclude discontinuities
///   caused by a wrong gt. What is left is a wrong polynomial piece
///   inside onebasisfun / onebasisfunder (tbasisfun.h), which can be
///   consistent between shp and shg and still reproduce linear fields.
///
/// Reading the results:
///   test 1 FAIL                -> error in shg (or shg / shp mismatch)
///   test 1 PASS, test 2 FAIL   -> error in the local -> global map gt
///   (test 2 also checks the values, i.e. shp together with gt)
///   tests 1, 2 PASS, 3 FAIL    -> wrong piece of a B-spline in tbasisfun.h

using grid_t = quadgrid_t<std::vector<double>>;
using idx_t = grid_t::idx_t;

//! Degree and regularity in each direction.
struct config_t {
  int px, py, rx, ry;
};

//! Maximum errors of test 1 (scaled by h, see below).
struct fd_result_t {
  double err_x = 0.0;   // max |shg (., ., 0, .) - FD in x| * hx
  double err_y = 0.0;   // max |shg (., ., 1, .) - FD in y| * hy
};

//! Maximum errors of test 2.
struct linear_result_t {
  double err_val = 0.0;   // max |u - exact| / domain length
  double err_grad = 0.0;  // max |grad u - exact gradient|
  bool bad_index = false; // true if gt returned an index out of range
};

//! Maximum differences of test 3 between the two sides of an edge.
//! Derivative differences are scaled by h, as in test 1.
struct continuity_result_t {
  double err_val = 0.0;         // max |u_left - u_right|
  double err_tangential = 0.0;  // max jump of the tangential derivative * h
  double err_normal = 0.0;      // max jump of the normal derivative * h,
                                // only across edges where r >= 1
  double jump_normal_c0 = 0.0;  // same, across edges where r = 0:
                                // expected O(1), not a failure
  bool bad_index = false;       // true if gt returned an index out of range
};

//! Value and gradient of a field at one point.
struct field_t {
  double u = 0.0, ux = 0.0, uy = 0.0;
};


//! @brief Greville abscissa of the j-th B-spline of degree p.

//! It is the mean of the p internal knots of the function's
//! local knot vector t_j, ..., t_{j+p+1}:
//!   xi*_j = (t_{j+1} + ... + t_{j+p}) / p
//! With these coefficients sum_j xi*_j B_j (x) = x exactly.
//! They are strictly increasing in j as long as no knot is repeated
//! more than p times, which holds for the knot vectors built by
//! bspline::open_knot_vector (interior multiplicity p - r <= p).
double
greville (std::vector<double> const & knots, idx_t j, idx_t p) {
  double sum = 0.0;
  for (idx_t k = j + 1; k <= j + p; ++k)
    sum += knots[k];
  return sum / p;
}


//! @brief TEST 1: compare shg with finite differences of shp.

//! The centred difference
//!   (shp (x + d, y) - shp (x - d, y)) / (2 d)
//! has truncation error O(d^2) and rounding error O(eps / d).
//! With d = 1e-6 * h the scaled error |shg - FD| * h is expected
//! to be around 1e-10 (rounding dominates).
//!
//! Points are kept at a distance margin * h from the cell edges, so
//! that x - d and x + d stay inside the same cell. This matters for
//! low regularity (r = 0): there the derivative jumps across cell
//! edges and a difference across an edge would be wrong by design.
fd_result_t
test_finite_differences (grid_t const & qg, std::mt19937 & gen,
                         int points_per_cell) {

  constexpr double margin = 0.01;
  const double dx = 1.e-6 * qg.hx ();
  const double dy = 1.e-6 * qg.hy ();

  // uniform in [margin, 1 - margin): local coordinate inside the cell
  std::uniform_real_distribution<double> unif (margin, 1.0 - margin);

  fd_result_t res;

  // loop over all cells, including those at the domain boundary
  // where the open knot vector changes the shape of the functions
  for (idx_t c = 0; c < qg.num_cols (); ++c)
    for (idx_t r = 0; r < qg.num_rows (); ++r) {

      auto const & cell = qg[qg.sub2gind (r, c)];
      const double x0 = c * qg.hx (), y0 = r * qg.hy ();

      for (int ipt = 0; ipt < points_per_cell; ++ipt) {
        const double xx = x0 + unif (gen) * qg.hx ();
        const double yy = y0 + unif (gen) * qg.hy ();

        // each local function is checked on its own, so a sign
        // error, swapped directions or a permutation of inode
        // between shp and shg are all detected
        for (idx_t inode = 0; inode < qg.nodes_per_cell (); ++inode) {
          const double fd_x = (cell.shp (xx + dx, yy, inode)
                               - cell.shp (xx - dx, yy, inode)) / (2. * dx);
          const double fd_y = (cell.shp (xx, yy + dy, inode)
                               - cell.shp (xx, yy - dy, inode)) / (2. * dy);

          // gradients scale as 1/h: multiplying by h makes the
          // error independent of the cell size
          res.err_x = std::max (res.err_x,
                                std::abs (cell.shg (xx, yy, 0, inode) - fd_x) * qg.hx ());
          res.err_y = std::max (res.err_y,
                                std::abs (cell.shg (xx, yy, 1, inode) - fd_y) * qg.hy ());
        }
      }
    }

  return res;
}


//! @brief TEST 2: reproduce the fields u = x and u = y and their gradients.

//! The Greville coefficients are computed from the global index g
//! alone, independently of gt, using the numbering convention of
//! the library: g = iy + num_dof_y * jx (sub2gind), where jx is the
//! index of the function in x and iy the index in y. The local ->
//! global map gt is then used to pick the coefficient of each local
//! function, as in p2g / g2p.
//!
//! Points include the bottom-left corner, the left edge and the
//! bottom edge of each cell (as in test_basis_gradient.cpp), since
//! no finite difference is involved here.
linear_result_t
test_linear_reproduction (grid_t const & qg, std::mt19937 & gen,
                          int points_per_cell) {

  std::uniform_real_distribution<double> unif (0.0, 1.0);

  // Greville coefficients for the two fields, one per global function
  const idx_t ndof = qg.num_global_nodes ();
  std::vector<double> coeff_x (ndof), coeff_y (ndof);
  for (idx_t g = 0; g < ndof; ++g) {
    const idx_t jx = g / qg.num_dof_y ();   // index of the function in x
    const idx_t iy = g % qg.num_dof_y ();   // index of the function in y
    coeff_x[g] = greville (qg.knot_vector_x (), jx, qg.px ());
    coeff_y[g] = greville (qg.knot_vector_y (), iy, qg.py ());
  }

  const double Lx = qg.num_cols () * qg.hx ();
  const double Ly = qg.num_rows () * qg.hy ();

  linear_result_t res;

  for (idx_t c = 0; c < qg.num_cols (); ++c)
    for (idx_t r = 0; r < qg.num_rows (); ++r) {

      auto const & cell = qg[qg.sub2gind (r, c)];
      const double x0 = c * qg.hx (), y0 = r * qg.hy ();

      for (int ipt = 0; ipt < points_per_cell; ++ipt) {

        // first three points lie on the bottom-left corner,
        // the left edge and the bottom edge of the cell
        const double xi  = (ipt == 0 || ipt == 1) ? 0.0 : unif (gen);
        const double eta = (ipt == 0 || ipt == 2) ? 0.0 : unif (gen);
        const double xx = x0 + xi * qg.hx (), yy = y0 + eta * qg.hy ();

        // ux = sum_g coeff_x[g] N_g, uy = sum_g coeff_y[g] N_g
        // and their partial derivatives
        double ux = 0.0, dux_dx = 0.0, dux_dy = 0.0;
        double uy = 0.0, duy_dx = 0.0, duy_dy = 0.0;

        for (idx_t inode = 0; inode < qg.nodes_per_cell (); ++inode) {
          const idx_t g = cell.gt (inode);

          // an index out of range would be undefined behaviour below
          if (g < 0 || g >= ndof) {
            res.bad_index = true;
            continue;
          }

          const double N  = cell.shp (xx, yy, inode);
          const double Nx = cell.shg (xx, yy, 0, inode);
          const double Ny = cell.shg (xx, yy, 1, inode);

          ux += coeff_x[g] * N;
          dux_dx += coeff_x[g] * Nx;
          dux_dy += coeff_x[g] * Ny;

          uy += coeff_y[g] * N;
          duy_dx += coeff_y[g] * Nx;
          duy_dy += coeff_y[g] * Ny;
        }

        // values: checks shp together with gt
        res.err_val = std::max ({res.err_val,
                                 std::abs (ux - xx) / Lx,
                                 std::abs (uy - yy) / Ly});

        // gradients: checks shg together with gt
        // exact gradients are (1, 0) for ux and (0, 1) for uy
        res.err_grad = std::max ({res.err_grad,
                                  std::abs (dux_dx - 1.0), std::abs (dux_dy),
                                  std::abs (duy_dx), std::abs (duy_dy - 1.0)});
      }
    }

  return res;
}


//! @brief Evaluate u = sum_g coeff[g] N_g and its gradient at (x, y)
//! using the local functions of the given cell.

//! Sets bad_index (and skips the function) if gt returns an index
//! out of range, which would otherwise be undefined behaviour.
field_t
eval_field (grid_t::cell_t const & cell, double x, double y,
            std::vector<double> const & coeff, bool & bad_index) {
  field_t f;
  const idx_t ndof = coeff.size ();
  for (idx_t inode = 0; inode < cell.nodes_per_cell (); ++inode) {
    const idx_t g = cell.gt (inode);
    if (g < 0 || g >= ndof) {
      bad_index = true;
      continue;
    }
    f.u  += coeff[g] * cell.shp (x, y, inode);
    f.ux += coeff[g] * cell.shg (x, y, 0, inode);
    f.uy += coeff[g] * cell.shg (x, y, 1, inode);
  }
  return f;
}


//! @brief TEST 3: continuity of u and grad u across interior cell edges.

//! For an edge between a left cell and a right cell at x = xe:
//!   - the right cell is evaluated exactly at xe (its left edge,
//!     which belongs to it, as in init_particle_mesh);
//!   - the left cell is evaluated at xe - d, i.e. just before its
//!     right edge. It cannot be evaluated at xe itself: the basis
//!     functions use half-open intervals [Umin, Umax), so at xe the
//!     left cell's functions already take their values on the next
//!     interval, and the function that starts at xe is not among them.
//! With d = 1e-9 * h the two sides differ only by O(d / h) ~ 1e-8
//! when the field is continuous, while a real discontinuity would
//! give a difference of order 1 (coefficients are in [-1, 1]).
//! Horizontal edges are handled in the same way with y.
continuity_result_t
test_continuity (grid_t const & qg, std::mt19937 & gen,
                 int points_per_edge) {

  std::uniform_real_distribution<double> unif (0.0, 1.0);
  std::uniform_real_distribution<double> unif_coeff (-1.0, 1.0);

  // random coefficients: a generic field, not a special one
  // like the linear fields of test 2
  std::vector<double> coeff (qg.num_global_nodes ());
  for (auto & cg : coeff)
    cg = unif_coeff (gen);

  const double hx = qg.hx (), hy = qg.hy ();
  const double dx = 1.e-9 * hx, dy = 1.e-9 * hy;

  continuity_result_t res;

  // NB: qg[] returns a reference to a single internal cell object,
  // which is overwritten by the next call to qg[]. Each side is
  // therefore evaluated completely before asking for the other cell.

  // vertical edges x = xe, between cells (r, c) and (r, c + 1);
  // the normal direction is x, controlled by rx
  for (idx_t c = 0; c + 1 < qg.num_cols (); ++c)
    for (idx_t r = 0; r < qg.num_rows (); ++r)
      for (int ipt = 0; ipt < points_per_edge; ++ipt) {

        // same expression used for the knots in Init_knot_vector,
        // so xe is exactly the knot between the two cells
        const double xe = (c + 1) * hx;
        // first point at the bottom end of the edge
        const double yy = (r + (ipt == 0 ? 0.0 : unif (gen))) * hy;

        const field_t left  = eval_field (qg[qg.sub2gind (r, c)],
                                          xe - dx, yy, coeff, res.bad_index);
        const field_t right = eval_field (qg[qg.sub2gind (r, c + 1)],
                                          xe, yy, coeff, res.bad_index);

        res.err_val = std::max (res.err_val, std::abs (left.u - right.u));
        res.err_tangential = std::max (res.err_tangential,
                                       std::abs (left.uy - right.uy) * hy);

        const double jump = std::abs (left.ux - right.ux) * hx;
        if (qg.rx () >= 1)
          res.err_normal = std::max (res.err_normal, jump);
        else
          res.jump_normal_c0 = std::max (res.jump_normal_c0, jump);
      }

  // horizontal edges y = ye, between cells (r, c) (below) and
  // (r + 1, c) (above); the normal direction is y, controlled by ry
  for (idx_t r = 0; r + 1 < qg.num_rows (); ++r)
    for (idx_t c = 0; c < qg.num_cols (); ++c)
      for (int ipt = 0; ipt < points_per_edge; ++ipt) {

        const double ye = (r + 1) * hy;
        // first point at the left end of the edge
        const double xx = (c + (ipt == 0 ? 0.0 : unif (gen))) * hx;

        const field_t below = eval_field (qg[qg.sub2gind (r, c)],
                                          xx, ye - dy, coeff, res.bad_index);
        const field_t above = eval_field (qg[qg.sub2gind (r + 1, c)],
                                          xx, ye, coeff, res.bad_index);

        res.err_val = std::max (res.err_val, std::abs (below.u - above.u));
        res.err_tangential = std::max (res.err_tangential,
                                       std::abs (below.ux - above.ux) * hx);

        const double jump = std::abs (below.uy - above.uy) * hy;
        if (qg.ry () >= 1)
          res.err_normal = std::max (res.err_normal, jump);
        else
          res.jump_normal_c0 = std::max (res.jump_normal_c0, jump);
      }

  return res;
}


int
main () {

  // non-square, non-unit cells, so that a wrong 1/hx or 1/hy
  // factor or swapped directions cannot go unnoticed
  constexpr idx_t nx = 6, ny = 5;
  constexpr double hx = 0.3, hy = 0.2;
  constexpr int points_per_cell = 50;
  constexpr int points_per_edge = 20;

  // test 1: expected scaled error ~1e-10 (rounding of the finite
  // difference), so 1e-7 leaves a wide safety margin
  constexpr double tol_fd = 1.e-7;
  // test 2: only rounding errors of sums of O(10) terms are expected
  constexpr double tol_linear = 1.e-11;
  // test 3: continuous fields differ by O(1e-9 * p^2) between the
  // two sides, a discontinuity by O(1)
  constexpr double tol_cont = 1.e-6;

  // same configurations as test_basis_gradient.cpp: degrees 1, 2, 3,
  // maximum (r = p - 1) and reduced (r < p - 1) regularity,
  // different degrees in the two directions
  const std::vector<config_t> configs = {
    {1, 1, 0, 0}, {2, 2, 1, 1}, {2, 2, 0, 0},
    {3, 3, 2, 2}, {3, 3, 1, 1}, {3, 2, 2, 1}
  };

  // fixed seed: the test is reproducible
  std::mt19937 gen (42);

  bool all_passed = true;
  std::cout << std::scientific << std::setprecision (3);
  std::cout << "grid: nx = " << nx << ", ny = " << ny
            << ", hx = " << hx << ", hy = " << hy << "\n\n"
            << "test 1: max |shg - finite difference of shp| * h"
            << "  (tol = " << tol_fd << ")\n"
            << "test 2: max |u - x| / L and max |grad u - exact| for u = x, y"
            << "  (tol = " << tol_linear << ")\n"
            << "test 3: max jump across cell edges of u, tangential and normal"
            << " derivative * h  (tol = " << tol_cont << ")\n"
            << "        normal derivative is checked only where r >= 1;"
            << " where r = 0 its jump is shown as 'C0 jump' (expected O(1))\n\n";

  for (auto const & cf : configs) {

    nlohmann::json j = {{"nx", nx}, {"ny", ny}, {"hx", hx}, {"hy", hy},
                        {"px", cf.px}, {"py", cf.py}, {"rx", cf.rx}, {"ry", cf.ry}};
    grid_t qg (j);

    const fd_result_t fd = test_finite_differences (qg, gen, points_per_cell);
    const linear_result_t lin = test_linear_reproduction (qg, gen, points_per_cell);
    const continuity_result_t cont = test_continuity (qg, gen, points_per_edge);

    const bool passed_fd = fd.err_x < tol_fd && fd.err_y < tol_fd;
    const bool passed_lin = ! lin.bad_index
      && lin.err_val < tol_linear && lin.err_grad < tol_linear;
    const bool passed_cont = ! cont.bad_index
      && cont.err_val < tol_cont && cont.err_tangential < tol_cont
      && cont.err_normal < tol_cont;
    all_passed = all_passed && passed_fd && passed_lin && passed_cont;

    std::cout << "px = " << cf.px << " py = " << cf.py
              << " rx = " << cf.rx << " ry = " << cf.ry << "\n"
              << "  test 1 | x: " << fd.err_x << "  y: " << fd.err_y
              << " | " << (passed_fd ? "PASS" : "FAIL") << "\n"
              << "  test 2 | value: " << lin.err_val
              << "  gradient: " << lin.err_grad
              << (lin.bad_index ? "  gt index out of range!" : "")
              << " | " << (passed_lin ? "PASS" : "FAIL") << "\n"
              << "  test 3 | value: " << cont.err_val
              << "  tangential: " << cont.err_tangential
              << "  normal: ";
    // normal derivative not checked at all if r = 0 in both directions
    if (cf.rx >= 1 || cf.ry >= 1)
      std::cout << cont.err_normal;
    else
      std::cout << "n/a";
    if (cf.rx == 0 || cf.ry == 0)
      std::cout << "  C0 jump: " << cont.jump_normal_c0;
    std::cout << (cont.bad_index ? "  gt index out of range!" : "")
              << " | " << (passed_cont ? "PASS" : "FAIL") << "\n";
  }

  std::cout << "\n" << (all_passed ? "ALL PASSED" : "SOME FAILED") << "\n";
  return all_passed ? 0 : 1;
}
