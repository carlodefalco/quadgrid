// Wet-wet dam break: nodal forces, nodal masses and particle accelerations
// at t = 0, computed with the real library, to check the hand estimate:
//   f_i   = dP * N_i(35) * int B_k(y) dy        (force integral exact)
//   m_i   ~ rho * int N_i h dA                  (lumped nodal mass)
//   a_2/a_1 ~ 2.6, a(R0)/a_1 ~ 2.07, a(L699)/a_1 ~ 1.72
// where dof 1 has support [34, 35.5] and dof 2 has support [34.5, 36].
//
// Setup as in the run MPM_Splines/sim_wet_wet_gr2_ppcx10_2 (grid assumed
// nx = 140, ny = 20, hx = hy = 0.5; p = 2, r = 1 by default):
//   left  (x < 35): 10 x 2 particles per cell, h = 5
//   right (x > 35):  2 x 2 particles per cell, h = 1
//   same Vp = 0.0625 and Mp = 62.5 for every particle.
// The steps reproduce steps (1)-(5) of optim_par_corr.cpp at the first
// iteration (flat bed, no friction, BINGHAM_ON = 0), then g2p / g2pd of the
// nodal acceleration.
//
// Build (from quadgrid/test_Splines):
//   g++ -std=c++20 -O3 -I../include -I../tutorial/json/single_include/nlohmann \
//       test_interface_accel.cpp ../src/particles.cpp -o test_interface_accel
// Run:
//   ./test_interface_accel [p r]

#include <cmath>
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

  const int p = argc > 2 ? std::atoi (argv[1]) : 2;
  const int r = argc > 2 ? std::atoi (argv[2]) : 1;

  const double hx = 0.5, hy = 0.5;
  const idx_t nx = 140, ny = 20;
  const double rho = 1000.0, g = 9.81;
  const double hL = 5.0, hR = 1.0, x0 = 35.0;
  const double DX1 = 0.05, DX2 = 0.25, DY = 0.25;
  const idx_t ncolL = 700, ncolR = 140, nrow = 40;

  nlohmann::json j;
  j["nx"] = nx; j["ny"] = ny; j["hx"] = hx; j["hy"] = hy;
  j["px"] = p;  j["py"] = p;  j["rx"] = r;  j["ry"] = r;
  quadgrid_t<std::vector<double>> grid (j);

  // Particles, same ordering as the run: label = col * 40 + row (left),
  // 28000 + col * 40 + row (right).
  std::vector<double> x, y, hp, Ap;
  for (idx_t c = 0; c < ncolL; ++c)
    for (idx_t k = 0; k < nrow; ++k) {
      x.push_back (DX1 / 2 + c * DX1); y.push_back (DY / 2 + k * DY);
      hp.push_back (hL); Ap.push_back (DX1 * DY);
    }
  for (idx_t c = 0; c < ncolR; ++c)
    for (idx_t k = 0; k < nrow; ++k) {
      x.push_back (x0 + DX2 / 2 + c * DX2); y.push_back (DY / 2 + k * DY);
      hp.push_back (hR); Ap.push_back (DX2 * DY);
    }
  const idx_t np = x.size ();

  particles_t ptcls (np, {"label"},
                     {"Mp", "Vp", "hp", "F_11", "F_12", "F_21", "F_22",
                      "apx", "apy", "apx_dx", "apx_dy", "apy_dx", "apy_dy"},
                     grid, x, y);
  for (idx_t ip = 0; ip < np; ++ip) {
    ptcls.dp ("hp", ip) = hp[ip];
    ptcls.dp ("Mp", ip) = rho * hp[ip] * Ap[ip];
    ptcls.dp ("Vp", ip) = hp[ip] * Ap[ip];
    ptcls.dp ("F_11", ip) = -.5 * rho * g * hp[ip];
    ptcls.dp ("F_22", ip) = -.5 * rho * g * hp[ip];
  }

  const idx_t nn = grid.num_global_nodes ();
  std::map<std::string, std::vector<double>> vars{
    {"Mv",       std::vector<double> (nn, 0.0)},
    {"F_int_vx", std::vector<double> (nn, 0.0)},
    {"F_int_vy", std::vector<double> (nn, 0.0)},
    {"avx",      std::vector<double> (nn, 0.0)},
    {"avy",      std::vector<double> (nn, 0.0)}};

  // (1) nodal mass, (3) internal force, as in optim_par_corr.cpp
  ptcls.p2g (vars, {"Mp"}, {"Mv"});
  ptcls.p2gd (vars, {"F_11", "F_21"}, {"F_12", "F_22"}, "Vp",
              {"F_int_vx", "F_int_vy"});

  // (4) nodal acceleration: Ftot = F_ext - F_int, F_ext = 0 here
  const double eps = 1e-10;
  for (idx_t i = 0; i < nn; ++i) {
    vars["avx"][i] = vars["Mv"][i] > eps ? -vars["F_int_vx"][i] / vars["Mv"][i] : 0.0;
    vars["avy"][i] = vars["Mv"][i] > eps ? -vars["F_int_vy"][i] / vars["Mv"][i] : 0.0;
  }

  // (5) boundary conditions, same loop as the main
  for (auto icell = grid.begin_cell_sweep (); icell != grid.end_cell_sweep (); ++icell) {
    if ((icell->e (2) == 2) || (icell->e (3) == 3))
      for (idx_t inode = 0; inode < grid.nodes_per_cell (); ++inode)
        vars["avx"][icell->gt (inode)] = 0.0;
    if ((icell->e (0) == 0) || (icell->e (1) == 1))
      for (idx_t inode = 0; inode < grid.nodes_per_cell (); ++inode)
        vars["avy"][icell->gt (inode)] = 0.0;
  }

  // (6) back to the particles
  ptcls.g2p (vars, {"avx", "avy"}, {"apx", "apy"});
  ptcls.g2pd (vars, {"avx", "avy"}, {"apx_dx", "apy_dx"}, {"apx_dy", "apy_dy"});

  // ---------------------------------------------------------------- output
  const auto & kx = grid.knot_vector_x ();
  const idx_t ndy = grid.num_dof_y ();
  const idx_t krow = ndy / 2;  // an interior dof row in y

  // y factor of the force: int B_k(y) dy, same formula as build_mass
  const auto & ky = grid.knot_vector_y ();
  const double Iy = (ky[krow + p + 1] - ky[krow]) / (p + 1);
  const double dP = .5 * rho * g * (hL * hL - hR * hR);

  std::cout << std::setprecision (6) << std::fixed;
  std::cout << "p = " << p << ", r = " << r << ", num_dof_x = " << grid.num_dof_x ()
            << ", num_dof_y = " << ndy << ", dof row in y = " << krow
            << ", int B_k dy = " << Iy << "\n\n";

  std::cout << "Dofs in x around x0 = 35 (dof row " << krow << ")\n"
            << "  jx  support            Greville   N_j(35)    f_i(code)     f_i(dP*N*Iy)  m_i(code)    a_i = f/m\n";
  double a_ref = 0.0;  // acceleration of the dof with largest N_j(35) on the left
  for (idx_t jx = 0; jx < grid.num_dof_x (); ++jx) {
    const double s0 = kx[jx], s1 = kx[jx + grid.px () + 1];
    if (s1 < x0 - 1.0 || s0 > x0 + 1.0) continue;
    double grev = 0.0;
    for (int q = 1; q <= grid.px (); ++q) grev += kx[jx + q];
    grev /= grid.px ();
    const double Nj35 = bspline::onebasisfun (x0, grid.px (), kx.begin () + jx,
                                              kx.begin () + jx + grid.px () + 2);
    const idx_t gi = quadgrid_t<std::vector<double>>::sub2gind (krow, jx, ndy);
    const double f = -vars["F_int_vx"][gi];
    const double m = vars["Mv"][gi];
    std::cout << std::setw (4) << jx << "  [" << std::setw (7) << s0 << ", " << std::setw (7) << s1 << "]  "
              << std::setw (9) << grev << "  " << std::setw (8) << Nj35 << "  "
              << std::setw (12) << f << "  " << std::setw (12) << dP * Nj35 * Iy << "  "
              << std::setw (11) << m << "  " << std::setw (11) << vars["avx"][gi] << "\n";
    if (s1 <= x0 + 0.5 + 1e-12 && s1 > x0 && Nj35 > 0.0 && a_ref == 0.0)
      a_ref = vars["avx"][gi];
  }

  std::cout << "\nParticles of the mid row (y = 5.125) near the interface\n"
            << "  col     x          apx         apx/a_1    apx_dx  (vpx_dx after 1st step = dt*apx_dx)\n";
  const idx_t krowp = 20;
  auto print_ptcl = [&] (const std::string & name, idx_t lab) {
    std::cout << std::setw (5) << name << "  " << std::setw (8) << ptcls.x[lab] << "  "
              << std::setw (11) << ptcls.dp ("apx", lab) << "  "
              << std::setw (9) << (a_ref != 0.0 ? ptcls.dp ("apx", lab) / a_ref : 0.0) << "  "
              << std::setw (11) << ptcls.dp ("apx_dx", lab) << "\n";
  };
  for (idx_t c = 688; c < ncolL; ++c)
    print_ptcl ("L" + std::to_string (c), c * nrow + krowp);
  for (idx_t c = 0; c < 8; ++c)
    print_ptcl ("R" + std::to_string (c), ncolL * nrow + c * nrow + krowp);

  std::cout << "\na_1 = acceleration of the dof with support ending at 35.5 = " << a_ref << "\n";
  return 0;
}
