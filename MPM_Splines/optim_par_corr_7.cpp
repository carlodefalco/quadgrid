
/*
 Aggiornamento velocita' particelle con  FLIP/PIC:
   vpx = alpha*(vpx_old + dt*a) + (1-alpha)*v_grid
 La posizione e' advettata con la velocita' di griglia (PIC), piu' stabile.
 Occhio a non abbassare troppo alpha. Diventa molto dissipativo. Usalo con alpha = 0.95/0.96

 optim_par_corr_7: after the Lagrangian update Ap_L = Ap * exp(div(v) * dt)
 the particle depth is projected on the grid and blended with the
 Lagrangian one (height_from_grid_area):
   hp_L = Mp / (rho * Ap_L)
   hv_i = sum_p N_i(x_p) Mp / (rho * sum_p N_i(x_p) Ap_L),  hp_S = sum_i N_i(x_p) hv_i
   hp   = beta * hp_L + (1 - beta) * hp_S,                   Ap   = Mp / (rho * hp)
 beta = 1: Lagrangian update only (as optim_par_corr); beta = 0: projection only.
 Previous version, kept commented (height_from_grid): no Lagrangian update,
   hv_i = sum_p N_i(x_p) Mp / (rho * M_i),   M_i = int N_i dA  (build_mass)
 */


#include "counter.h"
#ifdef USE_DPL
#  include <oneapi/dpl/algorithm>
#  include <oneapi/dpl/execution>
#  include <oneapi/tbb/global_control.h>
#else
#  include <execution>
#endif
#include <fstream>
#include <functional>
#include <map> 
#include <cmath>
#include <iostream>
#include "particles.h"
#include "quadgrid_cpp.h"
#include <timer.h>
#include "mpm_data.h"
#include "trapfpe.hpp"



#ifdef USE_DPL
using dpl::transform;
using dpl::for_each;
auto policy = dpl::execution::par;
#else
using std::transform;
using std::for_each;
auto policy = std::execution::par;
#endif

#ifdef USE_COMPRESSION
#  include <boost/iostreams/device/file.hpp>
#  include <boost/iostreams/filtering_stream.hpp>
#  include <boost/iostreams/filter/gzip.hpp>
#endif


struct stress_tensor_t {

  const std::vector<double>& vpx;
  const std::vector<double>& vpy;
  const std::vector<double>& hp;
  const std::vector<double>& vpx_dx;
  const std::vector<double>& vpy_dy;
  const std::vector<double>& vpx_dy;
  const std::vector<double>& vpy_dx;
  std::vector<double>& F_11;
  std::vector<double>& F_12;
  std::vector<double>& F_21;
  std::vector<double>& F_22;
  const DATA& data;

  stress_tensor_t (particles_t &ptcls, DATA &data_) :
    vpx{ptcls.dprops.at ("vpx")},
    vpy{ptcls.dprops.at ("vpy")},
    hp{ptcls.dprops.at ("hp")},
    vpx_dx{ptcls.dprops.at ("vpx_dx")},
    vpy_dy{ptcls.dprops.at ("vpy_dy")},
    vpx_dy{ptcls.dprops.at ("vpx_dy")},
    vpy_dx{ptcls.dprops.at ("vpy_dx")},
    F_11{ptcls.dprops.at ("F_11")},
    F_12{ptcls.dprops.at ("F_12")},
    F_21{ptcls.dprops.at ("F_21")},
    F_22{ptcls.dprops.at ("F_22")},
    data{data_} { }


  void operator()(int ip) {

    double A{3./2.}, B{-114./32.}, C{65./32.};
    double nrm{0.0}, ALF{0.0}, Z1{0.0}, Z2{0.0}, ZZ{0.0};
    double s_xx{0.0}, s_xy{0.0}, s_yy{0.0};
    double D_xx{0.0}, D_yx{0.0}, D_zx{0.0}, D_xy{0.0}, D_yy{0.0}, D_zy{0.0}, D_xz{0.0}, D_yz{0.0}, D_zz{0.0};
    double invII{0.0}, sig_yy{0.0}, sig_xy{0.0}, sig_xx{0.0};
    double BING = data.BINGHAM_ON;

    nrm = std::sqrt(vpx[ip] * vpx[ip] + vpy[ip] * vpy[ip]);

    ALF = hp[ip] > 1.e-3
      ? (6. * data.vis * nrm)/((hp[ip]+0.001) * data.ty)
      : 0.0;
    B = -114./32. - ALF;
    Z1 = (-B + std::sqrt(B * B - 4. * A * C))/(2. * A);
    Z2 = (-B - std::sqrt(B * B - 4. * A * C))/(2. * A);
    ZZ = std::abs (Z1 - .5) <= .5 ? Z1 : Z2;

    s_xx = vpx_dx[ip];
    s_xy = 0.5 * (vpx_dy[ip] + vpy_dx[ip]);
    s_yy = vpy_dy[ip];

    D_xx = s_xx;
    D_yx = s_xy;
    D_zx = hp[ip] > 1.e-3 ? 0.5 * (3. / (2. + ZZ)) * (vpx[ip] / (hp[ip] + 0.001)) : 0.0;

    D_xy = s_xy;
    D_yy = s_yy;
    D_zy = hp[ip] > 1.e-3 ? 0.5 * (3. / (2. + ZZ)) * (vpy[ip] / (hp[ip] + 0.001)) : 0.0;

    D_xz = 0.0;
    D_yz = 0.0;
    D_zz = - (vpx_dx[ip] + vpy_dy[ip]);

    invII = 0.5 * (D_xx * D_xx + D_yy * D_yy + D_zz * D_zz +
                   D_xz * D_xz + D_yz * D_yz + D_xy * D_xy);

    sig_xx = invII != 0 ? (data.ty/std::sqrt(invII) + 2. * data.vis) * D_xx : 0.0;
    sig_xy = invII != 0 ? (data.ty/std::sqrt(invII) + 2. * data.vis) * D_xy : 0.0;
    sig_yy = invII != 0 ? (data.ty/std::sqrt(invII) + 2. * data.vis) * D_yy : 0.0;

    F_11[ip] = BING * sig_xx - .5 * data.rho * data.g * (hp[ip]);
    F_12[ip] = BING * sig_xy;
    F_21[ip] = BING * sig_xy;
    F_22[ip] = BING * sig_yy - .5 * data.rho * data.g * (hp[ip]);
  }

};

using idx_t = quadgrid_t<std::vector<double>>::idx_t;
cdf::timer::timer_t my_tymer{};



// Da provare: parityPlot con alpha verso 1 e con alpha verso 0 (PIC) 
// Capire problema innalzamento fronte
// Provare anche con + particelle
// Nel parity plot ho alzato h a 0.1 da 0.01 altrim non era granché
// Vedere con funzioni lineari che succede (dovrebbe essere tutto ok)
// Mettere e togliere init_particle_mesh in riga 4.. e provare a mettere proiez g2pd prima di aggiornam particelle
// per provare a risolvere problema fronte.

int main ()
{
  const std::string filename="./data/dambreak/DATA.json";
  DATA data (filename.data());

  nlohmann::json j;
  std::ifstream inbuf (filename);
  inbuf >> j;
  quadgrid_t<std::vector<double>> grid(j);

  std::cout<<"Il grado usato in x è: "<<grid.px()<<" e in y: "<<grid.py()<<", le regolarità sono: "<<grid.rx()<<" e "<<grid.ry()<<std::endl;

  idx_t num_particles = data.x.size();

  // --- Riporta le particelle dentro i confini --------------------------------
  // Done on the input data, before the particles_t ctor: it calls
  // init_particle_mesh, which requires every particle inside the grid.
  double xmax = grid.hx() * grid.num_cols();
  double ymax = grid.hy() * grid.num_rows();
  double tol  = 0.05;
  for (size_t ip = 0; ip < num_particles; ++ip) {
    if (std::abs(data.x[ip]-xmax) < tol/2 || data.x[ip] > xmax) data.x[ip] = xmax - tol;
    if (data.x[ip] < 0.)                                         data.x[ip] = 0.;
    if (std::abs(data.y[ip]-ymax) < tol/2 || data.y[ip] > ymax) data.y[ip] = ymax - tol;
    if (data.y[ip] < 0.)                                         data.y[ip] = 0.;
  }

  particles_t ptcls (num_particles, {"label"},
                     {"Mp", "Ap","vpx","vpy","mom_px","mom_py","hp",
                         "Vp","F_ext_px","F_ext_py","apx","apy",
                         "F_11","F_12","F_21","F_22","vpx_dx","vpx_dy",
                         "vpy_dx","vpy_dy","Fb_c","Fb_t","hpZ","norm_v","dZxp","dZyp",
                         "Zp","xp","yp","Fric_pc","Fric_pt","Fpx","Fpy","vpxL","vpyL"},
                     grid, data.x, data.y);

  ptcls.dprops["Mp"]     = data.Mp;
  ptcls.dprops["Ap"]     = data.Ap;
  ptcls.dprops["vpx"]    = data.vpx;
  ptcls.dprops["vpy"]    = data.vpy;
  ptcls.dprops["mom_px"] = data.mom_px;
  ptcls.dprops["mom_py"] = data.mom_py;
  ptcls.dprops["hp"]     = data.hp;
  ptcls.dprops["Vp"]     = data.Vp;

  ptcls.init_particle_mesh ();

  // M_i = int N_i dA, used to reconstruct the depth from the grid mass
  ptcls.build_mass ();

  // --- Azzeramento proprieta' di lavoro --------------------------------------
  for (idx_t ip = 0; ip < num_particles; ++ip) {
    ptcls.dprops["vpx_dx"][ip] = 0.0;
    ptcls.dprops["vpx_dy"][ip] = 0.0;
    ptcls.dprops["vpy_dx"][ip] = 0.0;
    ptcls.dprops["vpy_dy"][ip] = 0.0;
    ptcls.dprops["apx"][ip]    = 0.0;
    ptcls.dprops["apy"][ip]    = 0.0;
    ptcls.dprops["dZxp"][ip]   = 0.0;
    ptcls.dprops["dZyp"][ip]   = 0.0;
    ptcls.dprops["Zp"][ip]     = 0.0;
    ptcls.dprops["hpZ"][ip]    = 0.0;
    ptcls.dprops["Fpx"][ip]    = 0.0;
    ptcls.dprops["Fpy"][ip]    = 0.0;
    ptcls.dprops["vpxL"][ip]   = 0.0;
    ptcls.dprops["vpyL"][ip]   = 0.0;
    ptcls.dprops["norm_v"][ip]   = 0.0;

  }

  std::iota (ptcls.iprops["label"].begin(), ptcls.iprops["label"].end(), 0);

  double t  = 0.0;
  double dt;
  double cel;

  // double fric_ang = 37.0 * M_PI / 180.;
  double tan_fric_ang=0.15;
  //std::vector<double> norm_v (num_particles, 0.0);
  std::vector<double> div_vp (num_particles, 0.0);

  // Peso del blend FLIP/PIC: 1.0 = FLIP puro (poco dissipativo, piu' rumoroso),
  // 0.0 = PIC puro - occhio che è molto disspativo
  const double flip_alpha = 0.95;
  // const double flip_alpha2 = 0.5;
  // Blend of the particle depth (height_from_grid and height_from_grid_area):
  // 1.0 = Lagrangian update only (as optim_par_corr), 0.0 = projected depth only
  const double h_blend_beta = 0 ;// se =1 non ho proiezione
  std::vector<double> hp_lagr (num_particles, 0.0);  // Lagrangian depth, used by the blend
  const double cfl = 0.09;
  const double eps=1e-10;


  std::map<std::string, std::vector<double>>
    vars{
    {"Mv",       std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"mom_vx",   std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"mom_vy",   std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"F_ext_vx", std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"F_ext_vy", std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"F_int_vx", std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"F_int_vy", std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"Fric_c",   std::vector<double>(grid.num_global_nodes (), 0.0)},  // sum_p N_i(x_p) Ap Fb_c
    {"Fric_t",   std::vector<double>(grid.num_global_nodes (), 0.0)},  // sum_p N_i(x_p) Ap Fb_t
    {"div_v",    std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"avx",      std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"avy",      std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvx",      std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvy",      std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"Z",        std::vector<double>(grid.num_global_nodes (), 0.0)},
    // {"dZdx",     std::vector<double>(grid.num_global_nodes (), 0.0)},
    // {"dZdy",     std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"Ftot_vx",  std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"Ftot_vy",  std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"HV",       std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"hv",       std::vector<double>(grid.num_global_nodes (), 0.0)},  // depth reconstructed on the grid
    {"Av",       std::vector<double>(grid.num_global_nodes (), 0.0)},  // sum_p N_i(x_p) Ap
    {"FPxv",     std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"FPyv",     std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvxL",     std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvyL",     std::vector<double>(grid.num_global_nodes (), 0.0)}
  },
    Plotvars{
    {"rho_v", std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"avx",   std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"avy",   std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvx",   std::vector<double>(grid.num_global_nodes (), 0.0)},
    {"vvy",   std::vector<double>(grid.num_global_nodes (), 0.0)}
    };

  vars["Z"]    = data.Z;
  // vars["dZdx"] = data.dZdx;
  // vars["dZdy"] = data.dZdy;

  // Depth from the grid mass, blended with the Lagrangian depth.
  // Requires ptcl_to_grd up to date with the current positions (call
  // init_particle_mesh first) and build_mass.
  //   hp_L = Mp / (rho * Ap)        (Ap already updated with exp(div(v) dt))
  //   hv_i = sum_p N_i(x_p) Mp / (rho * M_i),  hp_S = sum_i N_i(x_p) hv_i
  //   hp   = beta * hp_L + (1 - beta) * hp_S,  Ap = Mp / (rho * hp)
  // beta = 0: projected depth only. Since hp_S depends only on the positions,
  // for 0 < beta < 1 the blend relaxes hp towards hp_S with time constant
  // tau = beta * dt / (1 - beta): it filters the fast oscillations of hp_S,
  // not its slow value.
  auto height_from_grid = [&] () {
    auto & Ap = ptcls.dprops.at ("Ap");
    auto & hp = ptcls.dprops.at ("hp");
    auto & Mp = ptcls.dprops.at ("Mp");

    // Lagrangian depth, from the area updated with div(v)
    transform (policy, Mp.begin (), Mp.end (), Ap.begin (), hp_lagr.begin (),
               [&] (double m, double a) { return m / (data.rho * a); });

    // projected depth hp_S, stored in hp
    vars["hv"].assign (vars["hv"].size (), 0.0);
    ptcls.p2g (vars, {"Mp"}, {"hv"}, true);  // apply_mass = true divides by M_i
    transform (policy, vars["hv"].begin (), vars["hv"].end (), vars["hv"].begin (),
               [&] (double m) { return m / data.rho; });

    hp.assign (ptcls.num_particles, 0.0);  // g2p accumulates
    ptcls.g2p (vars, {"hv"}, {"hp"});

    // blend, then keep Ap consistent with hp (Vp = Mp / rho stays constant)
    range<idx_t> rng_p (0, ptcls.num_particles);
    for_each (policy, rng_p.begin (), rng_p.end (), [&] (idx_t ip) {
      hp[ip] = h_blend_beta * hp_lagr[ip] + (1.0 - h_blend_beta) * hp[ip];
      Ap[ip] = Mp[ip] / (data.rho * hp[ip]);
    });
  };

  // Alternative: same particle quadrature in numerator and denominator,
  // blended with the Lagrangian depth.
  //   hp_L = Mp / (rho * Ap)
  //   hv_i = sum_p N_i(x_p) Mp / (rho * sum_p N_i(x_p) Ap),  hp_S = sum_i N_i(x_p) hv_i
  //   hp   = beta * hp_L + (1 - beta) * hp_S,                 Ap   = Mp / (rho * hp)
  // hv_i is an average of the particle depths Mp/(rho Ap) weighted with N_i Ap:
  // exact for a uniform depth, also on the boundary dofs. Ap must already
  // contain the compression of the step (Lagrangian update), otherwise the
  // depth never changes. Requires ptcl_to_grd up to date.
  auto height_from_grid_area = [&] () {
    auto & Ap = ptcls.dprops.at ("Ap");
    auto & hp = ptcls.dprops.at ("hp");
    auto & Mp = ptcls.dprops.at ("Mp");

    // Lagrangian depth, from the area updated with div(v)
    transform (policy, Mp.begin (), Mp.end (), Ap.begin (), hp_lagr.begin (),
               [&] (double m, double a) { return m / (data.rho * a); });

    // projected depth hp_S, stored in hp
    vars["hv"].assign (vars["hv"].size (), 0.0);
    vars["Av"].assign (vars["Av"].size (), 0.0);
    ptcls.p2g (vars, {"Mp", "Ap"}, {"hv", "Av"});
    transform (policy, vars["hv"].begin (), vars["hv"].end (), vars["Av"].begin (),
               vars["hv"].begin (),
               [&] (double m, double a) { return a > eps ? m / (data.rho * a) : 0.0; });

    hp.assign (ptcls.num_particles, 0.0);  // g2p accumulates
    ptcls.g2p (vars, {"hv"}, {"hp"});

    // blend, then keep Ap consistent with hp (Vp = Mp / rho stays constant)
    range<idx_t> rng_p (0, ptcls.num_particles);
    for_each (policy, rng_p.begin (), rng_p.end (), [&] (idx_t ip) {
      hp[ip] = h_blend_beta * hp_lagr[ip] + (1.0 - h_blend_beta) * hp[ip];
      Ap[ip] = Mp[ip] / (data.rho * hp[ip]);
    });
  };

  // Voellmy bed friction, maximum intensity on the particles [Pa]:
  //   Fb_c = rho g h tan(phi)     Coulomb part, not zero at rest (static friction)
  //   Fb_t = rho g |v|^2 / xi     turbulent part
  // Only the intensity is computed here: direction and limit are set on the
  // nodes in step (5b), where the velocity without friction is known.
  // The atmospheric pressure term p_A tan(phi) of the paper is left out.
  auto bed_friction = [&] () {
    auto & vpx = ptcls.dprops.at ("vpx");
    auto & vpy = ptcls.dprops.at ("vpy");
    auto & hp  = ptcls.dprops.at ("hp");
    auto & norm_v  = ptcls.dprops.at ("norm_v");

    transform (policy, vpx.begin (), vpx.end (), vpy.begin (), norm_v.begin (),
               [] (double x, double y) { return std::hypot (x, y); });
    transform (policy, hp.begin (), hp.end (), ptcls.dprops.at ("Fb_c").begin (),
               [&] (double h) { return data.FRICTION_ON * data.rho * data.g * h * tan_fric_ang; });
    transform (policy, norm_v.begin (), norm_v.end (), ptcls.dprops.at ("Fb_t").begin (),
               [&] (double v) { return data.FRICTION_ON * data.rho * data.g * v * v / data.xi; });
  };

  // initial depth: same reconstruction, so that the first force uses it too
  // height_from_grid ();

  bed_friction ();  // needed by the first step, also with zero velocity

  //my_tymer.tic ("g2p");
  ptcls.g2p (vars, {"Z"}, {"Zp"});
  //my_tymer.toc ("g2p");

  ptcls.dprops.at("dZxp").assign(ptcls.num_particles, 0.0);
  ptcls.dprops.at("dZyp").assign(ptcls.num_particles, 0.0);

  //my_tymer.tic ("g2p");
  // ptcls.g2p (vars, {"dZdx","dZdy"}, {"dZxp","dZyp"});
  ptcls.g2pd (vars, {"Z"}, {"dZxp"}, {"dZyp"});

  //my_tymer.toc ("g2p");

  for (idx_t ip = 0; ip < num_particles; ++ip)
    ptcls.dprops["hpZ"][ip] = ptcls.dprops["hp"][ip] + ptcls.dprops["Zp"][ip];

  
  for (idx_t ip = 0; ip < num_particles; ++ip) {
    ptcls.dprops["F_11"][ip] = - .5 * data.rho * data.g * (ptcls.dprops["hp"][ip]);
    ptcls.dprops["F_12"][ip] = 0.0;
    ptcls.dprops["F_21"][ip] = 0.0;
    ptcls.dprops["F_22"][ip] = - .5 * data.rho * data.g * (ptcls.dprops["hp"][ip]);
  }

  int it = 0;
  const double save_interval_s = 0.25;
  //const double save_time_eps = 1.e-4;
  double next_save_time = 0.0;
  
  // Serve per avere il valore esatto dell'istante temporale salvato nei csv, non quello arrotondato nel nome
  // std::ofstream times_file ("times.txt", std::ios::trunc);
  // times_file.precision (16);


  grid.vtk_export("GRID_forZ.vts", {{"Z", vars.at("Z")}});
  dt = 1.0e-5;

  while (t < data.T) // data.T
    {

      //my_tymer.tic ("update dt");
      double max_vel_x = *std::max_element(ptcls.dprops["vpx"].begin(), ptcls.dprops["vpx"].end());
      double min_vel_x = *std::min_element(ptcls.dprops["vpx"].begin(), ptcls.dprops["vpx"].end());
      max_vel_x = std::max (std::abs(max_vel_x), std::abs(min_vel_x));

      double max_vel_y = *std::max_element(ptcls.dprops["vpy"].begin(), ptcls.dprops["vpy"].end());
      double min_vel_y = *std::min_element(ptcls.dprops["vpy"].begin(), ptcls.dprops["vpy"].end());
      max_vel_y = std::max (std::abs(max_vel_y), std::abs(min_vel_y));


//     std::vector<double> const & a=ptcls.dprops["hp"];
// std::vector<idx_t> ivect={35800,35879,35880,35950,35999};
// for (idx_t & i:ivect){
// std::cout<<" hp  "<<a[i]<<" indice part:  "<<i<<std::endl;
// }
std::cout<<"iteraz: "<<it<<", num_dof_y  "<<grid.num_dof_y()<<" num_dof_x: "<<grid.num_dof_x()<<std::endl;
// std::cout<<a.size()<<std::endl;


      double hmean   = *std::max_element (ptcls.dprops["hp"].begin(), ptcls.dprops["hp"].end());
      double max_vel = std::max(std::sqrt(data.g * hmean) + max_vel_x,
                                std::sqrt(data.g * hmean) + max_vel_y);
      cel = std::abs(max_vel);

      if (it > 0)
        dt = cfl * data.hx / (1e-2 + cel);
      std::cout << "time = " << t << "   dt = " << dt << "   cel = " << cel << std::endl;
      //my_tymer.toc ("update dt");

      // ----- output csv ------------------------------------------------------
      //my_tymer.tic ("save csv");
      if (t + 0.5 * dt >= next_save_time)
        {
          std::string filename = "nc_particles_" + std::to_string (std::lround (next_save_time * 1000)) + "ms.csv";
    #ifdef USE_COMPRESSION
          filename = filename + ".gz";
    #endif
#ifdef USE_COMPRESSION
          boost::iostreams::filtering_ostream OF;
          OF.push (boost::iostreams::gzip_compressor());
          OF.push (boost::iostreams::file_sink (filename));
#else
          std::ofstream OF (filename.c_str ());
#endif
          ptcls.print<particles_t::output_format::csv>(OF);
#ifdef USE_COMPRESSION
          boost::iostreams::close (OF);
#else
          OF.close ();
#endif
          //Da decommentare per salvare il file times.txt
          // times_file << std::lround (next_save_time * 1000) << " " << t << std::endl;
          next_save_time += save_interval_s;
        }
      ++it;


      //my_tymer.toc ("save csv");

      // (0) CONNETTIVITA' ------------------------------------------------------
      //my_tymer.tic ("reorder");
      // ptcls.init_particle_mesh ();
      //my_tymer.toc ("reorder");

      // azzeramento campi di griglia
      //my_tymer.tic ("step 0");
      for (auto &v : vars)     v.second.assign (v.second.size (), 0.0);
      for (auto &v : Plotvars) v.second.assign (v.second.size (), 0.0);
      vars["Z"]    = data.Z;
      // vars["dZdx"] = data.dZdx;  Non venivano usati, preferito g2pd
      // vars["dZdy"] = data.dZdy;
      ptcls.dprops.at("dZxp").assign(ptcls.num_particles, 0.0);
      ptcls.dprops.at("dZyp").assign(ptcls.num_particles, 0.0);
      //my_tymer.toc ("step 0");

      // (1) PROIEZIONE MP -> NODI (P2G) ---------------------------------------
      //my_tymer.tic ("p2g");
      ptcls.p2g (vars, {"Mp","mom_px","mom_py"}, {"Mv","mom_vx","mom_vy"});
      //my_tymer.toc ("p2g");

      //my_tymer.tic ("g2pd");
      ptcls.g2pd (vars, {"Z"}, {"dZxp"}, {"dZyp"});
      //my_tymer.toc ("g2pd");

      // (2) FORZE ESTERNE SUI VERTICI -----------------------------------------
      //my_tymer.tic ("step 2a");
      transform (policy, ptcls.dprops["Vp"].begin (), ptcls.dprops["Vp"].end (),
                 ptcls.dprops["dZxp"].begin (), ptcls.dprops["Fpx"].begin (),
                 [&] (double vp, double gzx) { return - data.g * vp * data.rho * gzx; });
      transform (policy, ptcls.dprops["Vp"].begin (), ptcls.dprops["Vp"].end (),
                 ptcls.dprops["dZyp"].begin (), ptcls.dprops["Fpy"].begin (),
                 [&] (double vp, double gzy) { return - data.g * vp * data.rho * gzy; });

      transform (policy, ptcls.dprops["Ap"].begin (), ptcls.dprops["Ap"].end (),
                 ptcls.dprops["Fb_c"].begin (), ptcls.dprops["Fric_pc"].begin (), std::multiplies<double> ());
      transform (policy, ptcls.dprops["Ap"].begin (), ptcls.dprops["Ap"].end (),
                 ptcls.dprops["Fb_t"].begin (), ptcls.dprops["Fric_pt"].begin (), std::multiplies<double> ());
      //my_tymer.toc ("step 2a");

      //my_tymer.tic ("p2g");
      ptcls.p2g (vars, {"Fpx","Fpy","Fric_pc","Fric_pt"}, {"FPxv","FPyv","Fric_c","Fric_t"});
      //my_tymer.toc ("p2g");

      // the bed friction is not added here: it is applied in step (5b)
      //my_tymer.tic ("step 2b");
      vars["F_ext_vx"] = vars["FPxv"];
      vars["F_ext_vy"] = vars["FPyv"];
      //my_tymer.toc ("step 2b");

      // (3) FORZE INTERNE (p2gd) e BILANCIO DI QUANTITA' DI MOTO --------------

      //my_tymer.tic ("p2gd");
      ptcls.p2gd (vars, {"F_11","F_21"}, {"F_12","F_22"}, "Vp", {"F_int_vx","F_int_vy"});
      //my_tymer.toc ("p2gd");

      //my_tymer.tic ("step 3");
      transform (policy, vars["F_ext_vx"].begin (), vars["F_ext_vx"].end (), vars["F_int_vx"].begin (), vars["Ftot_vx"].begin (), std::minus<double> ());
      transform (policy, vars["F_ext_vy"].begin (), vars["F_ext_vy"].end (), vars["F_int_vy"].begin (), vars["Ftot_vy"].begin (), std::minus<double> ());

      transform (policy, vars["Ftot_vx"].begin (), vars["Ftot_vx"].end (), vars["mom_vx"].begin (), vars["mom_vx"].begin (), [=] (double x, double y) { return dt*x + y; });
      transform (policy, vars["Ftot_vy"].begin (), vars["Ftot_vy"].end (), vars["mom_vy"].begin (), vars["mom_vy"].begin (), [=] (double x, double y) { return dt*x + y; });
      //my_tymer.toc ("step 3");

      // (4) ACCELERAZIONI E VELOCITA' NODALI ----------------------------------
      //my_tymer.tic ("step 4");
      transform (policy, vars["Ftot_vx"].begin (), vars["Ftot_vx"].end (), vars["Mv"].begin (), vars["avx"].begin (), [=] (double x, double y) { return y > eps ? x/y : 0.0; });
      transform (policy, vars["Ftot_vy"].begin (), vars["Ftot_vy"].end (), vars["Mv"].begin (), vars["avy"].begin (), [=] (double x, double y) { return y > eps ? x/y : 0.0; });
      transform (policy, vars["mom_vx"].begin (),  vars["mom_vx"].end (),  vars["Mv"].begin (), vars["vvx"].begin (), [=] (double x, double y) { return y > eps ? x/y : 0.0; });
      transform (policy, vars["mom_vy"].begin (),  vars["mom_vy"].end (),  vars["Mv"].begin (), vars["vvy"].begin (), [=] (double x, double y) { return y > eps ? x/y : 0.0; });
      //my_tymer.toc ("step 4");

      // (5) CONDIZIONI AL CONTORNO --------------------------------------------
      //my_tymer.tic ("step 5");
      for (auto icell = grid.begin_cell_sweep (); icell != grid.end_cell_sweep (); ++icell)
        {
          if ((icell->e(2) == 2) || (icell->e(3) == 3))
            for (idx_t inode = 0; inode < grid.nodes_per_cell(); ++inode) {
              vars["avx"][icell->gt(inode)]    = 0.0;
              vars["vvx"][icell->gt(inode)]    = 0.0;
              vars["mom_vx"][icell->gt(inode)] = 0.0;
            }
          if ((icell->e(0) == 0) || (icell->e(1) == 1))
            for (idx_t inode = 0; inode < grid.nodes_per_cell(); ++inode) {
              vars["avy"][icell->gt(inode)]    = 0.0;
              vars["vvy"][icell->gt(inode)]    = 0.0;
              vars["mom_vy"][icell->gt(inode)] = 0.0;
            }
        }
      //my_tymer.toc ("step 5");

      // (5b) BED FRICTION ON THE NODES ----------------------------------------
      //   v* = nodal velocity after all the other forces and the boundary
      //   conditions. The friction acts along -v* and can stop the node, but
      //   not reverse its velocity:
      //     dv = dt (Fric_c + Fric_t) / Mv          velocity it can remove
      //     v  = f v*,   f = max (0, 1 - dv / |v*|)
      //   As long as dv < |v*| this equals adding the nodal force
      //   -(Fric_c + Fric_t) v*/|v*| to Ftot. The acceleration is corrected
      //   too, so that the FLIP update of the particles contains the friction.
      //my_tymer.tic ("step 5b");
      {
        auto const & Mv     = vars.at ("Mv");
        auto const & Fric_c = vars.at ("Fric_c");
        auto const & Fric_t = vars.at ("Fric_t");
        auto & avx = vars.at ("avx");
        auto & avy = vars.at ("avy");
        auto & vvx = vars.at ("vvx");
        auto & vvy = vars.at ("vvy");
        auto & mom_vx = vars.at ("mom_vx");
        auto & mom_vy = vars.at ("mom_vy");

        range<idx_t> rng_v (0, grid.num_global_nodes ());
        for_each (policy, rng_v.begin (), rng_v.end (), [&] (idx_t iv) {
          if (Mv[iv] <= eps) return;  // empty node, velocity already zero

          const double vs = std::hypot (vvx[iv], vvy[iv]);
          const double dv = dt * (Fric_c[iv] + Fric_t[iv]) / Mv[iv];
          const double f  = vs > dv ? 1.0 - dv / vs : 0.0;

          avx[iv] += (f - 1.0) * vvx[iv] / dt;
          avy[iv] += (f - 1.0) * vvy[iv] / dt;
          vvx[iv] *= f;
          vvy[iv] *= f;
          mom_vx[iv] *= f;
          mom_vy[iv] *= f;
        });
      }
      //my_tymer.toc ("step 5b");

      // (6) RITORNO ALLE PARTICELLE (G2P) - VELOCITA' E POSIZIONE -------------
      //
      //   Blend FLIP/PIC
      //   NB: NON si azzerano vpx/vpy (servono come velocita' "vecchia" FLIP).

      //my_tymer.tic ("step 6");
      ptcls.dprops.at("apx").assign (ptcls.num_particles, 0.0);
      ptcls.dprops.at("apy").assign (ptcls.num_particles, 0.0);
      ptcls.dprops.at("vpxL").assign(ptcls.num_particles, 0.0);
      ptcls.dprops.at("vpyL").assign(ptcls.num_particles, 0.0);

      ptcls.dprops.at("vpx_dx").assign(ptcls.num_particles, 0.0);
      ptcls.dprops.at("vpy_dy").assign(ptcls.num_particles, 0.0);
      ptcls.dprops.at("vpx_dy").assign(ptcls.num_particles, 0.0);// Azzerati anche questi che sono usati per lo stress tensor
      ptcls.dprops.at("vpy_dx").assign(ptcls.num_particles, 0.0);// Azzerati anche questi che sono usati per lo stress tensor


      //my_tymer.toc ("step 6");

      //my_tymer.tic ("g2p");
      ptcls.g2p (vars, {"avx","avy","vvx","vvy"}, {"apx","apy","vpxL","vpyL"});
      //my_tymer.toc ("g2p");

      // Inserita anche questa proiezione qui, prima che siano aggiornate le posizioni delle particelle
      //my_tymer.tic ("g2pd");
      ptcls.g2pd (vars, {"vvx","vvy"}, {"vpx_dx","vpy_dx"}, {"vpx_dy","vpy_dy"});
      //my_tymer.toc ("g2pd");


      //my_tymer.tic ("step 6b");
      // FLIP: vpx <- vpx_old + dt*apx
      transform (policy, ptcls.dprops["vpx"].begin (), ptcls.dprops["vpx"].end (),
                 ptcls.dprops["apx"].begin (), ptcls.dprops["vpx"].begin (),
                 [=] (double v, double a) { return v + dt * a; });
      transform (policy, ptcls.dprops["vpy"].begin (), ptcls.dprops["vpy"].end (),
                 ptcls.dprops["apy"].begin (), ptcls.dprops["vpy"].begin (),
                 [=] (double v, double a) { return v + dt * a; });



      // blend con PIC (vpxL/vpyL)
      transform (policy, ptcls.dprops["vpx"].begin (), ptcls.dprops["vpx"].end (),
                 ptcls.dprops["vpxL"].begin (), ptcls.dprops["vpx"].begin (),
                 [=] (double vflip, double vpic) { return flip_alpha*vflip + (1.0-flip_alpha)*vpic; });
      transform (policy, ptcls.dprops["vpy"].begin (), ptcls.dprops["vpy"].end (),
                 ptcls.dprops["vpyL"].begin (), ptcls.dprops["vpy"].begin (),
                 [=] (double vflip, double vpic) { return flip_alpha*vflip + (1.0-flip_alpha)*vpic; });

      // for(int ip=num_particles-3*120; ip<num_particles; ++ip){
      //   ptcls.dprops["vpx"][ip]=ptcls.dprops["vpx"][ip] * flip_alpha2 + (1.0-flip_alpha2)*ptcls.dprops["vpxL"][ip];
      //   ptcls.dprops["vpy"][ip]=ptcls.dprops["vpy"][ip] * flip_alpha2 + (1.0-flip_alpha2)*ptcls.dprops["vpyL"][ip];
      // }



      // posizione: advezione con la velocita' blended
      transform (policy, ptcls.x.begin (), ptcls.x.end (), ptcls.dprops["vpx"].begin (),
                 ptcls.x.begin (), [=] (double x, double v) { return x + dt * v; });
      transform (policy, ptcls.y.begin (), ptcls.y.end (), ptcls.dprops["vpy"].begin (),
                 ptcls.y.begin (), [=] (double y, double v) { return y + dt * v; });

      // Mantieni le particelle dentro i confini
      for (size_t ip = 0; ip < num_particles; ++ip) {
        if (std::abs(ptcls.x[ip]-xmax) < tol/2 || ptcls.x[ip] > xmax) ptcls.x[ip] = xmax - tol;
        if (ptcls.x[ip] < 0.)                                          ptcls.x[ip] = 0.;
        if (std::abs(ptcls.y[ip]-ymax) < tol/2 || ptcls.y[ip] > ymax) ptcls.y[ip] = ymax - tol;
        if (ptcls.y[ip] < 0.)                                          ptcls.y[ip] = 0.;
      }
      //my_tymer.toc ("step 6b");

      // (7) ALTEZZA DA DIVERGENZA DI VELOCITA' --------------------------------
      

    //  std::vector<double> & a1=vars["vvx"];
    //  for (size_t i=0;i<a1.size();++i){

    //     if (a1[i]>1e-5 ){
        
    //       idx_t col_dof=i/grid.num_dof_y();
    //       idx_t row_dof =i%grid.num_dof_y();

    //       double posiz_dof_x=(col_dof-3)*0.5;
    //       double posiz_dof_y=(row_dof-3)*0.5;


    //     std::cout<<"vvx: "<<a1[i]<<"   "<<i<<" x dof: "<<posiz_dof_x<<" col dof: "<<col_dof<<" y dof: "<<posiz_dof_y<<" x ultima fila partic: "<<ptcls.x[35950]<<"  "<<std::endl;

    //     }
    //   }

      // std::vector<double> const & b1=ptcls.dprops["vpx_dx"];
      // for (idx_t i=0;i<400;++i){
      // std::cout<<"vpx_dx "<<b1[num_particles-1-400+i]<<"   "<<i<<std::endl;// Le altre sono trascurabili in confronto
      // }


      //my_tymer.tic ("step 7");
      // optim_par_corr_7, current version:
      //   1. Lagrangian update Ap <- Ap * exp(div(v) dt)   (as in optim_par_corr)
      //   2. projection of the depth and blend with the Lagrangian depth,
      //      Ap = Mp / (rho hp)                            (height_from_grid_area)
      // Previous version (kept for comparison):
      //   height_from_grid: no Lagrangian update, grid mass divided by M_i.

      // div(v) = dvx/dx + dvy/dy
      transform (policy, ptcls.dprops["vpx_dx"].begin (), ptcls.dprops["vpx_dx"].end (),
                 ptcls.dprops["vpy_dy"].begin (), div_vp.begin (), std::plus<double> ());


      // for (auto it=div_vp.begin(); it!=div_vp.end();++it){
      //     if (*it<-1.2)
      //     *it=-1.2;
          // if(*it>1.2)
          // *it=1.2;
      // }



      // std::vector<double> const & b=div_vp;
      // for (idx_t i=0;i<400;++i){
      // std::cout<<" div_vp "<<b[num_particles-1-800+i]<<" "<<b[num_particles-1-400+i]<<"   "<<i<<std::endl;
      // }
      // std::cout<<b.size()<<std::endl;

      // Aggiornamento area: Ap <- Ap * exp(div * dt)
      transform (policy, ptcls.dprops["Ap"].begin(), ptcls.dprops["Ap"].end(),
                 div_vp.begin(), ptcls.dprops["Ap"].begin(),
                 [dt](double a, double d) { return a * std::exp(d * dt); });

// std::vector<double> const & c=ptcls.dprops["Ap"];
//       for (idx_t i=0;i<400;++i){
//       std::cout<<" Ap "<<c[num_particles-1-1600+i]<<" "<<c[num_particles-1-1200+i]<<" "<<c[num_particles-1-800+i]<<" "<<c[num_particles-1-400+i]<<"   "<<i<<std::endl;
//       }
//       std::cout<<c.size()<<std::endl;


      // Clamp di Ap a un minimo fisico
      const double Ap0 = 3e-5;
      transform (policy, ptcls.dprops["Ap"].begin(), ptcls.dprops["Ap"].end(),
                 ptcls.dprops["Ap"].begin(),
                 [Ap0](double a) { return std::max(a, Ap0); });

      // hp = Mp / (rho * Ap): now done inside height_from_grid_area, after
      // the reconstruction
      // transform (policy, ptcls.dprops["Mp"].begin(), ptcls.dprops["Mp"].end(),
      //            ptcls.dprops["Ap"].begin(), ptcls.dprops["hp"].begin(),
      //            [&](double m, double a) { return m / (data.rho * a); });

      // Depth reconstruction at the new positions: the particles moved in
      // step (6), so the connectivity is rebuilt first.
      ptcls.init_particle_mesh ();
      //height_from_grid_area ();
      height_from_grid ();  // grid mass / M_i, blended with the Lagrangian depth

      // quantita' di moto particelle aggiornata
      transform (policy, ptcls.dprops["vpx"].begin (), ptcls.dprops["vpx"].end (),
                 ptcls.dprops["Mp"].begin (), ptcls.dprops["mom_px"].begin (), std::multiplies<double> ());
      transform (policy, ptcls.dprops["vpy"].begin (), ptcls.dprops["vpy"].end (),
                 ptcls.dprops["Mp"].begin (), ptcls.dprops["mom_py"].begin (), std::multiplies<double> ());
      //my_tymer.toc ("step 7");

      // (7b) BED FRICTION INTENSITY (Voellmy), applied in step (5b) of the next step
      //my_tymer.tic ("step 7b");
      bed_friction ();
      //my_tymer.toc ("step 7b");

      // (8) AGGIORNAMENTO SFORZI PARTICELLE (USL) -----------------------------
      //my_tymer.tic ("step 8");
      range<idx_t> rng(0, ptcls.num_particles);
      stress_tensor_t st(ptcls, data);
      for_each (policy, rng.begin (), rng.end (), st);

      ptcls.dprops.at("hpZ").assign(ptcls.num_particles, 0.0);
      ptcls.dprops.at("Zp").assign(ptcls.num_particles, 0.0);
      //my_tymer.toc ("step 8");

      //my_tymer.tic ("g2p");
      ptcls.g2p (vars, {"Z"}, {"Zp"});
      //my_tymer.toc ("g2p");

      //my_tymer.tic ("step 8b");
      transform (policy, ptcls.dprops["hp"].begin (), ptcls.dprops["hp"].end (), ptcls.dprops["Zp"].begin (), ptcls.dprops["hpZ"].begin (), std::plus<double> ());
      //my_tymer.toc ("step 8b");

      //my_tymer.tic ("p2g");
      ptcls.p2g (vars, std::vector<std::string>{"hp"}, std::vector<std::string>{"HV"});
      //my_tymer.toc ("p2g");

      t += dt;
    }

  //my_tymer.print_report ();

  std::string filename2 = "nc_particles_final_instant.csv";
  std::ofstream OF (filename2.c_str ());
  ptcls.print<particles_t::output_format::csv>(OF);

  return 0;
}
