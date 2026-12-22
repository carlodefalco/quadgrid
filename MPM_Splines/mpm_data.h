#ifndef HAVE_MPM_DATA
#define HAVE_MPM_DATA

#include <cstdlib>
#include <iostream>
#include <json.hpp>

struct DATA
{
  std::vector<double> x;
  std::vector<double> y;
  std::vector<double> Mp;
  std::vector<double> Ap;
  std::vector<double> vpx;
  std::vector<double> vpy;
  int Nex;
  int Ney;
  double hx;
  double hy;
  int px;
  int py;
  int rx;
  int ry;
  std::vector<double> hp;
  std::vector<double> mom_px;
  std::vector<double> mom_py;
  double g;
  double T;
  double rho;
  std::vector<double> Vp;
  double xi;       // Voellmy turbulence coefficient [m/s^2]
  double vis;      // Bingham viscosity [Pa s]
  double ty;       // Bingham yield stress tau_Y [Pa]
  std::vector<double> Z;
  // std::vector<double> dZdx;
  // std::vector<double> dZdy;
  double BINGHAM_ON;
  double FRICTION_ON;
  double CFL;
  double BC_FLAG;

  DATA (const char* filename);

};

void
from_json (const nlohmann::json &j, DATA &d)
{
   j.at("x").get_to(d.x);
  j.at("y").get_to(d.y);
  j.at("Mp").get_to(d.Mp);
  j.at("Ap").get_to(d.Ap);
  j.at("vpx").get_to(d.vpx);
  j.at("vpy").get_to(d.vpy);
  j.at("nx").get_to(d.Nex);
  j.at("ny").get_to(d.Ney);
  j.at("px").get_to(d.px);
  j.at("py").get_to(d.py);
  j.at("rx").get_to(d.rx);
  j.at("ry").get_to(d.ry);
  j.at("hx").get_to(d.hx);
  j.at("hy").get_to(d.hy);
  j.at("hp").get_to(d.hp);
  j.at("mom_px").get_to(d.mom_px);
  j.at("mom_py").get_to(d.mom_py);
  j.at("rho").get_to(d.rho);
  j.at("g").get_to(d.g);
  j.at("T").get_to(d.T);
  j.at("Vp").get_to(d.Vp);
  j.at("xi").get_to(d.xi);
  j.at("vis").get_to(d.vis);
  j.at("ty").get_to(d.ty);
  j.at("Z").get_to(d.Z);
  // j.at("dZdx").get_to(d.dZdx);
  // j.at("dZdy").get_to(d.dZdy);
  j.at("BINGHAM_ON").get_to(d.BINGHAM_ON);
  j.at("FRICTION_ON").get_to(d.FRICTION_ON);
  j.at("CFL").get_to(d.CFL);
  j.at("BC_FLAG").get_to(d.BC_FLAG);
}

DATA::DATA (const char* filename) {
  nlohmann::json json;
  std::ifstream json_file (filename);
  json_file>>json;
  json_file.close ();
  json.get_to (*this);

  // the Bingham stress divides by ty
  if (ty <= 0.0) {
    std::cerr << "DATA: ty = " << ty
              << ", it must be > 0 or we would get some NaN. \n If BINGHAM.ON = 0.0 you can put any value > 0." << std::endl;
    std::exit (EXIT_FAILURE);
  }
};

#endif
