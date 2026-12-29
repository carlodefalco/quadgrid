#ifndef PARTICLES_IMP_H
#define PARTICLES_IMP_H
#include "counter.h"

template<typename str>
void
particles_t::p2g
(std::map<std::string, device_vector_t<real_t>> & device_vars,
 std::initializer_list<str> const & pvarnames,
 std::initializer_list<str> const & gvarnames,
 bool apply_mass)  {
  using strlist = std::initializer_list<str> const &;
  p2g<strlist, strlist>
    (device_vars, pvarnames, gvarnames, apply_mass);
}

template<typename GVAR_t, typename PVAR_t, typename DPROP_t, typename P2C_t, typename GRIDM_t>
class
p2g_helper_t{

  using idx_t = particles_t::idx_t;
  const PVAR_t x;
  const PVAR_t y;
  const DPROP_t dprop;
  const P2C_t ptcl_to_grd;
  const idx_t nrows;
  const real_t hx;
  const real_t hy;
  const GRIDM_t M;
  GVAR_t gvar;

  bool apply_mass;

public :

  p2g_helper_t (const PVAR_t x_, const PVAR_t y_, const GRIDM_t M_, 
		GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_,
		const real_t hx_, const real_t hy_, const DPROP_t dprop_, bool apply_mass_)
    : x(x_), y(y_), M(M_), gvar(gvar_), 
      ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), hx(hx_), hy(hy_),
      dprop(dprop_), apply_mass(apply_mass_) {};
  
  HOST DEVICE
  void
  operator() (idx_t ip) {
    using qgt = quadgrid_t<GVAR_t>;
    real_t N = 0.0;
    auto xx = x[ip];
    auto yy = y[ip];
    auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
    auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);
    for (idx_t inode = 0; inode < 4; ++inode) {  
      N = apply_mass ? qgt::shp (xx, yy, inode, c, r, hx, hy)/M[qgt::gt(inode, c, r, nrows)] :
	    qgt::shp (xx, yy, inode, c, r, hx, hy);
      atomicAdd(&(gvar[qgt::gt(inode, c, r, nrows)]), N*dprop[ip]);
    }
  } 


};


template<typename GT, typename PT>
void
particles_t::p2g
(std::map<std::string, device_vector_t<real_t>> & device_vars,
 PT const & pvarnames,
 GT const & gvarnames,
 bool apply_mass)  {

  using idx_t = quadgrid_t<device_vector_t<real_t>>::idx_t;
  //real_t N = 0.0, xx = 0.0, yy = 0.0;
  //idx_t idx = 0;


  for (std::size_t ivar = 0; ivar < std::size(gvarnames); ++ivar) {

    #ifdef USE_THRUST
    auto & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    auto const & device_dprop = device_dprops.at(getkey(pvarnames, ivar));
    thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
    p2g_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), 
    thrust::raw_pointer_cast(device_gvar.data()), device_ptcl_to_grd.cbegin(), grid.num_rows(), grid.hx(),
    grid.hy(), device_dprop.cbegin(), apply_mass);
    #else
    auto & gvar = device_vars.at (getkey (gvarnames, ivar));
    auto const & device_dprop = device_dprops.at (getkey(pvarnames, ivar));
    range<idx_t> rng (0, this->num_particles);
    range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
    p2g_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), gvar.begin(),  device_ptcl_to_grd.cbegin(), grid.num_rows(), grid.hx(), grid.hy(), device_dprop.cbegin(), apply_mass);
    #endif

    algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);

  }

}

//p2g with custom helper
template<typename UnaryFunction>
void
particles_t::p2g
(auto policy, UnaryFunction helper){

 #ifdef USE_THRUST
 thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
 algorithm_namespace::for_each(policy, first_p, last_p, helper); 
 #else
 range<idx_t> rng (0, this->num_particles);
 range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
 algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper); 
 #endif

};


template<typename str>
void
particles_t::p2gd
(std::map<std::string, device_vector_t<real_t>> & device_vars,
 std::initializer_list<str> const & pxvarnames,
 std::initializer_list<str> const & pyvarnames,
 std::string const &area,
 std::initializer_list<str> const & gvarnames,
 bool apply_mass)  {
  using strlist = std::initializer_list<str> const &;
  p2gd<strlist, strlist>
    (device_vars, pxvarnames, pyvarnames, area, gvarnames, apply_mass);
}

template<typename GVAR_t, typename PVAR_t, typename P2C_t, typename DPROPX_t, typename DPROPY_t, typename DPROPAREA_t, typename GRIDM_t>
class
p2gd_helper_t{

  using idx_t = particles_t::idx_t;
  const PVAR_t x;
  const PVAR_t y;
  const DPROPX_t dpropx;
  const DPROPY_t dpropy;
  const DPROPAREA_t dproparea;
  const P2C_t ptcl_to_grd;
  const idx_t nrows;
  const real_t hx;
  const real_t hy;
  const GRIDM_t M;
  GVAR_t gvar;

  bool apply_mass;

public :

  p2gd_helper_t (const PVAR_t x_, const PVAR_t y_,  const GRIDM_t M_,
		GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_,
		const real_t hx_, const real_t hy_, const DPROPX_t dpropx_, const DPROPY_t dpropy_, const DPROPAREA_t dproparea_, bool apply_mass_)
    : x(x_), y(y_), M(M_), gvar(gvar_), 
      ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), hx(hx_), hy(hy_),
      dpropx(dpropx_), dpropy(dpropy_), dproparea(dproparea_), apply_mass(apply_mass_) {};
  
  DEVICE
  void
  operator() (idx_t ip) {
    using qgt = quadgrid_t<GVAR_t>;
    real_t Nx = 0.0, Ny = 0.0;
    auto xx = x[ip];
    auto yy = y[ip];
    auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
    auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);
    for (idx_t inode = 0; inode < 4; ++inode) {  
      Nx = apply_mass ? qgt::shg (xx, yy, 0, inode, c, r, hx, hy) / M[qgt::gt(inode, c, r, nrows)] :
	    qgt::shg (xx, yy, 0, inode, c, r, hx, hy);
      Ny = apply_mass ? qgt::shg (xx, yy, 1, inode, c, r, hx, hy) / M[qgt::gt(inode, c, r, nrows)] :
      qgt::shg (xx, yy, 1, inode, c, r, hx, hy);

      atomicAdd(&(gvar[qgt::gt(inode, c, r, nrows)]), (Nx*dpropx[ip] + Ny*dpropy[ip])*dproparea[ip]);
    }
  } 


};


template<typename GT, typename PT>
void
particles_t::p2gd
(std::map<std::string, device_vector_t<real_t>> & device_vars,
 PT const & pxvarnames,
 PT const & pyvarnames,
 std::string const &area,
 GT const & gvarnames,
 bool apply_mass)  {

  using idx_t = quadgrid_t<device_vector_t<real_t>>::idx_t;
  //real_t xx = 0.0, yy = 0.0, Nx = 0.0, Ny = 0.0;

  for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar) {

    #ifdef USE_THRUST
    auto & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    auto const & device_dpropx = device_dprops.at (getkey(pxvarnames, ivar));
    auto const & device_dpropy = device_dprops.at (getkey(pyvarnames, ivar));
    auto const & device_dproparea = device_dprops.at (area);

    thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
    
    p2gd_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), 
    thrust::raw_pointer_cast(device_gvar.data()), device_ptcl_to_grd.cbegin(), grid.num_rows(), grid.hx(),
    grid.hy(), device_dpropx.cbegin(), device_dpropy.cbegin(), device_dproparea.cbegin(), apply_mass);

    #else
    auto & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    auto const & device_dpropx = device_dprops.at (getkey(pxvarnames, ivar));
    auto const & device_dpropy = device_dprops.at (getkey(pyvarnames, ivar));
    auto const & device_dproparea = device_dprops.at (area);

    range<idx_t> rng (0, this->num_particles);
    range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
    p2gd_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), device_gvar.begin(), device_ptcl_to_grd.cbegin(), grid.num_rows(), grid.hx(), grid.hy(), 
    device_dpropx.cbegin(), device_dpropy.cbegin(), device_dproparea.cbegin(), apply_mass);
    #endif

    algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);

    /*for (idx_t ip = 0; ip <= this->num_particles; ++ip) {
      xx = x[ip];
      yy = y[ip];
      auto icell = grid[ptcl_to_grd[ip]];
      for (idx_t inode = 0; inode < 4; ++inode) {
        Nx = icell.shg (xx, yy, 0, inode);
        Ny = icell.shg (xx, yy, 1, inode);
        gvar[icell.gt(inode)] += (Nx * dpropx[ip] + Ny * dpropy[ip]) * dproparea[ip];
      }
    }*/

  }

  /*if (apply_mass)
    for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar)
      for (idx_t ii = 0; ii < M.size (); ++ii) {
        device_vars[getkey(gvarnames, ivar)][ii]  /= M[ii];
      }*/

}

//P2GD with custom helper
template<typename UnaryFunction>
void
particles_t::p2gd
(auto policy, UnaryFunction helper){
 
 #ifdef USE_THRUST
 thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
 algorithm_namespace::for_each(policy, first_p, last_p, helper);
 #else
 range<idx_t> rng (0, this->num_particles);
 range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
 algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);
 #endif
 
 };


template<typename str>
void
particles_t::g2p
(const std::map<std::string, device_vector_t<real_t>> & device_vars,
 std::initializer_list<str> const & gvarnames,
 std::initializer_list<str> const & pvarnames,
 bool apply_mass) {
  using strlist = std::initializer_list<str> const &;
  g2p<strlist, strlist> (device_vars, gvarnames,
                         pvarnames, apply_mass);
}

//! @brief Template class for the implementation
//! of the `g2p` method.
template<typename GVAR_t, typename PVAR_t, typename P2C_t, typename GRIDM_t, typename DPROP_t>
class
g2p_helper_t {

  using idx_t = particles_t::idx_t;
  const PVAR_t x;
  const PVAR_t y;
  const GRIDM_t M;
  const GVAR_t gvar;
  const P2C_t ptcl_to_grd;
  const idx_t nrows;
  const real_t hx;
  const real_t hy;
  DPROP_t dprop;
  bool apply_mass;
  
public :

  g2p_helper_t (const PVAR_t x_, const PVAR_t y_, GRIDM_t M_,
		const GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_,
		const real_t hx_, const real_t hy_, DPROP_t dprop_, bool apply_mass_)
    : x(x_), y(y_), M(M_), gvar(gvar_),
      ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), hx(hx_), hy(hy_),
      dprop(dprop_), apply_mass(apply_mass_) {};
  
  DEVICE
  void
  operator() (idx_t ip) {
    using qgt = quadgrid_t<GVAR_t>;
    real_t N = 0.0;
    auto xx = x[ip];
    auto yy = y[ip];
    auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
    auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);
    dprop[ip] = 0.;
    for (idx_t inode = 0; inode < 4; ++inode) {  
      N = apply_mass ? qgt::shp (xx, yy, inode, c, r, hx, hy) * M[qgt::gt(inode, c, r, nrows)] :
	qgt::shp (xx, yy, inode, c, r, hx, hy);
      dprop[ip] += N * gvar[qgt::gt(inode, c, r, nrows)];
    }
  }  
};


template<typename GT, typename PT>
void
particles_t::g2p
(const std::map<std::string, device_vector_t<real_t>>& device_vars,
 GT const & gvarnames,
 PT const & pvarnames,
 bool apply_mass) {

  using idx_t = particles_t::idx_t;
  //real_t N = 0.0, xx = 0.0, yy = 0.0;
  //idx_t idx = 0;

  for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar) {

    #ifdef USE_THRUST
    auto & device_dprop = device_dprops.at(getkey(pvarnames, ivar));
    auto const & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
    g2p_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), device_gvar.cbegin(),
    device_ptcl_to_grd.cbegin(), grid.num_rows (), grid.hx (), grid.hy (), thrust::raw_pointer_cast(device_dprop.data()), apply_mass);
    #else
    auto & device_dprop = device_dprops.at (getkey (pvarnames, ivar));
    auto const & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    range<idx_t> rng (0, this->num_particles);
    range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
    g2p_helper_t helper (device_x.cbegin (), device_y.cbegin (),device_grid_M.cbegin(),
    			 device_gvar.cbegin (), device_ptcl_to_grd.cbegin (),
    			 grid.num_rows (), grid.hx (), grid.hy (),
    			 device_dprop.begin (), apply_mass);
    #endif
    
    algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);
    
  }
}

//g2p with custom helper
template<typename UnaryFunction>
void
particles_t::g2p
 (auto policy, UnaryFunction helper){
 
  #ifdef USE_THRUST
  thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
  algorithm_namespace::for_each(policy, first_p, last_p, helper);
  #else
  range<idx_t> rng (0, this->num_particles);
  range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
  algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);
  #endif
 
 
};



template<typename str>
void
particles_t::g2pd
(const std::map<std::string, device_vector_t<real_t>>& device_vars,
 std::initializer_list<str> const & gvarnames,
 std::initializer_list<str> const & pxvarnames,
 std::initializer_list<str> const & pyvarnames,
 bool apply_mass) {
  using strlist = std::initializer_list<str> const &;
  g2pd<strlist, strlist> (device_vars, gvarnames, pxvarnames,
                          pyvarnames, apply_mass);
}

//! @brief Template class for the implementation
//! `g2pd` method.
template<typename GVAR_t, typename PVAR_t, typename P2C_t, typename GRIDM_t, typename DPROP_t>
class
g2pd_helper_t {

  using idx_t = particles_t::idx_t;
  const PVAR_t x;
  const PVAR_t y;
  const GRIDM_t M;
  const GVAR_t gvar;
  const P2C_t ptcl_to_grd;
  const idx_t nrows;
  const real_t hx;
  const real_t hy;
  DPROP_t dpropx;
  DPROP_t dpropy;
  bool apply_mass;
  
public :

  g2pd_helper_t (const PVAR_t x_, const PVAR_t y_, const GRIDM_t M_,
		 const GVAR_t gvar_, const P2C_t ptcl_to_grd_, const idx_t nrows_,
		 const real_t hx_, const real_t hy_, DPROP_t dpropx_, DPROP_t dpropy_,
		 bool apply_mass_)
    : x(x_), y(y_), M(M_), gvar(gvar_),
      ptcl_to_grd(ptcl_to_grd_), nrows(nrows_), hx(hx_), hy(hy_),
      dpropx(dpropx_), dpropy(dpropy_), apply_mass(apply_mass_) {};
  
  DEVICE
  void
  operator() (idx_t ip) {
    using qgt = quadgrid_t<GVAR_t>;
    real_t Nx = 0.0, Ny = 0.0;
    auto xx = x[ip];
    auto yy = y[ip];
    auto r = qgt::gind2row (ptcl_to_grd[ip], nrows);
    auto c = qgt::gind2col (ptcl_to_grd[ip], nrows);

    for (idx_t inode = 0; inode < 4; ++inode) {
      Nx = apply_mass ?
	qgt::shg (xx, yy, 0, inode, c, r, hx, hy) * M[qgt::gt(inode, c, r, nrows)] :
	qgt::shg (xx, yy, 0, inode, c, r, hx, hy);
      Ny = apply_mass ?
	qgt::shg (xx, yy, 1, inode, c, r, hx, hy) * M[qgt::gt(inode, c, r, nrows)] :
	qgt::shg (xx, yy, 1, inode, c, r, hx, hy);
      dpropx[ip] += Nx * gvar[qgt::gt(inode, c, r, nrows)];
      dpropy[ip] += Ny * gvar[qgt::gt(inode, c, r, nrows)];

    }
  } 
};
  
template<typename GT, typename PT>
void
particles_t::g2pd
(const std::map<std::string, device_vector_t<real_t>>& device_vars,
 GT const & gvarnames,
 PT const & pxvarnames,
 PT const & pyvarnames,
 bool apply_mass) {

  using idx_t = quadgrid_t<vector_t<real_t>>::idx_t;
  //real_t Nx = 0.0, Ny = 0.0, xx = 0.0, yy = 0.0;

  for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar) {


    // for (idx_t ip = 0; ip <= this->num_particles; ++ip) {
    //   xx = x[ip];
    //   yy = y[ip];
    //   auto icell = grid[ptcl_to_grd[ip]];
    //   for (idx_t inode = 0; inode < 4; ++inode) {
    //     Nx = apply_mass ?
    //       icell.shg(xx, yy, 0, inode) * M[icell.gt(inode)] :
    //       icell.shg(xx, yy, 0, inode);
    //     Ny = apply_mass ?
    //       icell.shg(xx, yy, 1, inode) * M[icell.gt(inode)] :
    //       icell.shg(xx, yy, 1, inode);
    //     dpropx[ip] += Nx * gvar[icell.gt(inode)];
    //     dpropy[ip] += Ny * gvar[icell.gt(inode)];
    //   }
    // }


     
    #ifdef USE_THRUST
    auto const & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    auto & device_dpropx = device_dprops.at (getkey (pxvarnames, ivar));
    auto & device_dpropy = device_dprops.at (getkey (pyvarnames, ivar));
    thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);
    g2pd_helper_t helper(device_x.cbegin(), device_y.cbegin(), device_grid_M.cbegin(), device_gvar.cbegin(),
    device_ptcl_to_grd.cbegin(), grid.num_rows (), grid.hx (), grid.hy (), thrust::raw_pointer_cast(device_dpropx.data()), 
    thrust::raw_pointer_cast(device_dpropy.data()), apply_mass);

    #else
    auto const & device_gvar = device_vars.at (getkey (gvarnames, ivar));
    auto & device_dpropx = device_dprops.at (getkey (pxvarnames, ivar));
    auto & device_dpropy = device_dprops.at (getkey (pyvarnames, ivar));

    range<idx_t> rng (0, this->num_particles);
    range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
    g2pd_helper_t helper (device_x.cbegin (), device_y.cbegin (), device_grid_M.cbegin (),
    			 device_gvar.cbegin (), device_ptcl_to_grd.cbegin (),
    			 grid.num_rows (), grid.hx (), grid.hy (),
    			 device_dpropx.begin (), device_dpropy.begin (), apply_mass);
    #endif
    
    algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);

  }
}


//g2pd with custom helper
template<typename UnaryFunction>
void
particles_t::g2pd
 (auto policy, UnaryFunction helper){
 
 #ifdef USE_THRUST
 thrust::counting_iterator<idx_t> first_p(0), last_p(this -> num_particles);  
 algorithm_namespace::for_each(policy, first_p, last_p, helper);
 #else
 range<idx_t> rng (0, this->num_particles);
 range<idx_t>::iterator first_p = rng.begin(), last_p = rng.end();
 algorithm_namespace::for_each(device_exec_policy, first_p, last_p, helper);
 #endif
 
 };



// Updates 'device_ptcl_to_grd'
class
particles_t::update_ptcl_to_grd_device{
 
public:
 
  static
  void
  update(particles_t& p){
  ptcl_to_grd_update_t p2gu (algorithm_namespace::raw_pointer_cast(p.device_ptcl_to_grd.data ()), algorithm_namespace::raw_pointer_cast(p.device_x.data ()),
                             algorithm_namespace::raw_pointer_cast(p.device_y.data ()), p.grid.hx (), p.grid.hy (), p.grid.num_rows ());
  #ifdef USE_THRUST
  thrust::counting_iterator<idx_t> first_p(0), last_p(p.num_particles);
  thrust::for_each(device_exec_policy, first_p, last_p, p2gu);
  #else
  range rng (0, p.num_particles);
  std::for_each(rng.begin(), rng.end(), p2gu);
  #endif
}};
 


//Updates 'host_ptcl_to_grd'
class
particles_t::update_ptcl_to_grd_host{
 
public:

 static 
 void 
 update(particles_t& p){
    ptcl_to_grd_update_t p2gu (p.ptcl_to_grd.begin (), p.x.begin (), p.y.begin (), p.grid.hx(), p.grid.hy(), p.grid.num_rows() );
    range rng (0, p.num_particles);
    std::for_each(rng.begin(), rng.end(), p2gu);}
 
 };

template<class backend>
void
particles_t::update_ptcl_to_grd () {
  backend::update(*this);
};


template<typename str>
void
particles_t::p2g_print
(std::map<std::string, vector_t<real_t>> & vars,
 std::initializer_list<str> const & pvarnames,
 std::initializer_list<str> const & gvarnames,
 bool apply_mass) const {
  using strlist = std::initializer_list<str> const &;
  p2g_print<strlist, strlist>
    (vars, pvarnames, gvarnames, apply_mass);
}

template<typename GT, typename PT>
void
particles_t::p2g_print
(std::map<std::string, vector_t<real_t>> & vars,
 PT const & pvarnames,
 GT const & gvarnames,
 bool apply_mass) const {

  using idx_t = quadgrid_t<std::vector<double>>::idx_t;
  double N = 0.0, xx = 0.0, yy = 0.0;


  for (std::size_t ivar = 0; ivar < std::size(gvarnames); ++ivar) {
    auto & gvar = vars[getkey(gvarnames, ivar)];
    auto const & dprop = dprops.at (getkey(pvarnames, ivar));

    for (idx_t ip = 0; ip <= this->num_particles; ++ip) {
      xx = x[ip];
      yy = y[ip];
      auto icell = grid[ptcl_to_grd[ip]];
      for (idx_t inode = 0; inode < 4; ++inode) {
        N = icell.shp(xx, yy, inode) * dprop[ip];
	gvar[icell.gt(inode)] += N;
      }
    }
  }

  if (apply_mass)
    for (std::size_t ivar = 0; ivar < std::size (gvarnames); ++ivar)
      for (idx_t ii = 0; ii < M.size (); ++ii) {
        vars[getkey(gvarnames, ivar)][ii]  /= M[ii];
      }
}

template<>
void
particles_t::print<particles_t::output_format::octave_ascii>
(std::ostream & os) const;

template<>
void
particles_t::print<particles_t::output_format::json>
(std::ostream & os) const;

template<>
void
particles_t::print<particles_t::output_format::csv>
(std::ostream & os) const;

#endif
