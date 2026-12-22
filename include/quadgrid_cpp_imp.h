//#include "quadgrid_cpp.h"// Da rimuovere

template <class T>
std::vector<double>
quadgrid_t<T>::build_mass() const{

std::vector<double> M(num_global_nodes());

std::vector<double> const & knot_vect_x = knot_vector_x();
std::vector<double> const & knot_vect_y = knot_vector_y();

for(idx_t inode=0; inode<num_global_nodes();++inode){
  // Integral of the 1D Bsplines of degree p
  double I_x= (knot_vect_x[gind2col(inode,num_dof_y())+ px() +1] - knot_vect_x[gind2col(inode,num_dof_y())]) / (px()+1);
  double I_y= (knot_vect_y[gind2row(inode,num_dof_y())+ py() +1] - knot_vect_y[gind2row(inode,num_dof_y())]) / (py()+1);

  M[inode] = I_x * I_y;
}

return M;
}








template <class T>
typename quadgrid_t<T>::cell_iterator
quadgrid_t<T>::begin_cell_sweep () {
  current_cell.reset ();
  return cell_iterator (&current_cell);
}



template <class T>
const typename quadgrid_t<T>::cell_iterator
quadgrid_t<T>::begin_cell_sweep () const {
  current_cell.reset ();
  return cell_iterator (&current_cell);
}


// Non so se sia utile, inoltre p e r rimangono fissati, volendo cambiare

template <class T>
void
quadgrid_t<T>::set_sizes (idx_t numrows, idx_t numcols,
                          double hx, double hy) {
  grid_properties.numrows = numrows;
  grid_properties.numcols = numcols;
  grid_properties.hx = hx;
  grid_properties.hy = hy;
  grid_properties.start_cell_row = 0;
  grid_properties.end_cell_row = numrows - 1;
  grid_properties.start_cell_col = 0;
  grid_properties.end_cell_col = numcols - 1;
  grid_properties.start_owned_nodes = 0;

  grid_properties.num_dof_x = (grid_properties.numcols - 1) * (grid_properties.px - grid_properties.rx) + grid_properties.px + 1;
  grid_properties.num_dof_y = (grid_properties.numrows - 1) * (grid_properties.py - grid_properties.ry) + grid_properties.py + 1;
  grid_properties.num_owned_nodes = grid_properties.num_dof_x * grid_properties.num_dof_y;

  grid_properties.knot_vect_x = Init_knot_vector(hx,numcols,grid_properties.px,grid_properties.rx);
  grid_properties.knot_vect_y = Init_knot_vector(hy,numrows,grid_properties.py,grid_properties.ry);


}


template <class T>
void
quadgrid_t<T>::cell_iterator::operator++ () {
  static idx_t tmp;
  if (data != nullptr) {
    tmp =  data->rowidx + data->num_rows () *  data->colidx + 1;
    if (tmp > (data->end_cell_row () +
               data->num_rows () * data->end_cell_col ()))
      data = nullptr;
    else {
      data->rowidx = tmp % data->num_rows ();
      data->colidx = tmp / data->num_rows ();
      data->global_cell_idx = tmp;
      data->local_cell_idx = tmp -
        (data->start_cell_row () +
         data->num_rows () * data->start_cell_col ());
    }
  }
};

template <class T>
const typename quadgrid_t<T>::cell_t&
quadgrid_t<T>::operator[] (idx_t tmp) const {
  assert (tmp >= 0);
  assert (tmp <= (current_cell.end_cell_row () +
                  current_cell.num_rows () * current_cell.end_cell_col ()));
  current_cell.rowidx = tmp % current_cell.num_rows ();
  current_cell.colidx = tmp / current_cell.num_rows ();
  current_cell.global_cell_idx = tmp;
  current_cell.local_cell_idx = tmp -
    (current_cell.start_cell_row () +
     current_cell.num_rows () * current_cell.start_cell_col ());
  return current_cell;
};


// To be reviewed if actually to use (LS)
template <class T>
void
quadgrid_t<T>::neighbor_iterator::operator++ () {
  static idx_t tmp = 0;
  if (this->data != nullptr) {
    tmp = ++face_idx;
    if (tmp >= quadgrid_t<T>::cell_t::edges_per_cell) {
      this->data = nullptr;
      face_idx = -1;
    }
    else {
      switch (face_idx) {
      case 0 :
        if (this->data->rowidx == 0)
          face_idx++;
        else {
          this->data->rowidx = tmp % this->data->num_rows ();
          this->data->colidx = tmp / this->data->num_rows ();
          this->data->global_cell_idx = tmp;
          this->data->local_cell_idx = tmp -
            (this->data->start_cell_row () +
             this->data->num_rows () * this->data->start_cell_col ());
        }
        break;
      case 1 :
        if (this->data->rowidx == this->data->num_rows () - 1)
          face_idx++;
        else {


        }
        break;
      case 2 :
        if (this->data->colidx == 0)// changed from 1 to 0
          face_idx++;
        else {


        }
        break;
      case 3 :
        if (this->data->colidx == this->data->num_cols () - 1) {
          face_idx = -1;
          this->data = nullptr;
        }
        else {


        }
        break;
      }
      this->data->rowidx = tmp % this->data->num_rows ();
      this->data->colidx = tmp / this->data->num_rows ();
      this->data->global_cell_idx = tmp;
      this->data->local_cell_idx = tmp -
        (this->data->start_cell_row () +
         this->data->num_rows () * this->data->start_cell_col ());
    }
  }
};



// To change for parallel implementation
template <class T>
typename quadgrid_t<T>::idx_t
quadgrid_t<T>::num_local_cells () const {
  return grid_properties.numrows*grid_properties.numcols;
}
/* should be:
rows_local = end_cell_row - start_cell_row + 1
cols_local = end_cell_col - start_cell_col + 1
num_local_cells = rows_local * cols_local
*/



template <class T>
typename quadgrid_t<T>::idx_t
quadgrid_t<T>::num_global_cells () const {
  return grid_properties.numrows*grid_properties.numcols;
}



template <class T>
typename quadgrid_t<T>::idx_t
quadgrid_t<T>::num_global_nodes () const {

  return grid_properties.num_dof_x*grid_properties.num_dof_y;

}

// To change for parallel implementation
template <class T>
typename quadgrid_t<T>::idx_t
quadgrid_t<T>::num_local_nodes () const {
  return num_global_nodes();
}


// template <class T>
// typename quadgrid_t<T>::idx_t
// quadgrid_t<T>::cell_t::t (typename quadgrid_t<T>::idx_t inode) const {
//   static idx_t glob = 0;
//   glob = gt (inode);
//   // should check that inode < 4 in an efficient way
//   if (glob < grid_properties.start_owned_nodes
//       || glob >= (grid_properties.start_owned_nodes
//                   + grid_properties.num_owned_nodes))
//     return (glob);
//   else
//     return (glob - grid_properties.start_owned_nodes);
// }


//-----------------------------------
//
//   Numbering of nodes and edges :
//
//              1
//              |
//              V
// 1 -> O---------------O <- 3
//      |               |
//      |               |
// 2 -> |               | <- 3
//      |               |
//      |               |
// 0 -> O---------------O <- 2
//              ^
//              |
//              0
//
//-----------------------------------

// template <class T>
// double
// quadgrid_t<T>::cell_t::p (typename quadgrid_t<T>::idx_t idir,
//                           typename quadgrid_t<T>::idx_t inode) const {

//   return quadgrid_t::p (idir, inode, this->col_idx (), this->row_idx (),
// 			grid_properties.hx, grid_properties.hy);
  
// }


template <class T>
typename quadgrid_t<T>::idx_t
quadgrid_t<T>::cell_t::e (typename quadgrid_t<T>::idx_t iedge) const {
  // should check that iedge < 4 in an efficient way

  if (row_idx () == 0 && iedge == 0)
    return 0;

  if (row_idx () == num_rows () - 1 && iedge == 1)
    return 1;

  if (col_idx () == 0 && iedge == 2)
    return 2;

  if (col_idx () == num_cols () - 1 && iedge == 3)
    return 3;

  return (NOT_ON_BOUNDARY);
}


template <class T>
double
quadgrid_t<T>::cell_t::shp (double x, double y, idx_t inode) const {

    return quadgrid_t::shp (x, y, inode, col_idx (), row_idx (), grid_properties.px, grid_properties.py, 
     grid_properties.rx, grid_properties.ry, grid_properties.knot_vect_x, grid_properties.knot_vect_y);
};


template <class T>
double
quadgrid_t<T>::cell_t::shg (double x, double y, idx_t idir, idx_t inode) const {
  
    return quadgrid_t::shg (x, y, idir, inode, col_idx (), row_idx (),
    grid_properties.px, grid_properties.py, grid_properties.rx, grid_properties.ry, 
    grid_properties.knot_vect_x, grid_properties.knot_vect_y);
  
};




template <class T>
void
quadgrid_t<T>::vtk_export (const char *filename,
                           const std::map<std::string, T> & f) const {

  std::ofstream ofs (filename, std::ofstream::out);

  const idx_t nx = num_cols ();
  const idx_t ny = num_rows ();
  const idx_t num_points_y = ny + 1;
  const std::size_t num_dofs = static_cast<std::size_t> (num_global_nodes ());

  // Each field holds B-spline coefficients and is evaluated at the grid vertices.
  // Fields whose size differs from the number of dofs are skipped.
  std::map<std::string, std::vector<double>> on_grid;
  for (auto const & ff : f) {
    if (ff.second.size () != num_dofs) {
      std::cerr << "quadgrid_t::vtk_export: field " << ff.first << " has "
                << ff.second.size () << " values instead of " << num_dofs
                << ", skipped" << std::endl;
      continue;
    }
    on_grid[ff.first].assign ((nx + 1) * (ny + 1), 0.0);
  }

  // (coefficients, values on the grid) pairs, to avoid map lookups in the loop
  std::vector<std::pair<const T *, std::vector<double> *>> fields;
  for (auto & og : on_grid)
    fields.emplace_back (&f.at (og.first), &og.second);
  for (idx_t ii = 0; ii <= ny; ++ii) {
    double tol=1e-3;
    idx_t ridx = ii;
    double y = hy () * ii;
    if(ii == ny && ny > 0){
      ridx = ny-1;
      y=y-tol;}
    for (idx_t jj = 0; jj <= nx; ++jj) {
      idx_t cidx = jj;
      double x = hx () * jj;
      if(jj == nx && nx > 0){
        cidx= nx-1;
        x= x-tol;
      }
      const idx_t ipoint = quadgrid_t::sub2gind (ii, jj, num_points_y);

      for (idx_t inode = 0; inode < nodes_per_cell (); ++inode) {
        const idx_t gidx = quadgrid_t::gt (inode, cidx, ridx,
                                           grid_properties.num_dof_y,
                                           grid_properties.px,
                                           grid_properties.py,
                                           grid_properties.rx,
                                           grid_properties.ry);
        const double N = quadgrid_t::shp (x, y, inode,
                                          cidx, ridx,
                                          grid_properties.px,
                                          grid_properties.py,
                                          grid_properties.rx,
                                          grid_properties.ry,
                                          grid_properties.knot_vect_x,
                                          grid_properties.knot_vect_y);
        for (auto & fld : fields)
          (*fld.second)[ipoint] += N * (*fld.first)[gidx];
      }
    }
  }

  // This is the XML format of a VTS file to write :

  ofs <<
    "<VTKFile type=\"StructuredGrid\" version=\"StructuredGrid\" byte_order=\"LittleEndian\">\n\
    <StructuredGrid WholeExtent=\"0 " << nx << " 0 " << ny << " 0 0\">\n \
      <Piece Extent=\"0 " << nx << " 0 " << ny << " 0 0\">\n";

  // Active scalar: Z if present, otherwise the first field
  if (on_grid.empty ())
    ofs << "      <PointData>\n";
  else
    ofs << "      <PointData Scalars=\""
        << (on_grid.count ("Z") ? std::string ("Z") : on_grid.begin ()->first)
        << "\">\n";

  for (auto const & og : on_grid) {
    ofs << "        <DataArray type=\"Float64\" Name=\"" << og.first << "\" format=\"ascii\">\n        ";
    for (idx_t ii = 0; ii <= ny; ++ii) {
      for (idx_t jj = 0; jj <= nx; ++jj) {
        ofs << og.second[quadgrid_t::sub2gind (ii, jj, num_points_y)] << " ";
      }
    }
    ofs << std::endl << "        </DataArray>" << std::endl;
  }

  ofs << "      </PointData>\n";

  // Point elevation: Z if present, otherwise 0
  auto const iz = on_grid.find ("Z");
  const std::vector<double> * z_on_grid = (iz != on_grid.end ()) ? &iz->second : nullptr;

  ofs << "      <Points>\n        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (idx_t ii = 0; ii <= ny; ++ii) {
    ofs << "          ";
    for (idx_t jj = 0; jj <= nx; ++jj) {
      ofs << std::setprecision(16)
          << hx () * jj << " "
          << hy () * ii << " "
          //<< " 0 ";
          << (z_on_grid ? (*z_on_grid)[quadgrid_t::sub2gind (ii, jj, num_points_y)] : 0.0) << " ";
    }
    ofs << std::endl;
  }
  ofs << "        </DataArray>\n      </Points>\n";


  ofs <<
    "    </Piece>\n\
  </StructuredGrid>\n\
</VTKFile>\n";

  ofs.close ();
}


template <class T>
void
quadgrid_t<T>::octave_ascii_export
(const char *filename,
 std::map<std::string, T> const & vars) const {

  std::ofstream os (filename, std::ofstream::out);

  const idx_t ndof_x = num_dof_x ();
  const idx_t ndof_y = num_dof_y ();
  const idx_t ndof = ndof_x * ndof_y;

  os << "# name: meta" << std::endl
    << "# type: scalar struct" << std::endl
    << "# ndims: 2" << std::endl
    << "1 1" << std::endl
    << "# length: 3" << std::endl;

  os << "# name: knot_vect_x" << std::endl
    << "# type: matrix" << std::endl
    << "# rows: 1" << std::endl
    << "# columns: " << knot_vector_x ().size () << std::endl;
  for (auto const & kk : knot_vector_x ()) {
   os << std::setprecision(16) << kk << " ";
  }
  os << std::endl;

  os << "# name: knot_vect_y" << std::endl
    << "# type: matrix" << std::endl
    << "# rows: 1" << std::endl
    << "# columns: " << knot_vector_y ().size () << std::endl;
  for (auto const & kk : knot_vector_y ()) {
   os << std::setprecision(16) << kk << " ";
  }
  os << std::endl;

  os << "# name: dof_global_index" << std::endl
    << "# type: matrix" << std::endl
    << "# rows: " << ndof_y << std::endl
    << "# columns: " << ndof_x << std::endl;
  for (idx_t ii = 0; ii < ndof_y; ++ii) {
    for (idx_t jj = 0; jj < ndof_x; ++jj) {
      os << grid_properties.start_owned_nodes
         + quadgrid_t::sub2gind (ii, jj, ndof_y) << " ";
    }
    os << std::endl;
  }
  os << std::endl;


  os << "# name: vars" << std::endl
     << "# type: scalar struct" << std::endl
     << "# ndims: 2" << std::endl
     << "1 1" << std::endl
     << "# length: " << vars.size () << std::endl;


  for (auto const & ii : vars) {
    os << "# name: " << ii.first << std::endl
       << "# type: matrix" << std::endl
     << "# rows: " << ndof_y << std::endl
     << "# columns: " << ndof_x << std::endl;

    for (idx_t irow = 0; irow < ndof_y; ++irow) {
      for (idx_t jcol = 0; jcol < ndof_x; ++jcol) {
       os << std::setprecision(16)
         << ii.second[quadgrid_t::sub2gind (irow, jcol, ndof_y)] << " ";
      }
      os << std::endl;
    }
  }
  os << std::endl;

  os.close ();
}



