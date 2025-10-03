#ifndef TYPES_H
#define TYPES_H

#include <Kokkos_Core.hpp>

// Fundamental types ///////////////////////////////////////////////////////////////////////////////////////////////////
// Scalars and scalar related
using scalar = double;  ///< Alias for the scalar type used in the simulation
using scal = scalar;  ///< Shortcut for scalar alias
// Math vector types
using scal2 = scalar[2];  ///< Alias for a 2D vector of scalars
using scal3 = scalar[3];  ///< Alias for a 3D vector of scalars

// Kokkos helpers //////////////////////////////////////////////////////////////////////////////////////////////////////
// Boolean views/ masks
using dBoolView = Kokkos::View<bool*, Kokkos::DefaultExecutionSpace::memory_space>;  ///< View for boolean masks on default memory space
using hBoolView = dBoolView::HostMirror;  ///< View for boolean masks on host memory space

// Scalar views
using dScalView = Kokkos::View<scal*, Kokkos::DefaultExecutionSpace::memory_space>;  ///< View for scalars on default memory space
using hScalView = dScalView::HostMirror;  ///< View for scal on host memory space
using dScal3View = Kokkos::View<scal3*, Kokkos::DefaultExecutionSpace::memory_space>;  ///< View for 3D vectors of scalars on default memory space
using hScal3View = dScal3View::HostMirror;  ///< View for 3D vectors of scalars on host memory space

#endif //TYPES_H
