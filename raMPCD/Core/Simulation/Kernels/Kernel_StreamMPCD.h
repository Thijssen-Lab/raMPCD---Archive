#ifndef KERNEL_STREAMMPCD_H
#define KERNEL_STREAMMPCD_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/types.h"
#include "Math/calc.h"

/*!
    @brief Kernel for streaming particles in the MPCD simulation.

    @details Designed to iterate over slices of particles.

    @tparam TPosSlice Template parameter for the particle position slice type.
    @tparam TVelSlice Template parameter for the particle velocity slice type.
    @param posSlice Slice of particle positions.
    @param velSlice Slice of particle velocities.
    @param dim Dimensionality of the simulation.
    @param dt Time step for the simulation.
 */
template <class TPosSlice, class TVelSlice>
struct Kernel_StreamMPCD {
    Kernel_StreamMPCD(TPosSlice posSlice, TVelSlice velSlice, int dim, scal dt)
        : posSlice(posSlice), velSlice(velSlice), dim(dim), dt(dt) {}

    // Simulation state data
    TPosSlice posSlice;  ///< Slice of particle positions
    TVelSlice velSlice;  ///< Slice of particle velocities

    // metadata vars
    const int dim;
    const scal dt;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int pIdx) const {
        // main particle streaming
        for (int d = 0; d < dim; ++d) {
            posSlice(pIdx, d) = Math::Calc::integrate_e(
                posSlice(pIdx, d),
                velSlice(pIdx, d),
                dt
            );
        }
    }
};

#endif //KERNEL_STREAMMPCD_H
