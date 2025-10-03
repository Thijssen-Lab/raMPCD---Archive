#ifndef KERNEL_APPLYGRAVITY_H
#define KERNEL_APPLYGRAVITY_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Utils/types.h"
#include "Math/calc.h"

/*!
    @brief Kernel for applying gravitational acceleration to particle velocities.

    @tparam TVelSlice Type of the velocity slice
    @tparam TSpecSlice Type of the species index slice
    @tparam TSpeciesView Type of the species hyperparameter view
*/
template <class TVelSlice, class TSpecSlice, class TSpeciesView>
struct Kernel_ApplyGravity {
    Kernel_ApplyGravity(TVelSlice velSlice, TSpecSlice specSlice, TSpeciesView speciesList,
                        int dim, scal dt)
        : velSlice_(velSlice), specSlice_(specSlice), speciesList_(speciesList),
          dim_(dim), dt_(dt) {}

    TVelSlice velSlice_;  ///< Slice of particle velocities
    TSpecSlice specSlice_;  ///< Slice of particle species indices
    TSpeciesView speciesList_;  ///< View of species hyperparameters
    const int dim_;
    const scal dt_;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int pIdx) const {
        for (int d = 0; d < dim_; ++d) {
            // divide velocity by mass so it acts as an acceleration
            scal accVal = speciesList_(specSlice_(pIdx)).grav[d] / speciesList_(specSlice_(pIdx)).mass;

            velSlice_(pIdx, d) = Math::Calc::integrate_e(
                velSlice_(pIdx, d),
                accVal,
                dt_
            );
        }
    }

};
#endif //KERNEL_APPLYGRAVITY_H
