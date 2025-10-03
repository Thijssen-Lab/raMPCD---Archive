/*!
    @file rand.h

    @brief Header file for random number generation utilities.
*/

#ifndef RAND_H
#define RAND_H

#include "Utils/types.h"

/// @brief Random number generation utilities
namespace Math::Rand {
    /*!
        @brief Generates a random number from a Maxwell-Boltzmann distribution.
        @tparam GeneratorType The type of the random number generator to use.
        @param gen The random number generator.
        @param kbt The thermal energy (k_B * T).
        @param m The mass of the particle.
        @return A random number from the Maxwell-Boltzmann distribution.
    */
    template <typename GeneratorType>
    KOKKOS_INLINE_FUNCTION
    scal genMB(GeneratorType &gen, double kbt, double m) {
        return Kokkos::sqrt(kbt / m) * gen.normal();
    }
};

#endif //RAND_H
