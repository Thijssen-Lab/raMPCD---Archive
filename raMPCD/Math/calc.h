/*!
    @file calc.h

    @brief Header file for common mathematical calculation. Essentially a "miscellaneous math" file.
*/

#ifndef CALC_H
#define CALC_H

#include "Utils/types.h"

/// @brief Calculation related mathematical operations
namespace Math::Calc {
    /*!
    @brief Performs an Euler integration step for a scalar value.
    @param old_a The value of the scalar at the previous time step (ie, position).
    @param a_deriv The derivative of the scalar value at the previous time step (ie, velocity).
    @param dt The time step size.
    @return The new value of the scalar after the integration step.
    */
    KOKKOS_INLINE_FUNCTION scal integrate_e(const scal old_a, const scal a_deriv, const scal dt) {
        return old_a + a_deriv * dt;
    }

    /*!
    @brief Takes a given scalar value and wraps it on the interval [a, b).
    @param x The scalar value to wrap.
    @param a The lower bound of the interval.
    @param b The upper bound of the interval.
    @return The wrapped scalar value.
    @note Assumes a < b.
    */
    KOKKOS_INLINE_FUNCTION scal wrap(const scal x, const scal a, const scal b) {
        // Assumes a < b
        return x - (b - a) * Kokkos::floor((x - a) / (b - a));
    }

    /*!
    @brief Takes a given scalar value and wraps it on the interval [0, L).
    @param x The scalar value to wrap.
    @param L The length of the interval to wrap around.
    @return The wrapped scalar value.
    */
    KOKKOS_INLINE_FUNCTION scal wrap(const scal x, const scal L) {
        return wrap(x, 0.0, L);
    }

    /*!
    @brief Checks if two scalars are equal within a given tolerance.
    @param a The first scalar value.
    @param b The second scalar value.
    @param epsilon The tolerance for equality check (default is 1e-6).
    @return True if the absolute difference between a and b is less than epsilon, false otherwise.
    */
    KOKKOS_INLINE_FUNCTION bool feq(const scal a, const scal b, const scal epsilon = 1e-6) {
        return Kokkos::abs(a - b) < epsilon;
    }

    /*!
        @brief Performs a safe division operation a/b, returning a default value if the denominator is zero.
        @param a The numerator scalar value.
        @param b The denominator scalar value.
        @param defaultValue The value to return if b is zero (default is 0.0).
        @return The result of a/b if b is not zero, otherwise returns defaultValue.
        @note Uses feq to check if b is zero within a small tolerance.
    */
    KOKKOS_INLINE_FUNCTION
    scal safeDiv(const scal a, const scal b, const scal defaultValue = 0.0) {
        if (Math::Calc::feq(b, 0.0)) {
            return defaultValue;
        } else {
            return a / b;
        }
    }
}  // namespace Math::Calc

#endif //CALC_H
