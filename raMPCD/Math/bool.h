/*!
    @file bool.h

    @brief Header file for logical operations on Kokkos views of booleans.

    @details
    As these work on Kokkos views, they are generally parallelised operations that infer the execution space from the
    view type.
*/

#ifndef BOOL_H
#define BOOL_H

#include <Kokkos_Core.hpp>

/// @brief Container for operations on Kokkos views of booleans.
namespace Math::Bool {
    /*!
        @brief Performs a (parallelised) logical AND operation on two Kokkos views of booleans on the same memory space
        @tparam ViewType The type of the view (implicit).
        @param a First view of booleans.
        @param b Second view of booleans.
        @return A new Kokkos view containing the result of the logical AND operation.
     */
    template <typename ViewType>
    ViewType bAnd(const ViewType& a, const ViewType& b) {
        if (a.size() != b.size()) {
            throw std::invalid_argument("Views must have the same size for logical AND operation.");
        }

        ViewType result("result", a.size());
        Kokkos::parallel_for(
            "Bool: And",
            Kokkos::RangePolicy<typename ViewType::execution_space>(0, a.size()),
            KOKKOS_LAMBDA(const int i) {
                result(i) = a(i) && b(i);
            }
        );
        return result;
    }

    /*!
        @brief Performs a (parallelised) logical OR operation on two Kokkos views of booleans on the same memory space
        @tparam ViewType The type of the view (implicit).
        @param a First view of booleans.
        @param b Second view of booleans.
        @return A new Kokkos view containing the result of the logical OR operation.
     */
    template <typename ViewType>
    ViewType bOr(const ViewType& a, const ViewType& b) {
        if (a.size() != b.size()) {
            throw std::invalid_argument("Views must have the same size for logical OR operation.");
        }

        ViewType result("result", a.size());
        Kokkos::parallel_for(
            "Bool: Or",
            Kokkos::RangePolicy<typename ViewType::execution_space>(0, a.size()),
            KOKKOS_LAMBDA(const int i) {
                result(i) = a(i) || b(i);
            }
        );
        return result;
    }

    /*!
        @brief Performs a (parallelised) logical NOT operation on a Kokkos view of booleans.
        @tparam ViewType The type of the view (implicit).
        @param a The Kokkos view of booleans to negate.
        @return A new Kokkos view containing the negated values.
     */
    template <typename ViewType>
    ViewType bNot(const ViewType& a) {
        KOKKOS_ASSERT(("Only rank-1 Views are supported", ViewType::rank == 1));
        KOKKOS_ASSERT(("Only bool Views are supported", std::is_same<typename ViewType::value_type, bool>::value));

        ViewType result("result", a.size());

        Kokkos::parallel_for(
            "Bool: Not",
            Kokkos::RangePolicy<typename ViewType::execution_space>(0, a.size()),
            KOKKOS_LAMBDA(const int i) {
                result(i) = !a(i);
            }
        );
        return result;
    }

    /*!
        @brief Counts the number of true values in a Kokkos view of booleans.
        @tparam ViewType The type of the view (implicit).
        @param view The Kokkos view of booleans to count true values in.
        @return The number of true values in the view.
     */
    template <typename ViewType>
    size_t countTrue(const ViewType& view) {
        size_t count = 0;
        Kokkos::parallel_reduce(
            "Bool: Count True",
            Kokkos::RangePolicy<typename ViewType::execution_space>(0, view.size()),
            KOKKOS_LAMBDA(const int i, size_t& localCount) {
                if (view(i)) {
                    localCount++;
                }
            },
            count
        );
        return count;
    }

    /*!
        @brief Returns a Kokkos view of booleans in the corresponding templated memory space of size N where entries
        between [begin, end) are set to true.
    */
    template <typename ViewType>
    ViewType newRangedBoolView(const std::string& name, const size_t N, const size_t begin, const size_t end) {
        if (begin >= end || end > N) {
            throw std::invalid_argument("Invalid range for newRangedBoolView.");
        }

        ViewType result(name, N);
        Kokkos::parallel_for(
            "Bool: New Ranged Bool View",
            Kokkos::RangePolicy<typename ViewType::execution_space>(0, N),
            KOKKOS_LAMBDA(const int i) {
                result(i) = (i >= begin && i < end);
            }
        );
        return result;
    }
};

#endif //BOOL_H
