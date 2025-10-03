#ifndef KERNEL_SETSLICEVALUE_H
#define KERNEL_SETSLICEVALUE_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

/*!
    @brief Generic kernel to set a fixed value in a slice of a Cabana AoSoA.

    @tparam TSlice Templated parameter for the slice
    @tparam TVal
 */
template <class TSlice, class TVal>
struct Kernel_SetSliceValue {
    Kernel_SetSliceValue(TSlice slice, TVal value) : slice(slice), value(value) {}

    TSlice slice;
    TVal value;

    KOKKOS_INLINE_FUNCTION
    void operator()(const int i) const {
        slice(i) = value;  // Set the value at index i in the slice
    }
};

#endif //KERNEL_SETSLICEVALUE_H
