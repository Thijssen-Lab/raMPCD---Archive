#ifndef KOKKOS_HELPERS_H
#define KOKKOS_HELPERS_H

#include <string>
#include <sstream>

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

/*!
    @brief Returns a string containing details about the Kokkos execution space.

    @details
    This function gets the current Kokkos execution space (the default one) and pretty prints its name. If running with
    OpenMP, it also states the number of threads being used.
*/
inline std::string getKokkosExecutionSpaceDetails() {
    std::stringstream ss;
    ss << "Using Kokkos execution space: ";

    // add appropriate execution space name (pretty printed, need to use defines)
    using ExecSpace = Kokkos::DefaultExecutionSpace;
    #if defined(KOKKOS_ENABLE_SERIAL)
    if (std::is_same_v<ExecSpace, Kokkos::Serial>) {
        ss << "Serial";
    }
    #endif

    #if defined(KOKKOS_ENABLE_OPENMP)
    if (std::is_same_v<ExecSpace, Kokkos::OpenMP>) {
        ss << "OpenMP (using " << Kokkos::OpenMP::concurrency() << "/" << Kokkos::OpenMP::impl_max_hardware_threads() << " threads)";
    }
    #endif

    #if defined(KOKKOS_ENABLE_CUDA)
    if (std::is_same_v<ExecSpace, Kokkos::Cuda>) {
        ss << "CUDA";
    }
    #endif

    ss << std::endl;

    return ss.str();
}

/*!
    @brief Copies a 2D slice to a 2D view (ie, a list of particle positions to a dScal3View). RUNS ON DEVICE.

    @details Made to replace Cabana's copySliceToView, which was leading to segfaults on CUDA release builds.

    @tparam ViewType The type of the destination view (eg, dScal3View)
    @tparam SliceType The type of the source slice (eg, some Cabana::Slice<>)
    @param view The destination view to copy to
    @param slice The source slice to copy from
    @warning This function runs on the device, and should not be called from the host.
*/
template <class ViewType, class SliceType>
void copySlice2ToView(ViewType& view, const SliceType& slice) {
    assert(view.extent(0) == slice.size());
    Kokkos::parallel_for(
        "copySlice2ToView",
        Kokkos::RangePolicy<Kokkos::DefaultExecutionSpace>(0, view.extent(0)),
        KOKKOS_LAMBDA(int i) {
            for (size_t d = 0; d < view.extent(1); ++d)
                view(i,d) = slice(i,d);
        });
    Kokkos::fence();
}

#endif //KOKKOS_HELPERS_H
