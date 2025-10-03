#ifndef LOOPMASK_H
#define LOOPMASK_H

#include <Kokkos_Core.hpp>

#include "Utils/types.h"

/*!
    @brief Helper class to simplify managing looping over a "masked" loop (ie, loop over subset of particles).

    @warning This class revolves around a BoolView mask that must be accessed within kernels. Hence, the mask MUST BE ON DEVICE!
 */
class LoopMask {
public:
    LoopMask(dBoolView mask) : mask_(mask), size_(0) {}  // just store mask

    /*!
        @brief Initialisation method for the LoopMask.

        @details Kokkos doesn't allow for parallel operations in class constructors, so this needs to be called seperately by a user.
    */
    void init() {
        Kokkos::View<int*, Kokkos::DefaultExecutionSpace::memory_space> temp("LoopMaskTemp", mask_.extent(0));

        int localSize = 0;
        auto maskLocal = mask_;
        Kokkos::parallel_scan("LoopMask: Init: Scan",
            mask_.extent(0),
            KOKKOS_LAMBDA(const int i, int& update, const bool final) {
                int val = maskLocal(i) ? 1 : 0;
                if (final) temp(i) = update;
                update += val;
            },
            localSize
        );
        size_ = localSize;
        Kokkos::fence();  // wait for scan to be complete before proceeding

        map_ = Kokkos::View<int*, Kokkos::DefaultExecutionSpace::memory_space>("LoopMaskMap", size_);
        auto map_local = map_;

        Kokkos::parallel_for("LoopMask: Init: Map",
            mask_.extent(0),
            KOKKOS_LAMBDA(int i) {
                if (maskLocal(i)) {
                    map_local(temp(i)) = i;
                }
            }
        );

        isInitialised_ = true;  // mark as initialised
    }

    /// @brief Gets the number of true values in the mask (ie, the size of the loop).
    size_t size() const {
        checkInitialised();

        return size_;
    }

    /// @brief Helper function, gets a (standard) Kokkos range policy corresponding to the mask
    Kokkos::RangePolicy<> getRangePolicy() const {
        checkInitialised();

        return Kokkos::RangePolicy<>(0, size_);
    }

    /// @brief Gets the global index corresponding to the masked index.
    KOKKOS_INLINE_FUNCTION
    size_t getGlobalID(size_t maskedIdx) const {
        KOKKOS_ASSERT(maskedIdx < size_);
        return map_(maskedIdx);  // return the actual index corresponding to the masked index
    }

    /// @brief Gets the global index corresponding to the masked index, allowing direct access using operator[].
    KOKKOS_INLINE_FUNCTION
    int operator[](int maskedIdx) const {
        return getGlobalID(maskedIdx);
    }

    static LoopMask GetConstantMask(bool value, size_t size) {
        dBoolView mask("ConstantMask", size);
        Kokkos::deep_copy(mask, value);
        LoopMask loopMask(mask);
        loopMask.init();
        return loopMask;
    }

private:
    bool isInitialised_ = false;  ///< Whether the mask has been initialised
    dBoolView mask_;
    Kokkos::View<int*, Kokkos::DefaultExecutionSpace::memory_space> map_;  ///< map from masked idx to actual idx
    size_t size_ = 0;  ///< Size of the mask (ie, the number of true values in the mask

    void checkInitialised() const {
        if (!isInitialised_) {
            throw std::runtime_error("LoopMask: Mask not initialised. Call init() before using.");
        }
    }
};

#endif //LOOPMASK_H
