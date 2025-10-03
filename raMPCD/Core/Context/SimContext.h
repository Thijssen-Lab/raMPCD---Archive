#ifndef SIMCONTEXT_H
#define SIMCONTEXT_H

#include <Kokkos_Core.hpp>
#include <Cabana_Core.hpp>

#include "Core/MPCDTypes/Cell.h"
#include "Core/MPCDTypes/Particle.h"
#include "Core/MPCDTypes/Species.h"
#include "Core/Context/SimulationParameters.h"
#include "Core/Context/SimulationState.h"

#include <IO/Logger/Logger.h>

///
/// @brief Container class for the simulation state/ context.
///
/// This class holds the current state information of the simulation, grouping them together
/// for convenience.
///
/// @tparam TExecSpace The execution space used for this context. Defaults to the default execution space of Kokkos.
/// Only used for the RNG pool.
/// @tparam TMemSpace The memory space used for this context. Defaults to the memory space of the default execution
/// space.
/// @tparam TVecLength Vector length used for AoSoAs. Defaults to the appropriate Cabana vector length for the memory
/// space
///
/// @warning Trying to modify the simParam member directly through this context while within a kernel will not always
/// update the value in device memory.
///
template <
    typename TExecSpace = Kokkos::DefaultExecutionSpace,
    typename TMemSpace = Kokkos::DefaultExecutionSpace::memory_space,
    int TVecLength = Cabana::AoSoA<CellDataTypes, TMemSpace>::vector_length
>
struct SimContext {
public:
    explicit SimContext() = default;  ///< Default constructor for the simulation context with no seed.

    // Basic data
    SimulationParameters simParam;  ///< Container for the main simulation parameters.
    SimulationState simState;  ///< Container for trivially copyable simulation state data.

    // Core MPCD data
    Cabana::AoSoA<ParticleDataTypes, TMemSpace, TVecLength> particleList;  ///< AoSoA of particles in the simulation.
    Cabana::AoSoA<CellDataTypes, TMemSpace, TVecLength> cellList;  ///< AoSoA of cells in the simulation.
    Kokkos::View<Species*, TMemSpace> speciesList;  ///< View of species hyperparameters

    // Simulation helper data
    Kokkos::Random_XorShift1024_Pool<TExecSpace> randPool;  ///< Random number generator pool for the simulation.
    void setSeed(const int seed) {
        seed_ = seed;
        randPool = Kokkos::Random_XorShift1024_Pool<TExecSpace>(seed_);
    }

    // Copying and moving
    /// @brief Creates a host mirror of the given simulation context.
    /// @return A host mirror of the simulation context.
    SimContext<Kokkos::DefaultHostExecutionSpace,Kokkos::HostSpace,Cabana::AoSoA<CellDataTypes, TMemSpace>::vector_length> create_host_mirror() const {
        Logger::Log().logLine(LogLevel::Debug, "SimContext: Creating a host mirror.");

        SimContext<
            Kokkos::DefaultHostExecutionSpace,
            Kokkos::HostSpace,
            Cabana::AoSoA<CellDataTypes, TMemSpace>::vector_length
        > h_ctx;

        // Deep copy trivially copyable data
        h_ctx.simParam = this->simParam;
        h_ctx.simState = this->simState;

        // now core MPCD data
        h_ctx.particleList = Cabana::create_mirror_view_and_copy(Kokkos::HostSpace(), this->particleList);
        h_ctx.cellList = Cabana::create_mirror_view_and_copy(Kokkos::HostSpace(), this->cellList);
        // h_ctx.speciesList = Kokkos::create_mirror_view_and_copy(this->speciesList);
        h_ctx.speciesList = Kokkos::create_mirror_view_and_copy(Kokkos::HostSpace(), this->speciesList);

        // RNG pool won't be copied, just set the seed
        h_ctx.setSeed(this->seed_);

        return h_ctx;
    }

    /// @brief Deep copy from another SimContext into this one.
    /// @tparam TSrc Memory space type of the source context
    /// @param src The source context to copy from
    template <typename TSrc>
    void deep_copy_from(const SimContext<TSrc>& src) {
        Logger::Log().logLine(LogLevel::Debug, "SimContext: Deep copying.");

        // Deep copy trivially copyable data
        this->simParam = src.simParam;
        this->simState = src.simState;

        // Ensure allocations and sizes match before deep copying
        if (this->particleList.size() != src.particleList.size()) {
            Logger::Log().logLine(LogLevel::Critical, "SimContext: Particle list size mismatch. Reallocating.");
            this->particleList = decltype(this->particleList)("ParticleList", src.particleList.size());
        }
        if (this->cellList.size() != src.cellList.size()) {
            Logger::Log().logLine(LogLevel::Critical, "SimContext: Cell list size mismatch. Reallocating.");
            this->cellList = decltype(this->cellList)("CellList", src.cellList.size());
        }
        if (this->speciesList.size() != src.speciesList.size()) {
            Logger::Log().logLine(LogLevel::Critical, "SimContext: Species list size mismatch. Reallocating.");
            this->speciesList = Kokkos::View<Species*, TMemSpace>("SpeciesList", src.speciesList.extent(0));
        }
        Kokkos::fence();  // Ensure all previous operations are complete before proceeding

        // MPCD core data
        Cabana::deep_copy(this->particleList, src.particleList);
        Cabana::deep_copy(this->cellList, src.cellList);
        Kokkos::deep_copy(this->speciesList, src.speciesList);
        // note, we're disregarding trying to "sync" the RNG pool here, since:
        // 1. it's not trivially copyable
        // 2. GPU RNGs are non-deterministic anyway, so there's no point enforcing reproducability

        Kokkos::fence();  // Ensure all operations are complete before returning
    }

private:
    int seed_ = 0;  ///< Internal seed for the RNG pool.
};

using HostSimContext = SimContext<
    Kokkos::DefaultHostExecutionSpace,
    Kokkos::HostSpace,
    Cabana::AoSoA<CellDataTypes,Kokkos::DefaultExecutionSpace::memory_space>::vector_length
>;  ///< Alias for the host simulation context. Non-trivial because needs to use vector length of device

#endif //SIMCONTEXT_H
