#include "Core/MPCDTypes/Particle.h"
#include "Core/ParticleInitialisers/IParticleInitialiser.h"
#include "IO/Logger/Logger.h"
#include "Math/calc.h"
#include "Math/vector.h"
#include "Simulation.h"
#include "Utils/kokkos_helpers.h"

#include <Math/bool.h>

#include "Utils/Factories/TypeFactory.h"
#include "Utils/LoopMask/LoopMask.h"

#include "Utils/Kernels/Kernel_SetSliceValue.h"

#include "Core/Simulation/Kernels/Kernel_StreamMPCD.h"
#include "Core/Simulation/Kernels/Kernel_ApplyPBCs.h"
#include "Core/Simulation/Kernels/Kernel_ApplyGravity.h"

Simulation::Simulation(const SimulationConfiguration& config, const std::string& outputDirectory)
    : ctx(), gridHandler(ctx), collisionManager(ctx), outputManager(ctx, outputDirectory),
        boundaryManager(ctx), outputDirectory_(outputDirectory) {
    interpretConfiguration(config);
    config_ = config;  // store the configuration for later use
}

///
/// @brief Launches the simulation.
///
/// Main entry point for running the simulation. This will initialise the various system variables, then run the
/// simulation itself.
///
void Simulation::runSimulation() {
    // First, perform the initialisation to prepare the simulation state
    initialise();

    // warmup phase
    for (size_t step = 0; step < ctx.simParam.warmupSteps; ++step) {
        Logger::Log().logLine(LogLevel::Info, "Running warmup step " + std::to_string(step+1));
        timestep(false);  // run warmup steps
    }
    ctx.simState.isWarmup = false;  // set the simulation state to not warmup anymore

    // Dump the simulation state after warmup (also do processing)
    gridHandler.binParticles();  // particles need to be binned (and cell properties updated) before outputting
    outputManager.doOutputProcessing();
    outputManager.tryDoOutput();

    // main simulation loop phase
    for (size_t step = 0; step < ctx.simParam.simulationSteps; ++step) {
        Logger::Log().logLine(LogLevel::Debug, "");  // blank line for readability when debugging
        Logger::Log().logLine(LogLevel::Info, "Running simulation step " + std::to_string(step+1));
        timestep(true);  // run main simulation steps
    }

    // TODO: implement end of simulation logic
}

/*!
    @brief Performs a single timestep of the simulation.

    @details Runs a single MPCD timestep, with switching behaviour depending on whether the timestep is considered a
    warmup timestep or not. If it is a warmup timestep, then the boundaries are pinned in place.

    @param mainLoop Whether you are in the primary (ie dumping) simulation loop or not. If false, then you're in the
    warmup phase
 */
void Simulation::timestep(bool mainLoop) {
    gridHandler.gridShiftParticles(true); // shift the grid forward

    applyGravity();  // apply gravity to MPCD particles (if enabled)

    gridHandler.binParticles(); // bin particles following grid-shift

    collisionManager.evaluateCollisionStack(); // evaluate collision operators

    gridHandler.gridShiftParticles(false); // shift the grid back

    streamMPCD(); // stream MCPD particles

    gridHandler.binParticles(); // re-bin after streaming, ready for boundary evaluation

    boundaryManager.evaluateBoundaryInteractions(); // evaluates MPC-BC collisions
    boundaryManager.applyPhantomParticles(); // applies phantom particles as necessary
    tryApplyPBC(); // need to apply PBCs in case particle was kicked out of domain by a boundary interaction or streaming

    // only do the following outside the warmup phase
    if (mainLoop) {
        if (boundaryManager.hasMobileBoundaries()) {
            // TODO: enable mobile boundaries
            // TODO: do we need to rebin here? have a think.
            // TODO: enable below:
            // tryApplyPBC();
        }

        // sim time only gets incremented in the main simulation loop
        ctx.simState.currentStep++;
        ctx.simState.simulationTime += ctx.simParam.dt;

        // handle output
        gridHandler.binParticles(); // particles need to be binned (and cell properties updated) before outputting
        outputManager.doOutputProcessing();
        outputManager.tryDoOutput(); // <- this returns a bool, pivot off it if you need to know some data was dumped
    }
}

/*!
    @brief Applies gravity (ie, body forces) to the fluid particles
*/
void Simulation::applyGravity() {
    if (!ctx.simParam.enableGrav) return;  // early return if gravity not enabled

    Logger::Log().logLine(LogLevel::Debug, "Simulation: Applying gravity to particles");

    auto pVel = Cabana::slice<PMem::V>(ctx.particleList);
    auto pSpec = Cabana::slice<PMem::Spec>(ctx.particleList);
    auto specView = ctx.speciesList;
    Kernel_ApplyGravity gravityKernel(pVel, pSpec, specView, ctx.simParam.dim, ctx.simParam.dt);
    Kokkos::parallel_for(
        "Simulation:applyGravity:applyGravity",
        Kokkos::RangePolicy<>(0, ctx.simParam.totalPop),
        gravityKernel
    );
}

/*!
    @brief Streams the MPCD particles in the simulation.

    @details
    Performs trivial ballistic streaming of the MPCD particles in the simulation. If specified by the simulation
    configuration, it will also apply a fixed "gravity" overdamped acceleration (ie, constant V) to the particles, and
    or apply periodic boundary conditions (PBCs). All of this is done internally within the kernel.
*/
void Simulation::streamMPCD() {
    auto pPos = Cabana::slice<PMem::Q>(ctx.particleList);
    auto pVel = Cabana::slice<PMem::V>(ctx.particleList);

    Kernel_StreamMPCD streamKernel(pPos, pVel, ctx.simParam.dim, ctx.simParam.dt);

    // Launch it
    Kokkos::parallel_for(
        "Simulation:streamMPCD:streamParticles",
        Kokkos::RangePolicy<>(0, ctx.simParam.totalPop),
        streamKernel
    );
}

/*!
    @brief If PBCs are enabled, applies them to the particles.
*/
void Simulation::tryApplyPBC() {
    if (!ctx.simParam.periodicDomain) return;  // early return if PBCs not enabled

    auto pPos = Cabana::slice<PMem::Q>(ctx.particleList);
    Kernel_ApplyPBCs pbcKernel(pPos, ctx.simParam.dim, ctx.simParam.simDomain);
    // launch
    Kokkos::parallel_for(
        "Simulation:tryApplyPBC:applyPBCs",
        Kokkos::RangePolicy<>(0, ctx.simParam.totalPop),
        pbcKernel
    );
}


///
/// @brief Interprets the SimulationConfiguration object to populate the simulation parameters.
///
/// @details
/// Called by the constructor to populate the simulation parameters based on the provided configuration. Note that this
/// does not do any actual reading from file, nor does this initialise the simulation state proper. Rather, it acts as
/// a "computational initialisation", copying the relevant parameters from the configuration and populating the
/// simulation context appropriately.
///
/// @see ConfigReader
/// @see SimulationConfiguration
/// @see Simulation::initialise()
///
void Simulation::interpretConfiguration(SimulationConfiguration cfg) {
    // populate context simulation parameters from configuration
    // MPCDCoreConfig
    ctx.simParam.dim = cfg.coreConfig.dim;
    for (int i = 0; i < _3D; ++i) {
        ctx.simParam.simDomain[i] = cfg.coreConfig.domainSize[i];
    }
    ctx.simParam.dt = cfg.coreConfig.dt;
    ctx.simParam.simulationSteps = cfg.coreConfig.simulationSteps;
    ctx.simParam.warmupSteps = cfg.coreConfig.warmupSteps;
    ctx.simParam.galileanInvariance = cfg.coreConfig.galileanInvariance;
    ctx.simParam.periodicDomain = cfg.coreConfig.periodicDomain;

    // SimulatorConfig
    int readSeed = cfg.simulatorConfig.seed;
    if (readSeed < 0) {  // if the seed is negative, need to find a random-ish one
        // use chrono to do this then
        readSeed = std::chrono::system_clock::now().time_since_epoch().count();
    }
    ctx.simParam.seed = readSeed;

    // Species
    ctx.simParam.totalPop = 0;
    ctx.simParam.numSpecies = cfg.speciesConfigs.size();

    // misc simulation parameters setting
    ctx.simParam.domainVolume = ctx.simParam.simDomain[0] * ctx.simParam.simDomain[1] * ctx.simParam.simDomain[2];
}

///
/// @brief Initialises the simulation state making use of the simulation context.
///
/// @details
/// This performs the initialisation of the simulation itself, using the parameters set in the configuration. Rather
/// than the more programmatic initialisation of the simulation parameters, this prepares the actual physical
/// simulation.
///
/// @note Initialisation order is important here, since some components depend on others being ready first!
///
void Simulation::initialise() {
    // Prepare seed in the simulation contexts
    ctx.setSeed(ctx.simParam.seed);

    // grid and cell list first, since needed by boundaries...
    gridHandler.initialiseGridAndCells();

    // now boundary manager, since needed to place particles...
    boundaryManager.prepareBoundaryManager(config_.boundaryConfig, gridHandler.getCellCornerInformation());
    ctx.simParam.initialAccessibleVolume = boundaryManager.getAccessibleVolume();  // compute accessible volume

    // finally can init particles!
    initParticles();
    boundaryManager.reinitialiseBoundaries();  // need to reinit boundaries with particle counts established

    // Collision manager can be prepared at the end
    collisionManager.prepareCollisionManager(config_.collisionConfig);

    // Now that all data is initialised, can bin particles into cells and compute local properties
    gridHandler.binParticles();
    gridHandler.updateCellProperties();

    // At the end, can now prepare for outputting simulation state
    h_ctx = ctx.create_host_mirror();
    outputManager.prepareOutputManager(h_ctx, config_.simulatorConfig.writerString, config_.outputConfig,
                                       gridHandler.getPaddingMask());
}

/*!
    @brief Initialises the particles and species in the simulation

    @details
    Initialises the species list in the simulation context, then uses that to initialise the particle AoSoA.
*/
void Simulation::initParticles() {
    // Set up species list
    ctx.speciesList = Kokkos::View<Species*>("SpeciesList", ctx.simParam.numSpecies);
    Kokkos::View<Species*, Kokkos::HostSpace> hostSpeciesList("SpeciesListHost", ctx.simParam.numSpecies);

    for (size_t i = 0; i < ctx.simParam.numSpecies; ++i) {
        MPCDSpeciesConfig speciesConfig = config_.speciesConfigs[i];  // copy the species config to a local variable

        // if the density override is set, need to compute the actual population size
        if (speciesConfig.dens > 0.0) {
            // compute the population size based on the density and accessible volume
            hostSpeciesList(i).pop = static_cast<int>(speciesConfig.dens * ctx.simParam.initialAccessibleVolume);
            hostSpeciesList(i).dens = speciesConfig.dens;  // set the density to the one from the config
        } else {
            // otherwise, just use the population size from the config
            hostSpeciesList(i).pop = speciesConfig.pop;
            hostSpeciesList(i).dens = static_cast<scal>(hostSpeciesList(i).pop) / ctx.simParam.initialAccessibleVolume;  // compute the density
        }
        hostSpeciesList(i).mass = speciesConfig.mass;

        // set up gravitational vector
        if (!Math::Calc::feq(0, Math::Vec::norm(speciesConfig.grav))) {  // if species grav is set, use that
            ctx.simParam.enableGrav = true;
            for (int j = 0; j < _3D; ++j) {
                hostSpeciesList(i).grav[j] = speciesConfig.grav[j];  // copy the gravitational vector from the config
            }
        } else if (!Math::Calc::feq(0, Math::Vec::norm(config_.coreConfig.grav))) {  // otherwise, check global grav
            ctx.simParam.enableGrav = true;
            for (int j = 0; j < _3D; ++j) {
                hostSpeciesList(i).grav[j] = config_.coreConfig.grav[j];  // copy the global gravitational vector
            }
        }

        ctx.simParam.totalPop += hostSpeciesList(i).pop;
    }
    ctx.simParam.numberDensity = static_cast<scal>(ctx.simParam.totalPop) / ctx.simParam.initialAccessibleVolume;
    // at end, deep_copy the host species list into the context
    Kokkos::deep_copy(ctx.speciesList, hostSpeciesList);

    // allocate the particle AoSoA
    ctx.particleList = Cabana::AoSoA<ParticleDataTypes, Kokkos::DefaultExecutionSpace::memory_space>(
        "ParticleList",
        ctx.simParam.totalPop
    );  // allocate the particle AoSoA with the total population size

    // for safety, set position and velocity of all particles to zero. This is in case any initialisers loop over dim
    auto pPosSlice = Cabana::slice<PMem::Q>(ctx.particleList);
    auto pVelSlice = Cabana::slice<PMem::V>(ctx.particleList);
    Cabana::deep_copy(pPosSlice, 0.0);
    Cabana::deep_copy(pVelSlice, 0.0);
    Kokkos::fence();

    // Can now set up the particle AoSoA by iterating over the species list and calling the relevant initialiser
    auto d_pSpec = Cabana::slice<PMem::Spec>(ctx.particleList);  // slice of species indices
    int lastParticleIndex = 0;  // last particle index that was initialised in the AoSoA
    for (size_t specIdx = 0; specIdx < ctx.simParam.numSpecies; ++specIdx) {
        Logger::Log().logLine(LogLevel::Debug,
            "Simulation:initParticles: Initialising species " + std::to_string(specIdx)
        );

        int endPIndex = lastParticleIndex + hostSpeciesList(specIdx).pop;  // end index of the particles in this species (exclusive)

        // construct a mask corresponding to the particles in this species
        dBoolView d_speciesMask("SpeciesMask", ctx.simParam.totalPop);
        hBoolView h_speciesMask = Kokkos::create_mirror_view(d_speciesMask);  // create a host mirror of the mask
        for (int j = lastParticleIndex; j < endPIndex; ++j) {
            h_speciesMask(j) = true;  // set the mask to true for the particles in this species
        }
        Kokkos::deep_copy(d_speciesMask, h_speciesMask);  // copy the mask to device
        Logger::Log().logLine(LogLevel::Debug,
            "Simulation:initParticles: Species mask has " + std::to_string(Math::Bool::countTrue(d_speciesMask)) + " particles"
        );
        Kokkos::fence();

        // mark the species id in the particle AoSoA
        const int speciesID = specIdx;  // constant to enforce pass by value
        Kernel_SetSliceValue setSpeciesID(d_pSpec, speciesID);
        Kokkos::parallel_for(
            "Simulation:initParticles: Set species IDs",
            Kokkos::RangePolicy<>(lastParticleIndex, endPIndex),
            setSpeciesID
        );

        // iterate over the initialiser strings for this species
        for (auto initialiserNode : config_.speciesConfigs[specIdx].initialisers) {
            // get the initialiser from the factory and launch it on the species mask
            auto nameNode = initialiserNode["Name"];
            if (!nameNode) {
                throw std::runtime_error("Initialiser name not specified in the initialiser configuration for species " + std::to_string(specIdx));
            }

            Logger::Log().logLine(LogLevel::Debug,
                "Simulation:initParticles: Running initialiser '" + nameNode.as<std::string>() + "'"
            );

            auto initialiser = TypeFactory<IParticleInitialiser>::instance().create(nameNode.as<std::string>());

            if (!initialiser->affectsPosition()) {  // for non-position initialisers, can just run once
                initialiser->initialiseParticles(ctx, d_speciesMask, initialiserNode);
                Kokkos::fence();
            } else {  // otherwise, need to ensure particles are placed outside boundaries
                dBoolView d_outsideAccessibleDomainMask("Simulation:initParticles: OutsideAccessibleDomainMask", ctx.simParam.totalPop);
                Kokkos::deep_copy(d_outsideAccessibleDomainMask, d_speciesMask);  // assume all particles (in this species) are outside accessible domain

                // keep trying to re-place particles until all are found to be inside the accessible domain
                while (Math::Bool::countTrue(d_outsideAccessibleDomainMask) > 0) {
                    Logger::Log().logLine(LogLevel::Debug,
                        "\t Attempting to place particles..."
                    );
                    // construct a loopmask for the particles outside the accessible domain
                    LoopMask outsideAccessibleDomainLoopMask(d_outsideAccessibleDomainMask);
                    outsideAccessibleDomainLoopMask.init();

                    // run the initialiser
                    initialiser->initialiseParticles(ctx, d_outsideAccessibleDomainMask, initialiserNode);

                    // get a view of particle positions ready
                    dScal3View d_pPos = dScal3View("Simulation:initParticles: ParticlePositions", ctx.simParam.totalPop);
                    auto pPosSlice = Cabana::slice<PMem::Q>(ctx.particleList);
                    Kokkos::fence();
                    copySlice2ToView(d_pPos, pPosSlice);  //HACK: need to use this because below segfaults in cuda release
                    // Cabana::copySliceToView(d_pPos, pPosSlice, 0, ctx.simParam.totalPop);
                    // Kokkos::fence();

                    // prepare and run the collision check against boundaries
                    dBoolView d_collidedMask = dBoolView("Simulation:initParticles: CollidedMask", ctx.simParam.totalPop);
                    boundaryManager.checkCollisionsAll(d_pPos, outsideAccessibleDomainLoopMask, d_collidedMask);
                    Kokkos::fence();

                    // update the outside accessible domain mask:
                    // if a particle is found to have collided with the boundary, its element should stay true
                    // otherwise, its fine and we can set it to false
                    // This is just a logical AND operation between the two masks
                    d_outsideAccessibleDomainMask = Math::Bool::bAnd(d_outsideAccessibleDomainMask, d_collidedMask);
                }

                Kokkos::fence();
            }
        }

        lastParticleIndex = endPIndex;  // reset the last particle index to the end of this species for next iteration
    }
    Kokkos::fence();
}
