// Cohesive GPU contract test suite for Slice 2.2 phase transitions: latent heat plateaus, rock freezing/melting, equal-mass Water<->Ice fusion & two-sided sensible heat (#118), and basalt-granite lithology invariants (704 lines).
#include "GpuContractTestHelpers.hpp"
#include "GpuContractTests.hpp"

#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPhaseTransitionAndSolidification77(const render::device::GraphicsDevice& graphicsDevice) {
    using derivean::simulation::material::MaterialIdentifier;
    using derivean::simulation::material::computeGpuMaterialTableIndex;
    using derivean::simulation::material::makeMoltenMaterial;

    // Isolate Slice 2 global radiative solidification from Slice 4.2 persistent volcanic plumes.
    engine::world::SimulationWorldState world = engine::world::createInitialSimulationWorld(77ULL);
    world.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
    world.initialPlanetState = simulation::planet::initializePlanetState(world.planetGrid, world.planetConfiguration);
    world.currentPlanetState = world.initialPlanetState;
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::SurfaceVoxels);

    render::simulation::GpuSimulationEngine engine;
    if (!engine.initialize(graphicsDevice, world)) {
        return false;
    }

    // 1. Run 40 live frames (2.0 s) in molten regime: confirm molten Peridotite, minimal crust, active flow.
    for (int stepIndex = 0; stepIndex < 40; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, engine, world, 0.05);
    }
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    const auto moltenDiagnostics = world.latestPlanetDiagnostics;
    if (moltenDiagnostics.meanSolidFraction > 0.05 ||
        moltenDiagnostics.maximumFlowSpeedMetersPerSecond <= 1.0e-4) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 initial molten): meanSolid=%.4f maxSpeed=%.4e\n",
            moltenDiagnostics.meanSolidFraction,
            moltenDiagnostics.maximumFlowSpeedMetersPerSecond
        );
        engine.shutdown();
        return false;
    }

    // 2. Jump +60 days into Peridotite mush zone (1400..2000 K): confirm partial solidification (0 < solidFraction < 1).
    world.pendingRadiativeTimeJumpSeconds += 60.0 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    if (!engine.syncCurrentPlanetStateBlocking(world)) {
        engine.shutdown();
        return false;
    }
    const auto mushDiagnostics = world.latestPlanetDiagnostics;
    if (mushDiagnostics.meanTemperatureKelvin <= 1400.0 ||
        mushDiagnostics.meanTemperatureKelvin >= 2000.0 ||
        mushDiagnostics.meanSolidFraction <= 0.1 ||
        mushDiagnostics.meanSolidFraction >= 0.9 ||
        std::abs(mushDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 mush +60d): meanT=%.2f K meanSolid=%.4f budgetDrift=%+.3e\n",
            mushDiagnostics.meanTemperatureKelvin,
            mushDiagnostics.meanSolidFraction,
            mushDiagnostics.relativeEnergyBudgetDrift
        );
        engine.shutdown();
        return false;
    }

    // 3. Jump +1 year to freeze planet + all 4 landed surface domains completely below 1400 K solidus,
    //    snapshot immediately after freeze, then run 10 + 1 live continuum frames and verify every exposed
    //    frozen column keeps bit-exact fixed elevation (zero AMR halo creep) as well as 0 m/s speed (#77).
    world.pendingRadiativeTimeJumpSeconds += 365.25 * 86400.0;
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    std::vector<engine::gpu::GpuSurfaceCellState> surfaceRightAfterFreeze;
    if (!engine.downloadActiveSurfaceStates(surfaceRightAfterFreeze)) {
        engine.shutdown();
        return false;
    }
    for (int stepIndex = 0; stepIndex < 11; ++stepIndex) {
        stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    }
    // Dispatch one final probe frame through the real trackSubmittedFence + pollCompletedReadbacks path.
    {
        SDL_GPUCommandBuffer* probeCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        engine.dispatchFrameSimulation(
            probeCommandBuffer, world, 0.0,
            glm::vec3{0.0f, 3.0f, 0.0f}, glm::vec3{0.0f, -0.7071f, -0.7071f}, false
        );
        SDL_GPUFence* probeFence = SDL_SubmitGPUCommandBufferAndAcquireFence(probeCommandBuffer);
        engine.trackSubmittedFence(probeFence, false);
        engine.pollCompletedReadbacks(world, true);
    }
    std::vector<engine::gpu::GpuSurfaceCellState> solidSurfaceStates;
    if (!engine.syncCurrentPlanetStateBlocking(world) ||
        !engine.downloadActiveSurfaceStates(solidSurfaceStates)) {
        engine.shutdown();
        return false;
    }

    // Verify exposed frozen terrain elevation stayed strictly fixed across all 4 domains over 11 live frames.
    float maxExposedFrozenHeightDriftMeters = 0.0f;
    std::uint32_t exposedFrozenCellsMovedCount = 0U;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        for (std::uint32_t north = 0U; north < engine::gpu::gpuSurfaceDomainDimension; ++north) {
            for (std::uint32_t east = 0U; east < engine::gpu::gpuSurfaceDomainDimension; ++east) {
                if (domainIndex > 0U && east >= 224U && east < 288U && north >= 224U && north < 288U) {
                    continue; // Covered interior coarse cells derive passively from the finer domain.
                }
                const std::size_t idx = flatSurfaceIndex(domainIndex, east, north);
                const float heightBefore =
                    surfaceRightAfterFreeze[idx].bedrockElevationMeters + surfaceRightAfterFreeze[idx].fluidDepthMeters;
                const float heightAfter =
                    solidSurfaceStates[idx].bedrockElevationMeters + solidSurfaceStates[idx].fluidDepthMeters;
                const float deltaHeight = std::abs(heightAfter - heightBefore);
                maxExposedFrozenHeightDriftMeters = std::max(maxExposedFrozenHeightDriftMeters, deltaHeight);
                if (deltaHeight > 0.0f) {
                    exposedFrozenCellsMovedCount += 1U;
                }
            }
        }
    }
    if (exposedFrozenCellsMovedCount > 0U || maxExposedFrozenHeightDriftMeters > 0.0f) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 frozen crust immobility): %u exposed frozen cells changed height across 11 live frames (maxDelta=%.6f m)\n",
            exposedFrozenCellsMovedCount,
            maxExposedFrozenHeightDriftMeters
        );
        engine.shutdown();
        return false;
    }

    const auto solidDiagnostics = world.latestPlanetDiagnostics;
    const auto anchorPlanetSample = derivean::simulation::planet::samplePlanetCellByIndex(
        world.planetGrid,
        world.planetConfiguration,
        world.currentPlanetState,
        world.surfaceAnchor.hostingPlanetCellIndex
    );

    const float expectedSolidPeridotiteSlot =
        static_cast<float>(computeGpuMaterialTableIndex(MaterialIdentifier::Peridotite));
    bool allSurfaceCellsSolidAndArrested = true;
    float worstSurfaceTemp = 0.0f;
    float worstSurfaceSpeed = 0.0f;
    float lowestSurfaceSolidFraction = 1.0f;
    std::uint32_t nonSolidMaterialCount = 0U;
    for (const auto& cell : solidSurfaceStates) {
        worstSurfaceTemp = std::max(worstSurfaceTemp, cell.temperatureKelvin);
        lowestSurfaceSolidFraction = std::min(lowestSurfaceSolidFraction, cell.solidFraction);
        const float safeDepth = std::max(cell.fluidDepthMeters, 1.0e-3f);
        const float speed = std::sqrt(
            cell.momentumEastMetersSquaredPerSecond * cell.momentumEastMetersSquaredPerSecond +
            cell.momentumNorthMetersSquaredPerSecond * cell.momentumNorthMetersSquaredPerSecond
        ) / safeDepth;
        worstSurfaceSpeed = std::max(worstSurfaceSpeed, speed);
        if (std::abs(cell.gpuMaterialIndex - expectedSolidPeridotiteSlot) > 0.25f) {
            nonSolidMaterialCount += 1U;
        }
    }
    if (worstSurfaceTemp >= 1400.0f || lowestSurfaceSolidFraction < 0.999f ||
        worstSurfaceSpeed > 1.0e-6f || nonSolidMaterialCount > 0U) {
        allSurfaceCellsSolidAndArrested = false;
    }

    // Verify landed surface probe inspector reports identical solid Peridotite phase as global planet cell.
    const engine::world::FrameDiagnosticReport solidReport = engine::world::buildFrameDiagnosticReport(
        world, engine.latestProbeResult(), 16.0f / 9.0f, 0.5f, 0.5f, 60.0
    );
    const bool inspectorConsistent =
        solidReport.inspectedVoxelColumn.hasValidHit &&
        solidReport.inspectedVoxelColumn.materialIdentifier == MaterialIdentifier::Peridotite &&
        solidReport.inspectedVoxelColumn.solidFraction >= 0.999 &&
        solidReport.inspectedVoxelColumn.temperatureKelvin < 1400.0 &&
        anchorPlanetSample.materialIdentifier == MaterialIdentifier::Peridotite &&
        anchorPlanetSample.solidFraction >= 0.999;

    if (solidDiagnostics.maximumTemperatureKelvin >= 1400.0 ||
        solidDiagnostics.meanSolidFraction < 0.999 ||
        solidDiagnostics.maximumFlowSpeedMetersPerSecond > 1.0e-6 ||
        std::abs(solidDiagnostics.relativeMassDrift) > 1.0e-5 ||
        std::abs(solidDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5 ||
        !allSurfaceCellsSolidAndArrested ||
        !inspectorConsistent) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 solid +1y): planetMaxT=%.2f K solid=%.4f maxSpeed=%.3e massDrift=%+.3e budgetDrift=%+.3e | surfaceMaxT=%.2f K minSolid=%.4f maxSpeed=%.3e nonSolidMat=%u | inspectorConsistent=%s\n",
            solidDiagnostics.maximumTemperatureKelvin,
            solidDiagnostics.meanSolidFraction,
            solidDiagnostics.maximumFlowSpeedMetersPerSecond,
            solidDiagnostics.relativeMassDrift,
            solidDiagnostics.relativeEnergyBudgetDrift,
            worstSurfaceTemp,
            lowestSurfaceSolidFraction,
            worstSurfaceSpeed,
            nonSolidMaterialCount,
            inspectorConsistent ? "true" : "false"
        );
        engine.shutdown();
        return false;
    }

    // 4. Verify fresh landing onto an already-frozen planet initializes solid Peridotite crust with zero wave speed.
    const auto frozenSiteDirection = derivean::simulation::math::scaleVector(world.surfaceAnchor.anchorDirection, -1.0);
    engine::world::switchActiveViewMode(world, engine::camera::ViewMode::OrbitalGlobe);
    engine::world::landAtPlanetDirection(world, frozenSiteDirection);
    stepEngineDesktopOrder(graphicsDevice, engine, world, 0.016);
    std::vector<engine::gpu::GpuSurfaceCellState> freshlyLandedFrozenSurface;
    if (!engine.downloadActiveSurfaceStates(freshlyLandedFrozenSurface)) {
        engine.shutdown();
        return false;
    }
    const auto& sampleFreshCell = freshlyLandedFrozenSurface[0U];
    const bool freshLandingSolid =
        sampleFreshCell.temperatureKelvin < 1400.0f &&
        sampleFreshCell.solidFraction >= 0.999f &&
        std::abs(sampleFreshCell.gpuMaterialIndex - expectedSolidPeridotiteSlot) < 0.25f &&
        std::abs(sampleFreshCell.momentumEastMetersSquaredPerSecond) < 1.0e-6f &&
        std::abs(sampleFreshCell.momentumNorthMetersSquaredPerSecond) < 1.0e-6f;
    if (!freshLandingSolid) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#77 fresh landing on frozen planet): T=%.2f K solid=%.3f mat=%.0f mom=(%.3e, %.3e)\n",
            sampleFreshCell.temperatureKelvin,
            sampleFreshCell.solidFraction,
            sampleFreshCell.gpuMaterialIndex,
            sampleFreshCell.momentumEastMetersSquaredPerSecond,
            sampleFreshCell.momentumNorthMetersSquaredPerSecond
        );
        engine.shutdown();
        return false;
    }

    engine.shutdown();

    // 5. GPU Slice 0 continuum contracts (Audusse 2004 well-balanced rest over mountainous bedrock
    //    + material-agnostic Water ocean & Granular Sand Coulomb friction arrest on GPU).
    {
        // 5a. Well-balanced rest state over variable mountainous bedrock (b + h == const).
        engine::world::SimulationWorldState restWorld = engine::world::createInitialSimulationWorld(112ULL);
        restWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        restWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        restWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
        restWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        restWorld.initialPlanetState =
            simulation::planet::initializePlanetState(restWorld.planetGrid, restWorld.planetConfiguration);
        for (std::uint32_t i = 0U; i < restWorld.planetGrid.totalCellCount; ++i) {
            const double bedrockMeters = 450.0 * restWorld.planetGrid.cellDirections[i].coordinateY;
            const double fluidDepth = restWorld.planetConfiguration.referenceFluidDepthMeters - bedrockMeters;
            const double theta = simulation::material::computeSpecificEnthalpyEquivalentKelvin(
                restWorld.planetConfiguration.initialMeanTemperatureKelvin,
                restWorld.planetConfiguration.primaryFluidMaterial
            );
            restWorld.initialPlanetState.bedrockElevationMeters[i] = bedrockMeters;
            restWorld.initialPlanetState.fluidDepthMeters[i] = fluidDepth;
            restWorld.initialPlanetState.depthTemperatureProduct[i] = fluidDepth * theta;
        }
        restWorld.currentPlanetState = restWorld.initialPlanetState;
        render::simulation::GpuSimulationEngine restEngine;
        if (!restEngine.initialize(graphicsDevice, restWorld)) {
            return false;
        }
        {
            SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            for (int step = 0; step < 30; ++step) {
                restWorld.elapsedSimulationSeconds += 10.0;
                restWorld.completedSimulationSteps += 1ULL;
                restEngine.dispatchFrameSimulation(
                    cmd, restWorld, 10.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                );
            }
            SDL_SubmitGPUCommandBuffer(cmd);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        }
        const bool restSynced = restEngine.syncCurrentPlanetStateBlocking(restWorld);
        restEngine.shutdown();
        if (!restSynced || restWorld.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#112 GPU Audusse well-balanced rest): maxSpeed=%.4e m/s\n",
                restWorld.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond
            );
            return false;
        }

        // 5b. Material-agnostic Water ocean vs Granular Sand Coulomb friction arrest on GPU.
        auto runMaterialOcean = [&](MaterialIdentifier materialId, double refDepth, double waveAmp,
                                    double& outMaxSpeed, double& outMassDrift) -> bool {
            engine::world::SimulationWorldState matWorld = engine::world::createInitialSimulationWorld(112ULL);
            matWorld.planetConfiguration.primaryFluidMaterial = materialId;
            matWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
            matWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
            matWorld.planetConfiguration.referenceFluidDepthMeters = refDepth;
            matWorld.planetConfiguration.initialMeanTemperatureKelvin = 290.0;
            matWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 10.0;
            matWorld.planetConfiguration.minimumTemperatureKelvin = 273.15;
            matWorld.planetConfiguration.maximumTemperatureKelvin = 320.0;
            matWorld.planetConfiguration.initialWaveAmplitudeMeters = waveAmp;
            matWorld.initialPlanetState =
                simulation::planet::initializePlanetState(matWorld.planetGrid, matWorld.planetConfiguration);
            matWorld.currentPlanetState = matWorld.initialPlanetState;
            render::simulation::GpuSimulationEngine matEngine;
            if (!matEngine.initialize(graphicsDevice, matWorld)) {
                return false;
            }
            {
                SDL_GPUCommandBuffer* cmd = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int step = 0; step < 30; ++step) {
                    matWorld.elapsedSimulationSeconds += 10.0;
                    matWorld.completedSimulationSteps += 1ULL;
                    matEngine.dispatchFrameSimulation(
                        cmd, matWorld, 10.0, glm::vec3{0.0f, 2.0f, 0.0f}, glm::vec3{0.0f, -1.0f, 0.0f}, false
                    );
                }
                SDL_SubmitGPUCommandBuffer(cmd);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool synced = matEngine.syncCurrentPlanetStateBlocking(matWorld);
            outMaxSpeed = matWorld.latestPlanetDiagnostics.maximumFlowSpeedMetersPerSecond;
            outMassDrift = std::abs(matWorld.latestPlanetDiagnostics.relativeMassDrift);
            matEngine.shutdown();
            return synced;
        };
        double waterSpeed = 0.0, waterMassDrift = 0.0;
        double sandSpeed = 0.0, sandMassDrift = 0.0;
        if (!runMaterialOcean(MaterialIdentifier::Water, 3500.0, 25.0, waterSpeed, waterMassDrift) ||
            !runMaterialOcean(MaterialIdentifier::Sand, 100.0, 15.0, sandSpeed, sandMassDrift) ||
            waterSpeed <= 0.01 ||
            waterMassDrift > 1.0e-6 ||
            sandMassDrift > 1.0e-6 ||
            sandSpeed >= waterSpeed * 0.05) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#112 GPU Water vs Sand Coulomb): water(v=%.4f drift=%.2e) sand(v=%.4f drift=%.2e)\n",
                waterSpeed, waterMassDrift, sandSpeed, sandMassDrift
            );
            return false;
        }
    }

    // 6. Issue #118: Production GPU equal-mass Water <-> Ice freezing, melting, and two-sided sensible heat contract.
    //    Verifies that starting from liquid Water (radiative freezing) OR solid Ice (solar melting) at
    //    identical column mass crosses the isothermal 273.15 K plateau, transitions material identity
    //    (Water <-> Ice), conserves total energy budget, yields the exact Feistel (2003) latent heat
    //    of fusion L_f = 333,500 J/kg in both directions, AND uses distinct catalog sensible heat capacities
    //    on both sides of 273.15 K (Ice Ih 2097 J/(kg*K) per Feistel & Wagner 2006 vs Water 4182 J/(kg*K)).
    {
        constexpr double columnDepthMeters = 50.0;
        constexpr double expectedLatentHeatJoulesPerKilogram = 333500.0;
        const auto thermodynamicWaterProperties =
            simulation::material::getMaterialProperties(MaterialIdentifier::Water);
        const auto solidIceProperties =
            simulation::material::getMaterialProperties(MaterialIdentifier::Ice);
        const double liquidWaterSpecificHeat =
            thermodynamicWaterProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        const double solidIceSpecificHeat =
            solidIceProperties.specificHeatCapacityJoulesPerKilogramKelvin;
        const double meltingPointTemperatureKelvin = thermodynamicWaterProperties.solidusTemperatureKelvin;

        auto dispatchJumpAndSync = [&](render::simulation::GpuSimulationEngine& simulationEngine,
                                       engine::world::SimulationWorldState& targetWorld,
                                       double jumpDeltaSeconds) -> bool {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            simulationEngine.dispatchRadiativeTimeJump(commandBuffer, targetWorld, jumpDeltaSeconds);
            SDL_SubmitGPUCommandBuffer(commandBuffer);
            SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            return simulationEngine.syncCurrentPlanetStateBlocking(targetWorld);
        };

        // 6a. Liquid Water (274 K) freezing across 273.15 K plateau into solid Ice (radiative cooling, solar off).
        engine::world::SimulationWorldState waterWorld = engine::world::createInitialSimulationWorld(118ULL);
        waterWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
        waterWorld.planetConfiguration.lloydRelaxationIterations = 8U;
        waterWorld.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Water;
        waterWorld.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
        waterWorld.planetConfiguration.initialMeanTemperatureKelvin = 274.0;
        waterWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        waterWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        waterWorld.planetConfiguration.minimumTemperatureKelvin = 200.0;
        waterWorld.planetConfiguration.maximumTemperatureKelvin = 360.0;
        waterWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
        waterWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        waterWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        waterWorld.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
            waterWorld.planetConfiguration.targetCellSpacingKilometers,
            waterWorld.planetConfiguration.planetRadiusMeters,
            waterWorld.planetConfiguration.lloydRelaxationIterations
        );
        waterWorld.initialPlanetState =
            simulation::planet::initializePlanetState(waterWorld.planetGrid, waterWorld.planetConfiguration);
        waterWorld.currentPlanetState = waterWorld.initialPlanetState;
        const double waterInitialMassKilograms = waterWorld.initialPlanetState.initialTotalFluidMassKilograms;

        render::simulation::GpuSimulationEngine waterEngine;
        if (!waterEngine.initialize(graphicsDevice, waterWorld)) {
            return false;
        }
        // Jump to midpoint of 273.15 K freezing plateau (~325 days) and verify isothermal plateau.
        if (!dispatchJumpAndSync(waterEngine, waterWorld, 325.0 * 86400.0)) {
            waterEngine.shutdown();
            return false;
        }
        const auto waterMidDiagnostics = waterWorld.latestPlanetDiagnostics;
        if (std::abs(waterMidDiagnostics.meanTemperatureKelvin - 273.15) > 0.05 ||
            waterMidDiagnostics.meanSolidFraction <= 0.35 ||
            waterMidDiagnostics.meanSolidFraction >= 0.65) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 Water freezing plateau): meanT=%.3f K meanSolid=%.4f\n",
                waterMidDiagnostics.meanTemperatureKelvin,
                waterMidDiagnostics.meanSolidFraction
            );
            waterEngine.shutdown();
            return false;
        }

        // Complete freezing past solidus (+360 days -> total 685 days) and measure released fusion energy per kg.
        const bool waterFrozenSynced = dispatchJumpAndSync(waterEngine, waterWorld, 360.0 * 86400.0);
        waterEngine.shutdown();
        if (!waterFrozenSynced) {
            return false;
        }
        const auto frozenDiagnostics = waterWorld.latestPlanetDiagnostics;
        const double freezeSensibleJoules =
            waterInitialMassKilograms *
            (liquidWaterSpecificHeat * (274.0 - meltingPointTemperatureKelvin) +
             solidIceSpecificHeat * (meltingPointTemperatureKelvin - frozenDiagnostics.meanTemperatureKelvin));
        const double measuredFreezeLatentJoulesPerKilogram =
            (frozenDiagnostics.totalRadiatedEnergyJoules - freezeSensibleJoules) / waterInitialMassKilograms;
        const bool allCellsFrozenToIce =
            frozenDiagnostics.meanSolidFraction >= 0.999 &&
            frozenDiagnostics.maximumTemperatureKelvin < 273.15 &&
            waterWorld.currentPlanetState.cellMaterialIdentifiers[0U] == MaterialIdentifier::Ice;

        // 6b. Solid Ice (272 K) at EQUAL MASS melting across 273.15 K plateau into liquid Water (solar heating).
        engine::world::SimulationWorldState iceWorld = engine::world::createInitialSimulationWorld(118ULL);
        iceWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
        iceWorld.planetConfiguration.lloydRelaxationIterations = 8U;
        iceWorld.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Ice;
        iceWorld.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
        iceWorld.planetConfiguration.initialMeanTemperatureKelvin = 272.0;
        iceWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
        iceWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
        iceWorld.planetConfiguration.minimumTemperatureKelvin = 200.0;
        iceWorld.planetConfiguration.maximumTemperatureKelvin = 360.0;
        iceWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
        iceWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = true;
        iceWorld.planetConfiguration.astronomyConfiguration.axialObliquityRadians = 0.0;
        iceWorld.planetConfiguration.astronomyConfiguration.presentSolarConstantWattsPerSquareMeter = 7000.0;
        iceWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        iceWorld.planetGrid = waterWorld.planetGrid;
        iceWorld.initialPlanetState =
            simulation::planet::initializePlanetState(iceWorld.planetGrid, iceWorld.planetConfiguration);
        iceWorld.currentPlanetState = iceWorld.initialPlanetState;
        const double iceInitialMassKilograms = iceWorld.initialPlanetState.initialTotalFluidMassKilograms;

        // Verify equal planetary column mass between Water and Ice worlds.
        if (std::abs(iceInitialMassKilograms - waterInitialMassKilograms) / waterInitialMassKilograms > 1.0e-12 ||
            iceWorld.initialPlanetState.cellMaterialIdentifiers[0U] != MaterialIdentifier::Ice) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 equal-mass Ice setup): iceMass=%.6e waterMass=%.6e\n",
                iceInitialMassKilograms,
                waterInitialMassKilograms
            );
            return false;
        }

        render::simulation::GpuSimulationEngine iceEngine;
        if (!iceEngine.initialize(graphicsDevice, iceWorld)) {
            return false;
        }
        // First jump (+400 days): equatorial Ice cells enter the isothermal 273.15 K melting plateau.
        if (!dispatchJumpAndSync(iceEngine, iceWorld, 400.0 * 86400.0)) {
            iceEngine.shutdown();
            return false;
        }
        std::uint32_t equatorialPlateauCellCount = 0U;
        for (std::uint32_t cellIndex = 0U; cellIndex < iceWorld.planetGrid.totalCellCount; ++cellIndex) {
            if (std::abs(iceWorld.planetGrid.cellDirections[cellIndex].coordinateY) < 0.25 &&
                std::abs(iceWorld.currentPlanetState.temperatureKelvin[cellIndex] - 273.15) < 0.05 &&
                iceWorld.currentPlanetState.solidFraction[cellIndex] > 0.1 &&
                iceWorld.currentPlanetState.solidFraction[cellIndex] < 0.9) {
                equatorialPlateauCellCount += 1U;
            }
        }
        if (equatorialPlateauCellCount == 0U) {
            std::fprintf(stderr, "[test-gpu] FAILED (#118 Ice melting plateau): no equatorial cells on 273.15 K plateau\n");
            iceEngine.shutdown();
            return false;
        }

        // Second jump (+450 days): equatorial cells finish melting into liquid Water (solidFraction == 0).
        const bool iceMeltedSynced = dispatchJumpAndSync(iceEngine, iceWorld, 450.0 * 86400.0);
        iceEngine.shutdown();
        if (!iceMeltedSynced) {
            return false;
        }
        const auto meltedDiagnostics = iceWorld.latestPlanetDiagnostics;
        std::uint32_t fullyMeltedCellCount = 0U;
        double sumMeasuredMeltLatentJoulesPerKilogram = 0.0;
        double maximumMeltLatentRelativeError = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < iceWorld.planetGrid.totalCellCount; ++cellIndex) {
            if (iceWorld.currentPlanetState.solidFraction[cellIndex] <= 1.0e-5 &&
                iceWorld.currentPlanetState.cellMaterialIdentifiers[cellIndex] == MaterialIdentifier::Water &&
                iceWorld.currentPlanetState.temperatureKelvin[cellIndex] > 273.2 &&
                iceWorld.currentPlanetState.temperatureKelvin[cellIndex] < 359.0) {
                const double cellDepth = iceWorld.currentPlanetState.fluidDepthMeters[cellIndex];
                const double netEnthalpyDeltaKelvin =
                    (iceWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[cellIndex] -
                     iceWorld.currentPlanetState.cumulativeRadiatedDepthTemperature[cellIndex]) /
                    cellDepth;
                const double cellSensibleHeatingJoulesPerKilogram =
                    solidIceSpecificHeat * (meltingPointTemperatureKelvin - 272.0) +
                    liquidWaterSpecificHeat * (iceWorld.currentPlanetState.temperatureKelvin[cellIndex] - meltingPointTemperatureKelvin);
                const double cellMeasuredLatentJoulesPerKilogram =
                    liquidWaterSpecificHeat * netEnthalpyDeltaKelvin - cellSensibleHeatingJoulesPerKilogram;
                const double relativeError =
                    std::abs(cellMeasuredLatentJoulesPerKilogram - expectedLatentHeatJoulesPerKilogram) /
                    expectedLatentHeatJoulesPerKilogram;
                maximumMeltLatentRelativeError = std::max(maximumMeltLatentRelativeError, relativeError);
                sumMeasuredMeltLatentJoulesPerKilogram += cellMeasuredLatentJoulesPerKilogram;
                fullyMeltedCellCount += 1U;
            }
        }
        const double meanMeasuredMeltLatentJoulesPerKilogram =
            (fullyMeltedCellCount > 0U)
                ? (sumMeasuredMeltLatentJoulesPerKilogram / static_cast<double>(fullyMeltedCellCount))
                : 0.0;
        const double freezeRelativeError =
            std::abs(measuredFreezeLatentJoulesPerKilogram - expectedLatentHeatJoulesPerKilogram) /
            expectedLatentHeatJoulesPerKilogram;
        const double freezeVsMeltRelativeDifference =
            std::abs(measuredFreezeLatentJoulesPerKilogram - meanMeasuredMeltLatentJoulesPerKilogram) /
            expectedLatentHeatJoulesPerKilogram;

        std::printf(
            "[test-gpu] #118 Water<->Ice equal-mass GPU phase fusion: L_freeze=%.1f J/kg (err=%.3e) L_melt=%.1f J/kg (maxCellErr=%.3e, %u melted cells) freezeBudgetDrift=%+.3e meltBudgetDrift=%+.3e\n",
            measuredFreezeLatentJoulesPerKilogram,
            freezeRelativeError,
            meanMeasuredMeltLatentJoulesPerKilogram,
            maximumMeltLatentRelativeError,
            fullyMeltedCellCount,
            frozenDiagnostics.relativeEnergyBudgetDrift,
            meltedDiagnostics.relativeEnergyBudgetDrift
        );
        if (!allCellsFrozenToIce ||
            fullyMeltedCellCount == 0U ||
            freezeRelativeError > 1.0e-3 ||
            maximumMeltLatentRelativeError > 1.0e-3 ||
            freezeVsMeltRelativeDifference > 1.0e-3 ||
            std::abs(frozenDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5 ||
            std::abs(meltedDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
            std::fprintf(stderr, "[test-gpu] FAILED (#118 Water<->Ice equal-mass GPU fusion energy mismatch)\n");
            return false;
        }

        // 6c. Issue #118 P2 regression: Equal-mass sensible heat capacity on BOTH sides of the 273.15 K
        //     phase threshold under 30-day pure radiative cooling (solar & geothermal disabled).
        //     - Solid Ice starting at 260 K must cool with Ice Ih c_p = 2097 J/(kg*K) (Feistel & Wagner 2006).
        //     - Liquid Water starting at 290 K (identical mass) must cool with liquid Water c_p = 4182 J/(kg*K).
        auto runPureSensibleCoolingJump = [&](MaterialIdentifier materialIdentifier,
                                              double initialTemperatureKelvin,
                                              double& outInitialMassKilograms,
                                              double& outFinalTemperatureKelvin,
                                              double& outMeanSolidFraction,
                                              double& outRadiatedEnergyJoules,
                                              double& outEnergyBudgetDrift,
                                              MaterialIdentifier& outFinalMaterialIdentifier) -> bool {
            engine::world::SimulationWorldState coolingWorld = engine::world::createInitialSimulationWorld(118ULL);
            coolingWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
            coolingWorld.planetConfiguration.lloydRelaxationIterations = 8U;
            coolingWorld.planetConfiguration.primaryFluidMaterial = materialIdentifier;
            coolingWorld.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
            coolingWorld.planetConfiguration.initialMeanTemperatureKelvin = initialTemperatureKelvin;
            coolingWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            coolingWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            coolingWorld.planetConfiguration.minimumTemperatureKelvin = 200.0;
            coolingWorld.planetConfiguration.maximumTemperatureKelvin = 360.0;
            coolingWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
            coolingWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            coolingWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
            coolingWorld.planetGrid = waterWorld.planetGrid;
            coolingWorld.initialPlanetState =
                simulation::planet::initializePlanetState(coolingWorld.planetGrid, coolingWorld.planetConfiguration);
            coolingWorld.currentPlanetState = coolingWorld.initialPlanetState;
            outInitialMassKilograms = coolingWorld.initialPlanetState.initialTotalFluidMassKilograms;

            render::simulation::GpuSimulationEngine coolingEngine;
            if (!coolingEngine.initialize(graphicsDevice, coolingWorld)) {
                return false;
            }
            const bool synced = dispatchJumpAndSync(coolingEngine, coolingWorld, 30.0 * 86400.0);
            coolingEngine.shutdown();
            if (!synced) {
                return false;
            }
            outFinalTemperatureKelvin = coolingWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
            outMeanSolidFraction = coolingWorld.latestPlanetDiagnostics.meanSolidFraction;
            outRadiatedEnergyJoules = coolingWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
            outEnergyBudgetDrift = coolingWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            outFinalMaterialIdentifier = coolingWorld.currentPlanetState.cellMaterialIdentifiers[0U];
            return true;
        };

        double solidIceMassKilograms = 0.0;
        double solidIceFinalTemperatureKelvin = 0.0;
        double solidIceMeanSolidFraction = 0.0;
        double solidIceRadiatedJoules = 0.0;
        double solidIceBudgetDrift = 0.0;
        MaterialIdentifier solidIceFinalMaterial = MaterialIdentifier::Air;
        if (!runPureSensibleCoolingJump(
                MaterialIdentifier::Ice,
                260.0,
                solidIceMassKilograms,
                solidIceFinalTemperatureKelvin,
                solidIceMeanSolidFraction,
                solidIceRadiatedJoules,
                solidIceBudgetDrift,
                solidIceFinalMaterial)) {
            return false;
        }

        double liquidWaterMassKilograms = 0.0;
        double liquidWaterFinalTemperatureKelvin = 0.0;
        double liquidWaterMeanSolidFraction = 0.0;
        double liquidWaterRadiatedJoules = 0.0;
        double liquidWaterBudgetDrift = 0.0;
        MaterialIdentifier liquidWaterFinalMaterial = MaterialIdentifier::Air;
        if (!runPureSensibleCoolingJump(
                MaterialIdentifier::Water,
                290.0,
                liquidWaterMassKilograms,
                liquidWaterFinalTemperatureKelvin,
                liquidWaterMeanSolidFraction,
                liquidWaterRadiatedJoules,
                liquidWaterBudgetDrift,
                liquidWaterFinalMaterial)) {
            return false;
        }

        const double solidIceTemperatureDropKelvin = 260.0 - solidIceFinalTemperatureKelvin;
        const double liquidWaterTemperatureDropKelvin = 290.0 - liquidWaterFinalTemperatureKelvin;
        const double measuredSolidIceSpecificHeat =
            solidIceRadiatedJoules / (solidIceMassKilograms * std::max(solidIceTemperatureDropKelvin, 1.0e-9));
        const double measuredLiquidWaterSpecificHeat =
            liquidWaterRadiatedJoules / (liquidWaterMassKilograms * std::max(liquidWaterTemperatureDropKelvin, 1.0e-9));
        const double solidIceSpecificHeatRelativeError =
            std::abs(measuredSolidIceSpecificHeat - solidIceSpecificHeat) / solidIceSpecificHeat;
        const double liquidWaterSpecificHeatRelativeError =
            std::abs(measuredLiquidWaterSpecificHeat - liquidWaterSpecificHeat) / liquidWaterSpecificHeat;
        const double equalMassRelativeDifference =
            std::abs(solidIceMassKilograms - liquidWaterMassKilograms) / std::max(liquidWaterMassKilograms, 1.0);

        std::printf(
            "[test-gpu] #118 sensible cooling (30d equal-mass): Ice(260K->%.4fK, solid=%.6f) c_p=%.2f J/(kg*K) (err=%.3e, drift=%+.3e) | Water(290K->%.4fK, solid=%.6f) c_p=%.2f J/(kg*K) (err=%.3e, drift=%+.3e)\n",
            solidIceFinalTemperatureKelvin,
            solidIceMeanSolidFraction,
            measuredSolidIceSpecificHeat,
            solidIceSpecificHeatRelativeError,
            solidIceBudgetDrift,
            liquidWaterFinalTemperatureKelvin,
            liquidWaterMeanSolidFraction,
            measuredLiquidWaterSpecificHeat,
            liquidWaterSpecificHeatRelativeError,
            liquidWaterBudgetDrift
        );
        if (equalMassRelativeDifference > 1.0e-12 ||
            solidIceFinalMaterial != MaterialIdentifier::Ice ||
            liquidWaterFinalMaterial != MaterialIdentifier::Water ||
            solidIceMeanSolidFraction < 0.999999 ||
            liquidWaterMeanSolidFraction > 1.0e-6 ||
            solidIceTemperatureDropKelvin <= 4.0 ||
            liquidWaterFinalTemperatureKelvin <= meltingPointTemperatureKelvin ||
            solidIceSpecificHeatRelativeError > 1.0e-3 ||
            liquidWaterSpecificHeatRelativeError > 1.0e-3 ||
            std::abs(solidIceBudgetDrift) > 1.0e-6 ||
            std::abs(liquidWaterBudgetDrift) > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 sensible heat capacity on solid Ice vs liquid Water)\n"
            );
            return false;
        }
    }

    return verifyMixedPhaseBoundaryCouplingConservation77(graphicsDevice);
}

} // namespace derivean::application::test
