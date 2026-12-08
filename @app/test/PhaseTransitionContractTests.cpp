// Cohesive GPU contract test suite for Slice 2.2 phase transitions: latent heat plateaus, rock freezing/melting, equal-mass Water<->Ice fusion, sensible heat & optical emissivity (#118), basalt-granite lithology, and #146 water drag at both scales (1199 lines).
#include "device/service/GraphicsDevice.hpp"
#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "runner/fn/StepDesktopGpuFrame.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"
#include "GpuContractTests.hpp"
#include "PlanetThinFilmContractTests.hpp"

#include "material/constant/ThermodynamicConstants.hpp"
#include "material/fn/BlackbodyRadiation.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/inspection/fn/SamplePlanetCell.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/WorldSimulationClock.hpp"
#include "world/inspection/fn/BuildFrameDiagnosticReport.hpp"
#include "world/type/FrameDiagnosticReport.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {

bool verifyPhaseTransitionAndSolidification77(const render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyPlanetThinFilmDepth(graphicsDevice)) {
        return false;
    }
    if (!verifyWaterViscosity146(graphicsDevice)) {
        return false;
    }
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
        restWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
        restWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
        restWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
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
            matWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            matWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
            matWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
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
        const double liquidWaterThermalEmissivity = thermodynamicWaterProperties.thermalEmissivity;
        const double solidIceThermalEmissivity = solidIceProperties.thermalEmissivity;
        const double referenceDensityKilogramsPerCubicMeter =
            thermodynamicWaterProperties.referenceDensityKilogramsPerCubicMeter;
        const double meltingPointTemperatureKelvin = thermodynamicWaterProperties.solidusTemperatureKelvin;
        const double spaceBackgroundTemperatureKelvin =
            simulation::material::cosmicMicrowaveBackgroundTemperatureKelvin;
        const double stefanBoltzmannConstant =
            simulation::material::stefanBoltzmannConstantWattsPerSquareMeterKelvinFourth;

        auto computeBlackbodyFluxDifferenceWattsPerSquareMeter = [&](double temperatureKelvin) -> double {
            return simulation::material::computeRadiativeHeatFluxWattsPerSquareMeter(
                1.0, temperatureKelvin, spaceBackgroundTemperatureKelvin
            );
        };
        auto computeImpliedIntegratedEmissivity = [&](double initialTemperatureKelvin,
                                                      double finalTemperatureKelvin,
                                                      double phaseSpecificHeatJoulesPerKilogramKelvin,
                                                      double durationSeconds) -> double {
            // Exact FP64 power-series integral of dT / (T^4 - T_space^4) over [T_final, T_initial].
            const double spaceFourthPower =
                spaceBackgroundTemperatureKelvin * spaceBackgroundTemperatureKelvin *
                spaceBackgroundTemperatureKelvin * spaceBackgroundTemperatureKelvin;
            double integralInverseTemperatureCubed = 0.0;
            double spacePowerFactor = 1.0;
            for (int seriesIndex = 0; seriesIndex <= 3; ++seriesIndex) {
                const int exponent = 4 * seriesIndex + 3;
                const double term =
                    (std::pow(finalTemperatureKelvin, -exponent) - std::pow(initialTemperatureKelvin, -exponent)) /
                    static_cast<double>(exponent);
                integralInverseTemperatureCubed += spacePowerFactor * term;
                spacePowerFactor *= spaceFourthPower;
            }
            const double arealHeatCapacity =
                referenceDensityKilogramsPerCubicMeter * phaseSpecificHeatJoulesPerKilogramKelvin * columnDepthMeters;
            return (arealHeatCapacity * integralInverseTemperatureCubed) / (stefanBoltzmannConstant * durationSeconds);
        };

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
        waterWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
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
        const double waterMidReportedEmissivity =
            waterWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] /
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(waterWorld.currentPlanetState.temperatureKelvin[0U]);
        if (std::abs(waterMidDiagnostics.meanTemperatureKelvin - 273.15) > 0.05 ||
            waterMidDiagnostics.meanSolidFraction <= 0.35 ||
            waterMidDiagnostics.meanSolidFraction >= 0.65 ||
            std::abs(waterMidReportedEmissivity - liquidWaterThermalEmissivity) > 1.0e-4) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 Water freezing plateau): meanT=%.3f K meanSolid=%.4f eps=%.6f (expected %.3f)\n",
                waterMidDiagnostics.meanTemperatureKelvin,
                waterMidDiagnostics.meanSolidFraction,
                waterMidReportedEmissivity,
                liquidWaterThermalEmissivity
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
        const double frozenIceReportedEmissivity =
            waterWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] /
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(waterWorld.currentPlanetState.temperatureKelvin[0U]);
        const double freezeSensibleJoules =
            waterInitialMassKilograms *
            (liquidWaterSpecificHeat * (274.0 - meltingPointTemperatureKelvin) +
             solidIceSpecificHeat * (meltingPointTemperatureKelvin - frozenDiagnostics.meanTemperatureKelvin));
        const double measuredFreezeLatentJoulesPerKilogram =
            (frozenDiagnostics.totalRadiatedEnergyJoules - freezeSensibleJoules) / waterInitialMassKilograms;
        const bool allCellsFrozenToIce =
            frozenDiagnostics.meanSolidFraction >= 0.999 &&
            frozenDiagnostics.maximumTemperatureKelvin < 273.15 &&
            waterWorld.currentPlanetState.cellMaterialIdentifiers[0U] == MaterialIdentifier::Ice &&
            std::abs(frozenIceReportedEmissivity - solidIceThermalEmissivity) <= 1.0e-4;

        // Verify single-step 685-day freezing jump matches the two-stage (325d + 360d) jump across the lockup emissivity transition.
        engine::world::SimulationWorldState singleFreezeWorld = engine::world::createInitialSimulationWorld(118ULL);
        singleFreezeWorld.planetConfiguration = waterWorld.planetConfiguration;
        singleFreezeWorld.planetGrid = waterWorld.planetGrid;
        singleFreezeWorld.initialPlanetState = waterWorld.initialPlanetState;
        singleFreezeWorld.currentPlanetState = waterWorld.initialPlanetState;
        render::simulation::GpuSimulationEngine singleFreezeEngine;
        if (!singleFreezeEngine.initialize(graphicsDevice, singleFreezeWorld)) {
            return false;
        }
        const bool singleFreezeSynced = dispatchJumpAndSync(singleFreezeEngine, singleFreezeWorld, 685.0 * 86400.0);
        singleFreezeEngine.shutdown();
        if (!singleFreezeSynced) {
            return false;
        }
        const double singleVsStagedFreezeTemperatureDifferenceKelvin = std::abs(
            singleFreezeWorld.latestPlanetDiagnostics.meanTemperatureKelvin - frozenDiagnostics.meanTemperatureKelvin
        );
        if (singleVsStagedFreezeTemperatureDifferenceKelvin > 0.05 ||
            std::abs(singleFreezeWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 Water->Ice lockup semigroup): singleT=%.4f K stagedT=%.4f K diff=%.4f K drift=%+.3e\n",
                singleFreezeWorld.latestPlanetDiagnostics.meanTemperatureKelvin,
                frozenDiagnostics.meanTemperatureKelvin,
                singleVsStagedFreezeTemperatureDifferenceKelvin,
                singleFreezeWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift
            );
            return false;
        }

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
        iceWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
        iceWorld.planetGrid = waterWorld.planetGrid;
        iceWorld.initialPlanetState =
            simulation::planet::initializePlanetState(iceWorld.planetGrid, iceWorld.planetConfiguration);
        iceWorld.currentPlanetState = iceWorld.initialPlanetState;
        const double iceInitialMassKilograms = iceWorld.initialPlanetState.initialTotalFluidMassKilograms;

        // Verify equal planetary column mass and initial solid Ice optical emissivity between Water and Ice worlds.
        const double initialIceReportedEmissivity =
            iceWorld.initialPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] /
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(iceWorld.initialPlanetState.temperatureKelvin[0U]);
        if (std::abs(iceInitialMassKilograms - waterInitialMassKilograms) / waterInitialMassKilograms > 1.0e-12 ||
            iceWorld.initialPlanetState.cellMaterialIdentifiers[0U] != MaterialIdentifier::Ice ||
            std::abs(initialIceReportedEmissivity - solidIceThermalEmissivity) > 1.0e-5) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 equal-mass Ice setup): iceMass=%.6e waterMass=%.6e initEps=%.6f\n",
                iceInitialMassKilograms,
                waterInitialMassKilograms,
                initialIceReportedEmissivity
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
        std::uint32_t remainingSolidIceCellCount = 0U;
        double sumMeasuredMeltLatentJoulesPerKilogram = 0.0;
        double maximumMeltLatentRelativeError = 0.0;
        double maximumMeltedWaterEmissivityError = 0.0;
        double maximumPolarIceEmissivityError = 0.0;
        for (std::uint32_t cellIndex = 0U; cellIndex < iceWorld.planetGrid.totalCellCount; ++cellIndex) {
            const double cellTemperatureKelvin = iceWorld.currentPlanetState.temperatureKelvin[cellIndex];
            const double cellReportedEmissivity =
                iceWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[cellIndex] /
                computeBlackbodyFluxDifferenceWattsPerSquareMeter(cellTemperatureKelvin);
            if (iceWorld.currentPlanetState.solidFraction[cellIndex] <= 1.0e-5 &&
                iceWorld.currentPlanetState.cellMaterialIdentifiers[cellIndex] == MaterialIdentifier::Water &&
                cellTemperatureKelvin > 273.2 &&
                cellTemperatureKelvin < 359.0) {
                const double cellDepth = iceWorld.currentPlanetState.fluidDepthMeters[cellIndex];
                const double netEnthalpyDeltaKelvin =
                    (iceWorld.currentPlanetState.cumulativeAbsorbedSolarDepthTemperature[cellIndex] -
                     iceWorld.currentPlanetState.cumulativeRadiatedDepthTemperature[cellIndex]) /
                    cellDepth;
                const double cellSensibleHeatingJoulesPerKilogram =
                    solidIceSpecificHeat * (meltingPointTemperatureKelvin - 272.0) +
                    liquidWaterSpecificHeat * (cellTemperatureKelvin - meltingPointTemperatureKelvin);
                const double cellMeasuredLatentJoulesPerKilogram =
                    liquidWaterSpecificHeat * netEnthalpyDeltaKelvin - cellSensibleHeatingJoulesPerKilogram;
                const double relativeError =
                    std::abs(cellMeasuredLatentJoulesPerKilogram - expectedLatentHeatJoulesPerKilogram) /
                    expectedLatentHeatJoulesPerKilogram;
                maximumMeltLatentRelativeError = std::max(maximumMeltLatentRelativeError, relativeError);
                maximumMeltedWaterEmissivityError = std::max(
                    maximumMeltedWaterEmissivityError,
                    std::abs(cellReportedEmissivity - liquidWaterThermalEmissivity)
                );
                sumMeasuredMeltLatentJoulesPerKilogram += cellMeasuredLatentJoulesPerKilogram;
                fullyMeltedCellCount += 1U;
            } else if (iceWorld.currentPlanetState.solidFraction[cellIndex] >= 0.999 &&
                       iceWorld.currentPlanetState.cellMaterialIdentifiers[cellIndex] == MaterialIdentifier::Ice) {
                maximumPolarIceEmissivityError = std::max(
                    maximumPolarIceEmissivityError,
                    std::abs(cellReportedEmissivity - solidIceThermalEmissivity)
                );
                remainingSolidIceCellCount += 1U;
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
            "[test-gpu] #118 Water<->Ice equal-mass GPU phase fusion: L_freeze=%.1f J/kg (err=%.3e, eps=%.6f->%.6f) L_melt=%.1f J/kg (maxCellErr=%.3e, %u melted waterEpsErr=%.2e, %u polar iceEpsErr=%.2e) freezeBudgetDrift=%+.3e meltBudgetDrift=%+.3e\n",
            measuredFreezeLatentJoulesPerKilogram,
            freezeRelativeError,
            waterMidReportedEmissivity,
            frozenIceReportedEmissivity,
            meanMeasuredMeltLatentJoulesPerKilogram,
            maximumMeltLatentRelativeError,
            fullyMeltedCellCount,
            maximumMeltedWaterEmissivityError,
            remainingSolidIceCellCount,
            maximumPolarIceEmissivityError,
            frozenDiagnostics.relativeEnergyBudgetDrift,
            meltedDiagnostics.relativeEnergyBudgetDrift
        );
        if (!allCellsFrozenToIce ||
            fullyMeltedCellCount == 0U ||
            remainingSolidIceCellCount == 0U ||
            freezeRelativeError > 1.0e-3 ||
            maximumMeltLatentRelativeError > 1.0e-3 ||
            freezeVsMeltRelativeDifference > 1.0e-3 ||
            maximumMeltedWaterEmissivityError > 1.0e-4 ||
            maximumPolarIceEmissivityError > 1.0e-4 ||
            std::abs(frozenDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5 ||
            std::abs(meltedDiagnostics.relativeEnergyBudgetDrift) > 1.0e-5) {
            std::fprintf(stderr, "[test-gpu] FAILED (#118 Water<->Ice equal-mass GPU fusion energy or emissivity mismatch)\n");
            return false;
        }

        // 6c. Issue #118 P2 regression: Equal-mass sensible heat capacity AND optical-phase longwave emissivity
        //     on BOTH sides of the 273.15 K threshold across planetary jump, surface jump, and live 60 Hz paths.
        //     - Solid Ice (260 K): c_p = 2097 J/(kg*K) (Feistel & Wagner 2006) AND emissivity = 0.970 (Dozier & Warren 1982).
        //     - Liquid Water (290 K, equal mass): c_p = 4182 J/(kg*K) AND emissivity = 0.960 (Salisbury & D'Aria 1992).
        constexpr double sensibleCoolingDurationSeconds = 30.0 * 86400.0;
        struct SensibleCoolingMeasurement {
            double initialMassKilograms = 0.0;
            double finalTemperatureKelvin = 0.0;
            double meanSolidFraction = 0.0;
            double radiatedEnergyJoules = 0.0;
            double energyBudgetDrift = 0.0;
            double reportedOutgoingFluxWattsPerSquareMeter = 0.0;
            double meanReportedOutgoingFluxWattsPerSquareMeter = 0.0;
            double worstSurfaceTemperatureDifferenceKelvin = 0.0;
            double surfaceCenterTemperatureKelvin = 0.0;
            double surfaceCenterRadiatedEnthalpyKelvin = 0.0;
            double surfaceCenterTemperatureRateKelvinPerSecond = 0.0;
            double surfaceCenterSolidFraction = 0.0;
            std::uint32_t surfaceCenterMaterialSlot = 0U;
            MaterialIdentifier finalMaterialIdentifier = MaterialIdentifier::Air;
        };

        auto runPureSensibleCoolingJump = [&](MaterialIdentifier materialIdentifier,
                                              double initialTemperatureKelvin,
                                              SensibleCoolingMeasurement& measurementOut) -> bool {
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
            coolingWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            coolingWorld.planetGrid = waterWorld.planetGrid;
            coolingWorld.initialPlanetState =
                simulation::planet::initializePlanetState(coolingWorld.planetGrid, coolingWorld.planetConfiguration);
            coolingWorld.currentPlanetState = coolingWorld.initialPlanetState;
            engine::world::switchActiveViewMode(coolingWorld, engine::camera::ViewMode::SurfaceVoxels);
            measurementOut.initialMassKilograms = coolingWorld.initialPlanetState.initialTotalFluidMassKilograms;

            render::simulation::GpuSimulationEngine coolingEngine;
            if (!coolingEngine.initialize(graphicsDevice, coolingWorld)) {
                return false;
            }
            const bool synced = dispatchJumpAndSync(coolingEngine, coolingWorld, sensibleCoolingDurationSeconds);
            std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
            const bool downloadedSurface = synced && coolingEngine.downloadActiveSurfaceStates(surfaceStates);
            coolingEngine.shutdown();
            if (!downloadedSurface) {
                return false;
            }
            measurementOut.finalTemperatureKelvin = coolingWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
            measurementOut.meanSolidFraction = coolingWorld.latestPlanetDiagnostics.meanSolidFraction;
            measurementOut.radiatedEnergyJoules = coolingWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules;
            measurementOut.energyBudgetDrift = coolingWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            measurementOut.reportedOutgoingFluxWattsPerSquareMeter =
                coolingWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U];
            measurementOut.meanReportedOutgoingFluxWattsPerSquareMeter =
                coolingWorld.latestPlanetDiagnostics.instantaneousRadiatedPowerWatts /
                coolingWorld.planetGrid.totalSurfaceAreaSquareMeters;
            measurementOut.finalMaterialIdentifier = coolingWorld.currentPlanetState.cellMaterialIdentifiers[0U];

            double worstSurfaceDifferenceKelvin = 0.0;
            for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
                const auto& centerCell = surfaceStates[flatSurfaceIndex(domainIndex, 256U, 256U)];
                worstSurfaceDifferenceKelvin = std::max(
                    worstSurfaceDifferenceKelvin,
                    std::abs(static_cast<double>(centerCell.temperatureKelvin) - measurementOut.finalTemperatureKelvin)
                );
            }
            const auto& domainZeroCenter = surfaceStates[flatSurfaceIndex(0U, 256U, 256U)];
            const double domainZeroDepthMeters = std::max(static_cast<double>(domainZeroCenter.fluidDepthMeters), 1.0e-3);
            measurementOut.worstSurfaceTemperatureDifferenceKelvin = worstSurfaceDifferenceKelvin;
            measurementOut.surfaceCenterTemperatureKelvin = static_cast<double>(domainZeroCenter.temperatureKelvin);
            measurementOut.surfaceCenterRadiatedEnthalpyKelvin =
                (static_cast<double>(domainZeroCenter.cumulativeRadiatedDepthTemperature) +
                 static_cast<double>(domainZeroCenter.cumulativeRadiatedDepthTemperatureLow)) /
                domainZeroDepthMeters;
            measurementOut.surfaceCenterTemperatureRateKelvinPerSecond =
                static_cast<double>(domainZeroCenter.temperatureRateKelvinPerSecond);
            measurementOut.surfaceCenterSolidFraction = static_cast<double>(domainZeroCenter.solidFraction);
            measurementOut.surfaceCenterMaterialSlot = static_cast<std::uint32_t>(
                std::lround(static_cast<double>(domainZeroCenter.gpuMaterialIndex))
            );
            return true;
        };

        SensibleCoolingMeasurement solidIceMeasurement{};
        if (!runPureSensibleCoolingJump(MaterialIdentifier::Ice, 260.0, solidIceMeasurement)) {
            return false;
        }
        SensibleCoolingMeasurement liquidWaterMeasurement{};
        if (!runPureSensibleCoolingJump(MaterialIdentifier::Water, 290.0, liquidWaterMeasurement)) {
            return false;
        }

        const double solidIceTemperatureDropKelvin = 260.0 - solidIceMeasurement.finalTemperatureKelvin;
        const double liquidWaterTemperatureDropKelvin = 290.0 - liquidWaterMeasurement.finalTemperatureKelvin;
        const double measuredSolidIceSpecificHeat =
            solidIceMeasurement.radiatedEnergyJoules /
            (solidIceMeasurement.initialMassKilograms * std::max(solidIceTemperatureDropKelvin, 1.0e-9));
        const double measuredLiquidWaterSpecificHeat =
            liquidWaterMeasurement.radiatedEnergyJoules /
            (liquidWaterMeasurement.initialMassKilograms * std::max(liquidWaterTemperatureDropKelvin, 1.0e-9));
        const double solidIceSpecificHeatRelativeError =
            std::abs(measuredSolidIceSpecificHeat - solidIceSpecificHeat) / solidIceSpecificHeat;
        const double liquidWaterSpecificHeatRelativeError =
            std::abs(measuredLiquidWaterSpecificHeat - liquidWaterSpecificHeat) / liquidWaterSpecificHeat;
        const double equalMassRelativeDifference =
            std::abs(solidIceMeasurement.initialMassKilograms - liquidWaterMeasurement.initialMassKilograms) /
            std::max(liquidWaterMeasurement.initialMassKilograms, 1.0);

        const double solidIceBlackbodyFlux =
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(solidIceMeasurement.finalTemperatureKelvin);
        const double liquidWaterBlackbodyFlux =
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(liquidWaterMeasurement.finalTemperatureKelvin);
        const double solidIceInstantaneousEmissivity =
            solidIceMeasurement.reportedOutgoingFluxWattsPerSquareMeter / solidIceBlackbodyFlux;
        const double solidIceMeanInstantaneousEmissivity =
            solidIceMeasurement.meanReportedOutgoingFluxWattsPerSquareMeter / solidIceBlackbodyFlux;
        const double liquidWaterInstantaneousEmissivity =
            liquidWaterMeasurement.reportedOutgoingFluxWattsPerSquareMeter / liquidWaterBlackbodyFlux;
        const double solidIceIntegratedEmissivity = computeImpliedIntegratedEmissivity(
            260.0, solidIceMeasurement.finalTemperatureKelvin, solidIceSpecificHeat, sensibleCoolingDurationSeconds
        );
        const double liquidWaterIntegratedEmissivity = computeImpliedIntegratedEmissivity(
            290.0, liquidWaterMeasurement.finalTemperatureKelvin, liquidWaterSpecificHeat, sensibleCoolingDurationSeconds
        );

        const double surfaceSolidIceIntegratedEmissivity = computeImpliedIntegratedEmissivity(
            260.0, solidIceMeasurement.surfaceCenterTemperatureKelvin, solidIceSpecificHeat, sensibleCoolingDurationSeconds
        );
        const double surfaceLiquidWaterIntegratedEmissivity = computeImpliedIntegratedEmissivity(
            290.0, liquidWaterMeasurement.surfaceCenterTemperatureKelvin, liquidWaterSpecificHeat, sensibleCoolingDurationSeconds
        );
        const double surfaceSolidIceInstantaneousFlux =
            -solidIceMeasurement.surfaceCenterTemperatureRateKelvinPerSecond *
            referenceDensityKilogramsPerCubicMeter * solidIceSpecificHeat * columnDepthMeters;
        const double surfaceSolidIceInstantaneousEmissivity =
            surfaceSolidIceInstantaneousFlux /
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(solidIceMeasurement.surfaceCenterTemperatureKelvin);
        const double surfaceLiquidWaterInstantaneousFlux =
            -liquidWaterMeasurement.surfaceCenterTemperatureRateKelvinPerSecond *
            referenceDensityKilogramsPerCubicMeter * liquidWaterSpecificHeat * columnDepthMeters;
        const double surfaceLiquidWaterInstantaneousEmissivity =
            surfaceLiquidWaterInstantaneousFlux /
            computeBlackbodyFluxDifferenceWattsPerSquareMeter(liquidWaterMeasurement.surfaceCenterTemperatureKelvin);
        const double surfaceSolidIceSpecificHeat =
            (liquidWaterSpecificHeat * solidIceMeasurement.surfaceCenterRadiatedEnthalpyKelvin) /
            std::max(260.0 - solidIceMeasurement.surfaceCenterTemperatureKelvin, 1.0e-9);
        const double surfaceLiquidWaterSpecificHeat =
            (liquidWaterSpecificHeat * liquidWaterMeasurement.surfaceCenterRadiatedEnthalpyKelvin) /
            std::max(290.0 - liquidWaterMeasurement.surfaceCenterTemperatureKelvin, 1.0e-9);
        const std::uint32_t expectedIceMaterialSlot = computeGpuMaterialTableIndex(MaterialIdentifier::Ice);
        const std::uint32_t expectedWaterMaterialSlot = computeGpuMaterialTableIndex(MaterialIdentifier::Water);

        // Live 60 Hz planetary continuum check (PlanetContinuumCellUpdate.comp.slang) on solid Ice at 260 K.
        double liveSolidIceInstantaneousEmissivity = 0.0;
        double liveSolidIceIntegratedEmissivity = 0.0;
        double liveSolidIceBudgetDrift = 0.0;
        {
            engine::world::SimulationWorldState liveIceWorld = engine::world::createInitialSimulationWorld(118ULL);
            liveIceWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
            liveIceWorld.planetConfiguration.lloydRelaxationIterations = 8U;
            liveIceWorld.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Ice;
            liveIceWorld.planetConfiguration.referenceFluidDepthMeters = columnDepthMeters;
            liveIceWorld.planetConfiguration.initialMeanTemperatureKelvin = 260.0;
            liveIceWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
            liveIceWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
            liveIceWorld.planetConfiguration.minimumTemperatureKelvin = 200.0;
            liveIceWorld.planetConfiguration.maximumTemperatureKelvin = 360.0;
            liveIceWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
            liveIceWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
            liveIceWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
            liveIceWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
            liveIceWorld.planetGrid = waterWorld.planetGrid;
            liveIceWorld.initialPlanetState =
                simulation::planet::initializePlanetState(liveIceWorld.planetGrid, liveIceWorld.planetConfiguration);
            liveIceWorld.currentPlanetState = liveIceWorld.initialPlanetState;

            render::simulation::GpuSimulationEngine liveIceEngine;
            if (!liveIceEngine.initialize(graphicsDevice, liveIceWorld)) {
                return false;
            }
            constexpr int liveStepCount = 60;
            constexpr double liveStepSeconds = 1.0 / 60.0;
            {
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                for (int stepIndex = 0; stepIndex < liveStepCount; ++stepIndex) {
                    const double consumedSeconds =
                        engine::world::consumeFrameSimulationDeltaSeconds(liveIceWorld, liveStepSeconds);
                    liveIceEngine.dispatchFrameSimulation(
                        commandBuffer,
                        liveIceWorld,
                        consumedSeconds,
                        glm::vec3{0.0f, 2.0f, 0.0f},
                        glm::vec3{0.0f, -1.0f, 0.0f},
                        false
                    );
                }
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
            }
            const bool syncedLiveIce = liveIceEngine.syncCurrentPlanetStateBlocking(liveIceWorld);
            liveIceEngine.shutdown();
            if (!syncedLiveIce) {
                return false;
            }
            const double liveFinalTemperatureKelvin = liveIceWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
            const double liveBlackbodyFlux = computeBlackbodyFluxDifferenceWattsPerSquareMeter(liveFinalTemperatureKelvin);
            liveSolidIceInstantaneousEmissivity =
                liveIceWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] / liveBlackbodyFlux;
            const double liveMeanFluxFromRadiatedEnergy =
                liveIceWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules /
                (liveIceWorld.planetGrid.totalSurfaceAreaSquareMeters *
                 std::max(liveIceWorld.elapsedSimulationSeconds, 1.0e-9));
            liveSolidIceIntegratedEmissivity =
                liveMeanFluxFromRadiatedEnergy / computeBlackbodyFluxDifferenceWattsPerSquareMeter(260.0);
            liveSolidIceBudgetDrift = liveIceWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
        }

        std::printf(
            "[test-gpu] #118 sensible cooling & optical emissivity (30d equal-mass): "
            "Ice(260K->%.4fK, solid=%.6f, c_p=%.2f err=%.2e, flux=%.4f W/m^2, epsInst=%.6f epsInt=%.6f, surfEpsInst=%.6f surfEpsInt=%.6f surfCp=%.2f, live60Eps=%.6f/%.6f, drift=%+.2e) | "
            "Water(290K->%.4fK, solid=%.6f, c_p=%.2f err=%.2e, flux=%.4f W/m^2, epsInst=%.6f epsInt=%.6f, surfEpsInst=%.6f surfEpsInt=%.6f surfCp=%.2f, drift=%+.2e)\n",
            solidIceMeasurement.finalTemperatureKelvin,
            solidIceMeasurement.meanSolidFraction,
            measuredSolidIceSpecificHeat,
            solidIceSpecificHeatRelativeError,
            solidIceMeasurement.reportedOutgoingFluxWattsPerSquareMeter,
            solidIceInstantaneousEmissivity,
            solidIceIntegratedEmissivity,
            surfaceSolidIceInstantaneousEmissivity,
            surfaceSolidIceIntegratedEmissivity,
            surfaceSolidIceSpecificHeat,
            liveSolidIceInstantaneousEmissivity,
            liveSolidIceIntegratedEmissivity,
            solidIceMeasurement.energyBudgetDrift,
            liquidWaterMeasurement.finalTemperatureKelvin,
            liquidWaterMeasurement.meanSolidFraction,
            measuredLiquidWaterSpecificHeat,
            liquidWaterSpecificHeatRelativeError,
            liquidWaterMeasurement.reportedOutgoingFluxWattsPerSquareMeter,
            liquidWaterInstantaneousEmissivity,
            liquidWaterIntegratedEmissivity,
            surfaceLiquidWaterInstantaneousEmissivity,
            surfaceLiquidWaterIntegratedEmissivity,
            surfaceLiquidWaterSpecificHeat,
            liquidWaterMeasurement.energyBudgetDrift
        );
        if (equalMassRelativeDifference > 1.0e-12 ||
            solidIceMeasurement.finalMaterialIdentifier != MaterialIdentifier::Ice ||
            liquidWaterMeasurement.finalMaterialIdentifier != MaterialIdentifier::Water ||
            solidIceMeasurement.meanSolidFraction < 0.999999 ||
            liquidWaterMeasurement.meanSolidFraction > 1.0e-6 ||
            solidIceTemperatureDropKelvin <= 4.0 ||
            liquidWaterMeasurement.finalTemperatureKelvin <= meltingPointTemperatureKelvin ||
            solidIceSpecificHeatRelativeError > 1.0e-3 ||
            liquidWaterSpecificHeatRelativeError > 1.0e-3 ||
            std::abs(solidIceInstantaneousEmissivity - solidIceThermalEmissivity) > 1.0e-4 ||
            std::abs(solidIceMeanInstantaneousEmissivity - solidIceThermalEmissivity) > 1.0e-4 ||
            std::abs(solidIceIntegratedEmissivity - solidIceThermalEmissivity) > 5.0e-4 ||
            std::abs(liquidWaterInstantaneousEmissivity - liquidWaterThermalEmissivity) > 1.0e-4 ||
            std::abs(liquidWaterIntegratedEmissivity - liquidWaterThermalEmissivity) > 5.0e-4 ||
            solidIceMeasurement.worstSurfaceTemperatureDifferenceKelvin > 1.0e-3 ||
            liquidWaterMeasurement.worstSurfaceTemperatureDifferenceKelvin > 1.0e-3 ||
            solidIceMeasurement.surfaceCenterSolidFraction < 0.999999 ||
            liquidWaterMeasurement.surfaceCenterSolidFraction > 1.0e-6 ||
            solidIceMeasurement.surfaceCenterMaterialSlot != expectedIceMaterialSlot ||
            liquidWaterMeasurement.surfaceCenterMaterialSlot != expectedWaterMaterialSlot ||
            std::abs(surfaceSolidIceInstantaneousEmissivity - solidIceThermalEmissivity) > 1.0e-4 ||
            std::abs(surfaceSolidIceIntegratedEmissivity - solidIceThermalEmissivity) > 5.0e-4 ||
            std::abs(surfaceLiquidWaterInstantaneousEmissivity - liquidWaterThermalEmissivity) > 1.0e-4 ||
            std::abs(surfaceLiquidWaterIntegratedEmissivity - liquidWaterThermalEmissivity) > 5.0e-4 ||
            std::abs(surfaceSolidIceSpecificHeat - solidIceSpecificHeat) / solidIceSpecificHeat > 1.0e-3 ||
            std::abs(surfaceLiquidWaterSpecificHeat - liquidWaterSpecificHeat) / liquidWaterSpecificHeat > 1.0e-3 ||
            std::abs(liveSolidIceInstantaneousEmissivity - solidIceThermalEmissivity) > 1.0e-4 ||
            std::abs(liveSolidIceIntegratedEmissivity - solidIceThermalEmissivity) > 5.0e-4 ||
            std::abs(liveSolidIceBudgetDrift) > 1.0e-6 ||
            std::abs(solidIceMeasurement.energyBudgetDrift) > 1.0e-6 ||
            std::abs(liquidWaterMeasurement.energyBudgetDrift) > 1.0e-6) {
            std::fprintf(
                stderr,
                "[test-gpu] FAILED (#118 sensible heat capacity or optical thermal emissivity on solid Ice vs liquid Water)\n"
            );
            return false;
        }

        // 6d. Issue #118 review P2 regression: Differentiated solid Granite crust over a Peridotite
        //     thermodynamic parent must preserve Granite optical emissivity (0.92 vs Peridotite 0.94)
        //     in both radiative ledger integration and instantaneous outgoing flux diagnostics across
        //     production GPU radiative time jumps AND live 60 Hz steps.
        {
            const auto graniteProperties = simulation::material::getMaterialProperties(MaterialIdentifier::Granite);
            const auto peridotiteProperties = simulation::material::getMaterialProperties(MaterialIdentifier::Peridotite);
            const double expectedGraniteEmissivity = graniteProperties.thermalEmissivity;
            const double expectedPeridotiteEmissivity = peridotiteProperties.thermalEmissivity;
            constexpr double initialSilicateTemperatureKelvin = 800.0;
            constexpr double testDurationSeconds = 1.0;

            auto buildDifferentiatedRockWorld = [&](bool useDifferentiatedGranite) {
                engine::world::SimulationWorldState rockWorld = engine::world::createInitialSimulationWorld(118ULL);
                rockWorld.planetConfiguration.targetCellSpacingKilometers = 440.0;
                rockWorld.planetConfiguration.lloydRelaxationIterations = 8U;
                rockWorld.planetConfiguration.primaryFluidMaterial = MaterialIdentifier::Peridotite;
                rockWorld.planetConfiguration.referenceFluidDepthMeters = 200.0;
                rockWorld.planetConfiguration.initialMeanTemperatureKelvin = initialSilicateTemperatureKelvin;
                rockWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
                rockWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
                rockWorld.planetConfiguration.minimumTemperatureKelvin = 200.0;
                rockWorld.planetConfiguration.maximumTemperatureKelvin = 3000.0;
                rockWorld.planetConfiguration.enableRadiativeCoolingToSpace = true;
                rockWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
                rockWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = true;
                rockWorld.planetConfiguration.interiorConfiguration.enableDifferentiationAndIsostasy = true;
                rockWorld.planetConfiguration.interiorConfiguration.enableMantleConvectionAndPlumes = false;
                rockWorld.planetConfiguration.interiorConfiguration.enableRadiogenicDecay = false;
                rockWorld.planetConfiguration.interiorConfiguration.enableCrustalGrowth = false;
                rockWorld.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin =
                    initialSilicateTemperatureKelvin;
                rockWorld.planetConfiguration.interiorConfiguration.upperMantleInitialTemperatureOffsetKelvin = 0.0;
                rockWorld.planetConfiguration.interiorConfiguration.initialMantlePerturbationRmsKelvin = 0.0;
                rockWorld.planetConfiguration.interiorConfiguration.initialCrustThicknessMeters = 3000.0;
                rockWorld.planetGrid = waterWorld.planetGrid;
                rockWorld.initialPlanetState =
                    simulation::planet::initializePlanetState(rockWorld.planetGrid, rockWorld.planetConfiguration);
                if (useDifferentiatedGranite) {
                    const std::size_t cellCount = rockWorld.initialPlanetState.cellMaterialIdentifiers.size();
                    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
                        rockWorld.initialPlanetState.cellMaterialIdentifiers[cellIndex] = MaterialIdentifier::Granite;
                        rockWorld.initialPlanetState.chemicalCrustThicknessMeters[cellIndex] = 3000.0;
                        rockWorld.initialPlanetState.crustFelsicFraction[cellIndex] = 0.80;
                        rockWorld.initialPlanetState.chemicalCrustMassKilogramsPerSquareMeter[cellIndex] =
                            3000.0 * graniteProperties.referenceDensityKilogramsPerCubicMeter;
                    }
                }
                rockWorld.currentPlanetState = rockWorld.initialPlanetState;
                engine::world::switchActiveViewMode(rockWorld, engine::camera::ViewMode::SurfaceVoxels);
                return rockWorld;
            };

            struct DifferentiatedOpticalMeasurement {
                MaterialIdentifier finalMaterialIdentifier = MaterialIdentifier::Air;
                double ledgerEmissivity = 0.0;
                double instantaneousEmissivity = 0.0;
                double surfaceInstantaneousEmissivity = 0.0;
                double energyBudgetDrift = 0.0;
            };
            auto runDifferentiatedJump = [&](bool useDifferentiatedGranite,
                                             DifferentiatedOpticalMeasurement& measurementOut) -> bool {
                engine::world::SimulationWorldState rockWorld = buildDifferentiatedRockWorld(useDifferentiatedGranite);
                render::simulation::GpuSimulationEngine rockEngine;
                if (!rockEngine.initialize(graphicsDevice, rockWorld)) {
                    return false;
                }
                const bool synced = dispatchJumpAndSync(rockEngine, rockWorld, testDurationSeconds);
                std::vector<engine::gpu::GpuSurfaceCellState> surfaceStates;
                const bool downloadedSurface = synced && rockEngine.downloadActiveSurfaceStates(surfaceStates);
                rockEngine.shutdown();
                if (!downloadedSurface) {
                    return false;
                }
                const double finalTemperatureKelvin = rockWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
                const double meanTemperatureKelvin = 0.5 * (initialSilicateTemperatureKelvin + finalTemperatureKelvin);
                const double ledgerMeanFlux =
                    rockWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules /
                    (rockWorld.planetGrid.totalSurfaceAreaSquareMeters * testDurationSeconds);
                measurementOut.finalMaterialIdentifier = rockWorld.currentPlanetState.cellMaterialIdentifiers[0U];
                measurementOut.ledgerEmissivity =
                    ledgerMeanFlux / computeBlackbodyFluxDifferenceWattsPerSquareMeter(meanTemperatureKelvin);
                measurementOut.instantaneousEmissivity =
                    rockWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] /
                    computeBlackbodyFluxDifferenceWattsPerSquareMeter(finalTemperatureKelvin);
                const auto& domainZeroCenter = surfaceStates[flatSurfaceIndex(0U, 256U, 256U)];
                const double domainZeroDepth = std::max(static_cast<double>(domainZeroCenter.fluidDepthMeters), 1.0e-3);
                const double surfaceRadiatedEnthalpy =
                    (static_cast<double>(domainZeroCenter.cumulativeRadiatedDepthTemperature) +
                     static_cast<double>(domainZeroCenter.cumulativeRadiatedDepthTemperatureLow)) /
                    domainZeroDepth;
                const auto thermodynamicPeridotiteProperties = simulation::material::getMaterialProperties(
                    simulation::material::resolveThermodynamicMaterialIdentifier(MaterialIdentifier::Peridotite)
                );
                const double peridotiteVolumetricHeatCapacity =
                    thermodynamicPeridotiteProperties.referenceDensityKilogramsPerCubicMeter *
                    thermodynamicPeridotiteProperties.specificHeatCapacityJoulesPerKilogramKelvin;
                const double surfaceMeanFlux =
                    (surfaceRadiatedEnthalpy * peridotiteVolumetricHeatCapacity * 200.0) / testDurationSeconds;
                measurementOut.surfaceInstantaneousEmissivity =
                    surfaceMeanFlux / computeBlackbodyFluxDifferenceWattsPerSquareMeter(meanTemperatureKelvin);
                measurementOut.energyBudgetDrift = rockWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
                return true;
            };

            DifferentiatedOpticalMeasurement graniteJump{};
            DifferentiatedOpticalMeasurement peridotiteJump{};
            if (!runDifferentiatedJump(true, graniteJump) || !runDifferentiatedJump(false, peridotiteJump)) {
                return false;
            }

            DifferentiatedOpticalMeasurement graniteLive{};
            {
                engine::world::SimulationWorldState liveRockWorld = buildDifferentiatedRockWorld(true);
                render::simulation::GpuSimulationEngine liveRockEngine;
                if (!liveRockEngine.initialize(graphicsDevice, liveRockWorld)) {
                    return false;
                }
                constexpr int liveStepCount = 60;
                constexpr double liveStepDeltaSeconds = 1.0 / 60.0;
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
                if (commandBuffer == nullptr) {
                    liveRockEngine.shutdown();
                    return false;
                }
                for (int stepIndex = 0; stepIndex < liveStepCount; ++stepIndex) {
                    liveRockWorld.elapsedSimulationSeconds += liveStepDeltaSeconds;
                    liveRockEngine.dispatchFrameSimulation(
                        commandBuffer,
                        liveRockWorld,
                        liveStepDeltaSeconds,
                        glm::vec3{0.0f, 2.0f, 0.0f},
                        glm::vec3{0.0f, -1.0f, 0.0f},
                        false
                    );
                }
                SDL_SubmitGPUCommandBuffer(commandBuffer);
                SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
                const bool syncedLive = liveRockEngine.syncCurrentPlanetStateBlocking(liveRockWorld);
                liveRockEngine.shutdown();
                if (!syncedLive) {
                    return false;
                }
                const double finalTemperatureKelvin = liveRockWorld.latestPlanetDiagnostics.meanTemperatureKelvin;
                const double meanTemperatureKelvin = 0.5 * (initialSilicateTemperatureKelvin + finalTemperatureKelvin);
                const double ledgerMeanFlux =
                    liveRockWorld.latestPlanetDiagnostics.totalRadiatedEnergyJoules /
                    (liveRockWorld.planetGrid.totalSurfaceAreaSquareMeters *
                     std::max(liveRockWorld.elapsedSimulationSeconds, 1.0e-9));
                graniteLive.finalMaterialIdentifier = liveRockWorld.currentPlanetState.cellMaterialIdentifiers[0U];
                graniteLive.ledgerEmissivity =
                    ledgerMeanFlux / computeBlackbodyFluxDifferenceWattsPerSquareMeter(meanTemperatureKelvin);
                graniteLive.instantaneousEmissivity =
                    liveRockWorld.currentPlanetState.outgoingLongwaveFluxWattsPerSquareMeter[0U] /
                    computeBlackbodyFluxDifferenceWattsPerSquareMeter(finalTemperatureKelvin);
                graniteLive.energyBudgetDrift = liveRockWorld.latestPlanetDiagnostics.relativeEnergyBudgetDrift;
            }

            std::printf(
                "[test-gpu] #118 differentiated Granite over Peridotite (800 K, 1s): "
                "jumpGranite(mat=%u epsLedger=%.6f epsInst=%.6f surfEps=%.6f drift=%+.2e) | "
                "liveGranite(mat=%u epsLedger=%.6f epsInst=%.6f drift=%+.2e) | "
                "jumpPeridotite(mat=%u epsLedger=%.6f epsInst=%.6f)\n",
                static_cast<unsigned>(graniteJump.finalMaterialIdentifier),
                graniteJump.ledgerEmissivity,
                graniteJump.instantaneousEmissivity,
                graniteJump.surfaceInstantaneousEmissivity,
                graniteJump.energyBudgetDrift,
                static_cast<unsigned>(graniteLive.finalMaterialIdentifier),
                graniteLive.ledgerEmissivity,
                graniteLive.instantaneousEmissivity,
                graniteLive.energyBudgetDrift,
                static_cast<unsigned>(peridotiteJump.finalMaterialIdentifier),
                peridotiteJump.ledgerEmissivity,
                peridotiteJump.instantaneousEmissivity
            );
            if (graniteJump.finalMaterialIdentifier != MaterialIdentifier::Granite ||
                graniteLive.finalMaterialIdentifier != MaterialIdentifier::Granite ||
                peridotiteJump.finalMaterialIdentifier != MaterialIdentifier::Peridotite ||
                std::abs(graniteJump.ledgerEmissivity - expectedGraniteEmissivity) > 1.0e-4 ||
                std::abs(graniteJump.instantaneousEmissivity - expectedGraniteEmissivity) > 1.0e-4 ||
                std::abs(graniteJump.surfaceInstantaneousEmissivity - expectedGraniteEmissivity) > 2.0e-4 ||
                std::abs(graniteLive.ledgerEmissivity - expectedGraniteEmissivity) > 1.0e-4 ||
                std::abs(graniteLive.instantaneousEmissivity - expectedGraniteEmissivity) > 1.0e-4 ||
                std::abs(peridotiteJump.ledgerEmissivity - expectedPeridotiteEmissivity) > 1.0e-4 ||
                std::abs(peridotiteJump.instantaneousEmissivity - expectedPeridotiteEmissivity) > 1.0e-4 ||
                std::abs(graniteJump.energyBudgetDrift) > 1.0e-6 ||
                std::abs(graniteLive.energyBudgetDrift) > 1.0e-6) {
                std::fprintf(
                    stderr,
                    "[test-gpu] FAILED (#118 differentiated Granite optical emissivity mismatch)\n"
                );
                return false;
            }
        }
    }

    return verifyMixedPhaseBoundaryCouplingConservation77(graphicsDevice);
}

} // namespace derivean::application::test
