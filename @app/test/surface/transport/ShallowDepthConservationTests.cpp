// Shared shallow-water fixtures compare volume, enthalpy, and composition across equilibrium, runoff, and wetting during the same production continuum pass (812 lines).
#include "surface/transport/ShallowFlowChecks.hpp"

#include "surface/transport/AdvectionMaterialFixture.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "gpu/type/GpuSurfaceCellState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "surface/fixture/SurfaceCellIndex.hpp"
#include "world/type/SimulationWorldState.hpp"

#include "gpu/constant/GpuSurfaceDomainConstants.hpp"
#include "gpu/fn/BuildGpuInitialBuffers.hpp"
#include "gpu/fn/BuildSurfaceCrustReliefParams.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "material/fn/PhaseEquilibrium.hpp"
#include "material/type/MaterialIdentifier.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/fn/CommittedSimulationEventLedger.hpp"
#include "simulation/fn/GpuResourceFactory.hpp"
#include "simulation/fn/GpuTransferOperations.hpp"
#include "simulation/fn/PlanetComputeDispatch.hpp"
#include "simulation/fn/SurfaceComputeDispatch.hpp"
#include "simulation/fn/SurfaceRadiativeCoolingDispatch.hpp"
#include "simulation/fn/SurfaceRegionPersistence.hpp"
#include "simulation/fn/SurfaceRegionReplay.hpp"
#include "time/fn/SimulationClockOperations.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <initializer_list>
#include <vector>

namespace derivean::application::test::surface::transport {

bool verifyShallowDepthConservationAndRunoff131(const render::device::GraphicsDevice& graphicsDevice) {
    engine::world::SimulationWorldState simulationWorld = engine::world::createInitialSimulationWorld(42ULL);
    simulationWorld.planetConfiguration.enableRadiativeCoolingToSpace = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableCoriolisForce = false;
    simulationWorld.planetConfiguration.astronomyConfiguration.enableSolarInsolation = false;
    simulationWorld.planetConfiguration.interiorConfiguration.enableInteriorGeothermalHeat = false;
    simulationWorld.planetConfiguration.initialTemperatureAnomalyKelvin = 0.0;
    simulationWorld.planetConfiguration.initialWaveAmplitudeMeters = 0.0;
    simulationWorld.initialPlanetState =
        simulation::planet::initializePlanetState(simulationWorld.planetGrid, simulationWorld.planetConfiguration);
    simulationWorld.currentPlanetState = simulationWorld.initialPlanetState;

    render::simulation::GpuSimulationEngine simulationEngine;
    if (!simulationEngine.initialize(graphicsDevice, simulationWorld)) {
        return false;
    }

    std::vector<engine::gpu::GpuSurfaceCellState> initialStates;
    if (!simulationEngine.downloadActiveSurfaceStates(initialStates)) {
        simulationEngine.shutdown();
        return false;
    }

    const simulation::material::MaterialIdentifier primaryMaterial =
        simulation::material::MaterialIdentifier::SilicateMagma;
    const simulation::material::MaterialIdentifier waterMaterial =
        simulation::material::MaterialIdentifier::Water;
    const float liquidMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(primaryMaterial));
    const float thermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(primaryMaterial)
        )
    );
    const float waterMaterialIndex =
        static_cast<float>(simulation::material::computeGpuMaterialTableIndex(waterMaterial));
    const float waterThermodynamicMaterialIndex = static_cast<float>(
        simulation::material::computeGpuMaterialTableIndex(
            simulation::material::resolveThermodynamicMaterialIdentifier(waterMaterial)
        )
    );
    constexpr double restingTemperatureKelvin = 2250.0;
    const double restingSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(restingTemperatureKelvin, primaryMaterial);
    constexpr double waterTemperatureKelvin = 293.15;
    const double waterSpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(waterTemperatureKelvin, waterMaterial);
    const double mushyTemperatureKelvin = 1645.0; // 30% solid, 70% liquid (mobile fraction 0.50) for SilicateMagma
    const double mushySpecificEnthalpy =
        simulation::material::computeSpecificEnthalpyEquivalentKelvin(mushyTemperatureKelvin, primaryMaterial);
    const simulation::material::PhaseEquilibriumState expectedMushyPhase =
        simulation::material::equilibratePhaseFromEnthalpy(mushySpecificEnthalpy, primaryMaterial);

    auto assignColumnStateWithMaterial = [&](engine::gpu::GpuSurfaceCellState& cell,
                                             float fluidDepthMeters,
                                             float bedrockElevationMeters,
                                             double specificEnthalpyKelvin,
                                             double temperatureKelvin,
                                             float solidFraction,
                                             float velocityEastMetersPerSecond,
                                             float columnMaterialIndex,
                                             float columnThermodynamicIndex) {
        const double totalEnthalpy = static_cast<double>(fluidDepthMeters) * specificEnthalpyKelvin;
        const float enthalpyHigh = static_cast<float>(totalEnthalpy);
        const float enthalpyLow = static_cast<float>(totalEnthalpy - static_cast<double>(enthalpyHigh));
        cell.fluidDepthMeters = fluidDepthMeters;
        cell.momentumEastMetersSquaredPerSecond = fluidDepthMeters * velocityEastMetersPerSecond;
        cell.momentumNorthMetersSquaredPerSecond = 0.0f;
        cell.temperatureKelvin = static_cast<float>(temperatureKelvin);
        cell.depthTemperatureProduct = enthalpyHigh;
        cell.depthTemperatureProductLow = enthalpyLow;
        cell.depthRateMetersPerSecond = 0.0f;
        cell.temperatureRateKelvinPerSecond = 0.0f;
        cell.solidFraction = solidFraction;
        cell.bedrockElevationMeters = bedrockElevationMeters;
        cell.gpuMaterialIndex = columnMaterialIndex;
        cell.thermodynamicMaterialIndex = columnThermodynamicIndex;
    };
    auto assignColumnState = [&](engine::gpu::GpuSurfaceCellState& cell,
                                 float fluidDepthMeters,
                                 float bedrockElevationMeters,
                                 double specificEnthalpyKelvin,
                                 double temperatureKelvin,
                                 float solidFraction,
                                 float velocityEastMetersPerSecond) {
        assignColumnStateWithMaterial(
            cell,
            fluidDepthMeters,
            bedrockElevationMeters,
            specificEnthalpyKelvin,
            temperatureKelvin,
            solidFraction,
            velocityEastMetersPerSecond,
            liquidMaterialIndex,
            thermodynamicMaterialIndex
        );
    };

    // Part 1: Exact #131 Metal reproduction — calm flat free surface over uneven raised shallow bathymetry in D0.
    std::vector<engine::gpu::GpuSurfaceCellState> lakeAtRestStates = initialStates;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float domainReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainOffset =
            static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            assignColumnState(
                lakeAtRestStates[domainOffset + cellOffset],
                domainReferenceDepthMeters,
                0.0f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    const float domainZeroReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[0U];
    const float domainOneReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[1U];
    constexpr float shallowPatchDepthMeters = 0.30f;
    constexpr float ultraShallowShoalDepthMeters = 0.05f;
    constexpr float subMillimeterFilmDepthMeters = 0.0004f;
    constexpr std::uint32_t patchMinimumIndex = 240U;
    constexpr std::uint32_t patchMaximumIndex = 271U;
    for (std::uint32_t northIndex = patchMinimumIndex; northIndex <= patchMaximumIndex; ++northIndex) {
        for (std::uint32_t eastIndex = patchMinimumIndex; eastIndex <= patchMaximumIndex; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                shallowPatchDepthMeters,
                domainZeroReferenceDepthMeters - shallowPatchDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    // Add a 0.05 m sub-shoal, a 0.4 mm sub-millimeter film, and a dry island (h = 0, b = 4.50 m) inside D0,
    // plus a 0.30 m shallow flat-surface patch inside D1 (single-substep SurfaceContinuumStep coverage).
    for (std::uint32_t northIndex = 200U; northIndex < 216U; ++northIndex) {
        for (std::uint32_t eastIndex = 200U; eastIndex < 216U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                ultraShallowShoalDepthMeters,
                domainZeroReferenceDepthMeters - ultraShallowShoalDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 200U; northIndex < 212U; ++northIndex) {
        for (std::uint32_t eastIndex = 232U; eastIndex < 244U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                subMillimeterFilmDepthMeters,
                domainZeroReferenceDepthMeters - subMillimeterFilmDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 200U; northIndex < 212U; ++northIndex) {
        for (std::uint32_t eastIndex = 296U; eastIndex < 308U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                0.0f,
                domainZeroReferenceDepthMeters + 0.50f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }
    for (std::uint32_t northIndex = 100U; northIndex < 116U; ++northIndex) {
        for (std::uint32_t eastIndex = 100U; eastIndex < 116U; ++eastIndex) {
            assignColumnState(
                lakeAtRestStates[flatSurfaceIndex(1U, eastIndex, northIndex)],
                shallowPatchDepthMeters,
                domainOneReferenceDepthMeters - shallowPatchDepthMeters,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    const double domainZeroCellAreaSquareMeters =
        static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]) *
        static_cast<double>(engine::gpu::gpuSurfaceDomainSpacingMeters[0U]);
    double initialLakeVolumeCubicMeters = 0.0;
    double initialLakeEnthalpyKelvinCubicMeters = 0.0;
    for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
        const auto& cell = lakeAtRestStates[cellOffset];
        initialLakeVolumeCubicMeters += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
        initialLakeEnthalpyKelvinCubicMeters +=
            (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
            domainZeroCellAreaSquareMeters;
    }

    if (!simulationEngine.uploadSurfaceStatesBlocking(lakeAtRestStates)) {
        simulationEngine.shutdown();
        return false;
    }

    auto advanceSurfaceFrames = [&](std::uint32_t frameCount) {
        for (std::uint32_t frameIndex = 0U; frameIndex < frameCount; ++frameIndex) {
            const double stepDeltaSeconds = engine::world::consumeFrameSimulationDeltaSeconds(simulationWorld, 1.0 / 60.0);
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            simulationEngine.dispatchFrameSimulation(
                commandBuffer,
                simulationWorld,
                stepDeltaSeconds,
                glm::vec3{0.0f, 20.0f, 0.0f},
                glm::vec3{0.0f, -1.0f, 0.0f},
                false
            );
            SDL_SubmitGPUCommandBuffer(commandBuffer);
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    };

    advanceSurfaceFrames(1U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterOneTickLakeStates;
    if (!simulationEngine.downloadActiveSurfaceStates(afterOneTickLakeStates)) {
        simulationEngine.shutdown();
        return false;
    }

    advanceSurfaceFrames(9U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterTenTicksLakeStates;
    if (!simulationEngine.downloadActiveSurfaceStates(afterTenTicksLakeStates)) {
        simulationEngine.shutdown();
        return false;
    }

    auto measureDomainZeroTotals = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                       double& volumeCubicMetersOut,
                                       double& enthalpyKelvinCubicMetersOut,
                                       double& maximumSpeedMetersPerSecondOut) {
        volumeCubicMetersOut = 0.0;
        enthalpyKelvinCubicMetersOut = 0.0;
        maximumSpeedMetersPerSecondOut = 0.0;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            const auto& cell = states[cellOffset];
            volumeCubicMetersOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
            enthalpyKelvinCubicMetersOut +=
                (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
                domainZeroCellAreaSquareMeters;
            if (cell.fluidDepthMeters > 1.0e-6f) {
                const double speed = std::hypot(
                    static_cast<double>(cell.momentumEastMetersSquaredPerSecond),
                    static_cast<double>(cell.momentumNorthMetersSquaredPerSecond)
                ) / static_cast<double>(cell.fluidDepthMeters);
                maximumSpeedMetersPerSecondOut = std::max(maximumSpeedMetersPerSecondOut, speed);
            }
        }
    };

    double oneTickVolumeCubicMeters = 0.0;
    double oneTickEnthalpyKelvinCubicMeters = 0.0;
    double oneTickMaximumSpeed = 0.0;
    measureDomainZeroTotals(
        afterOneTickLakeStates, oneTickVolumeCubicMeters, oneTickEnthalpyKelvinCubicMeters, oneTickMaximumSpeed
    );

    double tenTickVolumeCubicMeters = 0.0;
    double tenTickEnthalpyKelvinCubicMeters = 0.0;
    double tenTickMaximumSpeed = 0.0;
    measureDomainZeroTotals(
        afterTenTicksLakeStates, tenTickVolumeCubicMeters, tenTickEnthalpyKelvinCubicMeters, tenTickMaximumSpeed
    );

    const auto& centerOneTick = afterOneTickLakeStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& centerTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 256U, 256U)];
    const auto& shoalTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 208U, 208U)];
    const auto& subMillimeterTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 238U, 206U)];
    const auto& islandTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(0U, 302U, 206U)];
    const auto& domainOneShallowTenTicks = afterTenTicksLakeStates[flatSurfaceIndex(1U, 108U, 108U)];

    const double oneTickVolumeDeltaCubicMeters = oneTickVolumeCubicMeters - initialLakeVolumeCubicMeters;
    const double tenTickVolumeDeltaCubicMeters = tenTickVolumeCubicMeters - initialLakeVolumeCubicMeters;
    const double tenTickRelativeEnthalpyDrift =
        std::abs(tenTickEnthalpyKelvinCubicMeters - initialLakeEnthalpyKelvinCubicMeters) /
        std::max(std::abs(initialLakeEnthalpyKelvinCubicMeters), 1.0);

    const bool lakeAtRestPassed =
        (std::abs(centerOneTick.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(centerOneTick.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(centerOneTick.depthRateMetersPerSecond) < 1.0e-6f) &&
        (centerOneTick.solidFraction == 0.0f) &&
        (std::abs(centerTenTicks.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(centerTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(shoalTenTicks.fluidDepthMeters - ultraShallowShoalDepthMeters) < 1.0e-6f) &&
        (std::abs(shoalTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(subMillimeterTenTicks.fluidDepthMeters - subMillimeterFilmDepthMeters) < 1.0e-6f) &&
        (std::abs(subMillimeterTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (islandTenTicks.fluidDepthMeters == 0.0f) &&
        (std::abs(domainOneShallowTenTicks.fluidDepthMeters - shallowPatchDepthMeters) < 1.0e-6f) &&
        (std::abs(domainOneShallowTenTicks.temperatureKelvin - static_cast<float>(restingTemperatureKelvin)) < 1.0e-2f) &&
        (std::abs(oneTickVolumeDeltaCubicMeters) < 1.0e-5) &&
        (std::abs(tenTickVolumeDeltaCubicMeters) < 1.0e-5) &&
        (tenTickRelativeEnthalpyDrift < 1.0e-6) &&
        (oneTickMaximumSpeed < 1.0e-5) &&
        (tenTickMaximumSpeed < 1.0e-5);

    if (!lakeAtRestPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 lake-at-rest over raised shallow bed): 1tick(h=%.6f T=%.2f dhdt=%.3e dV=%+.6f m^3 maxU=%.3e) | "
            "10tick(h=%.6f T=%.2f shoal=%.6f subMm=%.6f island=%.6f d1=%.6f dV=%+.6f m^3 relH=%.3e maxU=%.3e)\n",
            centerOneTick.fluidDepthMeters,
            centerOneTick.temperatureKelvin,
            centerOneTick.depthRateMetersPerSecond,
            oneTickVolumeDeltaCubicMeters,
            oneTickMaximumSpeed,
            centerTenTicks.fluidDepthMeters,
            centerTenTicks.temperatureKelvin,
            shoalTenTicks.fluidDepthMeters,
            subMillimeterTenTicks.fluidDepthMeters,
            islandTenTicks.fluidDepthMeters,
            domainOneShallowTenTicks.fluidDepthMeters,
            tenTickVolumeDeltaCubicMeters,
            tenTickRelativeEnthalpyDrift,
            tenTickMaximumSpeed
        );
        simulationEngine.shutdown();
        return false;
    }

    // Part 2: Shallow runoff onto dry bed + thin film (< 1 mm) + mushy two-phase flow + high-CFL limiter stress.
    // Three isolated basins inside D0 surrounded by high dry walls (b = 30 m, h = 0) completely decouple interior
    // runoff conservation from the outer D0/D1 coupling halo.
    std::vector<engine::gpu::GpuSurfaceCellState> runoffStates = initialStates;
    for (std::uint32_t domainIndex = 0U; domainIndex < engine::gpu::gpuSurfaceDomainCount; ++domainIndex) {
        const float domainReferenceDepthMeters = engine::gpu::gpuSurfaceDomainReferenceDepthMeters[domainIndex];
        const std::size_t domainOffset =
            static_cast<std::size_t>(domainIndex) * engine::gpu::gpuSurfaceCellsPerDomain;
        for (std::size_t cellOffset = 0U; cellOffset < engine::gpu::gpuSurfaceCellsPerDomain; ++cellOffset) {
            assignColumnState(
                runoffStates[domainOffset + cellOffset],
                domainReferenceDepthMeters,
                0.0f,
                restingSpecificEnthalpy,
                restingTemperatureKelvin,
                0.0f,
                0.0f
            );
        }
    }

    constexpr std::uint32_t liquidBasinMinimumEast = 192U;
    constexpr std::uint32_t liquidBasinMaximumEast = 255U;
    constexpr std::uint32_t liquidBasinMinimumNorth = 192U;
    constexpr std::uint32_t liquidBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = liquidBasinMinimumNorth; northIndex <= liquidBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = liquidBasinMinimumEast; eastIndex <= liquidBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < liquidBasinMinimumEast + 2U || eastIndex > liquidBasinMaximumEast - 2U ||
                 northIndex < liquidBasinMinimumNorth + 2U || northIndex > liquidBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else if (eastIndex < 204U) {
                // Thin 3 mm film on an elevated crest draining onto a steep step -> thins well below 1 mm.
                const float slopeOffset = static_cast<float>(204U - eastIndex) * 0.08f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.003f,
                    2.5f + slopeOffset,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else if (eastIndex < 224U) {
                // Shallow 0.20 m molten sheet on an inclined terrace draining down onto dry floor.
                const float terraceBedrockMeters = 1.8f - static_cast<float>(eastIndex - 204U) * 0.06f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.20f,
                    terraceBedrockMeters,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            } else {
                // Dry lower basin floor receiving runoff.
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    restingSpecificEnthalpy,
                    restingTemperatureKelvin,
                    0.0f,
                    0.0f
                );
            }
        }
    }

    // Second sealed basin: mushy two-phase sheet (30% solid) + supercritical jet (25 m/s -> CFL > 0.5)
    // deliberately exercising the symmetric positivity-preserving flux limiter without negative depth or mass loss.
    constexpr std::uint32_t stressBasinMinimumEast = 272U;
    constexpr std::uint32_t stressBasinMaximumEast = 335U;
    constexpr std::uint32_t stressBasinMinimumNorth = 192U;
    constexpr std::uint32_t stressBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = stressBasinMinimumNorth; northIndex <= stressBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = stressBasinMinimumEast; eastIndex <= stressBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < stressBasinMinimumEast + 2U || eastIndex > stressBasinMaximumEast - 2U ||
                 northIndex < stressBasinMinimumNorth + 2U || northIndex > stressBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    0.0f
                );
            } else if (eastIndex < 292U) {
                const float jetVelocityMetersPerSecond = (eastIndex >= 288U) ? 25.0f : 0.0f;
                const float sheetDepthMeters = (eastIndex >= 288U) ? 0.015f : 0.18f;
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    sheetDepthMeters,
                    1.2f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    jetVelocityMetersPerSecond
                );
            } else {
                assignColumnState(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    mushySpecificEnthalpy,
                    mushyTemperatureKelvin,
                    static_cast<float>(expectedMushyPhase.solidFraction),
                    0.0f
                );
            }
        }
    }

    // Third sealed basin: low-viscosity Water 1.2 mm film draining strictly below 1 mm onto a dry lower floor,
    // verifying that crossing the 1 mm division-only velocity floor neither clamps depth nor corrupts enthalpy/phase.
    constexpr std::uint32_t waterBasinMinimumEast = 352U;
    constexpr std::uint32_t waterBasinMaximumEast = 415U;
    constexpr std::uint32_t waterBasinMinimumNorth = 192U;
    constexpr std::uint32_t waterBasinMaximumNorth = 255U;
    for (std::uint32_t northIndex = waterBasinMinimumNorth; northIndex <= waterBasinMaximumNorth; ++northIndex) {
        for (std::uint32_t eastIndex = waterBasinMinimumEast; eastIndex <= waterBasinMaximumEast; ++eastIndex) {
            const bool isWall =
                (eastIndex < waterBasinMinimumEast + 2U || eastIndex > waterBasinMaximumEast - 2U ||
                 northIndex < waterBasinMinimumNorth + 2U || northIndex > waterBasinMaximumNorth - 2U);
            if (isWall) {
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    30.0f,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.0f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            } else if (eastIndex < 368U) {
                const float slopeHeightMeters = 1.6f - static_cast<float>(eastIndex - (waterBasinMinimumEast + 2U)) * 0.08f;
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0012f,
                    slopeHeightMeters,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.5f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            } else {
                assignColumnStateWithMaterial(
                    runoffStates[flatSurfaceIndex(0U, eastIndex, northIndex)],
                    0.0f,
                    0.0f,
                    waterSpecificEnthalpy,
                    waterTemperatureKelvin,
                    0.0f,
                    0.0f,
                    waterMaterialIndex,
                    waterThermodynamicMaterialIndex
                );
            }
        }
    }

    auto measureBasinMetrics = [&](const std::vector<engine::gpu::GpuSurfaceCellState>& states,
                                   std::uint32_t minimumEast,
                                   std::uint32_t maximumEast,
                                   std::uint32_t minimumNorth,
                                   std::uint32_t maximumNorth,
                                   double expectedTemperatureKelvin,
                                   double expectedSolidFraction,
                                   double& volumeOut,
                                   double& enthalpyOut,
                                   float& minimumDepthOut,
                                   double& maximumTemperatureErrorOut,
                                   double& maximumSolidFractionErrorOut,
                                   bool& allFiniteOut) {
        volumeOut = 0.0;
        enthalpyOut = 0.0;
        minimumDepthOut = 1.0e30f;
        maximumTemperatureErrorOut = 0.0;
        maximumSolidFractionErrorOut = 0.0;
        allFiniteOut = true;
        for (std::uint32_t northIndex = minimumNorth + 2U; northIndex <= maximumNorth - 2U; ++northIndex) {
            for (std::uint32_t eastIndex = minimumEast + 2U; eastIndex <= maximumEast - 2U; ++eastIndex) {
                const auto& cell = states[flatSurfaceIndex(0U, eastIndex, northIndex)];
                if (!std::isfinite(cell.fluidDepthMeters) ||
                    !std::isfinite(cell.depthTemperatureProduct) ||
                    !std::isfinite(cell.depthTemperatureProductLow) ||
                    !std::isfinite(cell.temperatureKelvin) ||
                    !std::isfinite(cell.momentumEastMetersSquaredPerSecond) ||
                    !std::isfinite(cell.momentumNorthMetersSquaredPerSecond)) {
                    allFiniteOut = false;
                }
                minimumDepthOut = std::min(minimumDepthOut, cell.fluidDepthMeters);
                volumeOut += static_cast<double>(cell.fluidDepthMeters) * domainZeroCellAreaSquareMeters;
                enthalpyOut +=
                    (static_cast<double>(cell.depthTemperatureProduct) + static_cast<double>(cell.depthTemperatureProductLow)) *
                    domainZeroCellAreaSquareMeters;
                if (cell.fluidDepthMeters > 1.0e-6f) {
                    maximumTemperatureErrorOut = std::max(
                        maximumTemperatureErrorOut,
                        std::abs(static_cast<double>(cell.temperatureKelvin) - expectedTemperatureKelvin)
                    );
                    maximumSolidFractionErrorOut = std::max(
                        maximumSolidFractionErrorOut,
                        std::abs(static_cast<double>(cell.solidFraction) - expectedSolidFraction)
                    );
                }
            }
        }
    };

    double initialLiquidVolume = 0.0;
    double initialLiquidEnthalpy = 0.0;
    float initialLiquidMinimumDepth = 0.0f;
    double unusedTemperatureError = 0.0;
    double unusedSolidError = 0.0;
    bool initialLiquidFinite = true;
    measureBasinMetrics(
        runoffStates,
        liquidBasinMinimumEast, liquidBasinMaximumEast, liquidBasinMinimumNorth, liquidBasinMaximumNorth,
        restingTemperatureKelvin, 0.0,
        initialLiquidVolume, initialLiquidEnthalpy, initialLiquidMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialLiquidFinite
    );

    double initialStressVolume = 0.0;
    double initialStressEnthalpy = 0.0;
    float initialStressMinimumDepth = 0.0f;
    bool initialStressFinite = true;
    measureBasinMetrics(
        runoffStates,
        stressBasinMinimumEast, stressBasinMaximumEast, stressBasinMinimumNorth, stressBasinMaximumNorth,
        mushyTemperatureKelvin, expectedMushyPhase.solidFraction,
        initialStressVolume, initialStressEnthalpy, initialStressMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialStressFinite
    );

    double initialWaterVolume = 0.0;
    double initialWaterEnthalpy = 0.0;
    float initialWaterMinimumDepth = 0.0f;
    bool initialWaterFinite = true;
    measureBasinMetrics(
        runoffStates,
        waterBasinMinimumEast, waterBasinMaximumEast, waterBasinMinimumNorth, waterBasinMaximumNorth,
        waterTemperatureKelvin, 0.0,
        initialWaterVolume, initialWaterEnthalpy, initialWaterMinimumDepth,
        unusedTemperatureError, unusedSolidError, initialWaterFinite
    );

    // The runoff checks isolate advection of the original temperature and phase through a dry front.
    simulationWorld.planetConfiguration.turbulentBasalDragCoefficient = 0.0;
    if (!uploadAdvectionTestMaterialTable(
            graphicsDevice, simulationWorld.planetConfiguration, simulationEngine, {primaryMaterial, waterMaterial}
        ) ||
        !simulationEngine.uploadSurfaceStatesBlocking(runoffStates)) {
        simulationEngine.shutdown();
        return false;
    }

    advanceSurfaceFrames(30U);
    std::vector<engine::gpu::GpuSurfaceCellState> afterRunoffStates;
    const bool downloadedRunoff = simulationEngine.downloadActiveSurfaceStates(afterRunoffStates);
    simulationEngine.shutdown();
    if (!downloadedRunoff) {
        return false;
    }

    double finalLiquidVolume = 0.0;
    double finalLiquidEnthalpy = 0.0;
    float finalLiquidMinimumDepth = 0.0f;
    double finalLiquidTemperatureError = 0.0;
    double finalLiquidSolidFractionError = 0.0;
    bool finalLiquidFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        liquidBasinMinimumEast, liquidBasinMaximumEast, liquidBasinMinimumNorth, liquidBasinMaximumNorth,
        restingTemperatureKelvin, 0.0,
        finalLiquidVolume, finalLiquidEnthalpy, finalLiquidMinimumDepth,
        finalLiquidTemperatureError, finalLiquidSolidFractionError, finalLiquidFinite
    );

    double finalStressVolume = 0.0;
    double finalStressEnthalpy = 0.0;
    float finalStressMinimumDepth = 0.0f;
    double finalStressTemperatureError = 0.0;
    double finalStressSolidFractionError = 0.0;
    bool finalStressFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        stressBasinMinimumEast, stressBasinMaximumEast, stressBasinMinimumNorth, stressBasinMaximumNorth,
        mushyTemperatureKelvin, expectedMushyPhase.solidFraction,
        finalStressVolume, finalStressEnthalpy, finalStressMinimumDepth,
        finalStressTemperatureError, finalStressSolidFractionError, finalStressFinite
    );

    double finalWaterVolume = 0.0;
    double finalWaterEnthalpy = 0.0;
    float finalWaterMinimumDepth = 0.0f;
    double finalWaterTemperatureError = 0.0;
    double finalWaterSolidFractionError = 0.0;
    bool finalWaterFinite = true;
    measureBasinMetrics(
        afterRunoffStates,
        waterBasinMinimumEast, waterBasinMaximumEast, waterBasinMinimumNorth, waterBasinMaximumNorth,
        waterTemperatureKelvin, 0.0,
        finalWaterVolume, finalWaterEnthalpy, finalWaterMinimumDepth,
        finalWaterTemperatureError, finalWaterSolidFractionError, finalWaterFinite
    );

    const float drainedCrestFilmDepth = afterRunoffStates[flatSurfaceIndex(0U, 203U, 224U)].fluidDepthMeters;
    const float wettedFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 226U, 224U)].fluidDepthMeters;
    const float wettedMushyFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 294U, 224U)].fluidDepthMeters;
    const float drainedWaterCrestDepth = afterRunoffStates[flatSurfaceIndex(0U, 354U, 224U)].fluidDepthMeters;
    const float wettedWaterFloorDepth = afterRunoffStates[flatSurfaceIndex(0U, 368U, 224U)].fluidDepthMeters;

    const double liquidRelativeVolumeDrift =
        std::abs(finalLiquidVolume - initialLiquidVolume) / std::max(initialLiquidVolume, 1.0e-9);
    const double liquidRelativeEnthalpyDrift =
        std::abs(finalLiquidEnthalpy - initialLiquidEnthalpy) / std::max(std::abs(initialLiquidEnthalpy), 1.0e-9);
    const double stressRelativeVolumeDrift =
        std::abs(finalStressVolume - initialStressVolume) / std::max(initialStressVolume, 1.0e-9);
    const double stressRelativeEnthalpyDrift =
        std::abs(finalStressEnthalpy - initialStressEnthalpy) / std::max(std::abs(initialStressEnthalpy), 1.0e-9);
    const double waterRelativeVolumeDrift =
        std::abs(finalWaterVolume - initialWaterVolume) / std::max(initialWaterVolume, 1.0e-9);
    const double waterRelativeEnthalpyDrift =
        std::abs(finalWaterEnthalpy - initialWaterEnthalpy) / std::max(std::abs(initialWaterEnthalpy), 1.0e-9);

    const bool runoffPassed =
        finalLiquidFinite &&
        finalStressFinite &&
        finalWaterFinite &&
        (finalLiquidMinimumDepth >= 0.0f) &&
        (finalStressMinimumDepth >= 0.0f) &&
        (finalWaterMinimumDepth >= 0.0f) &&
        (drainedCrestFilmDepth < 0.003f) &&
        (wettedFloorDepth > 0.01f) &&
        (wettedMushyFloorDepth > 0.001f) &&
        (drainedWaterCrestDepth < 0.001f) &&
        (wettedWaterFloorDepth > 1.0e-4f) &&
        (liquidRelativeVolumeDrift < 1.0e-5) &&
        (liquidRelativeEnthalpyDrift < 1.0e-5) &&
        (finalLiquidTemperatureError < 0.1) &&
        (finalLiquidSolidFractionError < 1.0e-5) &&
        (stressRelativeVolumeDrift < 1.0e-5) &&
        (stressRelativeEnthalpyDrift < 1.0e-5) &&
        (finalStressTemperatureError < 0.1) &&
        (finalStressSolidFractionError < 1.0e-4) &&
        (waterRelativeVolumeDrift < 1.0e-5) &&
        (waterRelativeEnthalpyDrift < 1.0e-5) &&
        (finalWaterTemperatureError < 0.1) &&
        (finalWaterSolidFractionError < 1.0e-5);

    if (!runoffPassed) {
        std::fprintf(
            stderr,
            "[test-gpu] FAILED (#131 shallow runoff/limiter): liquid(finite=%d minH=%.3e crest=%.5f wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e) | mushyJet(finite=%d minH=%.3e wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e) | waterSubMm(finite=%d minH=%.3e crest=%.5f wetFloor=%.5f "
            "relV=%.3e relH=%.3e maxdT=%.4f maxdPhi=%.3e)\n",
            finalLiquidFinite ? 1 : 0,
            finalLiquidMinimumDepth,
            drainedCrestFilmDepth,
            wettedFloorDepth,
            liquidRelativeVolumeDrift,
            liquidRelativeEnthalpyDrift,
            finalLiquidTemperatureError,
            finalLiquidSolidFractionError,
            finalStressFinite ? 1 : 0,
            finalStressMinimumDepth,
            wettedMushyFloorDepth,
            stressRelativeVolumeDrift,
            stressRelativeEnthalpyDrift,
            finalStressTemperatureError,
            finalStressSolidFractionError,
            finalWaterFinite ? 1 : 0,
            finalWaterMinimumDepth,
            drainedWaterCrestDepth,
            wettedWaterFloorDepth,
            waterRelativeVolumeDrift,
            waterRelativeEnthalpyDrift,
            finalWaterTemperatureError,
            finalWaterSolidFractionError
        );
        return false;
    }

    std::printf(
        "[test-gpu] #131 shallow lake-at-rest & runoff: rest(h=%.4f m d1=%.4f m subMm=%.4f m T=%.2f K dV=%+.3e m^3 relH=%.2e) | "
        "runoff(crest=%.5f m wet=%.4f m relV=%.2e relH=%.2e maxdT=%.4f K) | "
        "mushyJet(wet=%.4f m relV=%.2e relH=%.2e maxdT=%.4f K maxdPhi=%.2e) | "
        "waterSubMm(crest=%.5f m wet=%.5f m relV=%.2e relH=%.2e maxdT=%.4f K)\n",
        centerTenTicks.fluidDepthMeters,
        domainOneShallowTenTicks.fluidDepthMeters,
        subMillimeterTenTicks.fluidDepthMeters,
        centerTenTicks.temperatureKelvin,
        tenTickVolumeDeltaCubicMeters,
        tenTickRelativeEnthalpyDrift,
        drainedCrestFilmDepth,
        wettedFloorDepth,
        liquidRelativeVolumeDrift,
        liquidRelativeEnthalpyDrift,
        finalLiquidTemperatureError,
        wettedMushyFloorDepth,
        stressRelativeVolumeDrift,
        stressRelativeEnthalpyDrift,
        finalStressTemperatureError,
        finalStressSolidFractionError,
        drainedWaterCrestDepth,
        wettedWaterFloorDepth,
        waterRelativeVolumeDrift,
        waterRelativeEnthalpyDrift,
        finalWaterTemperatureError
    );
    return true;
}

} // namespace derivean::application::test::surface::transport
