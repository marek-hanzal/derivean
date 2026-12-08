#include "AblationExperimentRunner.hpp"
#include "ablation/GeologicalDurationUnits.hpp"

#include "planet/fn/ComputeElevationHistogram.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/diagnostics/fn/ComputePlanetDiagnostics.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/lifecycle/fn/SimulationWorldLifecycle.hpp"
#include "world/transition/fn/RequestSurfaceTransition.hpp"
#include "world/time/fn/OrbitalTimeWarp.hpp"
#include "world/type/SimulationWorldState.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <span>

namespace derivean::application::tool {

namespace {

constexpr double kMinimumOrbitalWarpRemainderSeconds = 1.0e-9;
constexpr std::uint32_t kHeadlessWarpBatchSteps = 256U;

} // namespace

bool runSingleGeologicalExperimentArm(
    const render::device::GraphicsDevice& graphicsDevice,
    std::string_view experimentLabel,
    std::uint64_t randomSeed,
    double targetCellSpacingKilometers,
    std::uint32_t lloydRelaxationIterations,
    double durationYears,
    const std::vector<PhysicsToggleOverride>& toggleOverrides,
    AblationExperimentSummary& outputSummary
) {
    if (!std::isfinite(durationYears) || durationYears < 0.0) {
        return false;
    }
    const double requestedDurationSeconds = durationYears * secondsPerJulianYear;
    if (!std::isfinite(requestedDurationSeconds)) {
        return false;
    }

    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(randomSeed);
    worldState.planetConfiguration.targetCellSpacingKilometers = targetCellSpacingKilometers;
    worldState.planetConfiguration.lloydRelaxationIterations = lloydRelaxationIterations;
    for (const PhysicsToggleOverride& toggleOverride : toggleOverrides) {
        if (!applyNamedPhysicsToggle(worldState.planetConfiguration, toggleOverride.toggleName, toggleOverride.enabled)) {
            return false;
        }
    }
    worldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        worldState.planetConfiguration.targetCellSpacingKilometers,
        worldState.planetConfiguration.planetRadiusMeters,
        worldState.planetConfiguration.lloydRelaxationIterations
    );
    worldState.initialPlanetState = simulation::planet::initializePlanetState(
        worldState.planetGrid,
        worldState.planetConfiguration
    );
    worldState.currentPlanetState = worldState.initialPlanetState;
    worldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.initialPlanetState
    );
    worldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(worldState, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        return false;
    }

    const auto evolutionStart = std::chrono::steady_clock::now();
    std::uint64_t executedMacroSteps = 0ULL;
    if (requestedDurationSeconds > 0.0) {
        engine::world::queueOrbitalTimeWarpDuration(worldState, requestedDurationSeconds);
        while (worldState.pendingOrbitalWarpSeconds > kMinimumOrbitalWarpRemainderSeconds) {
            if (!engine::world::hasActiveOrbitalTimeWarpWork(worldState)) {
                if (!worldState.isPendingOrbitalWarpGeological) {
                    break;
                }
                // Interactive orbital warp retains sub-quantum geological credits in
                // pendingOrbitalWarpSeconds until a full epoch quantum accumulates.
                // Batch headless experiments drain the remaining span to completion along the
                // canonical stepping ladder (100 y -> 1 mo -> 1 d -> 6 h -> exact remainder)
                // without altering interactive warp accumulation behavior (#144).
                worldState.isPendingOrbitalWarpGeological = false;
                if (!engine::world::hasActiveOrbitalTimeWarpWork(worldState)) {
                    break;
                }
            }
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                gpuSimulationEngine.shutdown();
                return false;
            }
            const std::uint32_t executedInBatch = gpuSimulationEngine.dispatchOrbitalTimeWarpBudget(
                commandBuffer,
                worldState,
                0.0,
                kHeadlessWarpBatchSteps
            );
            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            const bool submitted = submittedFence != nullptr;
            gpuSimulationEngine.trackSubmittedFence(submittedFence, false, &worldState);
            if (!submitted) {
                gpuSimulationEngine.shutdown();
                return false;
            }
            if (gpuSimulationEngine.hasUnresolvedFrameSubmission()) {
                std::fprintf(stderr, "[diagnostics] Submitted orbital warp batch left an unresolved simulation frame.\n");
                gpuSimulationEngine.shutdown();
                return false;
            }
            executedMacroSteps += executedInBatch;
            if (executedInBatch == 0U) {
                break;
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    }
    const auto evolutionEnd = std::chrono::steady_clock::now();
    const double evolutionMilliseconds =
        std::chrono::duration<double, std::milli>(evolutionEnd - evolutionStart).count();

    const bool readbackSucceeded = gpuSimulationEngine.syncCurrentPlanetStateBlocking(worldState);
    gpuSimulationEngine.shutdown();
    if (!readbackSucceeded) {
        return false;
    }

    const std::size_t cellCount = worldState.planetGrid.totalCellCount;
    const auto cellAreasSpan = std::span<const double>(worldState.planetGrid.cellAreasSquareMeters.data(), cellCount);
    const auto& currentState = worldState.currentPlanetState;
    const double initialMantleTemperatureKelvin =
        worldState.planetConfiguration.interiorConfiguration.initialMantlePotentialTemperatureKelvin;
    const double referenceFluidDepthMeters = worldState.planetConfiguration.referenceFluidDepthMeters;

    std::vector<double> upperMantleTemperaturesKelvin(cellCount, initialMantleTemperatureKelvin);
    std::vector<double> crustAgesYears(cellCount, 0.0);
    std::vector<double> surfaceElevationsMeters(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        upperMantleTemperaturesKelvin[cellIndex] =
            initialMantleTemperatureKelvin + currentState.mantleTemperatureDeltaKelvin[cellIndex];
        crustAgesYears[cellIndex] = currentState.crustAgeSeconds[cellIndex] / secondsPerJulianYear;
        surfaceElevationsMeters[cellIndex] =
            (currentState.bedrockElevationMeters[cellIndex] + currentState.fluidDepthMeters[cellIndex]) -
            referenceFluidDepthMeters;
    }

    const double elapsedSimulationSeconds = worldState.latestPlanetDiagnostics.elapsedTimeSeconds;
    const double durationDeficitSeconds = std::max(0.0, requestedDurationSeconds - elapsedSimulationSeconds);
    const double completionSnapToleranceSeconds = std::max(1.0e-6, requestedDurationSeconds * 1.0e-12);
    const double unexecutedRemainderSeconds =
        (worldState.pendingOrbitalWarpSeconds > 0.0)
            ? worldState.pendingOrbitalWarpSeconds
            : ((durationDeficitSeconds > completionSnapToleranceSeconds) ? durationDeficitSeconds : 0.0);

    outputSummary = AblationExperimentSummary{};
    outputSummary.experimentLabel = std::string(experimentLabel);
    outputSummary.randomSeed = randomSeed;
    outputSummary.requestedDurationYears = durationYears;
    outputSummary.elapsedSimulationSeconds = elapsedSimulationSeconds;
    outputSummary.elapsedDurationYears = elapsedSimulationSeconds / secondsPerJulianYear;
    outputSummary.unexecutedRemainderSeconds = unexecutedRemainderSeconds;
    outputSummary.unexecutedRemainderYears = unexecutedRemainderSeconds / secondsPerJulianYear;
    outputSummary.executedMacroSteps = executedMacroSteps;
    outputSummary.gpuEvolutionMilliseconds = evolutionMilliseconds;
    outputSummary.solarInsolationEnabled = worldState.planetConfiguration.astronomyConfiguration.enableSolarInsolation;
    outputSummary.radiativeCoolingToSpaceEnabled = worldState.planetConfiguration.enableRadiativeCoolingToSpace;
    outputSummary.chemicalCrustThicknessMeters = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.chemicalCrustThicknessMeters, cellAreasSpan
    );
    outputSummary.lithosphereThicknessMeters = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.lithosphereThicknessMeters, cellAreasSpan
    );
    outputSummary.surfaceTemperatureKelvin = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.temperatureKelvin, cellAreasSpan
    );
    outputSummary.upperMantleTemperatureKelvin = simulation::planet::computeAreaWeightedFieldSummary(
        upperMantleTemperaturesKelvin, cellAreasSpan
    );
    outputSummary.crustBulkDensityKilogramsPerCubicMeter = simulation::planet::computeAreaWeightedFieldSummary(
        currentState.crustBulkDensityKilogramsPerCubicMeter, cellAreasSpan
    );
    outputSummary.crustAgeYears = simulation::planet::computeAreaWeightedFieldSummary(
        crustAgesYears, cellAreasSpan
    );
    outputSummary.surfaceElevationMeters = simulation::planet::computeAreaWeightedFieldSummary(
        surfaceElevationsMeters, cellAreasSpan
    );
    outputSummary.elevationHistogram = worldState.latestPlanetDiagnostics.elevationHistogram;
    outputSummary.planetDiagnostics = worldState.latestPlanetDiagnostics;
    return true;
}

} // namespace derivean::application::tool
