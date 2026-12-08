// Cohesive GPU ablation contracts for submitted batches, elapsed duration, and interactive warp credit (276 lines).
#include "AblationExperimentDurationContractTests.hpp"

#include "AblationExperimentRunner.hpp"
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
#include <cstdint>
#include <cstdio>
#include <string_view>
#include <vector>

namespace derivean::application::test {

namespace {

constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;
constexpr double kTestSpacingKilometers = 440.0;
constexpr std::uint32_t kTestLloydRelaxationIterations = 12U;
constexpr std::uint64_t kTestRandomSeed = 42ULL;

bool runAndVerifyExactAblationDuration(
    const render::device::GraphicsDevice& graphicsDevice,
    std::string_view label,
    double requestedDurationYears,
    std::uint64_t expectedMacroStepCount,
    const std::vector<tool::PhysicsToggleOverride>& toggleOverrides,
    tool::AblationExperimentSummary& outputSummary
) {
    if (!tool::runSingleGeologicalExperimentArm(
            graphicsDevice, label, kTestRandomSeed, kTestSpacingKilometers,
            kTestLloydRelaxationIterations, requestedDurationYears, toggleOverrides, outputSummary
        )) {
        std::fprintf(stderr, "[test-144] FAILED: runSingleGeologicalExperimentArm failed for %.3f y\n", requestedDurationYears);
        return false;
    }

    const double expectedElapsedSeconds = requestedDurationYears * kSecondsPerJulianYear;
    const double elapsedToleranceSeconds = std::max(1.0e-3, expectedElapsedSeconds * 1.0e-9);
    const bool exactDurationCompleted =
        tool::verifyAblationSummaryDurationCompleted(outputSummary) &&
        tool::verifyAblationSummaryConservationHealthy(outputSummary) &&
        std::abs(outputSummary.elapsedSimulationSeconds - expectedElapsedSeconds) <= elapsedToleranceSeconds &&
        std::abs(outputSummary.elapsedDurationYears - requestedDurationYears) <= 1.0e-9 &&
        outputSummary.unexecutedRemainderSeconds == 0.0 &&
        outputSummary.unexecutedRemainderYears == 0.0 &&
        outputSummary.executedMacroSteps == expectedMacroStepCount &&
        outputSummary.planetDiagnostics.completedStepCount == expectedMacroStepCount;

    if (!exactDurationCompleted) {
        std::fprintf(
            stderr,
            "[test-144] FAILED (%.*s): elapsed=%.6f y (expected %.6f y), remainder=%.6f y, steps=%llu (readback %llu, expected %llu), massDrift=%.2e, energyDrift=%.2e, crustMantleDrift=%.2e\n",
            static_cast<int>(label.size()), label.data(), outputSummary.elapsedDurationYears,
            requestedDurationYears, outputSummary.unexecutedRemainderYears,
            static_cast<unsigned long long>(outputSummary.executedMacroSteps),
            static_cast<unsigned long long>(outputSummary.planetDiagnostics.completedStepCount),
            static_cast<unsigned long long>(expectedMacroStepCount),
            outputSummary.planetDiagnostics.relativeMassDrift,
            outputSummary.planetDiagnostics.relativeEnergyBudgetDrift,
            outputSummary.planetDiagnostics.relativeCrustMantleMassDrift
        );
        return false;
    }
    return true;
}

bool verifyInteractiveFractionalGeologicalAccumulationPreserved(
    const render::device::GraphicsDevice& graphicsDevice
) {
    engine::world::SimulationWorldState interactiveWorldState =
        engine::world::createInitialSimulationWorld(kTestRandomSeed);
    interactiveWorldState.planetConfiguration.targetCellSpacingKilometers = kTestSpacingKilometers;
    interactiveWorldState.planetConfiguration.lloydRelaxationIterations = kTestLloydRelaxationIterations;
    interactiveWorldState.planetGrid = simulation::sphere::buildVoronoiSphereGrid(
        interactiveWorldState.planetConfiguration.targetCellSpacingKilometers,
        interactiveWorldState.planetConfiguration.planetRadiusMeters,
        interactiveWorldState.planetConfiguration.lloydRelaxationIterations
    );
    interactiveWorldState.initialPlanetState = simulation::planet::initializePlanetState(
        interactiveWorldState.planetGrid,
        interactiveWorldState.planetConfiguration
    );
    interactiveWorldState.currentPlanetState = interactiveWorldState.initialPlanetState;
    interactiveWorldState.latestPlanetDiagnostics = simulation::planet::computePlanetDiagnostics(
        interactiveWorldState.planetGrid,
        interactiveWorldState.planetConfiguration,
        interactiveWorldState.initialPlanetState
    );
    interactiveWorldState.isSimulationPaused = true;
    engine::world::switchActiveViewMode(interactiveWorldState, engine::camera::ViewMode::OrbitalGlobe);

    render::simulation::GpuSimulationEngine interactiveSimulationEngine;
    if (!interactiveSimulationEngine.initialize(graphicsDevice, interactiveWorldState)) {
        std::fprintf(stderr, "[test-144] FAILED: interactive GpuSimulationEngine initialize failed\n");
        return false;
    }

    auto drainInteractiveWarp = [&]() -> bool {
        while (interactiveWorldState.pendingOrbitalWarpSeconds > 1.0e-9) {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return false;
            }
            const std::uint32_t dispatchedStepCount = interactiveSimulationEngine.dispatchOrbitalTimeWarpBudget(
                commandBuffer, interactiveWorldState, 0.0, 256U
            );
            SDL_GPUFence* submittedFence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
            const bool submitted = submittedFence != nullptr;
            interactiveSimulationEngine.trackSubmittedFence(submittedFence, false, &interactiveWorldState);
            if (!submitted || interactiveSimulationEngine.hasUnresolvedFrameSubmission()) {
                return false;
            }
            if (dispatchedStepCount == 0U) {
                break;
            }
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        return true;
    };

    // Queueing 199 y in interactive mode must advance [0, 100 y) in 1,200 monthly steps and hold the
    // sub-quantum 99 y remainder with isPendingOrbitalWarpGeological=true until a full 100 y quantum accumulates.
    engine::world::queueOrbitalTimeWarpDuration(interactiveWorldState, 199.0 * kSecondsPerJulianYear);
    if (!drainInteractiveWarp()) {
        interactiveSimulationEngine.shutdown();
        return false;
    }
    const double expectedHeldElapsedSeconds = 100.0 * kSecondsPerJulianYear;
    const double expectedHeldRemainderSeconds = 99.0 * kSecondsPerJulianYear;
    const bool heldSubQuantumCorrectly =
        std::abs(interactiveWorldState.elapsedSimulationSeconds - expectedHeldElapsedSeconds) < 1.0e-3 &&
        std::abs(interactiveWorldState.pendingOrbitalWarpSeconds - expectedHeldRemainderSeconds) < 1.0e-3 &&
        interactiveWorldState.isPendingOrbitalWarpGeological;

    // Adding +1 y completes the 100 y century quantum (99 y + 1 y -> 200 y) cleanly without residual credit.
    engine::world::queueOrbitalTimeWarpDuration(interactiveWorldState, 1.0 * kSecondsPerJulianYear);
    if (!drainInteractiveWarp()) {
        interactiveSimulationEngine.shutdown();
        return false;
    }
    interactiveSimulationEngine.shutdown();

    const double expectedCompletedElapsedSeconds = 200.0 * kSecondsPerJulianYear;
    const bool accumulatedCenturyCorrectly =
        std::abs(interactiveWorldState.elapsedSimulationSeconds - expectedCompletedElapsedSeconds) < 1.0e-3 &&
        interactiveWorldState.pendingOrbitalWarpSeconds == 0.0 &&
        !interactiveWorldState.isPendingOrbitalWarpGeological;

    if (!heldSubQuantumCorrectly || !accumulatedCenturyCorrectly) {
        std::fprintf(
            stderr,
            "[test-144] FAILED (interactive fractional warp): held=%d completed=%d elapsed=%.3f y pending=%.3f y geological=%d\n",
            heldSubQuantumCorrectly ? 1 : 0, accumulatedCenturyCorrectly ? 1 : 0,
            interactiveWorldState.elapsedSimulationSeconds / kSecondsPerJulianYear,
            interactiveWorldState.pendingOrbitalWarpSeconds / kSecondsPerJulianYear,
            interactiveWorldState.isPendingOrbitalWarpGeological ? 1 : 0
        );
        return false;
    }
    return true;
}

} // namespace

bool verifyAblationFrameSubmission282(const render::device::GraphicsDevice& graphicsDevice) {
    // Four years require 48 monthly steps. Even without diffusion, a batch can record at most 40.
    constexpr double durationYears = 4.0;
    constexpr std::uint64_t expectedMonthlySteps = 48U;
    tool::AblationExperimentSummary summary{};
    if (!runAndVerifyExactAblationDuration(
            graphicsDevice, "AblationFrameSubmission282", durationYears, expectedMonthlySteps, {}, summary
        )) {
        return false;
    }
    std::printf(
        "[test-282] Ablation closed every warp batch: %llu GPU steps in %.1f years with zero remainder.\n",
        static_cast<unsigned long long>(summary.planetDiagnostics.completedStepCount), summary.elapsedDurationYears
    );
    return true;
}

bool verifyAblationExperimentDurationAndReporting144(
    const render::device::GraphicsDevice& graphicsDevice
) {
    const auto suiteStartTime = std::chrono::steady_clock::now();
    if (!verifyAblationFrameSubmission282(graphicsDevice)) {
        return false;
    }
    const std::vector<tool::PhysicsToggleOverride> solarDisabledOverrides = {
        tool::PhysicsToggleOverride{"enableSolarInsolation", false},
    };

    tool::AblationExperimentSummary summary100Years{};
    tool::AblationExperimentSummary summary199Years{};
    tool::AblationExperimentSummary summary200Years{};
    tool::AblationExperimentSummary summary10001Years{};
    tool::AblationExperimentSummary summaryZeroYears{};
    tool::AblationExperimentSummary summaryFractionalYears{};
    tool::AblationExperimentSummary summaryMultiRungYears{};

    if (!runAndVerifyExactAblationDuration(graphicsDevice, "SolarOff100Years", 100.0, 1200ULL, solarDisabledOverrides, summary100Years) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "SolarOff199Years", 199.0, 2388ULL, solarDisabledOverrides, summary199Years) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "SolarOff200Years", 200.0, 1201ULL, solarDisabledOverrides, summary200Years) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "SolarOff10001Years", 10001.0, 1311ULL, solarDisabledOverrides, summary10001Years) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "ZeroYears", 0.0, 0ULL, solarDisabledOverrides, summaryZeroYears) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "Fractional100Point1Years", 100.1, 1208ULL, solarDisabledOverrides, summaryFractionalYears) ||
        !runAndVerifyExactAblationDuration(graphicsDevice, "MultiRung10501Years", 10501.0, 1316ULL, solarDisabledOverrides, summaryMultiRungYears)) {
        return false;
    }

    // 199 y must physically evolve past 100 y (crust ages ~99 y more, lithosphere thickens, surface cools with solar off).
    const bool evolvedBeyond100Years =
        summary199Years.crustAgeYears.meanValue > summary100Years.crustAgeYears.meanValue + 20.0 &&
        summary199Years.lithosphereThicknessMeters.meanValue > summary100Years.lithosphereThicknessMeters.meanValue &&
        summary199Years.surfaceTemperatureKelvin.meanValue < summary100Years.surfaceTemperatureKelvin.meanValue;
    if (!evolvedBeyond100Years) {
        std::fprintf(
            stderr,
            "[test-144] FAILED: 199 y state did not evolve past 100 y (crustAge %.2f -> %.2f y, lith %.2f -> %.2f m, surfT %.2f -> %.2f K)\n",
            summary100Years.crustAgeYears.meanValue,
            summary199Years.crustAgeYears.meanValue,
            summary100Years.lithosphereThicknessMeters.meanValue,
            summary199Years.lithosphereThicknessMeters.meanValue,
            summary100Years.surfaceTemperatureKelvin.meanValue,
            summary199Years.surfaceTemperatureKelvin.meanValue
        );
        return false;
    }

    // Duration gate must reject truncated runs and desynchronized readback timestamps.
    tool::AblationExperimentSummary incompleteSummary = summary100Years;
    incompleteSummary.requestedDurationYears = 199.0;
    incompleteSummary.unexecutedRemainderSeconds = 99.0 * kSecondsPerJulianYear;
    incompleteSummary.unexecutedRemainderYears = 99.0;
    tool::AblationExperimentSummary desynchronizedReadbackSummary = summary199Years;
    desynchronizedReadbackSummary.planetDiagnostics.elapsedTimeSeconds = 100.0 * kSecondsPerJulianYear;
    if (tool::verifyAblationSummaryDurationCompleted(incompleteSummary) ||
        tool::verifyAblationSummaryDurationCompleted(desynchronizedReadbackSummary)) {
        std::fprintf(stderr, "[test-144] FAILED: duration completion gate accepted truncated or desynchronized summary\n");
        return false;
    }

    if (!verifyInteractiveFractionalGeologicalAccumulationPreserved(graphicsDevice)) {
        return false;
    }

    const double elapsedMilliseconds =
        std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - suiteStartTime).count();
    std::printf(
        "[test-144] Ablation duration & reporting contract: PASS (%.1f ms) | "
        "100y(%llus, T=%.2fK) 199y(%llus, T=%.2fK) 200y(%llus, T=%.2fK) 10001y(%llus, T=%.2fK)\n",
        elapsedMilliseconds,
        static_cast<unsigned long long>(summary100Years.executedMacroSteps),
        summary100Years.surfaceTemperatureKelvin.meanValue,
        static_cast<unsigned long long>(summary199Years.executedMacroSteps),
        summary199Years.surfaceTemperatureKelvin.meanValue,
        static_cast<unsigned long long>(summary200Years.executedMacroSteps),
        summary200Years.surfaceTemperatureKelvin.meanValue,
        static_cast<unsigned long long>(summary10001Years.executedMacroSteps),
        summary10001Years.surfaceTemperatureKelvin.meanValue
    );
    return true;
}

} // namespace derivean::application::test
