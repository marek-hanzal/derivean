// Cohesive headless GPU production diagnostics CLI with strict token validation, CFL-safe live substep decomposition, macro radiative jump dispatch, headless A/B ablation harness (#97, #144), and post-run stability verification (526 lines).
#include "AblationExperimentRunner.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "material/fn/MaterialCatalog.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <algorithm>
#include <cerrno>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <string_view>

namespace {

bool parseStrictDouble(const char* token, double& outValue) noexcept {
    if (token == nullptr || *token == '\0') {
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const double parsed = std::strtod(token, &endPointer);
    if (errno == ERANGE || endPointer == token || *endPointer != '\0' || !std::isfinite(parsed)) {
        return false;
    }
    outValue = parsed;
    return true;
}

bool parseStrictUnsigned64(const char* token, std::uint64_t& outValue) noexcept {
    if (token == nullptr || *token == '\0' || token[0] == '-' || token[0] == '+') {
        return false;
    }
    errno = 0;
    char* endPointer = nullptr;
    const unsigned long long parsed = std::strtoull(token, &endPointer, 10);
    if (errno == ERANGE || endPointer == token || *endPointer != '\0') {
        return false;
    }
    outValue = static_cast<std::uint64_t>(parsed);
    return true;
}

} // namespace

int main(int argumentCount, char** argumentValues) {
    using namespace derivean;

    std::uint64_t liveStepCount = 120ULL;
    double stepDeltaSeconds = 1.0 / 60.0;
    double jumpDurationDays = 0.0;
    double durationYears = -1.0;
    bool runAblationExperiment = false;
    std::vector<application::tool::PhysicsToggleOverride> toggleOverrides;
    double targetCellSpacingKilometers = 110.0;
    std::uint32_t lloydRelaxationIterations = 12U;
    std::uint64_t randomSeed = 42ULL;
    double probeLatitudeDegrees = 12.0;
    double probeLongitudeDegrees = 25.0;

    for (int argumentIndex = 1; argumentIndex < argumentCount; ++argumentIndex) {
        const std::string_view argument(argumentValues[argumentIndex]);
        auto requireValue = [&](const char* optionName) -> const char* {
            if (argumentIndex + 1 >= argumentCount) {
                std::fprintf(stderr, "[diagnostics] Missing value for %s.\n", optionName);
                return nullptr;
            }
            return argumentValues[++argumentIndex];
        };

        if (argument == "--steps") {
            const char* rawValue = requireValue("--steps");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, liveStepCount)) {
                std::fprintf(stderr, "[diagnostics] Invalid --steps value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--step-seconds") {
            const char* rawValue = requireValue("--step-seconds");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, stepDeltaSeconds)) {
                std::fprintf(stderr, "[diagnostics] Invalid --step-seconds value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--jump-days") {
            const char* rawValue = requireValue("--jump-days");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, jumpDurationDays)) {
                std::fprintf(stderr, "[diagnostics] Invalid --jump-days value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--spacing-km") {
            const char* rawValue = requireValue("--spacing-km");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, targetCellSpacingKilometers)) {
                std::fprintf(stderr, "[diagnostics] Invalid --spacing-km value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--lloyd") {
            std::uint64_t parsedLloyd = 0ULL;
            const char* rawValue = requireValue("--lloyd");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, parsedLloyd) ||
                parsedLloyd > std::numeric_limits<std::uint32_t>::max()) {
                std::fprintf(stderr, "[diagnostics] Invalid --lloyd value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
            lloydRelaxationIterations = static_cast<std::uint32_t>(parsedLloyd);
        } else if (argument == "--seed") {
            const char* rawValue = requireValue("--seed");
            if (rawValue == nullptr || !parseStrictUnsigned64(rawValue, randomSeed)) {
                std::fprintf(stderr, "[diagnostics] Invalid --seed value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--latitude") {
            const char* rawValue = requireValue("--latitude");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, probeLatitudeDegrees)) {
                std::fprintf(stderr, "[diagnostics] Invalid --latitude value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--longitude") {
            const char* rawValue = requireValue("--longitude");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, probeLongitudeDegrees)) {
                std::fprintf(stderr, "[diagnostics] Invalid --longitude value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--ab-experiment") {
            runAblationExperiment = true;
        } else if (argument == "--duration-years") {
            const char* rawValue = requireValue("--duration-years");
            if (rawValue == nullptr || !parseStrictDouble(rawValue, durationYears) || durationYears < 0.0) {
                std::fprintf(stderr, "[diagnostics] Invalid --duration-years value: %s\n", rawValue != nullptr ? rawValue : "<missing>");
                return 1;
            }
        } else if (argument == "--toggle") {
            const char* rawValue = requireValue("--toggle");
            application::tool::PhysicsToggleOverride parsedToggle{};
            if (rawValue == nullptr || !application::tool::parseToggleAssignmentToken(rawValue, parsedToggle)) {
                std::fprintf(
                    stderr,
                    "[diagnostics] Invalid --toggle assignment (expected <name>=<0|1>): %s\n",
                    rawValue != nullptr ? rawValue : "<missing>"
                );
                return 1;
            }
            toggleOverrides.push_back(std::move(parsedToggle));
        } else {
            std::fprintf(stderr, "[diagnostics] Unknown CLI option: %.*s\n", static_cast<int>(argument.size()), argument.data());
            return 1;
        }
    }

    constexpr double kSecondsPerDay = 86400.0;
    constexpr double kMaximumSupportedJumpDays = 36525000000.0; // 100 Myr geological span
    const double jumpDurationSeconds = jumpDurationDays * kSecondsPerDay;
    if (!std::isfinite(stepDeltaSeconds) || (liveStepCount > 0ULL && stepDeltaSeconds <= 0.0) ||
        !std::isfinite(jumpDurationDays) || jumpDurationDays < 0.0 ||
        !std::isfinite(jumpDurationSeconds) || jumpDurationDays > kMaximumSupportedJumpDays ||
        !std::isfinite(targetCellSpacingKilometers) || targetCellSpacingKilometers <= 0.0 ||
        !std::isfinite(probeLatitudeDegrees) || std::abs(probeLatitudeDegrees) > 90.0 ||
        !std::isfinite(probeLongitudeDegrees)) {
        std::fprintf(
            stderr,
            "[diagnostics] Invalid CLI parameters: --step-seconds > 0, 0 <= --jump-days <= %.0f (finite seconds), --spacing-km > 0, |latitude| <= 90.\n",
            kMaximumSupportedJumpDays
        );
        return 1;
    }

    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[diagnostics] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }

    render::device::GraphicsDevice graphicsDevice;
    if (!graphicsDevice.initialize(nullptr)) {
        std::fprintf(stderr, "[diagnostics] GraphicsDevice headless initialization failed.\n");
        SDL_Quit();
        return 1;
    }

    if (runAblationExperiment) {
        const double experimentDurationYears = (durationYears >= 0.0) ? durationYears : 2000.0;
        const bool experimentPassed = application::tool::runBuiltInAblationExperimentSuite(
            graphicsDevice,
            randomSeed,
            targetCellSpacingKilometers,
            lloydRelaxationIterations,
            experimentDurationYears,
            toggleOverrides
        );
        graphicsDevice.shutdown();
        SDL_Quit();
        return experimentPassed ? 0 : 1;
    }

    if (durationYears >= 0.0) {
        application::tool::AblationExperimentSummary summary{};
        const bool runSucceeded = application::tool::runSingleGeologicalExperimentArm(
            graphicsDevice,
            toggleOverrides.empty() ? "SingleGeologicalRun" : "ToggledGeologicalRun",
            randomSeed,
            targetCellSpacingKilometers,
            lloydRelaxationIterations,
            durationYears,
            toggleOverrides,
            summary
        );
        if (runSucceeded) {
            application::tool::printAblationExperimentSummary(summary);
        }
        const bool durationCompleted =
            runSucceeded && application::tool::verifyAblationSummaryDurationCompleted(summary);
        const bool conservationHealthy =
            runSucceeded && application::tool::verifyAblationSummaryConservationHealthy(summary);
        if (runSucceeded && !durationCompleted) {
            std::fprintf(
                stderr,
                "[diagnostics] FAILED duration completion gate: elapsed=%.6f y, requested=%.6f y, remainder=%.6f y\n",
                summary.elapsedDurationYears,
                summary.requestedDurationYears,
                summary.unexecutedRemainderYears
            );
        }
        if (runSucceeded && !conservationHealthy) {
            std::fprintf(stderr, "[diagnostics] FAILED conservation gate on geological run.\n");
        }
        graphicsDevice.shutdown();
        SDL_Quit();
        return (durationCompleted && conservationHealthy) ? 0 : 1;
    }

    const auto initializationStart = std::chrono::steady_clock::now();
    engine::world::SimulationWorldState worldState = engine::world::createInitialSimulationWorld(randomSeed);
    bool configurationMutated =
        std::abs(targetCellSpacingKilometers - worldState.planetConfiguration.targetCellSpacingKilometers) > 1.0e-6 ||
        lloydRelaxationIterations != worldState.planetConfiguration.lloydRelaxationIterations ||
        !toggleOverrides.empty();
    for (const application::tool::PhysicsToggleOverride& toggleOverride : toggleOverrides) {
        application::tool::applyNamedPhysicsToggle(
            worldState.planetConfiguration, toggleOverride.toggleName, toggleOverride.enabled
        );
    }
    if (configurationMutated) {
        worldState.planetConfiguration.targetCellSpacingKilometers = targetCellSpacingKilometers;
        worldState.planetConfiguration.lloydRelaxationIterations = lloydRelaxationIterations;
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
    }

    // Compute the explicit CFL-safe live substep ceiling from both the surface Domain 1 bound (0.024 s)
    // and the global planetary shallow-water wave speed so --step-seconds can never blow past CFL (#112).
    constexpr double kSurfaceDomainSafeLiveSubstepSeconds = 0.024;
    constexpr std::uint64_t kMaximumLiveSubstepBudget = 7200ULL;
    const double gravityWaveSpeedMetersPerSecond = std::sqrt(
        std::max(worldState.planetConfiguration.surfaceGravityMetersPerSecondSquared, 1.0e-3) *
        std::max(worldState.planetConfiguration.referenceFluidDepthMeters, 1.0e-3)
    );
    const double planetCflSafeStepSeconds =
        0.9 * worldState.planetConfiguration.maximumCourantNumber *
        std::max(worldState.planetGrid.minimumCellWidthMeters, 1.0) /
        std::max(gravityWaveSpeedMetersPerSecond, 1.0e-3);
    const double maximumSafeLiveSubstepSeconds =
        std::min(kSurfaceDomainSafeLiveSubstepSeconds, planetCflSafeStepSeconds);

    std::uint64_t substepsPerRequestedStep = 1ULL;
    std::uint64_t totalLiveSubsteps = 0ULL;
    double executedSubstepDeltaSeconds = stepDeltaSeconds;
    if (liveStepCount > 0ULL) {
        const double rawSubsteps = std::ceil(stepDeltaSeconds / maximumSafeLiveSubstepSeconds);
        if (!std::isfinite(rawSubsteps) ||
            rawSubsteps > static_cast<double>(kMaximumLiveSubstepBudget) ||
            static_cast<std::uint64_t>(rawSubsteps) > kMaximumLiveSubstepBudget / liveStepCount) {
            std::fprintf(
                stderr,
                "[diagnostics] Requested live span (%llu x %.4f s = %.2f s) exceeds the CFL-safe explicit live substep budget (%llu substeps at <= %.4f s/substep). Use --jump-days <days> for long-duration radiative/geothermal evolution.\n",
                static_cast<unsigned long long>(liveStepCount),
                stepDeltaSeconds,
                static_cast<double>(liveStepCount) * stepDeltaSeconds,
                static_cast<unsigned long long>(kMaximumLiveSubstepBudget),
                maximumSafeLiveSubstepSeconds
            );
            graphicsDevice.shutdown();
            SDL_Quit();
            return 1;
        }
        substepsPerRequestedStep = std::max<std::uint64_t>(1ULL, static_cast<std::uint64_t>(rawSubsteps));
        totalLiveSubsteps = liveStepCount * substepsPerRequestedStep;
        executedSubstepDeltaSeconds = stepDeltaSeconds / static_cast<double>(substepsPerRequestedStep);
    }

    render::simulation::GpuSimulationEngine gpuSimulationEngine;
    if (!gpuSimulationEngine.initialize(graphicsDevice, worldState)) {
        std::fprintf(stderr, "[diagnostics] GpuSimulationEngine initialization failed.\n");
        graphicsDevice.shutdown();
        SDL_Quit();
        return 1;
    }
    const auto initializationEnd = std::chrono::steady_clock::now();
    const double initializationMilliseconds =
        std::chrono::duration<double, std::milli>(initializationEnd - initializationStart).count();

    const auto liveRunStart = std::chrono::steady_clock::now();
    constexpr std::uint64_t kCommandBatchSize = 60ULL;
    for (std::uint64_t batchStart = 0ULL; batchStart < totalLiveSubsteps; batchStart += kCommandBatchSize) {
        const std::uint64_t batchEnd = std::min(batchStart + kCommandBatchSize, totalLiveSubsteps);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (commandBuffer == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to acquire GPU command buffer during live stepping.\n");
            gpuSimulationEngine.shutdown();
            graphicsDevice.shutdown();
            SDL_Quit();
            return 1;
        }
        for (std::uint64_t stepIndex = batchStart; stepIndex < batchEnd; ++stepIndex) {
            engine::world::advanceWorldSimulationClock(worldState, executedSubstepDeltaSeconds);
            worldState.completedSimulationSteps += 1ULL;
            gpuSimulationEngine.dispatchFrameSimulation(
                commandBuffer,
                worldState,
                executedSubstepDeltaSeconds,
                glm::vec3{0.0f, 2.0f, 0.0f},
                glm::vec3{0.0f, -0.5f, -0.866f},
                false
            );
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        gpuSimulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to submit GPU command buffer during live stepping.\n");
            gpuSimulationEngine.shutdown();
            graphicsDevice.shutdown();
            SDL_Quit();
            return 1;
        }
    }
    SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
    const auto liveRunEnd = std::chrono::steady_clock::now();
    const double liveRunMilliseconds =
        std::chrono::duration<double, std::milli>(liveRunEnd - liveRunStart).count();

    double liveCourantNumber = 0.0;
    double jumpRunMilliseconds = 0.0;
    if (jumpDurationSeconds > 0.0) {
        if (totalLiveSubsteps > 0ULL) {
            if (!gpuSimulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
                std::fprintf(stderr, "[diagnostics] GPU planet state readback before radiative jump failed.\n");
                gpuSimulationEngine.shutdown();
                graphicsDevice.shutdown();
                SDL_Quit();
                return 1;
            }
            liveCourantNumber = worldState.latestPlanetDiagnostics.courantFriedrichsLewyNumber;
        }
        const auto jumpStart = std::chrono::steady_clock::now();
        SDL_GPUCommandBuffer* jumpCommandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (jumpCommandBuffer == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to acquire GPU command buffer for radiative jump.\n");
            gpuSimulationEngine.shutdown();
            graphicsDevice.shutdown();
            SDL_Quit();
            return 1;
        }
        gpuSimulationEngine.dispatchRadiativeTimeJump(jumpCommandBuffer, worldState, jumpDurationSeconds);
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(jumpCommandBuffer);
        gpuSimulationEngine.trackSubmittedFence(fence, false, &worldState);
        if (fence == nullptr) {
            std::fprintf(stderr, "[diagnostics] Failed to submit GPU command buffer for radiative jump.\n");
            gpuSimulationEngine.shutdown();
            graphicsDevice.shutdown();
            SDL_Quit();
            return 1;
        }
        SDL_WaitForGPUIdle(graphicsDevice.deviceHandle());
        const auto jumpEnd = std::chrono::steady_clock::now();
        jumpRunMilliseconds = std::chrono::duration<double, std::milli>(jumpEnd - jumpStart).count();
    }

    if (!gpuSimulationEngine.syncCurrentPlanetStateBlocking(worldState)) {
        std::fprintf(stderr, "[diagnostics] GPU planet state readback failed.\n");
        gpuSimulationEngine.shutdown();
        graphicsDevice.shutdown();
        SDL_Quit();
        return 1;
    }

    const simulation::planet::PlanetDiagnostics finalDiagnostics = worldState.latestPlanetDiagnostics;
    if (jumpDurationSeconds <= 0.0) {
        liveCourantNumber = finalDiagnostics.courantFriedrichsLewyNumber;
    }
    const simulation::math::Vector3Double probeDirection =
        simulation::sphere::computeDirectionFromGeographicDegrees(probeLatitudeDegrees, probeLongitudeDegrees);
    const simulation::planet::PlanetCellSample probeSample = simulation::planet::samplePlanetAtDirection(
        worldState.planetGrid,
        worldState.planetConfiguration,
        worldState.currentPlanetState,
        probeDirection
    );

    const char* backendDriverName = SDL_GetGPUDeviceDriver(graphicsDevice.deviceHandle());
    const auto activeMaterialProperties =
        simulation::material::getMaterialProperties(worldState.currentPlanetState.primaryFluidMaterial);
    const double millisecondsPerLiveSubstep =
        (totalLiveSubsteps > 0ULL) ? (liveRunMilliseconds / static_cast<double>(totalLiveSubsteps)) : 0.0;

    std::printf("=== DeRivean GPU Production Simulation Diagnostics (%.*s on %s) ===\n",
                static_cast<int>(activeMaterialProperties.displayName.size()),
                activeMaterialProperties.displayName.data(),
                backendDriverName != nullptr ? backendDriverName : "unknown");
    std::printf("Grid: SCVT %.1f km mean spacing (%u Lloyd iters) = %u cells (%zu orthogonal edges), area max/min = %.4f, max centroid err = %.3f%%, min spacing = %.1f km\n",
                worldState.planetGrid.meanCellSpacingKilometers,
                worldState.planetGrid.lloydRelaxationIterations,
                worldState.planetGrid.totalCellCount,
                worldState.planetGrid.edges.size(),
                worldState.planetGrid.maximumToMinimumAreaRatio,
                worldState.planetGrid.maximumCentroidOffsetFraction * 100.0,
                worldState.planetGrid.minimumCellWidthMeters * 1.0e-3);
    std::printf("Timing: init = %.2f ms | live = %llu x %.4f s (%llu substeps x %.4f s) in %.2f ms (%.3f ms/substep)",
                initializationMilliseconds,
                static_cast<unsigned long long>(liveStepCount),
                stepDeltaSeconds,
                static_cast<unsigned long long>(totalLiveSubsteps),
                executedSubstepDeltaSeconds,
                liveRunMilliseconds,
                millisecondsPerLiveSubstep);
    if (jumpDurationDays > 0.0) {
        std::printf(" | jump +%.2f d in %.2f ms", jumpDurationDays, jumpRunMilliseconds);
    }
    std::printf(" | elapsed = %.2f s (%.4f d)\n",
                finalDiagnostics.elapsedTimeSeconds,
                finalDiagnostics.elapsedTimeSeconds / 86400.0);
    std::printf("Mass Conservation:    M = %.6e kg | dM/M0 = %+.3e | Crust+Mantle Drift = %+.3e\n",
                finalDiagnostics.totalFluidMassKilograms,
                finalDiagnostics.relativeMassDrift,
                finalDiagnostics.relativeCrustMantleMassDrift);
    std::printf("Thermal Energy:       E = %.6e J  | Radiated = %.6e J (%.3e W) | Solar = %.6e J | Budget Drift = %+.3e\n",
                finalDiagnostics.totalThermalEnergyJoules,
                finalDiagnostics.totalRadiatedEnergyJoules,
                finalDiagnostics.instantaneousRadiatedPowerWatts,
                finalDiagnostics.totalAbsorbedSolarEnergyJoules,
                finalDiagnostics.relativeEnergyBudgetDrift);
    std::printf("Deep Interior:        Upper mantle = %.1f..%.1f K | Whole mantle mean = %.2f K"
                " | Radiogenic = %.2f TW (%.3e J) | Lid = %.2f..%.2f m"
                " | ChemCrust = %.2f m (max %.2f m, f_max = %.3f) | Relief = %.1f..%.1f m\n",
                finalDiagnostics.minimumUpperMantleTemperatureKelvin,
                finalDiagnostics.maximumUpperMantleTemperatureKelvin,
                finalDiagnostics.meanWholeMantleTemperatureKelvin,
                finalDiagnostics.instantaneousRadiogenicPowerWatts * 1.0e-12,
                finalDiagnostics.totalRadiogenicEnergyJoules,
                finalDiagnostics.minimumCrustThicknessMeters,
                finalDiagnostics.maximumCrustThicknessMeters,
                finalDiagnostics.meanChemicalCrustThicknessMeters,
                finalDiagnostics.maximumChemicalCrustThicknessMeters,
                finalDiagnostics.maximumCrustFelsicFraction,
                finalDiagnostics.minimumBedrockElevationMeters,
                finalDiagnostics.maximumBedrockElevationMeters);
    std::printf("Mechanical Energy:    E = %.6e J (KE + APE, ref z = %.1f m)\n",
                finalDiagnostics.totalMechanicalEnergyJoules,
                worldState.planetConfiguration.referenceFluidDepthMeters);
    std::printf("Depth [m]:            min = %.3f | mean = %.3f | max = %.3f\n",
                finalDiagnostics.minimumDepthMeters,
                finalDiagnostics.meanDepthMeters,
                finalDiagnostics.maximumDepthMeters);
    std::printf("Temperature [K]:      min = %.2f | mean = %.2f | max = %.2f\n",
                finalDiagnostics.minimumTemperatureKelvin,
                finalDiagnostics.meanTemperatureKelvin,
                finalDiagnostics.maximumTemperatureKelvin);
    std::printf("Flow & Stability:     final max speed = %.4f m/s | live Courant = %.4f\n",
                finalDiagnostics.maximumFlowSpeedMetersPerSecond,
                liveCourantNumber);
    std::printf("\nProbe (lat %.2f deg, lon %.2f deg) -> Voronoi cell %u (%u-gon):\n",
                probeSample.latitudeDegrees,
                probeSample.longitudeDegrees,
                probeSample.cellIndex,
                static_cast<unsigned int>(probeSample.polygonVertexCount));
    std::printf("  Depth = %.3f m (offset %+.3f m, dh/dt = %+.4e m/s)\n",
                probeSample.fluidDepthMeters,
                probeSample.surfaceElevationOffsetMeters,
                probeSample.depthRateMetersPerSecond);
    std::printf("  Temperature = %.2f K (dT/dt = %+.4e K/s) | Density = %.1f kg/m^3 | Viscosity = %.4f Pa*s\n",
                probeSample.temperatureKelvin,
                probeSample.temperatureRateKelvinPerSecond,
                probeSample.densityKilogramsPerCubicMeter,
                probeSample.viscosityPascalSeconds);
    std::printf("  Velocity = %.4f m/s (East %+.4f, North %+.4f)\n",
                probeSample.flowSpeedMetersPerSecond,
                probeSample.flowEastMetersPerSecond,
                probeSample.flowNorthMetersPerSecond);

    const bool stabilityOk =
        std::isfinite(liveCourantNumber) &&
        liveCourantNumber <= worldState.planetConfiguration.maximumCourantNumber &&
        std::isfinite(finalDiagnostics.relativeMassDrift) &&
        std::isfinite(finalDiagnostics.relativeEnergyBudgetDrift);
    if (!stabilityOk) {
        std::fprintf(
            stderr,
            "[diagnostics] FAILED stability gate: Courant = %.4f (limit %.4f), dM/M0 = %+.3e, energy drift = %+.3e\n",
            liveCourantNumber,
            worldState.planetConfiguration.maximumCourantNumber,
            finalDiagnostics.relativeMassDrift,
            finalDiagnostics.relativeEnergyBudgetDrift
        );
    }

    gpuSimulationEngine.shutdown();
    graphicsDevice.shutdown();
    SDL_Quit();
    return stabilityOk ? 0 : 1;
}
