// Cohesive headless GPU geological A/B ablation experiment harness: toggle parsing, same-seed GPU evolution, canonical remainder drain (#144), duration/conservation gates, quantile/histogram reporting, and delta comparison (468 lines).
#include "AblationExperimentRunner.hpp"

#include "planet/fn/ComputeElevationHistogram.hpp"
#include "planet/fn/InitializePlanetState.hpp"
#include "planet/fn/InspectPlanetState.hpp"
#include "simulation/service/GpuSimulationEngine.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"
#include "world/fn/SimulationWorldFunctions.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <span>

namespace derivean::application::tool {

namespace {

constexpr double kSecondsPerJulianYear = 365.25 * 86400.0;
constexpr double kMinimumOrbitalWarpRemainderSeconds = 1.0e-9;
constexpr std::uint32_t kHeadlessWarpBatchSteps = 256U;

void printFieldDistributionRow(
    const char* fieldLabel,
    const simulation::planet::FieldDistributionSummary& summary
) {
    std::printf(
        "  %-28s min=%10.2f | p10=%10.2f | p50=%10.2f | mean=%10.2f | p90=%10.2f | max=%10.2f\n",
        fieldLabel,
        summary.minimumValue,
        summary.percentile10Value,
        summary.percentile50Value,
        summary.meanValue,
        summary.percentile90Value,
        summary.maximumValue
    );
}

} // namespace

bool verifyAblationSummaryDurationCompleted(const AblationExperimentSummary& summary) noexcept {
    if (!std::isfinite(summary.requestedDurationYears) ||
        summary.requestedDurationYears < 0.0 ||
        !std::isfinite(summary.elapsedSimulationSeconds) ||
        !std::isfinite(summary.elapsedDurationYears) ||
        !std::isfinite(summary.unexecutedRemainderSeconds) ||
        !std::isfinite(summary.unexecutedRemainderYears) ||
        !std::isfinite(summary.planetDiagnostics.elapsedTimeSeconds)) {
        return false;
    }
    const double requestedDurationSeconds = summary.requestedDurationYears * kSecondsPerJulianYear;
    if (!std::isfinite(requestedDurationSeconds)) {
        return false;
    }
    const double completionToleranceSeconds = std::max(1.0e-3, requestedDurationSeconds * 1.0e-9);
    const double elapsedDurationErrorSeconds =
        std::abs(summary.elapsedSimulationSeconds - requestedDurationSeconds);
    const double planetDiagnosticsTimeErrorSeconds =
        std::abs(summary.planetDiagnostics.elapsedTimeSeconds - requestedDurationSeconds);
    return elapsedDurationErrorSeconds <= completionToleranceSeconds &&
           planetDiagnosticsTimeErrorSeconds <= completionToleranceSeconds &&
           std::abs(summary.unexecutedRemainderSeconds) <= completionToleranceSeconds;
}

bool verifyAblationSummaryConservationHealthy(const AblationExperimentSummary& summary) noexcept {
    const auto& diagnostics = summary.planetDiagnostics;
    return std::isfinite(diagnostics.relativeMassDrift) &&
           std::isfinite(diagnostics.relativeEnergyBudgetDrift) &&
           std::isfinite(diagnostics.relativeCrustMantleMassDrift) &&
           std::abs(diagnostics.relativeMassDrift) < 1.0e-5 &&
           std::abs(diagnostics.relativeEnergyBudgetDrift) < 1.0e-5 &&
           std::abs(diagnostics.relativeCrustMantleMassDrift) < 1.0e-4 &&
           std::abs(summary.elevationHistogram.totalSurfaceAreaFraction - 1.0) < 1.0e-9;
}

bool applyNamedPhysicsToggle(
    simulation::planet::PlanetConfiguration& configuration,
    std::string_view toggleName,
    bool enabled
) noexcept {
    if (toggleName == "enableRadiativeCoolingToSpace") {
        configuration.enableRadiativeCoolingToSpace = enabled;
        return true;
    }
    if (toggleName == "enableSolarInsolation") {
        configuration.astronomyConfiguration.enableSolarInsolation = enabled;
        return true;
    }
    if (toggleName == "enableTidalSpinEvolution") {
        configuration.astronomyConfiguration.enableTidalSpinEvolution = enabled;
        return true;
    }
    if (toggleName == "enableInteriorGeothermalHeat") {
        configuration.interiorConfiguration.enableInteriorGeothermalHeat = enabled;
        configuration.physicsToggles.enableCoolingAndConductiveCrust = enabled;
        return true;
    }
    if (toggleName == "enableRadiogenicDecay") {
        configuration.interiorConfiguration.enableRadiogenicDecay = enabled;
        return true;
    }
    if (toggleName == "enableCrustalGrowth") {
        configuration.interiorConfiguration.enableCrustalGrowth = enabled;
        return true;
    }
    if (toggleName == "enableTwoLayerRayleighBenard" ||
        toggleName == "enableMantleConvectionAndPlumes") {
        configuration.interiorConfiguration.enableMantleConvectionAndPlumes = enabled;
        configuration.physicsToggles.enableMantleConvectionAndPlumes = enabled;
        return true;
    }
    if (toggleName == "enableDifferentiationAndIsostasy") {
        configuration.interiorConfiguration.enableDifferentiationAndIsostasy = enabled;
        configuration.physicsToggles.enableDifferentiationAndIsostasy = enabled;
        return true;
    }
    return false;
}

bool parseToggleAssignmentToken(
    std::string_view token,
    PhysicsToggleOverride& outputOverride
) {
    const std::size_t equalsIndex = token.find('=');
    if (equalsIndex == std::string_view::npos || equalsIndex == 0U || equalsIndex + 1U >= token.size()) {
        return false;
    }
    const std::string_view toggleName = token.substr(0U, equalsIndex);
    const std::string_view valueText = token.substr(equalsIndex + 1U);
    bool enabled = false;
    if (valueText == "1" || valueText == "true") {
        enabled = true;
    } else if (valueText == "0" || valueText == "false") {
        enabled = false;
    } else {
        return false;
    }
    simulation::planet::PlanetConfiguration validationConfiguration{};
    if (!applyNamedPhysicsToggle(validationConfiguration, toggleName, enabled)) {
        return false;
    }
    outputOverride.toggleName = std::string(toggleName);
    outputOverride.enabled = enabled;
    return true;
}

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
    const double requestedDurationSeconds = durationYears * kSecondsPerJulianYear;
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
        crustAgesYears[cellIndex] = currentState.crustAgeSeconds[cellIndex] / kSecondsPerJulianYear;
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
    outputSummary.elapsedDurationYears = elapsedSimulationSeconds / kSecondsPerJulianYear;
    outputSummary.unexecutedRemainderSeconds = unexecutedRemainderSeconds;
    outputSummary.unexecutedRemainderYears = unexecutedRemainderSeconds / kSecondsPerJulianYear;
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

void printAblationExperimentSummary(const AblationExperimentSummary& summary) {
    const auto& diagnostics = summary.planetDiagnostics;
    std::printf(
        "\n--- Experiment: %s (seed=%llu, elapsed=%.3f y, requested=%.3f y, remainder=%.3f y, steps=%llu, gpu=%.2f ms) ---\n",
        summary.experimentLabel.c_str(),
        static_cast<unsigned long long>(summary.randomSeed),
        summary.elapsedDurationYears,
        summary.requestedDurationYears,
        summary.unexecutedRemainderYears,
        static_cast<unsigned long long>(summary.executedMacroSteps),
        summary.gpuEvolutionMilliseconds
    );
    std::printf(
        "  Shortwave absorption %s (%+.6e J), longwave exchange %s (%+.6e J)\n",
        summary.solarInsolationEnabled ? "enabled" : "disabled",
        diagnostics.totalAbsorbedSolarEnergyJoules,
        summary.radiativeCoolingToSpaceEnabled ? "enabled" : "disabled",
        diagnostics.totalRadiatedEnergyJoules
    );
    printFieldDistributionRow("ChemicalCrust [m]", summary.chemicalCrustThicknessMeters);
    printFieldDistributionRow("Lithosphere [m]", summary.lithosphereThicknessMeters);
    printFieldDistributionRow("SurfaceTemperature [K]", summary.surfaceTemperatureKelvin);
    printFieldDistributionRow("UpperMantleTemp [K]", summary.upperMantleTemperatureKelvin);
    printFieldDistributionRow("CrustDensity [kg/m^3]", summary.crustBulkDensityKilogramsPerCubicMeter);
    printFieldDistributionRow("CrustAge [years]", summary.crustAgeYears);
    printFieldDistributionRow("SurfaceElevation [m]", summary.surfaceElevationMeters);
    std::printf(
        "  Conservation: dM/M0=%+.3e | BudgetDrift=%+.3e | CrustMantleDrift=%+.3e | HistAreaSum=%.9f\n",
        diagnostics.relativeMassDrift,
        diagnostics.relativeEnergyBudgetDrift,
        diagnostics.relativeCrustMantleMassDrift,
        summary.elevationHistogram.totalSurfaceAreaFraction
    );
    std::printf("  ElevationHistogram (16 area-weighted bins):");
    for (std::uint32_t binIndex = 0U; binIndex < simulation::planet::kElevationHistogramBinCount; ++binIndex) {
        std::printf(" %.4f", summary.elevationHistogram.binAreaFractions[binIndex]);
    }
    std::printf("\n");
}

bool runBuiltInAblationExperimentSuite(
    const render::device::GraphicsDevice& graphicsDevice,
    std::uint64_t randomSeed,
    double targetCellSpacingKilometers,
    std::uint32_t lloydRelaxationIterations,
    double durationYears,
    const std::vector<PhysicsToggleOverride>& customToggleOverrides
) {
    struct ArmSpecification {
        std::string label;
        std::vector<PhysicsToggleOverride> overrides;
    };

    std::vector<ArmSpecification> experimentArms;
    if (!customToggleOverrides.empty()) {
        experimentArms.push_back(ArmSpecification{"BaselineAllPhysics", {}});
        experimentArms.push_back(ArmSpecification{"CustomAblatedConfiguration", customToggleOverrides});
    } else {
        experimentArms.push_back(ArmSpecification{"BaselineAllPhysics", {}});
        experimentArms.push_back(ArmSpecification{
            "AblateDifferentiationAndIsostasy",
            {PhysicsToggleOverride{"enableDifferentiationAndIsostasy", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateTwoLayerRayleighBenard",
            {PhysicsToggleOverride{"enableTwoLayerRayleighBenard", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateInteriorGeothermalHeat",
            {PhysicsToggleOverride{"enableInteriorGeothermalHeat", false}},
        });
        experimentArms.push_back(ArmSpecification{
            "AblateSolarInsolation",
            {PhysicsToggleOverride{"enableSolarInsolation", false}},
        });
    }

    std::printf(
        "=== DeRivean Headless A/B Ablation Lab (seed=%llu, requested=%.3f y, arms=%zu) ===\n",
        static_cast<unsigned long long>(randomSeed),
        durationYears,
        experimentArms.size()
    );

    std::vector<AblationExperimentSummary> summaries;
    summaries.reserve(experimentArms.size());
    bool allArmsHealthy = true;
    for (const ArmSpecification& arm : experimentArms) {
        AblationExperimentSummary summary{};
        if (!runSingleGeologicalExperimentArm(
                graphicsDevice,
                arm.label,
                randomSeed,
                targetCellSpacingKilometers,
                lloydRelaxationIterations,
                durationYears,
                arm.overrides,
                summary
            )) {
            std::fprintf(stderr, "[ablation] Failed to run experiment arm: %s\n", arm.label.c_str());
            return false;
        }
        printAblationExperimentSummary(summary);
        if (!verifyAblationSummaryDurationCompleted(summary)) {
            std::fprintf(
                stderr,
                "[ablation] FAILED duration completion gate on arm %s: elapsed=%.6f y, requested=%.6f y, remainder=%.6f y\n",
                arm.label.c_str(),
                summary.elapsedDurationYears,
                summary.requestedDurationYears,
                summary.unexecutedRemainderYears
            );
            allArmsHealthy = false;
        }
        if (!verifyAblationSummaryConservationHealthy(summary)) {
            std::fprintf(stderr, "[ablation] FAILED conservation gate on arm: %s\n", arm.label.c_str());
            allArmsHealthy = false;
        }
        summaries.push_back(std::move(summary));
    }

    if (summaries.size() >= 2U) {
        const AblationExperimentSummary& baseline = summaries.front();
        std::printf("\n=== A/B Delta Comparison vs %s ===\n", baseline.experimentLabel.c_str());
        for (std::size_t armIndex = 1U; armIndex < summaries.size(); ++armIndex) {
            const AblationExperimentSummary& candidate = summaries[armIndex];
            const double baselineRelief =
                baseline.surfaceElevationMeters.maximumValue - baseline.surfaceElevationMeters.minimumValue;
            const double candidateRelief =
                candidate.surfaceElevationMeters.maximumValue - candidate.surfaceElevationMeters.minimumValue;
            std::printf(
                "  %-34s dChemCrustMean=%+8.1f m | dLithMean=%+8.1f m | dRelief=%+8.1f m | dSurfT=%+7.2f K | dMantleT=%+7.2f K\n",
                candidate.experimentLabel.c_str(),
                candidate.chemicalCrustThicknessMeters.meanValue - baseline.chemicalCrustThicknessMeters.meanValue,
                candidate.lithosphereThicknessMeters.meanValue - baseline.lithosphereThicknessMeters.meanValue,
                candidateRelief - baselineRelief,
                candidate.surfaceTemperatureKelvin.meanValue - baseline.surfaceTemperatureKelvin.meanValue,
                candidate.upperMantleTemperatureKelvin.meanValue - baseline.upperMantleTemperatureKelvin.meanValue
            );
        }
    }

    return allArmsHealthy;
}

} // namespace derivean::application::tool
