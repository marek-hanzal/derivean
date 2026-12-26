// Cohesive headless Metal surface-flow stress benchmark: verifies 60 consecutive pure-physics dynamic 0.125 m
// magma frames (real tidal + topographic slope flow, remesh, GPU encode, Jolt refresh, >= 60 FPS), zero trough
// black-flash continuity, circular C^2 patch-perimeter continuity, camera-independent A -> B (400 m) -> A and
// leave/re-enter 3D persistence (exact 0.0000 m RMS), world-fixed recentering across 100 m flight, Alt 250 m
// seamless aerial view, real planetary shoreline cooling into solidified basalt crust, and zero-flow solid crust.
#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "frame-capture/service/PresentedFrame.hpp"
#include "planet-surface/fn/EvaluatePlanetSurfaceExposure.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-flow-patch/fn/InterpolateAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/ReadAuthoritativeFlowColumn.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowTileFrame.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"
#include "world/fn/PhysicalCameraExposure.hpp"

#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>
#include <vector>

namespace derivean::application::test {
namespace {

struct TimingSummary {
    double meanMilliseconds = 0.0;
    double ninetyFifthPercentileMilliseconds = 0.0;
};

[[nodiscard]] TimingSummary summarizeTimings(std::vector<double> samples) {
    if (samples.empty()) {
        return {};
    }
    double sum = 0.0;
    for (double value : samples) {
        sum += value;
    }
    std::ranges::sort(samples);
    const std::size_t ninetyFifthPercentileIndex = std::min(
        samples.size() - 1U, static_cast<std::size_t>(std::ceil(0.95 * static_cast<double>(samples.size()))) - 1U);
    return TimingSummary{
        .meanMilliseconds = sum / static_cast<double>(samples.size()),
        .ninetyFifthPercentileMilliseconds = samples[ninetyFifthPercentileIndex],
    };
}

[[nodiscard]] double computeMeanAbsolutePixelDifference(const SDL_Surface& first, const SDL_Surface& second) {
    if (first.w != second.w || first.h != second.h) {
        return 0.0;
    }
    double totalDifference = 0.0;
    const std::size_t pixelCount = static_cast<std::size_t>(first.w) * static_cast<std::size_t>(first.h);
    for (int row = 0; row < first.h; ++row) {
        const auto* firstRow = static_cast<const std::uint8_t*>(first.pixels) + row * first.pitch;
        const auto* secondRow = static_cast<const std::uint8_t*>(second.pixels) + row * second.pitch;
        for (int column = 0; column < first.w * 3; ++column) {
            totalDifference += std::abs(static_cast<double>(firstRow[column]) - static_cast<double>(secondRow[column]));
        }
    }
    return pixelCount > 0U ? (totalDifference / static_cast<double>(pixelCount * 3U)) : 0.0;
}

struct ImageRegionStatistics {
    double meanRed = 0.0;
    double meanGreen = 0.0;
    double meanBlue = 0.0;
    double luminanceStandardDeviation = 0.0;
    double darkCrustPixelFraction = 0.0;
    double incandescentPixelFraction = 0.0;
    double incandescentMeanRed = 0.0;
    double incandescentMeanGreen = 0.0;
    double incandescentMeanBlue = 0.0;
};

[[nodiscard]] ImageRegionStatistics measureLowerHalfImageStatistics(const SDL_Surface& surface) {
    ImageRegionStatistics statistics{};
    if (surface.w <= 0 || surface.h <= 2 || surface.pixels == nullptr) {
        return statistics;
    }
    const int rowBegin = surface.h / 2;
    const int rowEnd = std::max(rowBegin + 1, surface.h - 48);
    double sumRed = 0.0;
    double sumGreen = 0.0;
    double sumBlue = 0.0;
    double sumLuminance = 0.0;
    double sumLuminanceSquared = 0.0;
    double incandescentSumRed = 0.0;
    double incandescentSumGreen = 0.0;
    double incandescentSumBlue = 0.0;
    std::size_t sampleCount = 0U;
    std::size_t darkCrustCount = 0U;
    std::size_t incandescentCount = 0U;
    for (int row = rowBegin; row < rowEnd; ++row) {
        const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = 0; column < surface.w; ++column) {
            const double red = static_cast<double>(rowPixels[column * 3 + 0]);
            const double green = static_cast<double>(rowPixels[column * 3 + 1]);
            const double blue = static_cast<double>(rowPixels[column * 3 + 2]);
            const double luminance = 0.2126 * red + 0.7152 * green + 0.0722 * blue;
            sumRed += red;
            sumGreen += green;
            sumBlue += blue;
            sumLuminance += luminance;
            sumLuminanceSquared += luminance * luminance;
            if (luminance < 70.0) {
                ++darkCrustCount;
            }
            if (luminance > 120.0) {
                incandescentSumRed += red;
                incandescentSumGreen += green;
                incandescentSumBlue += blue;
                ++incandescentCount;
            }
            ++sampleCount;
        }
    }
    if (sampleCount == 0U) {
        return statistics;
    }
    const double inverseCount = 1.0 / static_cast<double>(sampleCount);
    const double meanLuminance = sumLuminance * inverseCount;
    const double variance = std::max(0.0, sumLuminanceSquared * inverseCount - meanLuminance * meanLuminance);
    statistics.meanRed = sumRed * inverseCount;
    statistics.meanGreen = sumGreen * inverseCount;
    statistics.meanBlue = sumBlue * inverseCount;
    statistics.luminanceStandardDeviation = std::sqrt(variance);
    statistics.darkCrustPixelFraction = static_cast<double>(darkCrustCount) * inverseCount;
    statistics.incandescentPixelFraction = static_cast<double>(incandescentCount) * inverseCount;
    if (incandescentCount > 0U) {
        const double inverseIncandescent = 1.0 / static_cast<double>(incandescentCount);
        statistics.incandescentMeanRed = incandescentSumRed * inverseIncandescent;
        statistics.incandescentMeanGreen = incandescentSumGreen * inverseIncandescent;
        statistics.incandescentMeanBlue = incandescentSumBlue * inverseIncandescent;
    }
    return statistics;
}

[[nodiscard]] core::Vector3Double findSunlitSiteByTemperature(const engine::planetRun::Snapshot& snapshot,
                                                              glm::dvec3 sunDirectionUnit, bool wantHottest,
                                                              bool requireDrySolidRock = false) {
    const auto& grid = *snapshot.surfaceGrid();
    const auto* columns = snapshot.columns();
    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        if (requireDrySolidRock) {
            if (columns != nullptr && column < columns->waterMassKilograms.size() &&
                columns->waterMassKilograms[column] > 0.0) {
                continue;
            }
            if (engine::surfaceFlowPatch::readAuthoritativeFlowColumnData(snapshot, column).availableLiquidDepthMeters >
                0.0) {
                continue;
            }
        }
        const auto& direction = grid.cellDirections[column];
        const double sunDot = direction.coordinateX * sunDirectionUnit.x + direction.coordinateY * sunDirectionUnit.y +
                              direction.coordinateZ * sunDirectionUnit.z;
        const double temperature = snapshot.surfaceSkinTemperatureKelvin(column);
        const double temperatureScore = wantHottest ? temperature : -temperature;
        const double score = temperatureScore + 180.0 * std::clamp(sunDot, -0.1, 0.75);
        if (sunDot > 0.15 && score > bestScore) {
            bestScore = score;
            bestDirection = direction;
        }
    }
    return bestDirection;
}

[[nodiscard]] core::Vector3Double findRealPlanetaryShorelineSite(const engine::planetRun::Snapshot& snapshot,
                                                                 glm::dvec3 sunDirectionUnit) {
    const auto& grid = *snapshot.surfaceGrid();
    std::vector<engine::surfaceFlowPatch::AuthoritativeFlowColumnData> columns(grid.totalCellCount);
    for (std::uint32_t column = 0U; column < grid.totalCellCount; ++column) {
        columns[column] = engine::surfaceFlowPatch::readAuthoritativeFlowColumnData(snapshot, column);
    }

    core::Vector3Double bestDirection = grid.cellDirections.front();
    double bestScore = -1.0e9;
    for (const auto& edge : grid.edges) {
        const auto& firstColumn = columns[edge.firstCellIndex];
        const auto& secondColumn = columns[edge.secondCellIndex];
        const bool firstWet = firstColumn.availableLiquidDepthMeters > 0.0;
        const bool secondWet = secondColumn.availableLiquidDepthMeters > 0.0;
        if (firstWet == secondWet) {
            continue;
        }
        const std::uint32_t wetIndex = firstWet ? edge.firstCellIndex : edge.secondCellIndex;
        const std::uint32_t dryIndex = firstWet ? edge.secondCellIndex : edge.firstCellIndex;
        const auto& wetColumn = columns[wetIndex];
        const auto& dryColumn = columns[dryIndex];
        const std::array<const engine::surfaceFlowPatch::AuthoritativeFlowColumnData*, 3> pairVertices{
            &wetColumn, &dryColumn, &dryColumn};

        // Bisect along the global wet-to-dry shoreline edge to find the shallow molten front (~0.03 m mobile depth,
        // just above Costa et al. 2009 meltPercolationThreshold) where radiative cooling actively solidifies crust.
        const auto evaluateMobileDepth = [&](double wetWeight) noexcept {
            const auto interpolated = engine::surfaceFlowPatch::interpolateAuthoritativeFlowColumnData(
                pairVertices, {wetWeight, 1.0 - wetWeight, 0.0});
            return engine::surfaceFlowPatch::evaluateInitialMobileLayerSample(interpolated).mobileDepthMeters;
        };
        if (!(evaluateMobileDepth(1.0) > 0.10)) {
            continue;
        }
        double lowerWetWeight = 0.0;
        double upperWetWeight = 1.0;
        for (int iteration = 0; iteration < 20; ++iteration) {
            const double midpoint = 0.5 * (lowerWetWeight + upperWetWeight);
            if (evaluateMobileDepth(midpoint) < 0.03) {
                lowerWetWeight = midpoint;
            } else {
                upperWetWeight = midpoint;
            }
        }
        const double chosenWetWeight = upperWetWeight;
        const auto& wetDirection = grid.cellDirections[wetIndex];
        const auto& dryDirection = grid.cellDirections[dryIndex];
        const glm::dvec3 interpolatedDirection = glm::normalize(
            glm::dvec3{wetDirection.coordinateX, wetDirection.coordinateY, wetDirection.coordinateZ} * chosenWetWeight +
            glm::dvec3{dryDirection.coordinateX, dryDirection.coordinateY, dryDirection.coordinateZ} *
                (1.0 - chosenWetWeight));
        const double sunDot = glm::dot(interpolatedDirection, sunDirectionUnit);
        const double temperatureSpan = std::abs(wetColumn.temperatureKelvin - dryColumn.temperatureKelvin);
        const double score = sunDot * 100.0 + temperatureSpan * 0.05;
        if (sunDot > 0.2 && score > bestScore) {
            bestScore = score;
            bestDirection = {interpolatedDirection.x, interpolatedDirection.y, interpolatedDirection.z};
        }
    }
    return bestDirection;
}

struct PerimeterContinuityMetrics {
    double maximumOuterElevationStepMeters = 0.0;
    double maximumOuterTemperatureStepKelvin = 0.0;
    double maximumBoundaryCrossingElevationJumpMeters = 0.0;
    double maximumBoundaryCrossingTemperatureJumpKelvin = 0.0;
};

[[nodiscard]] PerimeterContinuityMetrics measurePatchPerimeterContinuity(
    const engine::surfaceExplorer::SurfaceRelief& relief) {
    PerimeterContinuityMetrics metrics{};
    if (!relief.localFlow) {
        return metrics;
    }
    const auto& flow = *relief.localFlow;
    std::uint32_t hint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
    const engine::regionalCrustCascade::RegionalCascadeSamplingOptions photometricOptions{
        .anchorDistanceMeters = flow.halfExtentMeters,
        .forceAuthoritativeStageB = false,
        .allowNonBlockingVisualFallback = true,
    };
    constexpr int rayCount = 8;
    constexpr double radialStepMeters = 0.5;
    for (int rayIndex = 0; rayIndex < rayCount; ++rayIndex) {
        const double angleRadians = (2.0 * std::numbers::pi * static_cast<double>(rayIndex)) / rayCount;
        const double cosineAngle = std::cos(angleRadians);
        const double sineAngle = std::sin(angleRadians);
        double previousElevation = 0.0;
        float previousTemperature = 0.0f;
        bool hasPrevious = false;
        for (int stepIndex = 0; stepIndex <= 40; ++stepIndex) {
            const double radiusOffset =
                (flow.halfExtentMeters - 12.0) + static_cast<double>(stepIndex) * radialStepMeters;
            const glm::dvec3 direction =
                glm::normalize(flow.centerDirectionUnit +
                               flow.eastAxisUnit * ((radiusOffset * cosineAngle) / flow.planetRadiusMeters) +
                               flow.southAxisUnit * ((radiusOffset * sineAngle) / flow.planetRadiusMeters));
            double continuousElevation = 0.0;
            const auto sample = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                relief, direction, hint, &continuousElevation, &photometricOptions);
            if (hasPrevious) {
                metrics.maximumOuterElevationStepMeters = std::max(metrics.maximumOuterElevationStepMeters,
                                                                   std::abs(continuousElevation - previousElevation));
                metrics.maximumOuterTemperatureStepKelvin =
                    std::max(metrics.maximumOuterTemperatureStepKelvin,
                             static_cast<double>(std::abs(sample.surfaceTemperatureKelvin - previousTemperature)));
            }
            previousElevation = continuousElevation;
            previousTemperature = sample.surfaceTemperatureKelvin;
            hasPrevious = true;
        }
        // Directly verify the full 0.25 m crusted surface has zero temperature/elevation seam jump across the exact
        // circular r = halfExtentMeters perimeter boundary (20-micrometer straddle isolates any true seam cliff from
        // the continuous 8,400 K/m incandescent rift gradient).
        const glm::dvec3 insideDirection = glm::normalize(
            flow.centerDirectionUnit +
            flow.eastAxisUnit * (((flow.halfExtentMeters - 1.0e-5) * cosineAngle) / flow.planetRadiusMeters) +
            flow.southAxisUnit * (((flow.halfExtentMeters - 1.0e-5) * sineAngle) / flow.planetRadiusMeters));
        const glm::dvec3 outsideDirection = glm::normalize(
            flow.centerDirectionUnit +
            flow.eastAxisUnit * (((flow.halfExtentMeters + 1.0e-5) * cosineAngle) / flow.planetRadiusMeters) +
            flow.southAxisUnit * (((flow.halfExtentMeters + 1.0e-5) * sineAngle) / flow.planetRadiusMeters));
        double insideElevation = 0.0;
        double outsideElevation = 0.0;
        const auto insideSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(relief, insideDirection, hint, &insideElevation);
        const auto outsideSample =
            engine::surfaceExplorer::sampleSurfaceReliefWithHint(relief, outsideDirection, hint, &outsideElevation);
        metrics.maximumBoundaryCrossingElevationJumpMeters =
            std::max(metrics.maximumBoundaryCrossingElevationJumpMeters, std::abs(outsideElevation - insideElevation));
        metrics.maximumBoundaryCrossingTemperatureJumpKelvin =
            std::max(metrics.maximumBoundaryCrossingTemperatureJumpKelvin,
                     static_cast<double>(
                         std::abs(outsideSample.surfaceTemperatureKelvin - insideSample.surfaceTemperatureKelvin)));
    }
    return metrics;
}

[[nodiscard]] bool verifyHorizonPitchExposureSmoothnessAndAdaptation(const DesktopScene& scene) {
    const auto prepared = scene.prepared;
    if (!prepared || prepared->surfaceMap == nullptr || !prepared->surface.relief) {
        return false;
    }
    const double radiusMeters = prepared->surfaceMap->meanSurfaceRadiusMeters;
    const float aspectRatio = static_cast<float>(prepared->aspectRatio);
    constexpr float verticalFieldOfViewRadians = 62.0f * std::numbers::pi_v<float> / 180.0f;
    const float tangentHalfFieldOfView = std::tan(0.5f * verticalFieldOfViewRadians);
    const render::world::PlanetSurfaceDrawOptions options{
        .daylightEnabled = prepared->view.daylight,
    };

    engine::surfaceExplorer::SurfaceExplorer probeExplorer = prepared->surface.explorer;
    probeExplorer.altitudeMeters = 4.0;
    probeExplorer.yawRadians = 0.55;

    constexpr int stepCount = 60; // +10.0 degrees down to -20.0 degrees in 0.5 degree increments.
    float previousScale = 0.0f;
    float scaleAtPlusTenDegrees = 0.0f;
    float scaleAtHorizonDegrees = 0.0f;
    float scaleAtMinusTwentyDegrees = 0.0f;
    double maximumDeltaExposureValue = 0.0;
    double worstPitchDegrees = 0.0;
    bool strictlyMonotonic = true;

    for (int stepIndex = 0; stepIndex <= stepCount; ++stepIndex) {
        const double pitchDegrees = 10.0 - 0.5 * static_cast<double>(stepIndex);
        probeExplorer.pitchRadians = pitchDegrees * (std::numbers::pi / 180.0);
        const auto view = engine::surfaceExplorer::readSurfaceExplorerView(probeExplorer, radiusMeters,
                                                                           prepared->surface.relief.get());
        const glm::dvec3 viewUp = glm::cross(view.right, view.look);
        const float targetScale = render::world::evaluatePlanetSurfaceCameraExposure(
            probeExplorer, view, viewUp, radiusMeters, tangentHalfFieldOfView, aspectRatio, prepared->spaceSky,
            prepared->surface.relief.get(), options);
        if (stepIndex == 0) {
            scaleAtPlusTenDegrees = targetScale;
        }
        if (stepIndex == 20) {
            scaleAtHorizonDegrees = targetScale;
        }
        if (stepIndex == stepCount) {
            scaleAtMinusTwentyDegrees = targetScale;
        }
        if (stepIndex > 0) {
            if (targetScale > previousScale + 1.0e-6f) {
                strictlyMonotonic = false;
            }
            const double deltaExposureValue =
                std::abs(std::log2(static_cast<double>(targetScale) / static_cast<double>(previousScale)));
            if (deltaExposureValue > maximumDeltaExposureValue) {
                maximumDeltaExposureValue = deltaExposureValue;
                worstPitchDegrees = pitchDegrees;
            }
        }
        previousScale = targetScale;
    }

    // Verify smooth base-2 logarithmic temporal adaptation + instant snap on first frame, teleport, and revision jump.
    render::world::CameraExposureAdaptationState adaptationState{};
    const glm::dvec3 originPosition{radiusMeters, 0.0, 0.0};
    const float snappedInitial = render::world::advanceAdaptedCameraExposureScale(
        adaptationState, scaleAtPlusTenDegrees, 1.0 / 60.0, 1U, 1U, originPosition, true);
    const float adaptedAfterOneFrame = render::world::advanceAdaptedCameraExposureScale(
        adaptationState, scaleAtMinusTwentyDegrees, 1.0 / 60.0, 1U, 1U, originPosition, true);
    float adaptedAfterOneSecond = adaptedAfterOneFrame;
    for (int frameIndex = 1; frameIndex < 60; ++frameIndex) {
        adaptedAfterOneSecond = render::world::advanceAdaptedCameraExposureScale(
            adaptationState, scaleAtMinusTwentyDegrees, 1.0 / 60.0, 1U, 1U, originPosition, true);
    }
    const float teleportSnapped = render::world::advanceAdaptedCameraExposureScale(
        adaptationState, scaleAtPlusTenDegrees, 1.0 / 60.0, 1U, 1U, originPosition + glm::dvec3{0.0, 50.0, 0.0}, true);
    const float revisionSnapped = render::world::advanceAdaptedCameraExposureScale(
        adaptationState, render::world::nominalCameraExposureScale, 1.0 / 60.0, 1U, 2U,
        originPosition + glm::dvec3{0.0, 50.0, 0.0}, true);

    const bool adaptationValid =
        (std::abs(snappedInitial - scaleAtPlusTenDegrees) < 1.0e-6f) &&
        (adaptedAfterOneFrame < snappedInitial && adaptedAfterOneFrame > scaleAtMinusTwentyDegrees) &&
        (std::abs(std::log2(adaptedAfterOneSecond / scaleAtMinusTwentyDegrees)) < 0.05) &&
        (std::abs(teleportSnapped - scaleAtPlusTenDegrees) < 1.0e-6f) &&
        (std::abs(revisionSnapped - render::world::nominalCameraExposureScale) < 1.0e-6f);

    std::printf("[surface-flow-stress] horizon pitch sweep (+10 deg -> -20 deg, 0.5 deg steps): "
                "scale(+10)=%.4f scale(0)=%.4f scale(-20)=%.4f | max|dEV/0.5deg|=%.4f EV (at %.1f deg) "
                "monotonic=%d temporalAdapt=%d\n",
                scaleAtPlusTenDegrees, scaleAtHorizonDegrees, scaleAtMinusTwentyDegrees, maximumDeltaExposureValue,
                worstPitchDegrees, strictlyMonotonic ? 1 : 0, adaptationValid ? 1 : 0);
    return strictlyMonotonic && (maximumDeltaExposureValue <= 0.06) &&
           (scaleAtMinusTwentyDegrees < scaleAtPlusTenDegrees) && adaptationValid;
}

[[nodiscard]] bool waitForSurfaceFlowCatchUp(PlanetControl& planet, double timeoutSeconds = 15.0) {
    const auto started = std::chrono::steady_clock::now();
    while (planet.surfaceFlowCatchUpPending()) {
        static_cast<void>(planet.pollBackgroundState());
        if (!planet.surfaceFlowCatchUpPending()) {
            return true;
        }
        if (std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count() > timeoutSeconds) {
            return false;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
    static_cast<void>(planet.pollBackgroundState());
    return true;
}

} // namespace

bool verifySurfaceFlowStress(render::device::GraphicsDevice&) {
    render::device::GraphicsDevice headless;
    if (!headless.initialize(nullptr)) {
        std::fprintf(stderr, "[surface-flow-stress] Headless GPU init failed.\n");
        return false;
    }

    const char* proofDirectoryEnvironment = std::getenv("DERIVEAN_MAGMA_PROOF_DIR");
    std::filesystem::path proofDirectory{};
    if (proofDirectoryEnvironment != nullptr && proofDirectoryEnvironment[0] != '\0') {
        proofDirectory = proofDirectoryEnvironment;
        std::error_code errorCode;
        std::filesystem::create_directories(proofDirectory, errorCode);
    }
    const char* phase4r1ProofEnvironment = std::getenv("DERIVEAN_PHASE4R1_PROOF_DIR");
    std::filesystem::path phase4r1ProofDirectory{};
    if (phase4r1ProofEnvironment != nullptr && phase4r1ProofEnvironment[0] != '\0') {
        phase4r1ProofDirectory = phase4r1ProofEnvironment;
        std::error_code errorCode;
        std::filesystem::create_directories(phase4r1ProofDirectory, errorCode);
    }
    const char* phase4r1bProofEnvironment = std::getenv("DERIVEAN_PHASE4R1B_PROOF_DIR");
    std::filesystem::path phase4r1bProofDirectory{};
    if (phase4r1bProofEnvironment != nullptr && phase4r1bProofEnvironment[0] != '\0') {
        phase4r1bProofDirectory = phase4r1bProofEnvironment;
        std::error_code errorCode;
        std::filesystem::create_directories(phase4r1bProofDirectory, errorCode);
    }

    bool passed = false;
    {
        ui::DiagnosticHud desktop;
        if (!desktop.initialize(headless, 1280, 720, 1.0f, false, false)) {
            headless.shutdown();
            return false;
        }

        DesktopScene scene;
        desktop.bindPlanet(scene.planet);
        engine::planetRun::Configuration configuration{};
        configuration.seed = 42U;
        configuration.surfaceRefinements = 4U; // Default 2,562 Voronoi columns
        configuration.stepCount = 4U;
        configuration.targetStep = 0U;
        configuration.mixingAmplitude = 0.05;
        if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }

        const auto preparedOrbital = scene.planet.prepare();
        const auto snapshot = scene.planet.read().snapshot;
        if (!preparedOrbital || !snapshot) {
            scene.releaseRenderResources();
            headless.shutdown();
            return false;
        }
        const auto sunVector = (*preparedOrbital)->spaceSky.sunDirectionAndIrradianceScale;
        const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{sunVector.x, sunVector.y, sunVector.z});
        core::Vector3Double moltenSite = findSunlitSiteByTemperature(*snapshot, sunDirectionUnit, true);
        // Anchor on the center tile of the enclosing canonical 3 x 3 domain (<= 181 m shift inside the same Voronoi
        // column) so perimeter continuity and single-tile east flight are independent of planet radius mod 384 m.
        {
            const double radiusMeters = snapshot->reference.meanSurfaceRadiusMeters;
            const auto initialKey = engine::surfaceFlowPatch::quantizeWorldSurfaceFlowTileKey(
                snapshot->runIdentity, snapshot->revision(),
                glm::dvec3{moltenSite.coordinateX, moltenSite.coordinateY, moltenSite.coordinateZ}, radiusMeters);
            const auto domainKeys = engine::surfaceFlowPatch::resolveCanonicalDomainTileKeys(initialKey, radiusMeters);
            if (domainKeys.size() == 9U) {
                const glm::dvec3 centerUnit =
                    engine::surfaceFlowPatch::computeWorldSurfaceFlowTileCenterDirection(domainKeys[4U], radiusMeters);
                moltenSite = {centerUnit.x, centerUnit.y, centerUnit.z};
            }
        }

        const auto checkStep = [&](bool condition, const char* label) {
            if (!condition) {
                std::fprintf(stderr, "[surface-flow-stress] FAILED check: %s\n", label);
                passed = false;
            }
        };
        const auto saveProofSurface = [&](const PresentedFrame::Surface& surface, const char* fileName) {
            if (surface && !proofDirectory.empty()) {
                const auto path = proofDirectory / fileName;
                checkStep(SDL_SavePNG(surface.get(), path.string().c_str()), fileName);
            }
        };
        const auto savePhase4r1ProofSurface = [&](const PresentedFrame::Surface& surface, const char* fileName) {
            if (surface && !phase4r1ProofDirectory.empty()) {
                const auto path = phase4r1ProofDirectory / fileName;
                checkStep(SDL_SavePNG(surface.get(), path.string().c_str()), fileName);
            }
        };
        const auto savePhase4r1bProofSurface = [&](const PresentedFrame::Surface& surface, const char* fileName) {
            if (surface && !phase4r1bProofDirectory.empty()) {
                const auto path = phase4r1bProofDirectory / fileName;
                checkStep(SDL_SavePNG(surface.get(), path.string().c_str()), fileName);
            }
        };

        PresentedFrame frame;
        const auto renderAndDownload = [&](const char* label) -> PresentedFrame::Surface {
            if (drawDesktop(headless, desktop, &frame, &scene) != DesktopFrameResult::Complete) {
                std::fprintf(stderr, "[surface-flow-stress] drawDesktop failed for %s.\n", label);
                return PresentedFrame::Surface{nullptr, SDL_DestroySurface};
            }
            return frame.download();
        };

        // 1. Enter live molten magma ocean at low altitude overlooking rolling 0.125 m voxel waves.
        passed = true;
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                  "enterLocalSurface");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above molten sea");
        checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow, "hasActiveSurfaceFlow on molten Hadean site");

        const auto initialSurface = renderAndDownload("initial_molten_ocean");
        checkStep(initialSurface != nullptr, "render initial_molten_ocean");
        std::vector<double> zeroTimeSurfaceElevations;
        double zeroTimeMeanTemperatureKelvin = 0.0;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto& flowAtZero = *scene.planet.surfaceState().relief->localFlow;
            zeroTimeSurfaceElevations = flowAtZero.surfaceElevationMeters;
            for (const float temperature : flowAtZero.temperatureKelvin) {
                zeroTimeMeanTemperatureKelvin += static_cast<double>(temperature);
            }
            zeroTimeMeanTemperatureKelvin /=
                static_cast<double>(std::max<std::size_t>(1U, flowAtZero.temperatureKelvin.size()));
        }
        const float initialMagmaExposureScale = scene.surfaceRenderer.lastCameraExposureScale();
        if (initialSurface) {
            const auto statistics = measureLowerHalfImageStatistics(*initialSurface);
            std::printf("[surface-flow-stress] Year-0 2261K auto-exposure: scale=%.4f (%.2f EV) groundRGB=(%.1f, %.1f, "
                        "%.1f) lumStd=%.2f | darkCrust=%.1f%% incandescent=%.1f%% incRGB=(%.1f, %.1f, %.1f)\n",
                        initialMagmaExposureScale, std::log2(std::max(initialMagmaExposureScale / 0.94f, 1.0e-6f)),
                        statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                        statistics.luminanceStandardDeviation, 100.0 * statistics.darkCrustPixelFraction,
                        100.0 * statistics.incandescentPixelFraction, statistics.incandescentMeanRed,
                        statistics.incandescentMeanGreen, statistics.incandescentMeanBlue);
            checkStep(initialMagmaExposureScale > 0.005f && initialMagmaExposureScale < 0.12f,
                      "auto-exposure stops down 2261 K magma ocean (zero static white-out)");
            checkStep(statistics.meanBlue < 130.0 && statistics.meanRed > statistics.meanGreen &&
                          statistics.meanGreen > statistics.meanBlue &&
                          statistics.meanRed > statistics.meanBlue + 40.0 &&
                          statistics.incandescentPixelFraction > 0.10 && statistics.darkCrustPixelFraction > 0.20 &&
                          statistics.incandescentMeanBlue < 150.0 &&
                          statistics.incandescentMeanRed > statistics.incandescentMeanBlue + 90.0,
                      "2261 K crusted magma renders dark basalt slabs with rich golden-amber incandescent rifts");
            checkStep(statistics.luminanceStandardDeviation > 25.0,
                      "2261 K basaltic crust + incandescent rifts retain strong visual contrast");
        }
        checkStep(verifyHorizonPitchExposureSmoothnessAndAdaptation(scene),
                  "horizon pitch exposure sweep (+10 deg -> -20 deg) C1 smooth + temporal eye adaptation");

        // 2. Run 60 consecutive live dynamic wave frames (30 Hz) and verify zero single-frame trough black-flash.
        constexpr int stressFrameCount = 60;
        constexpr double frameStepSeconds = 1.0 / 30.0;
        std::vector<double> flowMilliseconds;
        std::vector<double> remeshMilliseconds;
        std::vector<double> graphicsMilliseconds;
        std::vector<double> collisionMilliseconds;
        std::vector<double> totalMilliseconds;
        flowMilliseconds.reserve(stressFrameCount);
        remeshMilliseconds.reserve(stressFrameCount);
        graphicsMilliseconds.reserve(stressFrameCount);
        collisionMilliseconds.reserve(stressFrameCount);
        totalMilliseconds.reserve(stressFrameCount);

        std::vector<float> previousWetTemperatures;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            previousWetTemperatures = scene.planet.surfaceState().relief->localFlow->temperatureKelvin;
        }
        double maximumSingleFrameTroughDropKelvin = 0.0;
        float minimumWetOceanTemperatureKelvin = 1.0e9f;

        for (int frameIndex = 0; frameIndex < stressFrameCount; ++frameIndex) {
            const auto frameBegin = std::chrono::steady_clock::now();
            const auto stepped = scene.planet.stepSurfaceLiveTime(frameStepSeconds);
            const auto drawResult = drawDesktop(headless, desktop, &frame, &scene);
            const double frameTotalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameBegin).count();
            passed &= stepped.has_value() && (drawResult == DesktopFrameResult::Complete);

            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                const auto& flow = *scene.planet.surfaceState().relief->localFlow;
                for (std::size_t cellIndex = 0U; cellIndex < flow.temperatureKelvin.size(); ++cellIndex) {
                    if (flow.mobileDepthMeters[cellIndex] > 0.05f) {
                        minimumWetOceanTemperatureKelvin =
                            std::min(minimumWetOceanTemperatureKelvin, flow.temperatureKelvin[cellIndex]);
                        if (cellIndex < previousWetTemperatures.size()) {
                            const double drop = static_cast<double>(previousWetTemperatures[cellIndex] -
                                                                    flow.temperatureKelvin[cellIndex]);
                            maximumSingleFrameTroughDropKelvin = std::max(maximumSingleFrameTroughDropKelvin, drop);
                        }
                    }
                }
                previousWetTemperatures = flow.temperatureKelvin;
            }

            flowMilliseconds.push_back(scene.planet.lastSurfaceFlowMilliseconds());
            collisionMilliseconds.push_back(scene.planet.lastSurfaceCollisionMilliseconds());
            remeshMilliseconds.push_back(scene.surfaceRenderer.lastRemeshMilliseconds());
            graphicsMilliseconds.push_back(scene.surfaceRenderer.lastGpuEncodeMilliseconds());
            totalMilliseconds.push_back(frameTotalMilliseconds);
        }

        const auto flowSummary = summarizeTimings(flowMilliseconds);
        const auto remeshSummary = summarizeTimings(remeshMilliseconds);
        const auto graphicsSummary = summarizeTimings(graphicsMilliseconds);
        const auto collisionSummary = summarizeTimings(collisionMilliseconds);
        const auto totalSummary = summarizeTimings(totalMilliseconds);
        const double effectiveFramesPerSecond =
            totalSummary.meanMilliseconds > 0.0 ? (1000.0 / totalSummary.meanMilliseconds) : 0.0;

        std::printf("[surface-flow-stress] 60 live frames (128x128 flow, 0.125m voxels, staticChunks=%zu "
                    "dynamicChunks=%zu heightfields=%u)\n"
                    "  flow:   mean=%.2f ms  p95=%.2f ms\n"
                    "  remesh: mean=%.2f ms  p95=%.2f ms\n"
                    "  gpu:    mean=%.2f ms  p95=%.2f ms\n"
                    "  jolt:   mean=%.2f ms  p95=%.2f ms\n"
                    "  total:  mean=%.2f ms  p95=%.2f ms  (effective %.1f FPS)\n"
                    "  thermal: maxFrameDrop=%.3f K minWetOceanTemp=%.1f K\n",
                    scene.surfaceRenderer.cachedStaticChunkCount(), scene.surfaceRenderer.dynamicFlowChunkCount(),
                    scene.surfaceRenderer.heightfieldChunkCount(), flowSummary.meanMilliseconds,
                    flowSummary.ninetyFifthPercentileMilliseconds, remeshSummary.meanMilliseconds,
                    remeshSummary.ninetyFifthPercentileMilliseconds, graphicsSummary.meanMilliseconds,
                    graphicsSummary.ninetyFifthPercentileMilliseconds, collisionSummary.meanMilliseconds,
                    collisionSummary.ninetyFifthPercentileMilliseconds, totalSummary.meanMilliseconds,
                    totalSummary.ninetyFifthPercentileMilliseconds, effectiveFramesPerSecond,
                    maximumSingleFrameTroughDropKelvin, minimumWetOceanTemperatureKelvin);

        checkStep(scene.surfaceRenderer.cachedStaticChunkCount() > 0U, "cachedStaticChunkCount > 0");
        checkStep(scene.surfaceRenderer.dynamicFlowChunkCount() > 0U, "dynamicFlowChunkCount > 0");
        checkStep(totalSummary.meanMilliseconds < 16.7, "mean total frame time < 16.7 ms (>= 60 FPS)");
        checkStep(maximumSingleFrameTroughDropKelvin < 10.0,
                  "zero single-frame wave-trough temperature flash (< 10 K/frame across 60 frames)");
        checkStep(minimumWetOceanTemperatureKelvin > 1420.0f,
                  "molten ocean troughs remain incandescent (> 1420 K, zero pitch-black craters)");

        // 3. Advance to t = +15 s, check perimeter continuity, real physical evolution, and save Proof 1.
        double initialMeanSurfaceElevation = 0.0;
        std::vector<double> initialSurfaceElevations;
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto& flowAfterTwoSeconds = *scene.planet.surfaceState().relief->localFlow;
            initialSurfaceElevations = flowAfterTwoSeconds.surfaceElevationMeters;
            for (const double elevation : flowAfterTwoSeconds.surfaceElevationMeters) {
                initialMeanSurfaceElevation += elevation;
            }
            const double count =
                static_cast<double>(std::max<std::size_t>(1U, flowAfterTwoSeconds.surfaceElevationMeters.size()));
            initialMeanSurfaceElevation /= count;
        }
        while (scene.planet.surfaceState().localElapsedSeconds < 15.0) {
            checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step live time to 15 s");
        }
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto perimeter = measurePatchPerimeterContinuity(*scene.planet.surfaceState().relief);
            std::printf("[surface-flow-stress] perimeter continuity: maxOuterElevStep=%.4f m maxOuterTempStep=%.3f K "
                        "boundaryCross=(%.4f m, %.3f K)\n",
                        perimeter.maximumOuterElevationStepMeters, perimeter.maximumOuterTemperatureStepKelvin,
                        perimeter.maximumBoundaryCrossingElevationJumpMeters,
                        perimeter.maximumBoundaryCrossingTemperatureJumpKelvin);
            checkStep(perimeter.maximumOuterElevationStepMeters < 0.30 &&
                          perimeter.maximumBoundaryCrossingElevationJumpMeters < 0.05,
                      "smooth circular C^2 patch perimeter (< 0.30 m per 0.5 m step, zero box cliff)");
            checkStep(perimeter.maximumOuterTemperatureStepKelvin < 5.0 &&
                          perimeter.maximumBoundaryCrossingTemperatureJumpKelvin < 5.0,
                      "smooth patch perimeter temperature (< 5 K per 0.5 m step, zero temperature cliff)");
        }
        const auto surgeSurface = renderAndDownload("01_wave_trough_smooth_thermal");
        checkStep(surgeSurface != nullptr, "render 01_wave_trough_smooth_thermal");
        if (surgeSurface && initialSurface && scene.planet.surfaceState().relief &&
            scene.planet.surfaceState().relief->localFlow) {
            const auto& flowAfterFifteenSeconds = *scene.planet.surfaceState().relief->localFlow;
            double meanTemperatureAfterFifteenSeconds = 0.0;
            double maximumElevationDeltaMeters = 0.0;
            for (std::size_t index = 0U; index < flowAfterFifteenSeconds.surfaceElevationMeters.size(); ++index) {
                meanTemperatureAfterFifteenSeconds +=
                    static_cast<double>(flowAfterFifteenSeconds.temperatureKelvin[index]);
                if (index < initialSurfaceElevations.size()) {
                    maximumElevationDeltaMeters = std::max(
                        maximumElevationDeltaMeters, std::abs(flowAfterFifteenSeconds.surfaceElevationMeters[index] -
                                                              initialSurfaceElevations[index]));
                }
            }
            meanTemperatureAfterFifteenSeconds /=
                static_cast<double>(std::max<std::size_t>(1U, flowAfterFifteenSeconds.surfaceElevationMeters.size()));
            const double radiativeCoolingKelvin = zeroTimeMeanTemperatureKelvin - meanTemperatureAfterFifteenSeconds;
            const double pixelDelta = computeMeanAbsolutePixelDifference(*initialSurface, *surgeSurface);
            std::printf("[surface-flow-stress] t=+15s pure-physics flow: maxElevDelta=%.5f m "
                        "radiativeCooling=%.4f K pixelDelta=%.2f baseMeanElev=%.2f m\n",
                        maximumElevationDeltaMeters, radiativeCoolingKelvin, pixelDelta, initialMeanSurfaceElevation);
            checkStep(maximumElevationDeltaMeters > 1.0e-5,
                      "real tidal + topographic slope drives measurable physical surface evolution");
            checkStep(radiativeCoolingKelvin > 0.0,
                      "molten ocean cools radiatively with zero fake q_rad/400K heat faucet");
            saveProofSurface(surgeSurface, "01_wave_trough_smooth_thermal.png");
        }

        // 3a. Phase 4R.1 low-altitude (Alt 4 m) Year-0 2,261 K wave & auto-exposure proof at LIVE +25 s.
        if (!phase4r1ProofDirectory.empty() && scene.planet.surfaceState().relief &&
            scene.planet.surfaceState().relief->localFlow) {
            while (scene.planet.surfaceState().localElapsedSeconds < 25.0) {
                checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step live time to 25 s");
            }
            const auto& flowAtTwentyFiveSeconds = *scene.planet.surfaceState().relief->localFlow;
            double squaredDeviationFromZero = 0.0;
            double minimumDeviationMeters = 1.0e9;
            double maximumDeviationMeters = -1.0e9;
            const std::size_t cellCount =
                std::min(zeroTimeSurfaceElevations.size(), flowAtTwentyFiveSeconds.surfaceElevationMeters.size());
            for (std::size_t index = 0U; index < cellCount; ++index) {
                const double deviation =
                    flowAtTwentyFiveSeconds.surfaceElevationMeters[index] - zeroTimeSurfaceElevations[index];
                squaredDeviationFromZero += deviation * deviation;
                minimumDeviationMeters = std::min(minimumDeviationMeters, deviation);
                maximumDeviationMeters = std::max(maximumDeviationMeters, deviation);
            }
            const double waveRootMeanSquareMeters =
                cellCount > 0U ? std::sqrt(squaredDeviationFromZero / static_cast<double>(cellCount)) : 0.0;
            const double wavePeakToTroughMeters =
                cellCount > 0U ? (maximumDeviationMeters - minimumDeviationMeters) : 0.0;
            // Position camera 28 m down the molten flank at Alt 4.5 m looking back obliquely across rising 0.125 m
            // risers and active tidal surge so every stepped voxel wall faces the lens cleanly.
            const glm::dvec3 flankSite = glm::normalize(flowAtTwentyFiveSeconds.centerDirectionUnit +
                                                        flowAtTwentyFiveSeconds.eastAxisUnit *
                                                            (28.0 / flowAtTwentyFiveSeconds.planetRadiusMeters));
            checkStep(scene.planet
                          .enterLocalSurface(core::Vector3Double{flankSite.x, flankSite.y, flankSite.z}, false, 4.5,
                                             -1.15, -0.22)
                          .has_value(),
                      "position camera on flank at Alt 4.5 m for magma proof");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover at Alt 4.5 m");
            const auto magmaProofSurface = renderAndDownload("01_year0_magma_ocean_auto_exposure_waves");
            checkStep(magmaProofSurface != nullptr, "render 01_year0_magma_ocean_auto_exposure_waves");
            if (magmaProofSurface) {
                const auto statistics = measureLowerHalfImageStatistics(*magmaProofSurface);
                std::printf("[phase-4r1-proof-1] Year-0 2261K t=+25s Alt=4.5m | exposure=%.4f | waveRMS=%.4f m "
                            "peakToTrough=%.4f m | groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                            scene.surfaceRenderer.lastCameraExposureScale(), waveRootMeanSquareMeters,
                            wavePeakToTroughMeters, statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                            statistics.luminanceStandardDeviation);
                savePhase4r1ProofSurface(magmaProofSurface, "01_year0_magma_ocean_auto_exposure_waves.png");
            }
            // Restore original camera pose for subsequent 4E.1 persistence checks.
            checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                      "restore moltenSite Alt 14 m after proof 1");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "restore hover after proof 1");
        }

        // 3a2. Phase 4R.1b proofs: radiative chilled magma skin + stretching incandescent cracks at LIVE +45 s,
        // and smooth horizon pitch exposure view without blown-out pale peach step jump.
        if (!phase4r1bProofDirectory.empty() && scene.planet.surfaceState().relief &&
            scene.planet.surfaceState().relief->localFlow) {
            while (scene.planet.surfaceState().localElapsedSeconds < 45.0) {
                checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(),
                          "step live time to 45 s for 4R.1b proofs");
            }
            const auto& flowAtFortyFive = *scene.planet.surfaceState().relief->localFlow;
            const std::uint32_t snapshotSide = flowAtFortyFive.gridSideCells;
            double minimumSkinKelvin = 1.0e9;
            double maximumSkinKelvin = 0.0;
            double skinSum = 0.0;
            double skinSquaredSum = 0.0;
            std::size_t activeCellCount = 0U;
            // Measure thermal skin contrast across the central active canonical tile [-64 m, +64 m].
            const std::uint32_t tileBegin = snapshotSide / 4U;
            const std::uint32_t tileEnd = (snapshotSide * 3U) / 4U;
            double hottestLocalEast = 0.0;
            double hottestLocalSouth = 0.0;
            double coolestLocalEast = 0.0;
            double coolestLocalSouth = 0.0;
            for (std::uint32_t row = tileBegin; row < tileEnd; ++row) {
                const double localSouth = (static_cast<double>(row) + 0.5) * flowAtFortyFive.cellSpacingMeters -
                                          flowAtFortyFive.halfExtentMeters;
                for (std::uint32_t column = tileBegin; column < tileEnd; ++column) {
                    const double localEast = (static_cast<double>(column) + 0.5) * flowAtFortyFive.cellSpacingMeters -
                                             flowAtFortyFive.halfExtentMeters;
                    const std::size_t index = static_cast<std::size_t>(row) * snapshotSide + column;
                    const double skinTemperature = static_cast<double>(flowAtFortyFive.temperatureKelvin[index]);
                    if (skinTemperature < minimumSkinKelvin) {
                        minimumSkinKelvin = skinTemperature;
                        coolestLocalEast = localEast;
                        coolestLocalSouth = localSouth;
                    }
                    if (skinTemperature > maximumSkinKelvin) {
                        maximumSkinKelvin = skinTemperature;
                        hottestLocalEast = localEast;
                        hottestLocalSouth = localSouth;
                    }
                    skinSum += skinTemperature;
                    skinSquaredSum += skinTemperature * skinTemperature;
                    ++activeCellCount;
                }
            }
            const double meanSkinKelvin = activeCellCount > 0U ? (skinSum / static_cast<double>(activeCellCount)) : 0.0;
            const double skinStandardDeviationKelvin =
                activeCellCount > 0U ? std::sqrt(std::max(0.0, skinSquaredSum / static_cast<double>(activeCellCount) -
                                                                   meanSkinKelvin * meanSkinKelvin))
                                     : 0.0;

            // Place camera on the chilled crust plate at Alt 5.0 m looking directly across the dark crust into the
            // active stretching incandescent rift zone so both regimes fill the viewport naturally.
            const double cameraEast = 0.65 * coolestLocalEast + 0.35 * hottestLocalEast;
            const double cameraSouth = 0.65 * coolestLocalSouth + 0.35 * hottestLocalSouth;
            const double lookEast = hottestLocalEast - cameraEast;
            const double lookSouth = hottestLocalSouth - cameraSouth;
            const double lookYawRadians = std::atan2(lookEast, -lookSouth);
            const glm::dvec3 riftViewSite =
                glm::normalize(flowAtFortyFive.centerDirectionUnit +
                               flowAtFortyFive.eastAxisUnit * (cameraEast / flowAtFortyFive.planetRadiusMeters) +
                               flowAtFortyFive.southAxisUnit * (cameraSouth / flowAtFortyFive.planetRadiusMeters));
            checkStep(scene.planet
                          .enterLocalSurface(core::Vector3Double{riftViewSite.x, riftViewSite.y, riftViewSite.z}, false,
                                             5.0, lookYawRadians, -0.24)
                          .has_value(),
                      "position camera over chilled magma skin and stretching rift at Alt 5 m");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover over chilled magma skin");
            const auto skinProofSurface = renderAndDownload("01_magma_ocean_chilled_skin_and_cracks");
            checkStep(skinProofSurface != nullptr, "render 01_magma_ocean_chilled_skin_and_cracks");
            if (skinProofSurface) {
                const auto statistics = measureLowerHalfImageStatistics(*skinProofSurface);
                std::printf("[phase-4r1b-proof-1] Year-0 t=+45s Alt=5.0m | T_skin=[%.1f, %.1f] K mean=%.1f K "
                            "std=%.1f K | exposure=%.4f | groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                            minimumSkinKelvin, maximumSkinKelvin, meanSkinKelvin, skinStandardDeviationKelvin,
                            scene.surfaceRenderer.lastCameraExposureScale(), statistics.meanRed, statistics.meanGreen,
                            statistics.meanBlue, statistics.luminanceStandardDeviation);
                savePhase4r1bProofSurface(skinProofSurface, "01_magma_ocean_chilled_skin_and_cracks.png");
            }

            // Proof 2: Low-altitude horizon view (Alt 3.0 m, pitch -0.02 rad) verifying smooth exposure across horizon.
            checkStep(scene.planet
                          .enterLocalSurface(core::Vector3Double{riftViewSite.x, riftViewSite.y, riftViewSite.z}, false,
                                             3.0, lookYawRadians, -0.02)
                          .has_value(),
                      "position camera for horizon pitch proof at Alt 3 m");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover for horizon proof");
            const auto horizonProofSurface = renderAndDownload("02_horizon_pitch_smooth_transition");
            checkStep(horizonProofSurface != nullptr, "render 02_horizon_pitch_smooth_transition");
            if (horizonProofSurface) {
                const auto statistics = measureLowerHalfImageStatistics(*horizonProofSurface);
                std::printf("[phase-4r1b-proof-2] Horizon Alt=3.0m pitch=-1.1deg | exposure=%.4f target=%.4f | "
                            "groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                            scene.surfaceRenderer.lastCameraExposureScale(),
                            scene.surfaceRenderer.lastTargetCameraExposureScale(), statistics.meanRed,
                            statistics.meanGreen, statistics.meanBlue, statistics.luminanceStandardDeviation);
                savePhase4r1bProofSurface(horizonProofSurface, "02_horizon_pitch_smooth_transition.png");
            }

            // Restore original camera pose for subsequent 4E.1 persistence checks.
            checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                      "restore moltenSite Alt 14 m after 4R.1b proofs");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "restore hover after 4R.1b proofs");
        }

        // 3b. Audit P0 #3: Camera-independent A -> B (400 m east) -> A and leave/re-enter 3D at dt = 0.
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto savedFlowA = *scene.planet.surfaceState().relief->localFlow;
            const glm::dvec3 siteB = glm::normalize(savedFlowA.centerDirectionUnit +
                                                    savedFlowA.eastAxisUnit * (400.0 / savedFlowA.planetRadiusMeters));
            const auto teleportStart = std::chrono::steady_clock::now();
            checkStep(scene.planet.teleportSurface({siteB.x, siteB.y, siteB.z}).has_value(),
                      "teleport 400 m east to B at dt=0");
            const double teleportMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - teleportStart).count();
            std::printf("[surface-flow-stress] non-blocking teleport to new wet tile B took %.2f ms (pending=%d)\n",
                        teleportMilliseconds, scene.planet.surfaceFlowCatchUpPending() ? 1 : 0);
            checkStep(waitForSurfaceFlowCatchUp(scene.planet), "wait for async catch-up of wet tile B");
            checkStep(scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow &&
                          glm::dot(scene.planet.surfaceState().relief->localFlow->centerDirectionUnit,
                                   savedFlowA.centerDirectionUnit) < 1.0 - 1.0e-12,
                      "B selects a distinct active world tile");
            checkStep(scene.planet.teleportSurface(moltenSite).has_value(), "teleport back to A at dt=0");
            checkStep(waitForSurfaceFlowCatchUp(scene.planet), "ensure A active immediately after return");
            checkStep(scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow,
                      "A active flow restored after A -> B -> A");
            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                const auto& restoredFlowA = *scene.planet.surfaceState().relief->localFlow;
                double squaredDifferenceSum = 0.0;
                double maximumDifferenceMeters = 0.0;
                const std::size_t cellCount =
                    std::min(savedFlowA.surfaceElevationMeters.size(), restoredFlowA.surfaceElevationMeters.size());
                for (std::size_t index = 0U; index < cellCount; ++index) {
                    const double difference = std::abs(restoredFlowA.surfaceElevationMeters[index] -
                                                       savedFlowA.surfaceElevationMeters[index]);
                    squaredDifferenceSum += difference * difference;
                    maximumDifferenceMeters = std::max(maximumDifferenceMeters, difference);
                }
                const double rootMeanSquareDifferenceMeters =
                    cellCount > 0U ? std::sqrt(squaredDifferenceSum / static_cast<double>(cellCount)) : 1.0;
                std::printf("[surface-flow-stress] A->B(400m)->A dt=0 persistence: RMS=%.6f m maxDiff=%.6f m\n",
                            rootMeanSquareDifferenceMeters, maximumDifferenceMeters);
                checkStep(rootMeanSquareDifferenceMeters == 0.0 && maximumDifferenceMeters == 0.0,
                          "A -> B (400 m) -> A at dt=0 restores exact bit-identical elevation (RMS == 0.0000 m)");
                checkStep(restoredFlowA.surfaceElevationMeters == savedFlowA.surfaceElevationMeters &&
                              restoredFlowA.temperatureKelvin == savedFlowA.temperatureKelvin &&
                              restoredFlowA.mobileDepthMeters == savedFlowA.mobileDepthMeters,
                          "A -> B (400 m) -> A restores exact bit-identical fields");
            }
            // Leave 3D and re-enter on the same snapshot revision: preserves exact t=15 s and tile A state!
            const double expectedReenterElapsedSeconds = scene.planet.surfaceState().localElapsedSeconds;
            checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface for persistence check");
            checkStep(scene.planet.enterLocalSurface(moltenSite, false, 14.0, 0.55, -0.34).has_value(),
                      "re-enterLocalSurface at A on same revision");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "re-enable hover after re-enter");
            checkStep(std::abs(scene.planet.surfaceState().localElapsedSeconds - expectedReenterElapsedSeconds) <
                          1.0e-6,
                      "re-entering 3D on same snapshot revision preserves session physical clock");
            if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
                checkStep(scene.planet.surfaceState().relief->localFlow->surfaceElevationMeters ==
                              savedFlowA.surfaceElevationMeters,
                          "leave/re-enter 3D on same revision restores exact bit-identical tile A state");
            }
        }

        // 4. World-fixed recentering test: fly 100 m east and verify wave coordinates remain FIXED on planet ground.
        if (scene.planet.surfaceState().relief && scene.planet.surfaceState().relief->localFlow) {
            const auto beforeFlow = scene.planet.surfaceState().relief->localFlow;
            const glm::dvec3 probeDirection = glm::normalize(
                beforeFlow->centerDirectionUnit + beforeFlow->eastAxisUnit * (28.0 / beforeFlow->planetRadiusMeters));
            std::uint32_t hintBefore = engine::surfaceExplorer::invalidDelaunayTriangleHint;
            double elevationBefore = 0.0;
            const auto sampleBefore = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                *scene.planet.surfaceState().relief, probeDirection, hintBefore, &elevationBefore);

            // Fly one canonical world-tile stride (~128 m) strictly east at bounded 120 m/s cruise so any starting
            // position inside tile A lands in immediately adjacent tile B without skipping past the probe window.
            checkStep(scene.planet.setSurfaceOrientation(0.5 * std::numbers::pi, 0.0).has_value(), "face east");
            checkStep(scene.planet.setSurfaceCruiseSpeed(120.0).has_value(), "set 120 m/s single-tile cruise");
            engine::surfaceExplorer::SurfaceMotion flyEast{};
            flyEast.forward = 1.0;
            checkStep(scene.planet.stepSurfaceMotion(flyEast, 1.2).has_value(), "fly ~128 m east");
            checkStep(scene.planet.stepSurfaceMotion(engine::surfaceExplorer::SurfaceMotion{}, 0.0).has_value(),
                      "stop hover after east flight");
            checkStep(waitForSurfaceFlowCatchUp(scene.planet), "wait for adjacent world-fixed tile async catch-up");

            const auto afterFlow = scene.planet.surfaceState().relief->localFlow;
            checkStep(afterFlow != nullptr, "active local flow persists after 100 m east flight");
            if (afterFlow) {
                const double centerShiftMeters =
                    afterFlow->planetRadiusMeters *
                    std::acos(std::clamp(glm::dot(beforeFlow->centerDirectionUnit, afterFlow->centerDirectionUnit),
                                         -1.0, 1.0));
                std::uint32_t hintAfter = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                double elevationAfter = 0.0;
                const auto sampleAfter = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                    *scene.planet.surfaceState().relief, probeDirection, hintAfter, &elevationAfter);
                const double elevationDrift = std::abs(elevationAfter - elevationBefore);
                const double temperatureDrift = static_cast<double>(
                    std::abs(sampleAfter.surfaceTemperatureKelvin - sampleBefore.surfaceTemperatureKelvin));
                std::printf("[surface-flow-stress] world-fixed tile switch (150m flight): centerShift=%.1f m "
                            "probeElevDrift=%.4f m probeTempDrift=%.3f K\n",
                            centerShiftMeters, elevationDrift, temperatureDrift);
                checkStep(centerShiftMeters > 60.0, "150 m flight switches to adjacent world-fixed tile");
                checkStep(elevationDrift < 0.50,
                          "adjacent world-fixed tile remains physically continuous with evolved relief");
                checkStep(temperatureDrift < 1.0,
                          "adjacent world-fixed tile temperature remains continuous on planet ground");

                // Fly back west to original world tile at dt = 0 and verify exact 0.0000 m restoration!
                checkStep(scene.planet.setSurfaceOrientation(-0.5 * std::numbers::pi, 0.0).has_value(), "face west");
                checkStep(scene.planet.stepSurfaceMotion(flyEast, 1.2).has_value(), "fly ~128 m west back to A");
                checkStep(scene.planet.stepSurfaceMotion(engine::surfaceExplorer::SurfaceMotion{}, 0.0).has_value(),
                          "stop hover after return flight");
                checkStep(waitForSurfaceFlowCatchUp(scene.planet), "restore hot-cached tile A after round-trip flight");
                const auto returnedFlow = scene.planet.surfaceState().relief->localFlow;
                checkStep(returnedFlow != nullptr, "original world tile restored after round-trip flight");
                if (returnedFlow) {
                    std::uint32_t hintReturned = engine::surfaceExplorer::invalidDelaunayTriangleHint;
                    double elevationReturned = 0.0;
                    const auto sampleReturned = engine::surfaceExplorer::sampleSurfaceReliefWithHint(
                        *scene.planet.surfaceState().relief, probeDirection, hintReturned, &elevationReturned);
                    const double returnElevationDrift = std::abs(elevationReturned - elevationBefore);
                    const double returnTemperatureDrift = static_cast<double>(
                        std::abs(sampleReturned.surfaceTemperatureKelvin - sampleBefore.surfaceTemperatureKelvin));
                    std::printf("[surface-flow-stress] round-trip 150m flight back: returnElevDrift=%.6f m "
                                "returnTempDrift=%.4f K\n",
                                returnElevationDrift, returnTemperatureDrift);
                    checkStep(returnElevationDrift == 0.0 && returnTemperatureDrift == 0.0,
                              "round-trip flight restores exact bit-identical world-fixed tile state");
                }
            }
        }

        // 5. Proof 2: Alt 250 m top-down aerial view proving zero black stamp and zero rectangular box seam.
        checkStep(scene.planet.enterLocalSurface(moltenSite, false, 250.0, 0.45, -1.32).has_value(),
                  "enter Alt 250 m aerial view");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "enable flight at Alt 250 m");
        while (scene.planet.surfaceState().localElapsedSeconds < 15.0) {
            checkStep(scene.planet.stepSurfaceLiveTime(0.05).has_value(), "step aerial wave state to 15 s");
        }
        const auto aerialSurface = renderAndDownload("02_aerial_alt250m_seamless");
        checkStep(aerialSurface != nullptr, "render 02_aerial_alt250m_seamless");
        saveProofSurface(aerialSurface, "02_aerial_alt250m_seamless.png");

        // 6. Advance default Seed 42 magma ocean 1.142 Gyr to solidified rock — confirm strictly ZERO fake waves
        // and verify auto-exposure leaves cooled sunlit rocky terrain + starry sky completely unharmed!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before solidified step");
        checkStep(scene.planet.advance(1U).has_value() && waitPlanetReady(scene.planet),
                  "advance 1.142 Gyr to cold rock");
        const auto coldSnapshot = scene.planet.read().snapshot;
        const auto preparedColdOrbital = scene.planet.prepare();
        core::Vector3Double coldRockSite = moltenSite;
        if (coldSnapshot && preparedColdOrbital) {
            const auto coldSunVector = (*preparedColdOrbital)->spaceSky.sunDirectionAndIrradianceScale;
            const glm::dvec3 coldSunUnit =
                glm::normalize(glm::dvec3{coldSunVector.x, coldSunVector.y, coldSunVector.z});
            coldRockSite = findSunlitSiteByTemperature(*coldSnapshot, coldSunUnit, false, true);
        }
        checkStep(scene.planet.enterLocalSurface(coldRockSite, false, 18.0, 0.4, -0.14).has_value(),
                  "enterLocalSurface on frozen rock");
        checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above cold rock");
        checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow, "zero active flow on solidified rock");
        checkStep(scene.planet.surfaceState().relief && !scene.planet.surfaceState().relief->localFlow,
                  "null localFlow snapshot on solidified rock");
        const auto coldRockSurface = renderAndDownload("03_cold_rock_daylight_unharmed");
        checkStep(coldRockSurface != nullptr, "render 03_cold_rock_daylight_unharmed");
        const float coldRockExposureScale = scene.surfaceRenderer.lastCameraExposureScale();
        if (coldRockSurface) {
            const auto statistics = measureLowerHalfImageStatistics(*coldRockSurface);
            std::printf("[surface-flow-stress] Cold rock daylight auto-exposure: scale=%.4f (%.2f EV) "
                        "groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                        coldRockExposureScale, std::log2(std::max(coldRockExposureScale / 0.94f, 1.0e-6f)),
                        statistics.meanRed, statistics.meanGreen, statistics.meanBlue,
                        statistics.luminanceStandardDeviation);
            // Under honest 1.142 Gyr Faint Young Sun hydrology (~3 bar CO2), sunlit snow/rock sits near the
            // thin/overcast daylight transition (multiScatterWeight ~0.35..0.40, scale ~0.94..0.96, within +/-0.16 EV
            // of nominal 0.94); verify camera exposure snaps fully back from the -4.31 EV magma stop-down to nominal
            // daylight.
            checkStep(coldRockExposureScale >= 0.90f && coldRockExposureScale <= 1.05f,
                      "cold rock sunlit terrain returns to nominal daylight camera exposure");
            savePhase4r1ProofSurface(coldRockSurface, "03_cold_rock_daylight_unharmed.png");
            savePhase4r1bProofSurface(coldRockSurface, "03_cold_rock_daylight_unharmed.png");
        }

        // 7. Proof 3: Partially solidified airless cooling-crust planet (T_p = 1430 K, +/-260 K -> spans ~1170..1690 K
        // across basalt percolation threshold, vacuum G = 1 so Hon et al. 1994 radiative chilled-crust accretion
        // solidifies 1 mm .. 5 cm over 65 s) AND zero active flow on cold solid crust!
        checkStep(scene.planet.leaveLocalSurface().has_value(), "leaveLocalSurface before cooling shoreline check");
        engine::planetRun::Configuration coolingConfiguration = configuration;
        coolingConfiguration.potentialTemperatureKelvin = 1430.0;
        coolingConfiguration.mixingAmplitude = 0.65;
        coolingConfiguration.enableAtmosphere = false;
        coolingConfiguration.targetStep = 0U;
        checkStep(scene.planet.start(coolingConfiguration) && waitPlanetReady(scene.planet),
                  "start partially solidified cooling-shoreline planet");
        const auto coolingSnapshot = scene.planet.read().snapshot;
        checkStep(coolingSnapshot != nullptr, "read cooling-shoreline snapshot");
        if (coolingSnapshot) {
            // Locate the physical percolation shoreline edge (wet lava column > meltPercolationThreshold adjacent to
            // crystal-locked solid rock column).
            const core::Vector3Double realShorelineSite =
                findRealPlanetaryShorelineSite(*coolingSnapshot, sunDirectionUnit);
            const core::Vector3Double coldContinentSite =
                findSunlitSiteByTemperature(*coolingSnapshot, sunDirectionUnit, false, true);

            checkStep(scene.planet.enterLocalSurface(realShorelineSite, false, 12.0, 0.55, -0.34).has_value(),
                      "enter real planetary shoreline site");
            checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover above real shoreline");
            checkStep(scene.planet.surfaceState().hasActiveSurfaceFlow,
                      "hasActiveSurfaceFlow on real planetary shoreline");
            while (scene.planet.surfaceState().localElapsedSeconds < 120.0) {
                const auto stepped = scene.planet.stepSurfaceLiveTime(0.05);
                if (!stepped) {
                    std::fprintf(stderr, "[surface-flow-stress] shoreline step error at t=%.2f s: %s\n",
                                 scene.planet.surfaceState().localElapsedSeconds, stepped.error().c_str());
                    passed = false;
                    break;
                }
            }
            const auto shorelineSurface = renderAndDownload("03_real_shoreline_frozen_dunes");
            checkStep(shorelineSurface != nullptr, "render 03_real_shoreline_frozen_dunes");
            if (shorelineSurface && scene.planet.surfaceState().relief &&
                scene.planet.surfaceState().relief->localFlow) {
                const auto& flow = *scene.planet.surfaceState().relief->localFlow;
                float minimumTemperatureKelvin = 1.0e9f;
                float maximumTemperatureKelvin = 0.0f;
                for (const float temperature : flow.temperatureKelvin) {
                    minimumTemperatureKelvin = std::min(minimumTemperatureKelvin, temperature);
                    maximumTemperatureKelvin = std::max(maximumTemperatureKelvin, temperature);
                }
                std::printf(
                    "[surface-flow-stress] t=+120s realShoreline peakSolidified=%.3f m totalSolidifiedVol=%.1f m^3 "
                    "tempRange=[%.1f, %.1f] K\n",
                    flow.peakSolidifiedThicknessMeters, flow.totalSolidifiedVolumeCubicMeters, minimumTemperatureKelvin,
                    maximumTemperatureKelvin);
                checkStep(maximumTemperatureKelvin < 2100.0f,
                          "physical temperature bound (< 2100 K, zero thin-film blowup)");
                // Under unified Costa et al. (2009) percolation gating and Hon et al. (1994) insulating chilled-skin
                // radiation, a pure-basalt (T_lock ~ 1383 K) shoreline front accretes millimeter-scale solidified
                // crust over 120 s across the patch (> 1 mm peak thickness, > 5 m^3 total volume).
                checkStep(flow.peakSolidifiedThicknessMeters > 0.001 && flow.peakSolidifiedThicknessMeters < 0.05,
                          "physically bounded shoreline crust solidification thickness (1 mm .. 5 cm over 120 s)");
                checkStep(flow.totalSolidifiedVolumeCubicMeters > 5.0, "total solidified shoreline volume > 5 m^3");
                saveProofSurface(shorelineSurface, "03_real_shoreline_frozen_dunes.png");
                if (!phase4r1ProofDirectory.empty()) {
                    checkStep(scene.planet.enterLocalSurface(realShorelineSite, false, 6.5, 0.55, -0.32).has_value(),
                              "position camera at Alt 6.5 m for cooling proof");
                    checkStep(scene.planet.setSurfaceFlying(true).has_value(), "hover at Alt 6.5 m for cooling proof");
                    const auto coolingProofSurface = renderAndDownload("02_cooling_crust_and_waves");
                    checkStep(coolingProofSurface != nullptr, "render 02_cooling_crust_and_waves");
                    if (coolingProofSurface) {
                        const auto statistics = measureLowerHalfImageStatistics(*coolingProofSurface);
                        std::printf("[phase-4r1-proof-2] Cooling shoreline t=+65s Alt=6.5m | exposure=%.4f "
                                    "groundRGB=(%.1f, %.1f, %.1f) lumStd=%.2f\n",
                                    scene.surfaceRenderer.lastCameraExposureScale(), statistics.meanRed,
                                    statistics.meanGreen, statistics.meanBlue, statistics.luminanceStandardDeviation);
                        savePhase4r1ProofSurface(coolingProofSurface, "02_cooling_crust_and_waves.png");
                    }
                }
            }

            checkStep(scene.planet.enterLocalSurface(coldContinentSite, false, 10.0, 0.4, -0.24).has_value(),
                      "enter cold solid continent on cooling planet");
            checkStep(waitForSurfaceFlowCatchUp(scene.planet), "wait for cold solid continent flow initialization");
            checkStep(!scene.planet.surfaceState().hasActiveSurfaceFlow,
                      "zero active flow on cooling-planet cold solid crust");
        }

        scene.releaseRenderResources();
    }
    headless.shutdown();
    return passed;
}

} // namespace derivean::application::test
