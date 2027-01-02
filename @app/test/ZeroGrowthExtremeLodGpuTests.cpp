// Focused GPU regression suite for Issue #867 (Extreme LOD Detail & Zero-Growth Silhouette Stability):
// verifies on a real Seed 42 L6 mountain ridge/canyon: (1) strict zero-mean high-pass separation & +-20 m soft clamp
// on baked LiveMesoSurfaceTilePool elevation deltas, (2) macro ridge crest height stability across 1000 -> 400 ->
// 100 -> 15 m approach directly from synthesized GPU adaptive quadtree triangles, (3) extreme adaptive leaf density,
// (4) ground-clearance Ring 0 activation below 400 m, and (5) zero high-dynamic-range NaN/Inf across all altitudes.
#include "GpuContractTests.hpp"

#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "SteepReliefMotionStabilityCheck.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "ZeroGrowthExtremeLodProbeHelpers.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet/service/PlanetControl.hpp"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <limits>
#include <thread>

namespace derivean::application::test {

bool verifyZeroGrowthExtremeLodGpu(render::device::GraphicsDevice& graphicsDevice) {
    PlanetControl control;
    engine::planetRun::Configuration configuration{};
    configuration.seed = 42ULL;
    configuration.surfaceRefinements = 6U;
    configuration.stepCount = 4568U;
    configuration.targetStep = 4568U;
    configuration.potentialTemperatureKelvin = 1620.0;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    bool planetReady = static_cast<bool>(control.start(configuration));
    if (planetReady) {
        const auto deadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
        planetReady = false;
        while (std::chrono::steady_clock::now() < deadline) {
            static_cast<void>(control.pollBackgroundState());
            const auto status = control.read();
            if (status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
                planetReady = true;
                break;
            }
            std::this_thread::sleep_for(std::chrono::milliseconds(5));
        }
    }
    const auto snapshot = planetReady ? control.read().snapshot : decltype(control.read().snapshot){};
    const auto* columns = snapshot != nullptr ? snapshot->columns() : nullptr;
    if (!planetReady || columns == nullptr || !columns->grid || columns->columnCount() == 0U) {
        std::fprintf(stderr, "[zero-growth-extreme-lod] Failed initializing Seed 42 L6 planet.\n");
        return false;
    }

    std::uint32_t ridgeColumn = 0U;
    double highestRidgeElevationMeters = -1.0e9;
    for (std::uint32_t columnIndex = 0U; columnIndex < columns->columnCount(); ++columnIndex) {
        const double waterMass =
            columnIndex < columns->waterMassKilograms.size() ? columns->waterMassKilograms[columnIndex] : 0.0;
        if (waterMass <= 0.0 && columns->elevationMeters[columnIndex] > highestRidgeElevationMeters) {
            highestRidgeElevationMeters = columns->elevationMeters[columnIndex];
            ridgeColumn = columnIndex;
        }
    }
    const auto ridgeDirection = columns->grid->cellDirections[ridgeColumn];
    if (!control.enterLocalSurface(
            core::Vector3Double{ridgeDirection.coordinateX, ridgeDirection.coordinateY, ridgeDirection.coordinateZ},
            true, 1000.0)) {
        return false;
    }
    const auto relief = control.surfaceState().relief;
    if (relief == nullptr || relief->planetaryCells == nullptr) {
        return false;
    }
    const double planetRadiusMeters = std::max(relief->planetaryCells->referenceRadiusMeters, 1.0);

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    const auto baseExplorer = control.surfaceState().explorer;
    const render::world::SpaceSkyLayout daylightSky = makeDirectionalSunSkyLayout(
        glm::normalize(baseExplorer.up * 0.55 + baseExplorer.east * 0.70 + baseExplorer.south * 0.45));
    render::world::PlanetSurfaceDrawOptions options = makeClearDaylightDrawOptions();
    options.allowProgressiveChunkStreaming = false;
    options.allowStaggeredClipmapReset = false;

    constexpr std::array<double, 4U> approachAltitudesMeters{{1000.0, 400.0, 100.0, 15.0}};
    std::array<RidgeApproachProbeMetrics, 4U> altitudeMetrics{};
    bool mesoAuditOk = false;
    double mesoMeanDeltaMeters = 999.0;
    double mesoMaximumAbsoluteDeltaMeters = 999.0;
    double mesoStandardDeviationMeters = 0.0;
    bool mesoAllFinite = false;
    for (std::size_t stepIndex = 0U; stepIndex < approachAltitudesMeters.size(); ++stepIndex) {
        auto pose = baseExplorer;
        pose.flying = true;
        pose.altitudeMeters = approachAltitudesMeters[stepIndex];
        pose.hasAbsoluteFlightElevation = false;
        pose.yawRadians = 0.0;
        pose.pitchRadians = -0.78;
        const auto rendered =
            renderTimedTemporalSurfaceFrame(graphicsDevice, renderer, skyTextures, offscreenTarget, pose,
                                            planetRadiusMeters, daylightSky, relief.get(), options, 1280U, 720U, false);
        const auto highDynamicRangeAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
            graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
            renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
            renderer.filmicPostProcess().hdrSceneHeightPixels(), "ZeroGrowthExtremeLodHighDynamicRange");
        if (stepIndex == 0U) {
            mesoAuditOk = auditBakedLiveMesoZeroMeanLayer(
                graphicsDevice.deviceHandle(), renderer.liveMesoSurfaceTilePoolBindings(), mesoMeanDeltaMeters,
                mesoMaximumAbsoluteDeltaMeters, mesoStandardDeviationMeters, mesoAllFinite);
        }
        altitudeMetrics[stepIndex] = measureRidgeCrestFromAdaptiveGpuTriangles(
            graphicsDevice, renderer.adaptiveTerrainRenderer(), pose.chartMeters.x, pose.chartMeters.y);
        altitudeMetrics[stepIndex].highDynamicRangeZeroNotANumberAndInfinity =
            rendered.succeeded && highDynamicRangeAudit.present && highDynamicRangeAudit.isZeroNotANumberAndInfinity();
    }

    // Verify ground-clearance-aware Ring 0 activation stays ready below 400 m terrain clearance in progressive mode.
    render::world::PlanetSurfaceDrawOptions progressiveOptions = options;
    progressiveOptions.allowProgressiveChunkStreaming = true;
    auto clearancePose = baseExplorer;
    clearancePose.flying = true;
    clearancePose.altitudeMeters = 350.0;
    clearancePose.hasAbsoluteFlightElevation = false;
    const auto progressiveFrame = renderTimedTemporalSurfaceFrame(
        graphicsDevice, renderer, skyTextures, offscreenTarget, clearancePose, planetRadiusMeters, daylightSky,
        relief.get(), progressiveOptions, 1280U, 720U, false);
    const std::uint32_t progressiveMinimumValidRing =
        renderer.sparseSignedDistanceRenderer().columnContextClipmapState().minimumValidRingIndex;

    double minimumCrestElevationMeters = std::numeric_limits<double>::infinity();
    double maximumCrestElevationMeters = -std::numeric_limits<double>::infinity();
    bool allAltitudesValidAndFinite = true;
    for (const RidgeApproachProbeMetrics& metrics : altitudeMetrics) {
        allAltitudesValidAndFinite &=
            metrics.valid && metrics.highDynamicRangeZeroNotANumberAndInfinity && (metrics.coveredSampleCount >= 20U);
        minimumCrestElevationMeters = std::min(minimumCrestElevationMeters, metrics.macroCrestMeanElevationMeters);
        maximumCrestElevationMeters = std::max(maximumCrestElevationMeters, metrics.macroCrestMeanElevationMeters);
    }
    const double macroCrestDriftMeters = maximumCrestElevationMeters - minimumCrestElevationMeters;
    const bool mesoZeroMeanPassed = mesoAuditOk && mesoAllFinite && (std::abs(mesoMeanDeltaMeters) < 0.75) &&
                                    (mesoMaximumAbsoluteDeltaMeters <= 20.05) && (mesoStandardDeviationMeters > 0.05);
    const bool extremeDensityPassed = (altitudeMetrics[0U].activeLeafCount >= 1024U) &&
                                      (altitudeMetrics[3U].activeLeafCount >= 1536U) &&
                                      (altitudeMetrics[3U].minimumCrestLeafEdgeMeters <= 4.05);
    const bool ringZeroReadyBelowThreshold = progressiveFrame.succeeded && (progressiveMinimumValidRing == 0U);
    const bool silhouetteStablePassed = allAltitudesValidAndFinite && (macroCrestDriftMeters <= 2.5);
    const bool passed =
        mesoZeroMeanPassed && silhouetteStablePassed && extremeDensityPassed && ringZeroReadyBelowThreshold;

    std::printf("[zero-growth-extreme-lod] mesoMean=%.4fm mesoMaxAbs=%.2fm(<=20m) mesoStd=%.3fm finite=%d | "
                "crestHeights=[%.2f, %.2f, %.2f, %.2f]m drift=%.3fm(<=2.5m) | leaves=[%u, %u, %u, %u] "
                "edge15m=%.1fm ring0At350m=%u -> %s\n",
                mesoMeanDeltaMeters, mesoMaximumAbsoluteDeltaMeters, mesoStandardDeviationMeters, mesoAllFinite ? 1 : 0,
                altitudeMetrics[0U].macroCrestMeanElevationMeters, altitudeMetrics[1U].macroCrestMeanElevationMeters,
                altitudeMetrics[2U].macroCrestMeanElevationMeters, altitudeMetrics[3U].macroCrestMeanElevationMeters,
                macroCrestDriftMeters, altitudeMetrics[0U].activeLeafCount, altitudeMetrics[1U].activeLeafCount,
                altitudeMetrics[2U].activeLeafCount, altitudeMetrics[3U].activeLeafCount,
                altitudeMetrics[3U].minimumCrestLeafEdgeMeters, progressiveMinimumValidRing, passed ? "PASS" : "FAIL");

    offscreenTarget.release();
    renderer.release();
    skyTextures.release();

    const SteepReliefStabilitySummary liveVelocity1440 =
        runSeed597SteepReliefFlightStabilityCheck(graphicsDevice, 1440U, 900U, false, "liveVelocity-1440x900");
    const SteepReliefStabilitySummary zeroVelocity1440 =
        runSeed597SteepReliefFlightStabilityCheck(graphicsDevice, 1440U, 900U, true, "zeroVelocity-1440x900");
    const SteepReliefStabilitySummary liveVelocityRetina =
        runSeed597SteepReliefFlightStabilityCheck(graphicsDevice, 2560U, 1600U, false, "liveVelocity-2560x1600");
    const double velocityWhiplashDifferenceMeters =
        std::abs(liveVelocity1440.maximumNearMidClipmapDriftMeters -
                 zeroVelocity1440.maximumNearMidClipmapDriftMeters) +
        std::abs(liveVelocity1440.maximumTriangleSummitDriftMeters - zeroVelocity1440.maximumTriangleSummitDriftMeters);
    const auto checkRunStable = [](const SteepReliefStabilitySummary& metrics) noexcept -> bool {
        return metrics.valid && metrics.maximumRingTwoToThreeBoundaryDifferenceMeters <= 0.05 &&
               metrics.maximumNearMidSummitClipmapDriftMeters <= 0.50 &&
               metrics.maximumNearMidClipmapDriftMeters <= 2.50 && metrics.maximumTriangleSummitDriftMeters <= 0.80 &&
               metrics.maximumCrossSectionPeakDriftMeters <= 1.00 &&
               metrics.maximumCrossSectionWidthDriftMeters <= 1.00 && metrics.maximumSteepWallMorphFactor <= 0.05;
    };
    const bool steepReliefStabilityPassed = checkRunStable(liveVelocity1440) && checkRunStable(zeroVelocity1440) &&
                                            checkRunStable(liveVelocityRetina) &&
                                            velocityWhiplashDifferenceMeters <= 0.01;
    return passed && steepReliefStabilityPassed;
}

} // namespace derivean::application::test
