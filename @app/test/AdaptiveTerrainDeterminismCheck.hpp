#pragma once

#include "AdaptiveTerrainReadbackSnapshot.hpp"
#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyAdaptiveQuadtreeSaturationDeterminismAndClipmapInvariance(
    render::device::GraphicsDevice& graphicsDevice, const engine::surfaceExplorer::SurfaceRelief& planetaryRelief) {
    // 1. Verify bitwise observer-independence of CPU base elevation across ColumnContextClipmap Rings 0..5 (0..6.1 km),
    //    exact <= 1e-3 m parity across fine Rings 0..2 (<= 5 m canonical base filter width), and bounded zero-growth
    //    band-limited macro-envelope agreement across coarser Rings 3..5 (14..96 m cell-spacing filter widths).
    const auto referenceExplorer = makeTestSurfaceExplorer(false, 2.0, 0.35, -0.18, {600.0, 600.0});
    const auto displacedExplorer = makeTestSurfaceExplorer(true, 380.0, 1.15, -0.42, {1240.0, -320.0});
    const double groundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
        referenceExplorer, gpuMeshletsTestPlanetRadiusMeters, &planetaryRelief);
    double maximumObserverIndependenceDriftMeters = 0.0;
    double maximumNearRingDriftMeters = 0.0;
    double maximumCoarseRingBandDriftMeters = 0.0;
    for (std::uint32_t ringIndex = 0U; ringIndex < 6U; ++ringIndex) {
        std::uint32_t referenceTriangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        engine::terrainArchetypes::DirectColumnTriangleCache referenceTriangleCache{};
        const auto referenceCell = terrain::sparseSdf::sampleColumnContextClipmapCell(
            referenceExplorer.chartMeters.x, referenceExplorer.chartMeters.y,
            terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[ringIndex], referenceExplorer, planetaryRelief,
            gpuMeshletsTestPlanetRadiusMeters, true, nullptr, referenceTriangleHint, referenceTriangleCache, {}, true);
        std::uint32_t displacedTriangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        engine::terrainArchetypes::DirectColumnTriangleCache displacedTriangleCache{};
        const auto displacedCell = terrain::sparseSdf::sampleColumnContextClipmapCell(
            referenceExplorer.chartMeters.x, referenceExplorer.chartMeters.y,
            terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[ringIndex], displacedExplorer, planetaryRelief,
            gpuMeshletsTestPlanetRadiusMeters, true, nullptr, displacedTriangleHint, displacedTriangleCache, {}, true);
        maximumObserverIndependenceDriftMeters =
            std::max(maximumObserverIndependenceDriftMeters,
                     std::abs(static_cast<double>(referenceCell.cell.elevationAndWater.x) -
                              static_cast<double>(displacedCell.cell.elevationAndWater.x)));
        const double groundDriftMeters =
            std::abs(static_cast<double>(referenceCell.cell.elevationAndWater.x) - groundElevationMeters);
        if (ringIndex <= 2U) {
            maximumNearRingDriftMeters = std::max(maximumNearRingDriftMeters, groundDriftMeters);
        } else {
            maximumCoarseRingBandDriftMeters = std::max(maximumCoarseRingBandDriftMeters, groundDriftMeters);
        }
    }
    const bool clipmapRingsInvariant = (maximumObserverIndependenceDriftMeters <= 1.0e-6) &&
                                       (maximumNearRingDriftMeters <= 1.0e-3) &&
                                       (maximumCoarseRingBandDriftMeters <= 6.0);

    // 2. Drive high-pressure adaptive quadtree subdivision on steep multi-frequency synthetic spires so split queues
    //    saturate, and verify 100% bitwise counter, leaf-node, and pixel equality across independent renderers/slots
    //    for BOTH cold (no previous Hi-Z) and warm (previous-frame Hi-Z enabled) passes.
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer rendererOne;
    render::world::PlanetSurfaceRenderer rendererTwo;
    if (!skyTextures.initialize(graphicsDevice) || !rendererOne.initialize(graphicsDevice) ||
        !rendererTwo.initialize(graphicsDevice)) {
        rendererOne.release();
        rendererTwo.release();
        skyTextures.release();
        return false;
    }

    const auto steepExplorer = makeTestSurfaceExplorer(true, 18.0, 0.45, -0.08, {0.0, 0.0});
    const auto steepRelief = buildSyntheticSurfaceRelief(
        steepExplorer, gpuMeshletsTestPlanetRadiusMeters, 4.0, 256U, 81601U,
        [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
           glm::vec3& matteAlbedoOut) {
            const double primaryWave = std::sin(eastMeters * 0.17) * std::cos(southMeters * 0.19);
            const double secondaryWave = std::cos((eastMeters - southMeters) * 0.11);
            elevationMetersOut = 140.0 * std::abs(primaryWave) + 95.0 * secondaryWave * secondaryWave;
            temperatureKelvinOut = 285.0f;
            matteAlbedoOut = {0.38f, 0.34f, 0.30f};
        });

    render::world::PlanetSurfaceDrawOptions drawOptions = makeClearDaylightDrawOptions();
    drawOptions.allowProgressiveChunkStreaming = false;
    drawOptions.blueNoiseDitherFrameIndexOverride = 0U;
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout({0.55, 0.65, 0.52});

    const auto frameColdOne = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                        steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotColdOne =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());

    const auto frameWarmOne = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                        steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotWarmOne =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());

    const auto frameWarmRepeat = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                           steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotWarmRepeat =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());

    const auto frameWarmSettled = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                            steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotWarmSettled =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());

    const auto frameColdTwo = renderSurfaceAtResolution(graphicsDevice, rendererTwo, skyTextures, steepExplorer,
                                                        steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotColdTwo =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererTwo.adaptiveTerrainRenderer());

    const auto frameWarmTwo = renderSurfaceAtResolution(graphicsDevice, rendererTwo, skyTextures, steepExplorer,
                                                        steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotWarmTwo =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererTwo.adaptiveTerrainRenderer());

    const auto leavesBitwiseEqual = [](const AdaptiveTerrainReadbackSnapshot& left,
                                       const AdaptiveTerrainReadbackSnapshot& right) noexcept {
        return left.leafPatchNodes.size() == right.leafPatchNodes.size() &&
               std::memcmp(left.leafPatchNodes.data(), right.leafPatchNodes.data(),
                           left.leafPatchNodes.size() * sizeof(glm::vec4)) == 0;
    };

    const bool snapshotsValid =
        snapshotColdOne.valid && snapshotColdTwo.valid && snapshotWarmOne.valid && snapshotWarmRepeat.valid &&
        snapshotWarmSettled.valid && snapshotWarmTwo.valid &&
        snapshotColdOne.activeLeafCount <= render::adaptiveTerrain::adaptiveTerrainMaximumLeafPatches &&
        snapshotWarmOne.activeLeafCount <= render::adaptiveTerrain::adaptiveTerrainMaximumLeafPatches;
    const bool coldCountersEqual = snapshotsValid && (snapshotColdOne.counters == snapshotColdTwo.counters);
    const bool warmCountersEqual = snapshotsValid && (snapshotWarmOne.counters == snapshotWarmRepeat.counters) &&
                                   (snapshotWarmOne.counters == snapshotWarmSettled.counters) &&
                                   (snapshotWarmOne.counters == snapshotWarmTwo.counters);
    const bool bitwiseCountersEqual = coldCountersEqual && warmCountersEqual;
    const bool bitwiseLeavesEqual = snapshotsValid && leavesBitwiseEqual(snapshotColdOne, snapshotColdTwo) &&
                                    leavesBitwiseEqual(snapshotWarmOne, snapshotWarmRepeat) &&
                                    leavesBitwiseEqual(snapshotWarmOne, snapshotWarmSettled) &&
                                    leavesBitwiseEqual(snapshotWarmOne, snapshotWarmTwo);

    const SurfaceFrameComparison coldPixelComparison = (frameColdOne && frameColdTwo)
                                                           ? compareSurfaceFrames(*frameColdOne, *frameColdTwo, 1.0)
                                                           : SurfaceFrameComparison{};
    const SurfaceFrameComparison warmPixelComparison = (frameWarmOne && frameWarmTwo)
                                                           ? compareSurfaceFrames(*frameWarmOne, *frameWarmTwo, 1.0)
                                                           : SurfaceFrameComparison{};
    // Compare settled warm-Hi-Z ping-pong slots (Frame 3 vs Frame 4) after Radiance Cascades reads the warm-Hi-Z
    // previous-frame scene color rather than Frame 1's saturated cold-pass scene color.
    const SurfaceFrameComparison warmRepeatPixelComparison =
        (frameWarmRepeat && frameWarmSettled) ? compareSurfaceFrames(*frameWarmRepeat, *frameWarmSettled, 1.0)
                                              : SurfaceFrameComparison{};
    const bool bitwisePixelsEqual = frameColdOne != nullptr && frameColdTwo != nullptr && frameWarmOne != nullptr &&
                                    frameWarmRepeat != nullptr && frameWarmSettled != nullptr &&
                                    frameWarmTwo != nullptr &&
                                    coldPixelComparison.meanAbsoluteChannelDifference == 0.0 &&
                                    coldPixelComparison.largeDivergencePixelCount == 0U &&
                                    warmPixelComparison.meanAbsoluteChannelDifference == 0.0 &&
                                    warmPixelComparison.largeDivergencePixelCount == 0U &&
                                    warmRepeatPixelComparison.meanAbsoluteChannelDifference == 0.0 &&
                                    warmRepeatPixelComparison.largeDivergencePixelCount == 0U;

    rendererOne.release();
    rendererTwo.release();
    skyTextures.release();

    const std::uint32_t saturatedRejectedSplits = snapshotColdOne.counters[28U];
    const std::uint32_t warmHiZCulledNodes =
        snapshotWarmOne.counters[render::adaptiveTerrain::adaptiveTerrainHiZCulledCountWordOffset];
    const bool saturationClampingExercised = saturatedRejectedSplits > 0U;
    const bool passed = clipmapRingsInvariant && snapshotsValid && bitwiseCountersEqual && bitwiseLeavesEqual &&
                        bitwisePixelsEqual && saturationClampingExercised && snapshotColdOne.activeLeafCount >= 1024U;
    std::printf("  [live-meso] adaptive-determinism+base-invariance observerDrift=%.6fm nearRingDrift=%.6fm "
                "coarseBandDrift=%.6fm coldLeaves=%u warmLeaves=%u warmHiZCulled=%u splits=%u saturatedRejected=%u "
                "countersEq=%d leavesEq=%d pxEq=%d coldDiff=%.7f(div=%zu) warmDiff=%.7f(div=%zu) "
                "warmRepeatDiff=%.7f(div=%zu) pass=%d\n",
                maximumObserverIndependenceDriftMeters, maximumNearRingDriftMeters, maximumCoarseRingBandDriftMeters,
                snapshotColdOne.activeLeafCount, snapshotWarmOne.activeLeafCount, warmHiZCulledNodes,
                snapshotColdOne.counters[27U], saturatedRejectedSplits, bitwiseCountersEqual ? 1 : 0,
                bitwiseLeavesEqual ? 1 : 0, bitwisePixelsEqual ? 1 : 0,
                coldPixelComparison.meanAbsoluteChannelDifference, coldPixelComparison.largeDivergencePixelCount,
                warmPixelComparison.meanAbsoluteChannelDifference, warmPixelComparison.largeDivergencePixelCount,
                warmRepeatPixelComparison.meanAbsoluteChannelDifference,
                warmRepeatPixelComparison.largeDivergencePixelCount, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
