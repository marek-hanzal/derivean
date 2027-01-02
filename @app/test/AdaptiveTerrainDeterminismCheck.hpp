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
    // 1. Verify bitwise observer-independence of CPU base elevation across ColumnContextClipmap Rings 0..5 (0..6.1 km).
    const auto referenceExplorer = makeTestSurfaceExplorer(false, 2.0, 0.35, -0.18, {600.0, 600.0});
    const double groundElevationMeters = engine::surfaceExplorer::readSurfaceExplorerGroundElevationMeters(
        referenceExplorer, gpuMeshletsTestPlanetRadiusMeters, &planetaryRelief);
    double maximumClipmapRingDriftMeters = 0.0;
    for (std::uint32_t ringIndex = 0U; ringIndex < 6U; ++ringIndex) {
        std::uint32_t triangleHint = engine::surfaceExplorer::invalidDelaunayTriangleHint;
        engine::terrainArchetypes::DirectColumnTriangleCache triangleCache{};
        const auto sampledCell = terrain::sparseSdf::sampleColumnContextClipmapCell(
            referenceExplorer.chartMeters.x, referenceExplorer.chartMeters.y,
            terrain::sparseSdf::sparseSdfClipmapRingCellSpacingsMeters[ringIndex], referenceExplorer, planetaryRelief,
            gpuMeshletsTestPlanetRadiusMeters, true, nullptr, triangleHint, triangleCache, {}, true);
        maximumClipmapRingDriftMeters =
            std::max(maximumClipmapRingDriftMeters,
                     std::abs(static_cast<double>(sampledCell.cell.elevationAndWater.x) - groundElevationMeters));
    }
    const bool clipmapRingsInvariant = maximumClipmapRingDriftMeters <= 1.0e-3;

    // 2. Drive high-pressure adaptive quadtree subdivision on steep multi-frequency synthetic spires so split queues
    //    saturate, and verify 100% bitwise counter, leaf-node, and pixel equality across independent renderers/slots.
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
    drawOptions.temporalAntialiasingEnabled = false;
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout({0.55, 0.65, 0.52});

    const auto frameOne = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                    steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotOne =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());
    const auto frameRepeat = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, steepExplorer,
                                                       steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotRepeat =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererOne.adaptiveTerrainRenderer());
    const auto frameTwo = renderSurfaceAtResolution(graphicsDevice, rendererTwo, skyTextures, steepExplorer,
                                                    steepRelief, skyLayout, drawOptions, 640U, 360U);
    const AdaptiveTerrainReadbackSnapshot snapshotTwo =
        downloadAdaptiveTerrainQuadtreeSnapshot(graphicsDevice, rendererTwo.adaptiveTerrainRenderer());

    const bool snapshotsValid =
        snapshotOne.valid && snapshotRepeat.valid && snapshotTwo.valid &&
        snapshotOne.activeLeafCount <= render::adaptiveTerrain::adaptiveTerrainMaximumLeafPatches;
    const bool bitwiseCountersEqual = snapshotsValid && (snapshotOne.counters == snapshotTwo.counters) &&
                                      (snapshotOne.counters == snapshotRepeat.counters);
    const bool bitwiseLeavesEqual =
        snapshotsValid && (snapshotOne.leafPatchNodes.size() == snapshotTwo.leafPatchNodes.size()) &&
        (snapshotOne.leafPatchNodes.size() == snapshotRepeat.leafPatchNodes.size()) &&
        (std::memcmp(snapshotOne.leafPatchNodes.data(), snapshotTwo.leafPatchNodes.data(),
                     snapshotOne.leafPatchNodes.size() * sizeof(glm::vec4)) == 0) &&
        (std::memcmp(snapshotOne.leafPatchNodes.data(), snapshotRepeat.leafPatchNodes.data(),
                     snapshotOne.leafPatchNodes.size() * sizeof(glm::vec4)) == 0);
    const SurfaceFrameComparison pixelComparison =
        (frameOne && frameTwo) ? compareSurfaceFrames(*frameOne, *frameTwo, 1.0) : SurfaceFrameComparison{};
    const bool bitwisePixelsEqual = frameOne != nullptr && frameTwo != nullptr && frameRepeat != nullptr &&
                                    pixelComparison.meanAbsoluteChannelDifference == 0.0 &&
                                    pixelComparison.largeDivergencePixelCount == 0U;

    rendererOne.release();
    rendererTwo.release();
    skyTextures.release();

    const std::uint32_t saturatedRejectedSplits = snapshotOne.counters[28U];
    const bool saturationClampingExercised = saturatedRejectedSplits > 0U;
    const bool passed = clipmapRingsInvariant && snapshotsValid && bitwiseCountersEqual && bitwiseLeavesEqual &&
                        bitwisePixelsEqual && saturationClampingExercised && snapshotOne.activeLeafCount >= 1024U;
    std::printf("  [live-meso] adaptive-determinism+base-invariance ringDrift=%.6fm leaves=%u splits=%u "
                "saturatedRejected=%u countersEq=%d leavesEq=%d pixelDiff=%.4f pass=%d\n",
                maximumClipmapRingDriftMeters, snapshotOne.activeLeafCount, snapshotOne.counters[27U],
                saturatedRejectedSplits, bitwiseCountersEqual ? 1 : 0, bitwiseLeavesEqual ? 1 : 0,
                pixelComparison.meanAbsoluteChannelDifference, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
