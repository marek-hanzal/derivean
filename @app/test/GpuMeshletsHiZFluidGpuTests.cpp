// Cohesive GPU meshlet visibility, Hi-Z occlusion, volumetric collision settle, and translucent fluid contract suite
// (1151 lines): verifies compute culling, sparse SDF settle parity, and multi-pass fluid rendering invariants.
#include "GpuContractTests.hpp"

#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "TerrainArchetypeShowcaseFixtures.hpp"
#include "TerrainPolishTestHelpers.hpp"
#include "desktop/fn/StepDesktopSurfaceMotion.hpp"
#include "geography/fn/GeographicCoordinates.hpp"
#include "planet/service/PlanetControl.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "sparse-sdf/fn/SampleColumnContextClipmapCell.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"
#include "terrain-archetypes/fn/SampleWorldArchetypeContext.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>
#include <thread>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool verifyNpotHiZConservatismAtResolution(render::device::GraphicsDevice& graphicsDevice,
                                                         const render::world::SpaceSkyTextures& skyTextures,
                                                         const engine::surfaceExplorer::SurfaceRelief& ruggedRelief,
                                                         const render::world::SpaceSkyLayout& skyLayout,
                                                         const render::world::PlanetSurfaceDrawOptions& options,
                                                         std::uint32_t widthPixels, std::uint32_t heightPixels) {
    render::world::PlanetSurfaceRenderer twoPassRenderer;
    render::world::PlanetSurfaceRenderer referenceRenderer;
    if (!twoPassRenderer.initialize(graphicsDevice) || !referenceRenderer.initialize(graphicsDevice)) {
        twoPassRenderer.release();
        referenceRenderer.release();
        return false;
    }

    const auto poseOne = makeTestSurfaceExplorer(true, 42.0, 0.5 * std::numbers::pi, -0.22, {0.0, 0.0});
    const auto poseTwo = makeTestSurfaceExplorer(true, 56.0, 0.5 * std::numbers::pi + 0.14, -0.26, {10.0, 14.0});
    const auto frameOne = renderSurfaceAtResolution(graphicsDevice, twoPassRenderer, skyTextures, poseOne, ruggedRelief,
                                                    skyLayout, options, widthPixels, heightPixels);
    const auto frameTwo = renderSurfaceAtResolution(graphicsDevice, twoPassRenderer, skyTextures, poseTwo, ruggedRelief,
                                                    skyLayout, options, widthPixels, heightPixels);
    const bool usedTwoPassHiZ = twoPassRenderer.gpuTerrainMeshletRenderer().usedTwoPassHiZThisFrame();

    const auto referenceFrameTwo =
        renderSurfaceAtResolution(graphicsDevice, referenceRenderer, skyTextures, poseTwo, ruggedRelief, skyLayout,
                                  options, widthPixels, heightPixels);
    const bool referenceSkippedHiZ = !referenceRenderer.gpuTerrainMeshletRenderer().usedTwoPassHiZThisFrame();

    SurfaceFrameComparison comparison{};
    if (frameTwo != nullptr && referenceFrameTwo != nullptr) {
        comparison = compareSurfaceFrames(*frameTwo, *referenceFrameTwo, 24.0);
    }
    const std::size_t totalPixels = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    const double divergencePercent =
        totalPixels > 0U
            ? (100.0 * static_cast<double>(comparison.largeDivergencePixelCount) / static_cast<double>(totalPixels))
            : 100.0;

    twoPassRenderer.release();
    referenceRenderer.release();

    const bool passed = frameOne != nullptr && frameTwo != nullptr && referenceFrameTwo != nullptr && usedTwoPassHiZ &&
                        referenceSkippedHiZ && comparison.meanAbsoluteChannelDifference < 1.5 &&
                        divergencePercent < 0.10;
    std::printf("  [gpu-617] npot-hiz %ux%u twoPass=%d refNoHiZ=%d meanDiff=%.3f divPixels=%zu(%.4f%%)\n", widthPixels,
                heightPixels, usedTwoPassHiZ ? 1 : 0, referenceSkippedHiZ ? 1 : 0,
                comparison.meanAbsoluteChannelDifference, comparison.largeDivergencePixelCount, divergencePercent);
    return passed;
}

[[nodiscard]] bool verifyWorldLockedBandASeamContinuity(render::device::GraphicsDevice& graphicsDevice,
                                                        const render::world::SpaceSkyTextures& skyTextures,
                                                        const engine::surfaceExplorer::SurfaceRelief& ruggedRelief,
                                                        const render::world::SpaceSkyLayout& skyLayout,
                                                        const render::world::PlanetSurfaceDrawOptions& options) {
    render::world::PlanetSurfaceRenderer translatingRenderer;
    render::world::PlanetSurfaceRenderer coldReferenceRenderer;
    if (!translatingRenderer.initialize(graphicsDevice) || !coldReferenceRenderer.initialize(graphicsDevice)) {
        translatingRenderer.release();
        coldReferenceRenderer.release();
        return false;
    }

    constexpr std::uint32_t widthPixels = 640U;
    constexpr std::uint32_t heightPixels = 360U;
    PresentedFrame::Surface translatedFinalFrame{nullptr, SDL_DestroySurface};
    bool bandAActiveOnAllFrames = true;
    std::uint32_t activeBrickCountFinal = 0U;
    for (int stepIndex = 0; stepIndex < 4; ++stepIndex) {
        const double eastOffsetMeters = static_cast<double>(stepIndex) * 14.0;
        const auto explorer =
            makeTestSurfaceExplorer(true, 46.0, 0.5 * std::numbers::pi, -0.24, {eastOffsetMeters, 0.0});
        translatedFinalFrame = renderSurfaceAtResolution(graphicsDevice, translatingRenderer, skyTextures, explorer,
                                                         ruggedRelief, skyLayout, options, widthPixels, heightPixels);
        bandAActiveOnAllFrames &=
            translatedFinalFrame != nullptr &&
            translatingRenderer.sparseSignedDistanceRenderer().activeBandACutoutRadiusMeters() > 100.0f &&
            translatingRenderer.sparseSignedDistanceRenderer().activeBrickCount() > 0U;
        activeBrickCountFinal = translatingRenderer.sparseSignedDistanceRenderer().activeBrickCount();
    }

    const auto finalExplorer = makeTestSurfaceExplorer(true, 46.0, 0.5 * std::numbers::pi, -0.24, {42.0, 0.0});
    const auto coldFinalFrame =
        renderSurfaceAtResolution(graphicsDevice, coldReferenceRenderer, skyTextures, finalExplorer, ruggedRelief,
                                  skyLayout, options, widthPixels, heightPixels);
    SurfaceFrameComparison comparison{};
    if (translatedFinalFrame != nullptr && coldFinalFrame != nullptr) {
        comparison = compareSurfaceFrames(*translatedFinalFrame, *coldFinalFrame, 24.0);
    }
    const double divergencePercent =
        100.0 * static_cast<double>(comparison.largeDivergencePixelCount) /
        static_cast<double>(static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels));

    translatingRenderer.release();
    coldReferenceRenderer.release();

    const bool passed = bandAActiveOnAllFrames && coldFinalFrame != nullptr && activeBrickCountFinal > 0U &&
                        comparison.meanAbsoluteChannelDifference < 2.0 && divergencePercent < 0.25;
    std::printf("  [gpu-617] band-a-world-locked active=%d bricks=%u meanDiff=%.3f divPixels=%zu(%.4f%%)\n",
                bandAActiveOnAllFrames ? 1 : 0, activeBrickCountFinal, comparison.meanAbsoluteChannelDifference,
                comparison.largeDivergencePixelCount, divergencePercent);
    return passed;
}

[[nodiscard]] bool verifyProgressiveBandACutoutConsistency(render::device::GraphicsDevice& graphicsDevice,
                                                           const render::world::SpaceSkyTextures& skyTextures,
                                                           const engine::surfaceExplorer::SurfaceRelief& ruggedRelief,
                                                           const render::world::SpaceSkyLayout& skyLayout,
                                                           const render::world::PlanetSurfaceDrawOptions& options) {
    render::world::PlanetSurfaceRenderer progressiveRenderer;
    if (!progressiveRenderer.initialize(graphicsDevice)) {
        return false;
    }

    render::world::PlanetSurfaceDrawOptions progressiveOptions = options;
    progressiveOptions.allowProgressiveChunkStreaming = true;
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    bool allFramesRendered = true;
    bool cutoutMatchedActiveStateOnAllFrames = true;
    bool observedBandAActive = false;
    bool observedProgressiveActiveBeforeFullWarmup = false;

    for (int frameIndex = 0; frameIndex < 24; ++frameIndex) {
        const double eastOffsetMeters = frameIndex >= 16 ? static_cast<double>(frameIndex - 15) * 8.0 : 0.0;
        const auto explorer =
            makeTestSurfaceExplorer(true, 46.0, 0.5 * std::numbers::pi, -0.24, {eastOffsetMeters, 0.0});
        const auto frame =
            renderSurfaceAtResolution(graphicsDevice, progressiveRenderer, skyTextures, explorer, ruggedRelief,
                                      skyLayout, progressiveOptions, widthPixels, heightPixels);
        if (frame == nullptr) {
            allFramesRendered = false;
            break;
        }
        const auto& sparseSdfRenderer = progressiveRenderer.sparseSignedDistanceRenderer();
        const bool bandAActive = sparseSdfRenderer.isActiveForCurrentFrame();
        const float cutoutRadiusMeters = sparseSdfRenderer.activeBandACutoutRadiusMeters();
        const float expectedCutoutRadiusMeters =
            bandAActive ? terrain::sparseSdf::sparseSdfBandACutoutRadiusMeters : 0.0f;
        cutoutMatchedActiveStateOnAllFrames &= (cutoutRadiusMeters == expectedCutoutRadiusMeters);
        if (bandAActive) {
            observedBandAActive = true;
            if (!sparseSdfRenderer.brickPoolState().warmedUp) {
                observedProgressiveActiveBeforeFullWarmup = true;
            }
        }
    }

    progressiveRenderer.release();
    const bool passed = allFramesRendered && cutoutMatchedActiveStateOnAllFrames && observedBandAActive;
    std::printf("  [gpu-617] progressive-band-a-cutout rendered=%d consistent=%d activeSeen=%d preWarmupActive=%d\n",
                allFramesRendered ? 1 : 0, cutoutMatchedActiveStateOnAllFrames ? 1 : 0, observedBandAActive ? 1 : 0,
                observedProgressiveActiveBeforeFullWarmup ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyGpuFluidSeaIceClassification(render::device::GraphicsDevice& graphicsDevice,
                                                      const render::world::SpaceSkyTextures& skyTextures,
                                                      const render::world::SpaceSkyLayout& skyLayout,
                                                      const render::world::PlanetSurfaceDrawOptions& options) {
    render::world::PlanetSurfaceRenderer renderer;
    if (!renderer.initialize(graphicsDevice)) {
        return false;
    }

    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    const auto marginalSeaIceRelief = buildFluidClassificationRelief(7101U, false);
    const auto frozenLakeRelief = buildFluidClassificationRelief(7102U, true);
    const auto oceanExplorer = makeTestSurfaceExplorer(true, 12.0, 0.5 * std::numbers::pi, -0.25);
    const auto lakeExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.45);

    const auto marginalFrame =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, oceanExplorer, marginalSeaIceRelief, skyLayout,
                                  options, widthPixels, heightPixels);
    const bool marginalIsTranslucent = renderer.gpuFluidRenderer().hasDrawableTranslucentFluid() &&
                                       !renderer.gpuFluidRenderer().hasDrawableOpaqueFluid();

    const auto frozenLakeFrame =
        renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, lakeExplorer, frozenLakeRelief, skyLayout,
                                  options, widthPixels, heightPixels);
    const bool frozenLakeIsOpaque = renderer.gpuFluidRenderer().hasDrawableOpaqueFluid();

    const auto marginalPatch =
        marginalFrame ? measureSurfacePatchColor(*marginalFrame, 80, 120, 160, 65) : PatchColorStatistics{};
    const auto lakePatch =
        frozenLakeFrame ? measureSurfacePatchColor(*frozenLakeFrame, 110, 125, 100, 50) : PatchColorStatistics{};

    renderer.release();

    const bool marginalLooksLikeOceanAndIce = marginalIsTranslucent && marginalPatch.meanLuminance > 30.0 &&
                                              marginalPatch.meanBlue >= marginalPatch.meanRed * 0.90;
    const bool frozenLakeLooksBrightOpaque = frozenLakeIsOpaque && lakePatch.meanLuminance > 30.0;
    const bool passed = marginalFrame != nullptr && frozenLakeFrame != nullptr && marginalLooksLikeOceanAndIce &&
                        frozenLakeLooksBrightOpaque;
    std::printf("  [gpu-617] fluid-sea-ice marginalTranslucent=%d marginalRGB=(%.1f,%.1f,%.1f L=%.1f) | "
                "frozenLakeOpaque=%d lakeLum=%.1f\n",
                marginalIsTranslucent ? 1 : 0, marginalPatch.meanRed, marginalPatch.meanGreen, marginalPatch.meanBlue,
                marginalPatch.meanLuminance, frozenLakeIsOpaque ? 1 : 0, lakePatch.meanLuminance);
    return passed;
}

[[nodiscard]] bool verifyClipmapNullGuardAndNonPlanetaryFixture(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    const render::world::PlanetSurfaceDrawOptions& options) {
    render::world::SurfaceLightingClipmap clipmap;
    if (!clipmap.initialize(graphicsDevice)) {
        return false;
    }

    const auto explorer = makeTestSurfaceExplorer(true, 12.0, 0.5 * std::numbers::pi, -0.35);
    const auto flatRelief = buildSyntheticSurfaceRelief(
        explorer, gpuMeshletsTestPlanetRadiusMeters, 8.0, 64U, 8101U,
        [](double, double, double& elevationMetersOut, float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
            elevationMetersOut = 0.0;
            temperatureKelvinOut = 288.0f;
            matteAlbedoOut = {0.36f, 0.34f, 0.31f};
        });
    const auto ridgeRelief = buildSyntheticSurfaceRelief(explorer, gpuMeshletsTestPlanetRadiusMeters, 8.0, 64U, 8102U,
                                                         [](double eastMeters, double, double& elevationMetersOut,
                                                            float& temperatureKelvinOut, glm::vec3& matteAlbedoOut) {
                                                             elevationMetersOut =
                                                                 (eastMeters > 72.0 && eastMeters < 152.0) ? 75.0 : 0.0;
                                                             temperatureKelvinOut = 288.0f;
                                                             matteAlbedoOut = {0.36f, 0.34f, 0.31f};
                                                         });

    SDL_GPUCommandBuffer* guardCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
    const bool nullGuardReturnedTrue =
        guardCommands != nullptr &&
        clipmap.update(guardCommands, explorer, gpuMeshletsTestPlanetRadiusMeters, &flatRelief,
                       {0.92f, 0.39f, 0.0f, 1.0f}, {0.0f, -1.0f, 0.0f, 0.0f}, nullptr, nullptr);
    if (guardCommands != nullptr) {
        SDL_CancelGPUCommandBuffer(guardCommands);
    }
    clipmap.finishSubmission(false);
    const bool nullGuardPreservedUninitialized =
        nullGuardReturnedTrue && !clipmap.rings()[0U].initialized && clipmap.lastUpdatedTexelCount() == 0U;
    clipmap.release();

    render::world::PlanetSurfaceRenderer renderer;
    if (!renderer.initialize(graphicsDevice)) {
        return false;
    }
    const auto lowEastSunSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.96, 0.28, 0.0}));
    const auto flatFrame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, flatRelief,
                                                     lowEastSunSky, options, 320U, 200U);
    const bool nonPlanetaryStateValid =
        renderer.sparseSignedDistanceRenderer().hasValidColumnContextClipmap() &&
        !renderer.sparseSignedDistanceRenderer().isActiveForCurrentFrame() &&
        renderer.sparseSignedDistanceRenderer().activeBandACutoutRadiusMeters() == 0.0f &&
        renderer.gpuTerrainMeshletRenderer().isReadyForCurrentFrame();
    const auto ridgeFrame = renderSurfaceAtResolution(graphicsDevice, renderer, skyTextures, explorer, ridgeRelief,
                                                      lowEastSunSky, options, 320U, 200U);
    renderer.release();

    const auto flatValley =
        flatFrame ? measureSurfacePatchColor(*flatFrame, 100, 140, 120, 45) : PatchColorStatistics{};
    const auto ridgeValley =
        ridgeFrame ? measureSurfacePatchColor(*ridgeFrame, 100, 140, 120, 45) : PatchColorStatistics{};
    const bool horizonShadowDarkenedValley =
        flatValley.meanLuminance > 20.0 && ridgeValley.meanLuminance + 6.0 < flatValley.meanLuminance;
    const bool passed = nullGuardPreservedUninitialized && nonPlanetaryStateValid && flatFrame != nullptr &&
                        ridgeFrame != nullptr && horizonShadowDarkenedValley;
    std::printf(
        "  [gpu-617] clipmap-and-nonplanetary nullGuard=%d stateOk=%d flatValleyL=%.1f ridgeShadowValleyL=%.1f\n",
        nullGuardPreservedUninitialized ? 1 : 0, nonPlanetaryStateValid ? 1 : 0, flatValley.meanLuminance,
        ridgeValley.meanLuminance);
    return passed;
}

[[nodiscard]] bool verifyGpuFluidFlowMapAndEstuaryBackwater(render::device::GraphicsDevice& graphicsDevice,
                                                            const render::world::SpaceSkyTextures& skyTextures,
                                                            const render::world::SpaceSkyLayout& skyLayout,
                                                            const render::world::PlanetSurfaceDrawOptions& options) {
    using namespace engine::surfaceExplorer;

    // 1. Verify C++ horizontal M1/M2 backwater curve continuity, flat horizontal lake surface across varying bed
    //    depths, zero Delaunay edge seam for wetWeightSum <= 0.08, and preservation of perched inland lakes.
    const double nearMouthElevation =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(0.0, 0.25, 0.0, 1.0, 6.0);
    const double midBackwaterDeepBed =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(0.5, 3.5, 0.0, 0.85, 6.0);
    const double midBackwaterShallowBed =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(2.0, 3.5, 0.0, 0.85, 6.0);
    const double dryEdgeZeroWeight =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(0.5, 3.5, 0.0, 0.0, 6.0);
    const double inlandElevation =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(8.0, 9.8, 0.0, 1.0, 6.0);
    const double perchedLake =
        detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(450.0, 475.0, 0.0, 1.0, 6.0);

    SurfaceHydrosphereReliefFields estuaryFields{};
    estuaryFields.cellWaterDepthMeters = {40.0f, 3.0f, 0.0f};
    estuaryFields.cellWaterSurfaceElevationMeters = {0.0, 0.80, 12.0};
    const auto basinMouthSide =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.75, 0.25, 0.0}, false);
    const auto basinRiverSide =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.25, 0.75, 0.0}, false);
    const auto dryEdgeBasin =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 2U, 2U}, {0.075, 0.50, 0.425}, false);
    const auto edgeTriangleA =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.50, 0.50, 0.0}, false);
    estuaryFields.cellWaterDepthMeters[2U] = 10.0f;
    estuaryFields.cellWaterSurfaceElevationMeters[2U] = 0.20;
    const auto edgeTriangleB =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.50, 0.50, 0.0}, false);

    double coastalRegionalDeepElevation = 0.5;
    double coastalRegionalShallowElevation = 1.8;
    OceanAndSeaIceSurfaceDecomposition deepDecomposition{};
    deepDecomposition.hasNearbyWaterSurface = true;
    deepDecomposition.nearbyWaterWeight = 0.85;
    deepDecomposition.waterSurfaceReferenceElevationMeters = 0.0;
    OceanAndSeaIceSurfaceDecomposition shallowDecomposition = deepDecomposition;
    applyRegionalPondedWaterSurfaceOverlay(3.0, 288.0, coastalRegionalDeepElevation, nullptr, &deepDecomposition,
                                           nullptr);
    applyRegionalPondedWaterSurfaceOverlay(1.7, 288.0, coastalRegionalShallowElevation, nullptr, &shallowDecomposition,
                                           nullptr);

    const bool backwaterMathValid =
        nearMouthElevation >= 0.0 && nearMouthElevation < 0.01 && midBackwaterDeepBed > 2.0 &&
        midBackwaterDeepBed < 3.5 && std::abs(midBackwaterDeepBed - midBackwaterShallowBed) < 1.0e-12 &&
        std::abs(dryEdgeZeroWeight - 3.5) < 1.0e-12 && std::abs(inlandElevation - 9.8) < 1.0e-9 &&
        std::abs(perchedLake - 475.0) < 1.0e-9 && basinMouthSide.valid && basinRiverSide.valid &&
        basinMouthSide.localWaterSurfaceElevationMeters < 0.20 &&
        basinMouthSide.localWaterSurfaceElevationMeters < basinRiverSide.localWaterSurfaceElevationMeters &&
        dryEdgeBasin.valid && dryEdgeBasin.nearbyWaterWeight == 0.0 &&
        std::abs(edgeTriangleA.localWaterSurfaceElevationMeters - edgeTriangleB.localWaterSurfaceElevationMeters) <
            1.0e-12 &&
        coastalRegionalDeepElevation > 2.0 && coastalRegionalDeepElevation < 3.5 &&
        std::abs(coastalRegionalDeepElevation - coastalRegionalShallowElevation) < 1.0e-12;

    // 2. Build an authentic coastal HumusCanopyFloor terrestrial river pouring directly into an open liquid ocean
    //    basin so ColumnContextClipmap populates BOTH real isTerrestrialFluid river cells (non-zero flow velocity)
    //    AND adjacent open-ocean wave cells within the rendered estuary viewport.
    const auto baseExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.30);
    auto forestFixture = buildShowcaseReliefForArchetype("forest", baseExplorer);
    SurfaceRelief estuaryRelief = std::move(forestFixture.relief);
    auto planetary = std::const_pointer_cast<PlanetarySurfaceRelief>(estuaryRelief.planetaryCells);
    const auto& grid = *planetary->grid;
    const std::size_t cellCount = grid.totalCellCount;
    const auto& gullyPose = forestFixture.poses.front();
    // Locate an exact active terrestrial river column directly via ColumnContextClipmap before placing the coastline
    // 6 m downstream along its true flow vector so the river pours straight into the open ocean basin.
    glm::dvec2 riverPointChart = gullyPose.chartMeters;
    glm::dvec2 alongStreamUnit =
        glm::normalize(glm::dvec2{std::sin(gullyPose.yawRadians), -std::cos(gullyPose.yawRadians)});
    {
        std::uint32_t probeHint = invalidDelaunayTriangleHint;
        engine::terrainArchetypes::DirectColumnTriangleCache probeCache{};
        float bestSpeed = -1.0f;
        for (int southOffset = -60; southOffset <= 60; southOffset += 4) {
            for (int eastOffset = -60; eastOffset <= 60; eastOffset += 4) {
                const glm::dvec2 candidateChart = gullyPose.chartMeters + glm::dvec2{static_cast<double>(eastOffset),
                                                                                     static_cast<double>(southOffset)};
                const auto sampled = terrain::sparseSdf::sampleColumnContextClipmapCell(
                    candidateChart.x, candidateChart.y, 1.0f, baseExplorer, estuaryRelief,
                    gpuMeshletsTestPlanetRadiusMeters, true, nullptr, probeHint, probeCache, {}, true);
                const std::uint32_t flags = (sampled.cell.packedMetadata >> 24U) & 0xFFU;
                const bool isActiveTerrestrial =
                    (flags & terrain::sparseSdf::sparseSdfColumnFlagHasActiveFluidSurface) != 0U &&
                    (flags & terrain::sparseSdf::sparseSdfColumnFlagIsTerrestrialFluid) != 0U;
                if (isActiveTerrestrial && sampled.cell.fluidOpticsAndVelocity.w > bestSpeed) {
                    bestSpeed = sampled.cell.fluidOpticsAndVelocity.w;
                    riverPointChart = candidateChart;
                    const glm::dvec2 flowChart{sampled.cell.fluidWaveAndFlow.z, sampled.cell.fluidWaveAndFlow.w};
                    if (glm::length(flowChart) > 1.0e-4) {
                        alongStreamUnit = glm::normalize(flowChart);
                    }
                }
            }
        }
    }
    const glm::dvec2 mouthChart = riverPointChart + alongStreamUnit * 6.0;
    const auto chartToDirection = [&](glm::dvec2 chartMeters) noexcept {
        return glm::normalize(baseExplorer.up +
                              baseExplorer.east * (chartMeters.x / gpuMeshletsTestPlanetRadiusMeters) +
                              baseExplorer.south * (chartMeters.y / gpuMeshletsTestPlanetRadiusMeters));
    };
    const glm::dvec3 mouthDirection = chartToDirection(mouthChart);
    const glm::dvec3 offshoreAxisWorld =
        glm::normalize(baseExplorer.east * alongStreamUnit.x + baseExplorer.south * alongStreamUnit.y);

    // Tilt the coastal shelf linearly along the brook axis with exact zero barycentric elevation right at mouthChart,
    // so upstream cells remain terrestrial river (isTerrestrialFluid == true) and downstream cells submerge into
    // open wave-bearing ocean at 0.0 m.
    std::vector<double> rawTiltedElevations(cellCount, 0.0);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const auto& cellCore = grid.cellDirections[cellIndex];
        const glm::dvec3 cellDirection{cellCore.coordinateX, cellCore.coordinateY, cellCore.coordinateZ};
        const double signedOffshoreMeters =
            glm::dot(cellDirection - mouthDirection, offshoreAxisWorld) * gpuMeshletsTestPlanetRadiusMeters;
        rawTiltedElevations[cellIndex] = -0.04 * signedOffshoreMeters;
    }
    std::uint32_t mouthHint = invalidDelaunayTriangleHint;
    const auto mouthLocation = world::voronoiSphere::locateDelaunayBarycentricWithHint(
        grid, core::Vector3Double{mouthDirection.x, mouthDirection.y, mouthDirection.z}, mouthHint);
    const double mouthElevationOffset =
        mouthLocation.barycentricWeights[0U] * rawTiltedElevations[mouthLocation.vertexCellIndices[0U]] +
        mouthLocation.barycentricWeights[1U] * rawTiltedElevations[mouthLocation.vertexCellIndices[1U]] +
        mouthLocation.barycentricWeights[2U] * rawTiltedElevations[mouthLocation.vertexCellIndices[2U]];
    auto mutableColumns =
        std::const_pointer_cast<simulation::planetColumns::PlanetColumns>(planetary->processFields.sourceColumns);
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double elevationMeters = rawTiltedElevations[cellIndex] - mouthElevationOffset;
        planetary->cellElevationsMeters[cellIndex] = elevationMeters;
        planetary->cellColumns[cellIndex] = makeSurfaceVoxelColumn(elevationMeters);
        if (mutableColumns != nullptr) {
            mutableColumns->elevationMeters[cellIndex] = elevationMeters;
        }
        if (elevationMeters < 0.0) {
            planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = static_cast<float>(-elevationMeters);
            planetary->hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = 0.0;
            planetary->hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] = 1.15f;
            planetary->hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] = 7.5f;
        } else {
            planetary->hydrosphere.cellWaterDepthMeters[cellIndex] = 0.0f;
            planetary->hydrosphere.cellWaterSurfaceElevationMeters[cellIndex] = elevationMeters;
            planetary->hydrosphere.cellOceanSignificantWaveHeightMeters[cellIndex] = 0.0f;
            planetary->hydrosphere.cellOceanPeakWavePeriodSeconds[cellIndex] = 0.0f;
        }
    }
    refreshPlanetarySurfaceReliefBounds(*planetary);
    estuaryRelief.sourceMatterRevision = 7629U;
    estuaryRelief.baseRevision = 7629U;
    estuaryRelief.revision = 7629U;

    const glm::dvec2 cameraChart = mouthChart - alongStreamUnit * 20.0;
    const double lookYawRadians = std::atan2(alongStreamUnit.x, -alongStreamUnit.y);
    const auto estuaryExplorer =
        makeTestSurfaceExplorer(true, 16.0, lookYawRadians, -0.34, {cameraChart.x, cameraChart.y});

    // Verify directly via ColumnContextClipmap sampling that the viewport contains BOTH active terrestrial flowing
    // river columns (isTerrestrialFluid == true, speed > 0.1 m/s) AND active open-ocean wave columns.
    std::uint32_t terrestrialRiverCellCount = 0U;
    std::uint32_t openOceanCellCount = 0U;
    float maximumTerrestrialFlowSpeed = 0.0f;
    {
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        engine::terrainArchetypes::DirectColumnTriangleCache triangleCache{};
        for (int alongStep = -32; alongStep <= 32; alongStep += 2) {
            for (int acrossStep = -18; acrossStep <= 18; acrossStep += 2) {
                const glm::dvec2 probeWorldChart =
                    mouthChart + alongStreamUnit * static_cast<double>(alongStep) +
                    glm::dvec2{-alongStreamUnit.y, alongStreamUnit.x} * static_cast<double>(acrossStep);
                const auto sampled = terrain::sparseSdf::sampleColumnContextClipmapCell(
                    probeWorldChart.x, probeWorldChart.y, 1.0f, estuaryExplorer, estuaryRelief,
                    gpuMeshletsTestPlanetRadiusMeters, true, nullptr, triangleHint, triangleCache, {}, true);
                const std::uint32_t flags = (sampled.cell.packedMetadata >> 24U) & 0xFFU;
                if ((flags & terrain::sparseSdf::sparseSdfColumnFlagHasActiveFluidSurface) == 0U) {
                    continue;
                }
                if ((flags & terrain::sparseSdf::sparseSdfColumnFlagIsTerrestrialFluid) != 0U) {
                    ++terrestrialRiverCellCount;
                    maximumTerrestrialFlowSpeed =
                        std::max(maximumTerrestrialFlowSpeed, sampled.cell.fluidOpticsAndVelocity.w);
                } else if (sampled.cell.fluidWaveAndFlow.x > 0.05f) {
                    ++openOceanCellCount;
                }
            }
        }
    }

    render::world::PlanetSurfaceRenderer rendererOne;
    render::world::PlanetSurfaceRenderer rendererTwo;
    if (!rendererOne.initialize(graphicsDevice) || !rendererTwo.initialize(graphicsDevice)) {
        rendererOne.release();
        rendererTwo.release();
        return false;
    }
    const auto frameOne = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, estuaryExplorer,
                                                    estuaryRelief, skyLayout, options, 320U, 200U);
    const auto frameTwo = renderSurfaceAtResolution(graphicsDevice, rendererTwo, skyTextures, estuaryExplorer,
                                                    estuaryRelief, skyLayout, options, 320U, 200U);
    const bool hasTranslucentFluid = rendererOne.gpuFluidRenderer().hasDrawableTranslucentFluid() &&
                                     rendererTwo.gpuFluidRenderer().hasDrawableTranslucentFluid();
    const SurfaceFrameComparison replayComparison =
        (frameOne && frameTwo) ? compareSurfaceFrames(*frameOne, *frameTwo, 8.0) : SurfaceFrameComparison{};
    const PatchColorStatistics riverPatch =
        frameOne ? measureSurfacePatchColor(*frameOne, 80, 105, 160, 75) : PatchColorStatistics{};
    rendererOne.release();
    rendererTwo.release();

    const bool exercisedTerrestrialEstuary =
        terrestrialRiverCellCount > 0U && openOceanCellCount > 0U && maximumTerrestrialFlowSpeed > 0.1f;
    const bool gpuRenderValid =
        exercisedTerrestrialEstuary && frameOne != nullptr && frameTwo != nullptr && hasTranslucentFluid &&
        std::isfinite(riverPatch.meanLuminance) && riverPatch.meanLuminance > 15.0 &&
        replayComparison.meanAbsoluteChannelDifference == 0.0 && replayComparison.largeDivergencePixelCount == 0U;
    std::printf(
        "  [gpu-629] river-flow-estuary backwaterMath=%d riverCells=%u oceanCells=%u maxSpeed=%.2f translucent=%d "
        "riverLum=%.1f replayDiff=%.4f\n",
        backwaterMathValid ? 1 : 0, terrestrialRiverCellCount, openOceanCellCount, maximumTerrestrialFlowSpeed,
        hasTranslucentFluid ? 1 : 0, riverPatch.meanLuminance, replayComparison.meanAbsoluteChannelDifference);
    return backwaterMathValid && gpuRenderValid;
}

[[nodiscard]] bool verifyCollisionBubbleGpuReadbackEvenOddParity(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceRelief& ruggedRelief, const render::world::SpaceSkyLayout& skyLayout,
    const render::world::PlanetSurfaceDrawOptions& options) {
    render::world::PlanetSurfaceRenderer rendererA;
    render::world::PlanetSurfaceRenderer rendererB;
    if (!rendererA.initialize(graphicsDevice) || !rendererB.initialize(graphicsDevice)) {
        rendererA.release();
        rendererB.release();
        return false;
    }

    // 1. Render two synchronous bubbles shifted by exactly +0.5 m (1 voxel = odd-parity X shift!) over sloped rugged
    //    terrain so every overlapping world sample is evaluated as an EVEN X column in one bubble (low 16 bits) and an
    //    ODD X column in the other bubble (high 16 bits) — proving zero write-only |= UB corruption!
    const auto walkingExplorerA = makeTestSurfaceExplorer(false, 0.0, 0.5 * std::numbers::pi, -0.15, {68.0, 0.0});
    const auto walkingExplorerB = makeTestSurfaceExplorer(false, 0.0, 0.5 * std::numbers::pi, -0.15, {68.5, 0.0});
    render::world::PlanetSurfaceDrawOptions syncOptions = options;
    syncOptions.allowProgressiveChunkStreaming = false;
    const auto frameA = renderSurfaceAtResolution(graphicsDevice, rendererA, skyTextures, walkingExplorerA,
                                                  ruggedRelief, skyLayout, syncOptions, 320U, 200U);
    const auto frameB = renderSurfaceAtResolution(graphicsDevice, rendererB, skyTextures, walkingExplorerB,
                                                  ruggedRelief, skyLayout, syncOptions, 320U, 200U);
    const auto bubbleA = rendererA.sparseSignedDistanceRenderer().latestCollisionField();
    const auto bubbleB = rendererB.sparseSignedDistanceRenderer().latestCollisionField();

    bool layoutAndFiniteValid = frameA != nullptr && frameB != nullptr && bubbleA != nullptr && bubbleB != nullptr &&
                                bubbleA->isReady() && bubbleB->isReady() && bubbleA->authoritativeGpuVolumetricField &&
                                bubbleB->authoritativeGpuVolumetricField &&
                                bubbleA->samplesX == engine::surfaceExplorer::localCollisionFieldSamplesX &&
                                bubbleA->samplesY == engine::surfaceExplorer::localCollisionFieldSamplesY &&
                                bubbleA->samplesZ == engine::surfaceExplorer::localCollisionFieldSamplesZ &&
                                bubbleB->samplesX == bubbleA->samplesX && bubbleB->samplesY == bubbleA->samplesY &&
                                bubbleB->samplesZ == bubbleA->samplesZ;
    bool hasSolidSamples = false;
    bool hasAirSamples = false;
    double evenVerticalDeltaSum = 0.0;
    double oddVerticalDeltaSum = 0.0;
    std::size_t evenVerticalCount = 0U;
    std::size_t oddVerticalCount = 0U;
    double maximumEvenOddParityMismatchMeters = 999.0;
    std::size_t comparedOverlapSamples = 0U;
    int originShiftX = 0;

    if (layoutAndFiniteValid) {
        const double spacingMeters = bubbleA->voxelSpacingMeters;
        originShiftX = static_cast<int>(
            std::llround((bubbleB->originChartMeters.x - bubbleA->originChartMeters.x) / spacingMeters));
        const int originShiftY = static_cast<int>(
            std::llround((bubbleB->originChartMeters.y - bubbleA->originChartMeters.y) / spacingMeters));
        const int originShiftZ = static_cast<int>(
            std::llround((bubbleB->originChartMeters.z - bubbleA->originChartMeters.z) / spacingMeters));
        maximumEvenOddParityMismatchMeters = 0.0;

        for (std::uint32_t indexZ = 0U; indexZ < bubbleA->samplesZ; ++indexZ) {
            for (std::uint32_t indexY = 0U; indexY < bubbleA->samplesY; ++indexY) {
                for (std::uint32_t indexX = 0U; indexX < bubbleA->samplesX; ++indexX) {
                    const float valueA = bubbleA->sampleGridCornerMeters(indexX, indexY, indexZ);
                    const float valueB = bubbleB->sampleGridCornerMeters(indexX, indexY, indexZ);
                    if (!std::isfinite(valueA) || !std::isfinite(valueB)) {
                        layoutAndFiniteValid = false;
                        break;
                    }
                    hasSolidSamples |= (valueA < -0.25f);
                    hasAirSamples |= (valueA > 0.25f);
                    if (indexY + 1U < bubbleA->samplesY) {
                        const float aboveMeters = bubbleA->sampleGridCornerMeters(indexX, indexY + 1U, indexZ);
                        const double verticalDeltaMeters =
                            static_cast<double>(aboveMeters) - static_cast<double>(valueA);
                        if ((indexX & 1U) == 1U) {
                            oddVerticalDeltaSum += verticalDeltaMeters;
                            ++oddVerticalCount;
                        } else {
                            evenVerticalDeltaSum += verticalDeltaMeters;
                            ++evenVerticalCount;
                        }
                    }
                    const int mappedX = static_cast<int>(indexX) - originShiftX;
                    const int mappedY = static_cast<int>(indexY) - originShiftY;
                    const int mappedZ = static_cast<int>(indexZ) - originShiftZ;
                    if (mappedX >= 0 && mappedX < static_cast<int>(bubbleB->samplesX) && mappedY >= 0 &&
                        mappedY < static_cast<int>(bubbleB->samplesY) && mappedZ >= 0 &&
                        mappedZ < static_cast<int>(bubbleB->samplesZ)) {
                        const float overlappingB = bubbleB->sampleGridCornerMeters(static_cast<std::uint32_t>(mappedX),
                                                                                   static_cast<std::uint32_t>(mappedY),
                                                                                   static_cast<std::uint32_t>(mappedZ));
                        maximumEvenOddParityMismatchMeters =
                            std::max(maximumEvenOddParityMismatchMeters,
                                     std::abs(static_cast<double>(valueA) - static_cast<double>(overlappingB)));
                        ++comparedOverlapSamples;
                    }
                }
            }
        }
    }
    const double evenMeanVerticalDelta =
        evenVerticalCount > 0U ? (evenVerticalDeltaSum / static_cast<double>(evenVerticalCount)) : 0.0;
    const double oddMeanVerticalDelta =
        oddVerticalCount > 0U ? (oddVerticalDeltaSum / static_cast<double>(oddVerticalCount)) : 0.0;

    // 2. Verify near-terrain FLY mode pre-warms a live 3D GPU collision bubble asynchronously with zero blocking wait.
    render::world::PlanetSurfaceRenderer flightRenderer;
    bool flightWarmupReady = false;
    if (flightRenderer.initialize(graphicsDevice)) {
        render::world::PlanetSurfaceDrawOptions progressiveOptions = options;
        progressiveOptions.allowProgressiveChunkStreaming = true;
        const auto flightExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.20, {68.0, 0.0});
        const auto flightFrame = renderSurfaceAtResolution(graphicsDevice, flightRenderer, skyTextures, flightExplorer,
                                                           ruggedRelief, skyLayout, progressiveOptions, 320U, 200U);
        const auto initialTelemetry = flightRenderer.collisionBubbleReadbackTelemetry();
        const auto pollDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(3);
        while (std::chrono::steady_clock::now() < pollDeadline &&
               flightRenderer.sparseSignedDistanceRenderer().latestCollisionField() == nullptr) {
            flightRenderer.pollCompletedReadbacks();
            std::this_thread::sleep_for(std::chrono::milliseconds(1));
        }
        const auto flightBubble = flightRenderer.sparseSignedDistanceRenderer().latestCollisionField();
        const auto finalTelemetry = flightRenderer.collisionBubbleReadbackTelemetry();
        flightWarmupReady = flightFrame != nullptr && initialTelemetry.blockingFenceWaitCount == 0U &&
                            initialTelemetry.mainThreadReadbackWaitMilliseconds == 0.0 &&
                            finalTelemetry.blockingFenceWaitCount == 0U &&
                            finalTelemetry.mainThreadReadbackWaitMilliseconds == 0.0 && flightBubble != nullptr &&
                            flightBubble->isReady() && flightBubble->authoritativeGpuVolumetricField &&
                            flightBubble->samplesY == engine::surfaceExplorer::localCollisionFieldSamplesY;
        flightRenderer.release();
    }

    rendererA.release();
    rendererB.release();

    const bool evenOddParityValid = hasSolidSamples && hasAirSamples && (std::abs(originShiftX) % 2 == 1) &&
                                    comparedOverlapSamples > 50'000U && maximumEvenOddParityMismatchMeters < 0.05 &&
                                    evenMeanVerticalDelta > 0.20 && oddMeanVerticalDelta > 0.20 &&
                                    std::abs(oddMeanVerticalDelta - evenMeanVerticalDelta) < 0.05;
    const bool passed = layoutAndFiniteValid && evenOddParityValid && flightWarmupReady;
    std::printf(
        "  [gpu-636] collision-bubble-parity valid=%d solid=%d air=%d shiftX=%d overlap=%zu maxParityDiff=%.4fm "
        "dY=(even=%.3f,odd=%.3f) flightWarm=%d\n",
        layoutAndFiniteValid ? 1 : 0, hasSolidSamples ? 1 : 0, hasAirSamples ? 1 : 0, originShiftX,
        comparedOverlapSamples, maximumEvenOddParityMismatchMeters, evenMeanVerticalDelta, oddMeanVerticalDelta,
        flightWarmupReady ? 1 : 0);
    return passed;
}

[[nodiscard]] bool verifyPendingInitialVolumetricSettleAndAirborneTrigger() {
    using namespace engine::surfaceExplorer;

    // 1. Verify StepDesktopSurfaceMotion airborne predicate triggers hands-off settling whenever !grounded,
    //    even at negative/zero 2.5D altitude (e.g. carved 3D canyon) with zero WASD input.
    SurfaceExplorer idleGroundedExplorer{};
    idleGroundedExplorer.flying = false;
    idleGroundedExplorer.grounded = true;
    idleGroundedExplorer.altitudeMeters = 0.0;
    idleGroundedExplorer.radialVelocityMetersPerSecond = 0.0;

    SurfaceExplorer ungroundedCanyonExplorer = idleGroundedExplorer;
    ungroundedCanyonExplorer.grounded = false;
    ungroundedCanyonExplorer.altitudeMeters = -12.0;

    SurfaceExplorer idleFlyingExplorer = ungroundedCanyonExplorer;
    idleFlyingExplorer.flying = true;

    const SurfaceMotion zeroMotion{};
    const bool predicateValid = !shouldStepDesktopSurfaceExplorerMotion(idleGroundedExplorer, zeroMotion) &&
                                shouldStepDesktopSurfaceExplorerMotion(ungroundedCanyonExplorer, zeroMotion) &&
                                !shouldStepDesktopSurfaceExplorerMotion(idleFlyingExplorer, zeroMotion);

    // 2. Verify PlanetControl sets pendingInitialVolumetricSettle on walking enterLocalSurface & teleportSurface,
    //    leaves grounded untouched for headless non-GPU fields, and clears grounded once on the first authoritative GPU
    //    SDF field so desktop motion settles onto 3D SDF terrain hands-off!
    PlanetControl control;
    engine::planetRun::Configuration configuration{};
    configuration.seed = 636U;
    configuration.surfaceRefinements = 2U;
    configuration.stepCount = 10U;
    configuration.targetStep = 10U;
    configuration.potentialTemperatureKelvin = 1620.0;
    configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
    if (!control.start(configuration)) {
        return false;
    }
    const auto waitDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(10);
    while (std::chrono::steady_clock::now() < waitDeadline) {
        static_cast<void>(control.pollBackgroundState());
        const auto status = control.read();
        if (status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
            break;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    if (!control.enterLocalSurface(core::Vector3Double{0.0, 1.0, 0.0}, false, 0.0)) {
        return false;
    }
    const bool groundedBeforeGpuField = control.surfaceState().explorer.grounded;
    const auto makeField = [&](bool authoritativeGpu, std::uint64_t revision) {
        auto field = std::make_shared<LocalSignedDistanceCollisionField>();
        field->originChartMeters = {-12.0, -4.0, -12.0};
        field->chartUp = control.surfaceState().explorer.up;
        field->chartEast = control.surfaceState().explorer.east;
        field->planetRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
        field->fieldRevision = revision;
        field->authoritativeGpuVolumetricField = authoritativeGpu;
        field->signedDistanceHalfValues.assign(localCollisionFieldTotalSampleCount, encodeFloatToBinary16(1.0f));
        field->valid = true;
        return field;
    };

    // Headless non-GPU field must preserve grounded = true.
    control.updateLocalSignedDistanceCollisionField(makeField(false, 1U));
    const bool headlessPreservedGrounded = control.surfaceState().explorer.grounded;

    // First authoritative GPU field triggers hands-off settle by clearing grounded = false.
    control.updateLocalSignedDistanceCollisionField(makeField(true, 2U));
    const bool gpuClearedGroundedOnLanding =
        !control.surfaceState().explorer.grounded &&
        shouldStepDesktopSurfaceExplorerMotion(control.surfaceState().explorer, zeroMotion);

    // Stepping clears pendingInitialVolumetricSettle; subsequent GPU fields must NOT re-trigger ungrounded state.
    const bool stepped = control.stepSurfaceMotion(zeroMotion, 1.0 / 60.0).has_value();
    const bool teleported = control.teleportSurface(core::Vector3Double{1.0, 0.0, 0.0}).has_value();
    const bool groundedAfterTeleportBeforeGpu = control.surfaceState().explorer.grounded;
    control.updateLocalSignedDistanceCollisionField(makeField(true, 3U));
    const bool gpuClearedGroundedAfterTeleport = !control.surfaceState().explorer.grounded;

    const bool passed = predicateValid && groundedBeforeGpuField && headlessPreservedGrounded &&
                        gpuClearedGroundedOnLanding && stepped && teleported && groundedAfterTeleportBeforeGpu &&
                        gpuClearedGroundedAfterTeleport;
    std::printf(
        "  [gpu-636] volumetric-settle predicate=%d beforeGpu=%d headlessKept=%d landingSettle=%d teleportSettle=%d\n",
        predicateValid ? 1 : 0, groundedBeforeGpuField ? 1 : 0, headlessPreservedGrounded ? 1 : 0,
        gpuClearedGroundedOnLanding ? 1 : 0, gpuClearedGroundedAfterTeleport ? 1 : 0);
    return passed;
}

struct EnclosedSkyHoleMetrics {
    std::uint32_t enclosedSkyPixelCount = 0U;
    std::uint32_t sameSurfaceEnclosedSkyPixelCount = 0U;
    std::uint32_t depthPositiveWithoutChannelCount = 0U;
};

[[nodiscard]] EnclosedSkyHoleMetrics measureEnclosedSkyHoles(const std::vector<ResolvedSurfaceReadbackPixel>& samples,
                                                             const std::vector<float>& depthValues,
                                                             std::uint32_t widthPixels, std::uint32_t heightPixels) {
    EnclosedSkyHoleMetrics metrics{};
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    if (widthPixels == 0U || heightPixels == 0U || samples.size() != pixelCount || depthValues.size() != pixelCount) {
        metrics.enclosedSkyPixelCount = 1U;
        metrics.sameSurfaceEnclosedSkyPixelCount = 1U;
        return metrics;
    }
    std::vector<std::uint8_t> skyMask(pixelCount, 0U);
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        const bool depthIsZero = !(depthValues[pixelIndex] > 0.0f);
        const std::uint32_t resolvedChannel = unpackResolvedChannelIdentifier(samples[pixelIndex]);
        if (!depthIsZero && resolvedChannel == 0U) {
            ++metrics.depthPositiveWithoutChannelCount;
        }
        if (depthIsZero || resolvedChannel == 0U) {
            skyMask[pixelIndex] = 1U;
        }
    }
    std::vector<std::uint8_t> borderReachableSky(pixelCount, 0U);
    std::vector<std::uint32_t> floodQueue;
    floodQueue.reserve(pixelCount / 2U);
    for (std::uint32_t coordinateX = 0U; coordinateX < widthPixels; ++coordinateX) {
        if (skyMask[coordinateX] != 0U) {
            borderReachableSky[coordinateX] = 1U;
            floodQueue.push_back(coordinateX);
        }
    }
    for (std::size_t queueHead = 0U; queueHead < floodQueue.size(); ++queueHead) {
        const std::uint32_t currentIndex = floodQueue[queueHead];
        const std::uint32_t coordinateX = currentIndex % widthPixels;
        const std::uint32_t coordinateY = currentIndex / widthPixels;
        const auto enqueueNeighbor = [&](std::uint32_t neighborX, std::uint32_t neighborY) {
            const std::uint32_t neighborIndex = neighborY * widthPixels + neighborX;
            if (skyMask[neighborIndex] != 0U && borderReachableSky[neighborIndex] == 0U) {
                borderReachableSky[neighborIndex] = 1U;
                floodQueue.push_back(neighborIndex);
            }
        };
        if (coordinateX > 0U) {
            enqueueNeighbor(coordinateX - 1U, coordinateY);
        }
        if (coordinateX + 1U < widthPixels) {
            enqueueNeighbor(coordinateX + 1U, coordinateY);
        }
        if (coordinateY > 0U) {
            enqueueNeighbor(coordinateX, coordinateY - 1U);
        }
        if (coordinateY + 1U < heightPixels) {
            enqueueNeighbor(coordinateX, coordinateY + 1U);
        }
    }
    // Classify each enclosed sky component: true cliff tunneling or Band A<->B seam cracks have all perimeter
    // terrain neighbors at similar depth (max/min reverse-Z depth <= 2x), whereas a genuine 3D parallax sky keyhole
    // between a foreground overhanging massif (~125 m) and a distant mountain ridge (~1.4 km) spans >2x depth jump.
    std::vector<std::uint8_t> visitedEnclosed(pixelCount, 0U);
    std::vector<std::uint32_t> componentQueue;
    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
        if (skyMask[pixelIndex] == 0U || borderReachableSky[pixelIndex] != 0U || visitedEnclosed[pixelIndex] != 0U) {
            continue;
        }
        componentQueue.clear();
        visitedEnclosed[pixelIndex] = 1U;
        componentQueue.push_back(static_cast<std::uint32_t>(pixelIndex));
        float minimumBoundaryDepth = std::numeric_limits<float>::max();
        float maximumBoundaryDepth = 0.0f;
        for (std::size_t queueHead = 0U; queueHead < componentQueue.size(); ++queueHead) {
            const std::uint32_t currentIndex = componentQueue[queueHead];
            const std::uint32_t coordinateX = currentIndex % widthPixels;
            const std::uint32_t coordinateY = currentIndex / widthPixels;
            const auto inspectNeighbor = [&](std::uint32_t neighborX, std::uint32_t neighborY) {
                const std::uint32_t neighborIndex = neighborY * widthPixels + neighborX;
                if (skyMask[neighborIndex] != 0U) {
                    if (borderReachableSky[neighborIndex] == 0U && visitedEnclosed[neighborIndex] == 0U) {
                        visitedEnclosed[neighborIndex] = 1U;
                        componentQueue.push_back(neighborIndex);
                    }
                } else {
                    const float boundaryDepth = depthValues[neighborIndex];
                    if (boundaryDepth > 0.0f) {
                        minimumBoundaryDepth = std::min(minimumBoundaryDepth, boundaryDepth);
                        maximumBoundaryDepth = std::max(maximumBoundaryDepth, boundaryDepth);
                    }
                }
            };
            if (coordinateX > 0U) {
                inspectNeighbor(coordinateX - 1U, coordinateY);
            }
            if (coordinateX + 1U < widthPixels) {
                inspectNeighbor(coordinateX + 1U, coordinateY);
            }
            if (coordinateY > 0U) {
                inspectNeighbor(coordinateX, coordinateY - 1U);
            }
            if (coordinateY + 1U < heightPixels) {
                inspectNeighbor(coordinateX, coordinateY + 1U);
            }
        }
        const auto componentSize = static_cast<std::uint32_t>(componentQueue.size());
        metrics.enclosedSkyPixelCount += componentSize;
        if (!(minimumBoundaryDepth < std::numeric_limits<float>::max() &&
              maximumBoundaryDepth > minimumBoundaryDepth * 2.0f)) {
            metrics.sameSurfaceEnclosedSkyPixelCount += componentSize;
        }
    }
    return metrics;
}

[[nodiscard]] bool verifySteepMassifWatertightBandABAndBackfaceConeCulling(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    const render::world::SpaceSkyLayout& skyLayout, const render::world::PlanetSurfaceDrawOptions& baseOptions) {
    // 1. Regression for Issue #652 Root Cause #1: non-1-Lipschitz 2.5D SDF tunneling through sheer vertical rock
    //    massifs inside Band A (0..142 m) across both cold-baked bricks and progressive 1-frame-per-step streaming.
    bool realMassifPassed = false;
    std::uint32_t worstRealColdHolePixels = 0U;
    std::uint32_t worstRealColdSameSurfaceHolePixels = 0U;
    std::uint32_t worstRealStreamHolePixels = 0U;
    std::uint32_t worstRealDroppedMeshletPixels = 0U;
    std::uint32_t realDepthChannelMismatchCount = 0U;
    {
        PlanetControl control;
        engine::planetRun::Configuration configuration{};
        configuration.seed = 597ULL;
        configuration.surfaceRefinements = 6U;
        configuration.stepCount = 4568U;
        configuration.targetStep = 4568U;
        configuration.potentialTemperatureKelvin = 1620.0;
        configuration.initializationMode = engine::planetRun::PlanetInitializationMode::SandboxShowcase;
        bool planetReady = static_cast<bool>(control.start(configuration));
        if (planetReady) {
            const auto waitDeadline = std::chrono::steady_clock::now() + std::chrono::seconds(30);
            planetReady = false;
            while (std::chrono::steady_clock::now() < waitDeadline) {
                static_cast<void>(control.pollBackgroundState());
                const auto status = control.read();
                if (status.snapshot != nullptr && status.phase != engine::planetRun::Phase::running) {
                    planetReady = true;
                    break;
                }
                std::this_thread::sleep_for(std::chrono::milliseconds(5));
            }
        }
        const auto targetDirection = simulation::sphere::computeDirectionFromGeographicDegrees(-40.46, -72.43);
        const bool enteredSurface =
            planetReady && static_cast<bool>(control.enterLocalSurface(core::Vector3Double{targetDirection.coordinateX,
                                                                                           targetDirection.coordinateY,
                                                                                           targetDirection.coordinateZ},
                                                                       true, 19.2));
        const auto relief = enteredSurface ? control.surfaceState().relief : decltype(control.surfaceState().relief){};
        if (relief != nullptr && relief->planetaryCells != nullptr) {
            const double radiusMeters = relief->planetaryCells->referenceRadiusMeters;
            render::world::PlanetSurfaceRenderer streamRenderer;
            render::world::PlanetSurfaceRenderer coldRenderer;
            if (streamRenderer.initialize(graphicsDevice) && coldRenderer.initialize(graphicsDevice)) {
                const auto baseExplorer = control.surfaceState().explorer;
                const auto daylightSky = makeDirectionalSunSkyLayout(
                    glm::normalize(baseExplorer.up * 0.72 + baseExplorer.east * 0.55 + baseExplorer.south * 0.42));
                render::world::PlanetSurfaceDrawOptions streamOptions = baseOptions;
                streamOptions.allowProgressiveChunkStreaming = true;
                streamOptions.temporalAntialiasingEnabled = false;
                render::world::PlanetSurfaceDrawOptions coldOptions = baseOptions;
                coldOptions.allowProgressiveChunkStreaming = false;
                coldOptions.temporalAntialiasingEnabled = false;

                constexpr std::uint32_t widthPixels = 640U;
                constexpr std::uint32_t heightPixels = 360U;
                const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
                SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
                bool allFramesRendered = depthTarget != nullptr;

                // Warm up progressive Ring 3 activation just prior to the steep-pillar poses so both cold and
                // streaming renderers have Band A active while flying past the towering rock massifs.
                for (int warmupIndex = 0; warmupIndex < 16 && allFramesRendered; ++warmupIndex) {
                    auto warmupExplorer = baseExplorer;
                    warmupExplorer.flying = true;
                    const double warmupAngle = 38.0 * (std::numbers::pi / 12.0);
                    warmupExplorer.yawRadians = warmupAngle;
                    warmupExplorer.pitchRadians = 0.0;
                    warmupExplorer.altitudeMeters = 19.2;
                    warmupExplorer.chartMeters = {
                        std::cos(warmupAngle * 0.5) * 38.0 * 8.0,
                        std::sin(warmupAngle * 0.5) * 38.0 * 8.0,
                    };
                    auto warmupFrame =
                        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                         return streamRenderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                                    warmupExplorer, radiusMeters, aspectRatio,
                                                                    daylightSky, relief.get(), streamOptions);
                                     });
                    streamRenderer.finishSubmission(static_cast<bool>(warmupFrame));
                    allFramesRendered &= (warmupFrame != nullptr);
                    if (streamRenderer.sparseSignedDistanceRenderer().isActiveForCurrentFrame()) {
                        break;
                    }
                }
                const bool streamingBandAActivated =
                    streamRenderer.sparseSignedDistanceRenderer().isActiveForCurrentFrame();

                for (const int poseStepIndex : {39, 40, 41, 43, 44}) {
                    auto explorer = baseExplorer;
                    explorer.flying = true;
                    const double headingRadians = static_cast<double>(poseStepIndex) * (std::numbers::pi / 12.0);
                    explorer.yawRadians = headingRadians;
                    explorer.pitchRadians =
                        (poseStepIndex % 4 == 0)
                            ? 0.12
                            : ((poseStepIndex % 4 == 1) ? 0.0 : ((poseStepIndex % 4 == 2) ? -0.18 : 0.24));
                    explorer.altitudeMeters =
                        (poseStepIndex % 3 == 0) ? 19.2 : ((poseStepIndex % 3 == 1) ? 12.0 : 28.0);
                    explorer.chartMeters = {
                        std::cos(headingRadians * 0.5) * static_cast<double>(poseStepIndex) * 8.0,
                        std::sin(headingRadians * 0.5) * static_cast<double>(poseStepIndex) * 8.0,
                    };

                    auto streamFrame =
                        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                         return streamRenderer.draw(commands, colorTarget, depthTarget, skyTextures,
                                                                    explorer, radiusMeters, aspectRatio, daylightSky,
                                                                    relief.get(), streamOptions);
                                     });
                    streamRenderer.finishSubmission(static_cast<bool>(streamFrame));
                    std::vector<ResolvedSurfaceReadbackPixel> streamSamples;
                    std::vector<float> streamDepths;
                    const bool streamReadbackOk = downloadResolvedSurfaceSamples(
                        graphicsDevice, streamRenderer, widthPixels, heightPixels, streamSamples, &streamDepths);

                    auto coldFrame = readGpuImage(
                        graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                        [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                            return coldRenderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                     radiusMeters, aspectRatio, daylightSky, relief.get(), coldOptions);
                        });
                    coldRenderer.finishSubmission(static_cast<bool>(coldFrame));
                    std::vector<ResolvedSurfaceReadbackPixel> coldSamples;
                    std::vector<float> coldDepths;
                    const bool coldReadbackOk = downloadResolvedSurfaceSamples(
                        graphicsDevice, coldRenderer, widthPixels, heightPixels, coldSamples, &coldDepths);

                    allFramesRendered &=
                        (streamFrame != nullptr && coldFrame != nullptr && streamReadbackOk && coldReadbackOk);
                    if (!allFramesRendered) {
                        break;
                    }
                    const auto streamMetrics =
                        measureEnclosedSkyHoles(streamSamples, streamDepths, widthPixels, heightPixels);
                    const auto coldMetrics =
                        measureEnclosedSkyHoles(coldSamples, coldDepths, widthPixels, heightPixels);
                    worstRealStreamHolePixels =
                        std::max(worstRealStreamHolePixels, streamMetrics.enclosedSkyPixelCount);
                    worstRealColdHolePixels = std::max(worstRealColdHolePixels, coldMetrics.enclosedSkyPixelCount);
                    worstRealColdSameSurfaceHolePixels =
                        std::max(worstRealColdSameSurfaceHolePixels, coldMetrics.sameSurfaceEnclosedSkyPixelCount);
                    realDepthChannelMismatchCount +=
                        streamMetrics.depthPositiveWithoutChannelCount + coldMetrics.depthPositiveWithoutChannelCount;
                    std::uint32_t droppedMeshletPixels = 0U;
                    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
                    for (std::size_t pixelIndex = 0U; pixelIndex < pixelCount; ++pixelIndex) {
                        const bool streamIsSky = !(streamDepths[pixelIndex] > 0.0f) ||
                                                 unpackResolvedChannelIdentifier(streamSamples[pixelIndex]) == 0U;
                        const bool coldIsMeshlet = (coldDepths[pixelIndex] > 0.0f) &&
                                                   unpackResolvedChannelIdentifier(coldSamples[pixelIndex]) == 1U;
                        if (streamIsSky && coldIsMeshlet) {
                            ++droppedMeshletPixels;
                        }
                    }
                    worstRealDroppedMeshletPixels = std::max(worstRealDroppedMeshletPixels, droppedMeshletPixels);
                }
                // Before fixing Issue #652, cold frames produced up to 2,653 enclosed sky-hole pixels and streaming
                // frames produced up to 3,408 enclosed sky-hole pixels on these exact poses. Require zero same-surface
                // cliff tunneling or seam cracks, while permitting <=2 px genuine foreground-vs-distant-ridge parallax
                // sky keyholes where 3D overhangs frame a >2x deeper background ridge.
                realMassifPassed = allFramesRendered && streamingBandAActivated &&
                                   worstRealColdSameSurfaceHolePixels == 0U && worstRealColdHolePixels <= 2U &&
                                   worstRealStreamHolePixels <= 2U && worstRealDroppedMeshletPixels == 0U &&
                                   realDepthChannelMismatchCount == 0U;
            }
            streamRenderer.release();
            coldRenderer.release();
        }
    }

    // 2. Regression for Issue #652 Root Cause #2 + odd-resolution Hi-Z with TAA jitter:
    //    synthetic steep knife-edge ridges and vertical spires in Band B at odd viewport (639x359) viewed from
    //    low altitudes looking upward must produce zero enclosed sky holes and preserve 2-pass Hi-Z coverage.
    bool steepMeshletPassed = false;
    std::uint32_t worstSyntheticHolePixels = 0U;
    std::uint32_t syntheticTwoPassFrames = 0U;
    {
        const auto anchor = makeTestSurfaceExplorer(true, 15.0, 0.5 * std::numbers::pi, 0.12, {0.0, 0.0});
        const auto steepRelief = buildSyntheticSurfaceRelief(
            anchor, gpuMeshletsTestPlanetRadiusMeters, 2.0, 256U, 65201U,
            [](double eastMeters, double southMeters, double& elevationMetersOut, float& temperatureKelvinOut,
               glm::vec3& matteAlbedoOut) {
                double elevationMeters = 0.0;
                const double pillarDistanceMeters = std::hypot(eastMeters - 170.0, southMeters - 20.0);
                elevationMeters =
                    std::max(elevationMeters,
                             180.0 * std::exp(-(pillarDistanceMeters * pillarDistanceMeters) / (2.0 * 14.0 * 14.0)));
                const double ridgeDistanceMeters = std::abs(eastMeters - 210.0 - 18.0 * std::sin(southMeters * 0.04));
                elevationMeters = std::max(elevationMeters, std::max(0.0, 140.0 - ridgeDistanceMeters * 6.5));
                const double spireDistanceMeters = std::hypot(eastMeters - 140.0, southMeters + 35.0);
                elevationMeters = std::max(
                    elevationMeters, spireDistanceMeters < 12.0 ? (150.0 * (1.0 - spireDistanceMeters / 12.0)) : 0.0);
                elevationMetersOut = elevationMeters;
                temperatureKelvinOut = 288.0f;
                matteAlbedoOut = {0.42f, 0.36f, 0.30f};
            });

        render::world::PlanetSurfaceRenderer oddViewportRenderer;
        if (oddViewportRenderer.initialize(graphicsDevice)) {
            constexpr std::uint32_t oddWidthPixels = 639U;
            constexpr std::uint32_t oddHeightPixels = 359U;
            render::world::PlanetSurfaceDrawOptions jitteredOptions = baseOptions;
            jitteredOptions.temporalAntialiasingEnabled = true;
            bool allSyntheticFramesOk = true;
            std::uint32_t syntheticMismatchCount = 0U;
            for (int frameIndex = 0; frameIndex < 6; ++frameIndex) {
                const double altitudeMeters = (frameIndex % 2 == 0) ? 12.0 : 19.2;
                const double pitchRadians = 0.08 + 0.04 * static_cast<double>(frameIndex);
                const double yawRadians = 0.5 * std::numbers::pi + 0.03 * static_cast<double>(frameIndex - 2);
                const auto explorer = makeTestSurfaceExplorer(true, altitudeMeters, yawRadians, pitchRadians,
                                                              {static_cast<double>(frameIndex) * 4.0, 0.0});
                auto frame =
                    renderSurfaceAtResolution(graphicsDevice, oddViewportRenderer, skyTextures, explorer, steepRelief,
                                              skyLayout, jitteredOptions, oddWidthPixels, oddHeightPixels);
                if (oddViewportRenderer.gpuTerrainMeshletRenderer().usedTwoPassHiZThisFrame()) {
                    ++syntheticTwoPassFrames;
                }
                std::vector<ResolvedSurfaceReadbackPixel> samples;
                std::vector<float> depthValues;
                const bool readbackOk = downloadResolvedSurfaceSamples(
                    graphicsDevice, oddViewportRenderer, oddWidthPixels, oddHeightPixels, samples, &depthValues);
                allSyntheticFramesOk &= (frame != nullptr && readbackOk);
                if (!allSyntheticFramesOk) {
                    break;
                }
                const auto metrics = measureEnclosedSkyHoles(samples, depthValues, oddWidthPixels, oddHeightPixels);
                worstSyntheticHolePixels = std::max(worstSyntheticHolePixels, metrics.enclosedSkyPixelCount);
                syntheticMismatchCount += metrics.depthPositiveWithoutChannelCount;
            }
            steepMeshletPassed = allSyntheticFramesOk && worstSyntheticHolePixels == 0U &&
                                 syntheticMismatchCount == 0U && syntheticTwoPassFrames >= 4U;
            oddViewportRenderer.release();
        }
    }

    const bool passed = realMassifPassed && steepMeshletPassed;
    std::printf("  [gpu-652] steep-massif-watertight realColdHole=%u coldSameSurfaceHole=%u realStreamHole=%u "
                "realMeshletDrop=%u mismatch=%u synthOddHole=%u twoPassFrames=%u\n",
                worstRealColdHolePixels, worstRealColdSameSurfaceHolePixels, worstRealStreamHolePixels,
                worstRealDroppedMeshletPixels, realDepthChannelMismatchCount, worstSyntheticHolePixels,
                syntheticTwoPassFrames);
    return passed;
}

} // namespace

bool verifyGpuMeshletsHiZFluidGpu(render::device::GraphicsDevice& graphicsDevice) {
    render::world::SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const auto options = makeClearDaylightDrawOptions();
    const auto sunlitSky = makeDirectionalSunSkyLayout(glm::normalize(glm::dvec3{0.58, 0.78, 0.22}));
    const auto ruggedRelief = buildRuggedPlanetaryRelief(6171U, true);

    bool passed = true;
    passed &= verifyNpotHiZConservatismAtResolution(graphicsDevice, skyTextures, ruggedRelief, sunlitSky, options,
                                                    1280U, 720U);
    passed &= verifyNpotHiZConservatismAtResolution(graphicsDevice, skyTextures, ruggedRelief, sunlitSky, options,
                                                    1920U, 1080U);
    passed &= verifyWorldLockedBandASeamContinuity(graphicsDevice, skyTextures, ruggedRelief, sunlitSky, options);
    passed &= verifyProgressiveBandACutoutConsistency(graphicsDevice, skyTextures, ruggedRelief, sunlitSky, options);
    passed &= verifySteepMassifWatertightBandABAndBackfaceConeCulling(graphicsDevice, skyTextures, sunlitSky, options);
    passed &= verifyGpuFluidSeaIceClassification(graphicsDevice, skyTextures, sunlitSky, options);
    passed &= verifyGpuFluidFlowMapAndEstuaryBackwater(graphicsDevice, skyTextures, sunlitSky, options);
    passed &= verifyClipmapNullGuardAndNonPlanetaryFixture(graphicsDevice, skyTextures, options);
    passed &=
        verifyCollisionBubbleGpuReadbackEvenOddParity(graphicsDevice, skyTextures, ruggedRelief, sunlitSky, options);
    passed &= verifyPendingInitialVolumetricSettleAndAirborneTrigger();

    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
