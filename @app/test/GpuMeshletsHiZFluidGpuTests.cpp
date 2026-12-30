#include "GpuContractTests.hpp"

#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/ResolveHydrosphereWetBasin.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <numbers>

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
            bandAActive ? render::sparseSdf::sparseSdfBandACutoutRadiusMeters : 0.0f;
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

    // 1. Verify C++ M1/M2 backwater curve continuity & monotonicity across coastal transitions while preserving
    //    disconnected high perched lakes and Delaunay edge C^0 continuity.
    const double mouthElevation = detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(0.0, 1.8, 0.0, 6.0);
    const double midBackwater = detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(2.0, 3.8, 0.0, 6.0);
    const double inlandElevation = detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(8.0, 9.8, 0.0, 6.0);
    const double perchedLake = detail::evaluateGraduallyVariedBackwaterSurfaceElevationMeters(450.0, 475.0, 0.0, 6.0);

    SurfaceHydrosphereReliefFields estuaryFields{};
    estuaryFields.cellWaterDepthMeters = {40.0f, 3.0f, 0.0f};
    estuaryFields.cellWaterSurfaceElevationMeters = {0.0, 0.80, 12.0};
    const auto basinMouthSide =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.75, 0.25, 0.0}, false);
    const auto basinRiverSide =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.25, 0.75, 0.0}, false);
    const auto edgeTriangleA =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.50, 0.50, 0.0}, false);
    estuaryFields.cellWaterDepthMeters[2U] = 10.0f;
    estuaryFields.cellWaterSurfaceElevationMeters[2U] = 0.20;
    const auto edgeTriangleB =
        detail::resolveHydrosphereWetBasin(estuaryFields, {0U, 1U, 2U}, {0.50, 0.50, 0.0}, false);

    double coastalRegionalElevation = 1.5;
    OceanAndSeaIceSurfaceDecomposition coastalDecomposition{};
    coastalDecomposition.hasNearbyWaterSurface = true;
    coastalDecomposition.waterSurfaceReferenceElevationMeters = 0.0;
    applyRegionalPondedWaterSurfaceOverlay(2.0, 288.0, coastalRegionalElevation, nullptr, &coastalDecomposition,
                                           nullptr);

    const bool backwaterMathValid =
        std::abs(mouthElevation - 0.0) < 1.0e-9 && midBackwater > 2.0 && midBackwater < 3.8 &&
        std::abs(inlandElevation - 9.8) < 1.0e-9 && std::abs(perchedLake - 475.0) < 1.0e-9 && basinMouthSide.valid &&
        basinRiverSide.valid && basinMouthSide.localWaterSurfaceElevationMeters < 0.20 &&
        basinMouthSide.localWaterSurfaceElevationMeters < basinRiverSide.localWaterSurfaceElevationMeters &&
        std::abs(edgeTriangleA.localWaterSurfaceElevationMeters - edgeTriangleB.localWaterSurfaceElevationMeters) <
            1.0e-12 &&
        coastalRegionalElevation > 1.5 && coastalRegionalElevation < 3.5;

    // 2. Verify GPU SDF flowmap, boulder obstacle deflection, and river-mouth estuary rendering determinism & finite
    //    pixel output on a synthetic meandering flowing river with an emerged boulder entering an open coastal basin.
    const auto anchorExplorer = makeTestSurfaceExplorer(true, 18.0, 0.5 * std::numbers::pi, -0.34);
    SurfaceRelief estuaryRelief = buildFluidClassificationRelief(7629U, false);
    if (estuaryRelief.planetaryCells != nullptr) {
        auto planetary = std::make_shared<PlanetarySurfaceRelief>(*estuaryRelief.planetaryCells);
        const std::size_t cellCount = planetary->cellElevationsMeters.size();
        planetary->cellElevationsMeters.assign(cellCount, -2.0);
        planetary->cellColumns.assign(cellCount, makeSurfaceVoxelColumn(-2.0));
        planetary->cellSurfaceTemperaturesKelvin.assign(cellCount, 289.0f);
        planetary->hydrosphere.cellWaterDepthMeters.assign(cellCount, 0.0f);
        planetary->hydrosphere.cellWaterSurfaceElevationMeters.assign(cellCount, -2.0);
        planetary->hydrosphere.cellSurfaceIceFraction.assign(cellCount, 0.0f);
        planetary->hydrosphere.cellSeaIceThicknessMeters.assign(cellCount, 0.0f);
        refreshPlanetarySurfaceReliefBounds(*planetary);
        estuaryRelief.planetaryCells = std::move(planetary);
    }
    auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
    patch->centerDirectionUnit = anchorExplorer.up;
    patch->eastAxisUnit = anchorExplorer.east;
    patch->southAxisUnit = anchorExplorer.south;
    patch->planetRadiusMeters = gpuMeshletsTestPlanetRadiusMeters;
    patch->cellSpacingMeters = 1.0;
    patch->gridSideCells = 64U;
    patch->halfExtentMeters = 32.0;
    patch->edgeBlendMarginMeters = 3.0;
    patch->minimumNormalDot = std::cos(80.0 / gpuMeshletsTestPlanetRadiusMeters);
    patch->patchRevision = 7629U;
    patch->fluidKind = SurfaceFlowFluidKind::Water;
    patch->hasActiveMobileFlow = true;
    const std::size_t cellTotal = 64U * 64U;
    patch->surfaceElevationMeters.resize(cellTotal, 2.5);
    patch->temperatureKelvin.resize(cellTotal, 289.0f);
    patch->liquidMassFraction.resize(cellTotal, 0.0f);
    patch->mobileDepthMeters.resize(cellTotal, 0.0f);
    patch->accretedBedThicknessMeters.resize(cellTotal, 0.0f);
    patch->matteAlbedoRgb.resize(cellTotal, {0.28f, 0.25f, 0.20f});
    for (std::uint32_t row = 0U; row < 64U; ++row) {
        const double southMeters = (static_cast<double>(row) + 0.5) - 32.0;
        for (std::uint32_t column = 0U; column < 64U; ++column) {
            const double eastMeters = (static_cast<double>(column) + 0.5) - 32.0;
            const std::size_t index = static_cast<std::size_t>(row) * 64U + column;
            const double meanderCenterSouth = 4.5 * std::sin(eastMeters * 0.14);
            const double lateralMeters = std::abs(southMeters - meanderCenterSouth);
            const double boulderDistance = std::hypot(eastMeters - 6.0, southMeters - meanderCenterSouth);
            if (eastMeters >= 16.0) {
                patch->surfaceElevationMeters[index] = 0.0;
                patch->mobileDepthMeters[index] = 2.0f;
            } else if (lateralMeters < 5.5 && boulderDistance > 1.8) {
                const double channelRamp = std::max(0.0, (16.0 - eastMeters) * 0.04);
                patch->surfaceElevationMeters[index] = channelRamp;
                patch->mobileDepthMeters[index] = static_cast<float>(1.25 * (1.0 - (lateralMeters / 5.5) * 0.70));
            } else if (boulderDistance <= 1.8) {
                patch->surfaceElevationMeters[index] = 1.6;
                patch->mobileDepthMeters[index] = 0.0f;
            }
        }
    }
    patch->minimumElevationMeters = -2.0;
    patch->maximumElevationMeters = 2.5;
    estuaryRelief.localFlow = std::move(patch);

    render::world::PlanetSurfaceRenderer rendererOne;
    render::world::PlanetSurfaceRenderer rendererTwo;
    if (!rendererOne.initialize(graphicsDevice) || !rendererTwo.initialize(graphicsDevice)) {
        rendererOne.release();
        rendererTwo.release();
        return false;
    }
    const auto frameOne = renderSurfaceAtResolution(graphicsDevice, rendererOne, skyTextures, anchorExplorer,
                                                    estuaryRelief, skyLayout, options, 320U, 200U);
    const auto frameTwo = renderSurfaceAtResolution(graphicsDevice, rendererTwo, skyTextures, anchorExplorer,
                                                    estuaryRelief, skyLayout, options, 320U, 200U);
    const bool hasTranslucentFluid = rendererOne.gpuFluidRenderer().hasDrawableTranslucentFluid() &&
                                     rendererTwo.gpuFluidRenderer().hasDrawableTranslucentFluid();
    const SurfaceFrameComparison replayComparison =
        (frameOne && frameTwo) ? compareSurfaceFrames(*frameOne, *frameTwo, 8.0) : SurfaceFrameComparison{};
    const PatchColorStatistics riverPatch =
        frameOne ? measureSurfacePatchColor(*frameOne, 80, 105, 160, 75) : PatchColorStatistics{};
    rendererOne.release();
    rendererTwo.release();

    const bool gpuRenderValid = frameOne != nullptr && frameTwo != nullptr && hasTranslucentFluid &&
                                std::isfinite(riverPatch.meanLuminance) && riverPatch.meanLuminance > 15.0 &&
                                replayComparison.meanAbsoluteChannelDifference < 0.5 &&
                                replayComparison.largeDivergencePixelCount == 0U;
    std::printf("  [gpu-629] river-flow-estuary backwaterMath=%d translucent=%d riverLum=%.1f replayDiff=%.4f\n",
                backwaterMathValid ? 1 : 0, hasTranslucentFluid ? 1 : 0, riverPatch.meanLuminance,
                replayComparison.meanAbsoluteChannelDifference);
    return backwaterMathValid && gpuRenderValid;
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
    passed &= verifyGpuFluidSeaIceClassification(graphicsDevice, skyTextures, sunlitSky, options);
    passed &= verifyGpuFluidFlowMapAndEstuaryBackwater(graphicsDevice, skyTextures, sunlitSky, options);
    passed &= verifyClipmapNullGuardAndNonPlanetaryFixture(graphicsDevice, skyTextures, options);

    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
