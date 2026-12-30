#include "GpuContractTests.hpp"

#include "GpuMeshletsHiZFluidTestHelpers.hpp"
#include "sparse-sdf/constant/SparseSdfConstants.hpp"
#include "surface-clipmap/service/SurfaceLightingClipmap.hpp"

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
    passed &= verifyClipmapNullGuardAndNonPlanetaryFixture(graphicsDevice, skyTextures, options);

    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
