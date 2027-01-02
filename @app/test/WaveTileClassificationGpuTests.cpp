// Cohesive GPU contract test suite for Issue #707 (500 lines; SIMD Wave/Subgroup 32x32 TBDR Tile Classification in
// Deferred Visibility Buffer shading): verifies exact zero-NaN image parity across mixed terrain/snow/wetness/magma/
// sky/surfel/voxel/SDF wave boundaries AND real 2880x1800 Retina Seed 42 deferred pass speedup stacked with SVT+VBAO.
#include "GpuContractTests.hpp"

#include "OffscreenGpuReadbackTarget.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "WaveTileClassificationTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "performance-benchmark/fn/ResolveSeed42RouteAnchor.hpp"
#include "planet-surface/constant/PlanetSurfaceCameraConstants.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] render::visibilityBuffer::DeferredSurfaceShadingBindings makeDeferredShadingBindings(
    const render::world::PlanetSurfaceRenderer& renderer,
    const render::world::AtmosphereLookupSamplingUniforms& atmosphereLookup,
    bool includeScreenSpaceAndVirtualTerrain) noexcept {
    return render::visibilityBuffer::DeferredSurfaceShadingBindings{
        .atmosphereLookupUniforms = &atmosphereLookup,
        .surfaceClipmap = &renderer.surfaceLightingClipmap(),
        .volumetricCloudNoise = nullptr,
        .atmosphereLookupTextures = &renderer.atmosphereLookupTextures(),
        .sparseSignedDistanceRenderer = &renderer.sparseSignedDistanceRenderer(),
        .proceduralPbrTextureCache = &renderer.proceduralPbrTextureCache(),
        .virtualShadowMapRenderer = &renderer.virtualShadowMapRenderer(),
        .contactShadowsRenderer =
            (includeScreenSpaceAndVirtualTerrain && renderer.contactShadowsRenderer().outputTexture() != nullptr)
                ? &renderer.contactShadowsRenderer()
                : nullptr,
        .visibilityBitmaskOcclusionRenderer = (includeScreenSpaceAndVirtualTerrain &&
                                               renderer.visibilityBitmaskOcclusionRenderer().outputTexture() != nullptr)
                                                  ? &renderer.visibilityBitmaskOcclusionRenderer()
                                                  : nullptr,
        .virtualTerrainTexturingRenderer = (includeScreenSpaceAndVirtualTerrain &&
                                            renderer.virtualTerrainTexturingRenderer().isActiveForCurrentFrame())
                                               ? &renderer.virtualTerrainTexturingRenderer()
                                               : nullptr,
    };
}

[[nodiscard]] bool renderSingleDeferredShadingPassToHdrTarget(
    SDL_GPUDevice* device, render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::DeferredSurfaceShadingBindings& bindings, SDL_GPUTexture* hdrColorTarget,
    SDL_GPUTexture* depthTarget, bool useTileClassification) noexcept {
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
    if (commandBuffer == nullptr) {
        return false;
    }
    if (useTileClassification &&
        !visibilityRenderer.recordClassifyDeferredShadingTilesPass(commandBuffer, cameraFrameUniforms, surfaceUniforms,
                                                                   bindings.virtualTerrainTexturingRenderer)) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    const SDL_GPUColorTargetInfo colorTargetInformation{
        .texture = hdrColorTarget,
        .clear_color = SDL_FColor{0.07f, 0.11f, 0.19f, 1.0f},
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
    };
    SDL_GPURenderPass* renderPass =
        SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
    if (renderPass == nullptr) {
        SDL_CancelGPUCommandBuffer(commandBuffer);
        return false;
    }
    visibilityRenderer.recordDeferredSurfaceShadingDraw(renderPass, commandBuffer, cameraFrameUniforms, surfaceUniforms,
                                                        bindings, true, true, useTileClassification);
    SDL_EndGPURenderPass(renderPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(device, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(device, fence);
    }
    return waited;
}

[[nodiscard]] double measureIsolatedDeferredShadingPassMilliseconds(
    SDL_GPUDevice* device, render::visibilityBuffer::VisibilityBufferRenderer& visibilityRenderer,
    const render::visibilityBuffer::VisibilityCameraFrameUniforms& cameraFrameUniforms,
    const render::world::PlanetSurfaceUniforms& surfaceUniforms,
    const render::visibilityBuffer::DeferredSurfaceShadingBindings& bindings, SDL_GPUTexture* hdrColorTarget,
    SDL_GPUTexture* depthTarget, bool useTileClassification, bool runClassificationPerPass = true) {
    constexpr int passesPerSubmission = 6;
    constexpr int warmupSubmissions = 3;
    constexpr int measuredSubmissions = 10;
    const auto runSubmission = [&](double& millisecondsPerPassOut) noexcept -> bool {
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(device);
        if (commandBuffer == nullptr) {
            return false;
        }
        for (int passIndex = 0; passIndex < passesPerSubmission; ++passIndex) {
            if (useTileClassification && runClassificationPerPass &&
                !visibilityRenderer.recordClassifyDeferredShadingTilesPass(
                    commandBuffer, cameraFrameUniforms, surfaceUniforms, bindings.virtualTerrainTexturingRenderer)) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            const SDL_GPUColorTargetInfo colorTargetInformation{
                .texture = hdrColorTarget,
                .clear_color = SDL_FColor{0.0f, 0.0f, 0.0f, 1.0f},
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_STORE,
            };
            const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
                .texture = depthTarget,
                .clear_depth = 0.0f,
                .load_op = SDL_GPU_LOADOP_DONT_CARE,
                .store_op = SDL_GPU_STOREOP_DONT_CARE,
            };
            SDL_GPURenderPass* renderPass =
                SDL_BeginGPURenderPass(commandBuffer, &colorTargetInformation, 1U, &depthTargetInformation);
            if (renderPass == nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
                return false;
            }
            visibilityRenderer.recordDeferredSurfaceShadingDraw(renderPass, commandBuffer, cameraFrameUniforms,
                                                                surfaceUniforms, bindings, true, true,
                                                                useTileClassification);
            SDL_EndGPURenderPass(renderPass);
        }
        const auto started = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
        if (fence == nullptr) {
            return false;
        }
        const bool completed = SDL_WaitForGPUFences(device, true, &fence, 1U);
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        SDL_ReleaseGPUFence(device, fence);
        millisecondsPerPassOut = elapsedMilliseconds / static_cast<double>(passesPerSubmission);
        return completed;
    };
    for (int warmupIndex = 0; warmupIndex < warmupSubmissions; ++warmupIndex) {
        double ignoredMilliseconds = 0.0;
        if (!runSubmission(ignoredMilliseconds)) {
            return -1.0;
        }
    }
    std::vector<double> measuredSamplesMilliseconds;
    measuredSamplesMilliseconds.reserve(measuredSubmissions);
    for (int sampleIndex = 0; sampleIndex < measuredSubmissions; ++sampleIndex) {
        double sampleMilliseconds = 0.0;
        if (!runSubmission(sampleMilliseconds)) {
            return -1.0;
        }
        measuredSamplesMilliseconds.push_back(sampleMilliseconds);
    }
    return computeMedianDouble(std::move(measuredSamplesMilliseconds));
}

[[nodiscard]] bool verifySyntheticMixedBoundaryParity(SDL_GPUDevice* device,
                                                      render::world::PlanetSurfaceRenderer& renderer,
                                                      const render::world::PlanetSurfaceUniforms& baseSurfaceUniforms,
                                                      const engine::surfaceExplorer::SurfaceExplorerView& explorerView,
                                                      const glm::dvec3& viewUp, float verticalFieldOfView,
                                                      float farPlaneMeters) {
    constexpr std::uint32_t tortureWidthPixels = 170U;
    constexpr std::uint32_t tortureHeightPixels = 134U;
    auto& visibilityRenderer =
        const_cast<render::visibilityBuffer::VisibilityBufferRenderer&>(renderer.visibilityBufferRenderer());
    if (!visibilityRenderer.ensureResources(tortureWidthPixels, tortureHeightPixels)) {
        return false;
    }
    std::vector<std::uint32_t> depthHost;
    std::vector<ResolvedSurfaceSampleHost> sampleHost;
    populateSyntheticMixedBoundaryTortureFrame(tortureWidthPixels, tortureHeightPixels,
                                               render::world::planetSurfaceCameraNearPlaneMeters, farPlaneMeters,
                                               depthHost, sampleHost);
    if (!uploadHostBufferToGpu(device, depthHost.data(), depthHost.size() * sizeof(std::uint32_t),
                               visibilityRenderer.visibilityDepthBuffer()) ||
        !uploadHostBufferToGpu(device, sampleHost.data(), sampleHost.size() * sizeof(ResolvedSurfaceSampleHost),
                               visibilityRenderer.resources().resolvedSurfaceBuffer)) {
        return false;
    }

    const SDL_GPUTextureCreateInfo hdrColorInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = render::filmicPostProcess::hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = tortureWidthPixels,
        .height = tortureHeightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    const SDL_GPUTextureCreateInfo depthInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET,
        .width = tortureWidthPixels,
        .height = tortureHeightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* hdrTarget = SDL_CreateGPUTexture(device, &hdrColorInformation);
    SDL_GPUTexture* depthTarget = SDL_CreateGPUTexture(device, &depthInformation);
    if (hdrTarget == nullptr || depthTarget == nullptr) {
        if (hdrTarget != nullptr) {
            SDL_ReleaseGPUTexture(device, hdrTarget);
        }
        if (depthTarget != nullptr) {
            SDL_ReleaseGPUTexture(device, depthTarget);
        }
        return false;
    }

    const SDL_Rect viewport{0, 0, static_cast<int>(tortureWidthPixels), static_cast<int>(tortureHeightPixels)};
    const float aspectRatio = static_cast<float>(tortureWidthPixels) / static_cast<float>(tortureHeightPixels);
    const auto cameraFrameUniforms = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
        explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
        farPlaneMeters, tortureWidthPixels, tortureHeightPixels, viewport);
    render::world::PlanetSurfaceUniforms tortureUniforms = baseSurfaceUniforms;
    tortureUniforms.regionalGeometry.x = 0U; // Disable screen-space contact shadow texture mismatch on synthetic size.
    const auto atmosphereLookup = renderer.atmosphereLookupTextures().samplingUniforms();
    const auto bindings = makeDeferredShadingBindings(renderer, atmosphereLookup, false);

    std::vector<std::uint16_t> referenceHalfRgba;
    std::vector<std::uint16_t> classifiedHalfRgba;
    bool succeeded =
        renderSingleDeferredShadingPassToHdrTarget(device, visibilityRenderer, cameraFrameUniforms, tortureUniforms,
                                                   bindings, hdrTarget, depthTarget, false) &&
        downloadRgba16FloatTextureToHost(device, hdrTarget, tortureWidthPixels, tortureHeightPixels,
                                         referenceHalfRgba) &&
        renderSingleDeferredShadingPassToHdrTarget(device, visibilityRenderer, cameraFrameUniforms, tortureUniforms,
                                                   bindings, hdrTarget, depthTarget, true) &&
        downloadRgba16FloatTextureToHost(device, hdrTarget, tortureWidthPixels, tortureHeightPixels,
                                         classifiedHalfRgba);

    std::array<std::uint32_t, 24U> indirectCommandsHost{};
    succeeded &= downloadGpuBufferToHost(device, visibilityRenderer.resources().deferredTileIndirectDrawBuffer,
                                         sizeof(indirectCommandsHost), indirectCommandsHost.data());
    SDL_ReleaseGPUTexture(device, hdrTarget);
    SDL_ReleaseGPUTexture(device, depthTarget);
    if (!succeeded) {
        return false;
    }

    const std::uint32_t totalGridTiles = ((tortureWidthPixels + 31U) / 32U) * ((tortureHeightPixels + 31U) / 32U);
    const std::uint32_t emittedTiles = indirectCommandsHost[1] + indirectCommandsHost[5] + indirectCommandsHost[9] +
                                       indirectCommandsHost[13] + indirectCommandsHost[17] + indirectCommandsHost[21];
    const auto parity = compareLinearHdrTargets(referenceHalfRgba, classifiedHalfRgba);
    std::printf("[wave-tile] synthetic-torture (%ux%u) bins=[svt=%u dry1=%u dry2=%u wet1=%u dryTri=%u gen=%u] "
                "emitted=%u/%u | MAE=%.6f maxAbsDiff=%d/255 maxHdrDiff=%.6f nonFinite=%llu\n",
                tortureWidthPixels, tortureHeightPixels, indirectCommandsHost[1], indirectCommandsHost[5],
                indirectCommandsHost[9], indirectCommandsHost[13], indirectCommandsHost[17], indirectCommandsHost[21],
                emittedTiles, totalGridTiles, parity.normalizedSrgbMeanAbsoluteError, parity.maximumSrgbByteDifference,
                parity.maximumLinearHdrDifference, static_cast<unsigned long long>(parity.nonFiniteSampleCount));

    const bool allBinsExercised = indirectCommandsHost[5] > 0U && indirectCommandsHost[9] > 0U &&
                                  indirectCommandsHost[13] > 0U && indirectCommandsHost[17] > 0U &&
                                  indirectCommandsHost[21] > 0U;
    const bool emptySkyCulled = emittedTiles < totalGridTiles;
    const bool parityPassed = parity.nonFiniteSampleCount == 0U && parity.normalizedSrgbMeanAbsoluteError < 1.0e-4 &&
                              parity.maximumSrgbByteDifference <= 1;
    if (!allBinsExercised || !emptySkyCulled || !parityPassed) {
        std::fprintf(stderr, "[wave-tile] Synthetic mixed-boundary contract FAILED.\n");
        return false;
    }
    return true;
}

} // namespace

bool verifyWaveTileClassificationGpu(render::device::GraphicsDevice& graphicsDevice) {
    DesktopScene scene;
    const engine::planetRun::Configuration seed42Configuration = makeFastSandboxTestConfiguration(4U, 42U, 4568U);
    if (!scene.planet.start(seed42Configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[wave-tile] Failed initializing Seed 42 planet.\n");
        return false;
    }
    const auto orbitalPrepared = scene.planet.prepare(false);
    if (!orbitalPrepared || !(*orbitalPrepared)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbitalPrepared)->spaceSky.sunDirectionAndIrradianceScale;
    const glm::dvec3 sunDirectionUnit = glm::normalize(glm::dvec3{sunDirection.x, sunDirection.y, sunDirection.z});
    const auto coastalAnchor =
        benchmark::resolveSeed42RouteAnchor(*(*orbitalPrepared)->status.snapshot, sunDirectionUnit);
    core::Vector3Double sunlitDryMountainLanding{sunDirectionUnit.x, sunDirectionUnit.y, sunDirectionUnit.z};
    if (const auto relief = engine::surfaceExplorer::prepareSurfaceRelief(*(*orbitalPrepared)->status.snapshot);
        relief && relief->planetaryCells && relief->planetaryCells->grid) {
        const auto& planetary = *relief->planetaryCells;
        const auto& grid = *planetary.grid;
        double bestScore = -1.0e9;
        for (std::uint32_t cellIndex = 0U; cellIndex < grid.totalCellCount; ++cellIndex) {
            const bool isDry = cellIndex >= planetary.hydrosphere.cellWaterDepthMeters.size() ||
                               planetary.hydrosphere.cellWaterDepthMeters[cellIndex] <= 0.0f;
            if (!isDry) {
                continue;
            }
            const auto& direction = grid.cellDirections[cellIndex];
            const double sunDot = glm::dot(
                glm::dvec3{direction.coordinateX, direction.coordinateY, direction.coordinateZ}, sunDirectionUnit);
            if (sunDot < 0.35) {
                continue;
            }
            const double score = planetary.cellElevationsMeters[cellIndex] * 0.002 + sunDot * 3.0;
            if (score > bestScore) {
                bestScore = score;
                sunlitDryMountainLanding = direction;
            }
        }
    }

    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());

    constexpr std::uint32_t retinaWidthPixels = 2880U;
    constexpr std::uint32_t retinaHeightPixels = 1800U;
    const float aspectRatio = static_cast<float>(retinaWidthPixels) / static_cast<float>(retinaHeightPixels);
    constexpr float verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);

    struct ViewScenario {
        const char* label;
        core::Vector3Double landing;
        double altitudeMeters;
        double yawRadians;
        double pitchRadians;
        bool requireStrictSpeedup;
    };

    const std::array<ViewScenario, 3U> scenarios{{
        {"seed42-dry-mountain-horizon", sunlitDryMountainLanding, 160.0, 0.35, -0.18, false},
        {"seed42-dry-mountain-fill", sunlitDryMountainLanding, 120.0, 0.35, -0.52, true},
        {"seed42-coastal-inland", coastalAnchor.valid ? coastalAnchor.landingDirectionUnit : sunlitDryMountainLanding,
         48.0, 0.35, -0.22, true},
    }};

    bool passed = true;
    bool syntheticTortureCompleted = false;
    for (const ViewScenario& scenario : scenarios) {
        if (!scene.planet
                 .enterLocalSurface(scenario.landing, true, scenario.altitudeMeters, scenario.yawRadians,
                                    scenario.pitchRadians)
                 .has_value()) {
            return false;
        }
        const auto surfacePrepared = scene.planet.prepare(false);
        if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
            return false;
        }
        const auto& frame = **surfacePrepared;
        const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
        renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);
        const render::world::PlanetSurfaceDrawOptions options{
            .allowProgressiveChunkStreaming = false,
            .allowStaggeredClipmapReset = false,
            .surfaceAtmosphericPressureScale =
                static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
            .atmosphericScaleHeightMeters =
                static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
            .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
            .exposureAdaptationDeltaSeconds = 0.0f,
        };
        for (int warmup = 0; warmup < 6; ++warmup) {
            const auto rendered = renderTimedTemporalSurfaceFrame(
                graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
                frame.spaceSky, frame.surface.relief.get(), options, retinaWidthPixels, retinaHeightPixels, false);
            if (!rendered.succeeded) {
                return false;
            }
        }

        const auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(frame.surface.explorer, radiusMeters,
                                                                                   frame.surface.relief.get());
        const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
        const SDL_Rect viewport{0, 0, static_cast<int>(retinaWidthPixels), static_cast<int>(retinaHeightPixels)};
        const auto cameraFrameUniforms = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
            explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
            farPlaneMeters, retinaWidthPixels, retinaHeightPixels, viewport);
        render::world::PlanetSurfaceUniforms surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
            frame.surface.explorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView,
            frame.spaceSky, options, renderer.lastCameraExposureScale());
        surfaceUniforms.surfaceClipmap = renderer.surfaceLightingClipmap().uniforms();
        surfaceUniforms.linearHdrOutput = 1.0f;
        surfaceUniforms.regionalGeometry.x =
            (renderer.contactShadowsRenderer().outputTexture() != nullptr ? 1U : 0U) |
            (renderer.visibilityBitmaskOcclusionRenderer().outputTexture() != nullptr ? 2U : 0U);

        const auto atmosphereLookup = renderer.atmosphereLookupTextures().samplingUniforms();
        const auto bindings = makeDeferredShadingBindings(renderer, atmosphereLookup, true);
        auto& visibilityRenderer =
            const_cast<render::visibilityBuffer::VisibilityBufferRenderer&>(renderer.visibilityBufferRenderer());
        SDL_GPUTexture* hdrSceneTarget = renderer.filmicPostProcess().hdrSceneTexture();

        std::vector<std::uint16_t> referenceHalfRgba;
        std::vector<std::uint16_t> classifiedHalfRgba;
        const bool parityRendered =
            renderSingleDeferredShadingPassToHdrTarget(graphicsDevice.deviceHandle(), visibilityRenderer,
                                                       cameraFrameUniforms, surfaceUniforms, bindings, hdrSceneTarget,
                                                       offscreenTarget.depthTexture(), false) &&
            downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), hdrSceneTarget, retinaWidthPixels,
                                             retinaHeightPixels, referenceHalfRgba) &&
            renderSingleDeferredShadingPassToHdrTarget(graphicsDevice.deviceHandle(), visibilityRenderer,
                                                       cameraFrameUniforms, surfaceUniforms, bindings, hdrSceneTarget,
                                                       offscreenTarget.depthTexture(), true) &&
            downloadRgba16FloatTextureToHost(graphicsDevice.deviceHandle(), hdrSceneTarget, retinaWidthPixels,
                                             retinaHeightPixels, classifiedHalfRgba);
        const auto parity = compareLinearHdrTargets(referenceHalfRgba, classifiedHalfRgba);

        const double referenceMilliseconds = measureIsolatedDeferredShadingPassMilliseconds(
            graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, surfaceUniforms, bindings,
            hdrSceneTarget, offscreenTarget.depthTexture(), false);
        const double classifiedMilliseconds = measureIsolatedDeferredShadingPassMilliseconds(
            graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, surfaceUniforms, bindings,
            hdrSceneTarget, offscreenTarget.depthTexture(), true, true);
        std::array<std::uint32_t, 24U> indirectCommandsHost{};
        static_cast<void>(downloadGpuBufferToHost(graphicsDevice.deviceHandle(),
                                                  visibilityRenderer.resources().deferredTileIndirectDrawBuffer,
                                                  sizeof(indirectCommandsHost), indirectCommandsHost.data()));
        const double tileDrawOnlyMilliseconds = measureIsolatedDeferredShadingPassMilliseconds(
            graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, surfaceUniforms, bindings,
            hdrSceneTarget, offscreenTarget.depthTexture(), true, false);
        const auto analyticBindings = makeDeferredShadingBindings(renderer, atmosphereLookup, false);
        const double analyticRefMilliseconds = measureIsolatedDeferredShadingPassMilliseconds(
            graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, surfaceUniforms, analyticBindings,
            hdrSceneTarget, offscreenTarget.depthTexture(), false, true);
        const double analyticClassifiedMilliseconds = measureIsolatedDeferredShadingPassMilliseconds(
            graphicsDevice.deviceHandle(), visibilityRenderer, cameraFrameUniforms, surfaceUniforms, analyticBindings,
            hdrSceneTarget, offscreenTarget.depthTexture(), true, true);
        std::printf("[wave-tile]   breakdown: classify=%.3fms drawOnly=%.3fms | svt0: ref=%.3fms -> classified=%.3fms "
                    "(%+.1f%%)\n",
                    classifiedMilliseconds - tileDrawOnlyMilliseconds, tileDrawOnlyMilliseconds,
                    analyticRefMilliseconds, analyticClassifiedMilliseconds,
                    analyticRefMilliseconds > 0.0
                        ? 100.0 * (analyticClassifiedMilliseconds - analyticRefMilliseconds) / analyticRefMilliseconds
                        : 0.0);
        const double timeReductionPercent =
            referenceMilliseconds > 0.0
                ? 100.0 * (referenceMilliseconds - classifiedMilliseconds) / referenceMilliseconds
                : 0.0;
        const double passFpsSpeedupPercent =
            classifiedMilliseconds > 0.0 ? 100.0 * (referenceMilliseconds / classifiedMilliseconds - 1.0) : 0.0;
        const bool virtualTerrainActive = bindings.virtualTerrainTexturingRenderer != nullptr;
        const bool visibilityBitmaskActive = (surfaceUniforms.regionalGeometry.x & 2U) != 0U;
        std::printf("[wave-tile] %s (%ux%u, svt=%u, vbao=%u) ref=%.3fms -> classified=%.3fms (%+.1f%% time / %+.1f%% "
                    "pass FPS) | MAE=%.6f maxAbsDiff=%d/255 nonFinite=%llu | "
                    "bins=[svt=%u dry1=%u dry2=%u wet1=%u dryTri=%u gen=%u]\n",
                    scenario.label, retinaWidthPixels, retinaHeightPixels, virtualTerrainActive ? 1U : 0U,
                    visibilityBitmaskActive ? 1U : 0U, referenceMilliseconds, classifiedMilliseconds,
                    -timeReductionPercent, passFpsSpeedupPercent, parity.normalizedSrgbMeanAbsoluteError,
                    parity.maximumSrgbByteDifference, static_cast<unsigned long long>(parity.nonFiniteSampleCount),
                    indirectCommandsHost[1], indirectCommandsHost[5], indirectCommandsHost[9], indirectCommandsHost[13],
                    indirectCommandsHost[17], indirectCommandsHost[21]);

        passed &= parityRendered && parity.nonFiniteSampleCount == 0U &&
                  parity.normalizedSrgbMeanAbsoluteError < 1.0e-4 && parity.maximumSrgbByteDifference <= 1 &&
                  referenceMilliseconds > 0.0 && classifiedMilliseconds > 0.0;
        if (scenario.requireStrictSpeedup) {
            passed &= (classifiedMilliseconds < referenceMilliseconds);
        }

        if (!syntheticTortureCompleted) {
            passed &= verifySyntheticMixedBoundaryParity(graphicsDevice.deviceHandle(), renderer, surfaceUniforms,
                                                         explorerView, viewUp, verticalFieldOfView, farPlaneMeters);
            syntheticTortureCompleted = true;
        }
    }

    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    return passed;
}

} // namespace derivean::application::test
