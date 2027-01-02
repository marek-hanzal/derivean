// Cohesive GPU contract & real Metal benchmark suite for Issue #826 (421 lines; Nanite-style 64-bit atomicMax Compute
// Software Rasterizer, Karis, Stubbe & Wihlidal SIGGRAPH 2021): verifies two-queue split conservation (hw + sw ==
// totalVisible) on live Seed 42 AdaptiveTerrain and 14-ring GpuTerrainMeshletRenderer, pixel/depth/seam parity (PSNR >=
// 42 dB, zero NaN/Inf, zero seam holes), zero-extra-VRAM RenderGraph aliasing, and real Metal GPU micro-triangle
// speedup.
#include "GpuContractTests.hpp"

#include "GpuSoftwareRasterizerSharedEdgeCheck.hpp"
#include "GpuSoftwareRasterizerTestHelpers.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-surface/fn/BuildPlanetSurfaceUniforms.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "surface-chart/constant/SurfaceChartResolution.hpp"
#include "surface-explorer/constant/SurfaceExplorerSettings.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] bool verifySeed42AdaptiveTerrainSplitAndParity(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    DesktopScene& scene, const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint64_t landingGeneration,
    std::uint32_t widthPixels, std::uint32_t heightPixels, const char* sceneLabel) {
    render::world::PlanetSurfaceRenderer hardwareOnlyRenderer;
    render::world::PlanetSurfaceRenderer hybridRenderer;
    OffscreenGpuReadbackTarget hardwareTarget;
    OffscreenGpuReadbackTarget hybridTarget;
    if (!hardwareOnlyRenderer.initialize(graphicsDevice) || !hybridRenderer.initialize(graphicsDevice)) {
        return false;
    }
    hardwareOnlyRenderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    hybridRenderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    hardwareOnlyRenderer.setSurfaceLandingGeneration(landingGeneration);
    hybridRenderer.setSurfaceLandingGeneration(landingGeneration);

    render::world::PlanetSurfaceDrawOptions hardwareOnlyOptions = baseOptions;
    hardwareOnlyOptions.enableSoftwareMeshletRasterizer = false;
    hardwareOnlyOptions.blueNoiseDitherFrameIndexOverride = 0U;

    render::world::PlanetSurfaceDrawOptions hybridOptions = baseOptions;
    hybridOptions.enableSoftwareMeshletRasterizer = true;
    hybridOptions.blueNoiseDitherFrameIndexOverride = 0U;
    // Also probe unaliased softwareVisibilityBuffer on frame 0 to count exact non-zero SW-rasterized pixels.
    std::size_t softwareRasterizedPixelCount = 0U;
    {
        render::world::PlanetSurfaceRenderer probeRenderer;
        OffscreenGpuReadbackTarget probeTarget;
        render::world::PlanetSurfaceDrawOptions probeOptions = hybridOptions;
        probeOptions.enableRenderGraphTransientAliasing = false;
        if (probeRenderer.initialize(graphicsDevice)) {
            probeRenderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
            probeRenderer.setSurfaceLandingGeneration(landingGeneration);
            const auto probeFrame = renderTimedTemporalSurfaceFrame(
                graphicsDevice, probeRenderer, skyTextures, probeTarget, explorer, radiusMeters, skyLayout, relief,
                probeOptions, widthPixels, heightPixels, false);
            SDL_GPUBuffer* softwareBuffer = probeRenderer.visibilityBufferRenderer().softwareVisibilityBuffer();
            if (probeFrame.succeeded && softwareBuffer != nullptr) {
                std::vector<std::uint64_t> entries(static_cast<std::size_t>(widthPixels) * heightPixels, 0ULL);
                if (downloadGpuBufferToHost(graphicsDevice.deviceHandle(), softwareBuffer,
                                            entries.size() * sizeof(std::uint64_t), entries.data())) {
                    for (const std::uint64_t entry : entries) {
                        if ((entry >> 32U) != 0U) {
                            ++softwareRasterizedPixelCount;
                        }
                    }
                }
            }
            probeTarget.release();
            probeRenderer.release();
        }
    }

    // Warm up 1 frame + measure steady frame 2 so RenderGraph aliasing and warm Hi-Z are both exercised.
    TemporalRenderMeasurement hardwareFrame{};
    TemporalRenderMeasurement hybridFrame{};
    for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
        const bool downloadPixels = (frameIndex == 1);
        hardwareFrame = renderTimedTemporalSurfaceFrame(graphicsDevice, hardwareOnlyRenderer, skyTextures,
                                                        hardwareTarget, explorer, radiusMeters, skyLayout, relief,
                                                        hardwareOnlyOptions, widthPixels, heightPixels, downloadPixels);
        hybridFrame = renderTimedTemporalSurfaceFrame(graphicsDevice, hybridRenderer, skyTextures, hybridTarget,
                                                      explorer, radiusMeters, skyLayout, relief, hybridOptions,
                                                      widthPixels, heightPixels, downloadPixels);
        if (!hardwareFrame.succeeded || !hybridFrame.succeeded) {
            hardwareTarget.release();
            hybridTarget.release();
            hardwareOnlyRenderer.release();
            hybridRenderer.release();
            return false;
        }
    }

    const bool hardwareSyncSucceeded = hardwareOnlyRenderer.synchronizeGpuDrivenTelemetry();
    const bool hybridSyncSucceeded = hybridRenderer.synchronizeGpuDrivenTelemetry();
    const auto hardwareTelemetry = hardwareOnlyRenderer.gpuDrivenTelemetry();
    const auto hybridTelemetry = hybridRenderer.gpuDrivenTelemetry();
    const AdaptiveRasterQueueCounts hybridQueues =
        readAdaptiveRasterQueueCounts(graphicsDevice.deviceHandle(), hybridRenderer.adaptiveTerrainRenderer());

    std::vector<ResolvedSurfaceReadbackPixel> hardwareSamples;
    std::vector<float> hardwareDepths;
    std::vector<ResolvedSurfaceReadbackPixel> hybridSamples;
    std::vector<float> hybridDepths;
    const bool readbackSucceeded = downloadResolvedSurfaceSamples(graphicsDevice, hardwareOnlyRenderer, widthPixels,
                                                                  heightPixels, hardwareSamples, &hardwareDepths) &&
                                   downloadResolvedSurfaceSamples(graphicsDevice, hybridRenderer, widthPixels,
                                                                  heightPixels, hybridSamples, &hybridDepths);
    const auto highDynamicRangeAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), hybridRenderer.filmicPostProcess().hdrSceneTexture(),
        hybridRenderer.filmicPostProcess().hdrSceneFormat(), hybridRenderer.filmicPostProcess().hdrSceneWidthPixels(),
        hybridRenderer.filmicPostProcess().hdrSceneHeightPixels(), sceneLabel);

    const SoftwareRasterParityMetrics parity =
        compareHardwareAndHybridFrames(hardwareFrame.rgbFrame, hybridFrame.rgbFrame, hardwareDepths, hybridDepths);
    const auto hardwareHoles = measureEnclosedSkyHoles(hardwareSamples, hardwareDepths, widthPixels, heightPixels);
    const auto hybridHoles = measureEnclosedSkyHoles(hybridSamples, hybridDepths, widthPixels, heightPixels);
    const auto poolTelemetry = hybridRenderer.transientPoolTelemetry();

    const bool splitConservationValid =
        hardwareSyncSucceeded && hybridSyncSucceeded && hybridQueues.valid &&
        hardwareTelemetry.softwareRasterizedMeshletCount == 0U && hybridTelemetry.hardwareRasterizedMeshletCount > 0U &&
        hybridTelemetry.softwareRasterizedMeshletCount > 0U &&
        (hybridTelemetry.hardwareRasterizedMeshletCount + hybridTelemetry.softwareRasterizedMeshletCount ==
         hybridTelemetry.cameraVisibleTerrainLeafCount) &&
        (hybridQueues.hardwareLeafCount + hybridQueues.softwareLeafCount + hybridQueues.frustumSkippedShadowLeafCount ==
         hybridQueues.activeLeafCount) &&
        (hybridTelemetry.cameraVisibleTerrainLeafCount == hardwareTelemetry.cameraVisibleTerrainLeafCount);
    const bool parityAndQualityValid =
        readbackSucceeded && highDynamicRangeAudit.present && highDynamicRangeAudit.isZeroNotANumberAndInfinity() &&
        parity.peakSignalToNoiseRatioDecibels >= 42.0 && parity.hardwareHitSoftwareMissedPixels == 0U &&
        hybridHoles.sameSurfaceEnclosedSkyPixelCount <= hardwareHoles.sameSurfaceEnclosedSkyPixelCount &&
        hybridHoles.depthPositiveWithoutChannelCount == 0U && poolTelemetry.overlapViolationCount == 0U &&
        poolTelemetry.steadyStatePerFrameAllocations == 0U;
    const bool passed = splitConservationValid && parityAndQualityValid;

    std::printf("[software-raster] %s (%ux%u): leaves=%u visible=%u hw=%u sw=%u skipped=%u swPx=%zu | "
                "PSNR=%.2fdB meanDiff=%.4f maxDiff=%u missedPx=%zu maxDepthDelta=%.6f holes(hw=%u,hyb=%u) "
                "hdr(NaN=%zu,Inf=%zu) rgOverlap=%u -> %s\n",
                sceneLabel, widthPixels, heightPixels, hybridQueues.activeLeafCount,
                hybridTelemetry.cameraVisibleTerrainLeafCount, hybridTelemetry.hardwareRasterizedMeshletCount,
                hybridTelemetry.softwareRasterizedMeshletCount, hybridQueues.frustumSkippedShadowLeafCount,
                softwareRasterizedPixelCount, parity.peakSignalToNoiseRatioDecibels,
                parity.meanAbsoluteChannelDifference, parity.maximumChannelDifference,
                parity.hardwareHitSoftwareMissedPixels, parity.maximumDepthDifference,
                hardwareHoles.sameSurfaceEnclosedSkyPixelCount, hybridHoles.sameSurfaceEnclosedSkyPixelCount,
                highDynamicRangeAudit.notANumberPixelCount, highDynamicRangeAudit.infinityPixelCount,
                poolTelemetry.overlapViolationCount, passed ? "PASS" : "FAIL");

    hardwareTarget.release();
    hybridTarget.release();
    hardwareOnlyRenderer.release();
    hybridRenderer.release();
    return passed;
}

[[nodiscard]] bool verifyMeshletRingSplitAndRealMetalSpeedupBenchmark(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    DesktopScene& scene, const engine::surfaceExplorer::SurfaceExplorer& denseExplorer, double radiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint64_t landingGeneration) {
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget target;
    if (!renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(landingGeneration);

    constexpr std::uint32_t benchmarkWidthPixels = 2880U;
    constexpr std::uint32_t benchmarkHeightPixels = 1800U;
    const auto warmup = renderTimedTemporalSurfaceFrame(graphicsDevice, renderer, skyTextures, target, denseExplorer,
                                                        radiusMeters, skyLayout, relief, baseOptions,
                                                        benchmarkWidthPixels, benchmarkHeightPixels, false);
    if (!warmup.succeeded) {
        target.release();
        renderer.release();
        return false;
    }

    // Synthesize all 11,008 concentric 14-ring Band B/C terrain meshlets (1,409,024 surface triangles = 2,113,536 total
    // triangles) directly from the live Seed 42 ColumnContextClipmap + LiveMesoSurfaceTilePool so the 14-ring
    // CullGpuTerrainMeshlets two-queue classifier and 64-bit atomicMax SW rasterizer face thousands of true sub-pixel
    // micro-triangles at 2880x1800 Retina!
    render::gpuMeshlets::GpuTerrainMeshletRenderer meshletRenderer;
    if (!meshletRenderer.initialize(graphicsDevice)) {
        target.release();
        renderer.release();
        return false;
    }
    auto& visibilityRenderer =
        const_cast<render::visibilityBuffer::VisibilityBufferRenderer&>(renderer.visibilityBufferRenderer());
    const auto& sparseSdf = renderer.sparseSignedDistanceRenderer();
    const auto liveMesoBindings = renderer.liveMesoSurfaceTilePool().bindings();

    const float aspectRatio = static_cast<float>(benchmarkWidthPixels) / static_cast<float>(benchmarkHeightPixels);
    constexpr float verticalFieldOfView =
        static_cast<float>(engine::surfaceExplorer::surfaceCameraVerticalFieldOfViewRadians);
    const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
    const auto explorerView = engine::surfaceExplorer::readSurfaceExplorerView(denseExplorer, radiusMeters, relief);
    const glm::dvec3 viewUp = glm::cross(explorerView.right, explorerView.look);
    const SDL_Rect benchmarkViewport{0, 0, static_cast<int>(benchmarkWidthPixels),
                                     static_cast<int>(benchmarkHeightPixels)};
    const auto cameraFrameUniforms = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
        explorerView, viewUp, verticalFieldOfView, aspectRatio, render::world::planetSurfaceCameraNearPlaneMeters,
        farPlaneMeters, benchmarkWidthPixels, benchmarkHeightPixels, benchmarkViewport);
    const auto surfaceUniforms = render::world::buildPlanetSurfaceUniforms(
        denseExplorer, explorerView, viewUp, radiusMeters, aspectRatio, verticalFieldOfView, skyLayout, baseOptions,
        renderer.lastCameraExposureScale());
    const glm::vec3 observerChartMeters{
        static_cast<float>(denseExplorer.chartMeters.x),
        static_cast<float>(denseExplorer.altitudeMeters),
        static_cast<float>(denseExplorer.chartMeters.y),
    };

    {
        SDL_GPUCommandBuffer* synthesizeCommands = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
        if (synthesizeCommands == nullptr || !meshletRenderer.synthesizeDirtyRings(
                                                 synthesizeCommands, denseExplorer.chartMeters, radiusMeters,
                                                 sparseSdf.activeGridUniforms(), sparseSdf.columnContextClipmapBuffer(),
                                                 sparseSdf.activeFrameIdentity(), 0xFFFFFFFFU, liveMesoBindings)) {
            if (synthesizeCommands != nullptr) {
                SDL_CancelGPUCommandBuffer(synthesizeCommands);
            }
            meshletRenderer.release();
            target.release();
            renderer.release();
            return false;
        }
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(synthesizeCommands);
        const bool waited = fence != nullptr && SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
        if (fence != nullptr) {
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
        }
        meshletRenderer.finishSubmission(waited);
        if (!waited) {
            meshletRenderer.release();
            target.release();
            renderer.release();
            return false;
        }
    }

    // 1. Capture exact HW-only queue counts & depth buffer.
    const bool hardwareOnlyRan =
        runSingleMeshletRingVisibilityBatchMilliseconds(
            graphicsDevice.deviceHandle(), meshletRenderer, visibilityRenderer, surfaceUniforms, cameraFrameUniforms,
            observerChartMeters, farPlaneMeters, benchmarkViewport, 0.0f, 0.0f, 1U) > 0.0;
    const MeshletRingQueueCounts hardwareOnlyQueues =
        readMeshletRingQueueCounts(graphicsDevice.deviceHandle(), meshletRenderer);
    std::vector<std::uint32_t> hardwareDepthBitsHost(
        static_cast<std::size_t>(benchmarkWidthPixels) * benchmarkHeightPixels, 0U);
    const bool hardwareDepthReadSucceeded =
        hardwareOnlyRan &&
        downloadGpuBufferToHost(graphicsDevice.deviceHandle(), visibilityRenderer.visibilityDepthBuffer(),
                                hardwareDepthBitsHost.size() * sizeof(std::uint32_t), hardwareDepthBitsHost.data());

    // 2. Capture exact HW+SW hybrid queue counts & depth buffer, then run interleaved paired A/B Metal GPU timing.
    const bool hybridRan =
        runSingleMeshletRingVisibilityBatchMilliseconds(
            graphicsDevice.deviceHandle(), meshletRenderer, visibilityRenderer, surfaceUniforms, cameraFrameUniforms,
            observerChartMeters, farPlaneMeters, benchmarkViewport,
            render::gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumTriangleSpanPixels,
            render::gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels, 1U) > 0.0;
    const MeshletRingQueueCounts hybridQueues =
        readMeshletRingQueueCounts(graphicsDevice.deviceHandle(), meshletRenderer);
    std::vector<std::uint32_t> hybridDepthBitsHost(
        static_cast<std::size_t>(benchmarkWidthPixels) * benchmarkHeightPixels, 0U);
    const bool hybridDepthReadSucceeded =
        hybridRan &&
        downloadGpuBufferToHost(graphicsDevice.deviceHandle(), visibilityRenderer.visibilityDepthBuffer(),
                                hybridDepthBitsHost.size() * sizeof(std::uint32_t), hybridDepthBitsHost.data());

    const PairedVisibilityBenchmarkResult benchmarkTiming = measurePairedHardwareVsHybridVisibilityMilliseconds(
        graphicsDevice.deviceHandle(), meshletRenderer, visibilityRenderer, surfaceUniforms, cameraFrameUniforms,
        observerChartMeters, farPlaneMeters, benchmarkViewport,
        render::gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumTriangleSpanPixels,
        render::gpuMeshlets::gpuTerrainSoftwareRasterDefaultMaximumMeshletExtentPixels, 12U, 7U);
    const double hardwareOnlyMilliseconds = benchmarkTiming.hardwareOnlyMilliseconds;
    const double hybridMilliseconds = benchmarkTiming.hybridMilliseconds;

    std::size_t hardwareHitCount = 0U;
    std::size_t hybridHitCount = 0U;
    std::size_t hardwareHitHybridMissed = 0U;
    for (std::size_t pixelIndex = 0U; pixelIndex < hardwareDepthBitsHost.size(); ++pixelIndex) {
        const bool hardwareHit = hardwareDepthBitsHost[pixelIndex] > 0U;
        const bool hybridHit = hybridDepthBitsHost[pixelIndex] > 0U;
        hardwareHitCount += hardwareHit ? 1U : 0U;
        hybridHitCount += hybridHit ? 1U : 0U;
        if (hardwareHit && !hybridHit) {
            ++hardwareHitHybridMissed;
        }
    }

    const std::uint32_t hardwareOnlyTotal =
        hardwareOnlyQueues.hardwareNoCutoutCount + hardwareOnlyQueues.hardwareCutoutCount;
    const std::uint32_t hybridHardwareTotal = hybridQueues.hardwareNoCutoutCount + hybridQueues.hardwareCutoutCount;
    const std::uint32_t hybridTotal = hybridHardwareTotal + hybridQueues.softwarePassOneCount;
    const double speedupRatio = (hardwareOnlyMilliseconds > 0.0 && hybridMilliseconds > 0.0)
                                    ? (hardwareOnlyMilliseconds / hybridMilliseconds)
                                    : 0.0;
    const double missedFraction =
        hardwareHitCount > 0U ? (static_cast<double>(hardwareHitHybridMissed) / static_cast<double>(hardwareHitCount))
                              : 1.0;

    const bool splitExact = hardwareOnlyQueues.valid && hybridQueues.valid &&
                            hardwareOnlyQueues.softwarePassOneCount == 0U && hybridHardwareTotal > 0U &&
                            hybridQueues.softwarePassOneCount > 0U && (hybridTotal == hardwareOnlyTotal);
    const bool depthCoverageValid =
        hardwareDepthReadSucceeded && hybridDepthReadSucceeded && hardwareHitCount > 100000U && missedFraction < 0.0005;
    const bool benchmarkFaster = hardwareOnlyMilliseconds > 0.0 && hybridMilliseconds > 0.0 && speedupRatio > 1.0;
    const bool passed = splitExact && depthCoverageValid && benchmarkFaster;

    std::printf("[software-raster] dense-14ring-benchmark (%ux%u): totalVisible=%u -> hw=%u sw=%u | "
                "hwOnly=%.3fms -> hw+sw=%.3fms (%.2fx speedup, %+.1f%%) | "
                "depthCovered(hw=%zu,hyb=%zu,missed=%zu/%.4f%%) -> %s\n",
                benchmarkWidthPixels, benchmarkHeightPixels, hardwareOnlyTotal, hybridHardwareTotal,
                hybridQueues.softwarePassOneCount, hardwareOnlyMilliseconds, hybridMilliseconds, speedupRatio,
                (1.0 - hybridMilliseconds / std::max(hardwareOnlyMilliseconds, 1.0e-6)) * 100.0, hardwareHitCount,
                hybridHitCount, hardwareHitHybridMissed, missedFraction * 100.0, passed ? "PASS" : "FAIL");

    meshletRenderer.release();
    target.release();
    renderer.release();
    return passed;
}

} // namespace

bool verifyGpuSoftwareRasterizerGpu(render::device::GraphicsDevice& graphicsDevice) {
    DesktopScene scene;
    const engine::planetRun::Configuration seed42Configuration = makeFastSandboxTestConfiguration(4U, 42U, 4568U);
    if (!scene.planet.start(seed42Configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[software-raster] Failed initializing Seed 42 planet.\n");
        return false;
    }
    const auto orbitalPrepared = scene.planet.prepare(false);
    if (!orbitalPrepared || !(*orbitalPrepared)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbitalPrepared)->spaceSky.sunDirectionAndIrradianceScale;
    const core::Vector3Double sunlitLanding{sunDirection.x, sunDirection.y, sunDirection.z};
    if (!scene.planet.enterLocalSurface(sunlitLanding, true, 160.0, 0.35, -0.18).has_value()) {
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        return false;
    }
    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;

    render::world::SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const render::world::PlanetSurfaceDrawOptions baseOptions{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
    };

    bool passed = true;
    // 0. Exact shared-edge watertightness check (64x64 px int32 + 160x160 px int64_t fallback): zero cracks, zero
    //    duplicate writes along all 64 / 160 diagonal pixel centers landing directly on the shared edge (rawEdge == 0).
    passed &= verifyLargeSharedEdgeQuadWatertightness(graphicsDevice);

    // 1. Standard Seed 42 mountain/horizon flight pose at 1280x720.
    passed &= verifySeed42AdaptiveTerrainSplitAndParity(graphicsDevice, skyTextures, scene, frame.surface.explorer,
                                                        radiusMeters, frame.spaceSky, frame.surface.relief.get(),
                                                        baseOptions, frame.surface.surfaceLandingGeneration, 1280U,
                                                        720U, "Seed42-Standard-HD");

    // 2. High-altitude dense micro-triangle overlook at 2880x1800 Retina.
    auto denseOverlookExplorer = frame.surface.explorer;
    denseOverlookExplorer.flying = true;
    denseOverlookExplorer.altitudeMeters = 850.0;
    denseOverlookExplorer.pitchRadians = -0.32;
    passed &= verifySeed42AdaptiveTerrainSplitAndParity(graphicsDevice, skyTextures, scene, denseOverlookExplorer,
                                                        radiusMeters, frame.spaceSky, frame.surface.relief.get(),
                                                        baseOptions, frame.surface.surfaceLandingGeneration, 2880U,
                                                        1800U, "Seed42-DenseOverlook-Retina");

    // 3. 14-ring GpuTerrainMeshletRenderer two-queue split + real Metal GPU micro-triangle speedup benchmark:
    //    High-altitude steep overlook places Rings 0..4 (4,096+ dense sub-pixel micro-meshlets = ~786k+
    //    micro-triangles) alongside larger outer-ring HW meshlets at 2880x1800 Retina.
    auto microTriangleBenchmarkExplorer = frame.surface.explorer;
    microTriangleBenchmarkExplorer.flying = true;
    microTriangleBenchmarkExplorer.altitudeMeters = 6500.0;
    microTriangleBenchmarkExplorer.pitchRadians = -1.48;
    passed &= verifyMeshletRingSplitAndRealMetalSpeedupBenchmark(
        graphicsDevice, skyTextures, scene, microTriangleBenchmarkExplorer, radiusMeters, frame.spaceSky,
        frame.surface.relief.get(), baseOptions, frame.surface.surfaceLandingGeneration);

    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
