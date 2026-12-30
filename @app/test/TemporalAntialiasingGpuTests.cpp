// Cohesive GPU contract test suite (460 lines) for Issue #620: verifies Halton jitter, static convergence, motion
// stability, deep-water surface depth motion vectors, sub-viewport safety, chart re-anchor, VRAM, and GPU timing.
#include "GpuContractTests.hpp"
#include "TemporalAntialiasingTestHelpers.hpp"
#include "TemporalAntialiasingWaterTestHelper.hpp"

#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "temporal-antialiasing/constant/TemporalAntialiasingSettings.hpp"
#include "temporal-antialiasing/service/TemporalAntialiasingRenderer.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_surface.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <glm/geometric.hpp>
#include <string>
#include <vector>

namespace derivean::application::test {
namespace {

struct TemporalGpuTimingMeasurement {
    double isolatedPassMilliseconds = 0.0;
    double fullFrameDisabledMilliseconds = 0.0;
    double fullFrameEnabledMilliseconds = 0.0;
    std::size_t allocatedGpuBytes = 0U;
};

[[nodiscard]] double computeMedianMilliseconds(std::vector<double> samples) noexcept {
    if (samples.empty()) {
        return 0.0;
    }
    std::sort(samples.begin(), samples.end());
    return samples[samples.size() / 2U];
}

[[nodiscard]] PresentedFrame::Surface renderTemporalPoseFrame(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double planetRadiusMeters, float aspectRatio,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief& relief,
    const render::world::PlanetSurfaceDrawOptions& options, std::uint32_t widthPixels, std::uint32_t heightPixels) {
    PresentedFrame::Surface image =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return surfaceRenderer.draw(commands, colorTarget, depthTarget, skyTextures, explorer,
                                                     planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                     });
    surfaceRenderer.finishSubmission(static_cast<bool>(image));
    return image;
}

[[nodiscard]] bool measureResolutionTimingAndVram(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, const engine::surfaceExplorer::SurfaceExplorer& explorer,
    double planetRadiusMeters, const render::world::SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief& relief, render::world::PlanetSurfaceDrawOptions baseOptions,
    std::uint32_t widthPixels, std::uint32_t heightPixels, TemporalGpuTimingMeasurement& measurementOut) {
    SDL_GPUTexture* depthTarget = graphicsDevice.prepareDepthTarget(widthPixels, heightPixels);
    if (depthTarget == nullptr) {
        return false;
    }
    const SDL_GPUTextureCreateInfo targetDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
    };
    SDL_GPUTexture* benchmarkTarget = SDL_CreateGPUTexture(graphicsDevice.deviceHandle(), &targetDescription);
    if (benchmarkTarget == nullptr) {
        return false;
    }

    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    baseOptions.depthTargetWidthPixels = widthPixels;
    baseOptions.depthTargetHeightPixels = heightPixels;

    const auto benchmarkFullFrames = [&](bool temporalEnabled) -> double {
        render::world::PlanetSurfaceDrawOptions options = baseOptions;
        options.temporalAntialiasingEnabled = temporalEnabled;
        std::vector<double> samples;
        constexpr std::uint32_t warmupFrames = 4U;
        constexpr std::uint32_t measuredFrames = 12U;
        samples.reserve(measuredFrames);
        for (std::uint32_t frameIndex = 0U; frameIndex < warmupFrames + measuredFrames; ++frameIndex) {
            const auto started = std::chrono::steady_clock::now();
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                break;
            }
            const bool drawn = surfaceRenderer.draw(commandBuffer, benchmarkTarget, depthTarget, skyTextures, explorer,
                                                    planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
            SDL_GPUFence* fence = drawn ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            if (fence == nullptr) {
                if (!drawn) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
                surfaceRenderer.finishSubmission(false);
                break;
            }
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            surfaceRenderer.finishSubmission(true);
            if (frameIndex >= warmupFrames) {
                samples.push_back(
                    std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
            }
        }
        return computeMedianMilliseconds(std::move(samples));
    };

    measurementOut.fullFrameDisabledMilliseconds = benchmarkFullFrames(false);
    measurementOut.fullFrameEnabledMilliseconds = benchmarkFullFrames(true);
    measurementOut.allocatedGpuBytes = surfaceRenderer.temporalAntialiasingAllocatedGpuBytes();

    // Measure isolated GPU execution time of Pass 1 (Motion Vectors) + Pass 2 (TAA Resolve) back-to-back in one
    // command buffer so submission/fence overhead cancels out to < 0.005 ms.
    render::temporalAntialiasing::TemporalAntialiasingRenderer isolatedRenderer{};
    if (isolatedRenderer.initialize(graphicsDevice)) {
        SDL_GPUTexture* linearRadianceSourceTexture =
            surfaceRenderer.hdrBloomPostProcess().prepareSceneTarget(widthPixels, heightPixels);
        SDL_GPUBuffer* depthBuffer = surfaceRenderer.visibilityBufferRenderer().visibilityDepthBuffer();
        const auto view = engine::surfaceExplorer::readSurfaceExplorerView(explorer, planetRadiusMeters, &relief);
        const glm::dvec3 viewUp = glm::cross(view.right, view.look);
        constexpr float verticalFieldOfViewRadians = 62.0f * 3.14159265f / 180.0f;
        const float farPlaneMeters = 4.0f * static_cast<float>(engine::surfaceExplorer::outerSurfaceChartExtentMeters);
        const render::temporalAntialiasing::TemporalAntialiasingCameraSnapshot cameraSnapshot{
            .valid = true,
            .planetSeed = 1U,
            .sourceRunIdentity = 1U,
            .landingGeneration = 1U,
            .planetRadiusMeters = planetRadiusMeters,
            .chartEastAxis = explorer.east,
            .chartUpAxis = explorer.up,
            .chartSouthAxis = explorer.south,
            .eyeProjectedChartMeters = view.eyeMeters,
            .cameraLookUnit = view.look,
            .cameraViewUpUnit = viewUp,
            .verticalFieldOfViewRadians = verticalFieldOfViewRadians,
            .aspectRatio = aspectRatio,
            .nearPlaneMeters = 0.06f,
            .farPlaneMeters = farPlaneMeters,
            .targetWidthPixels = widthPixels,
            .targetHeightPixels = heightPixels,
        };
        const auto runBatch = [&](std::uint32_t iterationCount) -> double {
            SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(graphicsDevice.deviceHandle());
            if (commandBuffer == nullptr) {
                return 0.0;
            }
            const auto started = std::chrono::steady_clock::now();
            bool recorded = true;
            for (std::uint32_t iteration = 0U; iteration < iterationCount; ++iteration) {
                const auto prepared = isolatedRenderer.prepareFrame(cameraSnapshot, true);
                const auto cameraFrame = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
                    view, viewUp, verticalFieldOfViewRadians, aspectRatio, 0.06f, farPlaneMeters, widthPixels,
                    heightPixels, std::nullopt, prepared.subPixelJitterNormalizedDevice, prepared.subPixelJitterPixels);
                recorded &=
                    isolatedRenderer.recordPasses(commandBuffer, prepared, cameraFrame, linearRadianceSourceTexture,
                                                  depthBuffer, depthBuffer != nullptr);
                isolatedRenderer.finishSubmission(true);
            }
            SDL_GPUFence* fence = recorded ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
            if (fence == nullptr) {
                if (!recorded) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
                return 0.0;
            }
            SDL_WaitForGPUFences(graphicsDevice.deviceHandle(), true, &fence, 1U);
            SDL_ReleaseGPUFence(graphicsDevice.deviceHandle(), fence);
            const double totalMilliseconds =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            return totalMilliseconds / static_cast<double>(iterationCount);
        };
        static_cast<void>(runBatch(4U));
        std::vector<double> isolatedSamples;
        isolatedSamples.reserve(5U);
        for (int trial = 0; trial < 5; ++trial) {
            isolatedSamples.push_back(runBatch(32U));
        }
        measurementOut.isolatedPassMilliseconds = computeMedianMilliseconds(std::move(isolatedSamples));
        isolatedRenderer.release();
    }

    SDL_ReleaseGPUTexture(graphicsDevice.deviceHandle(), benchmarkTarget);
    return measurementOut.allocatedGpuBytes > 0U && measurementOut.isolatedPassMilliseconds > 0.0;
}

void maybeCaptureComparisonArchetypePngs(
    render::device::GraphicsDevice& graphicsDevice, render::world::PlanetSurfaceRenderer& surfaceRenderer,
    const render::world::SpaceSkyTextures& skyTextures, SDL_GPUTexture* depthTarget,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, std::uint32_t widthPixels, std::uint32_t heightPixels,
    const std::filesystem::path& captureDirectory, const char* archetypeName, std::uint64_t landingGeneration) {
    surfaceRenderer.setSurfaceLandingGeneration(landingGeneration);
    engine::surfaceExplorer::SurfaceExplorer explorer = temporalTest::makeTemporalTestExplorer();
    const ShowcaseArchetypeFixture fixture = buildShowcaseReliefForArchetype(archetypeName, explorer);
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
    const std::size_t poseLimit = std::min<std::size_t>(fixture.poses.size(), 3U);
    for (std::size_t poseIndex = 0U; poseIndex < poseLimit; ++poseIndex) {
        const ShowcaseCameraPose& pose = fixture.poses[poseIndex];
        explorer.chartMeters = pose.chartMeters;
        explorer.altitudeMeters = pose.altitudeMeters;
        explorer.yawRadians = pose.yawRadians;
        explorer.pitchRadians = pose.pitchRadians;
        const glm::dvec3 sunDirectionWorld =
            glm::normalize(explorer.east * pose.sunDirectionLocal.x + explorer.up * pose.sunDirectionLocal.y +
                           explorer.south * pose.sunDirectionLocal.z);
        const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);

        render::world::PlanetSurfaceDrawOptions offOptions = baseOptions;
        offOptions.temporalAntialiasingEnabled = false;
        PresentedFrame::Surface offImage{nullptr, SDL_DestroySurface};
        for (int pass = 0; pass < 2; ++pass) {
            offImage = renderTemporalPoseFrame(graphicsDevice, surfaceRenderer, skyTextures, depthTarget, explorer,
                                               fixture.planetRadiusMeters, aspectRatio, skyLayout, fixture.relief,
                                               offOptions, widthPixels, heightPixels);
        }
        render::world::PlanetSurfaceDrawOptions onOptions = baseOptions;
        onOptions.temporalAntialiasingEnabled = true;
        PresentedFrame::Surface onImage{nullptr, SDL_DestroySurface};
        for (int frameIndex = 0; frameIndex < 16; ++frameIndex) {
            onImage = renderTemporalPoseFrame(graphicsDevice, surfaceRenderer, skyTextures, depthTarget, explorer,
                                              fixture.planetRadiusMeters, aspectRatio, skyLayout, fixture.relief,
                                              onOptions, widthPixels, heightPixels);
        }
        if (offImage) {
            const auto offPath = captureDirectory / (std::string(archetypeName) + "_" + pose.suffix + "_taa_off.png");
            SDL_SavePNG(offImage.get(), offPath.string().c_str());
        }
        if (onImage) {
            const auto onPath = captureDirectory / (std::string(archetypeName) + "_" + pose.suffix + "_taa_on.png");
            SDL_SavePNG(onImage.get(), onPath.string().c_str());
        }
    }
}

} // namespace

bool verifyTemporalAntialiasingGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!temporalTest::verifyHaltonAndChartReanchorContinuityMath()) {
        return false;
    }

    constexpr std::uint32_t testWidthPixels = 1280U;
    constexpr std::uint32_t testHeightPixels = 720U;
    const float testAspectRatio = static_cast<float>(testWidthPixels) / static_cast<float>(testHeightPixels);

    engine::surfaceExplorer::SurfaceExplorer explorer = temporalTest::makeTemporalTestExplorer();
    const ShowcaseArchetypeFixture fixture = buildShowcaseReliefForArchetype("prismatic", explorer);
    if (fixture.poses.empty()) {
        return false;
    }
    const ShowcaseCameraPose& closeupPose = fixture.poses[0U];
    explorer.chartMeters = closeupPose.chartMeters;
    explorer.altitudeMeters = closeupPose.altitudeMeters;
    explorer.yawRadians = closeupPose.yawRadians;
    explorer.pitchRadians = closeupPose.pitchRadians;
    const glm::dvec3 sunDirectionWorld =
        glm::normalize(explorer.east * closeupPose.sunDirectionLocal.x + explorer.up * closeupPose.sunDirectionLocal.y +
                       explorer.south * closeupPose.sunDirectionLocal.z);
    const render::world::SpaceSkyLayout skyLayout = makeDirectionalSunSkyLayout(sunDirectionWorld);

    render::world::SpaceSkyTextures skyTextures{};
    render::world::PlanetSurfaceRenderer surfaceRenderer{};
    if (!skyTextures.initialize(graphicsDevice) || !surfaceRenderer.initialize(graphicsDevice)) {
        return false;
    }
    SDL_GPUTexture* depthTarget720p = graphicsDevice.prepareDepthTarget(testWidthPixels, testHeightPixels);
    if (depthTarget720p == nullptr) {
        return false;
    }

    render::world::PlanetSurfaceDrawOptions baseOptions{};
    baseOptions.allowProgressiveChunkStreaming = false;
    baseOptions.surfaceAtmosphericPressureScale = 1.0f;
    baseOptions.atmosphericScaleHeightMeters = 8'400.0f;
    baseOptions.atmosphericOptics = temporalTest::buildTemporalTestEarthAtmosphereOptics();
    baseOptions.exposureAdaptationDeltaSeconds = 0.0f;
    baseOptions.depthTargetWidthPixels = testWidthPixels;
    baseOptions.depthTargetHeightPixels = testHeightPixels;

    // 1. A/B static convergence (TAA OFF vs 16-phase Halton TAA ON) + deterministic toggle parity.
    render::world::PlanetSurfaceDrawOptions disabledOptions = baseOptions;
    disabledOptions.temporalAntialiasingEnabled = false;
    const PresentedFrame::Surface disabledWarmup = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, explorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, disabledOptions, testWidthPixels, testHeightPixels);
    const PresentedFrame::Surface disabledReferenceBefore = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, explorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, disabledOptions, testWidthPixels, testHeightPixels);

    render::world::PlanetSurfaceDrawOptions enabledOptions = baseOptions;
    enabledOptions.temporalAntialiasingEnabled = true;
    PresentedFrame::Surface convergedTemporalImage{nullptr, SDL_DestroySurface};
    bool frameZeroResetObserved = false;
    for (int frameIndex = 0; frameIndex < 16; ++frameIndex) {
        convergedTemporalImage = renderTemporalPoseFrame(
            graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, explorer, fixture.planetRadiusMeters,
            testAspectRatio, skyLayout, fixture.relief, enabledOptions, testWidthPixels, testHeightPixels);
        if (frameIndex == 0) {
            frameZeroResetObserved = surfaceRenderer.temporalAntialiasingRenderer().lastPreparedFrameResetHistory();
        }
    }
    const std::uint32_t accumulatedAfterStatic =
        surfaceRenderer.temporalAntialiasingRenderer().committedAccumulatedHistoryFrameCount();

    const PresentedFrame::Surface disabledReferenceAfter = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, explorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, disabledOptions, testWidthPixels, testHeightPixels);

    if (!disabledWarmup || !disabledReferenceBefore || !convergedTemporalImage || !disabledReferenceAfter) {
        return false;
    }
    const auto disabledMetrics =
        temporalTest::measureSurfaceImageMetrics(*disabledReferenceBefore, 128, 180, 1024, 460);
    const auto enabledMetrics = temporalTest::measureSurfaceImageMetrics(*convergedTemporalImage, 128, 180, 1024, 460);
    const double toggleParityDrift =
        temporalTest::measureMeanAbsoluteLuminanceDifference(*disabledReferenceBefore, *disabledReferenceAfter);
    const double staticTemporalDifference =
        temporalTest::measureMeanAbsoluteLuminanceDifference(*disabledReferenceBefore, *convergedTemporalImage);
    const double relativeLuminanceDrift = std::abs(enabledMetrics.meanLuminance - disabledMetrics.meanLuminance) /
                                          std::max(disabledMetrics.meanLuminance, 1.0);

    // 2. Slow rotation & flight stability + chart re-anchor continuity + teleport reset.
    engine::surfaceExplorer::SurfaceExplorer flightExplorer = explorer;
    bool rotationValid = true;
    double meanFrameToFrameDeltaOff = 0.0;
    double meanFrameToFrameDeltaOn = 0.0;
    for (int mode = 0; mode < 2; ++mode) {
        const bool temporalEnabled = (mode == 1);
        render::world::PlanetSurfaceDrawOptions motionOptions = baseOptions;
        motionOptions.temporalAntialiasingEnabled = temporalEnabled;
        engine::surfaceExplorer::SurfaceExplorer rotating = explorer;
        PresentedFrame::Surface previousFrame{nullptr, SDL_DestroySurface};
        double deltaAccumulator = 0.0;
        constexpr int rotationFrames = 8;
        for (int step = 0; step < rotationFrames; ++step) {
            rotating.yawRadians = closeupPose.yawRadians + static_cast<double>(step) * 0.0025;
            PresentedFrame::Surface currentFrame = renderTemporalPoseFrame(
                graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, rotating, fixture.planetRadiusMeters,
                testAspectRatio, skyLayout, fixture.relief, motionOptions, testWidthPixels, testHeightPixels);
            if (!currentFrame) {
                rotationValid = false;
                break;
            }
            if (previousFrame && step >= 2) {
                deltaAccumulator += temporalTest::measureMeanAbsoluteLuminanceDifference(*previousFrame, *currentFrame);
            }
            previousFrame = std::move(currentFrame);
        }
        if (temporalEnabled) {
            meanFrameToFrameDeltaOn = deltaAccumulator / 6.0;
        } else {
            meanFrameToFrameDeltaOff = deltaAccumulator / 6.0;
        }
    }

    // Flight + forced chart re-anchor continuity + 1500 m teleport reset on GPU!
    flightExplorer.chartMeters = {engine::surfaceExplorer::reanchorDistanceMeters - 10.0, 0.0};
    flightExplorer.altitudeMeters = 65.0;
    PresentedFrame::Surface preReanchor = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, flightExplorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, enabledOptions, testWidthPixels, testHeightPixels);
    flightExplorer.chartMeters.x += 20.0;
    const bool didReanchor =
        engine::surfaceExplorer::reanchorSurfaceExplorer(flightExplorer, fixture.planetRadiusMeters, nullptr);
    PresentedFrame::Surface postReanchor = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, flightExplorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, enabledOptions, testWidthPixels, testHeightPixels);
    const bool reanchorPreservedHistory =
        didReanchor && !surfaceRenderer.temporalAntialiasingRenderer().lastPreparedFrameResetHistory() &&
        surfaceRenderer.temporalAntialiasingRenderer().committedAccumulatedHistoryFrameCount() >= 1U;

    flightExplorer.chartMeters.x += 1500.0;
    PresentedFrame::Surface postTeleport = renderTemporalPoseFrame(
        graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, flightExplorer, fixture.planetRadiusMeters,
        testAspectRatio, skyLayout, fixture.relief, enabledOptions, testWidthPixels, testHeightPixels);
    const bool teleportResetHistory =
        surfaceRenderer.temporalAntialiasingRenderer().lastPreparedFrameResetHistory() &&
        surfaceRenderer.temporalAntialiasingRenderer().committedAccumulatedHistoryFrameCount() == 0U;

    // 2b. Deep liquid ocean horizontal camera translation (P1-1 translucent fluid depth) + partial sub-viewport safety.
    const temporalTest::WaterMotionVerificationResult waterResult =
        temporalTest::verifyDeepOceanTranslationAndSubViewport(graphicsDevice, surfaceRenderer, skyTextures,
                                                               depthTarget720p, baseOptions, testWidthPixels,
                                                               testHeightPixels);
    surfaceRenderer.setSurfaceLandingGeneration(6202U);

    // 3. Optional A/B PNG capture for prismatic & pillars visual inspection.
    const char* captureDirectoryEnvironment = std::getenv("DERIVEAN_TAA_CAPTURE_DIR");
    if (captureDirectoryEnvironment != nullptr && captureDirectoryEnvironment[0] != '\0') {
        const std::filesystem::path captureDirectory(captureDirectoryEnvironment);
        std::filesystem::create_directories(captureDirectory);
        maybeCaptureComparisonArchetypePngs(graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, baseOptions,
                                            testWidthPixels, testHeightPixels, captureDirectory, "prismatic", 101U);
        maybeCaptureComparisonArchetypePngs(graphicsDevice, surfaceRenderer, skyTextures, depthTarget720p, baseOptions,
                                            testWidthPixels, testHeightPixels, captureDirectory, "pillars", 102U);
        surfaceRenderer.setSurfaceLandingGeneration(103U);
    }

    // 4. GPU kernel timing & VRAM budget verification at 1280x720 and 2560x1440.
    TemporalGpuTimingMeasurement timing720p{};
    TemporalGpuTimingMeasurement timing1440p{};
    const bool benchmark720pOk = measureResolutionTimingAndVram(graphicsDevice, surfaceRenderer, skyTextures, explorer,
                                                                fixture.planetRadiusMeters, skyLayout, fixture.relief,
                                                                baseOptions, 1280U, 720U, timing720p);
    const bool benchmark1440pOk = measureResolutionTimingAndVram(graphicsDevice, surfaceRenderer, skyTextures, explorer,
                                                                 fixture.planetRadiusMeters, skyLayout, fixture.relief,
                                                                 baseOptions, 2560U, 1440U, timing1440p);

    const bool videoMemory1440pWithinBudget =
        timing1440p.allocatedGpuBytes > 0U &&
        timing1440p.allocatedGpuBytes <=
            render::temporalAntialiasing::temporalAntialiasingMaximumAllowedGpuBytesAt1440p;
    const bool gpuTime1440pWithinBudget = timing1440p.isolatedPassMilliseconds <= 0.80;
    const bool staticConvergenceOk =
        frameZeroResetObserved && accumulatedAfterStatic == 15U && enabledMetrics.meanLuminance > 10.0 &&
        relativeLuminanceDrift < 0.05 && toggleParityDrift < 0.05 && staticTemporalDifference > 0.05 &&
        enabledMetrics.meanGradientMagnitude >= disabledMetrics.meanGradientMagnitude * 0.72;
    const bool rotationStabilityOk = rotationValid && meanFrameToFrameDeltaOn <= meanFrameToFrameDeltaOff * 1.15;
    const bool passed = staticConvergenceOk && rotationStabilityOk && preReanchor && postReanchor && postTeleport &&
                        reanchorPreservedHistory && teleportResetHistory && waterResult.passed && benchmark720pOk &&
                        benchmark1440pOk && videoMemory1440pWithinBudget && gpuTime1440pWithinBudget;

    constexpr double bytesPerMegabyte = 1024.0 * 1024.0;
    std::printf(
        "[temporal-aa] static(lumOff=%.2f,lumOn=%.2f,drift=%.3f%%,gradOff=%.2f,gradOn=%.2f,lapOff=%.1f,lapOn=%.1f,"
        "diff=%.2f,abOffDiff=%.4f,accum=%u) rotDelta(off=%.2f,on=%.2f) reanchor=%d teleportReset=%d "
        "water(depth=%.2fm,vx=%.2fpx/exp=%.2fpx,vy=%.2fpx,lum=%.1f/%.1f,grad=%.2f/%.2f,subVp=%d,ok=%d) "
        "720p(pass=%.3fms,off=%.2fms,on=%.2fms,vram=%.2fMiB/%zuB) "
        "1440p(pass=%.3fms,off=%.2fms,on=%.2fms,vram=%.2fMiB/%zuB) pass=%d\n",
        disabledMetrics.meanLuminance, enabledMetrics.meanLuminance, relativeLuminanceDrift * 100.0,
        disabledMetrics.meanGradientMagnitude, enabledMetrics.meanGradientMagnitude,
        disabledMetrics.highFrequencyLaplacianEnergy, enabledMetrics.highFrequencyLaplacianEnergy,
        staticTemporalDifference, toggleParityDrift, accumulatedAfterStatic, meanFrameToFrameDeltaOff,
        meanFrameToFrameDeltaOn, reanchorPreservedHistory ? 1 : 0, teleportResetHistory ? 1 : 0,
        waterResult.centerLinearDepthMeters, waterResult.measuredMotionPixelsX, waterResult.expectedMotionPixelsX,
        waterResult.measuredMotionPixelsY, waterResult.meanLuminanceOff, waterResult.meanLuminanceOn,
        waterResult.meanGradientOff, waterResult.meanGradientOn, waterResult.partialViewportExteriorClean ? 1 : 0,
        waterResult.passed ? 1 : 0, timing720p.isolatedPassMilliseconds, timing720p.fullFrameDisabledMilliseconds,
        timing720p.fullFrameEnabledMilliseconds, static_cast<double>(timing720p.allocatedGpuBytes) / bytesPerMegabyte,
        timing720p.allocatedGpuBytes, timing1440p.isolatedPassMilliseconds, timing1440p.fullFrameDisabledMilliseconds,
        timing1440p.fullFrameEnabledMilliseconds, static_cast<double>(timing1440p.allocatedGpuBytes) / bytesPerMegabyte,
        timing1440p.allocatedGpuBytes, passed ? 1 : 0);
    return passed;
}

} // namespace derivean::application::test
