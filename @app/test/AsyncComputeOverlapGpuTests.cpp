// Cohesive GPU contract & paired A/B benchmark suite (304 lines) verifying Issue #823 Async Compute Overlap:
// DAG/hazard/wave-aliasing safety proofs, bit-exact 0-delta RGB parity + HDR NaN/Inf audit under MTL_DEBUG_LAYER=1,
// and paired symmetric interleaved GPU frame timing at 1280x720 HD and 2880x1800 Retina.
#include "GpuContractTests.hpp"

#include "AsyncComputeOverlapCompilerChecks.hpp"
#include "OffscreenGpuReadbackTarget.hpp"
#include "SunlitDeepLiquidOceanSite.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace derivean::render::temporalSuperResolution;
using namespace derivean::render::world;

struct TimingStatistics {
    double medianMilliseconds = 0.0;
    double meanMilliseconds = 0.0;
};

[[nodiscard]] TimingStatistics summarizeMilliseconds(std::vector<double> samples) noexcept {
    if (samples.empty()) {
        return {};
    }
    std::ranges::sort(samples);
    const std::size_t middle = samples.size() / 2U;
    const double median =
        (samples.size() % 2U == 1U) ? samples[middle] : 0.5 * (samples[middle - 1U] + samples[middle]);
    const double sum = std::accumulate(samples.begin(), samples.end(), 0.0);
    return TimingStatistics{
        .medianMilliseconds = median,
        .meanMilliseconds = sum / static_cast<double>(samples.size()),
    };
}

[[nodiscard]] bool verifyResolutionParityAndBenchmark(
    render::device::GraphicsDevice& graphicsDevice, const SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, const SpaceSkyLayout& skyLayout,
    const engine::surfaceExplorer::SurfaceRelief* relief, const PlanetSurfaceDrawOptions& baseOptions,
    const std::shared_ptr<core::WorkQueue>& sharedWorkQueue, std::uint64_t landingGeneration, std::uint32_t widthPixels,
    std::uint32_t heightPixels, const char* resolutionLabel) {
    PlanetSurfaceRenderer serialRenderer;
    PlanetSurfaceRenderer overlappedSingleRenderer;
    PlanetSurfaceRenderer overlappedAuxiliaryRenderer;
    OffscreenGpuReadbackTarget serialTarget;
    OffscreenGpuReadbackTarget overlappedSingleTarget;
    OffscreenGpuReadbackTarget overlappedAuxiliaryTarget;
    if (!serialRenderer.initialize(graphicsDevice) || !overlappedSingleRenderer.initialize(graphicsDevice) ||
        !overlappedAuxiliaryRenderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[async-compute-overlap] Failed initializing surface renderers for %s.\n",
                     resolutionLabel);
        return false;
    }
    for (PlanetSurfaceRenderer* renderer : {&serialRenderer, &overlappedSingleRenderer, &overlappedAuxiliaryRenderer}) {
        renderer->setSharedWorkQueue(sharedWorkQueue);
        renderer->setSurfaceLandingGeneration(landingGeneration);
    }

    const auto makeOptions = [&](bool overlapEnabled, bool auxiliaryCommandBufferEnabled) {
        PlanetSurfaceDrawOptions options = baseOptions;
        options.asyncComputeOverlapEnabled = overlapEnabled;
        options.enableAuxiliaryAsyncComputeCommandBuffer = auxiliaryCommandBufferEnabled;
        options.temporalSuperResolution = {
            .mode = TemporalResolutionMode::FixedScale,
            .fixedRenderScale = 1.00f,
            .sharpeningStrength = defaultTemporalSharpeningStrength,
        };
        return options;
    };
    const PlanetSurfaceDrawOptions serialOptions = makeOptions(false, false);
    const PlanetSurfaceDrawOptions overlappedSingleOptions = makeOptions(true, false);
    const PlanetSurfaceDrawOptions overlappedAuxiliaryOptions = makeOptions(true, true);

    // 1. Warm up identical steady-state frames and capture bit-exact RGB + HDR NaN/Inf audit.
    bool passed = true;
    TemporalRenderMeasurement serialFrame{};
    TemporalRenderMeasurement overlappedSingleFrame{};
    TemporalRenderMeasurement overlappedAuxiliaryFrame{};
    for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
        const bool captureRgb = (frameIndex == 1);
        serialFrame = renderTimedTemporalSurfaceFrame(graphicsDevice, serialRenderer, skyTextures, serialTarget,
                                                      explorer, radiusMeters, skyLayout, relief, serialOptions,
                                                      widthPixels, heightPixels, captureRgb);
        overlappedSingleFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, overlappedSingleRenderer, skyTextures, overlappedSingleTarget, explorer, radiusMeters,
            skyLayout, relief, overlappedSingleOptions, widthPixels, heightPixels, captureRgb);
        overlappedAuxiliaryFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, overlappedAuxiliaryRenderer, skyTextures, overlappedAuxiliaryTarget, explorer, radiusMeters,
            skyLayout, relief, overlappedAuxiliaryOptions, widthPixels, heightPixels, captureRgb);
        passed &= serialFrame.succeeded && overlappedSingleFrame.succeeded && overlappedAuxiliaryFrame.succeeded;
    }

    const ExactPixelParitySummary singleParity =
        compareCapturedRgbExact(overlappedSingleFrame.rgbFrame, serialFrame.rgbFrame);
    const ExactPixelParitySummary auxiliaryParity =
        compareCapturedRgbExact(overlappedAuxiliaryFrame.rgbFrame, serialFrame.rgbFrame);
    const auto singleHdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), overlappedSingleRenderer.filmicPostProcess().hdrSceneTexture(),
        overlappedSingleRenderer.filmicPostProcess().hdrSceneFormat(),
        overlappedSingleRenderer.filmicPostProcess().hdrSceneWidthPixels(),
        overlappedSingleRenderer.filmicPostProcess().hdrSceneHeightPixels(), "AsyncOverlapSingleHdr");
    const auto auxiliaryHdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), overlappedAuxiliaryRenderer.filmicPostProcess().hdrSceneTexture(),
        overlappedAuxiliaryRenderer.filmicPostProcess().hdrSceneFormat(),
        overlappedAuxiliaryRenderer.filmicPostProcess().hdrSceneWidthPixels(),
        overlappedAuxiliaryRenderer.filmicPostProcess().hdrSceneHeightPixels(), "AsyncOverlapAuxiliaryHdr");

    const PlanetSurfaceRendererTelemetry singleTelemetry = overlappedSingleRenderer.telemetry();
    const PlanetSurfaceRendererTelemetry auxiliaryTelemetry = overlappedAuxiliaryRenderer.telemetry();
    const render::renderGraph::TransientPoolTelemetry singlePoolTelemetry =
        overlappedSingleRenderer.transientPoolTelemetry();

    // 2. Paired symmetric interleaved A/B/C timing benchmark (eliminates thermal and DVFS drift).
    constexpr int warmupIterations = 4;
    constexpr int measuredPairs = 12;
    for (int warmupIndex = 0; warmupIndex < warmupIterations; ++warmupIndex) {
        passed &= renderTimedTemporalSurfaceFrame(graphicsDevice, serialRenderer, skyTextures, serialTarget, explorer,
                                                  radiusMeters, skyLayout, relief, serialOptions, widthPixels,
                                                  heightPixels, false)
                      .succeeded;
        passed &= renderTimedTemporalSurfaceFrame(graphicsDevice, overlappedSingleRenderer, skyTextures,
                                                  overlappedSingleTarget, explorer, radiusMeters, skyLayout, relief,
                                                  overlappedSingleOptions, widthPixels, heightPixels, false)
                      .succeeded;
        passed &= renderTimedTemporalSurfaceFrame(graphicsDevice, overlappedAuxiliaryRenderer, skyTextures,
                                                  overlappedAuxiliaryTarget, explorer, radiusMeters, skyLayout, relief,
                                                  overlappedAuxiliaryOptions, widthPixels, heightPixels, false)
                      .succeeded;
    }

    std::vector<double> serialFrameMilliseconds;
    std::vector<double> overlappedSingleFrameMilliseconds;
    std::vector<double> overlappedAuxiliaryFrameMilliseconds;
    std::vector<double> serialSubmitWaitMilliseconds;
    std::vector<double> overlappedSingleSubmitWaitMilliseconds;
    serialFrameMilliseconds.reserve(static_cast<std::size_t>(measuredPairs) * 2U);
    overlappedSingleFrameMilliseconds.reserve(static_cast<std::size_t>(measuredPairs) * 2U);
    overlappedAuxiliaryFrameMilliseconds.reserve(static_cast<std::size_t>(measuredPairs) * 2U);
    serialSubmitWaitMilliseconds.reserve(static_cast<std::size_t>(measuredPairs) * 2U);
    overlappedSingleSubmitWaitMilliseconds.reserve(static_cast<std::size_t>(measuredPairs) * 2U);

    const auto sampleSerial = [&]() {
        const auto measured = renderTimedTemporalSurfaceFrame(graphicsDevice, serialRenderer, skyTextures, serialTarget,
                                                              explorer, radiusMeters, skyLayout, relief, serialOptions,
                                                              widthPixels, heightPixels, false);
        passed &= measured.succeeded;
        serialFrameMilliseconds.push_back(measured.gpuFrameMilliseconds);
        serialSubmitWaitMilliseconds.push_back(measured.submitWaitMilliseconds);
    };
    const auto sampleSingle = [&]() {
        const auto measured = renderTimedTemporalSurfaceFrame(
            graphicsDevice, overlappedSingleRenderer, skyTextures, overlappedSingleTarget, explorer, radiusMeters,
            skyLayout, relief, overlappedSingleOptions, widthPixels, heightPixels, false);
        passed &= measured.succeeded;
        overlappedSingleFrameMilliseconds.push_back(measured.gpuFrameMilliseconds);
        overlappedSingleSubmitWaitMilliseconds.push_back(measured.submitWaitMilliseconds);
    };
    const auto sampleAuxiliary = [&]() {
        const auto measured = renderTimedTemporalSurfaceFrame(
            graphicsDevice, overlappedAuxiliaryRenderer, skyTextures, overlappedAuxiliaryTarget, explorer, radiusMeters,
            skyLayout, relief, overlappedAuxiliaryOptions, widthPixels, heightPixels, false);
        passed &= measured.succeeded;
        overlappedAuxiliaryFrameMilliseconds.push_back(measured.gpuFrameMilliseconds);
    };

    for (int pairIndex = 0; pairIndex < measuredPairs; ++pairIndex) {
        sampleSerial();
        sampleSingle();
        sampleAuxiliary();
        sampleAuxiliary();
        sampleSingle();
        sampleSerial();
    }

    const TimingStatistics serialStatistics = summarizeMilliseconds(serialFrameMilliseconds);
    const TimingStatistics singleStatistics = summarizeMilliseconds(overlappedSingleFrameMilliseconds);
    const TimingStatistics auxiliaryStatistics = summarizeMilliseconds(overlappedAuxiliaryFrameMilliseconds);
    const TimingStatistics serialSubmitStatistics = summarizeMilliseconds(serialSubmitWaitMilliseconds);
    const TimingStatistics singleSubmitStatistics = summarizeMilliseconds(overlappedSingleSubmitWaitMilliseconds);
    const double singleDeltaMilliseconds = serialStatistics.medianMilliseconds - singleStatistics.medianMilliseconds;
    const double singleSpeedupPercent = serialStatistics.medianMilliseconds > 0.0
                                            ? (100.0 * singleDeltaMilliseconds / serialStatistics.medianMilliseconds)
                                            : 0.0;
    const double auxiliaryDeltaMilliseconds =
        serialStatistics.medianMilliseconds - auxiliaryStatistics.medianMilliseconds;
    const double auxiliarySpeedupPercent =
        serialStatistics.medianMilliseconds > 0.0
            ? (100.0 * auxiliaryDeltaMilliseconds / serialStatistics.medianMilliseconds)
            : 0.0;

    const bool parityAndTelemetryValid =
        singleParity.maximumChannelDelta == 0U && singleParity.mismatchedPixelCount == 0U &&
        auxiliaryParity.maximumChannelDelta == 0U && auxiliaryParity.mismatchedPixelCount == 0U &&
        singleHdrAudit.present && singleHdrAudit.isZeroNotANumberAndInfinity() && auxiliaryHdrAudit.present &&
        auxiliaryHdrAudit.isZeroNotANumberAndInfinity() && singleTelemetry.asyncComputeOverlappedPassCount > 0U &&
        singleTelemetry.eliminatedComputeBarrierCount > 0U && singleTelemetry.asyncComputeCommandBufferCount == 0U &&
        auxiliaryTelemetry.asyncComputeCommandBufferCount == 1U && singlePoolTelemetry.overlapViolationCount == 0U &&
        singlePoolTelemetry.waveAliasingViolationCount == 0U &&
        overlappedSingleRenderer.gpuFluidRenderer().hasDrawableTranslucentFluid();
    passed &= parityAndTelemetryValid;

    std::printf(
        "[async-compute-overlap] %s (%ux%u): paritySingle(maxDelta=%u mismatch=%zu) parityAuxiliary(maxDelta=%u "
        "mismatch=%zu) hdr(NaN=%zu Inf=%zu) overlappedPasses=%u eliminatedBarriers=%u auxCmdBuffers(single=%u aux=%u) "
        "frameMedian(serial=%.3fms single=%.3fms delta=%+.3fms/%+.2f%% aux=%.3fms delta=%+.3fms/%+.2f%%) "
        "submitMedian(serial=%.3fms single=%.3fms) -> %s\n",
        resolutionLabel, widthPixels, heightPixels, singleParity.maximumChannelDelta, singleParity.mismatchedPixelCount,
        auxiliaryParity.maximumChannelDelta, auxiliaryParity.mismatchedPixelCount,
        singleHdrAudit.notANumberPixelCount + auxiliaryHdrAudit.notANumberPixelCount,
        singleHdrAudit.infinityPixelCount + auxiliaryHdrAudit.infinityPixelCount,
        singleTelemetry.asyncComputeOverlappedPassCount, singleTelemetry.eliminatedComputeBarrierCount,
        singleTelemetry.asyncComputeCommandBufferCount, auxiliaryTelemetry.asyncComputeCommandBufferCount,
        serialStatistics.medianMilliseconds, singleStatistics.medianMilliseconds, singleDeltaMilliseconds,
        singleSpeedupPercent, auxiliaryStatistics.medianMilliseconds, auxiliaryDeltaMilliseconds,
        auxiliarySpeedupPercent, serialSubmitStatistics.medianMilliseconds, singleSubmitStatistics.medianMilliseconds,
        passed ? "PASS" : "FAIL");

    overlappedAuxiliaryTarget.release();
    overlappedSingleTarget.release();
    serialTarget.release();
    overlappedAuxiliaryRenderer.release();
    overlappedSingleRenderer.release();
    serialRenderer.release();
    return passed;
}

} // namespace

bool verifyAsyncComputeOverlapGpu(render::device::GraphicsDevice& graphicsDevice) {
    bool passed = verifyAsyncComputeOverlapCompilerContracts();

    DesktopScene scene;
    const engine::planetRun::Configuration configuration = makeFastSandboxTestConfiguration(2U, 42U, 2048U);
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[async-compute-overlap] Failed initializing Seed 42 planet.\n");
        return false;
    }
    const auto orbital = scene.planet.prepare(false);
    if (!orbital || !(*orbital)->status.snapshot) {
        return false;
    }
    const auto sunDirection = (*orbital)->spaceSky.sunDirectionAndIrradianceScale;
    const core::Vector3Double sunlitOceanLanding = findSunlitDeepLiquidOceanSite(
        *(*orbital)->status.snapshot, glm::dvec3{sunDirection.x, sunDirection.y, sunDirection.z});
    if (!scene.planet.enterLocalSurface(sunlitOceanLanding, true, 120.0, 0.35, -0.22).has_value()) {
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        return false;
    }
    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;

    SpaceSkyTextures skyTextures;
    if (!skyTextures.initialize(graphicsDevice)) {
        return false;
    }

    const PlanetSurfaceDrawOptions baseOptions{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
        .enableScreenSpaceContactShadows = true,
        .enableVisibilityBitmaskOcclusion = true,
        .enableRadianceCascades = true,
        .enableVirtualTerrainTexturing = true,
        .enableEpipolarGodRays = true,
    };

    passed &= verifyResolutionParityAndBenchmark(graphicsDevice, skyTextures, frame.surface.explorer, radiusMeters,
                                                 frame.spaceSky, frame.surface.relief.get(), baseOptions,
                                                 scene.planet.sharedInteractiveWorkQueue(),
                                                 frame.surface.surfaceLandingGeneration, 1280U, 720U, "Seed42-HD");
    passed &= verifyResolutionParityAndBenchmark(graphicsDevice, skyTextures, frame.surface.explorer, radiusMeters,
                                                 frame.spaceSky, frame.surface.relief.get(), baseOptions,
                                                 scene.planet.sharedInteractiveWorkQueue(),
                                                 frame.surface.surfaceLandingGeneration, 2880U, 1800U, "Seed42-Retina");

    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
