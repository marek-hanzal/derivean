// Cohesive GPU contract suite (270 lines) for Issue #709 (Temporal Super-Resolution, 60-100% Dynamic Resolution
// Scaling, zero-reallocation backing targets, HDR-safe RCAS sharpening, and 10-frame 60/120 FPS frame-time governor).
#include "GpuContractTests.hpp"

#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <vector>

namespace derivean::application::test {
namespace {

[[nodiscard]] double computeMedianMilliseconds(std::vector<double> samplesMilliseconds) noexcept {
    if (samplesMilliseconds.empty()) {
        return 0.0;
    }
    std::sort(samplesMilliseconds.begin(), samplesMilliseconds.end());
    const std::size_t middleIndex = samplesMilliseconds.size() / 2U;
    return (samplesMilliseconds.size() % 2U == 1U)
               ? samplesMilliseconds[middleIndex]
               : 0.5 * (samplesMilliseconds[middleIndex - 1U] + samplesMilliseconds[middleIndex]);
}

[[nodiscard]] bool auditTemporalHdrOutputsForZeroNotANumberOrInfinity(
    render::device::GraphicsDevice& graphicsDevice, const render::world::PlanetSurfaceRenderer& renderer,
    std::uint32_t widthPixels, std::uint32_t heightPixels, const char* scaleLabel) {
    const auto& temporalPass = renderer.temporalSuperResolutionPass();
    const auto& filmicPostProcess = renderer.filmicPostProcess();
    const auto historyAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), temporalPass.activeNativeHistoryTexture(),
        render::temporalSuperResolution::temporalHistoryTextureFormat, widthPixels, heightPixels, "TsrNativeHistory");
    const auto sceneHdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), filmicPostProcess.hdrSceneTexture(), filmicPostProcess.hdrSceneFormat(),
        filmicPostProcess.hdrSceneWidthPixels(), filmicPostProcess.hdrSceneHeightPixels(), "TsrRcasSceneHdr");
    const bool valid = historyAudit.present && historyAudit.isZeroNotANumberAndInfinity() && sceneHdrAudit.present &&
                       sceneHdrAudit.isZeroNotANumberAndInfinity();
    std::printf("[tsr-test] hdr-audit(%s) history(NaN=%llu Inf=%llu max=%.2f) sceneHdr(NaN=%llu Inf=%llu max=%.2f)\n",
                scaleLabel, static_cast<unsigned long long>(historyAudit.notANumberPixelCount),
                static_cast<unsigned long long>(historyAudit.infinityPixelCount), historyAudit.maximumFiniteRadiance,
                static_cast<unsigned long long>(sceneHdrAudit.notANumberPixelCount),
                static_cast<unsigned long long>(sceneHdrAudit.infinityPixelCount), sceneHdrAudit.maximumFiniteRadiance);
    return valid;
}

} // namespace

bool verifyTemporalSuperResolutionGpu(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::temporalSuperResolution;
    bool passed = verifyTemporalGovernorUnitContracts();

    // 1. Prepare deterministic Seed 42 planetary surface with sunlit horizon topography.
    DesktopScene scene;
    engine::planetRun::Configuration seed42Configuration = makeFastSandboxTestConfiguration(2U, 42U, 10U);
    if (!scene.planet.start(seed42Configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[tsr-test] Failed initializing Seed 42 planet.\n");
        return false;
    }
    const auto orbitalPrepared = scene.planet.prepare(false);
    if (!orbitalPrepared || !(*orbitalPrepared)->status.snapshot) {
        std::fprintf(stderr, "[tsr-test] Missing Seed 42 orbital snapshot.\n");
        return false;
    }
    const auto sunDirection = (*orbitalPrepared)->spaceSky.sunDirectionAndIrradianceScale;
    const core::Vector3Double sunlitLanding{sunDirection.x, sunDirection.y, sunDirection.z};
    if (!scene.planet.enterLocalSurface(sunlitLanding, true, 160.0, 0.35, -0.18).has_value()) {
        std::fprintf(stderr, "[tsr-test] Failed entering Seed 42 3D surface.\n");
        return false;
    }
    const auto surfacePrepared = scene.planet.prepare(false);
    if (!surfacePrepared || !(*surfacePrepared)->status.snapshot) {
        std::fprintf(stderr, "[tsr-test] Missing Seed 42 surface prepared frame.\n");
        return false;
    }

    const auto& frame = **surfacePrepared;
    const double radiusMeters = frame.status.snapshot->reference.meanSurfaceRadiusMeters;
    render::world::SpaceSkyTextures skyTextures;
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[tsr-test] Failed initializing TSR surface renderer.\n");
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);

    render::world::PlanetSurfaceDrawOptions baseOptions{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
    };

    // 2. Zero NaN/Inf audit across 60%, 75%, 100% scales + zero texture reallocations across 1.00->0.75->0.60->0.85.
    constexpr std::uint32_t contractWidthPixels = 1280U;
    constexpr std::uint32_t contractHeightPixels = 720U;
    auto baselineOptions = baseOptions;
    baselineOptions.temporalSuperResolution = {
        .mode = TemporalResolutionMode::FixedScale,
        .fixedRenderScale = 1.00f,
        .sharpeningStrength = defaultTemporalSharpeningStrength,
    };
    const auto warmupNative = renderTimedTemporalSurfaceFrame(
        graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters, frame.spaceSky,
        frame.surface.relief.get(), baselineOptions, contractWidthPixels, contractHeightPixels, false);
    passed &= warmupNative.succeeded;

    const std::uint32_t baselineAllocationCount = renderer.temporalSuperResolutionPass().textureAllocationCount();
    const std::size_t baselineTotalGpuBytes = renderer.allocatedGpuBytes();
    const std::size_t baselineVisibilityBytes = renderer.visibilityBufferAllocatedGpuBytes();
    const std::size_t baselineTemporalBytes = renderer.temporalSuperResolutionPass().allocatedGpuBytes();
    passed &= (baselineAllocationCount == 1U && baselineTemporalBytes > 0U);

    constexpr std::array<std::pair<float, const char*>, 4U> sweepScales{{
        {1.00f, "100%"},
        {0.75f, "75%"},
        {0.60f, "60%"},
        {0.85f, "85%"},
    }};
    for (const auto& [scaleValue, scaleLabel] : sweepScales) {
        auto sweepOptions = baseOptions;
        sweepOptions.temporalSuperResolution = {
            .mode = TemporalResolutionMode::FixedScale,
            .fixedRenderScale = scaleValue,
            .sharpeningStrength = defaultTemporalSharpeningStrength,
        };
        for (int frameStep = 0; frameStep < 3; ++frameStep) {
            const auto rendered = renderTimedTemporalSurfaceFrame(
                graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
                frame.spaceSky, frame.surface.relief.get(), sweepOptions, contractWidthPixels, contractHeightPixels,
                false);
            passed &= rendered.succeeded;
        }
        const auto telemetry = renderer.temporalSuperResolutionTelemetry();
        const bool dimensionsMatch = telemetry.displayWidthPixels == contractWidthPixels &&
                                     telemetry.displayHeightPixels == contractHeightPixels &&
                                     telemetry.internalWidthPixels <= contractWidthPixels &&
                                     telemetry.internalHeightPixels <= contractHeightPixels &&
                                     (scaleValue >= 0.999f ? telemetry.internalWidthPixels == contractWidthPixels
                                                           : telemetry.internalWidthPixels < contractWidthPixels);
        const bool zeroReallocations =
            renderer.temporalSuperResolutionPass().textureAllocationCount() == baselineAllocationCount &&
            renderer.allocatedGpuBytes() == baselineTotalGpuBytes &&
            renderer.visibilityBufferAllocatedGpuBytes() == baselineVisibilityBytes &&
            renderer.temporalSuperResolutionPass().allocatedGpuBytes() == baselineTemporalBytes;
        passed &= dimensionsMatch && zeroReallocations;
        if (scaleValue <= 0.61f || (scaleValue >= 0.74f && scaleValue <= 0.76f) || scaleValue >= 0.99f) {
            passed &= auditTemporalHdrOutputsForZeroNotANumberOrInfinity(graphicsDevice, renderer, contractWidthPixels,
                                                                         contractHeightPixels, scaleLabel);
        }
        std::printf("[tsr-test] sweep(%s) internal=%ux%u display=%ux%u allocs=%u gpuBytes=%zu\n", scaleLabel,
                    telemetry.internalWidthPixels, telemetry.internalHeightPixels, telemetry.displayWidthPixels,
                    telemetry.displayHeightPixels, telemetry.textureAllocationCount, renderer.allocatedGpuBytes());
    }

    // 3. Sub-pixel edge stability & RCAS sharpness convergence over 8 jittered frames vs 1 frame at 75% scale.
    renderer.resetTemporalSuperResolutionHistory();
    auto convergenceOptions = baseOptions;
    convergenceOptions.temporalSuperResolution = {
        .mode = TemporalResolutionMode::FixedScale,
        .fixedRenderScale = 0.75f,
        .sharpeningStrength = defaultTemporalSharpeningStrength,
    };
    const auto frameOne = renderTimedTemporalSurfaceFrame(
        graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters, frame.spaceSky,
        frame.surface.relief.get(), convergenceOptions, contractWidthPixels, contractHeightPixels, true);
    passed &= frameOne.succeeded && !frameOne.rgbFrame.rgbPixels.empty();
    CapturedRgbFrame frameSeven{};
    CapturedRgbFrame frameEight{};
    for (int frameIndex = 2; frameIndex <= 8; ++frameIndex) {
        const bool capture = (frameIndex == 7 || frameIndex == 8);
        auto rendered = renderTimedTemporalSurfaceFrame(graphicsDevice, renderer, skyTextures, offscreenTarget,
                                                        frame.surface.explorer, radiusMeters, frame.spaceSky,
                                                        frame.surface.relief.get(), convergenceOptions,
                                                        contractWidthPixels, contractHeightPixels, capture);
        passed &= rendered.succeeded;
        if (frameIndex == 7) {
            frameSeven = std::move(rendered.rgbFrame);
        } else if (frameIndex == 8) {
            frameEight = std::move(rendered.rgbFrame);
        }
    }
    const auto convergedTelemetry = renderer.temporalSuperResolutionTelemetry();
    const double frameSevenToEightDifference = computeMeanAbsoluteRgbDifference(frameSeven, frameEight);
    const double frameOneSharpness = computeMeanGradientSharpness(frameOne.rgbFrame);
    const double frameEightSharpness = computeMeanGradientSharpness(frameEight);

    // Compare RCAS ON vs RCAS OFF sharpness on converged 75% output.
    auto unsharpenedOptions = convergenceOptions;
    unsharpenedOptions.temporalSuperResolution.sharpeningStrength = 0.0f;
    const auto unsharpenedFrame = renderTimedTemporalSurfaceFrame(
        graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters, frame.spaceSky,
        frame.surface.relief.get(), unsharpenedOptions, contractWidthPixels, contractHeightPixels, true);
    const double unsharpenedSharpness = computeMeanGradientSharpness(unsharpenedFrame.rgbFrame);
    const bool convergenceValid = convergedTelemetry.historyValid && convergedTelemetry.accumulatedFrameCount >= 8U &&
                                  frameSevenToEightDifference < 1.5 && frameEightSharpness > 0.5 &&
                                  frameEightSharpness >= unsharpenedSharpness * 1.02;
    passed &= convergenceValid;
    std::printf("[tsr-test] convergence(75%%) frames=%u diff78=%.4f sharp1=%.3f sharp8=%.3f sharpNoRcas=%.3f -> %s\n",
                convergedTelemetry.accumulatedFrameCount, frameSevenToEightDifference, frameOneSharpness,
                frameEightSharpness, unsharpenedSharpness, convergenceValid ? "PASS" : "FAIL");

    // 4. Measured Retina 2880x1800 GPU frame-time reduction at 75% and 60% internal scale vs 100% native.
    constexpr std::uint32_t retinaWidthPixels = 2880U;
    constexpr std::uint32_t retinaHeightPixels = 1800U;
    const auto measureScaleMedianMilliseconds = [&](TemporalResolutionMode mode, float scaleValue) -> double {
        auto timedOptions = baseOptions;
        timedOptions.temporalSuperResolution = {
            .mode = mode,
            .fixedRenderScale = scaleValue,
            .sharpeningStrength = defaultTemporalSharpeningStrength,
        };
        for (int warmup = 0; warmup < 4; ++warmup) {
            const auto warmed = renderTimedTemporalSurfaceFrame(
                graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
                frame.spaceSky, frame.surface.relief.get(), timedOptions, retinaWidthPixels, retinaHeightPixels, false);
            passed &= warmed.succeeded;
        }
        std::vector<double> frameSamples;
        frameSamples.reserve(10U);
        for (int sampleIndex = 0; sampleIndex < 10; ++sampleIndex) {
            const auto measured = renderTimedTemporalSurfaceFrame(
                graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
                frame.spaceSky, frame.surface.relief.get(), timedOptions, retinaWidthPixels, retinaHeightPixels, false);
            passed &= measured.succeeded;
            frameSamples.push_back(measured.gpuFrameMilliseconds);
        }
        return computeMedianMilliseconds(std::move(frameSamples));
    };

    const double nativeMedianMilliseconds = measureScaleMedianMilliseconds(TemporalResolutionMode::Native, 1.00f);
    const double temporalHundredPercentMedianMilliseconds =
        measureScaleMedianMilliseconds(TemporalResolutionMode::FixedScale, 1.00f);
    const std::uint32_t retinaAllocationCountAfterTemporalHundredPercent =
        renderer.temporalSuperResolutionPass().textureAllocationCount();
    const double scale75MedianMilliseconds = measureScaleMedianMilliseconds(TemporalResolutionMode::FixedScale, 0.75f);
    const double scale60MedianMilliseconds = measureScaleMedianMilliseconds(TemporalResolutionMode::FixedScale, 0.60f);
    const bool zeroRetinaScaleReallocations = renderer.temporalSuperResolutionPass().textureAllocationCount() ==
                                              retinaAllocationCountAfterTemporalHundredPercent;
    const bool performanceImproved = scale75MedianMilliseconds < nativeMedianMilliseconds &&
                                     scale60MedianMilliseconds < nativeMedianMilliseconds &&
                                     scale75MedianMilliseconds < temporalHundredPercentMedianMilliseconds;
    passed &= zeroRetinaScaleReallocations && performanceImproved;
    std::printf("[tsr-test] retina-gpu-timing(2880x1800) native100=%.2fms tsr100=%.2fms fixed75=%.2fms (-%.1f%%) "
                "fixed60=%.2fms (-%.1f%%) retinaAllocs=%u -> %s\n",
                nativeMedianMilliseconds, temporalHundredPercentMedianMilliseconds, scale75MedianMilliseconds,
                100.0 * (1.0 - scale75MedianMilliseconds / std::max(nativeMedianMilliseconds, 1.0e-3)),
                scale60MedianMilliseconds,
                100.0 * (1.0 - scale60MedianMilliseconds / std::max(nativeMedianMilliseconds, 1.0e-3)),
                renderer.temporalSuperResolutionPass().textureAllocationCount(),
                (zeroRetinaScaleReallocations && performanceImproved) ? "PASS" : "FAIL");

    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
