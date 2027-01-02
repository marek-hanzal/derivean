// Cohesive GPU contract suite (379 lines) verifying Issue #822 Frostbite FrameGraph transient VRAM aliasing:
// deterministic greedy interval-coloring compiler proofs, zero lifetime overlap validation, 1280x720 + 2880x1800
// Retina DRS 100%/75%/60%/85% zero-per-frame-allocation invariance, >= 40% transient VRAM reduction, zero NaN/Inf,
// and bit-exact 0-delta visual parity comparing aliased mode against forced non-aliased reference mode.
#include "GpuContractTests.hpp"

#include "OffscreenGpuReadbackTarget.hpp"
#include "SunlitDeepLiquidOceanSite.hpp"
#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "render-graph/fn/CompileRenderGraphTransientAliasing.hpp"
#include "render-graph/fn/ValidateRenderGraphCompilation.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <utility>

namespace derivean::application::test {
namespace {

using namespace derivean::render::renderGraph;
using namespace derivean::render::temporalSuperResolution;

struct ExactPixelParitySummary {
    std::uint32_t maximumChannelDelta = 0U;
    std::size_t mismatchedPixelCount = 0U;
    std::size_t totalPixelCount = 0U;
};

[[nodiscard]] ExactPixelParitySummary compareCapturedRgbExact(const CapturedRgbFrame& firstFrame,
                                                              const CapturedRgbFrame& secondFrame) noexcept {
    ExactPixelParitySummary summary{};
    if (firstFrame.widthPixels != secondFrame.widthPixels || firstFrame.heightPixels != secondFrame.heightPixels ||
        firstFrame.rgbPixels.empty() || firstFrame.rgbPixels.size() != secondFrame.rgbPixels.size()) {
        summary.maximumChannelDelta = 255U;
        summary.mismatchedPixelCount = 1U;
        return summary;
    }
    summary.totalPixelCount =
        static_cast<std::size_t>(firstFrame.widthPixels) * static_cast<std::size_t>(firstFrame.heightPixels);
    for (std::size_t pixelIndex = 0U; pixelIndex < summary.totalPixelCount; ++pixelIndex) {
        const std::size_t baseOffset = pixelIndex * 3U;
        std::uint32_t pixelMaximumDelta = 0U;
        for (std::size_t channel = 0U; channel < 3U; ++channel) {
            const std::uint8_t leftValue = firstFrame.rgbPixels[baseOffset + channel];
            const std::uint8_t rightValue = secondFrame.rgbPixels[baseOffset + channel];
            const std::uint32_t channelDelta = leftValue >= rightValue
                                                   ? static_cast<std::uint32_t>(leftValue - rightValue)
                                                   : static_cast<std::uint32_t>(rightValue - leftValue);
            pixelMaximumDelta = std::max(pixelMaximumDelta, channelDelta);
        }
        summary.maximumChannelDelta = std::max(summary.maximumChannelDelta, pixelMaximumDelta);
        if (pixelMaximumDelta > 0U) {
            ++summary.mismatchedPixelCount;
        }
    }
    return summary;
}

[[nodiscard]] double bytesToMegabytes(std::size_t bytes) noexcept {
    return static_cast<double>(bytes) / (1024.0 * 1024.0);
}

[[nodiscard]] bool verifyRenderGraphCompilerContracts() {
    constexpr SDL_GPUTextureUsageFlags sampledComputeUsage =
        SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    constexpr SDL_GPUTextureUsageFlags colorSampledUsage =
        SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER;
    constexpr SDL_GPUBufferUsageFlags computeReadWriteUsage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE;

    // 1. Overlapping vs non-overlapping texture and buffer lifetimes + multi-mip mip-0 subset aliasing.
    RenderGraphDefinition graph{};
    graph.enableAliasing = true;
    graph.textures = {
        {0U, "HalfResMipChain", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, sampledComputeUsage, 640U, 360U, 4U,
         SDL_GPU_SAMPLECOUNT_1, false, false},
        {1U, "HalfResPassA", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, sampledComputeUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
        {2U, "HalfResPassBOverlap", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, colorSampledUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
        {3U, "HalfResPassCLate", SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, colorSampledUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
        {4U, "IncompatibleFormat", SDL_GPU_TEXTUREFORMAT_R32_FLOAT, sampledComputeUsage, 640U, 360U, 1U,
         SDL_GPU_SAMPLECOUNT_1, false, true},
    };
    graph.buffers = {
        {0U, "LargeWorkList", computeReadWriteUsage, 524288U, false},
        {1U, "MidRecordsNonOverlap", computeReadWriteUsage | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, 65536U, false},
        {2U, "SmallOverlapWithLarge", computeReadWriteUsage | SDL_GPU_BUFFERUSAGE_INDIRECT, 4096U, false},
        {3U, "LateWorkList", computeReadWriteUsage, 524288U, false},
    };
    graph.passes = {
        {.passIndex = 0U, .passName = "Pass0", .writeTextureIdentifiers = {1U}, .writeBufferIdentifiers = {0U, 2U}},
        {.passIndex = 1U, .passName = "Pass1", .readTextureIdentifiers = {1U}, .readBufferIdentifiers = {0U, 2U}},
        {.passIndex = 2U, .passName = "Pass2", .writeTextureIdentifiers = {0U, 2U}, .writeBufferIdentifiers = {1U}},
        {.passIndex = 3U, .passName = "Pass3", .readTextureIdentifiers = {0U, 2U}, .readBufferIdentifiers = {1U}},
        {.passIndex = 4U, .passName = "Pass4", .writeTextureIdentifiers = {3U, 4U}, .writeBufferIdentifiers = {3U}},
        {.passIndex = 5U, .passName = "Pass5", .readTextureIdentifiers = {3U, 4U}, .readBufferIdentifiers = {3U}},
    };

    const RenderGraphCompilationResult aliased = compileRenderGraphTransientAliasing(graph);
    // Textures:
    //   Slot 0 (640x360 4-mip RGBA16F): id 0 [2,3] + id 1 [0,1] + id 3 [4,5] -> 3 logical textures in 1 physical slot!
    //   Slot 1 (640x360 1-mip RGBA16F): id 2 [2,3] (overlaps id 0 at [2,3] -> MUST NOT alias with id 0!)
    //   Slot 2 (640x360 1-mip R32F):    id 4 [4,5] (incompatible format -> MUST NOT alias!)
    // Buffers:
    //   Slot 0 (512 KiB): id 0 [0,1] + id 1 [2,3] + id 3 [4,5] -> 3 buffers in 1 slot!
    //   Slot 1 (4 KiB):   id 2 [0,1] (overlaps id 0 at [0,1] -> MUST NOT alias with id 0!)
    const bool aliasedSlotsCorrect =
        aliased.valid && aliased.overlapViolationCount == 0U && aliased.physicalTextureSlots.size() == 3U &&
        aliased.physicalBufferSlots.size() == 2U &&
        aliased.textureBindings[0U].physicalSlotIndex == aliased.textureBindings[1U].physicalSlotIndex &&
        aliased.textureBindings[0U].physicalSlotIndex == aliased.textureBindings[3U].physicalSlotIndex &&
        aliased.textureBindings[0U].physicalSlotIndex != aliased.textureBindings[2U].physicalSlotIndex &&
        aliased.textureBindings[4U].physicalSlotIndex != aliased.textureBindings[0U].physicalSlotIndex &&
        aliased.bufferBindings[0U].physicalSlotIndex == aliased.bufferBindings[1U].physicalSlotIndex &&
        aliased.bufferBindings[0U].physicalSlotIndex == aliased.bufferBindings[3U].physicalSlotIndex &&
        aliased.bufferBindings[0U].physicalSlotIndex != aliased.bufferBindings[2U].physicalSlotIndex &&
        !aliased.textureBindings[1U].requiresOverwriteDiscardBarrier &&
        aliased.textureBindings[0U].requiresOverwriteDiscardBarrier &&
        aliased.textureBindings[3U].requiresOverwriteDiscardBarrier && aliased.transientReductionPercent > 40.0;

    // 2. Forced non-aliased mode must allocate 1:1 slots with strictly zero savings.
    RenderGraphDefinition nonAliasedGraph = graph;
    nonAliasedGraph.enableAliasing = false;
    const RenderGraphCompilationResult nonAliased = compileRenderGraphTransientAliasing(nonAliasedGraph);
    const bool nonAliasedCorrect =
        nonAliased.valid && nonAliased.overlapViolationCount == 0U && nonAliased.physicalTextureSlots.size() == 5U &&
        nonAliased.physicalBufferSlots.size() == 4U && nonAliased.savedTransientBytes == 0U &&
        nonAliased.aliasedPhysicalBytes == nonAliased.logicalTransientBytes;

    // 3. Validator must detect an injected lifetime overlap violation deterministically.
    RenderGraphCompilationResult corrupted = aliased;
    corrupted.physicalTextureSlots[0U].occupiedLifetimes.push_back(TransientResourceLifetime{2U, 3U});
    const bool overlapDetected =
        !validateRenderGraphCompilation(graph, corrupted) && corrupted.overlapViolationCount >= 1U && !corrupted.valid;

    const bool passed = aliasedSlotsCorrect && nonAliasedCorrect && overlapDetected;
    std::printf("[render-graph-aliasing] compiler: aliasedTexSlots=%zu/5 aliasedBufSlots=%zu/4 reduction=%.1f%% "
                "nonAliasedSaved=%zu overlapGuard=%d -> %s\n",
                aliased.physicalTextureSlots.size(), aliased.physicalBufferSlots.size(),
                aliased.transientReductionPercent, nonAliased.savedTransientBytes, overlapDetected ? 1 : 0,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyResolutionAliasingAndParity(
    render::device::GraphicsDevice& graphicsDevice, const render::world::SpaceSkyTextures& skyTextures,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    const render::world::SpaceSkyLayout& skyLayout, const engine::surfaceExplorer::SurfaceRelief* relief,
    const render::world::PlanetSurfaceDrawOptions& baseOptions, const std::shared_ptr<core::WorkQueue>& sharedWorkQueue,
    std::uint64_t landingGeneration, std::uint32_t widthPixels, std::uint32_t heightPixels,
    const char* resolutionLabel) {
    render::world::PlanetSurfaceRenderer aliasedRenderer;
    render::world::PlanetSurfaceRenderer referenceRenderer;
    OffscreenGpuReadbackTarget aliasedTarget;
    OffscreenGpuReadbackTarget referenceTarget;
    if (!aliasedRenderer.initialize(graphicsDevice) || !referenceRenderer.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[render-graph-aliasing] Failed initializing surface renderers for %s.\n",
                     resolutionLabel);
        return false;
    }
    aliasedRenderer.setSharedWorkQueue(sharedWorkQueue);
    referenceRenderer.setSharedWorkQueue(sharedWorkQueue);
    aliasedRenderer.setSurfaceLandingGeneration(landingGeneration);
    referenceRenderer.setSurfaceLandingGeneration(landingGeneration);

    auto makeOptions = [&](TemporalResolutionMode mode, float renderScale, bool enableAliasing) {
        render::world::PlanetSurfaceDrawOptions options = baseOptions;
        options.enableRenderGraphTransientAliasing = enableAliasing;
        options.temporalSuperResolution = {
            .mode = mode,
            .fixedRenderScale = renderScale,
            .sharpeningStrength = defaultTemporalSharpeningStrength,
        };
        return options;
    };

    // 1. Warm up TSR 100% on both aliased and non-aliased renderers and verify >= 40% transient savings + exact parity.
    bool passed = true;
    const auto aliasedTsr100Options = makeOptions(TemporalResolutionMode::FixedScale, 1.00f, true);
    const auto referenceTsr100Options = makeOptions(TemporalResolutionMode::FixedScale, 1.00f, false);
    TemporalRenderMeasurement aliasedFrame100{};
    TemporalRenderMeasurement referenceFrame100{};
    for (int frameIndex = 0; frameIndex < 2; ++frameIndex) {
        const bool downloadPixels = (frameIndex == 1);
        aliasedFrame100 = renderTimedTemporalSurfaceFrame(
            graphicsDevice, aliasedRenderer, skyTextures, aliasedTarget, explorer, radiusMeters, skyLayout, relief,
            aliasedTsr100Options, widthPixels, heightPixels, downloadPixels);
        referenceFrame100 = renderTimedTemporalSurfaceFrame(
            graphicsDevice, referenceRenderer, skyTextures, referenceTarget, explorer, radiusMeters, skyLayout, relief,
            referenceTsr100Options, widthPixels, heightPixels, downloadPixels);
        passed &= aliasedFrame100.succeeded && referenceFrame100.succeeded;
    }

    const TransientPoolTelemetry tsrAliasedTelemetry = aliasedRenderer.transientPoolTelemetry();
    const TransientPoolTelemetry tsrReferenceTelemetry = referenceRenderer.transientPoolTelemetry();
    const std::size_t aliasedTotalVramBytes = aliasedRenderer.allocatedGpuBytes();
    const std::size_t referenceTotalVramBytes = referenceRenderer.allocatedGpuBytes();
    const ExactPixelParitySummary parity100 =
        compareCapturedRgbExact(aliasedFrame100.rgbFrame, referenceFrame100.rgbFrame);
    const auto hdrAudit100 = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), aliasedRenderer.filmicPostProcess().hdrSceneTexture(),
        aliasedRenderer.filmicPostProcess().hdrSceneFormat(), aliasedRenderer.filmicPostProcess().hdrSceneWidthPixels(),
        aliasedRenderer.filmicPostProcess().hdrSceneHeightPixels(), "AliasedTsr100Hdr");

    const std::uint32_t baselinePoolRecompilations = tsrAliasedTelemetry.poolRecompilationCount;
    const std::uint32_t baselinePoolAllocationEvents = tsrAliasedTelemetry.totalGpuAllocationEvents;
    const std::uint32_t baselineTsrAllocations = aliasedRenderer.temporalSuperResolutionPass().textureAllocationCount();

    // 2. Sweep DRS 100% -> 75% -> 60% -> 85% and verify strictly zero reallocations and bit-exact parity at 75% & 60%.
    bool drsZeroAllocations = true;
    ExactPixelParitySummary worstDrsParity{};
    for (const float scaleValue : {0.75f, 0.60f, 0.85f}) {
        const auto aliasedDrsOptions = makeOptions(TemporalResolutionMode::FixedScale, scaleValue, true);
        const auto referenceDrsOptions = makeOptions(TemporalResolutionMode::FixedScale, scaleValue, false);
        const bool checkParity = (scaleValue <= 0.76f);
        const auto aliasedDrsFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, aliasedRenderer, skyTextures, aliasedTarget, explorer, radiusMeters, skyLayout, relief,
            aliasedDrsOptions, widthPixels, heightPixels, checkParity);
        const auto referenceDrsFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, referenceRenderer, skyTextures, referenceTarget, explorer, radiusMeters, skyLayout, relief,
            referenceDrsOptions, widthPixels, heightPixels, checkParity);
        passed &= aliasedDrsFrame.succeeded && referenceDrsFrame.succeeded;

        const TransientPoolTelemetry drsTelemetry = aliasedRenderer.transientPoolTelemetry();
        drsZeroAllocations &=
            drsTelemetry.steadyStatePerFrameAllocations == 0U &&
            drsTelemetry.poolRecompilationCount == baselinePoolRecompilations &&
            drsTelemetry.totalGpuAllocationEvents == baselinePoolAllocationEvents &&
            drsTelemetry.overlapViolationCount == 0U &&
            aliasedRenderer.temporalSuperResolutionPass().textureAllocationCount() == baselineTsrAllocations &&
            aliasedRenderer.allocatedGpuBytes() == aliasedTotalVramBytes;
        if (checkParity) {
            const ExactPixelParitySummary drsParity =
                compareCapturedRgbExact(aliasedDrsFrame.rgbFrame, referenceDrsFrame.rgbFrame);
            worstDrsParity.maximumChannelDelta =
                std::max(worstDrsParity.maximumChannelDelta, drsParity.maximumChannelDelta);
            worstDrsParity.mismatchedPixelCount += drsParity.mismatchedPixelCount;
            worstDrsParity.totalPixelCount += drsParity.totalPixelCount;
        }
    }

    const auto hdrAuditDrs = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), aliasedRenderer.filmicPostProcess().hdrSceneTexture(),
        aliasedRenderer.filmicPostProcess().hdrSceneFormat(), aliasedRenderer.filmicPostProcess().hdrSceneWidthPixels(),
        aliasedRenderer.filmicPostProcess().hdrSceneHeightPixels(), "AliasedDrsHdr");

    // 3. Also verify Native mode (non-TSR) parity at HD resolution where filmicHdrScene remains persistent across
    // frames.
    ExactPixelParitySummary nativeParity{};
    if (widthPixels == 1280U && heightPixels == 720U) {
        const auto aliasedNativeOptions = makeOptions(TemporalResolutionMode::Native, 1.00f, true);
        const auto referenceNativeOptions = makeOptions(TemporalResolutionMode::Native, 1.00f, false);
        const auto aliasedNativeFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, aliasedRenderer, skyTextures, aliasedTarget, explorer, radiusMeters, skyLayout, relief,
            aliasedNativeOptions, widthPixels, heightPixels, true);
        const auto referenceNativeFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, referenceRenderer, skyTextures, referenceTarget, explorer, radiusMeters, skyLayout, relief,
            referenceNativeOptions, widthPixels, heightPixels, true);
        passed &= aliasedNativeFrame.succeeded && referenceNativeFrame.succeeded;
        nativeParity = compareCapturedRgbExact(aliasedNativeFrame.rgbFrame, referenceNativeFrame.rgbFrame);
        passed &= nativeParity.maximumChannelDelta == 0U && nativeParity.mismatchedPixelCount == 0U &&
                  aliasedRenderer.transientPoolTelemetry().transientReductionPercent >= 40.0;
    }

    const bool savingsMet =
        tsrAliasedTelemetry.aliasingEnabled && tsrAliasedTelemetry.overlapViolationCount == 0U &&
        tsrAliasedTelemetry.transientReductionPercent >= 40.0 && tsrAliasedTelemetry.savedTransientBytes > 0U &&
        tsrReferenceTelemetry.savedTransientBytes == 0U && aliasedTotalVramBytes < referenceTotalVramBytes;
    const bool zeroSteadyAllocs = tsrAliasedTelemetry.steadyStatePerFrameAllocations == 0U &&
                                  baselinePoolAllocationEvents == 1U && drsZeroAllocations;
    const bool exactParityMet = parity100.maximumChannelDelta == 0U && parity100.mismatchedPixelCount == 0U &&
                                worstDrsParity.maximumChannelDelta == 0U && worstDrsParity.mismatchedPixelCount == 0U &&
                                aliasedRenderer.gpuFluidRenderer().hasDrawableTranslucentFluid() &&
                                hdrAudit100.present && hdrAudit100.isZeroNotANumberAndInfinity() &&
                                hdrAuditDrs.present && hdrAuditDrs.isZeroNotANumberAndInfinity();
    passed &= savingsMet && zeroSteadyAllocs && exactParityMet;

    std::printf(
        "[render-graph-aliasing] %s (%ux%u): logical=%.2fMiB aliased=%.2fMiB saved=%.2fMiB (%.1f%%) "
        "slots(tex=%u/%u buf=%u/%u) totalVram(ref=%.2fMiB -> aliased=%.2fMiB, delta=-%.2fMiB) "
        "drsAllocs=%u steadyFrameAllocs=%u parity100(maxDelta=%u mismatch=%zu) "
        "parityDrs(maxDelta=%u mismatch=%zu) hdr(NaN=%zu Inf=%zu) -> %s\n",
        resolutionLabel, widthPixels, heightPixels, bytesToMegabytes(tsrAliasedTelemetry.logicalTransientBytes),
        bytesToMegabytes(tsrAliasedTelemetry.aliasedPhysicalBytes),
        bytesToMegabytes(tsrAliasedTelemetry.savedTransientBytes), tsrAliasedTelemetry.transientReductionPercent,
        tsrAliasedTelemetry.aliasedTextureSlotCount, tsrAliasedTelemetry.logicalTextureCount,
        tsrAliasedTelemetry.aliasedBufferSlotCount, tsrAliasedTelemetry.logicalBufferCount,
        bytesToMegabytes(referenceTotalVramBytes), bytesToMegabytes(aliasedTotalVramBytes),
        bytesToMegabytes(
            referenceTotalVramBytes > aliasedTotalVramBytes ? (referenceTotalVramBytes - aliasedTotalVramBytes) : 0U),
        baselinePoolAllocationEvents, tsrAliasedTelemetry.steadyStatePerFrameAllocations, parity100.maximumChannelDelta,
        parity100.mismatchedPixelCount, worstDrsParity.maximumChannelDelta, worstDrsParity.mismatchedPixelCount,
        hdrAudit100.notANumberPixelCount + hdrAuditDrs.notANumberPixelCount,
        hdrAudit100.infinityPixelCount + hdrAuditDrs.infinityPixelCount, passed ? "PASS" : "FAIL");

    aliasedTarget.release();
    referenceTarget.release();
    aliasedRenderer.release();
    referenceRenderer.release();
    return passed;
}

} // namespace

bool verifyRenderGraphTransientAliasingGpu(render::device::GraphicsDevice& graphicsDevice) {
    bool passed = verifyRenderGraphCompilerContracts();

    DesktopScene scene;
    const engine::planetRun::Configuration configuration = makeFastSandboxTestConfiguration(2U, 42U, 2048U);
    if (!scene.planet.start(configuration) || !waitPlanetReady(scene.planet)) {
        std::fprintf(stderr, "[render-graph-aliasing] Failed initializing Seed 42 planet.\n");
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
        .enableScreenSpaceContactShadows = true,
        .enableVisibilityBitmaskOcclusion = true,
        .enableRadianceCascades = true,
        .enableVirtualTerrainTexturing = true,
        .enableEpipolarGodRays = true,
    };

    passed &= verifyResolutionAliasingAndParity(graphicsDevice, skyTextures, frame.surface.explorer, radiusMeters,
                                                frame.spaceSky, frame.surface.relief.get(), baseOptions,
                                                scene.planet.sharedInteractiveWorkQueue(),
                                                frame.surface.surfaceLandingGeneration, 1280U, 720U, "Seed42-HD");

    passed &= verifyResolutionAliasingAndParity(graphicsDevice, skyTextures, frame.surface.explorer, radiusMeters,
                                                frame.spaceSky, frame.surface.relief.get(), baseOptions,
                                                scene.planet.sharedInteractiveWorkQueue(),
                                                frame.surface.surfaceLandingGeneration, 2880U, 1800U, "Seed42-Retina");

    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
