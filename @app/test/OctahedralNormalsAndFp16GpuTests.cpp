// Cohesive GPU contract suite (370 lines) for Issue #820: Cigolle et al. (JCGT 2014) octahedral snorm16x2 normal
// round-trip precision across 10,000+ sphere directions, compact packed schemas, extreme 100,000.0 linear HDR fp16
// Inf/NaN safety across TSR + Filmic + live 3D surface shading, and VRAM/Retina timing verification.
#include "GpuContractTests.hpp"

#include "TemporalSuperResolutionTestHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "gpu-fluid/schema/GpuFluidMeshletVertex.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletDescriptor.hpp"
#include "gpu-meshlets/schema/GpuTerrainMeshletVertex.hpp"
#include "planet-surface/fn/BuildDynamicBoulderAtlas.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "temporal-super-resolution/constant/TemporalSuperResolutionConstants.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "visibility-buffer/constant/VisibilityBufferConstants.hpp"
#include "world/fn/OctahedralNormalEncoding.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

static_assert(sizeof(render::gpuMeshlets::GpuTerrainMeshletVertex) == 32U);
static_assert(sizeof(render::gpuMeshlets::GpuTerrainMeshletDescriptor) == 48U);
static_assert(sizeof(render::gpuFluid::GpuFluidMeshletVertex) == 48U);
static_assert(sizeof(decltype(render::world::DynamicBoulderAtlasData::packedVertexWords)::value_type) == 16U);
static_assert(render::visibilityBuffer::resolvedSurfaceSampleByteSize == 32U);

[[nodiscard]] bool verifyOctahedralSnorm16x2PrecisionContract() {
    using namespace render::world;
    constexpr std::uint32_t fibonacciDirectionCount = 10000U;
    std::vector<glm::vec3> testDirections;
    testDirections.reserve(fibonacciDirectionCount + 20U);
    const std::array<glm::vec3, 18U> criticalDirections{{
        {0.0f, 1.0f, 0.0f},
        {0.0f, -1.0f, 0.0f},
        {0.0f, 0.0f, -1.0f},
        {0.0f, 0.0f, 1.0f},
        {1.0f, 0.0f, 0.0f},
        {-1.0f, 0.0f, 0.0f},
        {1.0f, 1.0f, 1.0f},
        {-1.0f, 1.0f, 1.0f},
        {1.0f, -1.0f, 1.0f},
        {-1.0f, -1.0f, 1.0f},
        {1.0f, 1.0f, -1.0f},
        {-1.0f, 1.0f, -1.0f},
        {1.0f, -1.0f, -1.0f},
        {-1.0f, -1.0f, -1.0f},
        {1.0f, 0.0f, -1.0f},
        {-1.0f, 0.0f, -1.0f},
        {1.0e-4f, -1.0f, 1.0e-4f},
        {-1.0e-4f, -1.0f, -1.0e-4f},
    }};
    for (const glm::vec3& direction : criticalDirections) {
        testDirections.push_back(glm::normalize(direction));
    }
    const double goldenAngleRadians = std::numbers::pi * (3.0 - std::sqrt(5.0));
    for (std::uint32_t sampleIndex = 0U; sampleIndex < fibonacciDirectionCount; ++sampleIndex) {
        const double heightY =
            1.0 - (2.0 * (static_cast<double>(sampleIndex) + 0.5)) / static_cast<double>(fibonacciDirectionCount);
        const double radialRing = std::sqrt(std::max(0.0, 1.0 - heightY * heightY));
        const double azimuthRadians = goldenAngleRadians * static_cast<double>(sampleIndex);
        testDirections.push_back(glm::normalize(glm::vec3{
            static_cast<float>(std::cos(azimuthRadians) * radialRing),
            static_cast<float>(heightY),
            static_cast<float>(std::sin(azimuthRadians) * radialRing),
        }));
    }

    double maximumAngularErrorDegrees = 0.0;
    double maximumVectorError = 0.0;
    std::uint32_t invalidNormalCount = 0U;
    for (const glm::vec3& referenceNormal : testDirections) {
        const glm::vec3 decodedNormal = unpackOctahedralNormalSnorm16x2(packOctahedralNormalSnorm16x2(referenceNormal));
        if (!std::isfinite(decodedNormal.x) || !std::isfinite(decodedNormal.y) || !std::isfinite(decodedNormal.z)) {
            ++invalidNormalCount;
            continue;
        }
        const double deltaX = static_cast<double>(referenceNormal.x) - static_cast<double>(decodedNormal.x);
        const double deltaY = static_cast<double>(referenceNormal.y) - static_cast<double>(decodedNormal.y);
        const double deltaZ = static_cast<double>(referenceNormal.z) - static_cast<double>(decodedNormal.z);
        const double vectorError = std::sqrt(deltaX * deltaX + deltaY * deltaY + deltaZ * deltaZ);
        // Double-precision chord angle avoids float32 acos(1 - eps) cancellation near 0 degrees.
        const double angularErrorDegrees =
            2.0 * std::asin(std::clamp(0.5 * vectorError, 0.0, 1.0)) * (180.0 / std::numbers::pi);
        maximumAngularErrorDegrees = std::max(maximumAngularErrorDegrees, angularErrorDegrees);
        maximumVectorError = std::max(maximumVectorError, vectorError);
        if (std::abs(static_cast<double>(glm::length(decodedNormal)) - 1.0) > 1.0e-5) {
            ++invalidNormalCount;
        }
    }

    const float quietNotANumber = std::numeric_limits<float>::quiet_NaN();
    const float positiveInfinity = std::numeric_limits<float>::infinity();
    for (const glm::vec3& brokenInput : std::array<glm::vec3, 3U>{
             {{0.0f, 0.0f, 0.0f}, {quietNotANumber, 0.0f, 0.0f}, {positiveInfinity, -positiveInfinity, 0.0f}}}) {
        const glm::vec3 fallbackNormal = unpackOctahedralNormalSnorm16x2(packOctahedralNormalSnorm16x2(brokenInput));
        if (!std::isfinite(fallbackNormal.x) || !std::isfinite(fallbackNormal.y) || !std::isfinite(fallbackNormal.z) ||
            std::abs(glm::length(fallbackNormal) - 1.0f) > 1.0e-5f) {
            ++invalidNormalCount;
        }
    }

    const DynamicBoulderAtlasData boulderAtlas = buildDynamicBoulderAtlasData();
    bool boulderNormalsValid =
        boulderAtlas.totalVertexCount > 0U && boulderAtlas.packedVertexWords.size() == boulderAtlas.totalVertexCount;
    for (const glm::vec4& packedVertex : boulderAtlas.packedVertexWords) {
        const glm::vec3 decodedNormal = unpackOctahedralNormalSnorm16x2(std::bit_cast<std::uint32_t>(packedVertex.w));
        if (!std::isfinite(decodedNormal.x) || std::abs(glm::length(decodedNormal) - 1.0f) > 1.0e-4f) {
            boulderNormalsValid = false;
            break;
        }
    }
    // Theoretical Cigolle et al. (JCGT 2014) snorm16x2 worst-case bound is 3*sqrt(2)/(2*32767) = 6.47e-5 (0.00371 deg).
    const bool precisionPassed = invalidNormalCount == 0U && maximumAngularErrorDegrees < 0.01 &&
                                 maximumVectorError < 7.0e-5 && boulderNormalsValid;
    std::printf("[octahedral-fp16] directions=%zu maxAngularErrorDeg=%.5f maxVectorError=%.2e invalid=%u "
                "boulderVertices=%u -> %s\n",
                testDirections.size(), maximumAngularErrorDegrees, maximumVectorError, invalidNormalCount,
                boulderAtlas.totalVertexCount, precisionPassed ? "PASS" : "FAIL");
    return precisionPassed;
}

[[nodiscard]] bool uploadHighDynamicRangeStressPattern(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* targetTexture,
                                                       std::uint32_t widthPixels, std::uint32_t heightPixels) {
    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels);
    const SDL_GPUTransferBufferCreateInfo transferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
                                                              static_cast<std::uint32_t>(pixelCount * 8U), 0U};
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (stagingBuffer == nullptr) {
        return false;
    }
    auto* mappedHalfWords = static_cast<std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, true));
    if (mappedHalfWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    const std::uint16_t halfHundredThousand = engine::surfaceExplorer::encodeFloatToBinary16(100000.0f);
    const std::uint16_t halfSixtyFiveThousand = engine::surfaceExplorer::encodeFloatToBinary16(65000.0f);
    const std::uint16_t halfMoltenRed = engine::surfaceExplorer::encodeFloatToBinary16(3000.0f);
    const std::uint16_t halfMidTerrain = engine::surfaceExplorer::encodeFloatToBinary16(0.18f);
    const std::uint16_t halfOne = engine::surfaceExplorer::encodeFloatToBinary16(1.0f);
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const std::size_t baseIndex = (static_cast<std::size_t>(row) * widthPixels + column) * 4U;
            const std::uint16_t channelWord =
                (row < heightPixels / 4U && column < widthPixels / 4U)
                    ? halfHundredThousand
                    : ((row < heightPixels / 4U && column < widthPixels / 2U)
                           ? halfSixtyFiveThousand
                           : ((row >= heightPixels / 2U && column < widthPixels / 4U) ? halfMoltenRed
                                                                                      : halfMidTerrain));
            mappedHalfWords[baseIndex + 0U] = channelWord;
            mappedHalfWords[baseIndex + 1U] = channelWord;
            mappedHalfWords[baseIndex + 2U] = halfMidTerrain;
            mappedHalfWords[baseIndex + 3U] = halfOne;
        }
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo sourceInfo{stagingBuffer, 0U, widthPixels, heightPixels};
    const SDL_GPUTextureRegion targetRegion{.texture = targetTexture, .w = widthPixels, .h = heightPixels, .d = 1U};
    SDL_UploadToGPUTexture(copyPass, &sourceInfo, &targetRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    return submitted;
}

[[nodiscard]] bool verifyExtremeHdrPipelineSafety(render::device::GraphicsDevice& graphicsDevice) {
    using namespace render::filmicPostProcess;
    using namespace render::temporalSuperResolution;
    constexpr std::uint32_t stressDimensionPixels = 128U;
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    TemporalSuperResolutionPass temporalPass;
    FilmicPostProcess filmicPostProcess;
    if (!temporalPass.initialize(graphicsDevice) || !filmicPostProcess.initialize(graphicsDevice)) {
        return false;
    }
    SDL_GPUTexture* hdrSceneTarget = filmicPostProcess.prepareSceneTarget(stressDimensionPixels, stressDimensionPixels);
    const SDL_GPUTextureCreateInfo depthDescription{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = stressDimensionPixels,
        .height = stressDimensionPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* syntheticDepthTexture = SDL_CreateGPUTexture(gpuDevice, &depthDescription);
    if (hdrSceneTarget == nullptr || syntheticDepthTexture == nullptr) {
        if (syntheticDepthTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, syntheticDepthTexture);
        }
        return false;
    }
    TemporalSuperResolutionFrameRequest request{};
    request.backingWidthPixels = request.backingHeightPixels = stressDimensionPixels;
    request.internalSceneColorFormat = hdrSceneTextureFormat;
    request.displayViewport =
        SDL_Rect{0, 0, static_cast<int>(stressDimensionPixels), static_cast<int>(stressDimensionPixels)};
    request.settings = {TemporalResolutionMode::FixedScale, 1.00f, defaultTemporalSharpeningStrength};
    TemporalSuperResolutionFramePlan framePlan{};
    bool stressPassed = temporalPass.prepareFrame(request, framePlan) &&
                        uploadHighDynamicRangeStressPattern(gpuDevice, temporalPass.internalSceneColorTexture(),
                                                            stressDimensionPixels, stressDimensionPixels);
    if (stressPassed) {
        FilmicPostProcessParameters filmicParameters{};
        filmicParameters.autoExposureEnabled = false;
        filmicParameters.manualExposureScale = 1.0f;
        const auto resolvedSdr = readGpuImage(
            graphicsDevice, stressDimensionPixels, stressDimensionPixels, {0.0f, 0.0f, 0.0f, 1.0f},
            [&](SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* swapchainColorTarget) {
                const SDL_GPUDepthStencilTargetInfo depthClear{
                    .texture = syntheticDepthTexture,
                    .clear_depth = 0.5f,
                    .load_op = SDL_GPU_LOADOP_CLEAR,
                    .store_op = SDL_GPU_STOREOP_STORE,
                };
                if (SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &depthClear);
                    clearPass != nullptr) {
                    SDL_EndGPURenderPass(clearPass);
                } else {
                    return false;
                }
                return temporalPass.recordTemporalResolveAndSharpen(commandBuffer, framePlan, syntheticDepthTexture,
                                                                    hdrSceneTarget,
                                                                    filmicPostProcess.hdrSceneFormat()) &&
                       filmicPostProcess.applyAndResolve(commandBuffer, swapchainColorTarget,
                                                         graphicsDevice.swapchainFormat(), std::nullopt,
                                                         filmicParameters);
            });
        temporalPass.finishSubmission(static_cast<bool>(resolvedSdr));
        const auto historyAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
            gpuDevice, temporalPass.activeNativeHistoryTexture(), temporalHistoryTextureFormat, stressDimensionPixels,
            stressDimensionPixels, "ExtremeHdrTsrHistory");
        const auto rcasAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
            gpuDevice, hdrSceneTarget, filmicPostProcess.hdrSceneFormat(), stressDimensionPixels, stressDimensionPixels,
            "ExtremeHdrRcasOutput");
        const auto* pixels = resolvedSdr ? static_cast<const std::uint8_t*>(resolvedSdr->pixels) : nullptr;
        const bool sunQuadBrightAndFinite = pixels != nullptr && pixels[4U * resolvedSdr->pitch + 4U * 3U] >= 220U &&
                                            pixels[4U * resolvedSdr->pitch + 4U * 3U + 1U] >= 220U;
        stressPassed = static_cast<bool>(resolvedSdr) && historyAudit.present &&
                       historyAudit.isZeroNotANumberAndInfinity() && rcasAudit.present &&
                       rcasAudit.isZeroNotANumberAndInfinity() && sunQuadBrightAndFinite;
        std::printf("[octahedral-fp16] extreme-hdr(100000.0) tsrHistory(NaN=%llu Inf=%llu max=%.1f) "
                    "rcasHdr(NaN=%llu Inf=%llu max=%.1f) sunCoreSdr=%u -> %s\n",
                    static_cast<unsigned long long>(historyAudit.notANumberPixelCount),
                    static_cast<unsigned long long>(historyAudit.infinityPixelCount),
                    historyAudit.maximumFiniteRadiance, static_cast<unsigned long long>(rcasAudit.notANumberPixelCount),
                    static_cast<unsigned long long>(rcasAudit.infinityPixelCount), rcasAudit.maximumFiniteRadiance,
                    pixels != nullptr ? static_cast<unsigned>(pixels[4U * resolvedSdr->pitch + 4U * 3U]) : 0U,
                    stressPassed ? "PASS" : "FAIL");
    }
    SDL_ReleaseGPUTexture(gpuDevice, syntheticDepthTexture);
    filmicPostProcess.release();
    temporalPass.release();
    return stressPassed;
}

} // namespace

bool verifyOctahedralNormalsAndFp16Gpu(render::device::GraphicsDevice& graphicsDevice) {
    bool passed = verifyOctahedralSnorm16x2PrecisionContract() && verifyExtremeHdrPipelineSafety(graphicsDevice);
    DesktopScene scene;
    if (!scene.planet.start(makeFastSandboxTestConfiguration(2U, 42U, 10U)) || !waitPlanetReady(scene.planet)) {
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
    render::world::PlanetSurfaceRenderer renderer;
    OffscreenGpuReadbackTarget offscreenTarget;
    if (!skyTextures.initialize(graphicsDevice) || !renderer.initialize(graphicsDevice)) {
        return false;
    }
    renderer.setSharedWorkQueue(scene.planet.sharedInteractiveWorkQueue());
    renderer.setSurfaceLandingGeneration(frame.surface.surfaceLandingGeneration);
    render::world::PlanetSurfaceDrawOptions options{
        .allowProgressiveChunkStreaming = false,
        .allowStaggeredClipmapReset = false,
        .surfaceAtmosphericPressureScale =
            static_cast<float>(frame.surfaceAtmosphericRendering.surfaceAtmosphericPressureScale),
        .atmosphericScaleHeightMeters =
            static_cast<float>(frame.surfaceAtmosphericRendering.atmosphericScaleHeightMeters),
        .atmosphericOptics = frame.surfaceAtmosphericRendering.atmosphericOptics,
        .exposureAdaptationDeltaSeconds = 0.0f,
    };
    options.temporalSuperResolution = {render::temporalSuperResolution::TemporalResolutionMode::Native, 1.00f,
                                       render::temporalSuperResolution::defaultTemporalSharpeningStrength};

    const auto hdFrame = renderTimedTemporalSurfaceFrame(graphicsDevice, renderer, skyTextures, offscreenTarget,
                                                         frame.surface.explorer, radiusMeters, frame.spaceSky,
                                                         frame.surface.relief.get(), options, 1280U, 720U, false);
    const auto memoryBreakdown = renderer.allocatedGpuBytesBreakdown();
    const double adaptiveTerrainMegabytes =
        static_cast<double>(memoryBreakdown.adaptiveTerrainBytes) / (1024.0 * 1024.0);
    const double visibilityBufferMegabytes =
        static_cast<double>(memoryBreakdown.visibilityBufferBytes) / (1024.0 * 1024.0);
    const auto liveHdrAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), renderer.filmicPostProcess().hdrSceneTexture(),
        renderer.filmicPostProcess().hdrSceneFormat(), renderer.filmicPostProcess().hdrSceneWidthPixels(),
        renderer.filmicPostProcess().hdrSceneHeightPixels(), "LiveSurfaceFp16Hdr");
    std::vector<double> retinaSamples;
    for (int iteration = 0; iteration < 7; ++iteration) {
        const auto retinaFrame = renderTimedTemporalSurfaceFrame(
            graphicsDevice, renderer, skyTextures, offscreenTarget, frame.surface.explorer, radiusMeters,
            frame.spaceSky, frame.surface.relief.get(), options, 2880U, 1800U, false);
        passed &= retinaFrame.succeeded;
        if (iteration >= 2) {
            retinaSamples.push_back(retinaFrame.gpuFrameMilliseconds);
        }
    }
    std::sort(retinaSamples.begin(), retinaSamples.end());
    const double retinaMedianMilliseconds = retinaSamples.empty() ? 0.0 : retinaSamples[retinaSamples.size() / 2U];
    const bool liveMetricsPassed = hdFrame.succeeded && liveHdrAudit.present &&
                                   liveHdrAudit.isZeroNotANumberAndInfinity() && adaptiveTerrainMegabytes > 1.0 &&
                                   adaptiveTerrainMegabytes < 96.0 && retinaMedianMilliseconds > 0.0;
    passed &= liveMetricsPassed;
    std::printf("[octahedral-fp16] live-surface adaptiveTerrain=%.2fMB visibilityBuffer=%.2fMB "
                "liveHdr(NaN=%llu Inf=%llu max=%.2f) retina2880x1800=%.2fms -> %s\n",
                adaptiveTerrainMegabytes, visibilityBufferMegabytes,
                static_cast<unsigned long long>(liveHdrAudit.notANumberPixelCount),
                static_cast<unsigned long long>(liveHdrAudit.infinityPixelCount), liveHdrAudit.maximumFiniteRadiance,
                retinaMedianMilliseconds, liveMetricsPassed ? "PASS" : "FAIL");
    offscreenTarget.release();
    renderer.release();
    skyTextures.release();
    scene.releaseRenderResources();
    return passed;
}

} // namespace derivean::application::test
