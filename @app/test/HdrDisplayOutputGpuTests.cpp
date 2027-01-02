// Cohesive GPU contract suite (1119 lines) for Issue #858 (Native HDR10 ST.2084 Rec.2020 & Apple EDR RGBA16F output,
// public SDL 3.4.22 swapchain negotiation, SDR paper-white UI compositing, HDR-encoded partial-viewport backdrop clear
// colors, swapchain fallback anti-thrash, PlanetSurface runtime swapchain format switching, ThermalGlobe non-filmic
// display encoding, active paper-white HDR10 readback, Pause Menu / F3 HUD / MCP exposure, and zero Metal errors).
#include "GpuContractTests.hpp"

#include "HdrDisplayOutputHelpers.hpp"
#include "SurfaceLightingFixtures.hpp"
#include "camera/fn/OrbitalGlobeConstants.hpp"
#include "camera/fn/OrbitalOrientationOperations.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/service/OffscreenColorTarget.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/schema/McpTools.hpp"
#include "planet-surface/service/PlanetSurfaceRenderer.hpp"
#include "space-sky/service/SpaceSkyTextures.hpp"
#include "thermal-globe/fn/DrawThermalGlobe.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "voronoi-sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <RmlUi/Core/Element.h>
#include <RmlUi/Core/ElementDocument.h>
#include <RmlUi/Core/Vertex.h>
#include <SDL3/SDL.h>
#include <SDL3/SDL_gpu.h>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <memory>
#include <nlohmann/json.hpp>
#include <numbers>
#include <string>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace render::device;
using namespace render::filmicPostProcess;

[[nodiscard]] bool verifyAppleEdrRgba16FloatGpuOutput(GraphicsDevice& graphicsDevice, FilmicPostProcess& postProcess) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 64U;
    constexpr float targetHeadroom = 6.0f;
    constexpr float paperWhiteNits = 200.0f;
    constexpr float peakNits = 1200.0f;

    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    OffscreenColorTarget edrTarget;
    SDL_GPUTexture* edrTexture =
        edrTarget.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, widthPixels, heightPixels);
    if (sceneTexture == nullptr || edrTexture == nullptr) {
        return false;
    }

    constexpr std::array<glm::vec4, 8U> swatchInputs{{
        {0.0f, 0.0f, 0.0f, 1.0f},
        {0.02f, 0.02f, 0.02f, 1.0f},
        {0.18f, 0.18f, 0.18f, 1.0f},
        {1.0f, 1.0f, 1.0f, 1.0f},
        {5.0f, 5.0f, 5.0f, 1.0f},
        {15.0f, 15.0f, 15.0f, 1.0f},
        {50.0f, 50.0f, 50.0f, 1.0f},
        {25.0f, 3.0f, 0.25f, 1.0f},
    }};
    std::vector<glm::vec4> scenePixels(static_cast<std::size_t>(widthPixels) * heightPixels);
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
            const std::size_t swatchIndex = std::min<std::size_t>(columnIndex / 32U, swatchInputs.size() - 1U);
            scenePixels[static_cast<std::size_t>(rowIndex) * widthPixels + columnIndex] = swatchInputs[swatchIndex];
        }
    }
    if (!hdrDisplay::uploadRgba16FloatTexture(gpuDevice, sceneTexture, widthPixels, heightPixels, scenePixels)) {
        return false;
    }

    FilmicPostProcessParameters parameters{};
    parameters.bloomIntensity = 0.0f;
    parameters.veilingGlareIntensity = 0.0f;
    parameters.autoExposureEnabled = false;
    parameters.manualExposureScale = 1.0f;
    parameters.blueNoiseDitherEnabled = false;
    parameters.displayOutputOverride = SwapchainColorSpaceConfiguration{
        .preference = HighDynamicRangePreference::Automatic,
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
        .displayHdrHeadroom = targetHeadroom,
        .sdrPaperWhiteNits = paperWhiteNits,
        .displayPeakLuminanceNits = peakNits,
        .displayHdrCapable = true,
    };

    SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
    const bool recorded = commands != nullptr &&
                          postProcess.applyAndResolve(commands, edrTexture, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                      std::nullopt, parameters);
    const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commands);
    postProcess.finishSubmission(submitted);
    if (!recorded && commands != nullptr) {
        SDL_CancelGPUCommandBuffer(commands);
    }

    std::uint32_t alignedRowPixels = 0U;
    std::vector<std::uint8_t> rawBytes;
    if (!submitted || !hdrDisplay::downloadTextureBytes(gpuDevice, edrTexture, widthPixels, heightPixels, 8U,
                                                        alignedRowPixels, rawBytes)) {
        return false;
    }

    std::uint32_t nonFiniteCount = 0U;
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
            const glm::vec4 sample =
                hdrDisplay::sampleDownloadedRgba16Float(rawBytes, alignedRowPixels, columnIndex, rowIndex);
            if (!std::isfinite(sample.r) || !std::isfinite(sample.g) || !std::isfinite(sample.b)) {
                ++nonFiniteCount;
            }
        }
    }
    std::array<glm::vec4, 8U> measured{};
    for (std::size_t swatchIndex = 0U; swatchIndex < measured.size(); ++swatchIndex) {
        measured[swatchIndex] = hdrDisplay::sampleDownloadedRgba16Float(
            rawBytes, alignedRowPixels, static_cast<std::uint32_t>(swatchIndex * 32U + 16U), heightPixels / 2U);
    }

    const bool blackExact = measured[0U].r == 0.0f && measured[0U].g == 0.0f && measured[0U].b == 0.0f;
    const bool midGrayAnchored = std::abs(measured[2U].r - 0.1438f) < 0.005f;
    const bool monotonicHighlights =
        measured[0U].r < measured[1U].r && measured[1U].r < measured[2U].r && measured[2U].r < measured[3U].r &&
        measured[3U].r < 1.0f && measured[4U].r > 1.5f && measured[4U].r < measured[5U].r &&
        measured[5U].r < measured[6U].r && measured[6U].r > 4.5f && measured[6U].r <= targetHeadroom + 1.0e-3f;
    const bool chromaticIncandescentValid = measured[7U].r > 2.0f && measured[7U].r <= targetHeadroom + 1.0e-3f &&
                                            measured[7U].r > measured[7U].g && measured[7U].g > measured[7U].b &&
                                            measured[7U].b > 0.1f;
    const auto rgb24Fallback = edrTarget.downloadRgb24();
    const bool pngReadbackValid = static_cast<bool>(rgb24Fallback) && rgb24Fallback->format == SDL_PIXELFORMAT_RGB24;

    const bool passed = nonFiniteCount == 0U && blackExact && midGrayAnchored && monotonicHighlights &&
                        chromaticIncandescentValid && pngReadbackValid;
    std::printf("[hdr-display-test] apple-edr(RGBA16F,H=6.0) nonFinite=%u midGray=%.4f diff1=%.3f hi5=%.3f hi15=%.3f "
                "hi50=%.3f incandescent=(%.2f,%.2f,%.2f) png=%d -> %s\n",
                nonFiniteCount, measured[2U].r, measured[3U].r, measured[4U].r, measured[5U].r, measured[6U].r,
                measured[7U].r, measured[7U].g, measured[7U].b, pngReadbackValid ? 1 : 0, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyHdr10PqSt2084Rec2020GpuOutput(GraphicsDevice& graphicsDevice, FilmicPostProcess& postProcess) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 64U;
    constexpr float paperWhiteNits = 100.0f;
    constexpr float peakNits = 1000.0f;
    // Exact inverse of the C1 HDR AgX Punchy curve for output = 1.0 paper white (= 100.0 nits at H = 10.0).
    constexpr float exactHundredNitInputRadiance = 1.349517f;

    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    OffscreenColorTarget hdr10Target;
    SDL_GPUTexture* hdr10Texture =
        hdr10Target.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, widthPixels, heightPixels);
    if (sceneTexture == nullptr || hdr10Texture == nullptr) {
        return false;
    }

    constexpr std::array<float, 6U> swatchRadiances{0.0f, 0.18f, exactHundredNitInputRadiance, 10.0f, 50.0f, 50000.0f};
    std::vector<glm::vec4> scenePixels(static_cast<std::size_t>(widthPixels) * heightPixels);
    for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
        for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
            const std::size_t swatchIndex = std::min<std::size_t>(columnIndex / 42U, swatchRadiances.size() - 1U);
            const float radiance = swatchRadiances[swatchIndex];
            scenePixels[static_cast<std::size_t>(rowIndex) * widthPixels + columnIndex] = {radiance, radiance, radiance,
                                                                                           1.0f};
        }
    }
    if (!hdrDisplay::uploadRgba16FloatTexture(gpuDevice, sceneTexture, widthPixels, heightPixels, scenePixels)) {
        return false;
    }

    const auto renderPqPass = [&](bool ditherEnabled, std::uint32_t& alignedRowPixelsOut,
                                  std::vector<std::uint8_t>& rawBytesOut) -> bool {
        FilmicPostProcessParameters parameters{};
        parameters.bloomIntensity = 0.0f;
        parameters.veilingGlareIntensity = 0.0f;
        parameters.autoExposureEnabled = false;
        parameters.manualExposureScale = 1.0f;
        parameters.blueNoiseDitherEnabled = ditherEnabled;
        parameters.blueNoiseDitherFrameIndexOverride = 0U;
        parameters.displayOutputOverride = SwapchainColorSpaceConfiguration{
            .preference = HighDynamicRangePreference::Automatic,
            .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084,
            .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
            .activeOutputMode = DisplayOutputMode::Hdr10PqRec2020,
            .displayHdrHeadroom = peakNits / paperWhiteNits,
            .sdrPaperWhiteNits = paperWhiteNits,
            .displayPeakLuminanceNits = peakNits,
            .displayHdrCapable = true,
        };
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        const bool recorded =
            commands != nullptr &&
            postProcess.applyAndResolve(commands, hdr10Texture, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, std::nullopt,
                                        parameters);
        const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commands);
        postProcess.finishSubmission(submitted);
        if (!recorded && commands != nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        return submitted && hdrDisplay::downloadTextureBytes(gpuDevice, hdr10Texture, widthPixels, heightPixels, 4U,
                                                             alignedRowPixelsOut, rawBytesOut);
    };

    std::uint32_t alignedRowPixels = 0U;
    std::vector<std::uint8_t> unditheredBytes;
    std::uint32_t ditheredRowPixels = 0U;
    std::vector<std::uint8_t> ditheredBytes;
    if (!renderPqPass(false, alignedRowPixels, unditheredBytes) ||
        !renderPqPass(true, ditheredRowPixels, ditheredBytes)) {
        return false;
    }

    std::array<float, 6U> pqValues{};
    for (std::size_t swatchIndex = 0U; swatchIndex < pqValues.size(); ++swatchIndex) {
        const std::uint32_t columnIndex = static_cast<std::uint32_t>(swatchIndex * 42U + 21U);
        pqValues[swatchIndex] =
            hdrDisplay::sampleDownloadedR10G10B10A2(unditheredBytes, alignedRowPixels, columnIndex, heightPixels / 2U)
                .r;
    }
    const double expectedPq0 = encodeNitsToPqSt2084Reference(0.0);
    const double expectedPq100 = encodeNitsToPqSt2084Reference(100.0);
    const double expectedPq1000 = encodeNitsToPqSt2084Reference(1000.0);
    constexpr double twoTenBitSteps = 2.0 / 1023.0;

    const float ditheredBlack =
        hdrDisplay::sampleDownloadedR10G10B10A2(ditheredBytes, ditheredRowPixels, 21U, heightPixels / 2U).r;
    std::uint32_t ditherChangedPixels = 0U;
    float maximumDitherStepDelta = 0.0f;
    for (std::uint32_t columnIndex = 44U; columnIndex < 80U; ++columnIndex) {
        const float unditheredSample =
            hdrDisplay::sampleDownloadedR10G10B10A2(unditheredBytes, alignedRowPixels, columnIndex, heightPixels / 2U)
                .r;
        const float ditheredSample =
            hdrDisplay::sampleDownloadedR10G10B10A2(ditheredBytes, ditheredRowPixels, columnIndex, heightPixels / 2U).r;
        const float stepDelta = std::abs(ditheredSample - unditheredSample);
        maximumDitherStepDelta = std::max(maximumDitherStepDelta, stepDelta);
        if (stepDelta > 0.5f / 1023.0f) {
            ++ditherChangedPixels;
        }
    }
    const bool tenBitDitherActive = ditherChangedPixels > 0U && maximumDitherStepDelta <= (2.1f / 1023.0f);
    const bool pq0Exact = std::abs(pqValues[0U] - expectedPq0) <= (1.0 / 1023.0) && ditheredBlack == 0.0f;
    const bool pq100Exact = std::abs(pqValues[2U] - expectedPq100) <= twoTenBitSteps;
    const bool pq1000Exact = std::abs(pqValues[5U] - expectedPq1000) <= twoTenBitSteps;
    const bool monotonic = pqValues[0U] < pqValues[1U] && pqValues[1U] < pqValues[2U] && pqValues[2U] < pqValues[3U] &&
                           pqValues[3U] < pqValues[4U] && pqValues[4U] < pqValues[5U];
    const auto rgb24AtActivePaperWhite = hdr10Target.downloadRgb24(paperWhiteNits);
    const auto rgb24AtReferencePaperWhite = hdr10Target.downloadRgb24(defaultReferenceSdrPaperWhiteNits);
    const auto rgb24AtInvalidPaperWhite = hdr10Target.downloadRgb24(0.0f);
    bool pngReadbackValid =
        static_cast<bool>(rgb24AtActivePaperWhite) && rgb24AtActivePaperWhite->format == SDL_PIXELFORMAT_RGB24 &&
        static_cast<bool>(rgb24AtReferencePaperWhite) && static_cast<bool>(rgb24AtInvalidPaperWhite);
    if (pngReadbackValid) {
        const std::uint32_t hundredNitSwatchColumn = 2U * 42U + 21U;
        const auto activeWhitePixel =
            hdrDisplay::sampleSurfaceRgb24(*rgb24AtActivePaperWhite, hundredNitSwatchColumn, heightPixels / 2U);
        const auto referenceWhitePixel =
            hdrDisplay::sampleSurfaceRgb24(*rgb24AtReferencePaperWhite, hundredNitSwatchColumn, heightPixels / 2U);
        const auto invalidFallbackPixel =
            hdrDisplay::sampleSurfaceRgb24(*rgb24AtInvalidPaperWhite, hundredNitSwatchColumn, heightPixels / 2U);
        // 100 nits decoded at active 100-nit paper white maps to sRGB 255; at 200-nit reference it maps to ~188.
        pngReadbackValid = activeWhitePixel[0U] >= 251U && referenceWhitePixel[0U] >= 182U &&
                           referenceWhitePixel[0U] <= 194U && invalidFallbackPixel[0U] == referenceWhitePixel[0U];
    }

    const bool passed = pq0Exact && pq100Exact && pq1000Exact && monotonic && tenBitDitherActive && pngReadbackValid;
    std::printf("[hdr-display-test] hdr10-pq(R10G10B10A2) pq0=%.4f(exp=%.4f) pq100=%.4f(exp=%.4f) "
                "pq1000=%.4f(exp=%.4f) mono=%d ditherBlack=%.4f dither10b(%u,max=%.4f) png=%d -> %s\n",
                pqValues[0U], expectedPq0, pqValues[2U], expectedPq100, pqValues[5U], expectedPq1000, monotonic ? 1 : 0,
                ditheredBlack, ditherChangedPixels, maximumDitherStepDelta, pngReadbackValid ? 1 : 0,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyInterfaceOverlayHdrPaperWhite(GraphicsDevice& graphicsDevice) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 128U;
    constexpr std::uint32_t heightPixels = 64U;

    render::interfaceBackend::InterfaceRenderBackend backend;
    if (!backend.initialize(graphicsDevice)) {
        return false;
    }

    const std::array<Rml::Vertex, 8U> quadVertices{{
        {{0.0f, 0.0f}, Rml::ColourbPremultiplied{255, 255, 255, 255}, {0.0f, 0.0f}},
        {{64.0f, 0.0f}, Rml::ColourbPremultiplied{255, 255, 255, 255}, {1.0f, 0.0f}},
        {{64.0f, 64.0f}, Rml::ColourbPremultiplied{255, 255, 255, 255}, {1.0f, 1.0f}},
        {{0.0f, 64.0f}, Rml::ColourbPremultiplied{255, 255, 255, 255}, {0.0f, 1.0f}},
        {{64.0f, 0.0f}, Rml::ColourbPremultiplied{255, 0, 0, 255}, {0.0f, 0.0f}},
        {{128.0f, 0.0f}, Rml::ColourbPremultiplied{255, 0, 0, 255}, {1.0f, 0.0f}},
        {{128.0f, 64.0f}, Rml::ColourbPremultiplied{255, 0, 0, 255}, {1.0f, 1.0f}},
        {{64.0f, 64.0f}, Rml::ColourbPremultiplied{255, 0, 0, 255}, {0.0f, 1.0f}},
    }};
    const std::array<int, 12U> quadIndices{0, 1, 2, 0, 2, 3, 4, 5, 6, 4, 6, 7};
    const Rml::CompiledGeometryHandle geometry =
        backend.CompileGeometry(Rml::Span<const Rml::Vertex>{quadVertices.data(), quadVertices.size()},
                                Rml::Span<const int>{quadIndices.data(), quadIndices.size()});
    if (geometry == 0U) {
        backend.shutdown();
        return false;
    }

    const auto drawOverlayOnto = [&](SDL_GPUTexture* targetTexture, SDL_GPUTextureFormat format,
                                     const SwapchainColorSpaceConfiguration& displayConfig) -> bool {
        backend.beginFrameRecording(widthPixels, heightPixels);
        backend.RenderGeometry(geometry, {0.0f, 0.0f}, 0U);
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (commands == nullptr) {
            return false;
        }
        SDL_GPUColorTargetInfo clearTarget{};
        clearTarget.texture = targetTexture;
        clearTarget.clear_color = {0.0f, 0.0f, 0.0f, 1.0f};
        clearTarget.load_op = SDL_GPU_LOADOP_CLEAR;
        clearTarget.store_op = SDL_GPU_STOREOP_STORE;
        if (SDL_GPURenderPass* clearPass = SDL_BeginGPURenderPass(commands, &clearTarget, 1U, nullptr)) {
            SDL_EndGPURenderPass(clearPass);
        }
        const bool drawn = backend.uploadAndDrawFrame(commands, targetTexture, format, displayConfig);
        const bool submitted = drawn && SDL_SubmitGPUCommandBuffer(commands);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        backend.finishFrameSubmission(submitted);
        return submitted;
    };

    OffscreenColorTarget edrTarget;
    OffscreenColorTarget hdr10Target;
    SDL_GPUTexture* edrTexture =
        edrTarget.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, widthPixels, heightPixels);
    SDL_GPUTexture* hdr10Texture =
        hdr10Target.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, widthPixels, heightPixels);

    const SwapchainColorSpaceConfiguration edrConfig{
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
        .displayHdrHeadroom = 8.0f,
        .sdrPaperWhiteNits = 200.0f,
        .displayPeakLuminanceNits = 1600.0f,
        .displayHdrCapable = true,
    };
    const SwapchainColorSpaceConfiguration hdr10Config{
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
        .activeOutputMode = DisplayOutputMode::Hdr10PqRec2020,
        .displayHdrHeadroom = 10.0f,
        .sdrPaperWhiteNits = 100.0f,
        .displayPeakLuminanceNits = 1000.0f,
        .displayHdrCapable = true,
    };

    std::uint32_t edrRowPixels = 0U;
    std::uint32_t hdr10RowPixels = 0U;
    std::vector<std::uint8_t> edrBytes;
    std::vector<std::uint8_t> hdr10Bytes;
    const bool renderedBoth = edrTexture != nullptr && hdr10Texture != nullptr &&
                              drawOverlayOnto(edrTexture, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, edrConfig) &&
                              drawOverlayOnto(hdr10Texture, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, hdr10Config) &&
                              hdrDisplay::downloadTextureBytes(gpuDevice, edrTexture, widthPixels, heightPixels, 8U,
                                                               edrRowPixels, edrBytes) &&
                              hdrDisplay::downloadTextureBytes(gpuDevice, hdr10Texture, widthPixels, heightPixels, 4U,
                                                               hdr10RowPixels, hdr10Bytes);
    backend.ReleaseGeometry(geometry);
    backend.shutdown();
    if (!renderedBoth) {
        return false;
    }

    const glm::vec4 edrWhite = hdrDisplay::sampleDownloadedRgba16Float(edrBytes, edrRowPixels, 32U, 32U);
    const glm::vec4 hdr10White = hdrDisplay::sampleDownloadedR10G10B10A2(hdr10Bytes, hdr10RowPixels, 32U, 32U);
    const glm::vec4 hdr10Red = hdrDisplay::sampleDownloadedR10G10B10A2(hdr10Bytes, hdr10RowPixels, 96U, 32U);
    const double expectedPqWhite100 = encodeNitsToPqSt2084Reference(100.0);
    const double decodedRedNitsR = decodePqSt2084ToNitsReference(hdr10Red.r) / 100.0;
    const double decodedRedNitsG = decodePqSt2084ToNitsReference(hdr10Red.g) / 100.0;
    const double decodedRedNitsB = decodePqSt2084ToNitsReference(hdr10Red.b) / 100.0;

    const bool edrPaperWhiteExact = std::abs(edrWhite.r - 1.0f) < 0.01f && std::abs(edrWhite.g - 1.0f) < 0.01f &&
                                    std::abs(edrWhite.b - 1.0f) < 0.01f;
    const bool hdr10PaperWhiteExact = std::abs(hdr10White.r - expectedPqWhite100) <= (2.0 / 1023.0) &&
                                      std::abs(hdr10White.g - expectedPqWhite100) <= (2.0 / 1023.0) &&
                                      std::abs(hdr10White.b - expectedPqWhite100) <= (2.0 / 1023.0);
    const bool rec2020MatrixExact = std::abs(decodedRedNitsR - 0.627404) < 0.008 &&
                                    std::abs(decodedRedNitsG - 0.069097) < 0.005 &&
                                    std::abs(decodedRedNitsB - 0.016391) < 0.005;

    const bool passed = edrPaperWhiteExact && hdr10PaperWhiteExact && rec2020MatrixExact;
    std::printf("[hdr-display-test] ui-paper-white edrWhite=(%.3f,%.3f,%.3f) hdr10WhitePQ=%.4f(exp=%.4f) "
                "rec2020Red=(%.4f,%.4f,%.4f) -> %s\n",
                edrWhite.r, edrWhite.g, edrWhite.b, hdr10White.r, expectedPqWhite100, decodedRedNitsR, decodedRedNitsG,
                decodedRedNitsB, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyValidatedSwapchainUiAndMcpIntegration() {
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> hiddenWindow(
        SDL_CreateWindow("DeRivean HDR Integration Test", 1280, 720, SDL_WINDOW_HIDDEN), SDL_DestroyWindow);
    if (!hiddenWindow) {
        return false;
    }
    GraphicsDevice validatedDevice;
    if (!validatedDevice.initialize(hiddenWindow.get(), true)) {
        return false;
    }
    const bool negotiatedAuto =
        validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::Automatic, true);
    const bool negotiatedForceSdr =
        validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::ForceSdr, false);
    const bool negotiatedRestored =
        validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::Automatic, false);
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(validatedDevice.deviceHandle());
    const bool submittedCommand = commandBuffer != nullptr && SDL_SubmitGPUCommandBuffer(commandBuffer);

    bool uiAndMcpPassed = false;
    {
        ui::DiagnosticHud desktop;
        DesktopScene scene;
        if (desktop.initialize(validatedDevice, 1280U, 720U, 1.0f, false, true)) {
            desktop.bindPlanet(scene.planet);
            if (scene.planet.start(makeFastSandboxTestConfiguration(2U, 42U, 4U)) && waitPlanetReady(scene.planet) &&
                drawTestFrame(validatedDevice, desktop, scene)) {
                sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);
                auto* hdrOffButton = desktop.document()->GetElementById("hdrDisplayOutput_off");
                auto* hdrAutoButton = desktop.document()->GetElementById("hdrDisplayOutput_auto");
                if (hdrOffButton != nullptr && hdrAutoButton != nullptr && hdrOffButton->IsVisible(true)) {
                    const auto bounds = readElementBoundsLogical(desktop, "hdrDisplayOutput_off");
                    sendMouseMotion(desktop, bounds.left + bounds.width * 0.5f, bounds.top + bounds.height * 0.5f);
                    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT,
                                    bounds.left + bounds.width * 0.5f, bounds.top + bounds.height * 0.5f);
                    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT,
                                    bounds.left + bounds.width * 0.5f, bounds.top + bounds.height * 0.5f);
                    const bool clickedOff =
                        scene.planet.highDynamicRangePreference() == HighDynamicRangePreference::ForceSdr &&
                        hdrOffButton->IsClassSet("chosen");
                    sendKeyDown(desktop, SDLK_ESCAPE, SDL_KMOD_NONE, SDL_SCANCODE_ESCAPE);

                    const DesktopDisplayOutputTelemetry edrTelemetry{
                        .preference = HighDynamicRangePreference::Automatic,
                        .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
                        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
                        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                        .displayHdrHeadroom = 8.0f,
                        .sdrPaperWhiteNits = 200.0f,
                        .displayPeakLuminanceNits = 1600.0f,
                        .displayHdrCapable = true,
                        .supportsHdrExtendedLinear = true,
                        .supportsHdr10St2084 = false,
                    };
                    desktop.setDisplayOutputTelemetry(edrTelemetry);
                    scene.planet.updateDesktopDisplayOutputTelemetry(edrTelemetry);
                    sendKeyDown(desktop, SDLK_F3, SDL_KMOD_NONE, SDL_SCANCODE_F3);
                    const bool drewOverlay = drawTestFrame(validatedDevice, desktop, scene);
                    auto* pacingLine = desktop.document()->GetElementById("performanceOverlayPacingLine");
                    const bool f3ShowsEdr =
                        pacingLine != nullptr && pacingLine->GetInnerRML().find("EDR 1600n") != std::string::npos;

                    const auto snapshot = scene.planet.read().snapshot;
                    const auto editResult =
                        editPlanetView(scene.planet, nlohmann::json{{"hdrDisplayOutput", "auto"}}, snapshot);
                    const McpTools tools{
                        .planet = scene.planet,
                        .headless = false,
                        .screenshot = []() -> nlohmann::json {
                            return nullptr;
                        },
                    };
                    const nlohmann::json described = describePlanetState(tools);
                    const bool mcpValid =
                        editResult.has_value() && described.contains("displayOutput") &&
                        described["displayOutput"].at("hdrPreference") == "auto" &&
                        described["displayOutput"].at("activeOutputMode") == "edr" &&
                        std::abs(described["displayOutput"].at("displayPeakLuminanceNits").get<double>() - 1600.0) <
                            1.0e-3;
                    uiAndMcpPassed = clickedOff && drewOverlay && f3ShowsEdr && mcpValid;
                }
            }
            scene.releaseRenderResources();
        }
    }
    validatedDevice.shutdown();
    const bool passed =
        negotiatedAuto && negotiatedForceSdr && negotiatedRestored && submittedCommand && uiAndMcpPassed;
    std::printf(
        "[hdr-display-test] validated-swapchain+ui+mcp auto=%d forceSdr=%d restore=%d submit=%d uiMcp=%d -> %s\n",
        negotiatedAuto ? 1 : 0, negotiatedForceSdr ? 1 : 0, negotiatedRestored ? 1 : 0, submittedCommand ? 1 : 0,
        uiAndMcpPassed ? 1 : 0, passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyPlanetSurfaceRuntimeSwapchainFormatSwitch() {
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> hiddenWindow(
        SDL_CreateWindow("DeRivean Surface HDR Switch Test", 256, 128, SDL_WINDOW_HIDDEN), SDL_DestroyWindow);
    if (!hiddenWindow) {
        return false;
    }
    GraphicsDevice validatedDevice;
    if (!validatedDevice.initialize(hiddenWindow.get(), true)) {
        return false;
    }

    // Start strictly in SDR (B8G8R8A8_UNORM) BEFORE initializing PlanetSurfaceRenderer so any stale startup-cached
    // swapchain format would mismatch on subsequent runtime HDR / Apple EDR / HDR10 transitions.
    const bool startedSdr = validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::ForceSdr, false) &&
                            validatedDevice.swapchainFormat() == SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM;
    bool passed = false;
    if (startedSdr) {
        constexpr std::uint32_t widthPixels = 256U;
        constexpr std::uint32_t heightPixels = 128U;
        constexpr float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);
        constexpr double planetRadiusMeters = 6'371'000.0;

        render::world::PlanetSurfaceRenderer surfaceRenderer;
        render::world::SpaceSkyTextures skyTextures;
        if (surfaceRenderer.initialize(validatedDevice) && skyTextures.initialize(validatedDevice)) {
            const auto explorer = makeTestSurfaceExplorer(true, 18.0, 0.0, -0.42);
            const auto relief = buildSyntheticSurfaceRelief(
                explorer, planetRadiusMeters, 2.0, 32U, 1U,
                [](double eastMeters, double, double& elevationMeters, float& temperatureKelvin, glm::vec3& albedo) {
                    elevationMeters = 0.0;
                    temperatureKelvin = eastMeters < 0.0 ? 2600.0f : 260.0f;
                    albedo = glm::vec3{0.22f, 0.22f, 0.22f};
                });
            const auto skyLayout = makeDirectionalSunSkyLayout({0.25, 0.85, 0.46});
            SDL_GPUDevice* gpuDevice = validatedDevice.deviceHandle();

            const auto renderSurfaceToTarget = [&](OffscreenColorTarget& target, SDL_GPUTextureFormat format,
                                                   const render::world::PlanetSurfaceDrawOptions& options,
                                                   SDL_GPUTexture* depthTexture) -> bool {
                SDL_GPUTexture* colorTexture = target.prepare(gpuDevice, format, widthPixels, heightPixels);
                if (colorTexture == nullptr || depthTexture == nullptr) {
                    return false;
                }
                SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
                if (commandBuffer == nullptr) {
                    return false;
                }
                const bool drawn =
                    surfaceRenderer.draw(commandBuffer, colorTexture, depthTexture, skyTextures, explorer,
                                         planetRadiusMeters, aspectRatio, skyLayout, &relief, options);
                SDL_GPUFence* completionFence =
                    drawn ? SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer) : nullptr;
                if (!drawn) {
                    SDL_CancelGPUCommandBuffer(commandBuffer);
                }
                surfaceRenderer.finishSubmission(completionFence != nullptr);
                if (completionFence == nullptr) {
                    return false;
                }
                const bool waited = SDL_WaitForGPUFences(gpuDevice, true, &completionFence, 1U);
                SDL_ReleaseGPUFence(gpuDevice, completionFence);
                return waited;
            };

            SDL_GPUTexture* deviceDepthTarget = validatedDevice.prepareDepthTarget(widthPixels, heightPixels);
            OffscreenColorTarget sdrTarget;
            OffscreenColorTarget edrTarget;
            OffscreenColorTarget hdr10Target;

            render::world::PlanetSurfaceDrawOptions baseOptions{};
            baseOptions.exposureAdaptationDeltaSeconds = 0.0f;
            baseOptions.enableGpuHistogramAutoExposure = false;
            baseOptions.blueNoiseDitherFrameIndexOverride = 0U;

            // 1. Baseline SDR render using live swapchainFormat (no override).
            const bool drewInitialSdr =
                renderSurfaceToTarget(sdrTarget, SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM, baseOptions, deviceDepthTarget);

            // 2. Live runtime GraphicsDevice HDR toggle (no overrides): exercises live
            // graphicsDevice_->swapchainFormat()
            //    without any override on HDR-capable hosts and returns cleanly to ForceSdr.
            const bool toggledAuto =
                validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::Automatic, true);
            const SDL_GPUTextureFormat liveToggledFormat = validatedDevice.swapchainFormat();
            OffscreenColorTarget liveToggledTarget;
            const bool drewLiveToggled = toggledAuto && renderSurfaceToTarget(liveToggledTarget, liveToggledFormat,
                                                                              baseOptions, deviceDepthTarget);
            bool liveToggledOutputValid = drewLiveToggled;
            if (drewLiveToggled && liveToggledFormat == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT) {
                std::uint32_t rowPixels = 0U;
                std::vector<std::uint8_t> rawBytes;
                liveToggledOutputValid = hdrDisplay::downloadTextureBytes(
                    gpuDevice, liveToggledTarget.textureHandle(), widthPixels, heightPixels, 8U, rowPixels, rawBytes);
                float peakChannel = 0.0f;
                for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels && liveToggledOutputValid; ++rowIndex) {
                    for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
                        const glm::vec4 sample =
                            hdrDisplay::sampleDownloadedRgba16Float(rawBytes, rowPixels, columnIndex, rowIndex);
                        if (!std::isfinite(sample.r) || !std::isfinite(sample.g) || !std::isfinite(sample.b)) {
                            liveToggledOutputValid = false;
                            break;
                        }
                        peakChannel = std::max(peakChannel, std::max(sample.r, std::max(sample.g, sample.b)));
                    }
                }
                liveToggledOutputValid = liveToggledOutputValid && peakChannel > 1.05f;
            }
            const bool toggledBackToSdr =
                validatedDevice.configureSwapchainColorSpace(HighDynamicRangePreference::ForceSdr, false);

            // 3. Deterministic cross-format transitions on the same PlanetSurfaceRenderer:
            //    B8G8R8A8_UNORM -> R16G16B16A16_FLOAT (Apple EDR) -> R10G10B10A2_UNORM (HDR10) -> B8G8R8A8_UNORM.
            render::world::PlanetSurfaceDrawOptions edrOptions = baseOptions;
            edrOptions.colorTargetFormatOverride = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
            edrOptions.displayOutputOverride = SwapchainColorSpaceConfiguration{
                .preference = HighDynamicRangePreference::Automatic,
                .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
                .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
                .displayHdrHeadroom = 6.0f,
                .sdrPaperWhiteNits = 200.0f,
                .displayPeakLuminanceNits = 1200.0f,
                .displayHdrCapable = true,
            };
            const bool drewEdr = renderSurfaceToTarget(edrTarget, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, edrOptions,
                                                       deviceDepthTarget);

            render::world::PlanetSurfaceDrawOptions hdr10Options = baseOptions;
            hdr10Options.colorTargetFormatOverride = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM;
            hdr10Options.displayOutputOverride = SwapchainColorSpaceConfiguration{
                .preference = HighDynamicRangePreference::Automatic,
                .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084,
                .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
                .activeOutputMode = DisplayOutputMode::Hdr10PqRec2020,
                .displayHdrHeadroom = 5.0f,
                .sdrPaperWhiteNits = 200.0f,
                .displayPeakLuminanceNits = 1000.0f,
                .displayHdrCapable = true,
            };
            const bool drewHdr10 = renderSurfaceToTarget(hdr10Target, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
                                                         hdr10Options, deviceDepthTarget);
            const bool drewReturnSdr =
                renderSurfaceToTarget(sdrTarget, SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM, baseOptions, deviceDepthTarget);

            std::uint32_t edrRowPixels = 0U;
            std::uint32_t hdr10RowPixels = 0U;
            std::vector<std::uint8_t> edrBytes;
            std::vector<std::uint8_t> hdr10Bytes;
            const bool downloadedHdrTargets =
                drewEdr && drewHdr10 &&
                hdrDisplay::downloadTextureBytes(gpuDevice, edrTarget.textureHandle(), widthPixels, heightPixels, 8U,
                                                 edrRowPixels, edrBytes) &&
                hdrDisplay::downloadTextureBytes(gpuDevice, hdr10Target.textureHandle(), widthPixels, heightPixels, 4U,
                                                 hdr10RowPixels, hdr10Bytes);

            float edrMaximumChannel = 0.0f;
            float hdr10MaximumChannel = 0.0f;
            std::uint32_t nonFiniteEdrCount = 0U;
            if (downloadedHdrTargets) {
                for (std::uint32_t rowIndex = 0U; rowIndex < heightPixels; ++rowIndex) {
                    for (std::uint32_t columnIndex = 0U; columnIndex < widthPixels; ++columnIndex) {
                        const glm::vec4 edrPixel =
                            hdrDisplay::sampleDownloadedRgba16Float(edrBytes, edrRowPixels, columnIndex, rowIndex);
                        if (!std::isfinite(edrPixel.r) || !std::isfinite(edrPixel.g) || !std::isfinite(edrPixel.b)) {
                            ++nonFiniteEdrCount;
                        } else {
                            edrMaximumChannel =
                                std::max(edrMaximumChannel, std::max(edrPixel.r, std::max(edrPixel.g, edrPixel.b)));
                        }
                        const glm::vec4 hdr10Pixel =
                            hdrDisplay::sampleDownloadedR10G10B10A2(hdr10Bytes, hdr10RowPixels, columnIndex, rowIndex);
                        hdr10MaximumChannel =
                            std::max(hdr10MaximumChannel, std::max(hdr10Pixel.r, std::max(hdr10Pixel.g, hdr10Pixel.b)));
                    }
                }
            }
            const double expectedPq200 = encodeNitsToPqSt2084Reference(200.0);
            const double expectedPq1000 = encodeNitsToPqSt2084Reference(1000.0);
            const bool edrModeEngaged =
                nonFiniteEdrCount == 0U && edrMaximumChannel > 1.2f && edrMaximumChannel <= 6.02f;
            const bool hdr10ModeEngaged =
                hdr10MaximumChannel > expectedPq200 + 0.02 && hdr10MaximumChannel <= expectedPq1000 + (2.0 / 1023.0);

            // 4. Exercise useLinearHdrPipeline == false fallback path across format switches (BGRA8 -> RGBA16F ->
            //    R10G10B10A2) with a standalone depth target and unset device/option depth extents.
            validatedDevice.releaseMismatchedDepth(0U, 0U);
            const SDL_GPUTextureCreateInfo standaloneDepthDescription{
                .type = SDL_GPU_TEXTURETYPE_2D,
                .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
                .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
                .width = widthPixels,
                .height = heightPixels,
                .layer_count_or_depth = 1U,
                .num_levels = 1U,
                .sample_count = SDL_GPU_SAMPLECOUNT_1,
                .props = 0U,
            };
            SDL_GPUTexture* standaloneDepthTarget = SDL_CreateGPUTexture(gpuDevice, &standaloneDepthDescription);
            render::world::PlanetSurfaceDrawOptions fallbackExtendedDynamicRangeOptions = baseOptions;
            fallbackExtendedDynamicRangeOptions.colorTargetFormatOverride = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT;
            render::world::PlanetSurfaceDrawOptions fallbackHighDynamicRange10Options = baseOptions;
            fallbackHighDynamicRange10Options.colorTargetFormatOverride = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM;
            const bool fallbackSwitchSucceeded =
                standaloneDepthTarget != nullptr &&
                renderSurfaceToTarget(edrTarget, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                      fallbackExtendedDynamicRangeOptions, standaloneDepthTarget) &&
                renderSurfaceToTarget(hdr10Target, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
                                      fallbackHighDynamicRange10Options, standaloneDepthTarget) &&
                renderSurfaceToTarget(sdrTarget, SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM, baseOptions,
                                      standaloneDepthTarget);
            if (standaloneDepthTarget != nullptr) {
                SDL_ReleaseGPUTexture(gpuDevice, standaloneDepthTarget);
            }

            passed = drewInitialSdr && liveToggledOutputValid && toggledBackToSdr && drewEdr && drewHdr10 &&
                     drewReturnSdr && downloadedHdrTargets && edrModeEngaged && hdr10ModeEngaged &&
                     fallbackSwitchSucceeded;
            std::printf("[hdr-display-test] planet-surface-runtime-switch liveFormat=%d edrMaximum=%.3f "
                        "hdr10Maximum=%.4f nonFinite=%u fallbackSwitch=%d -> %s\n",
                        static_cast<int>(liveToggledFormat), edrMaximumChannel, hdr10MaximumChannel, nonFiniteEdrCount,
                        fallbackSwitchSucceeded ? 1 : 0, passed ? "PASS" : "FAIL");
        }
        skyTextures.release();
        surfaceRenderer.release();
    }
    validatedDevice.shutdown();
    return passed;
}

[[nodiscard]] bool verifyThermalGlobeNonFilmicDisplayOutputEncoding(GraphicsDevice& graphicsDevice) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 128U;
    constexpr float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    render::world::SpaceSkyTextures skyTextures;
    render::world::ThermalGlobeStorageBuffers globeBuffers;
    SDL_GPUGraphicsPipeline* sdrPipeline =
        render::world::acquireThermalGlobePipeline(graphicsDevice, SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM);
    SDL_GPUGraphicsPipeline* edrPipeline =
        render::world::acquireThermalGlobePipeline(graphicsDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT);
    SDL_GPUGraphicsPipeline* hdr10Pipeline =
        render::world::acquireThermalGlobePipeline(graphicsDevice, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM);
    if (!skyTextures.initialize(graphicsDevice) || !globeBuffers.initialize(graphicsDevice) || sdrPipeline == nullptr ||
        edrPipeline == nullptr || hdr10Pipeline == nullptr) {
        skyTextures.release();
        globeBuffers.release();
        return false;
    }

    const auto grid = world::voronoiSphere::acquireSharedVoronoiSphereGridForSubdivisionLevel(1U, 6'371'000.0);
    render::world::PlanetSurfaceMap diagnosticMap{};
    diagnosticMap.visualRevision = 1U;
    diagnosticMap.buildSerial = 1U;
    diagnosticMap.grid = grid;
    diagnosticMap.meanSurfaceRadiusMeters = 6'371'000.0;
    diagnosticMap.meanSurfaceTemperatureKelvin = 285.0;
    diagnosticMap.naturalAlbedoAndTemperature.assign(grid->totalCellCount, glm::vec4{0.2f, 0.2f, 0.2f, 285.0f});
    diagnosticMap.surfaceReliefGradientsAndElevations.assign(grid->totalCellCount, glm::vec4{0.0f});
    // Western hemisphere (longitude < 0 -> direction.z > 0): exact sRGB middle gray (0.5, 0.5, 0.5).
    // Eastern hemisphere (longitude > 0 -> direction.z < 0): exact sRGB white (1.0, 1.0, 1.0).
    diagnosticMap.temperatureLayer.colorsAndScalars.resize(grid->totalCellCount);
    for (std::uint32_t cellIndex = 0U; cellIndex < grid->totalCellCount; ++cellIndex) {
        const double longitudeRadians =
            std::atan2(-grid->cellDirections[cellIndex].coordinateZ, grid->cellDirections[cellIndex].coordinateX);
        const float srgbValue = longitudeRadians < 0.0 ? 0.5f : 1.0f;
        diagnosticMap.temperatureLayer.colorsAndScalars[cellIndex] =
            glm::vec4{srgbValue, srgbValue, srgbValue, srgbValue};
    }

    render::world::SpaceSkyLayout skyLayout{};
    skyLayout.sunDirectionAndIrradianceScale = glm::vec4{0.0f, 1.0f, 0.0f, 1.0f};

    const auto renderDiagnosticPass = [&](OffscreenColorTarget& target, SDL_GPUTextureFormat format,
                                          SDL_GPUGraphicsPipeline* pipeline, const engine::camera::CameraState& camera,
                                          const SwapchainColorSpaceConfiguration& displayConfiguration,
                                          std::uint32_t bytesPerPixel, std::uint32_t& alignedRowPixelsOut,
                                          std::vector<std::uint8_t>& rawBytesOut) -> bool {
        SDL_GPUTexture* colorTexture = target.prepare(gpuDevice, format, widthPixels, heightPixels);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        if (colorTexture == nullptr || commandBuffer == nullptr) {
            if (commandBuffer != nullptr) {
                SDL_CancelGPUCommandBuffer(commandBuffer);
            }
            return false;
        }
        const bool drawn = render::world::drawThermalGlobe(
            commandBuffer, colorTexture, pipeline, skyTextures, globeBuffers, camera, aspectRatio, 285.0f, 0.94f,
            skyLayout, std::nullopt, &diagnosticMap, engine::camera::OrbitalDiagnosticOverlayMode::Temperature, false,
            engine::camera::VectorOverlayMode::None, false, std::nullopt, false, false, displayConfiguration);
        const bool submitted = drawn && SDL_SubmitGPUCommandBuffer(commandBuffer);
        if (!drawn) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        globeBuffers.finishSubmission(submitted);
        return submitted && hdrDisplay::downloadTextureBytes(gpuDevice, colorTexture, widthPixels, heightPixels,
                                                             bytesPerPixel, alignedRowPixelsOut, rawBytesOut);
    };

    const SwapchainColorSpaceConfiguration standardDynamicRangeConfiguration{};
    const SwapchainColorSpaceConfiguration extendedDynamicRangeConfiguration{
        .preference = HighDynamicRangePreference::Automatic,
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
        .displayHdrHeadroom = 6.0f,
        .sdrPaperWhiteNits = 200.0f,
        .displayPeakLuminanceNits = 1200.0f,
        .displayHdrCapable = true,
    };
    const SwapchainColorSpaceConfiguration highDynamicRange10Configuration{
        .preference = HighDynamicRangePreference::Automatic,
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
        .activeOutputMode = DisplayOutputMode::Hdr10PqRec2020,
        .displayHdrHeadroom = 5.0f,
        .sdrPaperWhiteNits = 200.0f,
        .displayPeakLuminanceNits = 1000.0f,
        .displayHdrCapable = true,
    };

    // 1. 2:1 Flat Map diagnostic pass: sample lon = -90 deg (x = width/4, middle gray) and lon = +90 deg
    //    (x = 3*width/4, white), well away from the Prime Meridian at x = width/2.
    engine::camera::CameraState flatCamera{};
    flatCamera.orbitalFlatMapEnabled = true;
    flatCamera.orbitalFlatZoom = 1.0f;
    flatCamera.orbitalDaylightEnabled = false;

    OffscreenColorTarget standardDynamicRangeTarget;
    OffscreenColorTarget extendedDynamicRangeTarget;
    OffscreenColorTarget highDynamicRange10Target;
    std::uint32_t standardDynamicRangeRowPixels = 0U;
    std::uint32_t extendedDynamicRangeRowPixels = 0U;
    std::uint32_t highDynamicRange10RowPixels = 0U;
    std::vector<std::uint8_t> standardDynamicRangeBytes;
    std::vector<std::uint8_t> extendedDynamicRangeBytes;
    std::vector<std::uint8_t> highDynamicRange10Bytes;

    const bool renderedFlat = renderDiagnosticPass(standardDynamicRangeTarget, SDL_GPU_TEXTUREFORMAT_B8G8R8A8_UNORM,
                                                   sdrPipeline, flatCamera, standardDynamicRangeConfiguration, 4U,
                                                   standardDynamicRangeRowPixels, standardDynamicRangeBytes) &&
                              renderDiagnosticPass(extendedDynamicRangeTarget, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                   edrPipeline, flatCamera, extendedDynamicRangeConfiguration, 8U,
                                                   extendedDynamicRangeRowPixels, extendedDynamicRangeBytes) &&
                              renderDiagnosticPass(highDynamicRange10Target, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
                                                   hdr10Pipeline, flatCamera, highDynamicRange10Configuration, 4U,
                                                   highDynamicRange10RowPixels, highDynamicRange10Bytes);

    // 2. 3D Orbital Globe non-filmic diagnostic pass looking at lon = -90 deg (middle gray) and lon = +90 deg (white).
    const auto makeGlobeCamera = [](double longitudeRadians) {
        engine::camera::CameraState camera{};
        camera.orbitalAzimuthRadians = longitudeRadians;
        camera.orbitalElevationRadians = 0.0f;
        camera.orbitalOrientation = engine::camera::orbitalOrientationFromSpherical(longitudeRadians, 0.0);
        camera.orbitalDistanceUnits = engine::camera::orbitalGlobeRenderRadius * 1.45f;
        camera.verticalFieldOfViewRadians = 0.80f;
        camera.orbitalDaylightEnabled = false;
        camera.orbitalFlatMapEnabled = false;
        return camera;
    };
    // Camera azimuth +pi/2 looks at +Z (longitude -pi/2, middle gray); azimuth -pi/2 looks at -Z (longitude +pi/2,
    // white).
    const auto globeMiddleGrayCamera = makeGlobeCamera(0.5 * std::numbers::pi);
    const auto globeWhiteCamera = makeGlobeCamera(-0.5 * std::numbers::pi);

    std::uint32_t globeExtendedDynamicRangeRowPixels = 0U;
    std::uint32_t globeHighDynamicRange10RowPixels = 0U;
    std::vector<std::uint8_t> globeExtendedDynamicRangeMiddleGrayBytes;
    std::vector<std::uint8_t> globeHighDynamicRange10WhiteBytes;
    const bool renderedGlobe =
        renderDiagnosticPass(extendedDynamicRangeTarget, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, edrPipeline,
                             globeMiddleGrayCamera, extendedDynamicRangeConfiguration, 8U,
                             globeExtendedDynamicRangeRowPixels, globeExtendedDynamicRangeMiddleGrayBytes) &&
        renderDiagnosticPass(highDynamicRange10Target, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, hdr10Pipeline,
                             globeWhiteCamera, highDynamicRange10Configuration, 4U, globeHighDynamicRange10RowPixels,
                             globeHighDynamicRange10WhiteBytes);

    skyTextures.release();
    globeBuffers.release();
    if (!renderedFlat || !renderedGlobe) {
        return false;
    }

    const std::uint32_t middleGrayColumn = widthPixels / 4U;
    const std::uint32_t whiteColumn = (widthPixels * 3U) / 4U;
    const std::uint32_t middleRow = heightPixels / 2U;

    const glm::vec4 standardDynamicRangeFlatMiddleGray = hdrDisplay::sampleDownloadedBgra8Unorm(
        standardDynamicRangeBytes, standardDynamicRangeRowPixels, middleGrayColumn, middleRow);
    const glm::vec4 standardDynamicRangeFlatWhite = hdrDisplay::sampleDownloadedBgra8Unorm(
        standardDynamicRangeBytes, standardDynamicRangeRowPixels, whiteColumn, middleRow);
    const glm::vec4 extendedDynamicRangeFlatMiddleGray = hdrDisplay::sampleDownloadedRgba16Float(
        extendedDynamicRangeBytes, extendedDynamicRangeRowPixels, middleGrayColumn, middleRow);
    const glm::vec4 extendedDynamicRangeFlatWhite = hdrDisplay::sampleDownloadedRgba16Float(
        extendedDynamicRangeBytes, extendedDynamicRangeRowPixels, whiteColumn, middleRow);
    const glm::vec4 highDynamicRange10FlatMiddleGray = hdrDisplay::sampleDownloadedR10G10B10A2(
        highDynamicRange10Bytes, highDynamicRange10RowPixels, middleGrayColumn, middleRow);
    const glm::vec4 highDynamicRange10FlatWhite = hdrDisplay::sampleDownloadedR10G10B10A2(
        highDynamicRange10Bytes, highDynamicRange10RowPixels, whiteColumn, middleRow);

    const glm::vec4 extendedDynamicRangeGlobeMiddleGray = hdrDisplay::sampleDownloadedRgba16Float(
        globeExtendedDynamicRangeMiddleGrayBytes, globeExtendedDynamicRangeRowPixels, widthPixels / 2U, middleRow);
    const glm::vec4 highDynamicRange10GlobeWhite = hdrDisplay::sampleDownloadedR10G10B10A2(
        globeHighDynamicRange10WhiteBytes, globeHighDynamicRange10RowPixels, widthPixels / 2U, middleRow);

    const double expectedLinearMiddleGray = std::pow((0.5 + 0.055) / 1.055, 2.4);
    const double expectedPerceptualQuantizerMiddleGray200 =
        encodeNitsToPqSt2084Reference(200.0 * expectedLinearMiddleGray);
    const double expectedPerceptualQuantizerWhite200 = encodeNitsToPqSt2084Reference(200.0);
    constexpr double twoTenBitSteps = 2.0 / 1023.0;

    const bool standardDynamicRangeBitConsistent =
        std::abs(standardDynamicRangeFlatMiddleGray.r - 0.5f) <= (1.0f / 255.0f) &&
        std::abs(standardDynamicRangeFlatWhite.r - 1.0f) <= (1.0f / 255.0f);
    const bool extendedDynamicRangeLinearExact =
        std::abs(extendedDynamicRangeFlatMiddleGray.r - expectedLinearMiddleGray) < 0.003 &&
        std::abs(extendedDynamicRangeFlatWhite.r - 1.0f) < 0.003 &&
        std::abs(extendedDynamicRangeGlobeMiddleGray.r - expectedLinearMiddleGray) < 0.003;
    const bool highDynamicRange10PerceptualQuantizerExact =
        std::abs(highDynamicRange10FlatMiddleGray.r - expectedPerceptualQuantizerMiddleGray200) <= twoTenBitSteps &&
        std::abs(highDynamicRange10FlatWhite.r - expectedPerceptualQuantizerWhite200) <= twoTenBitSteps &&
        std::abs(highDynamicRange10GlobeWhite.r - expectedPerceptualQuantizerWhite200) <= twoTenBitSteps &&
        highDynamicRange10FlatWhite.r < 0.65f && highDynamicRange10GlobeWhite.r < 0.65f;

    const bool passed = standardDynamicRangeBitConsistent && extendedDynamicRangeLinearExact &&
                        highDynamicRange10PerceptualQuantizerExact;
    std::printf("[hdr-display-test] thermal-globe-non-filmic sdr=(%.3f,%.3f) edrFlat=(%.4f,%.4f) edrGlobe=%.4f "
                "hdr10Flat=(%.4f,%.4f) hdr10Globe=%.4f expectedPq200=%.4f -> %s\n",
                standardDynamicRangeFlatMiddleGray.r, standardDynamicRangeFlatWhite.r,
                extendedDynamicRangeFlatMiddleGray.r, extendedDynamicRangeFlatWhite.r,
                extendedDynamicRangeGlobeMiddleGray.r, highDynamicRange10FlatMiddleGray.r,
                highDynamicRange10FlatWhite.r, highDynamicRange10GlobeWhite.r, expectedPerceptualQuantizerWhite200,
                passed ? "PASS" : "FAIL");
    return passed;
}

[[nodiscard]] bool verifyHdrPartialViewportBackdropClearAndSwapchainFallback(GraphicsDevice& graphicsDevice,
                                                                             FilmicPostProcess& postProcess) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 64U;
    constexpr SDL_Rect leftHalfViewport{0, 0, 128, 64};

    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    OffscreenColorTarget edrTarget;
    OffscreenColorTarget hdr10Target;
    SDL_GPUTexture* edrTexture =
        edrTarget.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, widthPixels, heightPixels);
    SDL_GPUTexture* hdr10Texture =
        hdr10Target.prepare(gpuDevice, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, widthPixels, heightPixels);
    if (sceneTexture == nullptr || edrTexture == nullptr || hdr10Texture == nullptr) {
        return false;
    }

    const std::vector<glm::vec4> blackScene(static_cast<std::size_t>(widthPixels) * heightPixels,
                                            {0.0f, 0.0f, 0.0f, 1.0f});
    if (!hdrDisplay::uploadRgba16FloatTexture(gpuDevice, sceneTexture, widthPixels, heightPixels, blackScene)) {
        return false;
    }

    const auto resolvePartialTarget = [&](SDL_GPUTexture* targetTexture, SDL_GPUTextureFormat targetFormat,
                                          const SwapchainColorSpaceConfiguration& displayOverride,
                                          std::uint32_t bytesPerPixel, std::uint32_t& alignedRowPixelsOut,
                                          std::vector<std::uint8_t>& rawBytesOut) -> bool {
        FilmicPostProcessParameters parameters{};
        parameters.bloomIntensity = 0.0f;
        parameters.veilingGlareIntensity = 0.0f;
        parameters.autoExposureEnabled = false;
        parameters.manualExposureScale = 1.0f;
        parameters.blueNoiseDitherEnabled = false;
        parameters.displayOutputOverride = displayOverride;
        SDL_GPUCommandBuffer* commands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        const bool recorded = commands != nullptr && postProcess.applyAndResolve(commands, targetTexture, targetFormat,
                                                                                 leftHalfViewport, parameters);
        const bool submitted = recorded && SDL_SubmitGPUCommandBuffer(commands);
        postProcess.finishSubmission(submitted);
        if (!recorded && commands != nullptr) {
            SDL_CancelGPUCommandBuffer(commands);
        }
        return submitted && hdrDisplay::downloadTextureBytes(gpuDevice, targetTexture, widthPixels, heightPixels,
                                                             bytesPerPixel, alignedRowPixelsOut, rawBytesOut);
    };

    const SwapchainColorSpaceConfiguration extendedDynamicRangeConfiguration{
        .preference = HighDynamicRangePreference::Automatic,
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
        .activeOutputMode = DisplayOutputMode::AppleExtendedDynamicRange,
        .displayHdrHeadroom = 6.0f,
        .sdrPaperWhiteNits = 200.0f,
        .displayPeakLuminanceNits = 1200.0f,
        .displayHdrCapable = true,
    };
    const SwapchainColorSpaceConfiguration highDynamicRange10Configuration{
        .preference = HighDynamicRangePreference::Automatic,
        .swapchainComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084,
        .swapchainTextureFormat = SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM,
        .activeOutputMode = DisplayOutputMode::Hdr10PqRec2020,
        .displayHdrHeadroom = 5.0f,
        .sdrPaperWhiteNits = 200.0f,
        .displayPeakLuminanceNits = 1000.0f,
        .displayHdrCapable = true,
    };

    std::uint32_t extendedDynamicRangeRowPixels = 0U;
    std::uint32_t highDynamicRange10RowPixels = 0U;
    std::vector<std::uint8_t> extendedDynamicRangeBytes;
    std::vector<std::uint8_t> highDynamicRange10Bytes;
    if (!resolvePartialTarget(edrTexture, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, extendedDynamicRangeConfiguration,
                              8U, extendedDynamicRangeRowPixels, extendedDynamicRangeBytes) ||
        !resolvePartialTarget(hdr10Texture, SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM, highDynamicRange10Configuration,
                              4U, highDynamicRange10RowPixels, highDynamicRange10Bytes)) {
        return false;
    }

    constexpr SDL_FColor filmicBackdropStandardRgb{0.010f, 0.012f, 0.018f, 1.0f};
    const SDL_FColor expectedExtendedDynamicRangeClear = resolveBackdropClearColorForDisplayOutput(
        filmicBackdropStandardRgb, DisplayOutputMode::AppleExtendedDynamicRange, 200.0f);
    const SDL_FColor expectedHighDynamicRange10Clear =
        resolveBackdropClearColorForDisplayOutput(filmicBackdropStandardRgb, DisplayOutputMode::Hdr10PqRec2020, 200.0f);
    const glm::vec4 measuredExtendedDynamicRangeBorder =
        hdrDisplay::sampleDownloadedRgba16Float(extendedDynamicRangeBytes, extendedDynamicRangeRowPixels, 200U, 32U);
    const glm::vec4 measuredHighDynamicRange10Border =
        hdrDisplay::sampleDownloadedR10G10B10A2(highDynamicRange10Bytes, highDynamicRange10RowPixels, 200U, 32U);
    const bool extendedDynamicRangeClearMatches =
        std::abs(measuredExtendedDynamicRangeBorder.r - expectedExtendedDynamicRangeClear.r) < 1.0e-4f &&
        std::abs(measuredExtendedDynamicRangeBorder.g - expectedExtendedDynamicRangeClear.g) < 1.0e-4f &&
        std::abs(measuredExtendedDynamicRangeBorder.b - expectedExtendedDynamicRangeClear.b) < 1.0e-4f;
    const bool highDynamicRange10ClearMatches =
        std::abs(measuredHighDynamicRange10Border.r - expectedHighDynamicRange10Clear.r) <= (2.0f / 1023.0f) &&
        std::abs(measuredHighDynamicRange10Border.g - expectedHighDynamicRange10Clear.g) <= (2.0f / 1023.0f) &&
        std::abs(measuredHighDynamicRange10Border.b - expectedHighDynamicRange10Clear.b) <= (2.0f / 1023.0f);

    // Real GraphicsDevice check: rejecting HDR composition via SDL_SetGPUSwapchainParameters stops retrying on
    // subsequent frames until refreshDisplayColorSpace() re-queries capabilities.
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> hiddenWindow(
        SDL_CreateWindow("DeRivean Swapchain Fallback Test", 256, 128, SDL_WINDOW_HIDDEN), SDL_DestroyWindow);
    bool deviceFallbackClean = false;
    if (hiddenWindow) {
        GraphicsDevice fallbackDevice;
        if (fallbackDevice.initialize(hiddenWindow.get(), true)) {
            static std::uint32_t rejectCallbackCalls = 0U;
            rejectCallbackCalls = 0U;
            const auto rejectingHighDynamicRangeSetter = [](SDL_GPUDevice* activeDevice, SDL_Window* activeWindow,
                                                            SDL_GPUSwapchainComposition composition,
                                                            SDL_GPUPresentMode presentMode) -> bool {
                ++rejectCallbackCalls;
                if (composition != SDL_GPU_SWAPCHAINCOMPOSITION_SDR) {
                    return false;
                }
                return SDL_SetGPUSwapchainParameters(activeDevice, activeWindow, composition, presentMode);
            };
            const SwapchainColorSpaceCapabilities initialCapabilities =
                fallbackDevice.swapchainColorSpaceCapabilities();
            const bool firstApplied = fallbackDevice.configureSwapchainColorSpace(
                HighDynamicRangePreference::Automatic, true, rejectingHighDynamicRangeSetter);
            const std::uint32_t callsAfterFirstFrame = rejectCallbackCalls;
            const SwapchainColorSpaceCapabilities postRejectCapabilities =
                fallbackDevice.swapchainColorSpaceCapabilities();
            bool subsequentFramesApplied = true;
            for (int frameIndex = 0; frameIndex < 4; ++frameIndex) {
                subsequentFramesApplied &= fallbackDevice.configureSwapchainColorSpace(
                    HighDynamicRangePreference::Automatic, true, rejectingHighDynamicRangeSetter);
            }
            const bool stoppedRetrying = (rejectCallbackCalls == callsAfterFirstFrame);
            const bool hdrFlagsClearedIfAttempted =
                (callsAfterFirstFrame == 0U) ||
                (!postRejectCapabilities.supportsHdrExtendedLinear && !postRejectCapabilities.supportsHdr10St2084);
            static_cast<void>(fallbackDevice.refreshDisplayColorSpace());
            const SwapchainColorSpaceCapabilities refreshedCapabilities =
                fallbackDevice.swapchainColorSpaceCapabilities();
            const bool refreshedCapabilitiesRestored =
                refreshedCapabilities.supportsHdrExtendedLinear == initialCapabilities.supportsHdrExtendedLinear &&
                refreshedCapabilities.supportsHdr10St2084 == initialCapabilities.supportsHdr10St2084;
            fallbackDevice.shutdown();
            deviceFallbackClean = firstApplied && subsequentFramesApplied && stoppedRetrying &&
                                  hdrFlagsClearedIfAttempted && refreshedCapabilitiesRestored;
        }
    }

    const bool passed = extendedDynamicRangeClearMatches && highDynamicRange10ClearMatches && deviceFallbackClean;
    std::printf("[hdr-display-test] partial-backdrop-clear+fallback edrBorder=(%.5f,%.5f,%.5f) "
                "hdr10Border=(%.4f,%.4f,%.4f) deviceFallback=%d -> %s\n",
                measuredExtendedDynamicRangeBorder.r, measuredExtendedDynamicRangeBorder.g,
                measuredExtendedDynamicRangeBorder.b, measuredHighDynamicRange10Border.r,
                measuredHighDynamicRange10Border.g, measuredHighDynamicRange10Border.b, deviceFallbackClean ? 1 : 0,
                passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyHdrDisplayOutputGpu(render::device::GraphicsDevice& graphicsDevice) {
    const bool unitPassed = hdrDisplay::verifySwapchainColorSpaceNegotiationUnitContracts();
    render::filmicPostProcess::FilmicPostProcess postProcess;
    if (!postProcess.initialize(graphicsDevice)) {
        std::fprintf(stderr, "[hdr-display-test] Failed initializing FilmicPostProcess.\n");
        return false;
    }
    const bool appleEdrPassed = verifyAppleEdrRgba16FloatGpuOutput(graphicsDevice, postProcess);
    const bool hdr10PqPassed = verifyHdr10PqSt2084Rec2020GpuOutput(graphicsDevice, postProcess);
    const bool partialBackdropAndFallbackPassed =
        verifyHdrPartialViewportBackdropClearAndSwapchainFallback(graphicsDevice, postProcess);
    postProcess.release();
    const bool interfacePaperWhitePassed = verifyInterfaceOverlayHdrPaperWhite(graphicsDevice);
    const bool swapchainUiMcpPassed = verifyValidatedSwapchainUiAndMcpIntegration();
    const bool surfaceRuntimeSwitchPassed = verifyPlanetSurfaceRuntimeSwapchainFormatSwitch();
    const bool thermalGlobeNonFilmicPassed = verifyThermalGlobeNonFilmicDisplayOutputEncoding(graphicsDevice);
    return unitPassed && appleEdrPassed && hdr10PqPassed && partialBackdropAndFallbackPassed &&
           interfacePaperWhitePassed && swapchainUiMcpPassed && surfaceRuntimeSwitchPassed &&
           thermalGlobeNonFilmicPassed;
}

} // namespace derivean::application::test
