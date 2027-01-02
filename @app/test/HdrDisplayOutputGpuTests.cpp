// Cohesive GPU contract suite (498 lines) for Issue #858 (Native HDR10 ST.2084 Rec.2020 & Apple EDR RGBA16F output,
// public SDL 3.4.22 swapchain negotiation, SDR paper-white UI compositing, Pause Menu / F3 HUD / MCP exposure, and
// zero Metal validation errors).
#include "GpuContractTests.hpp"

#include "HdrDisplayOutputHelpers.hpp"
#include "desktop/schema/DesktopScene.hpp"
#include "device/service/OffscreenColorTarget.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "interface-backend/service/InterfaceRenderBackend.hpp"
#include "mcp/fn/DescribePlanet.hpp"
#include "mcp/fn/PlanetViewTools.hpp"
#include "mcp/schema/McpTools.hpp"
#include "ui/DesktopUiTestHelpers.hpp"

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
    const auto rgb24Fallback = hdr10Target.downloadRgb24();
    const bool pngReadbackValid = static_cast<bool>(rgb24Fallback) && rgb24Fallback->format == SDL_PIXELFORMAT_RGB24;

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
    postProcess.release();
    const bool interfacePaperWhitePassed = verifyInterfaceOverlayHdrPaperWhite(graphicsDevice);
    const bool swapchainUiMcpPassed = verifyValidatedSwapchainUiAndMcpIntegration();
    return unitPassed && appleEdrPassed && hdr10PqPassed && interfacePaperWhitePassed && swapchainUiMcpPassed;
}

} // namespace derivean::application::test
