// Cohesion note (1339 lines): comprehensive headless GPU contract verification suite for Issues #706 + #731 + #860
// covering embedded shader registration, 256-bin GPU luminance histogram + percentile trimming + asymmetric temporal
// eye adaptation, AgX 32^3 lookup monotonicity/hue stability, Dual-Kawase bloom + physical veiling glare + Karis
// firefly suppression, partial-viewport bloom isolation + NaN/Inf tap resilience, spatiotemporal Triangular-PDF
// blue-noise anti-banding dithering, Reverse-Z Screen-Space Contact Shadows + Bent Normals, and < 1.0 ms GPU timing.
#include "GpuContractTests.hpp"

#include "camera/fn/CameraOperations.hpp"
#include "contact-shadows/service/ContactShadowsRenderer.hpp"
#include "device/service/GraphicsDevice.hpp"
#include "filmic-post-process/service/FilmicPostProcess.hpp"
#include "planet-tour-verifier/fn/DownloadHighDynamicRangeTexture.hpp"
#include "resource/fn/EmbeddedResources.hpp"
#include "runner/fn/ReadGpuImage.hpp"
#include "string-identifier/fn/StringIdentifierOperations.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"
#include "visibility-buffer/fn/BuildVisibilityCameraFrameUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <glm/geometric.hpp>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/vec3.hpp>
#include <memory>
#include <numbers>
#include <vector>

namespace derivean::application::test {
namespace {

using namespace render::filmicPostProcess;
using namespace render::contactShadows;

struct RgbSample {
    double red = 0.0;
    double green = 0.0;
    double blue = 0.0;
    double luminance = 0.0;
};

[[nodiscard]] RgbSample sampleSurfaceRgbBox(const SDL_Surface& surface, int centerX, int centerY,
                                            int halfExtent) noexcept {
    double sumRed = 0.0;
    double sumGreen = 0.0;
    double sumBlue = 0.0;
    std::size_t count = 0U;
    const int minimumColumn = std::max(0, centerX - halfExtent);
    const int maximumColumn = std::min(surface.w - 1, centerX + halfExtent);
    const int minimumRow = std::max(0, centerY - halfExtent);
    const int maximumRow = std::min(surface.h - 1, centerY + halfExtent);
    for (int row = minimumRow; row <= maximumRow; ++row) {
        const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        for (int column = minimumColumn; column <= maximumColumn; ++column) {
            sumRed += static_cast<double>(rowPixels[column * 3 + 0]);
            sumGreen += static_cast<double>(rowPixels[column * 3 + 1]);
            sumBlue += static_cast<double>(rowPixels[column * 3 + 2]);
            ++count;
        }
    }
    if (count == 0U) {
        return {};
    }
    const double inverseCount = 1.0 / static_cast<double>(count);
    const double red = sumRed * inverseCount;
    const double green = sumGreen * inverseCount;
    const double blue = sumBlue * inverseCount;
    return {red, green, blue, 0.2126 * red + 0.7152 * green + 0.0722 * blue};
}

[[nodiscard]] bool uploadRawRgba16HalfWordsTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* targetTexture,
                                                   std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                   const std::vector<std::uint16_t>& halfWords) {
    const std::uint32_t byteSize = widthPixels * heightPixels * 8U;
    if (halfWords.size() != static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels) * 4U) {
        return false;
    }
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    void* mappedHalfs = SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true);
    if (mappedHalfs == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    std::memcpy(mappedHalfs, halfWords.data(), byteSize);
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);

    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo sourceTransferInformation{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    const SDL_GPUTextureRegion destinationRegion{
        .texture = targetTexture,
        .w = widthPixels,
        .h = heightPixels,
        .d = 1U,
    };
    SDL_UploadToGPUTexture(copyPass, &sourceTransferInformation, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return submitted;
}

[[nodiscard]] bool uploadRgba16FloatSceneTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* targetTexture,
                                                 std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                 const std::vector<glm::vec4>& linearPixels) {
    std::vector<std::uint16_t> encodedHalfWords(linearPixels.size() * 4U);
    for (std::size_t pixelIndex = 0U; pixelIndex < linearPixels.size(); ++pixelIndex) {
        const glm::vec4& pixel = linearPixels[pixelIndex];
        encodedHalfWords[pixelIndex * 4U + 0U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.x);
        encodedHalfWords[pixelIndex * 4U + 1U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.y);
        encodedHalfWords[pixelIndex * 4U + 2U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.z);
        encodedHalfWords[pixelIndex * 4U + 3U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.w);
    }
    return uploadRawRgba16HalfWordsTexture(gpuDevice, targetTexture, widthPixels, heightPixels, encodedHalfWords);
}

[[nodiscard]] bool verifyEmbeddedFilmicShadersContract() {
    constexpr std::array<const char*, 8U> expectedShaders{
        "shader/filmic-post-process/FullscreenTriangle.vert",
        "shader/filmic-post-process/BuildLuminanceHistogram.comp",
        "shader/filmic-post-process/ResolveEyeAdaptation.comp",
        "shader/filmic-post-process/BakeAgxDisplayLookup.comp",
        "shader/filmic-post-process/DualKawaseDownsample.comp",
        "shader/filmic-post-process/DualKawaseUpsample.frag",
        "shader/filmic-post-process/FilmicComposite.frag",
        "shader/contact-shadows/ComputeContactShadowsAndBentNormals.comp",
    };
    for (const char* resourceKey : expectedShaders) {
        if (render::findEmbeddedRenderResource(resourceKey).isEmpty()) {
            std::fprintf(stderr, "[filmic-post-process] Missing embedded shader: %s\n", resourceKey);
            return false;
        }
    }
    return true;
}

[[nodiscard]] bool verifyHistogramAndAsymmetricAdaptation(render::device::GraphicsDevice& graphicsDevice,
                                                          FilmicPostProcess& postProcess) {
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 144U;
    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    if (sceneTexture == nullptr) {
        return false;
    }

    const auto runPostProcessStep = [&](const std::vector<glm::vec4>& pixels,
                                        const FilmicPostProcessParameters& parameters,
                                        EyeAdaptationStateRecord& stateOut) -> bool {
        if (!uploadRgba16FloatSceneTexture(graphicsDevice.deviceHandle(), sceneTexture, widthPixels, heightPixels,
                                           pixels)) {
            return false;
        }
        auto image =
            readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                                std::nullopt, parameters);
                         });
        return static_cast<bool>(image) && postProcess.downloadEyeAdaptationState(stateOut);
    };

    const std::vector<glm::vec4> darkCavePixels(static_cast<std::size_t>(widthPixels) * heightPixels,
                                                {0.02f, 0.025f, 0.03f, 1.0f});
    std::vector<glm::vec4> sunlitGlacierWithSunSpike(static_cast<std::size_t>(widthPixels) * heightPixels,
                                                     {2.4f, 2.5f, 2.6f, 1.0f});
    // Inject a 2% extreme solar/magma spike (500.0) that must be trimmed by the top-5% histogram percentile.
    const std::size_t spikePixelCount = (sunlitGlacierWithSunSpike.size() * 2U) / 100U;
    for (std::size_t index = 0U; index < spikePixelCount; ++index) {
        sunlitGlacierWithSunSpike[index] = {500.0f, 480.0f, 460.0f, 1.0f};
    }

    FilmicPostProcessParameters snapParameters{};
    snapParameters.autoExposureEnabled = true;
    snapParameters.snapExposureImmediately = true;
    snapParameters.minimumExposureScale = 0.05f;
    snapParameters.maximumExposureScale = 4.0f;

    EyeAdaptationStateRecord darkState{};
    EyeAdaptationStateRecord brightState{};
    if (!runPostProcessStep(darkCavePixels, snapParameters, darkState) ||
        !runPostProcessStep(sunlitGlacierWithSunSpike, snapParameters, brightState)) {
        return false;
    }

    const bool darkAndBrightDistinct =
        std::isfinite(darkState.adaptedExposureScale) && std::isfinite(brightState.adaptedExposureScale) &&
        darkState.adaptedExposureScale > 3.5f && brightState.adaptedExposureScale < 0.12f &&
        brightState.filteredMeanLuminance > 1.8f && brightState.filteredMeanLuminance < 3.4f;

    // Measure asymmetric temporal adaptation rates over identical 0.25 s step:
    // dark->light (glare recovery, tau=0.45 s) must adapt significantly faster than light->dark (tau=1.65 s).
    FilmicPostProcessParameters stepParameters = snapParameters;
    stepParameters.snapExposureImmediately = false;
    stepParameters.frameDeltaSeconds = 0.25f;

    EyeAdaptationStateRecord afterDarkToLightStep{};
    EyeAdaptationStateRecord afterLightToDarkStep{};
    if (!runPostProcessStep(darkCavePixels, snapParameters, darkState) ||
        !runPostProcessStep(sunlitGlacierWithSunSpike, stepParameters, afterDarkToLightStep) ||
        !runPostProcessStep(sunlitGlacierWithSunSpike, snapParameters, brightState) ||
        !runPostProcessStep(darkCavePixels, stepParameters, afterLightToDarkStep)) {
        return false;
    }

    const double totalLogSpan = std::abs(std::log2(darkState.adaptedExposureScale / brightState.adaptedExposureScale));
    const double progressDarkToLight =
        std::abs(std::log2(afterDarkToLightStep.adaptedExposureScale / darkState.adaptedExposureScale)) / totalLogSpan;
    const double progressLightToDark =
        std::abs(std::log2(afterLightToDarkStep.adaptedExposureScale / brightState.adaptedExposureScale)) /
        totalLogSpan;
    const double expectedDarkToLight = 1.0 - std::exp(-0.25 / defaultDarkToLightAdaptationTimeConstantSeconds);
    const double expectedLightToDark = 1.0 - std::exp(-0.25 / defaultLightToDarkAdaptationTimeConstantSeconds);
    const bool asymmetricRatesValid = progressDarkToLight > progressLightToDark * 2.2 &&
                                      std::abs(progressDarkToLight - expectedDarkToLight) < 0.035 &&
                                      std::abs(progressLightToDark - expectedLightToDark) < 0.035;

    std::printf("[filmic-post-process] histogram darkExp=%.3f brightExp=%.3f brightMeanLum=%.3f | "
                "darkToLight=%.3f (exp=%.3f) lightToDark=%.3f (exp=%.3f)\n",
                darkState.adaptedExposureScale, brightState.adaptedExposureScale, brightState.filteredMeanLuminance,
                progressDarkToLight, expectedDarkToLight, progressLightToDark, expectedLightToDark);
    return darkAndBrightDistinct && asymmetricRatesValid;
}

[[nodiscard]] bool verifyAgxBloomAndVeilingGlare(render::device::GraphicsDevice& graphicsDevice,
                                                 FilmicPostProcess& postProcess) {
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    if (sceneTexture == nullptr) {
        return false;
    }

    // 1. Matte below-threshold scene must emit 0.0 bloom energy and 0 NaN/Inf.
    const std::vector<glm::vec4> matteRockPixels(static_cast<std::size_t>(widthPixels) * heightPixels,
                                                 {0.42f, 0.38f, 0.32f, 1.0f});
    if (!uploadRgba16FloatSceneTexture(graphicsDevice.deviceHandle(), sceneTexture, widthPixels, heightPixels,
                                       matteRockPixels)) {
        return false;
    }
    FilmicPostProcessParameters fixedParameters{};
    fixedParameters.autoExposureEnabled = false;
    fixedParameters.manualExposureScale = 1.0f;
    const auto matteImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, fixedParameters);
                     });
    const auto matteBloomAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), postProcess.bloomMipTexture(0U), postProcess.bloomMipFormat(),
        postProcess.bloomMipWidthPixels(0U), postProcess.bloomMipHeightPixels(0U), "MatteBloomMip0");
    const bool matteZeroBloom = static_cast<bool>(matteImage) && matteBloomAudit.isZeroNotANumberAndInfinity() &&
                                matteBloomAudit.maximumFiniteRadiance < 1.0e-4;

    // 2. AgX swatches: 5 neutral greys (top row) + 4 incandescent orange-red intensities (bottom row).
    std::vector<glm::vec4> agxSwatches(static_cast<std::size_t>(widthPixels) * heightPixels, {0.0f, 0.0f, 0.0f, 1.0f});
    constexpr std::array<float, 5U> neutralLevels{0.02f, 0.18f, 1.0f, 4.0f, 24.0f};
    constexpr std::array<float, 4U> moltenScales{1.5f, 6.0f, 20.0f, 80.0f};
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            if (row < heightPixels / 2U) {
                const std::size_t band = std::min<std::size_t>((column * neutralLevels.size()) / widthPixels, 4U);
                const float value = neutralLevels[band];
                agxSwatches[static_cast<std::size_t>(row) * widthPixels + column] = {value, value, value, 1.0f};
            } else {
                const std::size_t band = std::min<std::size_t>((column * moltenScales.size()) / widthPixels, 3U);
                const float scale = moltenScales[band];
                agxSwatches[static_cast<std::size_t>(row) * widthPixels + column] = {scale * 1.0f, scale * 0.18f,
                                                                                     scale * 0.01f, 1.0f};
            }
        }
    }
    FilmicPostProcessParameters agxOnlyParameters = fixedParameters;
    agxOnlyParameters.bloomIntensity = 0.0f;
    agxOnlyParameters.veilingGlareIntensity = 0.0f;
    if (!uploadRgba16FloatSceneTexture(graphicsDevice.deviceHandle(), sceneTexture, widthPixels, heightPixels,
                                       agxSwatches)) {
        return false;
    }
    const auto agxPunchyImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, agxOnlyParameters);
                     });
    agxOnlyParameters.lookPreset = AgxLookPreset::Neutral;
    const auto agxNeutralImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, agxOnlyParameters);
                     });
    if (!agxPunchyImage || !agxNeutralImage) {
        return false;
    }

    bool agxMonotonicAndNeutral = true;
    double previousLuminance = -1.0;
    for (std::size_t band = 0U; band < neutralLevels.size(); ++band) {
        const int centerX = static_cast<int>((band * widthPixels) / neutralLevels.size() + widthPixels / 10U);
        const RgbSample swatch = sampleSurfaceRgbBox(*agxPunchyImage, centerX, 50, 4);
        agxMonotonicAndNeutral &= (swatch.luminance > previousLuminance + 8.0) &&
                                  (std::abs(swatch.red - swatch.green) < 3.0) &&
                                  (std::abs(swatch.green - swatch.blue) < 3.0);
        previousLuminance = swatch.luminance;
    }
    const RgbSample moltenLow = sampleSurfaceRgbBox(*agxPunchyImage, 40, 150, 4);
    const RgbSample moltenHigh = sampleSurfaceRgbBox(*agxPunchyImage, 280, 150, 4);
    const RgbSample moltenNeutralLow = sampleSurfaceRgbBox(*agxNeutralImage, 40, 150, 4);
    const double lowSaturation = (moltenLow.red - moltenLow.blue) / std::max(moltenLow.red, 1.0);
    const double highSaturation = (moltenHigh.red - moltenHigh.blue) / std::max(moltenHigh.red, 1.0);
    const bool agxHueStableAndDesaturating =
        moltenLow.red > moltenLow.green && moltenLow.green > moltenLow.blue && moltenHigh.red >= moltenHigh.green &&
        moltenHigh.green >= moltenHigh.blue && moltenHigh.blue > moltenLow.blue + 80.0 &&
        highSaturation < lowSaturation && std::abs(moltenLow.green - moltenNeutralLow.green) > 2.0;

    // 3. Dual-Kawase bloom + physical veiling glare halo around HDR peak + single-pixel Karis firefly suppression.
    std::vector<glm::vec4> hdrDiscPixels(static_cast<std::size_t>(widthPixels) * heightPixels,
                                         {0.03f, 0.03f, 0.04f, 1.0f});
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const float deltaX = static_cast<float>(column) - 160.0f;
            const float deltaY = static_cast<float>(row) - 100.0f;
            if (deltaX * deltaX + deltaY * deltaY <= 14.0f * 14.0f) {
                hdrDiscPixels[static_cast<std::size_t>(row) * widthPixels + column] = {36.0f, 14.0f, 3.0f, 1.0f};
            }
        }
    }
    if (!uploadRgba16FloatSceneTexture(graphicsDevice.deviceHandle(), sceneTexture, widthPixels, heightPixels,
                                       hdrDiscPixels)) {
        return false;
    }
    FilmicPostProcessParameters bloomAndGlareParameters = fixedParameters;
    bloomAndGlareParameters.bloomIntensity = defaultDualKawaseBloomIntensity;
    bloomAndGlareParameters.veilingGlareIntensity = defaultPhysicalVeilingGlareIntensity;
    const auto withGlareImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, bloomAndGlareParameters);
                     });
    FilmicPostProcessParameters bloomOnlyParameters = bloomAndGlareParameters;
    bloomOnlyParameters.veilingGlareIntensity = 0.0f;
    const auto withoutGlareImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, bloomOnlyParameters);
                     });
    const auto discSceneAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), postProcess.hdrSceneTexture(), postProcess.hdrSceneFormat(),
        postProcess.hdrSceneWidthPixels(), postProcess.hdrSceneHeightPixels(), "DiscSceneHDR");
    const auto discBloomAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        graphicsDevice.deviceHandle(), postProcess.bloomMipTexture(0U), postProcess.bloomMipFormat(),
        postProcess.bloomMipWidthPixels(0U), postProcess.bloomMipHeightPixels(0U), "DiscBloomMip0");
    if (!withGlareImage || !withoutGlareImage) {
        return false;
    }
    const RgbSample nearBloomHalo = sampleSurfaceRgbBox(*withGlareImage, 184, 100, 2);
    const RgbSample farVeilingWithGlare = sampleSurfaceRgbBox(*withGlareImage, 232, 100, 4);
    const RgbSample farVeilingWithoutGlare = sampleSurfaceRgbBox(*withoutGlareImage, 232, 100, 4);
    const RgbSample cornerBackground = sampleSurfaceRgbBox(*withGlareImage, 12, 12, 2);
    const bool haloAndGlareValid = discSceneAudit.isZeroNotANumberAndInfinity() &&
                                   discBloomAudit.isZeroNotANumberAndInfinity() &&
                                   nearBloomHalo.luminance > cornerBackground.luminance + 25.0 &&
                                   farVeilingWithGlare.luminance > farVeilingWithoutGlare.luminance + 1.5;

    // 4. Isolated 1x1 sub-pixel firefly (2000.0) must stay bounded under Karis average without screen-wide washout.
    std::vector<glm::vec4> fireflyPixels(static_cast<std::size_t>(widthPixels) * heightPixels,
                                         {0.02f, 0.02f, 0.02f, 1.0f});
    fireflyPixels[static_cast<std::size_t>(100U) * widthPixels + 160U] = {2000.0f, 2000.0f, 2000.0f, 1.0f};
    if (!uploadRgba16FloatSceneTexture(graphicsDevice.deviceHandle(), sceneTexture, widthPixels, heightPixels,
                                       fireflyPixels)) {
        return false;
    }
    const auto fireflyImage =
        readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                     [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                         return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                            std::nullopt, bloomAndGlareParameters);
                     });
    const RgbSample fireflySurround = fireflyImage ? sampleSurfaceRgbBox(*fireflyImage, 174, 100, 3) : RgbSample{};
    const bool fireflyBounded = static_cast<bool>(fireflyImage) && fireflySurround.luminance < 85.0;

    std::printf("[filmic-post-process] agx+bloom matteZero=%d agxMono=%d agxHue=%d nearHalo=%.1f "
                "veilWith=%.1f veilWithout=%.1f fireflySurround=%.1f\n",
                matteZeroBloom ? 1 : 0, agxMonotonicAndNeutral ? 1 : 0, agxHueStableAndDesaturating ? 1 : 0,
                nearBloomHalo.luminance, farVeilingWithGlare.luminance, farVeilingWithoutGlare.luminance,
                fireflySurround.luminance);
    return matteZeroBloom && agxMonotonicAndNeutral && agxHueStableAndDesaturating && haloAndGlareValid &&
           fireflyBounded;
}

[[nodiscard]] std::uint32_t packOctahedralSnorm16Cpu(const glm::vec3& unitNormal) noexcept {
    const float sum = std::abs(unitNormal.x) + std::abs(unitNormal.y) + std::abs(unitNormal.z);
    const glm::vec3 projected = sum > 1.0e-7f ? (unitNormal / sum) : glm::vec3{0.0f, 1.0f, 0.0f};
    glm::vec2 octahedral{projected.x, projected.z};
    if (projected.y < 0.0f) {
        octahedral = {(1.0f - std::abs(octahedral.y)) * (octahedral.x >= 0.0f ? 1.0f : -1.0f),
                      (1.0f - std::abs(octahedral.x)) * (octahedral.y >= 0.0f ? 1.0f : -1.0f)};
    }
    const auto quantizedX = static_cast<std::int32_t>(std::lround(std::clamp(octahedral.x, -1.0f, 1.0f) * 32767.0f));
    const auto quantizedY = static_cast<std::int32_t>(std::lround(std::clamp(octahedral.y, -1.0f, 1.0f) * 32767.0f));
    return (static_cast<std::uint32_t>(quantizedX) & 0xFFFFU) |
           ((static_cast<std::uint32_t>(quantizedY) & 0xFFFFU) << 16U);
}

[[nodiscard]] glm::vec3 decodeOctahedralUnorm8Cpu(std::uint8_t redByte, std::uint8_t greenByte) noexcept {
    const float octahedralX = (static_cast<float>(redByte) / 255.0f) * 2.0f - 1.0f;
    const float octahedralY = (static_cast<float>(greenByte) / 255.0f) * 2.0f - 1.0f;
    glm::vec3 normal{octahedralX, 1.0f - std::abs(octahedralX) - std::abs(octahedralY), octahedralY};
    if (normal.y < 0.0f) {
        const float foldedX = (1.0f - std::abs(normal.z)) * (normal.x >= 0.0f ? 1.0f : -1.0f);
        const float foldedZ = (1.0f - std::abs(normal.x)) * (normal.z >= 0.0f ? 1.0f : -1.0f);
        normal.x = foldedX;
        normal.z = foldedZ;
    }
    return glm::normalize(normal);
}

[[nodiscard]] bool verifyContactShadowsAndBentNormals(render::device::GraphicsDevice& graphicsDevice,
                                                      ContactShadowsRenderer& contactShadowsRenderer,
                                                      double& contactShadowsMillisecondsOut) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    constexpr float nearPlaneMeters = 0.2f;
    constexpr float farPlaneMeters = 4000.0f;
    constexpr float verticalFieldOfViewRadians = 55.0f * std::numbers::pi_v<float> / 180.0f;
    const float aspectRatio = static_cast<float>(widthPixels) / static_cast<float>(heightPixels);

    // Camera elevated 3.0 m above a horizontal floor y = 0 looking forward-downward along +Z:
    // +X = right, +Y = up, +Z = forward. Sun sits in +X/+Y so a raised ridge at x in [+0.2, +1.0]
    // casts a sharp screen-space contact shadow onto the floor immediately left of it (x in [-0.25, +0.18])
    // and bends ambient normals left toward -X open sky.
    engine::surfaceExplorer::SurfaceExplorerView view{};
    view.look = glm::normalize(glm::dvec3{0.0, -0.78, 0.62});
    view.right = glm::normalize(glm::cross(view.look, glm::dvec3{0.0, 1.0, 0.0}));
    const glm::dvec3 viewUp = glm::cross(view.right, view.look);
    const glm::vec3 cameraOrigin{0.0f, 3.0f, 0.0f};

    const auto cameraFrame = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
        view, viewUp, verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters, widthPixels,
        heightPixels, std::nullopt);
    const glm::mat4 projection = engine::camera::computeReversedZProjectionMatrix(
        verticalFieldOfViewRadians, aspectRatio, nearPlaneMeters, farPlaneMeters);
    const glm::mat4 viewMatrix = glm::lookAt(glm::vec3{0.0f}, glm::vec3(view.look), glm::vec3(viewUp));
    const glm::mat4 viewProjection = projection * viewMatrix;

    const std::size_t pixelCount = static_cast<std::size_t>(widthPixels) * heightPixels;
    std::vector<std::uint32_t> depthBits(pixelCount, 0U);
    std::vector<std::uint32_t> resolvedSampleWords(pixelCount * 8U, 0U);
    const std::uint32_t packedUpNormal = packOctahedralSnorm16Cpu({0.0f, 1.0f, 0.0f});

    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const float normalizedDeviceX =
                ((static_cast<float>(column) + 0.5f) / static_cast<float>(widthPixels)) * 2.0f - 1.0f;
            const float normalizedDeviceY =
                1.0f - ((static_cast<float>(row) + 0.5f) / static_cast<float>(heightPixels)) * 2.0f;
            const glm::vec3 ray = glm::vec3(cameraFrame.viewLookAndNearPlaneMeters) +
                                  glm::vec3(cameraFrame.viewRightScaledAndFarPlaneMeters) * normalizedDeviceX +
                                  glm::vec3(cameraFrame.viewUpScaledAndReserved) * normalizedDeviceY;
            if (ray.y >= -1.0e-4f) {
                continue;
            }
            // Intersect with floor y = 0 and raised micro-ridge box y = 0.55 on x in [0.25, 1.15].
            float linearDepthMeters = -cameraOrigin.y / ray.y;
            const float ridgeLinearDepth = (0.55f - cameraOrigin.y) / ray.y;
            const glm::vec3 ridgeHit = cameraOrigin + ray * ridgeLinearDepth;
            if (ridgeLinearDepth > nearPlaneMeters && ridgeHit.x >= 0.25f && ridgeHit.x <= 1.15f &&
                ridgeHit.z >= 1.2f && ridgeHit.z <= 4.0f) {
                linearDepthMeters = ridgeLinearDepth;
            }
            if (linearDepthMeters <= nearPlaneMeters || linearDepthMeters >= farPlaneMeters) {
                continue;
            }
            const float deviceDepth = (nearPlaneMeters * (farPlaneMeters - linearDepthMeters)) /
                                      (linearDepthMeters * (farPlaneMeters - nearPlaneMeters));
            const std::size_t pixelIndex = static_cast<std::size_t>(row) * widthPixels + column;
            depthBits[pixelIndex] = std::bit_cast<std::uint32_t>(std::clamp(deviceDepth, 0.0f, 1.0f));
            resolvedSampleWords[pixelIndex * 8U + 0U] = packedUpNormal;
        }
    }

    const auto createAndUploadBuffer = [&](const void* data, std::uint32_t byteSize) -> SDL_GPUBuffer* {
        const SDL_GPUBufferCreateInfo bufferInformation{
            .usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ,
            .size = byteSize,
            .props = 0U,
        };
        SDL_GPUBuffer* buffer = SDL_CreateGPUBuffer(gpuDevice, &bufferInformation);
        const SDL_GPUTransferBufferCreateInfo transferInformation{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
            .size = byteSize,
            .props = 0U,
        };
        SDL_GPUTransferBuffer* transfer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
        if (buffer == nullptr || transfer == nullptr) {
            if (buffer != nullptr) {
                SDL_ReleaseGPUBuffer(gpuDevice, buffer);
            }
            if (transfer != nullptr) {
                SDL_ReleaseGPUTransferBuffer(gpuDevice, transfer);
            }
            return nullptr;
        }
        void* mapped = SDL_MapGPUTransferBuffer(gpuDevice, transfer, true);
        std::memcpy(mapped, data, byteSize);
        SDL_UnmapGPUTransferBuffer(gpuDevice, transfer);
        SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        const SDL_GPUTransferBufferLocation source{transfer, 0U};
        const SDL_GPUBufferRegion destination{buffer, 0U, byteSize};
        SDL_UploadToGPUBuffer(copyPass, &source, &destination, false);
        SDL_EndGPUCopyPass(copyPass);
        static_cast<void>(SDL_SubmitGPUCommandBuffer(commandBuffer));
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transfer);
        return buffer;
    };

    SDL_GPUBuffer* depthBuffer =
        createAndUploadBuffer(depthBits.data(), static_cast<std::uint32_t>(depthBits.size() * sizeof(std::uint32_t)));
    SDL_GPUBuffer* resolvedBuffer = createAndUploadBuffer(
        resolvedSampleWords.data(), static_cast<std::uint32_t>(resolvedSampleWords.size() * sizeof(std::uint32_t)));
    if (depthBuffer == nullptr || resolvedBuffer == nullptr) {
        if (depthBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
        }
        if (resolvedBuffer != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
        }
        return false;
    }

    const ContactShadowsUniforms contactUniforms{
        .viewProjection = viewProjection,
        .sunDirectionAndFadeEndMeters = {glm::normalize(glm::vec3{0.82f, 0.57f, 0.0f}),
                                         defaultContactShadowFadeEndMeters},
        .contactShadowParameters = {defaultContactShadowRayLengthScale, defaultContactShadowThicknessScale,
                                    defaultBentNormalWorldRadiusMeters, 3.0f},
        .radialUpAndSunHorizonFactor = {0.0f, 1.0f, 0.0f, 1.0f},
    };

    SDL_GPUCommandBuffer* dispatchCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
    bool passSucceeded = dispatchCommands != nullptr &&
                         contactShadowsRenderer.recordPassWithUniforms(dispatchCommands, depthBuffer, resolvedBuffer,
                                                                       cameraFrame, contactUniforms);
    if (passSucceeded) {
        passSucceeded = SDL_SubmitGPUCommandBuffer(dispatchCommands);
    } else if (dispatchCommands != nullptr) {
        SDL_CancelGPUCommandBuffer(dispatchCommands);
    }
    SDL_WaitForGPUIdle(gpuDevice);

    // Download the R8G8B8A8_UNORM contact-shadow + bent-normal output texture.
    bool geometryContractPassed = false;
    if (passSucceeded && contactShadowsRenderer.outputTexture() != nullptr) {
        const std::uint32_t downloadBytes = widthPixels * heightPixels * 4U;
        const SDL_GPUTransferBufferCreateInfo downloadInformation{
            .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
            .size = downloadBytes,
            .props = 0U,
        };
        SDL_GPUTransferBuffer* downloadBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &downloadInformation);
        if (downloadBuffer != nullptr) {
            SDL_GPUCommandBuffer* copyCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
            SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(copyCommands);
            const SDL_GPUTextureRegion sourceRegion{
                .texture = contactShadowsRenderer.outputTexture(),
                .w = widthPixels,
                .h = heightPixels,
                .d = 1U,
            };
            const SDL_GPUTextureTransferInfo destinationTransfer{
                .transfer_buffer = downloadBuffer,
                .offset = 0U,
                .pixels_per_row = widthPixels,
                .rows_per_layer = heightPixels,
            };
            SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
            SDL_EndGPUCopyPass(copyPass);
            SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(copyCommands);
            if (fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U)) {
                const auto* bytes =
                    static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, downloadBuffer, false));
                const auto projectPointToPixel = [&](const glm::vec3& worldPoint) -> glm::ivec2 {
                    const glm::vec4 clip = viewProjection * glm::vec4(worldPoint - cameraOrigin, 1.0f);
                    const glm::vec2 normalizedDevice = glm::vec2(clip.x, clip.y) / clip.w;
                    return {static_cast<int>((normalizedDevice.x * 0.5f + 0.5f) * static_cast<float>(widthPixels)),
                            static_cast<int>((0.5f - normalizedDevice.y * 0.5f) * static_cast<float>(heightPixels))};
                };
                const auto sampleContactRegion = [&](const glm::ivec2& center, int radius, double& shadowOut,
                                                     double& skyVisibilityOut, glm::vec3& bentNormalOut) {
                    double shadowSum = 0.0;
                    double visibilitySum = 0.0;
                    glm::vec3 normalSum{0.0f};
                    int count = 0;
                    for (int deltaRow = -radius; deltaRow <= radius; ++deltaRow) {
                        for (int deltaColumn = -radius; deltaColumn <= radius; ++deltaColumn) {
                            const int pixelX = std::clamp(center.x + deltaColumn, 0, static_cast<int>(widthPixels) - 1);
                            const int pixelY = std::clamp(center.y + deltaRow, 0, static_cast<int>(heightPixels) - 1);
                            const std::size_t pixelOffset =
                                (static_cast<std::size_t>(pixelY) * widthPixels + pixelX) * 4U;
                            normalSum += decodeOctahedralUnorm8Cpu(bytes[pixelOffset + 0U], bytes[pixelOffset + 1U]);
                            visibilitySum += static_cast<double>(bytes[pixelOffset + 2U]) / 255.0;
                            shadowSum += static_cast<double>(bytes[pixelOffset + 3U]) / 255.0;
                            ++count;
                        }
                    }
                    shadowOut = shadowSum / static_cast<double>(count);
                    skyVisibilityOut = visibilitySum / static_cast<double>(count);
                    bentNormalOut = glm::normalize(normalSum);
                };

                const glm::ivec2 openFlatPixel = projectPointToPixel({-1.40f, 0.0f, 2.4f});
                const glm::ivec2 creviceLeePixel = projectPointToPixel({0.05f, 0.0f, 2.4f});
                double flatShadow = 0.0;
                double flatSkyVisibility = 0.0;
                double leeShadow = 0.0;
                double leeSkyVisibility = 0.0;
                glm::vec3 flatBent{0.0f, 1.0f, 0.0f};
                glm::vec3 leeBent{0.0f, 1.0f, 0.0f};
                sampleContactRegion(openFlatPixel, 3, flatShadow, flatSkyVisibility, flatBent);
                sampleContactRegion(creviceLeePixel, 2, leeShadow, leeSkyVisibility, leeBent);

                geometryContractPassed = (flatShadow > 0.95) && (flatSkyVisibility > 0.95) && (flatBent.y > 0.99f) &&
                                         (leeShadow < 0.50) && (flatShadow - leeShadow > 0.45) &&
                                         (leeBent.x < -0.10f) && (leeSkyVisibility < flatSkyVisibility - 0.08);
                std::printf("[filmic-post-process] contact+bent flat(shadow=%.3f vis=%.3f bent=(%.2f,%.2f,%.2f)) | "
                            "lee(shadow=%.3f vis=%.3f bent=(%.2f,%.2f,%.2f))\n",
                            flatShadow, flatSkyVisibility, flatBent.x, flatBent.y, flatBent.z, leeShadow,
                            leeSkyVisibility, leeBent.x, leeBent.y, leeBent.z);
                SDL_UnmapGPUTransferBuffer(gpuDevice, downloadBuffer);
            }
            if (fence != nullptr) {
                SDL_ReleaseGPUFence(gpuDevice, fence);
            }
            SDL_ReleaseGPUTransferBuffer(gpuDevice, downloadBuffer);
        }
    }

    // Measure GPU pass time at 1280x720 over 20 batched dispatches.
    SDL_ReleaseGPUBuffer(gpuDevice, depthBuffer);
    SDL_ReleaseGPUBuffer(gpuDevice, resolvedBuffer);
    constexpr std::uint32_t benchmarkWidthPixels = 1280U;
    constexpr std::uint32_t benchmarkHeightPixels = 720U;
    const std::vector<std::uint32_t> benchmarkDepth(
        static_cast<std::size_t>(benchmarkWidthPixels) * benchmarkHeightPixels, std::bit_cast<std::uint32_t>(0.02f));
    const std::vector<std::uint32_t> benchmarkResolved(
        static_cast<std::size_t>(benchmarkWidthPixels) * benchmarkHeightPixels * 8U, packedUpNormal);
    SDL_GPUBuffer* benchmarkDepthBuffer = createAndUploadBuffer(
        benchmarkDepth.data(), static_cast<std::uint32_t>(benchmarkDepth.size() * sizeof(std::uint32_t)));
    SDL_GPUBuffer* benchmarkResolvedBuffer = createAndUploadBuffer(
        benchmarkResolved.data(), static_cast<std::uint32_t>(benchmarkResolved.size() * sizeof(std::uint32_t)));
    const auto benchmarkCameraFrame = render::visibilityBuffer::buildVisibilityCameraFrameUniforms(
        view, viewUp, verticalFieldOfViewRadians, 16.0f / 9.0f, nearPlaneMeters, farPlaneMeters, benchmarkWidthPixels,
        benchmarkHeightPixels, std::nullopt);
    contactShadowsMillisecondsOut = 999.0;
    if (benchmarkDepthBuffer != nullptr && benchmarkResolvedBuffer != nullptr) {
        SDL_WaitForGPUIdle(gpuDevice);
        constexpr int iterationCount = 20;
        SDL_GPUCommandBuffer* benchmarkCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int iteration = 0; iteration < iterationCount; ++iteration) {
            static_cast<void>(contactShadowsRenderer.recordPassWithUniforms(benchmarkCommands, benchmarkDepthBuffer,
                                                                            benchmarkResolvedBuffer,
                                                                            benchmarkCameraFrame, contactUniforms));
        }
        const auto start = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(benchmarkCommands);
        if (fence != nullptr) {
            static_cast<void>(SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U));
            SDL_ReleaseGPUFence(gpuDevice, fence);
            contactShadowsMillisecondsOut =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() /
                static_cast<double>(iterationCount);
        }
    }
    if (benchmarkDepthBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, benchmarkDepthBuffer);
    }
    if (benchmarkResolvedBuffer != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice, benchmarkResolvedBuffer);
    }
    return geometryContractPassed;
}

[[nodiscard]] bool downloadRgba16FloatTexturePixels(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* sourceTexture,
                                                    std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                    std::vector<glm::vec4>& pixelsOut) {
    constexpr std::uint32_t rowAlignmentPixels = 32U;
    const std::uint32_t alignedRowPixels = (widthPixels + rowAlignmentPixels - 1U) & ~(rowAlignmentPixels - 1U);
    const std::uint32_t rowStrideBytes = alignedRowPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = rowStrideBytes * heightPixels,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    SDL_GPUCommandBuffer* commandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    SDL_GPUCopyPass* copyPass = commandBuffer != nullptr ? SDL_BeginGPUCopyPass(commandBuffer) : nullptr;
    if (copyPass == nullptr) {
        if (commandBuffer != nullptr) {
            SDL_CancelGPUCommandBuffer(commandBuffer);
        }
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    const SDL_GPUTextureRegion sourceRegion{.texture = sourceTexture, .w = widthPixels, .h = heightPixels, .d = 1U};
    const SDL_GPUTextureTransferInfo destinationTransfer{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = alignedRowPixels,
        .rows_per_layer = heightPixels,
    };
    SDL_DownloadFromGPUTexture(copyPass, &sourceRegion, &destinationTransfer);
    SDL_EndGPUCopyPass(copyPass);
    SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(commandBuffer);
    const bool waited = fence != nullptr && SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U);
    if (fence != nullptr) {
        SDL_ReleaseGPUFence(gpuDevice, fence);
    }
    if (!waited) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    const auto* mappedBytes =
        static_cast<const std::uint8_t*>(SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, false));
    if (mappedBytes == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    pixelsOut.resize(static_cast<std::size_t>(widthPixels) * static_cast<std::size_t>(heightPixels));
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        const auto* rowHalfWords = reinterpret_cast<const std::uint16_t*>(mappedBytes + row * rowStrideBytes);
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const std::size_t halfOffset = static_cast<std::size_t>(column) * 4U;
            pixelsOut[static_cast<std::size_t>(row) * widthPixels + column] = {
                engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[halfOffset + 0U]),
                engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[halfOffset + 1U]),
                engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[halfOffset + 2U]),
                engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[halfOffset + 3U]),
            };
        }
    }
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return true;
}

[[nodiscard]] bool verifyAntiBandingTriangularBlueNoiseDither(render::device::GraphicsDevice& graphicsDevice,
                                                              FilmicPostProcess& postProcess) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 256U;
    constexpr std::uint32_t heightPixels = 64U;
    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    if (sceneTexture == nullptr) {
        return false;
    }

    // Build a 256x64 shallow HDR ramp spanning 0.0005..0.04 linear HDR:
    // - Rows  0..27: cool night-sky gradient
    // - Rows 28..31: strict pure black (0.0, 0.0, 0.0) verifying zero black-level lift
    // - Rows 32..59: deep underwater blue gradient (red near zero on left, verifying per-channel safety)
    // - Rows 60..63: saturated HDR white strip verifying finite white endpoint preservation
    std::vector<glm::vec4> rampScenePixels(static_cast<std::size_t>(widthPixels) * heightPixels,
                                           {0.0f, 0.0f, 0.0f, 1.0f});
    for (std::uint32_t row = 0U; row < heightPixels; ++row) {
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const float horizontalFraction = static_cast<float>(column) / static_cast<float>(widthPixels - 1U);
            const float linearRadiance = 0.0005f + (0.0400f - 0.0005f) * horizontalFraction;
            glm::vec4 pixel{0.0f, 0.0f, 0.0f, 1.0f};
            if (row < 28U) {
                pixel = {linearRadiance * 0.75f, linearRadiance * 0.85f, linearRadiance, 1.0f};
            } else if (row >= 32U && row < 60U) {
                pixel = {linearRadiance * 0.15f, linearRadiance * 0.55f, linearRadiance, 1.0f};
            } else if (row >= 60U) {
                pixel = {120.0f, 120.0f, 120.0f, 1.0f};
            }
            rampScenePixels[static_cast<std::size_t>(row) * widthPixels + column] = pixel;
        }
    }
    if (!uploadRgba16FloatSceneTexture(gpuDevice, sceneTexture, widthPixels, heightPixels, rampScenePixels)) {
        return false;
    }

    FilmicPostProcessParameters baseParameters{};
    baseParameters.autoExposureEnabled = false;
    baseParameters.manualExposureScale = 1.0f;
    baseParameters.bloomIntensity = 0.0f;
    baseParameters.veilingGlareIntensity = 0.0f;

    // 1. Capture exact pre-quantization continuous sRGB reference into RGBA16F with dither disabled.
    const SDL_GPUTextureCreateInfo referenceTextureInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = hdrSceneTextureFormat,
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* continuousReferenceTexture = SDL_CreateGPUTexture(gpuDevice, &referenceTextureInformation);
    if (continuousReferenceTexture == nullptr) {
        return false;
    }
    FilmicPostProcessParameters unditheredParameters = baseParameters;
    unditheredParameters.blueNoiseDitherEnabled = false;
    SDL_GPUCommandBuffer* referenceCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
    const bool referenceRecorded =
        referenceCommands != nullptr &&
        postProcess.applyAndResolve(referenceCommands, continuousReferenceTexture, hdrSceneTextureFormat, std::nullopt,
                                    unditheredParameters);
    const bool referenceSubmitted = referenceRecorded && SDL_SubmitGPUCommandBuffer(referenceCommands);
    if (!referenceRecorded && referenceCommands != nullptr) {
        SDL_CancelGPUCommandBuffer(referenceCommands);
    }
    const auto referenceAudit = planetTour::downloadAndAuditHighDynamicRangeTexture(
        gpuDevice, continuousReferenceTexture, hdrSceneTextureFormat, widthPixels, heightPixels,
        "AntiBandingContinuousSrgb");
    std::vector<glm::vec4> referenceSrgbPixels;
    const bool referenceDownloaded = referenceSubmitted && referenceAudit.isZeroNotANumberAndInfinity() &&
                                     downloadRgba16FloatTexturePixels(gpuDevice, continuousReferenceTexture,
                                                                      widthPixels, heightPixels, referenceSrgbPixels);
    SDL_ReleaseGPUTexture(gpuDevice, continuousReferenceTexture);
    if (!referenceDownloaded) {
        return false;
    }

    // 2. Capture undithered 8-bit swapchain output and 4 spatiotemporal Triangular Blue-Noise dithered frames.
    const auto renderEightBitSurface = [&](const FilmicPostProcessParameters& parameters) {
        return readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                            [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                                return postProcess.applyAndResolve(
                                    commands, colorTarget, graphicsDevice.swapchainFormat(), std::nullopt, parameters);
                            });
    };
    const auto unditheredImage = renderEightBitSurface(unditheredParameters);
    if (!unditheredImage) {
        return false;
    }
    constexpr std::uint32_t temporalFrameCount = 4U;
    std::vector<PresentedFrame::Surface> ditheredFrames;
    ditheredFrames.reserve(temporalFrameCount);
    for (std::uint32_t frameIndex = 0U; frameIndex < temporalFrameCount; ++frameIndex) {
        FilmicPostProcessParameters ditheredParameters = baseParameters;
        ditheredParameters.blueNoiseDitherEnabled = true;
        ditheredParameters.blueNoiseDitherFrameIndexOverride = frameIndex;
        auto frameSurface = renderEightBitSurface(ditheredParameters);
        if (!frameSurface) {
            return false;
        }
        ditheredFrames.push_back(std::move(frameSurface));
    }

    const auto readByte = [](const SDL_Surface& surface, std::uint32_t column, std::uint32_t row,
                             std::uint32_t channel) noexcept -> std::uint8_t {
        const auto* rowPixels = static_cast<const std::uint8_t*>(surface.pixels) + row * surface.pitch;
        return rowPixels[column * 3U + channel];
    };

    // 3. Measure constant-radiance vertical column quantization error & variance across night sky + underwater bands.
    double unditheredColumnErrorSum = 0.0;
    double unditheredColumnErrorMaximum = 0.0;
    double unditheredVerticalVarianceMaximum = 0.0;
    double ditheredColumnErrorSum = 0.0;
    double fourFrameColumnErrorSum = 0.0;
    double ditheredVerticalVarianceSum = 0.0;
    double ditheredVerticalVarianceMinimum = 999.0;
    std::size_t measuredColumnChannels = 0U;

    const std::array<std::pair<std::uint32_t, std::uint32_t>, 2U> gradientBands{{{2U, 26U}, {34U, 58U}}};
    for (const auto& [rowBegin, rowEnd] : gradientBands) {
        const double rowCount = static_cast<double>(rowEnd - rowBegin);
        for (std::uint32_t column = 0U; column < widthPixels; ++column) {
            const glm::vec4& referenceColor =
                referenceSrgbPixels[static_cast<std::size_t>(rowBegin) * widthPixels + column];
            const std::array<double, 3U> targetLevels{
                static_cast<double>(referenceColor.r) * 255.0,
                static_cast<double>(referenceColor.g) * 255.0,
                static_cast<double>(referenceColor.b) * 255.0,
            };
            for (std::uint32_t channel = 0U; channel < 3U; ++channel) {
                const double targetLevel = targetLevels[channel];
                if (targetLevel < 1.0 || targetLevel > 250.0) {
                    continue;
                }
                double unditheredMean = 0.0;
                double ditheredMean = 0.0;
                double fourFrameMean = 0.0;
                for (std::uint32_t row = rowBegin; row < rowEnd; ++row) {
                    unditheredMean += static_cast<double>(readByte(*unditheredImage, column, row, channel));
                    ditheredMean += static_cast<double>(readByte(*ditheredFrames[0U], column, row, channel));
                    for (std::uint32_t frameIndex = 0U; frameIndex < temporalFrameCount; ++frameIndex) {
                        fourFrameMean +=
                            static_cast<double>(readByte(*ditheredFrames[frameIndex], column, row, channel));
                    }
                }
                unditheredMean /= rowCount;
                ditheredMean /= rowCount;
                fourFrameMean /= (rowCount * static_cast<double>(temporalFrameCount));

                double unditheredVariance = 0.0;
                double ditheredVariance = 0.0;
                for (std::uint32_t row = rowBegin; row < rowEnd; ++row) {
                    const double unditheredDelta =
                        static_cast<double>(readByte(*unditheredImage, column, row, channel)) - unditheredMean;
                    const double ditheredDelta =
                        static_cast<double>(readByte(*ditheredFrames[0U], column, row, channel)) - ditheredMean;
                    unditheredVariance += unditheredDelta * unditheredDelta;
                    ditheredVariance += ditheredDelta * ditheredDelta;
                }
                unditheredVariance /= rowCount;
                ditheredVariance /= rowCount;

                const double unditheredError = std::abs(unditheredMean - targetLevel);
                unditheredColumnErrorSum += unditheredError;
                unditheredColumnErrorMaximum = std::max(unditheredColumnErrorMaximum, unditheredError);
                unditheredVerticalVarianceMaximum = std::max(unditheredVerticalVarianceMaximum, unditheredVariance);
                ditheredColumnErrorSum += std::abs(ditheredMean - targetLevel);
                fourFrameColumnErrorSum += std::abs(fourFrameMean - targetLevel);
                ditheredVerticalVarianceSum += ditheredVariance;
                ditheredVerticalVarianceMinimum = std::min(ditheredVerticalVarianceMinimum, ditheredVariance);
                ++measuredColumnChannels;
            }
        }
    }

    // 4. Measure 8x8 local patch mean error across both shallow gradient bands (night sky + deep underwater).
    double unditheredPatchErrorSum = 0.0;
    double ditheredPatchErrorSum = 0.0;
    std::size_t measuredPatchCount = 0U;
    for (const std::uint32_t bandStartRow : std::array<std::uint32_t, 2U>{0U, 32U}) {
        for (std::uint32_t patchRow = bandStartRow; patchRow + 8U <= bandStartRow + 24U; patchRow += 8U) {
            for (std::uint32_t patchColumn = 0U; patchColumn + 8U <= widthPixels; patchColumn += 8U) {
                for (std::uint32_t channel = 0U; channel < 3U; ++channel) {
                    double referenceSum = 0.0;
                    double unditheredSum = 0.0;
                    double ditheredSum = 0.0;
                    for (std::uint32_t row = patchRow; row < patchRow + 8U; ++row) {
                        for (std::uint32_t column = patchColumn; column < patchColumn + 8U; ++column) {
                            const glm::vec4& referenceColor =
                                referenceSrgbPixels[static_cast<std::size_t>(row) * widthPixels + column];
                            const float referenceChannel = channel == 0U
                                                               ? referenceColor.r
                                                               : (channel == 1U ? referenceColor.g : referenceColor.b);
                            referenceSum += static_cast<double>(referenceChannel) * 255.0;
                            unditheredSum += static_cast<double>(readByte(*unditheredImage, column, row, channel));
                            ditheredSum += static_cast<double>(readByte(*ditheredFrames[0U], column, row, channel));
                        }
                    }
                    unditheredPatchErrorSum += std::abs(unditheredSum - referenceSum) / 64.0;
                    ditheredPatchErrorSum += std::abs(ditheredSum - referenceSum) / 64.0;
                    ++measuredPatchCount;
                }
            }
        }
    }

    // 5. Verify strict zero black-level lift (rows 28..31), bright white endpoint (rows 60..63), and temporal
    // decorrelation.
    std::uint8_t maximumBlackChannelByte = 0U;
    std::uint8_t minimumWhiteChannelByte = 255U;
    for (std::uint32_t frameIndex = 0U; frameIndex < temporalFrameCount; ++frameIndex) {
        for (std::uint32_t row = 28U; row < 32U; ++row) {
            for (std::uint32_t column = 0U; column < widthPixels; ++column) {
                for (std::uint32_t channel = 0U; channel < 3U; ++channel) {
                    maximumBlackChannelByte =
                        std::max(maximumBlackChannelByte, readByte(*ditheredFrames[frameIndex], column, row, channel));
                }
            }
        }
        for (std::uint32_t row = 60U; row < 64U; ++row) {
            for (std::uint32_t column = 0U; column < widthPixels; ++column) {
                for (std::uint32_t channel = 0U; channel < 3U; ++channel) {
                    minimumWhiteChannelByte =
                        std::min(minimumWhiteChannelByte, readByte(*ditheredFrames[frameIndex], column, row, channel));
                }
            }
        }
    }

    std::size_t temporalChangedPixels = 0U;
    std::size_t temporalCandidatePixels = 0U;
    for (std::uint32_t row = 2U; row < 26U; ++row) {
        for (std::uint32_t column = 64U; column < widthPixels; ++column) {
            const bool pixelChanged =
                readByte(*ditheredFrames[0U], column, row, 2U) != readByte(*ditheredFrames[1U], column, row, 2U);
            temporalChangedPixels += pixelChanged ? 1U : 0U;
            ++temporalCandidatePixels;
        }
    }

    const double unditheredMeanColumnError =
        measuredColumnChannels > 0U ? unditheredColumnErrorSum / static_cast<double>(measuredColumnChannels) : 999.0;
    const double ditheredMeanColumnError =
        measuredColumnChannels > 0U ? ditheredColumnErrorSum / static_cast<double>(measuredColumnChannels) : 999.0;
    const double fourFrameMeanColumnError =
        measuredColumnChannels > 0U ? fourFrameColumnErrorSum / static_cast<double>(measuredColumnChannels) : 999.0;
    const double ditheredMeanVerticalVariance =
        measuredColumnChannels > 0U ? ditheredVerticalVarianceSum / static_cast<double>(measuredColumnChannels) : 0.0;
    const double unditheredMeanPatchError =
        measuredPatchCount > 0U ? unditheredPatchErrorSum / static_cast<double>(measuredPatchCount) : 999.0;
    const double ditheredMeanPatchError =
        measuredPatchCount > 0U ? ditheredPatchErrorSum / static_cast<double>(measuredPatchCount) : 999.0;
    const double temporalChangedFraction =
        temporalCandidatePixels > 0U
            ? static_cast<double>(temporalChangedPixels) / static_cast<double>(temporalCandidatePixels)
            : 0.0;

    const bool unditheredBandingConfirmed = measuredColumnChannels >= 400U &&
                                            unditheredVerticalVarianceMaximum < 1.0e-6 &&
                                            unditheredMeanColumnError > 0.18 && unditheredColumnErrorMaximum > 0.40;
    const bool ditherEliminatesBanding = ditheredMeanColumnError < 0.08 && ditheredMeanPatchError < 0.15 &&
                                         ditheredMeanColumnError < unditheredMeanColumnError * 0.35 &&
                                         fourFrameMeanColumnError < ditheredMeanColumnError &&
                                         ditheredMeanVerticalVariance > 0.18 && ditheredMeanVerticalVariance < 0.34 &&
                                         ditheredVerticalVarianceMinimum > 0.04;
    const bool endpointsAndTemporalValid =
        maximumBlackChannelByte == 0U && minimumWhiteChannelByte >= 245U && temporalChangedFraction > 0.25;

    std::printf("[filmic-post-process] anti-banding-tpdf colErr(off=%.4f max=%.4f -> on=%.4f 4f=%.4f LSB) | "
                "patch8x8(off=%.4f -> on=%.4f LSB) | colVar(offMax=%.4f onMean=%.4f onMin=%.4f) | "
                "blackMax=%u whiteMin=%u tempDiff=%.2f -> %s\n",
                unditheredMeanColumnError, unditheredColumnErrorMaximum, ditheredMeanColumnError,
                fourFrameMeanColumnError, unditheredMeanPatchError, ditheredMeanPatchError,
                unditheredVerticalVarianceMaximum, ditheredMeanVerticalVariance, ditheredVerticalVarianceMinimum,
                static_cast<unsigned>(maximumBlackChannelByte), static_cast<unsigned>(minimumWhiteChannelByte),
                temporalChangedFraction,
                (unditheredBandingConfirmed && ditherEliminatesBanding && endpointsAndTemporalValid) ? "PASS" : "FAIL");
    return unditheredBandingConfirmed && ditherEliminatesBanding && endpointsAndTemporalValid;
}

[[nodiscard]] double measureFilmicPostProcessMilliseconds(render::device::GraphicsDevice& graphicsDevice,
                                                          FilmicPostProcess& postProcess,
                                                          double& blueNoiseDitherDeltaMillisecondsOut) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 1280U;
    constexpr std::uint32_t heightPixels = 720U;
    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    const SDL_GPUTextureCreateInfo destinationInformation{
        .type = SDL_GPU_TEXTURETYPE_2D,
        .format = graphicsDevice.swapchainFormat(),
        .usage = SDL_GPU_TEXTUREUSAGE_COLOR_TARGET,
        .width = widthPixels,
        .height = heightPixels,
        .layer_count_or_depth = 1U,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    SDL_GPUTexture* destinationTexture = SDL_CreateGPUTexture(gpuDevice, &destinationInformation);
    blueNoiseDitherDeltaMillisecondsOut = 999.0;
    if (sceneTexture == nullptr || destinationTexture == nullptr) {
        if (destinationTexture != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice, destinationTexture);
        }
        return 999.0;
    }

    FilmicPostProcessParameters parameters{};
    parameters.autoExposureEnabled = true;
    parameters.frameDeltaSeconds = 1.0f / 60.0f;
    // Warmup one frame so persistent buffers + 32^3 lookup texture are initialized before timing.
    {
        SDL_GPUCommandBuffer* warmupCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        static_cast<void>(postProcess.applyAndResolve(warmupCommands, destinationTexture,
                                                      graphicsDevice.swapchainFormat(), std::nullopt, parameters));
        static_cast<void>(SDL_SubmitGPUCommandBuffer(warmupCommands));
        SDL_WaitForGPUIdle(gpuDevice);
    }

    const auto timeBatch = [&](const FilmicPostProcessParameters& batchParameters, int iterationCount) -> double {
        SDL_GPUCommandBuffer* batchCommands = SDL_AcquireGPUCommandBuffer(gpuDevice);
        for (int iteration = 0; iteration < iterationCount; ++iteration) {
            static_cast<void>(postProcess.applyAndResolve(
                batchCommands, destinationTexture, graphicsDevice.swapchainFormat(), std::nullopt, batchParameters));
        }
        const auto start = std::chrono::steady_clock::now();
        SDL_GPUFence* fence = SDL_SubmitGPUCommandBufferAndAcquireFence(batchCommands);
        if (fence == nullptr) {
            return 999.0;
        }
        static_cast<void>(SDL_WaitForGPUFences(gpuDevice, true, &fence, 1U));
        SDL_ReleaseGPUFence(gpuDevice, fence);
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - start).count() /
               static_cast<double>(iterationCount);
    };

    const double averageMilliseconds = timeBatch(parameters, 20);

    // Measure isolated triangular blue-noise dither cost delta across interleaved A/B pairs at 1280x720.
    FilmicPostProcessParameters ditherOffParameters = parameters;
    ditherOffParameters.autoExposureEnabled = false;
    ditherOffParameters.blueNoiseDitherEnabled = false;
    FilmicPostProcessParameters ditherOnParameters = ditherOffParameters;
    ditherOnParameters.blueNoiseDitherEnabled = true;
    constexpr std::size_t pairCount = 5U;
    std::array<double, pairCount> deltaSamples{};
    for (std::size_t pairIndex = 0U; pairIndex < pairCount; ++pairIndex) {
        const bool measureOnFirst = (pairIndex % 2U) != 0U;
        const double firstMilliseconds = timeBatch(measureOnFirst ? ditherOnParameters : ditherOffParameters, 25);
        const double secondMilliseconds = timeBatch(measureOnFirst ? ditherOffParameters : ditherOnParameters, 25);
        deltaSamples[pairIndex] =
            measureOnFirst ? (firstMilliseconds - secondMilliseconds) : (secondMilliseconds - firstMilliseconds);
    }
    std::sort(deltaSamples.begin(), deltaSamples.end());
    blueNoiseDitherDeltaMillisecondsOut = deltaSamples[deltaSamples.size() / 2U];

    SDL_ReleaseGPUTexture(gpuDevice, destinationTexture);
    return averageMilliseconds;
}

[[nodiscard]] bool verifyPartialViewportBloomIsolationAndNonFiniteResilience(
    render::device::GraphicsDevice& graphicsDevice, FilmicPostProcess& postProcess) {
    SDL_GPUDevice* gpuDevice = graphicsDevice.deviceHandle();
    constexpr std::uint32_t widthPixels = 320U;
    constexpr std::uint32_t heightPixels = 200U;
    SDL_GPUTexture* sceneTexture = postProcess.prepareSceneTarget(widthPixels, heightPixels);
    if (sceneTexture == nullptr) {
        return false;
    }

    constexpr std::uint16_t binary16QuietNotANumber = 0x7E00U;
    constexpr std::uint16_t binary16PositiveInfinity = 0x7C00U;
    const std::uint16_t binary16BrightMagenta = engine::surfaceExplorer::encodeFloatToBinary16(5000.0f);
    const std::uint16_t binary16Zero = engine::surfaceExplorer::encodeFloatToBinary16(0.0f);
    const std::uint16_t binary16One = engine::surfaceExplorer::encodeFloatToBinary16(1.0f);
    const std::uint16_t binary16NeutralGrey = engine::surfaceExplorer::encodeFloatToBinary16(0.18f);

    const auto fillPoisonedHalfWords = [&](std::uint32_t textureWidth, std::uint32_t textureHeight,
                                           std::optional<SDL_Rect> cleanViewport) {
        std::vector<std::uint16_t> words(
            static_cast<std::size_t>(textureWidth) * static_cast<std::size_t>(textureHeight) * 4U, binary16Zero);
        for (std::uint32_t row = 0U; row < textureHeight; ++row) {
            for (std::uint32_t column = 0U; column < textureWidth; ++column) {
                const std::size_t offset = (static_cast<std::size_t>(row) * textureWidth + column) * 4U;
                const bool insideCleanViewport = cleanViewport.has_value() &&
                                                 static_cast<int>(column) >= cleanViewport->x &&
                                                 static_cast<int>(column) < (cleanViewport->x + cleanViewport->w) &&
                                                 static_cast<int>(row) >= cleanViewport->y &&
                                                 static_cast<int>(row) < (cleanViewport->y + cleanViewport->h);
                if (insideCleanViewport) {
                    words[offset + 0U] = binary16NeutralGrey;
                    words[offset + 1U] = binary16NeutralGrey;
                    words[offset + 2U] = binary16NeutralGrey;
                    words[offset + 3U] = binary16One;
                } else {
                    const std::uint32_t pattern = (row + column) % 3U;
                    if (pattern == 0U) {
                        words[offset + 0U] = binary16BrightMagenta;
                        words[offset + 1U] = binary16Zero;
                        words[offset + 2U] = binary16BrightMagenta;
                    } else if (pattern == 1U) {
                        words[offset + 0U] = binary16QuietNotANumber;
                        words[offset + 1U] = binary16QuietNotANumber;
                        words[offset + 2U] = binary16QuietNotANumber;
                    } else {
                        words[offset + 0U] = binary16PositiveInfinity;
                        words[offset + 1U] = binary16Zero;
                        words[offset + 2U] = binary16PositiveInfinity;
                    }
                    words[offset + 3U] = binary16One;
                }
            }
        }
        return words;
    };

    const auto runViewportIsolationCase = [&](const SDL_Rect& activeViewport, double& maximumActiveBloomOut,
                                              std::uint32_t& nonFiniteBloomCountOut,
                                              std::uint32_t& contaminatedPixelsOut) -> bool {
        maximumActiveBloomOut = 0.0;
        nonFiniteBloomCountOut = 0U;
        contaminatedPixelsOut = 0U;
        if (!uploadRawRgba16HalfWordsTexture(gpuDevice, sceneTexture, widthPixels, heightPixels,
                                             fillPoisonedHalfWords(widthPixels, heightPixels, activeViewport))) {
            return false;
        }
        for (std::size_t mipIndex = 0U; mipIndex < dualKawaseBloomMipCount; ++mipIndex) {
            const std::uint32_t mipWidth = postProcess.bloomMipWidthPixels(mipIndex);
            const std::uint32_t mipHeight = postProcess.bloomMipHeightPixels(mipIndex);
            if (!uploadRawRgba16HalfWordsTexture(gpuDevice, postProcess.bloomMipTexture(mipIndex), mipWidth, mipHeight,
                                                 fillPoisonedHalfWords(mipWidth, mipHeight, std::nullopt))) {
                return false;
            }
        }

        FilmicPostProcessParameters parameters{};
        parameters.autoExposureEnabled = false;
        parameters.manualExposureScale = 1.0f;
        parameters.bloomIntensity = defaultDualKawaseBloomIntensity;
        parameters.veilingGlareIntensity = defaultPhysicalVeilingGlareIntensity;
        parameters.blueNoiseDitherEnabled = false;
        const auto resolvedSurface =
            readGpuImage(graphicsDevice, widthPixels, heightPixels, {0.0f, 0.0f, 0.0f, 1.0f},
                         [&](SDL_GPUCommandBuffer* commands, SDL_GPUTexture* colorTarget) {
                             return postProcess.applyAndResolve(commands, colorTarget, graphicsDevice.swapchainFormat(),
                                                                activeViewport, parameters);
                         });
        if (!resolvedSurface) {
            return false;
        }

        std::vector<glm::vec4> bloomMipZeroPixels;
        const std::uint32_t mipZeroWidth = postProcess.bloomMipWidthPixels(0U);
        const std::uint32_t mipZeroHeight = postProcess.bloomMipHeightPixels(0U);
        if (!downloadRgba16FloatTexturePixels(gpuDevice, postProcess.bloomMipTexture(0U), mipZeroWidth, mipZeroHeight,
                                              bloomMipZeroPixels)) {
            return false;
        }
        const std::uint32_t minimumMipColumn = static_cast<std::uint32_t>(activeViewport.x) / 2U;
        const std::uint32_t minimumMipRow = static_cast<std::uint32_t>(activeViewport.y) / 2U;
        const std::uint32_t maximumMipColumn =
            std::min(mipZeroWidth, static_cast<std::uint32_t>(activeViewport.x + activeViewport.w) / 2U);
        const std::uint32_t maximumMipRow =
            std::min(mipZeroHeight, static_cast<std::uint32_t>(activeViewport.y + activeViewport.h) / 2U);
        for (std::uint32_t row = minimumMipRow; row < maximumMipRow; ++row) {
            for (std::uint32_t column = minimumMipColumn; column < maximumMipColumn; ++column) {
                const glm::vec4& sample = bloomMipZeroPixels[static_cast<std::size_t>(row) * mipZeroWidth + column];
                if (!std::isfinite(sample.r) || !std::isfinite(sample.g) || !std::isfinite(sample.b)) {
                    ++nonFiniteBloomCountOut;
                } else {
                    maximumActiveBloomOut = std::max(
                        maximumActiveBloomOut, static_cast<double>(std::max(sample.r, std::max(sample.g, sample.b))));
                }
            }
        }

        for (int row = activeViewport.y; row < activeViewport.y + activeViewport.h; ++row) {
            const auto* rowBytes =
                static_cast<const std::uint8_t*>(resolvedSurface->pixels) + row * resolvedSurface->pitch;
            for (int column = activeViewport.x; column < activeViewport.x + activeViewport.w; ++column) {
                const int red = static_cast<int>(rowBytes[column * 3 + 0]);
                const int green = static_cast<int>(rowBytes[column * 3 + 1]);
                const int blue = static_cast<int>(rowBytes[column * 3 + 2]);
                const bool neutralGreyIntact =
                    red >= 85 && red <= 135 && std::abs(red - green) <= 3 && std::abs(green - blue) <= 3;
                if (!neutralGreyIntact) {
                    ++contaminatedPixelsOut;
                }
            }
        }
        return nonFiniteBloomCountOut == 0U && maximumActiveBloomOut < 1.0e-4 && contaminatedPixelsOut == 0U;
    };

    double originMaximumBloom = 999.0;
    std::uint32_t originNonFinite = 999U;
    std::uint32_t originContaminated = 999U;
    const bool originViewportClean =
        runViewportIsolationCase(SDL_Rect{0, 0, 160, 100}, originMaximumBloom, originNonFinite, originContaminated);

    double offsetMaximumBloom = 999.0;
    std::uint32_t offsetNonFinite = 999U;
    std::uint32_t offsetContaminated = 999U;
    const bool offsetViewportClean =
        runViewportIsolationCase(SDL_Rect{80, 40, 160, 100}, offsetMaximumBloom, offsetNonFinite, offsetContaminated);

    const bool passed = originViewportClean && offsetViewportClean;
    std::printf("[filmic-post-process] partial-viewport-bloom-isolation origin(max=%.6f nonFin=%u badPx=%u) "
                "offset(max=%.6f nonFin=%u badPx=%u) -> %s\n",
                originMaximumBloom, originNonFinite, originContaminated, offsetMaximumBloom, offsetNonFinite,
                offsetContaminated, passed ? "PASS" : "FAIL");
    return passed;
}

} // namespace

bool verifyFilmicPostProcessGpu(render::device::GraphicsDevice& graphicsDevice) {
    if (!verifyEmbeddedFilmicShadersContract()) {
        return false;
    }

    FilmicPostProcess postProcess;
    ContactShadowsRenderer contactShadowsRenderer;
    if (!postProcess.initialize(graphicsDevice) || !contactShadowsRenderer.initialize(graphicsDevice)) {
        std::fprintf(stderr,
                     "[filmic-post-process] Failed initializing FilmicPostProcess or ContactShadowsRenderer.\n");
        return false;
    }

    const bool histogramOk = verifyHistogramAndAsymmetricAdaptation(graphicsDevice, postProcess);
    const bool agxBloomOk = verifyAgxBloomAndVeilingGlare(graphicsDevice, postProcess);
    const bool partialViewportIsolationOk =
        verifyPartialViewportBloomIsolationAndNonFiniteResilience(graphicsDevice, postProcess);
    const bool antiBandingOk = verifyAntiBandingTriangularBlueNoiseDither(graphicsDevice, postProcess);
    double contactShadowsMilliseconds = 999.0;
    const bool contactShadowsOk =
        verifyContactShadowsAndBentNormals(graphicsDevice, contactShadowsRenderer, contactShadowsMilliseconds);
    double blueNoiseDitherDeltaMilliseconds = 999.0;
    const double filmicMilliseconds =
        measureFilmicPostProcessMilliseconds(graphicsDevice, postProcess, blueNoiseDitherDeltaMilliseconds);
    const double totalMilliseconds = contactShadowsMilliseconds + filmicMilliseconds;
    const bool withinOneMillisecondBudget = totalMilliseconds < 1.0 && blueNoiseDitherDeltaMilliseconds <= 0.02;

    std::printf("[filmic-post-process] 1280x720 GPU timing: contactShadows+bentNormals=%.3f ms | "
                "filmic(histogram+adapt+DualKawase+glare+AgX32LUT+TPDF)=%.3f ms (ditherDelta=%+.4f ms <=0.02ms) | "
                "total=%.3f ms (<1.0ms=%d)\n",
                contactShadowsMilliseconds, filmicMilliseconds, blueNoiseDitherDeltaMilliseconds, totalMilliseconds,
                withinOneMillisecondBudget ? 1 : 0);

    contactShadowsRenderer.release();
    postProcess.release();
    return histogramOk && agxBloomOk && partialViewportIsolationOk && antiBandingOk && contactShadowsOk &&
           withinOneMillisecondBudget;
}

} // namespace derivean::application::test
