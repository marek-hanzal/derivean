// Cohesive HDR display test helper header (370 lines): swapchain color-space negotiation, backdrop clear encoding,
// fallback capability anti-thrash unit contracts, RGBA16F upload, aligned GPU readback, and pixel samplers.
#pragma once

#include "device/fn/ApplySwapchainParameterFallback.hpp"
#include "device/fn/ConvertHighDynamicRangeReadback.hpp"
#include "device/fn/DisplayOutputMetadata.hpp"
#include "device/fn/ResolveBackdropClearColor.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "device/fn/SwapchainPresentModeNegotiation.hpp"
#include "surface-player-collision/schema/LocalSignedDistanceCollisionField.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_surface.h>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::application::test::hdrDisplay {

[[nodiscard]] inline bool verifySwapchainColorSpaceNegotiationUnitContracts() {
    using namespace render::device;

    // 1. Apple Metal XDR display: HDR_EXTENDED_LINEAR (RGBA16F) preferred with 1600-nit headroom (8.0x @ 200 nit SDR).
    const SwapchainColorSpaceCapabilities metalCapabilities{
        .supportsStandardDynamicRange = true,
        .supportsHdrExtendedLinear = true,
        .supportsHdr10St2084 = false,
        .isMetalBackend = true,
        .windowIsHidden = false,
    };
    const DisplayHdrProperties appleXdrProperties{
        .displayIdentifier = 1U,
        .displayHdrEnabled = true,
        .windowHdrEnabled = true,
        .sdrWhiteLevelLinear = 1.0f,
        .hdrHeadroomLinear = 8.0f,
        .detectedFromOperatingSystem = true,
    };
    const auto appleEdr = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::Automatic,
                                                                 metalCapabilities, appleXdrProperties);
    const bool appleEdrValid = appleEdr.swapchainComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR &&
                               appleEdr.swapchainTextureFormat == SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT &&
                               appleEdr.activeOutputMode == DisplayOutputMode::AppleExtendedDynamicRange &&
                               std::abs(appleEdr.sdrPaperWhiteNits - 200.0f) < 1.0e-3f &&
                               std::abs(appleEdr.displayPeakLuminanceNits - 1600.0f) < 1.0e-3f &&
                               std::abs(appleEdr.displayHdrHeadroom - 8.0f) < 1.0e-3f && appleEdr.displayHdrCapable;

    // 2. Windows Vulkan/D3D12 HDR10 OLED: HDR10_ST2084 (R10G10B10A2_UNORM) preferred, scRGB white 2.5 -> 200 nits.
    const SwapchainColorSpaceCapabilities windowsCapabilities{
        .supportsStandardDynamicRange = true,
        .supportsHdrExtendedLinear = true,
        .supportsHdr10St2084 = true,
        .isMetalBackend = false,
        .windowIsHidden = false,
    };
    const DisplayHdrProperties windowsOledProperties{
        .displayIdentifier = 2U,
        .displayHdrEnabled = true,
        .windowHdrEnabled = true,
        .sdrWhiteLevelLinear = 2.5f,
        .hdrHeadroomLinear = 5.0f,
        .detectedFromOperatingSystem = true,
    };
    const auto windowsHdr10 = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::Automatic,
                                                                     windowsCapabilities, windowsOledProperties);
    const bool windowsHdr10Valid = windowsHdr10.swapchainComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084 &&
                                   windowsHdr10.swapchainTextureFormat == SDL_GPU_TEXTUREFORMAT_R10G10B10A2_UNORM &&
                                   windowsHdr10.activeOutputMode == DisplayOutputMode::Hdr10PqRec2020 &&
                                   std::abs(windowsHdr10.sdrPaperWhiteNits - 200.0f) < 1.0e-3f &&
                                   std::abs(windowsHdr10.displayPeakLuminanceNits - 1000.0f) < 1.0e-3f &&
                                   std::abs(windowsHdr10.displayHdrHeadroom - 5.0f) < 1.0e-3f;

    // 3. Peak nit clamping [200, 4000] and clean SDR fallbacks (ForceSdr, non-HDR display, hidden test window).
    const DisplayHdrProperties extremeHeadroomProperties{
        .displayIdentifier = 3U,
        .displayHdrEnabled = true,
        .windowHdrEnabled = true,
        .sdrWhiteLevelLinear = 1.0f,
        .hdrHeadroomLinear = 120.0f,
        .detectedFromOperatingSystem = true,
    };
    const auto clampedPeak = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::Automatic,
                                                                    metalCapabilities, extremeHeadroomProperties);
    const bool peakClampedValid =
        std::abs(clampedPeak.displayPeakLuminanceNits - maximumDisplayPeakLuminanceNits) < 1.0e-3f &&
        clampedPeak.displayHdrHeadroom <= maximumSafeHdrHeadroomLinear;

    const auto forcedSdr = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::ForceSdr,
                                                                  metalCapabilities, appleXdrProperties);
    const DisplayHdrProperties nonHdrMonitor{};
    const auto nonHdrFallback = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::Automatic,
                                                                       windowsCapabilities, nonHdrMonitor);
    SwapchainColorSpaceCapabilities hiddenCapabilities = metalCapabilities;
    hiddenCapabilities.windowIsHidden = true;
    const auto hiddenFallback = selectSwapchainColorSpaceConfiguration(HighDynamicRangePreference::Automatic,
                                                                       hiddenCapabilities, appleXdrProperties, false);
    const bool fallbacksValid = forcedSdr.swapchainComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
                                forcedSdr.activeOutputMode == DisplayOutputMode::StandardDynamicRange &&
                                std::abs(forcedSdr.displayHdrHeadroom - 1.0f) < 1.0e-4f &&
                                nonHdrFallback.swapchainComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
                                nonHdrFallback.activeOutputMode == DisplayOutputMode::StandardDynamicRange &&
                                hiddenFallback.swapchainComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
                                hiddenFallback.activeOutputMode == DisplayOutputMode::StandardDynamicRange &&
                                parseHighDynamicRangePreference("auto") == HighDynamicRangePreference::Automatic &&
                                parseHighDynamicRangePreference("off") == HighDynamicRangePreference::ForceSdr;

    // 4. Shared SDR/EDR/HDR10 backdrop clear color encoding parity across toe and gamma-curve sRGB values.
    constexpr SDL_FColor backdropStandardRgb{0.010f, 0.012f, 0.018f, 1.0f};
    const SDL_FColor standardDynamicRangeBackdrop =
        resolveBackdropClearColorForDisplayOutput(backdropStandardRgb, DisplayOutputMode::StandardDynamicRange, 200.0f);
    const SDL_FColor extendedDynamicRangeBackdrop = resolveBackdropClearColorForDisplayOutput(
        backdropStandardRgb, DisplayOutputMode::AppleExtendedDynamicRange, 200.0f);
    const SDL_FColor highDynamicRange10Backdrop =
        resolveBackdropClearColorForDisplayOutput(backdropStandardRgb, DisplayOutputMode::Hdr10PqRec2020, 200.0f);
    const SDL_FColor extendedDynamicRangeMiddleGray = resolveBackdropClearColorForDisplayOutput(
        SDL_FColor{0.5f, 0.5f, 0.5f, 1.0f}, DisplayOutputMode::AppleExtendedDynamicRange, 200.0f);
    const double expectedLinearMiddleGray = std::pow((0.5 + 0.055) / 1.055, 2.4);
    const double expectedLinearBlue = 0.018 / 12.92;
    const double expectedRec2020BlueNits =
        (0.016391 * (0.010 / 12.92) + 0.088013 * (0.012 / 12.92) + 0.895596 * expectedLinearBlue) * 200.0;
    const bool backdropClearValid =
        standardDynamicRangeBackdrop.r == backdropStandardRgb.r &&
        standardDynamicRangeBackdrop.g == backdropStandardRgb.g &&
        standardDynamicRangeBackdrop.b == backdropStandardRgb.b &&
        std::abs(extendedDynamicRangeBackdrop.b - static_cast<float>(expectedLinearBlue)) < 1.0e-6f &&
        extendedDynamicRangeBackdrop.b < backdropStandardRgb.b * 0.1f &&
        std::abs(extendedDynamicRangeMiddleGray.r - static_cast<float>(expectedLinearMiddleGray)) < 1.0e-5f &&
        std::abs(highDynamicRange10Backdrop.b -
                 static_cast<float>(encodeNitsToPqSt2084Reference(expectedRec2020BlueNits))) < 1.0e-5f;

    // 5. Rejected HDR composition or MAILBOX present mode clears the rejected capability flag and stops per-frame
    //    swapchain thrashing until capabilities are refreshed.
    SwapchainColorSpaceCapabilities mutableMetalCapabilities = metalCapabilities;
    SwapchainPresentCapabilities mutableMetalPresent{.supportsVsync = true, .isMetalBackend = true};
    SDL_GPUSwapchainComposition appliedMetalComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
    std::uint32_t metalApplyCalls = 0U;
    for (int frameIndex = 0; frameIndex < 6; ++frameIndex) {
        const auto targetColorSpace = selectSwapchainColorSpaceConfiguration(
            HighDynamicRangePreference::Automatic, mutableMetalCapabilities, appleXdrProperties);
        if (frameIndex == 0 || targetColorSpace.swapchainComposition != appliedMetalComposition) {
            const auto outcome = applySwapchainParametersWithCapabilityFallback(
                targetColorSpace.swapchainComposition, SDL_GPU_PRESENTMODE_VSYNC, mutableMetalCapabilities,
                mutableMetalPresent,
                [&](SDL_GPUSwapchainComposition candidateComposition, SDL_GPUPresentMode) noexcept {
                    ++metalApplyCalls;
                    return candidateComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
                });
            if (!outcome.configured) {
                return false;
            }
            appliedMetalComposition = outcome.appliedComposition;
        }
    }
    const bool metalFallbackStoppedThrash = appliedMetalComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
                                            !mutableMetalCapabilities.supportsHdrExtendedLinear &&
                                            metalApplyCalls == 2U;

    SwapchainColorSpaceCapabilities mutableWindowsCapabilities = windowsCapabilities;
    SwapchainPresentCapabilities mutableWindowsPresent{
        .supportsVsync = true,
        .supportsMailbox = true,
        .supportsImmediate = false,
        .isMetalBackend = false,
    };
    std::uint32_t mailboxOnlyRejectCalls = 0U;
    const auto mailboxOnlyRejectOutcome = applySwapchainParametersWithCapabilityFallback(
        SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084, SDL_GPU_PRESENTMODE_MAILBOX, mutableWindowsCapabilities,
        mutableWindowsPresent, [&](SDL_GPUSwapchainComposition, SDL_GPUPresentMode candidatePresentMode) noexcept {
            ++mailboxOnlyRejectCalls;
            return candidatePresentMode == SDL_GPU_PRESENTMODE_VSYNC;
        });
    const bool mailboxRejectPreservedHighDynamicRange10 =
        mailboxOnlyRejectOutcome.configured &&
        mailboxOnlyRejectOutcome.appliedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084 &&
        mailboxOnlyRejectOutcome.appliedPresentMode == SDL_GPU_PRESENTMODE_VSYNC &&
        mutableWindowsCapabilities.supportsHdr10St2084 && !mutableWindowsPresent.supportsMailbox &&
        mailboxOnlyRejectCalls == 2U;

    SwapchainColorSpaceCapabilities bothRejectCapabilities = windowsCapabilities;
    SwapchainPresentCapabilities bothRejectPresent{
        .supportsVsync = true,
        .supportsMailbox = true,
        .supportsImmediate = false,
        .isMetalBackend = false,
    };
    const auto bothRejectOutcome = applySwapchainParametersWithCapabilityFallback(
        SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084, SDL_GPU_PRESENTMODE_MAILBOX, bothRejectCapabilities,
        bothRejectPresent,
        [](SDL_GPUSwapchainComposition candidateComposition, SDL_GPUPresentMode candidatePresentMode) noexcept {
            return candidateComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
                   candidatePresentMode == SDL_GPU_PRESENTMODE_VSYNC;
        });
    const bool bothRejectClearedBoth =
        bothRejectOutcome.configured && bothRejectOutcome.appliedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_SDR &&
        bothRejectOutcome.appliedPresentMode == SDL_GPU_PRESENTMODE_VSYNC &&
        !bothRejectCapabilities.supportsHdr10St2084 && !bothRejectCapabilities.supportsHdrExtendedLinear &&
        !bothRejectPresent.supportsMailbox;

    const bool fallbackAntiThrashValid =
        metalFallbackStoppedThrash && mailboxRejectPreservedHighDynamicRange10 && bothRejectClearedBoth;

    std::printf("[hdr-display-test] unit appleEdr=%d windowsHdr10=%d peakClamp=%d fallbacks=%d backdrop=%d "
                "antiThrash=%d\n",
                appleEdrValid ? 1 : 0, windowsHdr10Valid ? 1 : 0, peakClampedValid ? 1 : 0, fallbacksValid ? 1 : 0,
                backdropClearValid ? 1 : 0, fallbackAntiThrashValid ? 1 : 0);
    return appleEdrValid && windowsHdr10Valid && peakClampedValid && fallbacksValid && backdropClearValid &&
           fallbackAntiThrashValid;
}

[[nodiscard]] inline bool uploadRgba16FloatTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* targetTexture,
                                                   std::uint32_t widthPixels, std::uint32_t heightPixels,
                                                   const std::vector<glm::vec4>& pixels) {
    const std::uint32_t byteSize = widthPixels * heightPixels * 8U;
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = byteSize,
        .props = 0U,
    };
    SDL_GPUTransferBuffer* transferBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferInformation);
    if (transferBuffer == nullptr) {
        return false;
    }
    auto* mappedHalfWords = static_cast<std::uint16_t*>(SDL_MapGPUTransferBuffer(gpuDevice, transferBuffer, true));
    if (mappedHalfWords == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
        return false;
    }
    for (std::size_t pixelIndex = 0U; pixelIndex < pixels.size(); ++pixelIndex) {
        const glm::vec4& pixel = pixels[pixelIndex];
        mappedHalfWords[pixelIndex * 4U + 0U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.x);
        mappedHalfWords[pixelIndex * 4U + 1U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.y);
        mappedHalfWords[pixelIndex * 4U + 2U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.z);
        mappedHalfWords[pixelIndex * 4U + 3U] = engine::surfaceExplorer::encodeFloatToBinary16(pixel.w);
    }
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
    const SDL_GPUTextureTransferInfo sourceTransfer{
        .transfer_buffer = transferBuffer,
        .offset = 0U,
        .pixels_per_row = widthPixels,
        .rows_per_layer = heightPixels,
    };
    const SDL_GPUTextureRegion destinationRegion{
        .texture = targetTexture, .w = widthPixels, .h = heightPixels, .d = 1U};
    SDL_UploadToGPUTexture(copyPass, &sourceTransfer, &destinationRegion, false);
    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(commandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return submitted;
}

[[nodiscard]] inline bool downloadTextureBytes(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* sourceTexture,
                                               std::uint32_t widthPixels, std::uint32_t heightPixels,
                                               std::uint32_t bytesPerPixel, std::uint32_t& alignedRowPixelsOut,
                                               std::vector<std::uint8_t>& rawBytesOut) {
    alignedRowPixelsOut = (widthPixels + 63U) & ~63U;
    const std::uint32_t totalBytes = alignedRowPixelsOut * heightPixels * bytesPerPixel;
    const SDL_GPUTransferBufferCreateInfo transferInformation{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_DOWNLOAD,
        .size = totalBytes,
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
        .pixels_per_row = alignedRowPixelsOut,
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
    rawBytesOut.assign(mappedBytes, mappedBytes + totalBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice, transferBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, transferBuffer);
    return true;
}

[[nodiscard]] inline glm::vec4 sampleDownloadedRgba16Float(const std::vector<std::uint8_t>& rawBytes,
                                                           std::uint32_t alignedRowPixels, std::uint32_t columnIndex,
                                                           std::uint32_t rowIndex) noexcept {
    const auto* rowHalfWords = reinterpret_cast<const std::uint16_t*>(
        rawBytes.data() + static_cast<std::size_t>(rowIndex) * alignedRowPixels * 8U);
    const std::size_t offset = static_cast<std::size_t>(columnIndex) * 4U;
    return {
        engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[offset + 0U]),
        engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[offset + 1U]),
        engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[offset + 2U]),
        engine::surfaceExplorer::decodeBinary16ToFloat(rowHalfWords[offset + 3U]),
    };
}

[[nodiscard]] inline glm::vec4 sampleDownloadedR10G10B10A2(const std::vector<std::uint8_t>& rawBytes,
                                                           std::uint32_t alignedRowPixels, std::uint32_t columnIndex,
                                                           std::uint32_t rowIndex) noexcept {
    const auto* rowWords = reinterpret_cast<const std::uint32_t*>(rawBytes.data() + static_cast<std::size_t>(rowIndex) *
                                                                                        alignedRowPixels * 4U);
    const std::uint32_t packed = rowWords[columnIndex];
    return {
        static_cast<float>(packed & 0x3FFU) / 1023.0f,
        static_cast<float>((packed >> 10U) & 0x3FFU) / 1023.0f,
        static_cast<float>((packed >> 20U) & 0x3FFU) / 1023.0f,
        static_cast<float>((packed >> 30U) & 0x3U) / 3.0f,
    };
}

[[nodiscard]] inline glm::vec4 sampleDownloadedBgra8Unorm(const std::vector<std::uint8_t>& rawBytes,
                                                          std::uint32_t alignedRowPixels, std::uint32_t columnIndex,
                                                          std::uint32_t rowIndex) noexcept {
    const std::uint8_t* pixelBytes =
        rawBytes.data() + (static_cast<std::size_t>(rowIndex) * alignedRowPixels + columnIndex) * 4U;
    return {
        static_cast<float>(pixelBytes[2U]) / 255.0f,
        static_cast<float>(pixelBytes[1U]) / 255.0f,
        static_cast<float>(pixelBytes[0U]) / 255.0f,
        static_cast<float>(pixelBytes[3U]) / 255.0f,
    };
}

[[nodiscard]] inline std::array<std::uint8_t, 3U> sampleSurfaceRgb24(const SDL_Surface& surface,
                                                                     std::uint32_t columnIndex,
                                                                     std::uint32_t rowIndex) noexcept {
    const auto* rowBytes =
        static_cast<const std::uint8_t*>(surface.pixels) + static_cast<std::size_t>(rowIndex) * surface.pitch;
    const std::size_t channelOffset = static_cast<std::size_t>(columnIndex) * 3U;
    return {rowBytes[channelOffset + 0U], rowBytes[channelOffset + 1U], rowBytes[channelOffset + 2U]};
}

} // namespace derivean::application::test::hdrDisplay
