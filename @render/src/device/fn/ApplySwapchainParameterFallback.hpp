#pragma once

#include "device/schema/SwapchainColorSpaceCapabilities.hpp"
#include "device/schema/SwapchainPresentCapabilities.hpp"

#include <SDL3/SDL_gpu.h>

namespace derivean::render::device {

struct SwapchainParameterFallbackOutcome {
    bool configured = false;
    SDL_GPUSwapchainComposition appliedComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
    SDL_GPUPresentMode appliedPresentMode = SDL_GPU_PRESENTMODE_VSYNC;
};

inline void clearRejectedSwapchainCompositionCapability(
    SDL_GPUSwapchainComposition rejectedComposition, SwapchainColorSpaceCapabilities& colorSpaceCapabilities) noexcept {
    if (rejectedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR) {
        colorSpaceCapabilities.supportsHdrExtendedLinear = false;
    } else if (rejectedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084) {
        colorSpaceCapabilities.supportsHdr10St2084 = false;
    }
}

inline void clearRejectedSwapchainPresentCapability(SDL_GPUPresentMode rejectedPresentMode,
                                                    SwapchainPresentCapabilities& presentCapabilities) noexcept {
    if (rejectedPresentMode == SDL_GPU_PRESENTMODE_MAILBOX) {
        presentCapabilities.supportsMailbox = false;
    } else if (rejectedPresentMode == SDL_GPU_PRESENTMODE_IMMEDIATE) {
        presentCapabilities.supportsImmediate = false;
    }
}

// Applies requested swapchain composition and present mode with ordered fallback across secondary HDR composition,
// SDR, and VSYNC. Every rejected HDR composition or non-VSYNC present capability flag is cleared immediately so
// subsequent frames settle in a single negotiation pass and never thrash until the next display capability refresh.
template <typename ApplyParametersFunction>
[[nodiscard]] inline SwapchainParameterFallbackOutcome applySwapchainParametersWithCapabilityFallback(
    SDL_GPUSwapchainComposition requestedComposition, SDL_GPUPresentMode requestedPresentMode,
    SwapchainColorSpaceCapabilities& colorSpaceCapabilities, SwapchainPresentCapabilities& presentCapabilities,
    ApplyParametersFunction&& applyParameters) noexcept {
    const auto tryCompositionAcrossPresentModes = [&](SDL_GPUSwapchainComposition candidateComposition,
                                                      SDL_GPUPresentMode& appliedPresentModeOut) noexcept -> bool {
        if (applyParameters(candidateComposition, requestedPresentMode)) {
            appliedPresentModeOut = requestedPresentMode;
            return true;
        }
        if (requestedPresentMode != SDL_GPU_PRESENTMODE_VSYNC &&
            applyParameters(candidateComposition, SDL_GPU_PRESENTMODE_VSYNC)) {
            clearRejectedSwapchainPresentCapability(requestedPresentMode, presentCapabilities);
            appliedPresentModeOut = SDL_GPU_PRESENTMODE_VSYNC;
            return true;
        }
        return false;
    };

    SDL_GPUPresentMode appliedPresentMode = requestedPresentMode;
    if (tryCompositionAcrossPresentModes(requestedComposition, appliedPresentMode)) {
        return {
            .configured = true,
            .appliedComposition = requestedComposition,
            .appliedPresentMode = appliedPresentMode,
        };
    }

    if (requestedComposition != SDL_GPU_SWAPCHAINCOMPOSITION_SDR) {
        clearRejectedSwapchainCompositionCapability(requestedComposition, colorSpaceCapabilities);
        SDL_GPUSwapchainComposition alternateHdrComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR;
        if (requestedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR &&
            colorSpaceCapabilities.supportsHdr10St2084) {
            alternateHdrComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084;
        } else if (requestedComposition == SDL_GPU_SWAPCHAINCOMPOSITION_HDR10_ST2084 &&
                   colorSpaceCapabilities.supportsHdrExtendedLinear) {
            alternateHdrComposition = SDL_GPU_SWAPCHAINCOMPOSITION_HDR_EXTENDED_LINEAR;
        }
        if (alternateHdrComposition != SDL_GPU_SWAPCHAINCOMPOSITION_SDR) {
            if (tryCompositionAcrossPresentModes(alternateHdrComposition, appliedPresentMode)) {
                return {
                    .configured = true,
                    .appliedComposition = alternateHdrComposition,
                    .appliedPresentMode = appliedPresentMode,
                };
            }
            clearRejectedSwapchainCompositionCapability(alternateHdrComposition, colorSpaceCapabilities);
        }
        if (tryCompositionAcrossPresentModes(SDL_GPU_SWAPCHAINCOMPOSITION_SDR, appliedPresentMode)) {
            return {
                .configured = true,
                .appliedComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR,
                .appliedPresentMode = appliedPresentMode,
            };
        }
    }

    return {
        .configured = false,
        .appliedComposition = SDL_GPU_SWAPCHAINCOMPOSITION_SDR,
        .appliedPresentMode = SDL_GPU_PRESENTMODE_VSYNC,
    };
}

} // namespace derivean::render::device
