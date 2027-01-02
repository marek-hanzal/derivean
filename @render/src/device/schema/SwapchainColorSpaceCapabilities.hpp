#pragma once

namespace derivean::render::device {

// Reported SDL_GPU swapchain composition support for a claimed window.
struct SwapchainColorSpaceCapabilities {
    bool supportsStandardDynamicRange = true;
    bool supportsHdrExtendedLinear = false;
    bool supportsHdr10St2084 = false;
    bool isMetalBackend = false;
    bool windowIsHidden = false;

    bool operator==(const SwapchainColorSpaceCapabilities&) const = default;
};

} // namespace derivean::render::device
