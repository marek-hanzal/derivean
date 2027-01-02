#pragma once

namespace derivean::render::device {

// Reported swapchain present-mode support for a claimed SDL_GPUDevice window.
struct SwapchainPresentCapabilities {
    bool supportsVsync = true;
    bool supportsMailbox = false;
    bool supportsImmediate = false;
    bool isMetalBackend = false;

    bool operator==(const SwapchainPresentCapabilities&) const = default;
};

} // namespace derivean::render::device
