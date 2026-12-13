#include "desktop/fn/DrawDesktop.hpp"

#include "input/viewport/fn/DesktopViewportMetrics.hpp"

namespace derivean::application {

bool drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop, PresentedFrame* capture) {
    auto* window = graphicsDevice.windowHandle();
    auto* device = graphicsDevice.deviceHandle();
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return false;
    }
    SDL_GPUTexture* swapchain = nullptr;
    auto width = desktop.widthPixels();
    auto height = desktop.heightPixels();
    if (window && !SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &swapchain, &width, &height)) {
        SDL_CancelGPUCommandBuffer(commands);
        return false;
    }
    if (window && !swapchain) {
        SDL_Delay(16);
        return SDL_SubmitGPUCommandBuffer(commands);
    }

    auto* screen = capture ? capture->prepare(device, graphicsDevice.swapchainFormat(), width, height) : nullptr;
    if (!screen) {
        capture = nullptr;
        screen = swapchain;
    }
    SDL_GPUColorTargetInfo target{};
    target.texture = screen;
    target.clear_color = {0.047f, 0.063f, 0.082f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = screen ? SDL_BeginGPURenderPass(commands, &target, 1, nullptr) : nullptr;
    bool drawn = false;
    if (pass) {
        SDL_EndGPURenderPass(pass);
        if (window) {
            if (const auto viewport = input::readDesktopViewport(window)) {
                desktop.resizeViewport(width, height, input::computeWindowPixelDensity(*viewport));
            }
        }
        drawn = desktop.renderOverlay(commands, screen);
        if (drawn && capture && swapchain) {
            capture->present(commands, swapchain);
        }
    }
    // A command buffer with a swapchain attachment must be submitted even on draw failure.
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    desktop.finishFrameSubmission(submitted);
    if (drawn && submitted && capture) {
        capture->publish({desktop.inspectorVisible()});
    }
    return drawn && submitted;
}

} // namespace derivean::application
