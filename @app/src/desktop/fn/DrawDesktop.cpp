#include "desktop/fn/DrawDesktop.hpp"

#include "desktop/schema/DesktopScene.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"

namespace derivean::application {
namespace {

bool prepareScene(DesktopScene& scene, ui::DiagnosticHud& desktop) {
    const auto density = desktop.displayDensityScale();
    // A replacement run closes the guide when updatePlanet consumes the new identity.
    const auto previousRun = scene.prepared ? scene.prepared->status.runIdentity : 0;
    const bool guide = desktop.helpVisible() && scene.planet.read().runIdentity == previousRun;
    scene.planet.resizeViewport(desktop.widthPixels(), desktop.heightPixels(), density, guide);
    auto candidate = scene.planet.prepare();
    if (!candidate) {
        return SDL_SetError("Could not project planet: %s", candidate.error().c_str());
    }
    if (*candidate == scene.prepared) {
        return true;
    }
    const auto& frame = **candidate;
    if (frame.projection) {
        auto surface = render::prepareGlobe(planetSource(*frame.status.snapshot), *frame.projection, frame.viewport,
                                            frame.view.daylight, density, scene.cache);
        if (!surface) {
            return SDL_SetError("Could not prepare globe: %s", surface.error().c_str());
        }
        scene.surface = std::move(*surface);
    } else {
        scene.surface.reset();
        scene.cache = {};
    }
    scene.prepared = std::move(*candidate);
    desktop.updatePlanet(frame);
    return true;
}

bool clearTarget(SDL_GPUCommandBuffer* commands, SDL_GPUTexture* screen) {
    SDL_GPUColorTargetInfo target{};
    target.texture = screen;
    target.clear_color = {0.047f, 0.063f, 0.082f, 1.0f};
    target.load_op = SDL_GPU_LOADOP_CLEAR;
    target.store_op = SDL_GPU_STOREOP_STORE;
    auto* pass = SDL_BeginGPURenderPass(commands, &target, 1, nullptr);
    if (!pass) {
        return false;
    }
    SDL_EndGPURenderPass(pass);
    return true;
}

DesktopFrameResult presentWindow(SDL_Window* window, SDL_GPUCommandBuffer* commands, const PresentedFrame& frame,
                                 std::uint32_t width, std::uint32_t height) {
    SDL_GPUTexture* swapchain = nullptr;
    std::uint32_t acquiredWidth = 0;
    std::uint32_t acquiredHeight = 0;
    if (!SDL_WaitAndAcquireGPUSwapchainTexture(commands, window, &swapchain, &acquiredWidth, &acquiredHeight)) {
        return DesktopFrameResult::Failed;
    }
    if (!swapchain) {
        return DesktopFrameResult::Retry;
    }
    // An acquired image must be submitted. Cover it even if the window changed size during recording.
    frame.present(commands, swapchain, acquiredWidth, acquiredHeight);
    return width == acquiredWidth && height == acquiredHeight ? DesktopFrameResult::Complete
                                                              : DesktopFrameResult::Retry;
}

} // namespace

DesktopFrameResult drawDesktop(render::device::GraphicsDevice& graphicsDevice, ui::DiagnosticHud& desktop,
                               PresentedFrame* capture, DesktopScene* scene) {
    auto* window = graphicsDevice.windowHandle();
    if (window) {
        const auto viewport = input::readDesktopViewport(window);
        if (!viewport) {
            return DesktopFrameResult::Retry;
        }
        desktop.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                               input::computeWindowPixelDensity(*viewport));
    }
    if (scene && !prepareScene(*scene, desktop)) {
        return DesktopFrameResult::Failed;
    }

    // Only attach the swapchain after both the planet and the interface have recorded successfully.
    PresentedFrame temporary;
    auto& frame = capture ? *capture : temporary;
    const auto width = desktop.widthPixels();
    const auto height = desktop.heightPixels();
    auto* device = graphicsDevice.deviceHandle();
    auto* screen = frame.prepare(device, graphicsDevice.swapchainFormat(), width, height);
    if (!screen) {
        return DesktopFrameResult::Retry;
    }
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return DesktopFrameResult::Failed;
    }
    if (!clearTarget(commands, screen)) {
        SDL_CancelGPUCommandBuffer(commands);
        return DesktopFrameResult::Failed;
    }
    const bool visible = !desktop.setupVisible();
    const bool planetDrawn = !visible || !scene || !scene->surface ||
                             render::drawGlobe(graphicsDevice, commands, screen, width, height, *scene->surface);
    const bool drawn = planetDrawn && desktop.renderOverlay(commands, screen);
    auto outcome = drawn ? DesktopFrameResult::Complete : DesktopFrameResult::Retry;
    if (drawn && window) {
        outcome = presentWindow(window, commands, frame, width, height);
    }
    // A command buffer with a swapchain attachment must be submitted even on a resize race.
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    desktop.finishFrameSubmission(submitted);
    if (!submitted) {
        return DesktopFrameResult::Failed;
    }
    if (outcome == DesktopFrameResult::Complete) {
        FrameIdentity identity{desktop.inspectorVisible()};
        if (scene) {
            scene->planet.publish(scene->prepared, visible);
            if (visible) {
                identity.planet = scene->prepared;
                if (scene->surface) {
                    identity.viewport = scene->surface->viewport;
                }
            }
        }
        frame.publish(std::move(identity));
    }
    return outcome;
}

} // namespace derivean::application
