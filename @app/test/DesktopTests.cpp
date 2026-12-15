#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "ui/DesktopUiTestHelpers.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <array>
#include <cstdio>

namespace derivean::application::test {
namespace {

bool checkDepthResize(render::device::GraphicsDevice& graphics) {
    auto* original = graphics.prepareDepthTarget(640, 380);
    if (!original || original != graphics.prepareDepthTarget(640, 380)) {
        return false;
    }
    const auto failAllocation = [](SDL_GPUDevice*, const SDL_GPUTextureCreateInfo*) -> SDL_GPUTexture* {
        return nullptr;
    };
    return !graphics.prepareDepthTarget(800, 600, failAllocation) && !graphics.depthTexture() &&
           !graphics.depthWidthPixels() && !graphics.depthHeightPixels() && graphics.prepareDepthTarget(800, 600);
}

bool checkEventOrder(SDL_Window* window, const input::DesktopEventQueue& events) {
    SDL_Event event{};
    while (events.poll(event)) {
    }
    const auto identifier = SDL_GetWindowID(window);
    constexpr std::array types{SDL_EVENT_WINDOW_RESIZED, SDL_EVENT_KEY_DOWN, SDL_EVENT_WINDOW_RESIZED,
                               SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED};
    int width = 640;
    for (const auto type : types) {
        event = {};
        event.type = type;
        if (type == SDL_EVENT_KEY_DOWN) {
            event.key.key = SDLK_I;
        } else {
            event.window.windowID = identifier;
            event.window.data1 = ++width;
            event.window.data2 = 380;
        }
        if (!SDL_PushEvent(&event)) {
            return false;
        }
    }
    width = 640;
    for (const auto type : types) {
        if (!events.poll(event) || event.type != type) {
            return false;
        }
        if (type == SDL_EVENT_KEY_DOWN
                ? event.key.key != SDLK_I
                : (event.window.windowID != identifier || event.window.data1 != ++width || event.window.data2 != 380)) {
            return false;
        }
    }
    return true;
}

bool checkControls(render::device::GraphicsDevice& graphics) {
    PresentedFrame frame;
    ui::DiagnosticHud desktop;
    if (!desktop.initialize(graphics, 640, 380, 1.0f, false, true)) {
        return false;
    }
    auto* device = graphics.deviceHandle();
    auto* target = frame.prepare(device, graphics.swapchainFormat(), 640, 380);
    auto* commands = SDL_AcquireGPUCommandBuffer(device);
    if (!commands) {
        return false;
    }
    if (!target || !desktop.renderOverlay(commands, target)) {
        SDL_CancelGPUCommandBuffer(commands);
        desktop.finishFrameSubmission(false);
        return false;
    }
    const bool submitted = SDL_SubmitGPUCommandBuffer(commands);
    desktop.finishFrameSubmission(submitted);
    if (!submitted || desktop.inspectorVisible() || desktop.helpVisible()) {
        return false;
    }
    // Home screen must hide #header completely, remove the System button, and show Help + Quit at bottom of menu.
    auto* headerElement = desktop.document()->GetElementById("header");
    auto* inspectElement = desktop.document()->GetElementById("inspect");
    auto* setupSystemElement = desktop.document()->GetElementById("setupSystem");
    auto* helpElement = desktop.document()->GetElementById("help");
    auto* quitElement = desktop.document()->GetElementById("quit");
    if (!headerElement || headerElement->IsVisible(true) || (inspectElement && inspectElement->IsVisible(true)) ||
        setupSystemElement != nullptr || !helpElement || !helpElement->IsVisible(true) || !quitElement ||
        !quitElement->IsVisible(true)) {
        std::fprintf(stderr, "Home screen header/System/Help/Quit contract violated.\n");
        return false;
    }
    const auto playBounds = readElementBoundsLogical(desktop, "play");
    const auto helpBounds = readElementBoundsLogical(desktop, "help");
    const auto quitBounds = readElementBoundsLogical(desktop, "quit");
    if (!(playBounds.top < helpBounds.top && helpBounds.top < quitBounds.top)) {
        std::fprintf(stderr, "Expected Help and Quit stacked below Play at bottom of Home menu.\n");
        return false;
    }
    // Click Help at bottom of Home menu, then test F1 toggle + repeat ignore + Escape non-quit + Quit button.
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, helpBounds.left + helpBounds.width * 0.5f,
                    helpBounds.top + helpBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, helpBounds.left + helpBounds.width * 0.5f,
                    helpBounds.top + helpBounds.height * 0.5f);
    if (!desktop.helpVisible()) {
        std::fprintf(stderr, "Help did not open on Home menu click.\n");
        return false;
    }
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1, 0U, false);
    sendKeyDown(desktop, SDLK_F1, SDL_KMOD_NONE, SDL_SCANCODE_F1, 0U, true);
    if (desktop.helpVisible() || !desktop.running()) {
        std::fprintf(stderr, "F1 toggle or repeat guard failed.\n");
        return false;
    }
    sendKeyDown(desktop, SDLK_ESCAPE);
    if (!desktop.running()) {
        std::fprintf(stderr, "Escape unexpectedly quit the application.\n");
        return false;
    }
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_DOWN, SDL_BUTTON_LEFT, quitBounds.left + quitBounds.width * 0.5f,
                    quitBounds.top + quitBounds.height * 0.5f);
    sendMouseButton(desktop, SDL_EVENT_MOUSE_BUTTON_UP, SDL_BUTTON_LEFT, quitBounds.left + quitBounds.width * 0.5f,
                    quitBounds.top + quitBounds.height * 0.5f);
    return !desktop.running();
}

} // namespace

bool verifyDesktop(render::device::GraphicsDevice& graphics) {
    input::DesktopEventQueue events;
    auto* window = graphics.windowHandle();
    const bool ordered = events.initialize(window) && checkEventOrder(window, events);
    const bool controls = checkControls(graphics);
    const bool interactions = verifyDesktopUiInteractions(graphics);
    const bool depth = checkDepthResize(graphics);
    std::printf("Resize queue %d, inspector click, key repeat and Escape %d, UI interactions %d, depth recovery %d\n",
                ordered, controls, interactions, depth);
    const bool recovered = verifyCaptureRecovery();
    std::printf("Allocation and upload failures, byte-identical capture retry %d\n", recovered);
    return ordered && controls && interactions && depth && recovered;
}

} // namespace derivean::application::test
