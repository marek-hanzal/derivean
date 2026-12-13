#include "GpuContractTests.hpp"

#include "desktop/fn/DrawDesktop.hpp"
#include "input/service/DesktopEventQueue.hpp"
#include "ui/service/DiagnosticHud.hpp"

#include <array>
#include <cstdio>

namespace derivean::application::test {
namespace {

thread_local bool failFirstUpload = true;

void* SDLCALL mapDesktopTransfer(SDL_GPUDevice* device, SDL_GPUTransferBuffer* transfer, bool cycle) {
    if (failFirstUpload) {
        failFirstUpload = false;
        SDL_SetError("Injected first desktop upload failure");
        return nullptr;
    }
    return SDL_MapGPUTransferBuffer(device, transfer, cycle);
}

bool checkCaptureRecovery() {
    render::device::GraphicsDevice graphics;
    PresentedFrame frame;
    ui::DiagnosticHud desktop(mapDesktopTransfer);
    if (!graphics.initialize(nullptr) || !desktop.initialize(graphics, 640, 380, 1.0f, true, true)) {
        return false;
    }
    failFirstUpload = true;
    const auto first = drawDesktop(graphics, desktop, &frame);
    if (failFirstUpload || first != DesktopFrameResult::Retry || frame.identity() || frame.download()) {
        std::fprintf(stderr, "A failed first upload must not publish a screenshot (published=%d).\n",
                     frame.identity().has_value());
        return false;
    }
    if (drawDesktop(graphics, desktop, &frame) != DesktopFrameResult::Complete || !frame.identity() ||
        !frame.identity()->inspectorVisible) {
        return false;
    }
    const auto image = frame.download();
    if (!image) {
        return false;
    }
    // A successful retry must contain visible interface pixels above the dark background.
    for (int row = 0; row < image->h; ++row) {
        const auto* pixels = static_cast<const std::uint8_t*>(image->pixels) + row * image->pitch;
        for (int column = 0; column < image->w; ++column) {
            if (pixels[column * 3] > 128) {
                return true;
            }
        }
    }
    return false;
}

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
    if (!submitted || desktop.inspectorVisible()) {
        return false;
    }
    // Click inside the first action on the 640 x 380 logical desktop.
    SDL_Event event{};
    event.button.x = 170;
    event.button.y = 260;
    event.button.button = SDL_BUTTON_LEFT;
    event.type = SDL_EVENT_MOUSE_BUTTON_DOWN;
    desktop.handleEvent(event);
    event.type = SDL_EVENT_MOUSE_BUTTON_UP;
    desktop.handleEvent(event);
    if (!desktop.inspectorVisible()) {
        std::fprintf(stderr, "Inspector did not open on click.\n");
        return false;
    }
    event = {};
    event.type = SDL_EVENT_KEY_DOWN;
    event.key.key = SDLK_I;
    desktop.handleEvent(event);
    event.key.repeat = true;
    desktop.handleEvent(event);
    if (desktop.inspectorVisible() || !desktop.running()) {
        return false;
    }
    event.key.repeat = false;
    event.key.key = SDLK_ESCAPE;
    desktop.handleEvent(event);
    return !desktop.running();
}

} // namespace

bool verifyDesktop(render::device::GraphicsDevice& graphics) {
    input::DesktopEventQueue events;
    auto* window = graphics.windowHandle();
    const bool ordered = events.initialize(window) && checkEventOrder(window, events);
    const bool controls = checkControls(graphics);
    const bool depth = checkDepthResize(graphics);
    std::printf("Resize queue %d, inspector click, key repeat and Escape %d, depth recovery %d\n", ordered, controls,
                depth);
    const bool recovered = checkCaptureRecovery();
    std::printf("First upload failure and complete capture retry %d\n", recovered);
    return ordered && controls && depth && recovered;
}

} // namespace derivean::application::test
