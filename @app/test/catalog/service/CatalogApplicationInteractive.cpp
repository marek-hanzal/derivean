#include "service/CatalogApplication.hpp"

#include "constant/CatalogSpecimenTable.hpp"
#include "fn/CatalogCameraMath.hpp"
#include "input/viewport/fn/DesktopViewportMetrics.hpp"

#include <algorithm>
#include <cstdio>
#include <memory>

namespace derivean::application::catalog {

void CatalogApplication::handleInteractiveEvent(const SDL_Event& event, SDL_Window* window, bool hideUserInterface,
                                                bool& runningInOut, bool& redrawInOut) {
    if (event.type == SDL_EVENT_QUIT || event.type == SDL_EVENT_WINDOW_CLOSE_REQUESTED) {
        runningInOut = false;
        return;
    }
    if (event.type == SDL_EVENT_WINDOW_PIXEL_SIZE_CHANGED || event.type == SDL_EVENT_WINDOW_RESIZED ||
        event.type == SDL_EVENT_WINDOW_DISPLAY_SCALE_CHANGED) {
        if (const auto viewport = input::readDesktopViewport(window); viewport && !hideUserInterface) {
            userInterface_.resizeViewport(viewport->pixelWidth, viewport->pixelHeight,
                                          input::computeWindowPixelDensity(*viewport));
        }
        redrawInOut = true;
        return;
    }
    if (event.type == SDL_EVENT_KEY_DOWN && !event.key.repeat) {
        if (event.key.key == SDLK_ESCAPE) {
            runningInOut = false;
        } else if (event.key.key == SDLK_F) {
            cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
            redrawInOut = true;
        } else if (event.key.key == SDLK_R) {
            triggerHotReload((event.key.mod & SDL_KMOD_SHIFT) != 0U);
            redrawInOut = true;
        } else if (event.key.key == SDLK_S) {
            if (const auto viewport = input::readDesktopViewport(window); viewport) {
                triggerInteractiveScreenshot(viewport->pixelWidth, viewport->pixelHeight, hideUserInterface);
                redrawInOut = true;
            }
        } else if (event.key.key == SDLK_LEFTBRACKET || event.key.key == SDLK_RIGHTBRACKET) {
            const auto currentIndex = static_cast<std::uint32_t>(activeSpecimen_);
            const std::uint32_t nextIndex = event.key.key == SDLK_RIGHTBRACKET
                                                ? ((currentIndex + 1U) % catalogSpecimenCount)
                                                : ((currentIndex + catalogSpecimenCount - 1U) % catalogSpecimenCount);
            selectSpecimen(static_cast<CatalogSpecimenKind>(nextIndex));
            redrawInOut = true;
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_MOTION) {
        const float logicalX = event.motion.x;
        const float logicalY = event.motion.y;
        const float deltaX = logicalX - lastPointerLogicalX_;
        const float deltaY = logicalY - lastPointerLogicalY_;
        lastPointerLogicalX_ = logicalX;
        lastPointerLogicalY_ = logicalY;
        if (activeDragMode_ != DragMode::None) {
            const SDL_Rect stageRectangle = userInterface_.computeTurntableViewportPixels(hideUserInterface);
            if (activeDragMode_ == DragMode::Orbit) {
                orbitCatalogCamera(cameraState_, deltaX, deltaY, static_cast<float>(stageRectangle.h));
            } else {
                panCatalogCamera(cameraState_, deltaX, deltaY, static_cast<float>(stageRectangle.h));
            }
            redrawInOut = true;
        } else if (!hideUserInterface) {
            userInterface_.processPointerMotion(logicalX, logicalY);
            redrawInOut = true;
        }
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_DOWN) {
        lastPointerLogicalX_ = event.button.x;
        lastPointerLogicalY_ = event.button.y;
        if (!hideUserInterface && userInterface_.isPointInsideSidebar(event.button.x)) {
            pointerCapturedBySidebar_ = true;
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            if (event.button.button == SDL_BUTTON_LEFT) {
                userInterface_.processMouseButton(0, true);
            }
        } else if (event.button.button == SDL_BUTTON_LEFT) {
            activeDragMode_ = DragMode::Orbit;
        } else if (event.button.button == SDL_BUTTON_RIGHT || event.button.button == SDL_BUTTON_MIDDLE) {
            activeDragMode_ = DragMode::Pan;
        }
        redrawInOut = true;
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_BUTTON_UP) {
        if (pointerCapturedBySidebar_) {
            userInterface_.processPointerMotion(event.button.x, event.button.y);
            if (event.button.button == SDL_BUTTON_LEFT) {
                userInterface_.processMouseButton(0, false);
            }
            pointerCapturedBySidebar_ = false;
        }
        activeDragMode_ = DragMode::None;
        redrawInOut = true;
        return;
    }
    if (event.type == SDL_EVENT_MOUSE_WHEEL) {
        const float amount = event.wheel.direction == SDL_MOUSEWHEEL_FLIPPED ? -event.wheel.y : event.wheel.y;
        if (!hideUserInterface && userInterface_.isPointInsideSidebar(event.wheel.mouse_x)) {
            userInterface_.processMouseWheel(amount);
        } else {
            zoomCatalogCamera(cameraState_, amount);
        }
        redrawInOut = true;
    }
}

int CatalogApplication::runInteractive(const CatalogRuntimeOptions& options) {
    SDL_SetHint(SDL_HINT_MOUSE_FOCUS_CLICKTHROUGH, "1");
    if (!SDL_Init(SDL_INIT_VIDEO)) {
        std::fprintf(stderr, "[catalog] SDL_Init failed: %s\n", SDL_GetError());
        return 1;
    }
    const std::unique_ptr<SDL_Window, decltype(&SDL_DestroyWindow)> window(
        SDL_CreateWindow("DeRivean — Archetype & Material Catalog", static_cast<int>(options.viewportWidthPixels),
                         static_cast<int>(options.viewportHeightPixels),
                         SDL_WINDOW_RESIZABLE | SDL_WINDOW_HIGH_PIXEL_DENSITY),
        SDL_DestroyWindow);
    if (!window || !SDL_SetWindowMinimumSize(window.get(), 820, 560)) {
        std::fprintf(stderr, "[catalog] Window creation failed: %s\n", SDL_GetError());
        return 1;
    }

    if (options.singleSpecimenIdentifier) {
        if (const auto requested = findCatalogSpecimenByIdentifier(*options.singleSpecimenIdentifier); requested) {
            activeSpecimen_ = *requested;
            cameraState_ = frameCameraForSpecimen(lookupCatalogSpecimen(activeSpecimen_));
        }
    }

    const auto viewport = input::readDesktopViewport(window.get());
    if (!viewport ||
        !initializeGraphicsAndSubsystems(window.get(), viewport->pixelWidth, viewport->pixelHeight,
                                         input::computeWindowPixelDensity(*viewport), options.hideUserInterface)) {
        return 1;
    }
    SDL_RaiseWindow(window.get());
    std::fprintf(stdout, "[catalog] Ready in %.1f ms (zero-planet turntable).\n", startupMilliseconds_);

    bool running = true;
    bool redraw = true;
    auto lastTelemetryUpdate = std::chrono::steady_clock::now();

    while (running) {
        SDL_Event event{};
        while (SDL_PollEvent(&event)) {
            handleInteractiveEvent(event, window.get(), options.hideUserInterface, running, redraw);
        }
        updateToastExpiry();
        if (!running) {
            break;
        }
        const auto frameStart = std::chrono::steady_clock::now();
        if (!renderToSwapchain(window.get(), options.hideUserInterface)) {
            std::fprintf(stderr, "[catalog] Swapchain render failed: %s\n", SDL_GetError());
            shutdownSubsystems();
            return 1;
        }
        const double elapsedMilliseconds =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - frameStart).count();
        smoothedFrameMilliseconds_ = smoothedFrameMilliseconds_ * 0.90 + std::max(elapsedMilliseconds, 0.1) * 0.10;
        smoothedFramesPerSecond_ = 1000.0 / std::max(smoothedFrameMilliseconds_, 0.1);

        const auto nowClock = std::chrono::steady_clock::now();
        if (!options.hideUserInterface &&
            std::chrono::duration<double, std::milli>(nowClock - lastTelemetryUpdate).count() >= 200.0) {
            userInterface_.updateTelemetry(smoothedFramesPerSecond_, smoothedFrameMilliseconds_, startupMilliseconds_);
            lastTelemetryUpdate = nowClock;
        }
    }

    shutdownSubsystems();
    return 0;
}

} // namespace derivean::application::catalog
